"""Exercise the leaf-mass floor on the specific area of leaf growth.

Compile the production GrowLeavesOnBranch statements that set the leaf-mass floor
and the specific area of leaf growth, SLA = ETOL*SLA1*max(M0,M)**SLA2*WFNST. With
SLA_MAX > 0 the floor M0 = (SLA_MAX/SLA1)**(1/SLA2) holds the specific area at
SLA_MAX for small leaves and leaves the power law unchanged above M0; without
SLA_MAX the original 1e-12 numerical floor applies. SLA2 is read from PlantBGCPars.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    text = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    start = text.index('    IF(SLAMax_pft(NZ).GT.0.0_r8 .AND. SLA1_pft(NZ).GT.0.0_r8)THEN')
    stop = text.index('    ENDIF', start) + len('    ENDIF\n')
    floor_block = text[start:stop]
    line = re.search(r'^\s*dMC\s*=\s*AMAX1\(LeafMassFloor.*$', text, re.M)[0]
    sla_line = re.search(r'^\s*SpecAreaLeafGrowth\s*=.*$', text, re.M)[0]
    pars = (ROOT / 'f90src/Modelpars/PlantBGCPars.F90').read_text()
    sla2 = re.search(r'^\s*SLA2\s*=\s*(.+)$', pars, re.M)[1].strip()
    mass_ref = re.search(r'^\s*real\(r8\), parameter :: OrganMassRef = ([^!\n]+)', pars, re.M)[1].strip()
    fixture = r'''
program leaf_area_floor_test
  ! Description:
  ! Check the specific area of leaf growth with and without the SLA_MAX leaf-mass floor.
  use iso_fortran_env, only: r8 => real64
  implicit none
  real(r8), parameter :: OrganMassRef=''' + mass_ref + r'''
  integer, parameter :: ielmc=1
  integer :: K=1,NB=1,NZ=1
  real(r8) :: SLA1_pft(1),SLAMax_pft(1),PlantPopuLive_pft(1),LeafElmntNode_brch(3,1,1,1)
  real(r8) :: SLA2,LeafMassFloor,dMC,GrozNodesPerPlant,SpecAreaLeafGrowth
  real(r8) :: EtiolationCoeff,TurgEff4LeafPetolExpansion,M0
  SLA2=''' + sla2 + r'''

  call reset(); SLAMax_pft=-1._r8; LeafElmntNode_brch(ielmc,1,1,1)=1.e-5_r8*20._r8
  call calculate()
  call near(SpecAreaLeafGrowth,.0075_r8*(1.e-5_r8)**SLA2,'no SLA_MAX keeps the original power law',1.e-12_r8)

  call reset(); SLAMax_pft=-1._r8; LeafElmntNode_brch(ielmc,1,1,1)=0._r8
  call calculate()
  call near(dMC,1.e-12_r8,'no SLA_MAX keeps the 1e-12 numerical floor',1.e-20_r8)

  call reset(); LeafElmntNode_brch(ielmc,1,1,1)=1.e-5_r8*20._r8
  call calculate()
  call near(SpecAreaLeafGrowth,.04_r8,'tiny leaf mass is held at SLA_MAX',1.e-12_r8)

  call reset(); LeafElmntNode_brch(ielmc,1,1,1)=0._r8
  call calculate()
  call near(SpecAreaLeafGrowth,.04_r8,'zero leaf mass is held at SLA_MAX',1.e-12_r8)

  call reset()
  M0=(.04_r8/.0075_r8)**(1._r8/SLA2)
  call calculate()
  call near(LeafMassFloor,M0,'floor is the mass where SLA1*M0**SLA2 equals SLA_MAX',1.e-15_r8)

  call reset(); LeafElmntNode_brch(ielmc,1,1,1)=4._r8*M0*20._r8
  call calculate()
  call near(SpecAreaLeafGrowth,.0075_r8*(4._r8*M0)**SLA2,'power law unchanged above the floor',1.e-12_r8)
  if(SpecAreaLeafGrowth>=.04_r8)call fail('specific area above the floor must be below SLA_MAX')

  call reset(); LeafElmntNode_brch(ielmc,1,1,1)=1.e-5_r8*20._r8
  EtiolationCoeff=1.5_r8; TurgEff4LeafPetolExpansion=.5_r8
  call calculate()
  call near(SpecAreaLeafGrowth,.04_r8*1.5_r8*.5_r8,'etiolation and turgor still scale the capped value',1.e-12_r8)
  print *, 'PASS: 7 leaf-area floor scenarios'
contains
  subroutine reset()
    ! Description:
    ! Soybean-like leaf: SLA1=0.0075 m2 gC-1, SLA_MAX=0.04 m2 gC-1, 20 plants, one growing node per plant.
    SLA1_pft=.0075_r8; SLAMax_pft=.04_r8; PlantPopuLive_pft=20._r8
    GrozNodesPerPlant=1._r8; EtiolationCoeff=1._r8; TurgEff4LeafPetolExpansion=1._r8
    LeafElmntNode_brch=0._r8
  end subroutine reset
  subroutine near(actual,expected,label,tol)
    ! Description:
    ! Compare a production result against an independently specified expectation.
    real(r8),intent(in) :: actual,expected,tol ! value, expectation and absolute tolerance
    character(len=*),intent(in) :: label       ! behavior being checked
    if(abs(actual-expected)>tol)then
      print *, 'FAIL: ',label,actual,expected
      error stop 1
    endif
  end subroutine near
  subroutine fail(label)
    ! Description:
    ! Stop with a failure message.
    character(len=*),intent(in) :: label ! behavior being checked
    print *, 'FAIL: ',label
    error stop 1
  end subroutine fail
  subroutine calculate()
    ! Description:
    ! Run the unmodified production statements from GrowLeavesOnBranch.
''' + floor_block + line + '\n' + sla_line + '''
  end subroutine calculate
end program leaf_area_floor_test
'''
    with tempfile.TemporaryDirectory(prefix='ecosim_leaf_floor_') as tmp:
        path = Path(tmp)
        source = path / 'test.F90'
        source.write_text(fixture)
        exe = path / 'test.x'
        subprocess.run([args.fc, '-O0', '-g', '-fdefault-real-8', '-fdefault-double-8',
                        '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
                        '-ffree-line-length-none', str(source), '-o', str(exe)], check=True, cwd=path)
        subprocess.run([str(exe)], check=True, cwd=path)


if __name__ == '__main__':
    main()
