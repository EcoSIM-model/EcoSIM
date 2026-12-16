"""Compile production residue transfers and maturity clocks; verify C/N/P and scope."""
from pathlib import Path
import argparse
import os
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    litter = (ROOT / 'f90src/Plant_bgc/LitterFallMod.F90').read_text()
    branch = (ROOT / 'f90src/Plant_bgc/PlantBranchMod.F90').read_text()
    math = (ROOT / 'f90src/Plant_bgc/PlantMathFuncMod.F90').read_text()
    retain = re.search(r'  subroutine RetainAnnualShoot\(.*?  end subroutine RetainAnnualShoot', litter, re.S).group()
    natural = re.search(r'  logical function IsNaturalAnnual\(.*?  end function IsNaturalAnnual', math, re.S).group()
    grain = branch[branch.index('  subroutine GrainFillOnBranch'):branch.index('  end subroutine GrainFillOnBranch')]
    clock = grain[grain.index('  IF(iPlantCalendar_brch(ipltcal_SetSeedNumber'):grain.index("  call PrintInfo('end '")]
    fixture = '''module fixture
 implicit none
 integer,parameter :: r8=kind(1.d0),NumPlantChemElms=3,jsken=4,ielmc=1
 integer,parameter :: iplt_annual=0,iphenotyp_evgreen=0,ipltcal_SetSeedNumber=7,ipltcal_EndSeedFill=10
 real(r8),parameter :: Hours4PhyslMature=168._r8,Hours4SenesAftMature(0:3)=[360._r8,1440._r8,720._r8,720._r8]
 type morph
  integer :: NumOfBranches_pft(2)=2
  real(r8) :: CanPBranchHeight(2,2)=.5_r8,CanopyHeightLive_pft(2)=0,CanopyHeightDead_pft(2)=.2_r8
 end type
 type site
  real(r8) :: PlantPopuLive_pft(2)=100,PlantPopuDead_pft(2)=50
 end type
 type chem
  real(r8) :: PlantElmAllocMat4Litr(3,0:5,4,2)=0
 end type
 type biomass
  real(r8) :: StandDeadCompKElms_pft(3,4,2)=.125_r8
  real(r8) :: LeafStrutElms_brch(3,2,2)=1,PetolShethStrutElms_brch(3,2,2)=2
  real(r8) :: StalkStrutElms_brch(3,2,2)=3,StalkRsrvElms_brch(3,2,2)=4
  real(r8) :: HuskStrutElms_brch(3,2,2)=5,EarStrutElms_brch(3,2,2)=6
  real(r8) :: CanopyNonstElms_brch(3,2,2)=7,C4PhotoShootNonstC_brch(2,2)=8
  real(r8) :: CanopyNodulStrutElms_brch(3,2,2)=9,CanopyNodulNonstElms_brch(3,2,2)=10
  real(r8) :: GrainStrutElms_brch(3,2,2)=11,RootElms_pft(3,2)=12
 end type
 type pars
  integer :: ifoliar=1,inonfoliar=2,istalk=3,inonstruct=0
 end type
 type(morph) :: plt_morph
 type(site) :: plt_site
 type(chem) :: plt_soilchem
 type(biomass) :: plt_biom
 type(pars) :: pltpar
 integer :: iPlantCalendar_brch(10,1,1)=0,iPlantPhenolPattern_pft(1)=0,iPlantPhenolType_pft(1)=2
 real(r8) :: Reserve2GrainE(3)=0,PlantPopuLive_pft(1)=100,HourFailGrainFill_brch(1,1)=0
 real(r8) :: Hours4LeafOff_brch(1,1)=0,HourReq4LeafOff_brch(1,1)=100
 contains
 subroutine PrintInfo(msg)
 character(len=*),intent(in) :: msg
 end subroutine
''' + natural + '\n' + retain + '''
 subroutine advance_clock(I)
 integer,intent(in) :: I
 integer,parameter :: NB=1,NZ=1
''' + clock + '''
 end subroutine
end module
program test
 use fixture
 implicit none
 real(r8) :: before(3),after(3),saved(3,4),neighbors(3,4),seeds(3,2,2),roots(3,2),saved_hour
 integer :: m,organ,ne,h,habit,phen
 ! Distinct organ/element chemistry, each distribution summing to one.
 do organ=0,5
  do ne=1,3
   do m=1,4
    plt_soilchem%PlantElmAllocMat4Litr(ne,organ,m,:) = real(m+organ+ne,r8)/real(10+4*(organ+ne),r8)
   enddo
  enddo
 enddo
 seeds=plt_biom%GrainStrutElms_brch
 roots=plt_biom%RootElms_pft
 neighbors=plt_biom%StandDeadCompKElms_pft(:,:,2)
 before=total(1)
 call RetainAnnualShoot(1)
 after=total(1)
 if(any(abs(before-after)>1.e-12_r8))stop 1
 if(any(plt_biom%GrainStrutElms_brch/=seeds))stop 2
 if(any(plt_biom%RootElms_pft/=roots))stop 3
 if(any(plt_biom%StandDeadCompKElms_pft(:,:,2)/=neighbors))stop 4
 if(any(abs(sum(plt_biom%StandDeadCompKElms_pft(:,:,1),dim=2)-[110.5_r8,94.5_r8,94.5_r8])>1.e-12_r8))stop 5
 if(plt_morph%CanopyHeightDead_pft(1)/=.5_r8.or.plt_site%PlantPopuDead_pft(1)/=100)stop 6
 saved=plt_biom%StandDeadCompKElms_pft(:,:,1)
 call RetainAnnualShoot(1)
 if(any(plt_biom%StandDeadCompKElms_pft(:,:,1)/=saved))stop 7
 ! Before maturity, appreciable grain filling still resets the no-fill clock.
 iPlantCalendar_brch(ipltcal_SetSeedNumber,1,1)=100
 HourFailGrainFill_brch=167
 Reserve2GrainE=1
 call advance_clock(120)
 if(any(HourFailGrainFill_brch/=0))stop 8
 Reserve2GrainE=0
 do h=1,168
  call advance_clock(120)
 enddo
 if(iPlantCalendar_brch(ipltcal_EndSeedFill,1,1)/=120)stop 9
 ! Even large later grain transfers cannot postpone a recorded annual maturity.
 Reserve2GrainE=1
 do h=1,721
  call advance_clock(150)
 enddo
 if(Hours4LeafOff_brch(1,1)<=HourReq4LeafOff_brch(1,1))stop 10
 if(iPlantCalendar_brch(ipltcal_EndSeedFill,1,1)/=120)stop 11
 ! Crops and every perennial phenology retain their resettable no-fill clock.
 do habit=0,1
  do phen=0,3
   if(IsNaturalAnnual(habit,phen))cycle
   iPlantPhenolPattern_pft=habit
   iPlantPhenolType_pft=phen
   HourFailGrainFill_brch=500
   Hours4LeafOff_brch=0
   call advance_clock(151)
   if(any(HourFailGrainFill_brch/=0).or.any(Hours4LeafOff_brch/=0))stop 12
  enddo
 enddo
 print *, 'PASS attached residue C/N/P conservation, seeds/roots/neighbors, no duplicate transfer, annual clock and crop/perennial exclusions'
contains
 function total(nz)result(e)
 integer,intent(in) :: nz
 real(r8) :: e(3)
 e=sum(plt_biom%StandDeadCompKElms_pft(:,:,nz),dim=2) &
  +sum(plt_biom%LeafStrutElms_brch(:,:,nz)+plt_biom%PetolShethStrutElms_brch(:,:,nz) &
  +plt_biom%StalkStrutElms_brch(:,:,nz)+plt_biom%StalkRsrvElms_brch(:,:,nz) &
  +plt_biom%HuskStrutElms_brch(:,:,nz)+plt_biom%EarStrutElms_brch(:,:,nz) &
  +plt_biom%CanopyNonstElms_brch(:,:,nz)+plt_biom%CanopyNodulStrutElms_brch(:,:,nz) &
  +plt_biom%CanopyNodulNonstElms_brch(:,:,nz),dim=2)
 e(1)=e(1)+sum(plt_biom%C4PhotoShootNonstC_brch(:,nz))
 end function
end program
'''
    with tempfile.TemporaryDirectory(prefix='ecosim-annual-senescence-') as tmp:
        source = Path(tmp) / 'test.f90'
        source.write_text(fixture)
        exe = Path(tmp) / 'test.x'
        subprocess.run([args.fc, '-ffree-line-length-none', '-fcheck=all', '-finit-real=snan',
                        '-ffpe-trap=invalid,zero,overflow', str(source), '-o', str(exe)], check=True, cwd=tmp)
        subprocess.run([str(exe)], check=True, cwd=tmp)


if __name__ == '__main__':
    main()
