"""Exercise the hourly standing-residue and radiation calculations with fixed cohorts."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parents[1] / "f90src" / "Plant_bgc"


def fixture():
    math = (SOURCE / "PlantMathFuncMod.F90").read_text()
    growth = (SOURCE / "GrosubsMod.F90").read_text()
    radiation = (SOURCE / "SurfaceRadiationMod.F90").read_text()
    functions = "\n".join(
        re.search(rf"  (?:logical|pure) function {name}\(.*?  end function {name}\b", math, re.S).group()
        for name in ("IsNaturalAnnual", "UsesAnnualLodging", "is_plant_woody_vascular")
    )
    rates = growth[growth.index("  real(r8), parameter :: StandingDeadKd_annual"):
                   growth.index("  real(r8) :: FallFraction")]
    start = growth.index("    if(UsesAnnualLodging(")
    choose = growth[start:growth.index("    !     ACTIVATE DORMANT SEEDS", start)]
    transfer = re.search(r"    D6235: DO M=1,jsken.*?ENDDO D6235", growth, re.S).group()
    start = radiation.index("      if(UsesAnnualLodging(")
    geometry = radiation[start:radiation.index("      EffHeightDead ", start)]
    return f"""program check_lodging
  implicit none
  integer, parameter :: r8=kind(1.d0),iplt_annual=0,iphenotyp_evgreen=0,iplt_grasslike=1
  integer, parameter :: jsken=4,NumPlantChemElms=3,ielmc=1,k_fine_comp=1,k_woody_comp=2
  real(r8), parameter :: PICON=acos(-1._r8)
  integer :: NZ,M,NE,hour,component
  ! Two temperatures for natural annuals, then perennial grass, annual crop, woody and bryophyte.
  integer :: GrowthHabit(6)=[0,0,1,0,1,0], PhenologyType(6)=[2,2,2,0,2,2]
  integer :: iPlantRootProfile_pft(6)=[1,1,1,1,2,0], iPlant2ndGrothPattern_pft(6)=[0,0,0,0,1,0]
  integer :: iPlantTurnoverPattern_pft(6)=[0,0,0,0,1,0]
  real(r8) :: fTCanopyGroth_pft(6)=[0._r8,1.8_r8,.5_r8,.5_r8,.5_r8,.5_r8]
  real(r8) :: DeadHeight(6)=.8_r8,CanopyHeightLive_pft(6)=1.2_r8,CanopyHeightDead_pft(6)
  real(r8) :: StandDeadCompKElms_pft(3,4,6),LitrfallElms_pvr(3,4,2,0:0,6)=0._r8
  real(r8) :: StandDeadStrutElms_pft(3,6),StemSpecVolume_pft(6)=.001_r8,PlantPopuDead_pft(6)=100._r8
  real(r8) :: StandDeadSurfArea_pft(6),RSTK,initial(3,4),expected,area0,FallFraction,XFRE
{rates}
  initial=reshape([(real(M,r8),M=1,12)],[3,4])
  StandDeadCompKElms_pft=spread(initial,3,6)
  area0=2*sqrt(PICON*.001_r8*sum(initial(1,:))*.8_r8*100._r8)
  do NZ=1,6
    component=merge(k_woody_comp,k_fine_comp,NZ==5)
    do hour=1,24*120
{choose}
{transfer}
      StandDeadStrutElms_pft(:,NZ)=sum(StandDeadCompKElms_pft(:,:,NZ),dim=2)
      CanopyHeightDead_pft(NZ)=DeadHeight(NZ)
      associate(RootProfile => iPlantRootProfile_pft)
{geometry}
      end associate
      if(NZ<=2)then
        expected=.999_r8**hour
        if(abs(CanopyHeightDead_pft(NZ)-.8_r8*expected)>1.e-11_r8)error stop 'lodged height'
        if(abs(StandDeadSurfArea_pft(NZ)-area0*expected)>1.e-10_r8)error stop 'projected area'
      else
        expected=(1._r8-.5_r8*merge(1.5814e-5_r8,1.5814e-4_r8,NZ==5))**hour
        if(CanopyHeightDead_pft(NZ)/=1.2_r8)error stop 'legacy height'
      endif
      if(any(abs(StandDeadCompKElms_pft(:,:,NZ)-initial*expected)>1.e-10_r8))error stop 'standing CNP'
      if(any(abs(LitrfallElms_pvr(:,:,component,0,NZ)-initial*(1-expected))>1.e-10_r8))error stop 'litter CNP'
      if(any(LitrfallElms_pvr(:,:,3-component,0,NZ)/=0._r8))error stop 'wrong litter pool'
    enddo
  enddo
  print *, 'PASS 120 days of lodging, radiation geometry, C/N/P transfers and plant-class exclusions'
contains
{functions}
  subroutine PrintInfo(message)
    character(*),intent(in) :: message
  end subroutine PrintInfo
end program check_lodging
"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fc", default=os.environ.get("FC", "gfortran"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "lodging.f90"
        source.write_text(fixture())
        binary = source.with_suffix("")
        subprocess.run([args.fc, "-ffree-line-length-none", "-fcheck=all", "-fdefault-real-8",
                        "-fdefault-double-8", str(source), "-o", str(binary)], cwd=directory, check=True)
        subprocess.run([str(binary)], cwd=directory, check=True)
