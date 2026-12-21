"""Check natural-annual lodging, crop stubble and legacy residue C/N/P and geometry."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parents[1] / "f90src" / "Plant_bgc"


def fixture(crop_rate=None):
    math = (SOURCE / "PlantMathFuncMod.F90").read_text()
    growth = (SOURCE / "StandDeadTransformMod.F90").read_text()
    radiation = (SOURCE / "SurfaceRadiationMod.F90").read_text()
    functions = "\n".join(
        re.search(rf"  (?:logical|pure) function {name}\(.*?  end function {name}\b", math, re.S).group()
        for name in ("IsNaturalAnnual", "UsesAnnualLodging", "is_plant_woody_vascular")
    )
    rates = growth[growth.index("  real(r8), parameter :: StandingDeadKd_annual"):
                   growth.index("  real(r8) :: FallFraction")]
    functions += "\n" + re.search(
        r"  logical function IsHerbaceousCrop\(.*?  end function IsHerbaceousCrop\b", growth, re.S
    ).group()
    start = growth.index("    if(sum(StandDeadCompKElms_pft(ielmc,:,NZ))<=0._r8)")
    choose = growth[start:growth.index("    !     ACTIVATE DORMANT SEEDS", start)]
    transfer = re.search(r"    D6235: DO M=1,jsken.*?ENDDO D6235", growth, re.S).group()
    start = radiation.index("      if(ResidueKd(")
    geometry = radiation[start:radiation.index("      EffHeightDead ", start)]
    return f"""program check_lodging
  implicit none
  integer, parameter :: r8=kind(1.d0),iplt_annual=0,iphenotyp_evgreen=0,iplt_grasslike=1,iplt_bryophyte=0
  integer, parameter :: ncases=13
  integer, parameter :: jsken=4,NumPlantChemElms=3,ielmc=1,k_fine_comp=1,k_woody_comp=2
  real(r8), parameter :: PICON=acos(-1._r8)
  integer :: NZ,M,NE,hour,component
  ! Natural annuals at two temperatures, perennial grass, maize, woody perennial,
  ! bryophyte, soybean, evergreen perennial, deciduous woody annual, evergreen
  ! bryophyte, cold maize stubble and deep-rooted annual herbs at two temperatures.
  ! Soybean retains its secondary-growth flag; woody annuals remain excluded.
  integer :: GrowthHabit(ncases)=[0,0,1,0,1,0,0,1,0,0,0,0,0]
  integer :: PhenologyType(ncases)=[2,2,2,0,2,2,0,0,2,0,0,1,3]
  integer :: iPlantRootProfile_pft(ncases)=[1,1,1,1,2,0,2,1,2,0,1,2,2]
  integer :: iPlant2ndGrothPattern_pft(ncases)=[0,0,0,0,1,0,1,0,1,0,0,0,0]
  integer :: iPlantTurnoverPattern_pft(ncases)=[0,0,0,0,1,0,0,0,1,0,0,0,0]
  real(r8) :: fTCanopyGroth_pft(ncases)=[0._r8,1.8_r8,.5_r8,.5_r8,.5_r8,.5_r8,.5_r8,.5_r8,.5_r8,.5_r8,0._r8,0._r8,1.8_r8]
  real(r8) :: DeadHeight(ncases)=.8_r8,CanopyHeightLive_pft(ncases)=1.2_r8,CanopyHeightDead_pft(ncases)
  real(r8) :: StandDeadCompKElms_pft(3,4,ncases),LitrfallElms_pvr(3,4,2,0:0,ncases)=0._r8
  real(r8) :: StandDeadStrutElms_pft(3,ncases),StemSpecVolume_pft(ncases)=.001_r8,PlantPopuDead_pft(ncases)=100._r8
  real(r8) :: StandDeadSurfArea_pft(ncases),RSTK,initial(3,4),expected,area0,FallFraction,XFRE
  logical :: crop,lodges
  real(r8), parameter :: supplied_crop_rate={crop_rate if crop_rate is not None else '1.5814E-04'}_r8
  real(r8) :: CropStandingDeadKd(ncases)=supplied_crop_rate,InitialCropRate(ncases),ResidueKd(ncases)=-1._r8
{rates}
  initial=reshape([(real(M,r8),M=1,12)],[3,4])
  CropStandingDeadKd(7)=2._r8*supplied_crop_rate ! soybean can differ from maize
  InitialCropRate=CropStandingDeadKd
  StandDeadCompKElms_pft=spread(initial,3,ncases)
  area0=2*sqrt(PICON*.001_r8*sum(initial(1,:))*.8_r8*100._r8)
  do NZ=1,ncases
    crop=NZ==4.or.NZ==7.or.NZ==11
    if(IsHerbaceousCrop(GrowthHabit(NZ),PhenologyType(NZ),iPlantRootProfile_pft(NZ)).neqv.crop)error stop 'crop classification'
    lodges=NZ<=2.or.NZ>=12
    if(UsesAnnualLodging(GrowthHabit(NZ),PhenologyType(NZ),iPlantRootProfile_pft(NZ), &
       iPlant2ndGrothPattern_pft(NZ)).neqv.lodges)error stop 'natural annual herb classification'
    if(crop)CanopyHeightLive_pft(NZ)=0._r8 ! harvested crop, standing stubble remains
    component=merge(k_woody_comp,k_fine_comp,NZ==5.or.NZ==9)
    do hour=1,24*120
      ! A new crop/parameter selection cannot change the originating residue rate
      ! or raise existing stubble when its live canopy grows taller.
      if(crop.and.hour==48)then
        CropStandingDeadKd(NZ)=10._r8*supplied_crop_rate
        CanopyHeightLive_pft(NZ)=2._r8
      endif
{choose}
{transfer}
      StandDeadStrutElms_pft(:,NZ)=sum(StandDeadCompKElms_pft(:,:,NZ),dim=2)
      CanopyHeightDead_pft(NZ)=DeadHeight(NZ)
      associate(RootProfile => iPlantRootProfile_pft,SecondaryGrowth => iPlant2ndGrothPattern_pft)
{geometry}
      end associate
      if(lodges)then
        expected=.999_r8**hour
        if(abs(CanopyHeightDead_pft(NZ)-.8_r8*expected)>1.e-11_r8)error stop 'lodged height'
        if(abs(StandDeadSurfArea_pft(NZ)-area0*expected)>1.e-10_r8)error stop 'projected area'
      else if(crop)then
        expected=(1._r8-InitialCropRate(NZ)*fTCanopyGroth_pft(NZ))**hour
        if(ResidueKd(NZ)/=InitialCropRate(NZ))error stop 'crop origin rate changed'
        if(CanopyHeightDead_pft(NZ)/=.8_r8)error stop 'crop stubble height'
        if(abs(StandDeadSurfArea_pft(NZ)-area0*sqrt(expected))>1.e-10_r8)error stop 'crop stubble area'
      else
        expected=(1._r8-.5_r8*merge(1.5814e-5_r8,1.5814e-4_r8,NZ==5.or.NZ==9))**hour
        if(CanopyHeightDead_pft(NZ)/=1.2_r8)error stop 'legacy height'
      endif
      if(any(abs(StandDeadCompKElms_pft(:,:,NZ)-initial*expected)>1.e-10_r8))error stop 'standing CNP'
      if(any(abs(LitrfallElms_pvr(:,:,component,0,NZ)-initial*(1-expected))>1.e-10_r8))error stop 'litter CNP'
      if(any(LitrfallElms_pvr(:,:,3-component,0,NZ)/=0._r8))error stop 'wrong litter pool'
    enddo
  enddo
  print *, 'PASS 120 days,13 cohorts: grass/forb lodging,crop stubble,C/N/P,geometry and class exclusions'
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
        binary = source.with_suffix("")
        # Changing only the crop coefficient must affect maize/soybean stubble
        # without changing natural annuals, perennials, woody plants or bryophytes.
        for crop_rate in (None, "3.1628E-04"):
            source.write_text(fixture(crop_rate))
            subprocess.run([args.fc, "-ffree-line-length-none", "-fcheck=all", "-fdefault-real-8",
                            "-fdefault-double-8", str(source), "-o", str(binary)], cwd=directory, check=True)
            subprocess.run([str(binary)], cwd=directory, check=True)
