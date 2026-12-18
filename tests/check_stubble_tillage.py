"""Compile production stubble/tillage procedures and check transfer and geometry budgets."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile

SOURCE = Path(__file__).resolve().parents[1] / 'f90src'


def procedure(text, name):
    return re.search(r'  (?:logical function|pure function|function|subroutine) ' + name +
                     r'\(.*?  end (?:function|subroutine) ' + name + r'\b', text, re.S | re.I).group()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fc', default=os.environ.get('FC', 'gfortran'))
    args = parser.parse_args()
    stubble = (SOURCE / 'Plant_bgc/StandDeadTransformMod.F90').read_text()
    tillage = (SOURCE / 'Plant_bgc/PlantDisturbByTillageMod.F90').read_text()
    math = (SOURCE / 'Plant_bgc/PlantMathFuncMod.F90').read_text()
    bodies = '\n'.join(procedure(stubble, name) for name in
                       ('IsHerbaceousCrop', 'HasCropStubble', 'ApplyCropStubbleTillage'))
    bodies += '\n' + procedure(tillage, 'RemoveBiomByTillage')
    bodies += '\n' + procedure(math, 'CanopyStemThermalCarbon')
    bodies += '\n' + procedure(math, 'is_plant_woody_vascular')
    capacity = re.search(r'  VHeatCapCanopyPrev\s*=.*?(?=  !\n  !     TERMINATE BRANCHES)',
                         tillage, re.S).group()
    fixture = '''module fixture
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
 integer,parameter :: r8=kind(1.d0),jsken=4,NumPlantChemElms=3,ielmc=1
 integer,parameter :: iplt_annual=0,iphenotyp_evgreen=0,iplt_bryophyte=0,iFalse=0,jharvtyp_terminate=1
 integer,parameter :: MaxNumRootAxes=2,iulog=6
 real(r8),parameter :: PICON=acos(-1._r8),cpo=2.496_r8,cpw=4.19_r8,cps=1.9274_r8
 type yearIJ_type
  integer :: I=100,J=12
 end type
 type phenology
  integer :: iPlantPhenolPattern_pft(4)=[0,0,1,1],iPlantPhenolType_pft(4)=[0,0,1,1]
  integer :: iPlantRootProfile_pft(4)=[1,2,2,2],iPlant2ndGrothPattern_pft(4)=[0,1,1,1]
  integer :: iPlantTurnoverPattern_pft(4)=0
  integer :: isPlantRootAlive_pft(4)=0,isPlantShootAlive_pft(4)=0,iPlantStateLive_pft(4)=0
 end type
 type morphology
  real(r8) :: CanopyHeightDead_pft(4)=.4_r8,StandDeadSurfArea_pft(4)=0._r8
  real(r8) :: StemSpecVolume_pft(4)=1.e-3_r8,StubbleTurnoverKd_pft(4)=[2.e-4_r8,6.e-4_r8,-1._r8,2.e-4_r8]
  integer :: NumStructuralRootAxes_pft(4)=2
  real(r8) :: RootSegBaseDepth_raxes(2,4)=.1_r8,Root1stDepz_raxes(2,4)=.5_r8
 end type
 type biomass
  real(r8) :: StandDeadCompKElms_pft(3,4,4)=0._r8,StandDeadStrutElms_pft(3,4)=0._r8
 end type
 type site
  integer :: NP0=4,NP=2,iYearCurrent=2002
  real(r8) :: SolarNoonHour_col=12._r8,PlantPopuDead_pft(4)=10._r8
  real(r8) :: PlantPopuLive_pft(4)=0._r8,PPX_pft(4)=0._r8
 end type
 type disturbance
  integer :: iSoilDisturbType_col=5,iDayPlanting_pft(4)=50,iYearPlanting_pft(4)=2002
  integer :: iDayPlantHarvest_pft(4)=0,iYearPlantHarvest_pft(4)=0,jHarvstType_pft(4)=0
  real(r8) :: DCORP=.1_r8,XCORP=.5_r8
 end type
 type parameters
  integer :: k_fine_comp=1
 end type
 type energy
  real(r8) :: VHeatCapCanopy_pft(4)=0._r8,TKC_pft(4)=[280._r8,285._r8,290._r8,295._r8]
  real(r8) :: WatHeldOnCanopy_pft(4)=0._r8,SnowOnCanopy_pft(4)=0._r8
  real(r8) :: TilledStubbleLitterC_col=0._r8,TilledStubbleHeat_col=0._r8
 end type
 type rates
  real(r8) :: LitrfallElms_pvr(3,4,2,0:0,4)=0._r8
 end type
 type(phenology) :: plt_pheno
 type(morphology) :: plt_morph
 type(biomass) :: plt_biom
 type(site) :: plt_site
 type(disturbance) :: plt_distb
 type(parameters) :: pltpar
 type(energy) :: plt_ew
 type(rates) :: plt_bgcr
 integer :: ShootCalls=0,RootCalls=0
 contains
 subroutine PrintInfo(message)
  character(*),intent(in) :: message
 end subroutine
 subroutine endrun(message,line)
  character(*),intent(in) :: message
  integer,intent(in) :: line
  print *,message,line
  error stop 'invalid geometry'
 end subroutine
 real(r8) function gOC_to_m3_OM(carbon)
  real(r8),intent(in) :: carbon
  gOC_to_m3_OM=1.e-6_r8*max(0._r8,carbon)/(.5_r8*1.3_r8)
 end function
 subroutine RemoveShootByTillage(yearIJ,NZ,XHVST)
  type(yearIJ_type),intent(in) :: yearIJ
  integer,intent(in) :: NZ
  real(r8),intent(in) :: XHVST
  real(r8) :: VHeatCapCanopyPrev,RetainedCapacity
  ShootCalls=ShootCalls+1
  associate(VHeatCapCanopy_pft=>plt_ew%VHeatCapCanopy_pft,Standing=>plt_biom%StandDeadCompKElms_pft, &
   DeadArea=>plt_morph%StandDeadSurfArea_pft,StemVolume=>plt_morph%StemSpecVolume_pft, &
   InterceptedWater=>plt_ew%WatHeldOnCanopy_pft,InterceptedSnow=>plt_ew%SnowOnCanopy_pft)
''' + capacity + '''
  end associate
 end subroutine
 subroutine RemoveRootsByTillage(yearIJ,NZ,XHVST)
  type(yearIJ_type),intent(in) :: yearIJ
  integer,intent(in) :: NZ
  real(r8),intent(in) :: XHVST
  RootCalls=RootCalls+1
 end subroutine
''' + bodies + '''
 subroutine reset()
  integer :: nz,ne,m
  real(r8) :: radius
  plt_pheno=phenology();plt_morph=morphology();plt_biom=biomass();plt_site=site()
  plt_distb=disturbance();plt_ew=energy();plt_bgcr=rates();ShootCalls=0;RootCalls=0
  do nz=1,4
   do m=1,4
    do ne=1,3
     plt_biom%StandDeadCompKElms_pft(ne,m,nz)=10._r8*nz/ne
    enddo
   enddo
   plt_biom%StandDeadStrutElms_pft(:,nz)=sum(plt_biom%StandDeadCompKElms_pft(:,:,nz),dim=2)
   radius=sqrt(plt_morph%StemSpecVolume_pft(nz)*plt_biom%StandDeadStrutElms_pft(1,nz)/(PICON*.4_r8*10._r8))
   plt_morph%StandDeadSurfArea_pft(nz)=2._r8*PICON*radius*.4_r8*10._r8
   plt_ew%VHeatCapCanopy_pft(nz)=5._r8+cpo*gOC_to_m3_OM(CanopyStemThermalCarbon( &
    plt_biom%StandDeadStrutElms_pft(1,nz),plt_morph%StandDeadSurfArea_pft(nz),1.e-3_r8))
  enddo
 end subroutine
end module
program test
 use fixture
 implicit none
 type(yearIJ_type) :: clock
 integer :: n,nz,code
 real(r8) :: f,remaining,before(3,4,4),area(4),oldenergy,water(4),snow(4),capacity,expected,wetcapacity
 do n=0,2
  call reset();f=.5_r8*n;remaining=1._r8-f;plt_distb%XCORP=remaining
  before=plt_biom%StandDeadCompKElms_pft;area=plt_morph%StandDeadSurfArea_pft
  oldenergy=sum(plt_ew%VHeatCapCanopy_pft*plt_ew%TKC_pft)
  water=plt_ew%WatHeldOnCanopy_pft;snow=plt_ew%SnowOnCanopy_pft
  call ApplyCropStubbleTillage(clock)
  do nz=1,4
   expected=remaining
   if(nz==3)expected=1._r8 ! woody perennial, no crop-origin residue
   if(any(abs(plt_biom%StandDeadCompKElms_pft(:,:,nz)-expected*before(:,:,nz))>1.e-12_r8))error stop 'standing CNP'
   if(any(abs(plt_bgcr%LitrfallElms_pvr(:,:,1,0,nz)-(1._r8-expected)*before(:,:,nz))>1.e-12_r8))error stop 'litter CNP'
   if(any(plt_bgcr%LitrfallElms_pvr(:,:,2,0,nz)/=0._r8))error stop 'wrong complex'
   if(abs(plt_morph%StandDeadSurfArea_pft(nz)-area(nz)*expected)>1.e-12_r8)error stop 'area'
   if(plt_site%PlantPopuDead_pft(nz)/=10._r8*expected)error stop 'population'
   if(expected==0._r8)then
    if(plt_morph%CanopyHeightDead_pft(nz)/=0._r8.or.plt_morph%StubbleTurnoverKd_pft(nz)/=-1._r8)error stop 'cleared residue'
   else
    if(plt_morph%CanopyHeightDead_pft(nz)/=.4_r8)error stop 'surviving height'
   endif
  enddo
  if(abs(sum(plt_ew%VHeatCapCanopy_pft*plt_ew%TKC_pft)+plt_ew%TilledStubbleHeat_col-oldenergy)>1.e-11_r8)error stop 'heat'
  if(any(water/=plt_ew%WatHeldOnCanopy_pft).or.any(snow/=plt_ew%SnowOnCanopy_pft))error stop 'water changed'
  if(abs(plt_ew%TilledStubbleLitterC_col-f*(40._r8+80._r8+160._r8))>1.e-12_r8)error stop 'dry C flag'
 enddo
 do code=0,24
  if(code>=1.and.code<=20)cycle
  call reset();plt_distb%iSoilDisturbType_col=code;before=plt_biom%StandDeadCompKElms_pft
  call ApplyCropStubbleTillage(clock)
  if(any(before/=plt_biom%StandDeadCompKElms_pft))error stop 'non-tillage event'
 enddo
 call reset();before=plt_biom%StandDeadCompKElms_pft;clock%J=11
 call ApplyCropStubbleTillage(clock)
 if(any(before/=plt_biom%StandDeadCompKElms_pft))error stop 'wrong hour'
 clock%J=12;plt_distb%DCORP=0._r8
 call ApplyCropStubbleTillage(clock)
 if(any(before/=plt_biom%StandDeadCompKElms_pft))error stop 'zero depth'
 ! Actual live-tillage caller must not halve existing stubble population twice.
 call reset();plt_site%PlantPopuLive_pft=10._r8;plt_site%PPX_pft=10._r8
 capacity=plt_ew%VHeatCapCanopy_pft(1)-5._r8
 call RemoveBiomByTillage(clock,1)
 if(plt_site%PlantPopuDead_pft(1)/=10._r8.or.plt_site%PlantPopuLive_pft(1)/=5._r8)error stop 'live/stubble populations'
 if(abs(plt_ew%VHeatCapCanopy_pft(1)-(2.5_r8+capacity))>1.e-12_r8)error stop 'live removal lost dead heat'
 call ApplyCropStubbleTillage(clock)
 if(plt_site%PlantPopuDead_pft(1)/=5._r8)error stop 'double population reduction'
 if(abs(plt_ew%VHeatCapCanopy_pft(1)-(2.5_r8+.5_r8*capacity))>1.e-12_r8)error stop 'thermal double removal'
 ! Intercepted phases keep their actual water and heat until normal unloading.
 call reset();plt_site%PlantPopuLive_pft=10._r8
 capacity=plt_ew%VHeatCapCanopy_pft(1)-5._r8
 plt_ew%WatHeldOnCanopy_pft(1)=.01_r8;plt_ew%SnowOnCanopy_pft(1)=.02_r8
 wetcapacity=cpw*.01_r8+cps*.02_r8
 plt_ew%VHeatCapCanopy_pft(1)=plt_ew%VHeatCapCanopy_pft(1)+wetcapacity
 call RemoveBiomByTillage(clock,1)
 call ApplyCropStubbleTillage(clock)
 if(abs(plt_ew%VHeatCapCanopy_pft(1)-(2.5_r8+.5_r8*capacity+wetcapacity))>1.e-12_r8)error stop 'interception heat lost'
 if(plt_ew%WatHeldOnCanopy_pft(1)/=.01_r8.or.plt_ew%SnowOnCanopy_pft(1)/=.02_r8)error stop 'interception mass lost'
 ! First-slot protection for live crop under type-2 tillage must not protect old stubble.
 call reset();plt_site%PlantPopuLive_pft=10._r8;plt_distb%iSoilDisturbType_col=15
 call RemoveBiomByTillage(clock,1)
 call ApplyCropStubbleTillage(clock)
 if(plt_site%PlantPopuLive_pft(1)/=10._r8.or.plt_site%PlantPopuDead_pft(1)/=5._r8)error stop 'first slot'
 ! Planting-day protection applies to the new live cohort, not old residue.
 call reset();plt_site%PlantPopuLive_pft=10._r8;plt_distb%iDayPlanting_pft=clock%I
 call RemoveBiomByTillage(clock,1)
 call ApplyCropStubbleTillage(clock)
 if(plt_site%PlantPopuLive_pft(1)/=10._r8.or.plt_site%PlantPopuDead_pft(1)/=5._r8)error stop 'planting day'
 print *, 'PASS stubble tillage: C/N/P, partial/full collapse, geometry, heat, live/dead/fallow slots and event exclusions'
end program
'''
    with tempfile.TemporaryDirectory(prefix='ecosim-stubble-tillage-') as tmp:
        path = Path(tmp) / 'check.f90'
        path.write_text(fixture)
        exe = path.with_suffix('.x')
        subprocess.run([args.fc, '-cpp', '-ffree-line-length-none', '-fcheck=all', str(path), '-o', str(exe)],
                       cwd=tmp, check=True)
        subprocess.run([str(exe)], cwd=tmp, check=True)


if __name__ == '__main__':
    main()
