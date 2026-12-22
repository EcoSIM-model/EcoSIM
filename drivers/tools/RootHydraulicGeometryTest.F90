program RootHydraulicGeometryTest
  ! Description:
  ! Exercise legacy bottom overshoots, PFT isolation, primary C/N/P growth limits and canopy pressure-volume closure.
  use data_kind_mod, only: r8 => DAT_KIND_R8,yearIJ_type
  use EcoSiMParDataMod, only: micpar,pltpar
  use InitAllocMod, only: InitPlantMorphSize
  use PlantAPIData
  use TracerIDMod, only: InitTracerIDs
  use RootMod, only: RefreshRootHydraulicGeometry
  use PlantMathFuncMod, only: get_FDM,CanopyPressureFromWater,PrimaryRootGrowthLimit,SeedReserveEnvironment
  use UptakesMod, only: RestoreCanopyWaterPressure
  use EcoSIMCtrlMod, only: lcoarseroot,ldo_sp_mode
  use ElmIDMod, only: ielmc,iplt_annual,iplt_perennial,ipltcal_Emerge
  use DebugToolMod, only: PrintInfo
  use abortutils, only: iulog
  implicit none
  type(yearIJ_type) :: Clock
  real(r8) :: Depths(4),Pressure,Water,Limit,MassBefore(3),Bottom
  real(r8) :: DryMatter,SoilPressure(2),Weight
  integer :: I,Habit

  call micpar%Init()
  call InitPlantMorphSize()
  pltpar%JP1=2;pltpar%JZ1=2;pltpar%jroots=2
  pltpar%NumCanopyLayers1=2;pltpar%NumOfLeafAzimuthSectors=1;pltpar%NumOfSkyAzimuthSects1=1
  pltpar%NumLeafInclinationClasses1=1;pltpar%MaxNodesPerBranch1=2
  call InitTracerIDs(.false.)
  call InitPlantAPIData()
  Clock%year=2016;Clock%I=1;Clock%J=1
  plt_site%NU=1;plt_site%MaxNumRootLays=2;plt_site%ZERO=1.e-12_r8
  plt_site%CumSoilThickness_vr=[0._r8,.1_r8,.5_r8]
  plt_site%DLYR3=[.1_r8,.4_r8]
  plt_soilchem%SoilBulkDensity_vr=1._r8
  plt_morph%NumStructuralRootAxes_pft=1
  plt_site%PlantPopuLive_pft=1._r8
  plt_pheno%iPlantRootProfile_pft=1
  plt_pheno%iPlant2ndGrothPattern_pft=0
  plt_biom%RootElms_pft=1._r8;plt_biom%RootBiomCPerPlant_pft=1._r8
  MassBefore=plt_biom%RootElms_pft(:,2)
  Depths=[.499999_r8,.5_r8,.5000001_r8,.500655_r8]
  Bottom=.5_r8
  do Habit=iplt_annual,iplt_perennial
    plt_pheno%iPlantPhenolPattern_pft=Habit
    do I=1,size(Depths)
      plt_morph%Root1stDepz_raxes(:,2)=Depths(I)
      plt_morph%Root1stAxesTipDepz2Surf_pft(:,1)=123._r8
      plt_morph%Root1stLenLoc_rpvr(:,:,1)=456._r8
      plt_morph%Root1stXNumL_pvr(:,1)=789._r8
      call RefreshRootHydraulicGeometry(Clock,2)
      call check('roots remain connected at and beyond bottom',all(plt_morph%Root1stXNumL_pvr(:,2)>0._r8))
      call check('relative tip projects to soil bottom', &
        abs(plt_morph%Root1stAxesTipDepz2Surf_pft(1,2)-MIN(Bottom,Depths(I)))<1.e-12_r8)
      call check('tip layer is valid',plt_morph%NRoot1stTipLay_raxes(1,2)==2)
      call check('neighbor tip geometry retained',all(plt_morph%Root1stAxesTipDepz2Surf_pft(:,1)==123._r8))
      call check('neighbor local lengths retained',all(plt_morph%Root1stLenLoc_rpvr(:,:,1)==456._r8))
      call check('neighbor counts retained',all(plt_morph%Root1stXNumL_pvr(:,1)==789._r8))
      call check('geometry rebuild preserves C/N/P',all(plt_biom%RootElms_pft(:,2)==MassBefore))
      call check('legacy physical depth is retained',plt_morph%Root1stDepz_raxes(1,2)==Depths(I))
    enddo
  enddo
  plt_pheno%iPlantRootProfile_pft=2;plt_pheno%iPlant2ndGrothPattern_pft=1;lcoarseroot=.true.
  call RefreshRootHydraulicGeometry(Clock,2)
  call check('woody perennial bottom connection',all(plt_morph%Root1stXNumL_pvr(:,2)>0._r8))

  Limit=PrimaryRootGrowthLimit(.499_r8,.5_r8,.12_r8,10._r8,20._r8,.8_r8,.6_r8,.4_r8)
  call check('growth C fits remaining depth',abs(Limit/.4_r8*.6_r8*.8_r8/10._r8*20._r8-.001_r8)<1.e-12_r8)
  call check('bottom blocks positive growth consumption', &
    PrimaryRootGrowthLimit(.5_r8,.5_r8,.12_r8,10._r8,20._r8,.8_r8,.6_r8,.4_r8)==0._r8)
  do I=1,6
    Pressure=-10._r8**(I-3)
    Water=1.e-6_r8*100._r8/get_FDM(Pressure)
    call check('canopy pressure-volume round trip',abs(CanopyPressureFromWater(100._r8,Water)-Pressure) &
      <1.e-9_r8*MAX(1._r8,abs(Pressure)))
  enddo
  call check('zero water remains dry',CanopyPressureFromWater(100._r8,0._r8)==-5000._r8)
  call check('excess water is saturated',CanopyPressureFromWater(100._r8,1._r8)==0._r8)
  ldo_sp_mode=.false.
  plt_morph%MainBranchNum_pft=1
  plt_pheno%iPlantCalendar_brch=0
  plt_pheno%iPlantCalendar_brch(ipltcal_Emerge,1,2)=1
  plt_biom%CanopyLeafSheathC_pft=1._r8;plt_biom%CanopySapwoodC_pft=0._r8
  plt_morph%CanopyStemSurfArea_pft=0._r8;plt_morph%StemSpecVolume_pft=1.e-6_r8
  plt_ew%CanopyBiomWater_pft=0._r8;plt_ew%PSICanopy_pft=-.2_r8
  plt_ew%OrganOsmoPsi0pt_pft=-2._r8;plt_ew%TKC_pft=290._r8
  plt_biom%CanopyNonstOMConc_pft=0._r8
  SoilPressure=[-100._r8,-.1_r8]
  plt_morph%NGTopRootLayer_pft=[1,2]
  call RestoreCanopyWaterPressure(2,SoilPressure,DryMatter)
  call check('new seedling retains initialized pressure',plt_ew%PSICanopy_pft(2)==-.2_r8)
  call check('fallback does not create seedling water',plt_ew%CanopyBiomWater_pft(2)==0._r8)
  Water=1.e-6_r8/get_FDM(-.7_r8)
  plt_ew%CanopyBiomWater_pft(2)=Water
  call RestoreCanopyWaterPressure(2,SoilPressure,DryMatter)
  call check('established fallback pressure follows retained water',abs(plt_ew%PSICanopy_pft(2)+.7_r8)<1.e-10_r8)
  call check('established fallback preserves water',plt_ew%CanopyBiomWater_pft(2)==Water)
  plt_pheno%iPlantCalendar_brch(ipltcal_Emerge,1,2)=0
  call RestoreCanopyWaterPressure(2,SoilPressure,DryMatter)
  call check('buried seedling uses its seed layer despite dry surface',plt_ew%PSICanopy_pft(2)==-.1_r8)
  call check('seedling fallback does not alter neighboring PFT',plt_ew%PSICanopy_pft(1)==-.2_r8)
  Weight=SeedReserveEnvironment(.true.,20._r8,8._r8,1._r8,0._r8,0._r8)
  call check('warm wet seed mobilizes despite zero canopy turgor',Weight==1._r8)
  call check('seed mobilization tracks seed-zone water', &
    SeedReserveEnvironment(.true.,20._r8,8._r8,1._r8,-.75_r8,0._r8)==.5_r8)
  call check('dry seed retains reserves', &
    SeedReserveEnvironment(.true.,20._r8,8._r8,1._r8,-1.5_r8,1._r8)==0._r8)
  call check('cold seed retains reserves', &
    SeedReserveEnvironment(.true.,8._r8,8._r8,1._r8,0._r8,1._r8)==0._r8)
  call check('seed mobilization tracks seed-layer temperature response', &
    SeedReserveEnvironment(.true.,20._r8,8._r8,.4_r8,0._r8,1._r8)==.4_r8)
  call check('established plants and resprouts retain existing leafout weight', &
    SeedReserveEnvironment(.false.,0._r8,8._r8,0._r8,-100._r8,.37_r8)==.37_r8)
  write(iulog,*)'Root hydraulic geometry and canopy pressure-volume tests passed'
contains
!------------------------------------------------------------------------------------------
  subroutine check(Label,Condition)
    ! Description:
    ! Fail if a root-topology or canopy-inventory invariant is violated.
    character(len=*), intent(in) :: Label ! checked invariant [-]
    logical, intent(in) :: Condition ! true for a passing invariant [-]
    character(len=*), parameter :: subname='check'
    call PrintInfo('beg '//subname)
    if(.not.Condition)then
      write(iulog,*)Label
      error stop 1
    endif
    call PrintInfo('end '//subname)
  end subroutine check
end program RootHydraulicGeometryTest
