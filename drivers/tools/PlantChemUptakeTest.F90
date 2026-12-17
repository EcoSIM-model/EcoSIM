program PlantChemUptakeTest
  ! Description:
  ! Verify passive root uptake and xylem transport of plant chemicals:
  ! uptake equals water uptake times soil-solution concentration times TSCF,
  ! is capped by the dissolved mass and shared among roots, excludes
  ! ineligible plants and water release, and conserves mass between the soil
  ! uptake total and the root and shoot pools.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use EcoSiMParDataMod,   only: micpar,pltpar
  use InitAllocMod,       only: InitPlantMorphSize
  use PlantAPIData
  use TracerIDMod,        only: InitTracerIDs
  use PlantChemConfigMod, only: NumPlantChems, PlantChemTSCF
  use PlantChemUptakeMod, only: PlantChemUptake
  use abortutils,         only: iulog
  implicit none
  character(len=*), parameter :: subname='PlantChemUptakeTest'
  logical  :: Live(2)
  real(r8) :: Expected,UptkTot,PoolTot
  real(r8), parameter :: WatUptk=0.01_r8      !root water uptake per root population, [m3 d-2 h-1]
  real(r8), parameter :: RootWat=0.001_r8     !root aqueous volume, [m3 d-2]
  real(r8), parameter :: SoilWat=0.2_r8       !soil micropore water in layer 2, [m3 d-2]
  real(r8), parameter :: DryWat=0.005_r8      !soil micropore water in layer 1, below the hour's water uptake, [m3 d-2]
  real(r8), parameter :: tol=1.e-12_r8
  integer  :: ic

  call micpar%Init()
  call InitPlantMorphSize()
  pltpar%JP1=2;pltpar%JZ1=2;pltpar%jroots=2
  pltpar%NumCanopyLayers1=2;pltpar%NumOfLeafAzimuthSectors=1;pltpar%NumOfSkyAzimuthSects1=1
  pltpar%NumLeafInclinationClasses1=1;pltpar%MaxNodesPerBranch1=2
  call InitTracerIDs(.false.)
  NumPlantChems=2
  PlantChemTSCF(1)=0.5_r8; PlantChemTSCF(2)=1._r8
  call InitPlantAPIData()

  plt_site%NP=2;plt_site%NU=1;plt_site%NK=2;plt_site%ZEROS=1.e-12_r8
  plt_morph%Myco_pft=2
  plt_morph%RootVH2O_pvr=RootWat
  plt_soilchem%VLWatMicP_vr=SoilWat
  plt_soilchem%VLWatMicP_vr(1)=DryWat               !demand exceeds supply in layer 1
  plt_ew%RPlantRootH2OUptk_pvr=-WatUptk
  plt_ew%RPlantRootH2OUptk_pvr(2,2,1)=WatUptk         !release from one root population
  plt_soilchem%SoilChemDisol_vr(1,:)=1._r8
  plt_soilchem%SoilChemDisol_vr(2,:)=1.e-6_r8
  Live=[.true.,.false.]
  plt_rbgc%RootChemNonst_rpvr=0._r8;plt_biom%ShootChem_pft=0._r8

  call PlantChemUptake(Live)

  Expected=WatUptk*(1._r8/SoilWat)*PlantChemTSCF(1)
  call check('uptake is water times concentration times TSCF', &
    abs(plt_rbgc%RootChemUptk_pvr(1,1,2,1)-Expected)<tol*Expected)
  call check('water release takes up nothing',plt_rbgc%RootChemUptk_pvr(1,2,2,1)==0._r8)
  call check('ineligible plant takes up nothing',all(plt_rbgc%RootChemUptk_pvr(:,:,:,2)==0._r8))
  call check('limited supply is fully taken',all(abs(plt_rbgc%RootChemUptk_vr(:,1) &
    -plt_soilchem%SoilChemDisol_vr(:,1))<tol*plt_soilchem%SoilChemDisol_vr(:,1)))
  call check('limited supply is shared by demand', &
    abs(plt_rbgc%RootChemUptk_pvr(1,1,1,1)-plt_rbgc%RootChemUptk_pvr(1,2,1,1))<tol)
  call check('layer total sums root populations', &
    abs(plt_rbgc%RootChemUptk_vr(1,2)-sum(plt_rbgc%RootChemUptk_pvr(1,:,2,:)))<tol)
  Expected=Expected*(1._r8-WatUptk/(RootWat+WatUptk))
  call check('xylem leaves root sap at the implicit fraction', &
    abs(plt_rbgc%RootChemNonst_rpvr(1,1,2,1)-Expected)<tol*Expected)
  call check('root pools stay nonnegative',all(plt_rbgc%RootChemNonst_rpvr>=0._r8))
  DO ic=1,NumPlantChems
    UptkTot=sum(plt_rbgc%RootChemUptk_vr(ic,:))
    PoolTot=sum(plt_rbgc%RootChemNonst_rpvr(ic,:,:,:))+sum(plt_biom%ShootChem_pft(ic,:))
    call check('uptake equals root plus shoot gain',abs(UptkTot-PoolTot)<tol*UptkTot)
    call check('shoot gain equals xylem flux', &
      abs(sum(plt_biom%ShootChem_pft(ic,:))-sum(plt_rbgc%ShootChemXylem_pft(ic,:)))<tol*UptkTot)
  ENDDO

  ! No water uptake: no chemical moves, and existing pools are kept.
  plt_ew%RPlantRootH2OUptk_pvr=0._r8
  PoolTot=sum(plt_rbgc%RootChemNonst_rpvr)+sum(plt_biom%ShootChem_pft)
  call PlantChemUptake(Live)
  call check('no water uptake moves nothing',all(plt_rbgc%RootChemUptk_pvr==0._r8) &
    .and.all(plt_rbgc%ShootChemXylem_pft==0._r8))
  call check('pools kept without water uptake', &
    abs(sum(plt_rbgc%RootChemNonst_rpvr)+sum(plt_biom%ShootChem_pft)-PoolTot)<tol*PoolTot)

  write(iulog,*)'PlantChemUptakeTest passed'
contains
!------------------------------------------------------------------------------------------
  subroutine check(label,ok)
  ! Description:
  ! Stop with a nonzero status when a test condition fails.
  character(len=*), intent(in) :: label   !test description, [-]
  logical, intent(in) :: ok               !test outcome, [-]
  if(.not.ok)then
    write(iulog,*)'FAILED: ',label
    error stop 1
  endif
  end subroutine check
end program PlantChemUptakeTest
