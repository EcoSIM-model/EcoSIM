program PlantChemRootFireTest
  ! Description:
  ! Verify that root C burned by fire carries root chemical off site from the
  ! layer that burned, and is not charged to the shoot: a plant with
  ! unchanged shoot C loses half of one layer's root structure, first all to
  ! combustion and then half to combustion and half to root litter. The
  ! removed and litter chemical follow the burned and litter C shares, the
  ! shoot chemical is kept, and chemical is conserved.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use EcoSiMParDataMod,   only: micpar,pltpar
  use InitAllocMod,       only: InitPlantMorphSize
  use PlantAPIData
  use ElmIDMod,           only: ielmc,iharvtyp_fire
  use TracerIDMod,        only: InitTracerIDs
  use PlantChemConfigMod, only: NumPlantChems, PlantChemGroup, PlantChemRemob, PlantChemMycoExch, &
                                PlantChemGrainFrac, PlantChemTSCF, ichem_immobile, ichemorg_leaf
  use PlantChemUptakeMod, only: SnapPlantChemCarriers, PlantChemTissueDynamics
  use abortutils,         only: iulog
  implicit none
  character(len=*), parameter :: subname='PlantChemRootFireTest'
  real(r8), parameter :: RootC0=20._r8        !root structural C in layer 1 before the fire, [g d-2]
  real(r8), parameter :: RootX0=10._r8        !root structural chemical in layer 1 before the fire, [g d-2]
  real(r8), parameter :: LeafX0=5._r8         !leaf chemical, [g d-2]
  real(r8), parameter :: tol=1.e-12_r8

  call micpar%Init()
  call InitPlantMorphSize()
  pltpar%JP1=1;pltpar%JZ1=2;pltpar%jroots=2
  pltpar%NumCanopyLayers1=2;pltpar%NumOfLeafAzimuthSectors=1;pltpar%NumOfSkyAzimuthSects1=1
  pltpar%NumLeafInclinationClasses1=1;pltpar%MaxNodesPerBranch1=2
  call InitTracerIDs(.false.)
  NumPlantChems=1
  PlantChemGroup(1)=ichem_immobile
  PlantChemRemob(1)=0._r8;PlantChemMycoExch(1)=0._r8;PlantChemGrainFrac(1)=0._r8;PlantChemTSCF(1)=1._r8
  call InitPlantAPIData()

  ! All burned: half the root structure in layer 1 goes to combustion.
  call BurnRoots(0.5_r8*RootC0,0._r8)
  call check('all-burned roots remove their share of root chemical', &
    abs(plt_rbgc%ChemRemov(1)-0.5_r8*RootX0)<tol*RootX0)
  call check('all-burned roots keep the rest',abs(plt_rbgc%RootChemStrut_rpvr(1,1,1,1)-0.5_r8*RootX0)<tol*RootX0)
  call check('all-burned roots send nothing to litter',sum(plt_rbgc%LitrfallChem_vr(1,:,:,:))<tol*RootX0)
  call check('root fire leaves shoot chemical alone', &
    abs(plt_biom%ShootChemOrg_pft(1,ichemorg_leaf,1)-LeafX0)<tol*LeafX0)

  ! Half burned, half to root litter.
  call BurnRoots(0.25_r8*RootC0,0.25_r8*RootC0)
  call check('removal follows the burned share',abs(plt_rbgc%ChemRemov(1)-0.25_r8*RootX0)<tol*RootX0)
  call check('litter follows the litter share', &
    abs(sum(plt_rbgc%LitrfallChem_vr(1,:,:,1))-0.25_r8*RootX0)<tol*RootX0)
  call check('chemical is conserved',abs(plt_rbgc%ChemRemov(1)+sum(plt_rbgc%LitrfallChem_vr(1,:,:,:)) &
    +sum(plt_rbgc%RootChemStrut_rpvr(1,:,:,:))+sum(plt_biom%ShootChemOrg_pft(1,:,:))-RootX0-LeafX0)<tol*RootX0)
  call check('mixed fire leaves shoot chemical alone', &
    abs(plt_biom%ShootChemOrg_pft(1,ichemorg_leaf,1)-LeafX0)<tol*LeafX0)

  write(iulog,*)'PlantChemRootFireTest passed'
contains
!------------------------------------------------------------------------------------------
  subroutine BurnRoots(BurnC,LitrC)
  ! Description:
  ! Set one plant with leaf C and root structural C in layer 1, record the
  ! carriers, remove BurnC+LitrC of that root C as a fire would (BurnC
  ! burned off site, LitrC to root litter in layer 1), and run the tissue
  ! chemical step.
  real(r8), intent(in) :: BurnC   !root C burned in layer 1, [g d-2 h-1]
  real(r8), intent(in) :: LitrC   !root C sent to litter in layer 1, [g d-2 h-1]
  character(len=*), parameter :: subname='BurnRoots'

  plt_site%NP=1;plt_site%NU=1;plt_site%NK=2;plt_site%MaxNumRootLays=2
  plt_morph%Myco_pft=1;plt_morph%NumStructuralRootAxes_pft=1;plt_morph%iPlantNfixType_pft=0
  plt_distb%iHarvstType_pft=iharvtyp_fire
  plt_biom%LeafStrutElms_brch=0._r8;plt_biom%PetolShethStrutElms_brch=0._r8
  plt_biom%StalkStrutElms_brch=0._r8;plt_biom%StalkRsrvElms_brch=0._r8
  plt_biom%HuskStrutElms_brch=0._r8;plt_biom%EarStrutElms_brch=0._r8
  plt_biom%GrainStrutElms_brch=0._r8;plt_biom%StandDeadStrutElms_pft=0._r8
  plt_biom%CanopyNonstElms_brch=0._r8;plt_biom%CanopyNodulStrutElms_brch=0._r8
  plt_biom%CanopyNodulNonstElms_brch=0._r8;plt_biom%SeasonalNonstElms_pft=0._r8
  plt_biom%RootMyco1stStrutElms_rpvr=0._r8;plt_biom%RootMediumStructElms_rpvr=0._r8
  plt_biom%RootMyco2ndStrutElms_rpvr=0._r8;plt_biom%RootMycoNonstElms_rpvr=0._r8
  plt_biom%RootNodulStrutElms_rpvr=0._r8;plt_biom%RootNodulNonstElms_rpvr=0._r8
  plt_biom%LeafStrutElms_brch(ielmc,1,1)=100._r8
  plt_biom%RootMyco2ndStrutElms_rpvr(ielmc,1,1,1,1)=RootC0
  plt_bgcr%RootShootExch_pvr=0._r8;plt_bgcr%LitrfallElms_pvr=0._r8
  plt_rbgc%ShootChemXylem_pft=0._r8
  plt_rbgc%RootChemNonst_rpvr=0._r8;plt_rbgc%RootChemStrut_rpvr=0._r8;plt_rbgc%RootChemNodul_pvr=0._r8
  plt_rbgc%RootChemStrut_rpvr(1,1,1,1)=RootX0
  plt_biom%ShootChem_pft=0._r8;plt_biom%ShootChemOrg_pft=0._r8
  plt_biom%ShootChemOrg_pft(1,ichemorg_leaf,1)=LeafX0
  plt_distb%PlantElmDistLoss_pft=0._r8;plt_distb%RootLost2Fire_pft=0._r8;plt_distb%RootLost2Fire_pvr=0._r8

  call SnapPlantChemCarriers(1)

  plt_biom%RootMyco2ndStrutElms_rpvr(ielmc,1,1,1,1)=RootC0-BurnC-LitrC
  plt_distb%RootLost2Fire_pvr(ielmc,1,1)=BurnC
  plt_distb%RootLost2Fire_pft(ielmc,1)=BurnC
  plt_distb%PlantElmDistLoss_pft(ielmc,1)=BurnC
  plt_bgcr%LitrfallElms_pvr(ielmc,1,1,1,1)=LitrC

  call PlantChemTissueDynamics(1)
  end subroutine BurnRoots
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
end program PlantChemRootFireTest
