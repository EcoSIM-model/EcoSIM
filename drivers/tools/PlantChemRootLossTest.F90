program PlantChemRootLossTest
  ! Description:
  ! Verify where root and root nodule chemical goes when one layer's roots
  ! lose C, for an immobile chemical and an N-like chemical with
  ! remobilization: root C burned by fire carries root chemical off site
  ! from that layer and is not charged to the shoot; the N-like chemical
  ! keeps its remobilized share of the litter-bound export of root and
  ! nodule structure in the root nonstructural pool, but not of the burned
  ! share, and not when no live root C is left in the layer; and chemical
  ! is conserved.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use EcoSiMParDataMod,   only: micpar,pltpar
  use InitAllocMod,       only: InitPlantMorphSize
  use PlantAPIData
  use ElmIDMod,           only: ielmc,iharvtyp_fire,in2fixtyp_root_fast,ipltroot
  use TracerIDMod,        only: InitTracerIDs
  use PlantChemConfigMod, only: NumPlantChems, PlantChemGroup, PlantChemRemob, PlantChemMycoExch, &
                                PlantChemGrainFrac, PlantChemTSCF, ichem_immobile, ichem_nlike, ichemorg_leaf
  use PlantChemUptakeMod, only: SnapPlantChemCarriers, PlantChemTissueDynamics
  use abortutils,         only: iulog
  implicit none
  character(len=*), parameter :: subname='PlantChemRootLossTest'
  integer,  parameter :: iI=1,iS=2            !immobile and N-like chemical indices, [-]
  real(r8), parameter :: RootC0=20._r8        !root structural C in layer 1 before the loss, [g d-2]
  real(r8), parameter :: NodC0=4._r8          !root nodule structural C in layer 1 before the loss, [g d-2]
  real(r8), parameter :: RootX0=10._r8        !root structural chemical in layer 1 before the loss, [g d-2]
  real(r8), parameter :: NodX0=2._r8          !root nodule chemical in layer 1 before the loss, [g d-2]
  real(r8), parameter :: LeafX0=5._r8         !leaf chemical, [g d-2]
  real(r8), parameter :: Remob=0.5_r8         !N-like remobilized fraction, [-]
  real(r8), parameter :: tol=1.e-12_r8
  integer :: ic

  call micpar%Init()
  call InitPlantMorphSize()
  pltpar%JP1=1;pltpar%JZ1=2;pltpar%jroots=2
  pltpar%NumCanopyLayers1=2;pltpar%NumOfLeafAzimuthSectors=1;pltpar%NumOfSkyAzimuthSects1=1
  pltpar%NumLeafInclinationClasses1=1;pltpar%MaxNodesPerBranch1=2
  call InitTracerIDs(.false.)
  NumPlantChems=2
  PlantChemGroup(iI)=ichem_immobile;PlantChemGroup(iS)=ichem_nlike
  PlantChemRemob=0._r8;PlantChemRemob(iS)=Remob
  PlantChemMycoExch=0._r8;PlantChemGrainFrac=0._r8;PlantChemTSCF=1._r8
  call InitPlantAPIData()

  ! All burned: half the root structure in layer 1 goes to combustion.
  call LoseRootC(0.5_r8*RootC0,0._r8,0._r8)
  DO ic=iI,iS
    call check('all-burned roots remove their share of root chemical', &
      abs(plt_rbgc%ChemRemov(ic)-0.5_r8*RootX0)<tol*RootX0)
    call check('all-burned roots send nothing to litter',sum(plt_rbgc%LitrfallChem_vr(ic,:,:,:))<tol*RootX0)
    call check('root fire leaves shoot chemical alone', &
      abs(plt_biom%ShootChemOrg_pft(ic,ichemorg_leaf,1)-LeafX0)<tol*LeafX0)
    call check('chemical is conserved',Conserved(ic))
  ENDDO
  call check('all-burned roots keep the rest',abs(plt_rbgc%RootChemStrut_rpvr(iI,1,1,1)-0.5_r8*RootX0)<tol*RootX0)
  call check('burned N-like chemical is not remobilized',plt_rbgc%RootChemNonst_rpvr(iS,1,1,1)<tol*RootX0)

  ! Half burned, half to root litter.
  call LoseRootC(0.25_r8*RootC0,0.25_r8*RootC0,0._r8)
  call check('removal follows the burned share',abs(plt_rbgc%ChemRemov(iI)-0.25_r8*RootX0)<tol*RootX0)
  call check('litter follows the litter share', &
    abs(sum(plt_rbgc%LitrfallChem_vr(iI,:,:,1))-0.25_r8*RootX0)<tol*RootX0)
  call check('N-like removal is not remobilized',abs(plt_rbgc%ChemRemov(iS)-0.25_r8*RootX0)<tol*RootX0)
  call check('N-like root litter keeps the remobilized share', &
    abs(sum(plt_rbgc%LitrfallChem_vr(iS,:,:,1))-(1._r8-Remob)*0.25_r8*RootX0)<tol*RootX0)
  call check('remobilized root chemical joins the root nonstructural pool', &
    abs(plt_rbgc%RootChemNonst_rpvr(iS,1,1,1)-Remob*0.25_r8*RootX0)<tol*RootX0)
  DO ic=iI,iS
    call check('chemical is conserved',Conserved(ic))
    call check('mixed fire leaves shoot chemical alone', &
      abs(plt_biom%ShootChemOrg_pft(ic,ichemorg_leaf,1)-LeafX0)<tol*LeafX0)
  ENDDO

  ! Half the nodule structure to litter.
  call LoseRootC(0._r8,0._r8,0.5_r8*NodC0)
  call check('immobile nodule chemical follows nodule litter', &
    abs(sum(plt_rbgc%LitrfallChem_vr(iI,:,:,1))-0.5_r8*NodX0)<tol*NodX0)
  call check('N-like nodule litter keeps the remobilized share', &
    abs(sum(plt_rbgc%LitrfallChem_vr(iS,:,:,1))-(1._r8-Remob)*0.5_r8*NodX0)<tol*NodX0)
  call check('remobilized nodule chemical joins the main root nonstructural pool', &
    abs(plt_rbgc%RootChemNonst_rpvr(iS,ipltroot,1,1)-Remob*0.5_r8*NodX0)<tol*NodX0)
  DO ic=iI,iS
    call check('chemical is conserved',Conserved(ic))
  ENDDO

  ! All root structure in the layer to litter: no live root C to take remobilized chemical.
  call LoseRootC(0._r8,RootC0,0._r8)
  call check('no remobilization without live root C', &
    abs(sum(plt_rbgc%LitrfallChem_vr(iS,:,:,1))-RootX0)<tol*RootX0)
  DO ic=iI,iS
    call check('chemical is conserved',Conserved(ic))
  ENDDO

  write(iulog,*)'PlantChemRootLossTest passed'
contains
!------------------------------------------------------------------------------------------
  subroutine LoseRootC(BurnC,LitrC,NodLitrC)
  ! Description:
  ! Set one root-nodulated plant with leaf C, and root and nodule structural
  ! C in layer 1, each tissue holding both chemicals; record the carriers;
  ! remove root C as a fire or senescence would (BurnC burned off site,
  ! LitrC and NodLitrC of root and nodule C to root litter in layer 1); and
  ! run the tissue chemical step.
  real(r8), intent(in) :: BurnC      !root structural C burned in layer 1, [g d-2 h-1]
  real(r8), intent(in) :: LitrC      !root structural C sent to litter in layer 1, [g d-2 h-1]
  real(r8), intent(in) :: NodLitrC   !root nodule structural C sent to litter in layer 1, [g d-2 h-1]
  character(len=*), parameter :: subname='LoseRootC'

  plt_site%NP=1;plt_site%NU=1;plt_site%NK=2;plt_site%MaxNumRootLays=2
  plt_morph%Myco_pft=1;plt_morph%NumStructuralRootAxes_pft=1;plt_morph%iPlantNfixType_pft=in2fixtyp_root_fast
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
  plt_biom%RootNodulStrutElms_rpvr(ielmc,1,1)=NodC0
  plt_bgcr%RootShootExch_pvr=0._r8;plt_bgcr%LitrfallElms_pvr=0._r8
  plt_rbgc%ShootChemXylem_pft=0._r8
  plt_rbgc%RootChemNonst_rpvr=0._r8;plt_rbgc%RootChemStrut_rpvr=0._r8;plt_rbgc%RootChemNodul_pvr=0._r8
  plt_rbgc%RootChemStrut_rpvr(:,1,1,1)=RootX0
  plt_rbgc%RootChemNodul_pvr(:,1,1)=NodX0
  plt_biom%ShootChem_pft=0._r8;plt_biom%ShootChemOrg_pft=0._r8
  plt_biom%ShootChemOrg_pft(:,ichemorg_leaf,1)=LeafX0
  plt_distb%PlantElmDistLoss_pft=0._r8;plt_distb%RootLost2Fire_pft=0._r8;plt_distb%RootLost2Fire_pvr=0._r8

  call SnapPlantChemCarriers(1)

  plt_biom%RootMyco2ndStrutElms_rpvr(ielmc,1,1,1,1)=RootC0-BurnC-LitrC
  plt_biom%RootNodulStrutElms_rpvr(ielmc,1,1)=NodC0-NodLitrC
  plt_distb%RootLost2Fire_pvr(ielmc,1,1)=BurnC
  plt_distb%RootLost2Fire_pft(ielmc,1)=BurnC
  plt_distb%PlantElmDistLoss_pft(ielmc,1)=BurnC
  plt_bgcr%LitrfallElms_pvr(ielmc,1,1,1,1)=LitrC+NodLitrC

  call PlantChemTissueDynamics(1)
  end subroutine LoseRootC
!------------------------------------------------------------------------------------------
  function Conserved(ic) result(ok)
  ! Description:
  ! Whether chemical ic in the plant, litterfall and off-site removal equals
  ! the starting amount.
  integer, intent(in) :: ic   !plant chemical index, [-]
  logical :: ok               !conservation holds, [-]
  real(r8) :: Total           !chemical after the step, [g d-2]
  character(len=*), parameter :: subname='Conserved'

  Total=plt_rbgc%ChemRemov(ic)+sum(plt_rbgc%LitrfallChem_vr(ic,:,:,:))+sum(plt_rbgc%RootChemStrut_rpvr(ic,:,:,:)) &
    +sum(plt_rbgc%RootChemNonst_rpvr(ic,:,:,:))+sum(plt_rbgc%RootChemNodul_pvr(ic,:,:)) &
    +sum(plt_biom%ShootChemOrg_pft(ic,:,:))+sum(plt_biom%ShootChem_pft(ic,:))
  ok=abs(Total-RootX0-NodX0-LeafX0)<tol*RootX0
  end function Conserved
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
end program PlantChemRootLossTest
