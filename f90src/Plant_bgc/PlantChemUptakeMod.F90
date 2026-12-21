module PlantChemUptakeMod
  ! Description:
  ! Passive root uptake of plant chemicals other than C, N and P, and their
  ! xylem transport from root nonstructural pools to the shoot.
  ! Uptake follows the accepted root water uptake of the hour: chemical enters
  ! with water at the soil-solution concentration scaled by the transpiration
  ! stream concentration factor (TSCF), limited by the dissolved mass in each
  ! layer and shared among competing roots in proportion to demand. Xylem
  ! transport carries root-sap chemical upward with the same water flow.
  ! Plant chemical then moves among tissues following each hour's net change
  ! in tissue element mass: shoot organ classes (leaf, petiole and sheath,
  ! stalk, stalk reserve, husk and ear, grain, standing dead, canopy nodule
  ! structure), root structural pools and root nodule structure draw chemical
  ! from the nonstructural pools as they grow,
  ! immobile chemical delivered by the transpiration stream is deposited in
  ! the leaves, phloem carries the N-like and mobile groups with the shoot-root
  ! nonstructural exchange and with the exchange between seasonal storage
  ! (part of the shoot nonstructural pool) and root nonstructural pools,
  ! and with the root to stalk reserve transfer of annual plants, root
  ! chemical moves up a layer with root tissue withdrawn from a layer, root and mycorrhizal nonstructural pools in each
  ! layer exchange chemical down their concentration difference, and tissue
  ! losing C loses chemical to litter,
  ! off-site removal or standing dead, or back to the nonstructural pool,
  ! by group. Litter chemical is split among litter components and complexes
  ! like the litter C. Exudation is not represented.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use DebugToolMod,       only: PrintInfo
  use PlantBGCPars,       only: FMYC
  use PlantMathFuncMod,   only: is_root_N2fix
  use PlantChemConfigMod, only: NumPlantChems, PlantChemTSCF, PlantChemGroup, PlantChemRemob, PlantChemMycoExch, &
                                PlantChemGrainFrac, &
                                ichem_immobile, ichem_nlike, ichem_mobile, NumShootChemOrgs, &
                                ichemorg_leaf, ichemorg_sheath, ichemorg_stalk, ichemorg_reserve, &
                                ichemorg_huskear, ichemorg_grain, ichemorg_stdead, ichemorg_nodule
  use PlantAPIData
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  integer,  parameter :: ishootns = NumShootChemOrgs+1   !index of the shoot nonstructural pool among shoot carriers, [-]
  real(r8), parameter :: TinyC    = 1.e-12_r8            !tissue C below which the tissue is treated as gone, [g d-2]

  public :: PlantChemUptake
  public :: SnapPlantChemCarriers
  public :: PlantChemTissueDynamics
contains
!------------------------------------------------------------------------------------------
  subroutine PlantChemUptake(LiveExchange_pft)
  ! Description:
  ! Compute this hour's passive root uptake of each plant chemical, add it to
  ! the root nonstructural pools, and move root-sap chemical to the shoot in
  ! the xylem. Uptake summed over plants is returned per layer for removal
  ! from the soil dissolved pool by the soil side.
  implicit none
  logical, intent(in) :: LiveExchange_pft(:)   !plant eligible for root exchange this hour, (PFT), [-]

  character(len=*), parameter :: subname='PlantChemUptake'
  integer  :: ic,L,N,NZ
  real(r8) :: WatUptk                          !root water uptake of one root population, [m3 d-2 h-1]
  real(r8) :: ChemConc                         !soil-solution chemical concentration, [g m-3 water]
  real(r8) :: DemandTot                        !demand summed over plants and root types in a layer, [g d-2 h-1]
  real(r8) :: ScaleUptk                        !fraction of demand met by dissolved mass, [-]
  real(r8) :: XylemFlx                         !root-to-shoot xylem transport of one root population, [g d-2 h-1]

  call PrintInfo('beg '//subname)
  associate(                                                   &
    NP                  => plt_site%NP                       , & !input  :number of plant species in the column, [-]
    NU                  => plt_site%NU                       , & !input  :top soil layer index, [-]
    NK                  => plt_site%NK                       , & !input  :bottom hydrologically active layer index, [-]
    ZEROS               => plt_site%ZEROS                    , & !input  :threshold zero for numerical stability, [-]
    Myco_pft            => plt_morph%Myco_pft                , & !input  :number of root/mycorrhizal types, (PFT), [-]
    RootVH2O_pvr        => plt_morph%RootVH2O_pvr            , & !input  :root aqueous volume, (root type,layer,PFT), [m3 d-2]
    RPlantRootH2OUptk_pvr => plt_ew%RPlantRootH2OUptk_pvr    , & !input  :accepted root water exchange, <0 uptake, (root type,layer,PFT), [m3 d-2 h-1]
    VLWatMicP_vr        => plt_soilchem%VLWatMicP_vr         , & !input  :soil micropore water, (layer), [m3 d-2]
    SoilChemDisol_vr    => plt_soilchem%SoilChemDisol_vr     , & !input  :dissolved chemical in soil water, (chem,layer), [g d-2]
    RootChemUptk_pvr    => plt_rbgc%RootChemUptk_pvr         , & !output :root chemical uptake, (chem,root type,layer,PFT), [g d-2 h-1]
    RootChemUptk_vr     => plt_rbgc%RootChemUptk_vr          , & !output :root chemical uptake summed over plants, (chem,layer), [g d-2 h-1]
    ShootChemXylem_pft  => plt_rbgc%ShootChemXylem_pft       , & !output :root-to-shoot xylem transport, (chem,PFT), [g d-2 h-1]
    RootChemNonst_rpvr  => plt_rbgc%RootChemNonst_rpvr       , & !inoput :root nonstructural chemical, (chem,root type,layer,PFT), [g d-2]
    ShootChem_pft       => plt_biom%ShootChem_pft              & !inoput :shoot chemical, (chem,PFT), [g d-2]
  )
  RootChemUptk_pvr   = 0._r8
  RootChemUptk_vr    = 0._r8
  ShootChemXylem_pft = 0._r8

  DO ic=1,NumPlantChems
    DO L=NU,NK
      !demand of each root population from water uptake and soil-solution concentration
      IF(VLWatMicP_vr(L).GT.ZEROS .AND. SoilChemDisol_vr(ic,L).GT.0._r8)THEN
        ChemConc  = SoilChemDisol_vr(ic,L)/VLWatMicP_vr(L)
        DemandTot = 0._r8
        DO NZ=1,NP
          IF(.not.LiveExchange_pft(NZ))cycle
          DO N=1,Myco_pft(NZ)
            WatUptk                    = max(0._r8,-RPlantRootH2OUptk_pvr(N,L,NZ))
            RootChemUptk_pvr(ic,N,L,NZ) = WatUptk*ChemConc*PlantChemTSCF(ic)
            DemandTot                  = DemandTot+RootChemUptk_pvr(ic,N,L,NZ)
          ENDDO
        ENDDO
        !share the dissolved mass in proportion to demand when demand exceeds it
        IF(DemandTot.GT.SoilChemDisol_vr(ic,L))THEN
          ScaleUptk=SoilChemDisol_vr(ic,L)/DemandTot
          RootChemUptk_pvr(ic,:,L,:)=RootChemUptk_pvr(ic,:,L,:)*ScaleUptk
        ENDIF
        RootChemUptk_vr(ic,L)=sum(RootChemUptk_pvr(ic,:,L,1:NP))
      ENDIF

      !add uptake to root pools, then carry root sap to the shoot with the water flow;
      !the implicit form Q/(V+Q) never moves more than the pool
      DO NZ=1,NP
        IF(.not.LiveExchange_pft(NZ))cycle
        DO N=1,Myco_pft(NZ)
          RootChemNonst_rpvr(ic,N,L,NZ)=RootChemNonst_rpvr(ic,N,L,NZ)+RootChemUptk_pvr(ic,N,L,NZ)
          WatUptk=max(0._r8,-RPlantRootH2OUptk_pvr(N,L,NZ))
          IF(WatUptk.GT.0._r8 .AND. RootChemNonst_rpvr(ic,N,L,NZ).GT.0._r8)THEN
            XylemFlx                       = RootChemNonst_rpvr(ic,N,L,NZ)*WatUptk/(max(0._r8,RootVH2O_pvr(N,L,NZ))+WatUptk)
            RootChemNonst_rpvr(ic,N,L,NZ)  = RootChemNonst_rpvr(ic,N,L,NZ)-XylemFlx
            ShootChemXylem_pft(ic,NZ)      = ShootChemXylem_pft(ic,NZ)+XylemFlx
          ENDIF
        ENDDO
      ENDDO
    ENDDO
    DO NZ=1,NP
      ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)+ShootChemXylem_pft(ic,NZ)
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine PlantChemUptake
!------------------------------------------------------------------------------------------
  subroutine SnapPlantChemCarriers(NP)
  ! Description:
  ! Record, before plant growth, the element mass of each plant's shoot organ
  ! classes, shoot nonstructural pool, root structural and nonstructural
  ! pools by root type and layer, and root nodule structure by layer, together
  ! with the shoot-root nonstructural exchange accumulated so far this hour,
  ! and reset the seasonal storage to root, root to stalk reserve and root
  ! withdrawal transfers that plant growth accumulates. PlantChemTissueDynamics
  ! compares them with the masses after growth to move plant chemical among
  ! tissues.
  implicit none
  integer, intent(in) :: NP   !number of plant species in the column, [-]

  character(len=*), parameter :: subname='SnapPlantChemCarriers'
  integer :: NZ

  call PrintInfo('beg '//subname)
  associate(                                                           &
    RootShootExch_pvr         => plt_bgcr%RootShootExch_pvr          , & !input  :shoot-to-root nonstructural exchange, (element,layer,PFT), [g d-2 h-1]
    RootSeaStorExch_rpvr      => plt_bgcr%RootSeaStorExch_rpvr       , & !output :seasonal storage to root nonstructural element transfer (>0 into roots), (element,root type,layer,PFT), [g d-2 h-1]
    RootStalkRsrvXfer_pvr     => plt_bgcr%RootStalkRsrvXfer_pvr      , & !output :root to stalk reserve nonstructural element transfer, (element,layer,PFT), [g d-2 h-1]
    RootStrutUpXfer_rpvr      => plt_bgcr%RootStrutUpXfer_rpvr       , & !output :root structural element moved to the layer above, (element,root type,source layer,PFT), [g d-2 h-1]
    RootNonstUpXfer_rpvr      => plt_bgcr%RootNonstUpXfer_rpvr       , & !output :root nonstructural element moved to the layer above, (element,root type,source layer,PFT), [g d-2 h-1]
    RootNodulUpXfer_pvr       => plt_bgcr%RootNodulUpXfer_pvr        , & !output :root nodule structural element moved to the layer above, (element,source layer,PFT), [g d-2 h-1]
    ChemRootNodulCarrBeg_pvr  => plt_rbgc%ChemRootNodulCarrBeg_pvr   , & !output :root nodule structural element mass before growth, (element,layer,PFT), [g d-2]
    ChemShootCarrBeg_pft      => plt_rbgc%ChemShootCarrBeg_pft       , & !output :shoot organ and nonstructural element mass before growth, (element,organ class+1,PFT), [g d-2]
    ChemRootStrutCarrBeg_rpvr => plt_rbgc%ChemRootStrutCarrBeg_rpvr  , & !output :root structural element mass before growth, (element,root type,layer,PFT), [g d-2]
    ChemRootNonstCarrBeg_rpvr => plt_rbgc%ChemRootNonstCarrBeg_rpvr  , & !output :root nonstructural element mass before growth, (element,root type,layer,PFT), [g d-2]
    ChemRootShootExchBeg_pvr  => plt_rbgc%ChemRootShootExchBeg_pvr     & !output :shoot-to-root exchange accumulated before growth, (element,layer,PFT), [g d-2 h-1]
  )
  DO NZ=1,NP
    call ShootCarriers(NZ,ChemShootCarrBeg_pft(:,:,NZ))
    call RootCarriers(NZ,ChemRootStrutCarrBeg_rpvr(:,:,:,NZ),ChemRootNonstCarrBeg_rpvr(:,:,:,NZ), &
      ChemRootNodulCarrBeg_pvr(:,:,NZ))
    ChemRootShootExchBeg_pvr(:,:,NZ)=RootShootExch_pvr(:,:,NZ)
    RootSeaStorExch_rpvr(:,:,:,NZ)=0._r8
    RootStalkRsrvXfer_pvr(:,:,NZ)=0._r8
    RootStrutUpXfer_rpvr(:,:,:,NZ)=0._r8
    RootNonstUpXfer_rpvr(:,:,:,NZ)=0._r8
    RootNodulUpXfer_pvr(:,:,NZ)=0._r8
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine SnapPlantChemCarriers
!------------------------------------------------------------------------------------------
  subroutine ShootCarriers(NZ,Carr)
  ! Description:
  ! Element mass of plant NZ in each shoot organ class, summed over branches,
  ! including canopy nodule structure, and in the shoot nonstructural pool
  ! (branch and canopy nodule nonstructural pools and seasonal storage),
  ! clipped at zero.
  implicit none
  integer,  intent(in)  :: NZ          !plant species index, [-]
  real(r8), intent(out) :: Carr(:,:)   !element mass, (element,organ class+1 with the last the nonstructural pool), [g d-2]

  character(len=*), parameter :: subname='ShootCarriers'
  integer :: NE

  call PrintInfo('beg '//subname)
  associate(                                                       &
    LeafStrutElms_brch        => plt_biom%LeafStrutElms_brch       , & !input  :branch leaf structural element, (element,branch,PFT), [g d-2]
    PetolShethStrutElms_brch  => plt_biom%PetolShethStrutElms_brch , & !input  :branch petiole and sheath structural element, (element,branch,PFT), [g d-2]
    StalkStrutElms_brch       => plt_biom%StalkStrutElms_brch      , & !input  :branch stalk structural element, (element,branch,PFT), [g d-2]
    StalkRsrvElms_brch        => plt_biom%StalkRsrvElms_brch       , & !input  :branch stalk reserve element, (element,branch,PFT), [g d-2]
    HuskStrutElms_brch        => plt_biom%HuskStrutElms_brch       , & !input  :branch husk structural element, (element,branch,PFT), [g d-2]
    EarStrutElms_brch         => plt_biom%EarStrutElms_brch        , & !input  :branch ear structural element, (element,branch,PFT), [g d-2]
    GrainStrutElms_brch       => plt_biom%GrainStrutElms_brch      , & !input  :branch grain structural element, (element,branch,PFT), [g d-2]
    StandDeadStrutElms_pft    => plt_biom%StandDeadStrutElms_pft   , & !input  :standing dead element, (element,PFT), [g d-2]
    CanopyNonstElms_brch      => plt_biom%CanopyNonstElms_brch     , & !input  :branch nonstructural element, (element,branch,PFT), [g d-2]
    CanopyNodulStrutElms_brch => plt_biom%CanopyNodulStrutElms_brch, & !input  :branch nodule structural element, (element,branch,PFT), [g d-2]
    CanopyNodulNonstElms_brch => plt_biom%CanopyNodulNonstElms_brch, & !input  :branch nodule nonstructural element, (element,branch,PFT), [g d-2]
    SeasonalNonstElms_pft     => plt_biom%SeasonalNonstElms_pft      & !input  :seasonal storage element, (element,PFT), [g d-2]
  )
  DO NE=1,NumPlantChemElms
    Carr(NE,ichemorg_leaf)    = sum(LeafStrutElms_brch(NE,:,NZ))
    Carr(NE,ichemorg_sheath)  = sum(PetolShethStrutElms_brch(NE,:,NZ))
    Carr(NE,ichemorg_stalk)   = sum(StalkStrutElms_brch(NE,:,NZ))
    Carr(NE,ichemorg_reserve) = sum(StalkRsrvElms_brch(NE,:,NZ))
    Carr(NE,ichemorg_huskear) = sum(HuskStrutElms_brch(NE,:,NZ))+sum(EarStrutElms_brch(NE,:,NZ))
    Carr(NE,ichemorg_grain)   = sum(GrainStrutElms_brch(NE,:,NZ))
    Carr(NE,ichemorg_stdead)  = StandDeadStrutElms_pft(NE,NZ)
    Carr(NE,ichemorg_nodule)  = sum(CanopyNodulStrutElms_brch(NE,:,NZ))
    Carr(NE,ishootns)         = sum(CanopyNonstElms_brch(NE,:,NZ)) &
      +sum(CanopyNodulNonstElms_brch(NE,:,NZ))+SeasonalNonstElms_pft(NE,NZ)
  ENDDO
  Carr=max(0._r8,Carr)
  end associate
  call PrintInfo('end '//subname)
  end subroutine ShootCarriers
!------------------------------------------------------------------------------------------
  subroutine RootCarriers(NZ,StrutCarr,NonstCarr,NodulCarr)
  ! Description:
  ! Element mass of plant NZ in the root structural and nonstructural pools
  ! of each root type and layer, and in root nodule structure by layer,
  ! clipped at zero. Primary and medium axes belong to the root type
  ! ipltroot, whose nonstructural pool includes the nodule nonstructural pool.
  ! Nodule pools count only for plants with root N2 fixation.
  implicit none
  integer,  intent(in)  :: NZ               !plant species index, [-]
  real(r8), intent(out) :: StrutCarr(:,:,:) !root structural element mass, (element,root type,layer), [g d-2]
  real(r8), intent(out) :: NonstCarr(:,:,:) !root nonstructural element mass, (element,root type,layer), [g d-2]
  real(r8), intent(out) :: NodulCarr(:,:)   !root nodule structural element mass, (element,layer), [g d-2]

  character(len=*), parameter :: subname='RootCarriers'
  integer :: NE,N,L,NRax

  call PrintInfo('beg '//subname)
  associate(                                                          &
    NU                        => plt_site%NU                        , & !input  :top soil layer index, [-]
    NK                        => plt_site%NK                        , & !input  :bottom hydrologically active layer index, [-]
    Myco_pft                  => plt_morph%Myco_pft                 , & !input  :number of root/mycorrhizal types, (PFT), [-]
    NumStructuralRootAxes_pft => plt_morph%NumStructuralRootAxes_pft, & !input  :number of structural root axes, (PFT), [-]
    RootMyco1stStrutElms_rpvr => plt_biom%RootMyco1stStrutElms_rpvr , & !input  :primary root axis element, (element,layer,axis,PFT), [g d-2]
    RootMediumStructElms_rpvr => plt_biom%RootMediumStructElms_rpvr , & !input  :medium root axis element, (element,layer,axis,PFT), [g d-2]
    RootMyco2ndStrutElms_rpvr => plt_biom%RootMyco2ndStrutElms_rpvr , & !input  :secondary root/mycorrhizal axis element, (element,root type,layer,axis,PFT), [g d-2]
    RootMycoNonstElms_rpvr    => plt_biom%RootMycoNonstElms_rpvr    , & !input  :root/mycorrhizal nonstructural element, (element,root type,layer,PFT), [g d-2]
    RootNodulStrutElms_rpvr   => plt_biom%RootNodulStrutElms_rpvr   , & !input  :root nodule structural element, (element,layer,PFT), [g d-2]
    RootNodulNonstElms_rpvr   => plt_biom%RootNodulNonstElms_rpvr   , & !input  :root nodule nonstructural element, (element,layer,PFT), [g d-2]
    iPlantNfixType_pft        => plt_morph%iPlantNfixType_pft         & !input  :N2 fixation type, (PFT), [-]
  )
  StrutCarr=0._r8
  NonstCarr=0._r8
  NodulCarr=0._r8
  NRax=NumStructuralRootAxes_pft(NZ)
  DO L=NU,NK
    DO NE=1,NumPlantChemElms
      DO N=1,Myco_pft(NZ)
        StrutCarr(NE,N,L)=sum(RootMyco2ndStrutElms_rpvr(NE,N,L,1:NRax,NZ))
        NonstCarr(NE,N,L)=RootMycoNonstElms_rpvr(NE,N,L,NZ)
      ENDDO
      StrutCarr(NE,ipltroot,L)=StrutCarr(NE,ipltroot,L)+sum(RootMyco1stStrutElms_rpvr(NE,L,1:NRax,NZ)) &
        +sum(RootMediumStructElms_rpvr(NE,L,1:NRax,NZ))
      IF(is_root_N2fix(iPlantNfixType_pft(NZ)))THEN
        NonstCarr(NE,ipltroot,L)=NonstCarr(NE,ipltroot,L)+RootNodulNonstElms_rpvr(NE,L,NZ)
        NodulCarr(NE,L)=RootNodulStrutElms_rpvr(NE,L,NZ)
      ENDIF
    ENDDO
  ENDDO
  StrutCarr=max(0._r8,StrutCarr)
  NonstCarr=max(0._r8,NonstCarr)
  NodulCarr=max(0._r8,NodulCarr)
  end associate
  call PrintInfo('end '//subname)
  end subroutine RootCarriers
!------------------------------------------------------------------------------------------
  subroutine PlantChemTissueDynamics(NP)
  ! Description:
  ! Move plant chemical among tissues and out of the plant following this
  ! hour's net change in tissue element mass, after plant growth and
  ! disturbance. Each tissue is compared with its mass before growth.
  ! Carrier element: N for the N-like group, C otherwise.
  ! Root withdrawal: root tissue the plant moves to the layer above carries
  ! the same fraction of its chemical, working up from the deepest layer, and
  ! the masses before growth are shifted with it, so the move is neither a
  ! loss in one layer nor growth in the other.
  ! Phloem: the N-like and mobile groups move with the shoot-root
  ! nonstructural exchange of their carrier, and with the exchange between
  ! seasonal storage and each root and mycorrhizal nonstructural pool, at the
  ! donor's chemical to carrier ratio; seasonal storage is part of the shoot
  ! nonstructural pool. They also move with the root to stalk reserve
  ! transfer: the N-like group into the stalk reserve, whose growth then
  ! draws from the shoot nonstructural pool only beyond what the roots
  ! supplied, and the mobile group, which stays nonstructural, into the shoot
  ! nonstructural pool. The immobile group has no phloem transport.
  ! Growth: a shoot organ or root structural pool that gained carrier draws
  ! chemical from its nonstructural source (the shoot pool, or the root pool
  ! of the same type and layer) in the ratio Q/(V+Q), where Q is the gain
  ! and V the source carrier after the step; the shared form never draws
  ! more than the source holds. When the source carrier before the step
  ! exceeds V plus all its sinks (the source also lost carrier to
  ! respiration, litter or removal), the sinks draw at the starting ratio
  ! instead, and the rest stays in the source for the loss step, so a source
  ! emptied by a loss does not send its chemical along a small remaining
  ! transfer. The immobile group reaches only the
  ! xylem-fed leaf, sheath and stalk, and nodule structure.
  ! Nodules: root nodule structure in each layer grows from the main root
  ! nonstructural pool of that layer, which includes the nodule nonstructural
  ! pool, and canopy nodule structure is a shoot organ class growing from the
  ! shoot nonstructural pool. The immobile and N-like groups enter both; the
  ! mobile group stays nonstructural. Root nodule chemical moves up with the
  ! nodule tissue withdrawn from a layer. The mobile group stays nonstructural
  ! except in grain, which it enters with grain C gain scaled by
  ! PlantChemGrainFrac, so grain reaches that fraction of the shoot
  ! nonstructural chemical to C ratio.
  ! Transpiration deposit: of the immobile chemical the xylem delivered this
  ! hour, what growing organs did not take is deposited in the leaves while
  ! live leaf C remains; earlier shoot nonstructural chemical stays there.
  ! Loss: tissue losing C loses that fraction of its chemical. Its share
  ! exported from the plant is the C leaving as litterfall, off-site removal
  ! or standing-dead gain, attributed first to structural tissues, then to
  ! nonstructural pools, and any remainder in proportion to all remaining
  ! C. Shoot removal C is attributed to the organ classes the harvest takes
  ! (grain for a grain harvest, the harvested fraction of each class
  ! otherwise, every class alike for grazing and fire), and litterfall and
  ! standing-dead gain to the rest of the decrease. The N-like group keeps
  ! the fraction PlantChemRemob of what goes to litter or standing dead from
  ! a decreasing shoot organ, root structure or root nodule, returning it to
  ! the shoot nonstructural pool while live shoot remains, or to the root
  ! nonstructural pool of the same root type and layer (the main root's for
  ! nodules) while that root type has live C in the layer. The rest of the
  ! lost share stays in the organ for the immobile group (except the stalk
  ! reserve, which returns it to the nonstructural pool) and returns to the
  ! nonstructural pool for the N-like group. Chemical left in a tissue whose
  ! C is gone moves to the nonstructural pool, or to litter if none remains.
  ! Shoot litter chemical falls where the shoot litter falls; root litter
  ! chemical falls in the layer of the root that lost it. Off-site removal
  ! of burned roots is charged to the roots of each layer, not the shoot,
  ! and the root chemical exported with it leaves the site.
  implicit none
  integer, intent(in) :: NP   !number of plant species in the column, [-]

  character(len=*), parameter :: subname='PlantChemTissueDynamics'
  integer  :: ic,io,L,N,NE,NZ,NL,NLit,Ec
  real(r8) :: aS(NumPlantChemElms,ishootns)       !shoot element mass after the step, (element,organ class+1), [g d-2]
  real(r8) :: bS(NumPlantChemElms,ishootns)       !shoot element mass before growth, (element,organ class+1), [g d-2]
  real(r8) :: aRS(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,2),size(plt_rbgc%RootChemStrut_rpvr,3)) !root structural element mass after the step, (element,root type,layer), [g d-2]
  real(r8) :: aRN(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,2),size(plt_rbgc%RootChemStrut_rpvr,3)) !root nonstructural element mass after the step, (element,root type,layer), [g d-2]
  real(r8) :: aRD(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,3)) !root nodule structural element mass after the step, (element,layer), [g d-2]
  real(r8) :: FracUpD(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,3)) !fraction of root nodule structural element moved to the layer above, (element,source layer), [-]
  real(r8) :: GainD                  !root nodule structural carrier gain, [g d-2]
  real(r8) :: Exch(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,3))  !shoot-to-root nonstructural exchange this hour, (element,layer), [g d-2 h-1]
  real(r8) :: LayerLitrC(0:size(plt_rbgc%LitrfallChem_vr,4)-1)   !litterfall C of one plant by layer, (layer 0:JZ), [g d-2 h-1]
  real(r8) :: dS(NumShootChemOrgs)   !shoot organ C decrease, (organ class), [g d-2]
  real(r8) :: Wt(NumShootChemOrgs)   !weight of each organ class in off-site removal, (organ class), [-]
  real(r8) :: RemC(NumShootChemOrgs) !off-site removal C attributed to each organ class, (organ class), [g d-2 h-1]
  real(r8) :: LSC(NumShootChemOrgs)  !litter and standing-dead C attributed to each organ class, (organ class), [g d-2 h-1]
  real(r8) :: FracLS(3)              !split of litter-bound export to litter, removal (none) and standing dead, [-]
  real(r8) :: FracRes(3)             !split of export not met by organ decrease to litter, removal and standing dead, [-]
  real(r8) :: OrgFrac(3)             !split of one organ class's share of that export to litter, removal and standing dead, [-]
  real(r8) :: NsSplit(3)             !split of the nonstructural pool's share of that export to litter, removal and standing dead, [-]
  real(r8) :: ResRemC                !removal C not met by organ decrease, [g d-2 h-1]
  real(r8) :: ResLSC                 !litter and standing-dead C not met by organ decrease, [g d-2 h-1]
  real(r8) :: Xrem                   !organ chemical removed off site, [g d-2 h-1]
  real(r8) :: Xdest(3)               !shoot chemical exported to litter, removal and standing dead, [g d-2 h-1]
  real(r8) :: SoilLitrC              !soil litterfall C of one plant, [g d-2 h-1]
  real(r8) :: RemovC                 !off-site removal C, [g d-2 h-1]
  real(r8) :: SDGainC                !standing-dead C gain, [g d-2 h-1]
  real(r8) :: ExportC                !C leaving the live shoot or a root layer, [g d-2 h-1]
  real(r8) :: DecrC                  !summed C decrease of structural tissues, [g d-2 h-1]
  real(r8) :: ExpFrac                !exported share of the root structural C decrease, [-]
  real(r8) :: ResidC                 !exported C not met by structural decrease, [g d-2 h-1]
  real(r8) :: NsDecrC                !C decrease of nonstructural pools, [g d-2 h-1]
  real(r8) :: NsExpC                 !exported C met by nonstructural decrease, [g d-2 h-1]
  real(r8) :: NsFrac                 !fraction of shoot nonstructural chemical exported, [-]
  real(r8) :: AllFrac                !fraction of all tissue chemical exported for the remainder, [-]
  real(r8) :: ShootAlive             !live shoot C after the step, [g d-2]
  real(r8) :: Remob                  !retained fraction of litter-bound chemical, [-]
  real(r8) :: RootRemob(size(plt_rbgc%RootChemStrut_rpvr,2)) !retained fraction of litter-bound root chemical, (root type), [-]
  real(r8) :: Gain                   !carrier gain of a growing tissue, [g d-2]
  real(r8) :: Up                     !root-to-shoot phloem and root-to-storage carrier flux, [g d-2 h-1]
  real(r8) :: Rsv                    !root to stalk reserve carrier flux, [g d-2 h-1]
  real(r8) :: Xmov                   !root chemical moved to the layer above, [g d-2 h-1]
  real(r8) :: FracUpS(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,2),size(plt_rbgc%RootChemStrut_rpvr,3)) !fraction of root structural element moved to the layer above, (element,root type,source layer), [-]
  real(r8) :: FracUpN(NumPlantChemElms,size(plt_rbgc%RootChemStrut_rpvr,2),size(plt_rbgc%RootChemStrut_rpvr,3)) !fraction of root nonstructural element moved to the layer above, (element,root type,source layer), [-]
  real(r8) :: Den                    !source carrier after the step plus its sinks, or before the step if larger, [g d-2]
  real(r8) :: KeepFrac               !share of a nonstructural source that stays in it after the step, [-]
  real(r8) :: Xsrc                   !chemical in a nonstructural source pool, [g d-2]
  real(r8) :: Xlost                  !chemical associated with lost tissue C, [g d-2 h-1]
  real(r8) :: Xexp                   !chemical exported from the plant, [g d-2 h-1]
  real(r8) :: Xdep                   !immobile chemical deposited in leaves with transpiration, [g d-2 h-1]
  real(r8) :: Retained               !N-like chemical kept from litter-bound export, [g d-2 h-1]
  real(r8) :: XlitL                  !root chemical to litter in one layer, [g d-2 h-1]
  real(r8) :: XoutL                  !root chemical exported with the litter and fire C of one layer, [g d-2 h-1]
  real(r8) :: Xret                   !N-like root chemical kept from the litter-bound export of one tissue, [g d-2 h-1]
  real(r8) :: XretL                  !N-like root chemical kept from the litter-bound export of one layer, [g d-2 h-1]
  real(r8) :: FireC                  !root C burned in one layer, [g d-2 h-1]
  real(r8) :: FireFrac               !burned share of one layer's root C export, [-]
  real(r8) :: ShareC                 !C decrease of one root tissue or its export share, [g d-2 h-1]
  real(r8) :: Down(size(plt_rbgc%RootChemStrut_rpvr,3))   !shoot-to-root phloem carrier flux, (layer), [g d-2 h-1]
  real(r8) :: StorIn(size(plt_rbgc%RootChemStrut_rpvr,2),size(plt_rbgc%RootChemStrut_rpvr,3)) !seasonal storage to root carrier flux, (root type,layer), [g d-2 h-1]
  real(r8) :: Grow(NumShootChemOrgs)                       !shoot organ carrier gain, (organ class), [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                                            &
    NU                        => plt_site%NU                          , & !input  :top soil layer index, [-]
    NK                        => plt_site%NK                          , & !input  :bottom hydrologically active layer index, [-]
    Myco_pft                  => plt_morph%Myco_pft                   , & !input  :number of root/mycorrhizal types, (PFT), [-]
    LitrfallElms_pvr          => plt_bgcr%LitrfallElms_pvr            , & !input  :plant litterfall element, (element,component,complex,layer 0:JZ,PFT), [g d-2 h-1]
    PlantElmDistLoss_pft      => plt_distb%PlantElmDistLoss_pft       , & !input  :plant element removed off site by disturbance, (element,PFT), [g d-2 h-1]
    RootLost2Fire_pft         => plt_distb%RootLost2Fire_pft          , & !input  :root element burned, part of the disturbance removal, (element,PFT), [g d-2 h-1]
    RootLost2Fire_pvr         => plt_distb%RootLost2Fire_pvr          , & !input  :root element burned in each layer, (element,layer,PFT), [g d-2 h-1]
    RootShootExch_pvr         => plt_bgcr%RootShootExch_pvr           , & !input  :shoot-to-root nonstructural exchange, (element,layer,PFT), [g d-2 h-1]
    ShootChemXylem_pft        => plt_rbgc%ShootChemXylem_pft          , & !input  :root-to-shoot xylem transport this hour, (chem,PFT), [g d-2 h-1]
    RootSeaStorExch_rpvr      => plt_bgcr%RootSeaStorExch_rpvr        , & !input  :seasonal storage to root nonstructural element transfer this hour (>0 into roots), (element,root type,layer,PFT), [g d-2 h-1]
    RootStalkRsrvXfer_pvr     => plt_bgcr%RootStalkRsrvXfer_pvr       , & !input  :root to stalk reserve nonstructural element transfer this hour, (element,layer,PFT), [g d-2 h-1]
    RootStrutUpXfer_rpvr      => plt_bgcr%RootStrutUpXfer_rpvr        , & !input  :root structural element moved to the layer above this hour, (element,root type,source layer,PFT), [g d-2 h-1]
    RootNonstUpXfer_rpvr      => plt_bgcr%RootNonstUpXfer_rpvr        , & !input  :root nonstructural element moved to the layer above this hour, (element,root type,source layer,PFT), [g d-2 h-1]
    RootNodulUpXfer_pvr       => plt_bgcr%RootNodulUpXfer_pvr         , & !input  :root nodule structural element moved to the layer above this hour, (element,source layer,PFT), [g d-2 h-1]
    iHarvstType_pft           => plt_distb%iHarvstType_pft            , & !input  :type of harvest, (PFT), [-]
    ChemShootCarrBeg_pft      => plt_rbgc%ChemShootCarrBeg_pft        , & !input  :shoot organ and nonstructural element mass before growth, (element,organ class+1,PFT), [g d-2]
    ChemRootStrutCarrBeg_rpvr => plt_rbgc%ChemRootStrutCarrBeg_rpvr   , & !inoput :root structural element mass before growth, shifted here with root withdrawal, (element,root type,layer,PFT), [g d-2]
    ChemRootNonstCarrBeg_rpvr => plt_rbgc%ChemRootNonstCarrBeg_rpvr   , & !inoput :root nonstructural element mass before growth, shifted here with root withdrawal, (element,root type,layer,PFT), [g d-2]
    ChemRootNodulCarrBeg_pvr  => plt_rbgc%ChemRootNodulCarrBeg_pvr    , & !inoput :root nodule structural element mass before growth, shifted here with root withdrawal, (element,layer,PFT), [g d-2]
    ChemRootShootExchBeg_pvr  => plt_rbgc%ChemRootShootExchBeg_pvr    , & !input  :shoot-to-root exchange accumulated before growth, (element,layer,PFT), [g d-2 h-1]
    ShootChem_pft             => plt_biom%ShootChem_pft               , & !inoput :shoot nonstructural chemical, (chem,PFT), [g d-2]
    ShootChemOrg_pft          => plt_biom%ShootChemOrg_pft            , & !inoput :shoot organ chemical, (chem,organ class,PFT), [g d-2]
    RootChemNonst_rpvr        => plt_rbgc%RootChemNonst_rpvr          , & !inoput :root nonstructural chemical, (chem,root type,layer,PFT), [g d-2]
    RootChemStrut_rpvr        => plt_rbgc%RootChemStrut_rpvr          , & !inoput :root structural chemical, (chem,root type,layer,PFT), [g d-2]
    RootChemNodul_pvr         => plt_rbgc%RootChemNodul_pvr           , & !inoput :root nodule structural chemical, (chem,layer,PFT), [g d-2]
    LitrfallChem_vr           => plt_rbgc%LitrfallChem_vr             , & !output :chemical in litterfall summed over plants, (chem,component,complex,layer 0:JZ), [g d-2 h-1]
    ChemRemov                 => plt_rbgc%ChemRemov                     & !output :chemical removed off site, (chem), [g d-2 h-1]
  )
  LitrfallChem_vr = 0._r8
  ChemRemov       = 0._r8
  NL=size(plt_rbgc%RootChemStrut_rpvr,3)
  ! Litterfall is defined only down to the deepest root layer; below it the array is not reset.
  NLit=min(plt_site%MaxNumRootLays,NL)
  DO NZ=1,NP
    ! Tissue masses before and after, and this hour's phloem exchange.
    call ShootCarriers(NZ,aS)
    bS=ChemShootCarrBeg_pft(:,:,NZ)
    call RootCarriers(NZ,aRS,aRN,aRD)
    Exch=0._r8
    DO L=NU,NK
      Exch(:,L)=RootShootExch_pvr(:,L,NZ)-ChemRootShootExchBeg_pvr(:,L,NZ)
    ENDDO

    ! Root withdrawal: from the deepest layer up, the fraction of each layer's root
    ! element (including what arrived from below) moved to the layer above, and the
    ! masses before growth shifted with it.
    FracUpS=0._r8
    FracUpN=0._r8
    DO N=1,Myco_pft(NZ)
      DO L=NK,NU+1,-1
        DO NE=1,NumPlantChemElms
          IF(RootStrutUpXfer_rpvr(NE,N,L,NZ).GT.0._r8)THEN
            IF(ChemRootStrutCarrBeg_rpvr(NE,N,L,NZ).GT.0._r8)FracUpS(NE,N,L)= &
              min(1._r8,RootStrutUpXfer_rpvr(NE,N,L,NZ)/ChemRootStrutCarrBeg_rpvr(NE,N,L,NZ))
            ChemRootStrutCarrBeg_rpvr(NE,N,L,NZ)  =ChemRootStrutCarrBeg_rpvr(NE,N,L,NZ)-RootStrutUpXfer_rpvr(NE,N,L,NZ)
            ChemRootStrutCarrBeg_rpvr(NE,N,L-1,NZ)=ChemRootStrutCarrBeg_rpvr(NE,N,L-1,NZ)+RootStrutUpXfer_rpvr(NE,N,L,NZ)
          ENDIF
          IF(RootNonstUpXfer_rpvr(NE,N,L,NZ).GT.0._r8)THEN
            IF(ChemRootNonstCarrBeg_rpvr(NE,N,L,NZ).GT.0._r8)FracUpN(NE,N,L)= &
              min(1._r8,RootNonstUpXfer_rpvr(NE,N,L,NZ)/ChemRootNonstCarrBeg_rpvr(NE,N,L,NZ))
            ChemRootNonstCarrBeg_rpvr(NE,N,L,NZ)  =ChemRootNonstCarrBeg_rpvr(NE,N,L,NZ)-RootNonstUpXfer_rpvr(NE,N,L,NZ)
            ChemRootNonstCarrBeg_rpvr(NE,N,L-1,NZ)=ChemRootNonstCarrBeg_rpvr(NE,N,L-1,NZ)+RootNonstUpXfer_rpvr(NE,N,L,NZ)
          ENDIF
        ENDDO
      ENDDO
    ENDDO
    FracUpD=0._r8
    DO L=NK,NU+1,-1
      DO NE=1,NumPlantChemElms
        IF(RootNodulUpXfer_pvr(NE,L,NZ).GT.0._r8)THEN
          IF(ChemRootNodulCarrBeg_pvr(NE,L,NZ).GT.0._r8)FracUpD(NE,L)= &
            min(1._r8,RootNodulUpXfer_pvr(NE,L,NZ)/ChemRootNodulCarrBeg_pvr(NE,L,NZ))
          ChemRootNodulCarrBeg_pvr(NE,L,NZ)  =ChemRootNodulCarrBeg_pvr(NE,L,NZ)-RootNodulUpXfer_pvr(NE,L,NZ)
          ChemRootNodulCarrBeg_pvr(NE,L-1,NZ)=ChemRootNodulCarrBeg_pvr(NE,L-1,NZ)+RootNodulUpXfer_pvr(NE,L,NZ)
        ENDIF
      ENDDO
    ENDDO

    ! C leaving the plant: litterfall by layer and off-site removal.
    LayerLitrC=0._r8
    DO L=0,NLit
      LayerLitrC(L)=sum(max(0._r8,LitrfallElms_pvr(ielmc,:,:,L,NZ)))
    ENDDO
    SoilLitrC = sum(LayerLitrC(1:NLit))
    ! burned roots are removed from the roots of each layer below
    RemovC    = max(0._r8,PlantElmDistLoss_pft(ielmc,NZ)-RootLost2Fire_pft(ielmc,NZ))

    ! Shoot organ C decreases.
    DO io=1,NumShootChemOrgs
      dS(io)=max(0._r8,bS(ielmc,io)-aS(ielmc,io))
    ENDDO
    DecrC=sum(dS)
    ! Off-site removal is taken from the organ classes the harvest removes: grain for a
    ! grain harvest, the harvested fraction of each class otherwise, and every class
    ! alike for grazing, herbivory and fire.
    Wt=1._r8
    IF(iHarvstType_pft(NZ)==iharvtyp_grain)THEN
      Wt=0._r8
      Wt(ichemorg_grain)=1._r8
    ELSEIF(iHarvstType_pft(NZ)==iharvtyp_none .OR. iHarvstType_pft(NZ)==iharvtyp_allabvg &
      .OR. iHarvstType_pft(NZ)==iharvtyp_pruning)THEN
      Wt(ichemorg_leaf)    = HarvestedFrac(iplthvst_leaf,NZ)
      Wt(ichemorg_sheath)  = HarvestedFrac(iplthvst_finenonleaf,NZ)
      Wt(ichemorg_huskear) = HarvestedFrac(iplthvst_finenonleaf,NZ)
      Wt(ichemorg_grain)   = HarvestedFrac(iplthvst_finenonleaf,NZ)
      Wt(ichemorg_stalk)   = HarvestedFrac(iplthvst_stalk,NZ)
      Wt(ichemorg_reserve) = HarvestedFrac(iplthvst_stalk,NZ)
      Wt(ichemorg_stdead)  = HarvestedFrac(iplthvst_stdead,NZ)
      Wt(ichemorg_nodule)  = HarvestedFrac(iplthvst_leaf,NZ)   ! canopy nodules are cut with the leaves
    ENDIF
    RemC=0._r8
    IF(sum(dS*Wt).GT.0._r8)THEN
      RemC=min(dS,RemovC*dS*Wt/sum(dS*Wt))
    ELSEIF(DecrC.GT.0._r8)THEN
      RemC=dS*min(1._r8,RemovC/DecrC)
    ENDIF
    ! Litterfall and standing-dead gain are taken from the rest of the decrease.
    SDGainC = max(0._r8,aS(ielmc,ichemorg_stdead)-bS(ielmc,ichemorg_stdead))
    ExportC = LayerLitrC(0)+SDGainC
    IF(ExportC.GT.0._r8)THEN
      FracLS=(/LayerLitrC(0),0._r8,SDGainC/)/ExportC
    ELSE
      FracLS=(/1._r8,0._r8,0._r8/)
    ENDIF
    LSC=0._r8
    IF(sum(dS-RemC).GT.0._r8)LSC=(dS-RemC)*min(1._r8,ExportC/sum(dS-RemC))
    ! Export not met by organ decreases comes from the nonstructural pool, then from all
    ! shoot tissue.
    ResRemC = max(0._r8,RemovC-sum(RemC))
    ResLSC  = max(0._r8,ExportC-sum(LSC))
    ResidC  = ResRemC+ResLSC
    IF(ResidC.GT.0._r8)THEN
      FracRes=(/ResLSC*FracLS(1),ResRemC,ResLSC*FracLS(3)/)/ResidC
    ELSE
      FracRes=(/1._r8,0._r8,0._r8/)
    ENDIF
    NsDecrC = max(0._r8,bS(ielmc,ishootns)-aS(ielmc,ishootns))
    NsExpC  = min(ResidC,NsDecrC)
    NsFrac  = 0._r8
    IF(NsExpC.GT.0._r8)NsFrac=NsExpC/(aS(ielmc,ishootns)+NsExpC)
    ResidC  = ResidC-NsExpC
    AllFrac = 0._r8
    IF(ResidC.GT.0._r8)AllFrac=ResidC/(sum(aS(ielmc,:))+ResidC)
    ShootAlive=sum(aS(ielmc,1:ichemorg_grain))+aS(ielmc,ichemorg_nodule)+aS(ielmc,ishootns)

    DO ic=1,NumPlantChems
      Ec=ielmc
      IF(PlantChemGroup(ic)==ichem_nlike)Ec=ielmn

      ! Root chemical moves up with withdrawn root tissue, from the deepest layer up.
      DO N=1,Myco_pft(NZ)
        DO L=NK,NU+1,-1
          Xmov=FracUpS(Ec,N,L)*RootChemStrut_rpvr(ic,N,L,NZ)
          RootChemStrut_rpvr(ic,N,L,NZ)  =RootChemStrut_rpvr(ic,N,L,NZ)-Xmov
          RootChemStrut_rpvr(ic,N,L-1,NZ)=RootChemStrut_rpvr(ic,N,L-1,NZ)+Xmov
          Xmov=FracUpN(Ec,N,L)*RootChemNonst_rpvr(ic,N,L,NZ)
          RootChemNonst_rpvr(ic,N,L,NZ)  =RootChemNonst_rpvr(ic,N,L,NZ)-Xmov
          RootChemNonst_rpvr(ic,N,L-1,NZ)=RootChemNonst_rpvr(ic,N,L-1,NZ)+Xmov
        ENDDO
      ENDDO
      DO L=NK,NU+1,-1
        Xmov=FracUpD(Ec,L)*RootChemNodul_pvr(ic,L,NZ)
        RootChemNodul_pvr(ic,L,NZ)  =RootChemNodul_pvr(ic,L,NZ)-Xmov
        RootChemNodul_pvr(ic,L-1,NZ)=RootChemNodul_pvr(ic,L-1,NZ)+Xmov
      ENDDO

      ! Root nonstructural pools feed root structural and nodule growth and phloem to the shoot.
      DO L=NU,NK
        DO N=1,Myco_pft(NZ)
          Xsrc=RootChemNonst_rpvr(ic,N,L,NZ)
          IF(Xsrc.LE.0._r8)cycle
          Gain=0._r8
          IF(PlantChemGroup(ic)/=ichem_mobile)Gain=max(0._r8,aRS(Ec,N,L)-ChemRootStrutCarrBeg_rpvr(Ec,N,L,NZ))
          Up=0._r8
          IF(PlantChemGroup(ic)/=ichem_immobile)THEN
            IF(N==ipltroot)Up=max(0._r8,-Exch(Ec,L))
            ! root to seasonal storage, which is part of the shoot nonstructural pool
            Up=Up+max(0._r8,-RootSeaStorExch_rpvr(Ec,N,L,NZ))
          ENDIF
          Rsv=0._r8
          IF(PlantChemGroup(ic)/=ichem_immobile .AND. N==ipltroot)Rsv=max(0._r8,RootStalkRsrvXfer_pvr(Ec,L,NZ))
          GainD=0._r8
          IF(PlantChemGroup(ic)/=ichem_mobile .AND. N==ipltroot)GainD=max(0._r8,aRD(Ec,L)-ChemRootNodulCarrBeg_pvr(Ec,L,NZ))
          Den=max(aRN(Ec,N,L)+Gain+GainD+Up+Rsv,ChemRootNonstCarrBeg_rpvr(Ec,N,L,NZ))
          IF(Den.LE.0._r8)cycle
          RootChemStrut_rpvr(ic,N,L,NZ) = RootChemStrut_rpvr(ic,N,L,NZ)+Xsrc*Gain/Den
          RootChemNodul_pvr(ic,L,NZ)    = RootChemNodul_pvr(ic,L,NZ)+Xsrc*GainD/Den
          ShootChem_pft(ic,NZ)          = ShootChem_pft(ic,NZ)+Xsrc*Up/Den
          IF(PlantChemGroup(ic)==ichem_nlike)THEN
            ShootChemOrg_pft(ic,ichemorg_reserve,NZ)=ShootChemOrg_pft(ic,ichemorg_reserve,NZ)+Xsrc*Rsv/Den
          ELSE
            ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)+Xsrc*Rsv/Den
          ENDIF
          RootChemNonst_rpvr(ic,N,L,NZ) = Xsrc*(Den-Gain-GainD-Up-Rsv)/Den
        ENDDO
      ENDDO

      ! Shoot nonstructural pool feeds organ growth and phloem to the roots. The immobile
      ! group reaches only the xylem-fed leaf, sheath and stalk and the canopy nodules,
      ! not the phloem-fed reserve, husk, ear and grain.
      Grow=0._r8
      IF(PlantChemGroup(ic)==ichem_nlike)THEN
        DO io=1,ichemorg_grain
          Grow(io)=max(0._r8,aS(Ec,io)-bS(Ec,io))
        ENDDO
        Grow(ichemorg_nodule)=max(0._r8,aS(Ec,ichemorg_nodule)-bS(Ec,ichemorg_nodule))
        ! the part of the stalk reserve gain supplied by the roots drew from the roots above
        Grow(ichemorg_reserve)=max(0._r8,Grow(ichemorg_reserve)-sum(max(0._r8,RootStalkRsrvXfer_pvr(Ec,NU:NK,NZ))))
      ELSEIF(PlantChemGroup(ic)==ichem_immobile)THEN
        DO io=ichemorg_leaf,ichemorg_stalk
          Grow(io)=max(0._r8,aS(Ec,io)-bS(Ec,io))
        ENDDO
        Grow(ichemorg_nodule)=max(0._r8,aS(Ec,ichemorg_nodule)-bS(Ec,ichemorg_nodule))
      ELSE
        ! the mobile group enters phloem-fed grain only, scaled by its grain entry factor
        Grow(ichemorg_grain)=PlantChemGrainFrac(ic)*max(0._r8,aS(Ec,ichemorg_grain)-bS(Ec,ichemorg_grain))
      ENDIF
      Down=0._r8
      StorIn=0._r8
      IF(PlantChemGroup(ic)/=ichem_immobile)THEN
        DO L=NU,NK
          Down(L)=max(0._r8,Exch(Ec,L))
          DO N=1,Myco_pft(NZ)
            StorIn(N,L)=max(0._r8,RootSeaStorExch_rpvr(Ec,N,L,NZ))
          ENDDO
        ENDDO
      ENDIF
      Xsrc=ShootChem_pft(ic,NZ)
      Den=max(aS(Ec,ishootns)+sum(Grow)+sum(Down)+sum(StorIn),bS(Ec,ishootns))
      KeepFrac=1._r8
      IF(Den.GT.0._r8)KeepFrac=1._r8-(sum(Grow)+sum(Down)+sum(StorIn))/Den
      IF(Xsrc.GT.0._r8 .AND. Den.GT.0._r8)THEN
        DO io=1,NumShootChemOrgs
          ShootChemOrg_pft(ic,io,NZ)=ShootChemOrg_pft(ic,io,NZ)+Xsrc*Grow(io)/Den
        ENDDO
        DO L=NU,NK
          RootChemNonst_rpvr(ic,ipltroot,L,NZ)=RootChemNonst_rpvr(ic,ipltroot,L,NZ)+Xsrc*Down(L)/Den
          DO N=1,Myco_pft(NZ)
            RootChemNonst_rpvr(ic,N,L,NZ)=RootChemNonst_rpvr(ic,N,L,NZ)+Xsrc*StorIn(N,L)/Den
          ENDDO
        ENDDO
        ShootChem_pft(ic,NZ)=Xsrc*KeepFrac
      ENDIF

      ! Immobile chemical carried up by transpiration and not taken by growing organs
      ! is left in the leaves, where the water evaporates. The hour's xylem delivery is
      ! part of the source above and kept the same nonstructural share as the rest.
      IF(PlantChemGroup(ic)==ichem_immobile .AND. aS(ielmc,ichemorg_leaf).GT.TinyC)THEN
        Xdep=min(ShootChem_pft(ic,NZ),max(0._r8,ShootChemXylem_pft(ic,NZ))*KeepFrac)
        ShootChemOrg_pft(ic,ichemorg_leaf,NZ)=ShootChemOrg_pft(ic,ichemorg_leaf,NZ)+Xdep
        ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)-Xdep
      ENDIF

      call RootMycoChemExch(ic,NZ,aRN(Ec,:,:))

      ! Shoot organs losing C.
      Remob=0._r8
      IF(PlantChemGroup(ic)==ichem_nlike .AND. ShootAlive.GT.TinyC)Remob=PlantChemRemob(ic)
      Xdest=0._r8
      DO io=1,NumShootChemOrgs
        IF(dS(io).LE.0._r8 .OR. bS(ielmc,io).LE.0._r8)cycle
        Xlost=ShootChemOrg_pft(ic,io,NZ)*min(1._r8,dS(io)/bS(ielmc,io))
        Xrem =Xlost*RemC(io)/dS(io)
        Xexp =Xlost*LSC(io)/dS(io)
        ShootChemOrg_pft(ic,io,NZ)=ShootChemOrg_pft(ic,io,NZ)-Xlost
        Xdest(2)=Xdest(2)+Xrem
        IF(io==ichemorg_stdead)THEN
          call SplitShootExport(Xexp,FracLS,0._r8,Xdest,Retained)
        ELSE
          call SplitShootExport(Xexp,FracLS,Remob,Xdest,Retained)
        ENDIF
        ! the share not exported stays in dead tissue and in immobile-group organs other
        ! than the stalk reserve, and returns to the nonstructural pool otherwise
        IF(io==ichemorg_stdead .OR. (PlantChemGroup(ic)==ichem_immobile .AND. io/=ichemorg_reserve))THEN
          ShootChemOrg_pft(ic,io,NZ)=ShootChemOrg_pft(ic,io,NZ)+Xlost-Xrem-Xexp
          ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)+Retained
        ELSE
          ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)+Xlost-Xrem-Xexp+Retained
        ENDIF
      ENDDO
      ! The shoot nonstructural X pool shares one C carrier with seasonal storage. Immobile
      ! chemical in it is taken to be canopy-bound (xylem delivery not yet deposited), not
      ! storage, so it does not leave with the nonstructural C a harvest removes; it goes
      ! to litter and standing dead instead. Grazing, herbivory and fire take it with the tissue.
      NsSplit=FracRes
      IF(PlantChemGroup(ic)==ichem_immobile .AND. iHarvstType_pft(NZ)/=iharvtyp_grazing &
        .AND. iHarvstType_pft(NZ)/=iharvtyp_herbivo .AND. iHarvstType_pft(NZ)/=iharvtyp_fire)THEN
        NsSplit(2)=0._r8
        IF(FracRes(1)+FracRes(3).GT.0._r8)THEN
          NsSplit(1)=FracRes(1)/(FracRes(1)+FracRes(3))
          NsSplit(3)=FracRes(3)/(FracRes(1)+FracRes(3))
        ELSE
          NsSplit(1)=FracLS(1)
          NsSplit(3)=FracLS(3)
        ENDIF
      ENDIF
      IF(NsFrac.GT.0._r8)THEN
        Xexp=NsFrac*ShootChem_pft(ic,NZ)
        ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)-Xexp
        call SplitShootExport(Xexp,NsSplit,0._r8,Xdest,Retained)
      ENDIF
      IF(AllFrac.GT.0._r8)THEN
        Xexp=AllFrac*ShootChem_pft(ic,NZ)
        ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)-Xexp
        call SplitShootExport(Xexp,NsSplit,0._r8,Xdest,Retained)
        ! organ chemical leaves the site only as far as the harvest takes that organ class;
        ! the rest goes to litter and standing dead
        DO io=1,NumShootChemOrgs
          Xexp=AllFrac*ShootChemOrg_pft(ic,io,NZ)
          IF(Xexp.LE.0._r8)cycle
          ShootChemOrg_pft(ic,io,NZ)=ShootChemOrg_pft(ic,io,NZ)-Xexp
          OrgFrac(2)=FracRes(2)*Wt(io)
          IF(FracRes(1)+FracRes(3).GT.0._r8)THEN
            OrgFrac(1)=(1._r8-OrgFrac(2))*FracRes(1)/(FracRes(1)+FracRes(3))
            OrgFrac(3)=(1._r8-OrgFrac(2))*FracRes(3)/(FracRes(1)+FracRes(3))
          ELSE
            OrgFrac(1)=(1._r8-OrgFrac(2))*FracLS(1)
            OrgFrac(3)=(1._r8-OrgFrac(2))*FracLS(3)
          ENDIF
          call SplitShootExport(Xexp,OrgFrac,0._r8,Xdest,Retained)
        ENDDO
      ENDIF
      ! Chemical left in shoot tissue whose C is gone.
      DO io=1,NumShootChemOrgs
        IF(aS(ielmc,io).GT.TinyC .OR. ShootChemOrg_pft(ic,io,NZ).LE.0._r8)cycle
        IF(io/=ichemorg_stdead .AND. ShootAlive.GT.TinyC)THEN
          ShootChem_pft(ic,NZ)=ShootChem_pft(ic,NZ)+ShootChemOrg_pft(ic,io,NZ)
        ELSE
          Xdest(1)=Xdest(1)+ShootChemOrg_pft(ic,io,NZ)
        ENDIF
        ShootChemOrg_pft(ic,io,NZ)=0._r8
      ENDDO
      IF(ShootAlive.LE.TinyC .AND. ShootChem_pft(ic,NZ).GT.0._r8)THEN
        Xdest(1)=Xdest(1)+ShootChem_pft(ic,NZ)
        ShootChem_pft(ic,NZ)=0._r8
      ENDIF
      ShootChemOrg_pft(ic,ichemorg_stdead,NZ)=ShootChemOrg_pft(ic,ichemorg_stdead,NZ)+Xdest(3)
      ChemRemov(ic)=ChemRemov(ic)+Xdest(2)
      ! Shoot litter falls on the surface; without surface litter it follows the soil litter.
      IF(LayerLitrC(0).GT.0._r8 .OR. SoilLitrC.LE.0._r8)THEN
        call AddChemLitter(ic,0,NZ,LayerLitrC(0),Xdest(1))
      ELSE
        DO L=1,NLit
          call AddChemLitter(ic,L,NZ,LayerLitrC(L),Xdest(1)*LayerLitrC(L)/SoilLitrC)
        ENDDO
      ENDIF

      ! Root tissues losing C, layer by layer; the layer's root litter and burned root C
      ! carry the export, the burned share leaving the site.
      DO L=NU,NK
        ExportC=0._r8
        IF(L.LE.NLit)ExportC=LayerLitrC(L)
        FireC   =max(0._r8,RootLost2Fire_pvr(ielmc,L,NZ))
        ExportC =ExportC+FireC
        FireFrac=0._r8
        IF(ExportC.GT.0._r8)FireFrac=FireC/ExportC
        DecrC  =0._r8
        NsDecrC=0._r8
        DO N=1,Myco_pft(NZ)
          DecrC  =DecrC+max(0._r8,ChemRootStrutCarrBeg_rpvr(ielmc,N,L,NZ)-aRS(ielmc,N,L))
          NsDecrC=NsDecrC+max(0._r8,ChemRootNonstCarrBeg_rpvr(ielmc,N,L,NZ)-aRN(ielmc,N,L))
        ENDDO
        DecrC=DecrC+max(0._r8,ChemRootNodulCarrBeg_pvr(ielmc,L,NZ)-aRD(ielmc,L))
        ExpFrac=0._r8
        IF(DecrC.GT.0._r8)ExpFrac=min(1._r8,ExportC/DecrC)
        ResidC =max(0._r8,ExportC-DecrC)
        NsExpC =min(ResidC,NsDecrC)
        ResidC =ResidC-NsExpC
        AllFrac=0._r8
        IF(ResidC.GT.0._r8)AllFrac=ResidC/(sum(aRS(ielmc,:,L))+sum(aRN(ielmc,:,L))+aRD(ielmc,L)+ResidC)
        ! N-like remobilization from decreasing root and nodule structure, into root types
        ! with live C left in the layer
        RootRemob=0._r8
        IF(PlantChemGroup(ic)==ichem_nlike)THEN
          DO N=1,Myco_pft(NZ)
            IF(aRS(ielmc,N,L)+aRN(ielmc,N,L).GT.TinyC)RootRemob(N)=PlantChemRemob(ic)
          ENDDO
        ENDIF
        XlitL=0._r8
        XoutL=0._r8
        XretL=0._r8
        ! nodule structural decrease; the immobile group keeps the share not exported in
        ! the nodules, the N-like group returns it to the main root nonstructural pool,
        ! together with its remobilized share of the litter-bound export
        ShareC=max(0._r8,ChemRootNodulCarrBeg_pvr(ielmc,L,NZ)-aRD(ielmc,L))
        IF(ShareC.GT.0._r8)THEN
          Xlost=RootChemNodul_pvr(ic,L,NZ)*min(1._r8,ShareC/ChemRootNodulCarrBeg_pvr(ielmc,L,NZ))
          Xexp =ExpFrac*Xlost
          Xret =RootRemob(ipltroot)*(1._r8-FireFrac)*Xexp
          XoutL=XoutL+Xexp
          XretL=XretL+Xret
          RootChemNodul_pvr(ic,L,NZ)=RootChemNodul_pvr(ic,L,NZ)-Xlost
          IF(PlantChemGroup(ic)==ichem_immobile)THEN
            RootChemNodul_pvr(ic,L,NZ)=RootChemNodul_pvr(ic,L,NZ)+Xlost-Xexp
          ELSE
            RootChemNonst_rpvr(ic,ipltroot,L,NZ)=RootChemNonst_rpvr(ic,ipltroot,L,NZ)+Xlost-Xexp+Xret
          ENDIF
        ENDIF
        IF(AllFrac.GT.0._r8)THEN
          XoutL=XoutL+AllFrac*RootChemNodul_pvr(ic,L,NZ)
          RootChemNodul_pvr(ic,L,NZ)=(1._r8-AllFrac)*RootChemNodul_pvr(ic,L,NZ)
        ENDIF
        ! chemical left in nodules whose C is gone
        IF(aRD(ielmc,L).LE.TinyC .AND. RootChemNodul_pvr(ic,L,NZ).GT.0._r8)THEN
          IF(aRN(ielmc,ipltroot,L).GT.TinyC)THEN
            RootChemNonst_rpvr(ic,ipltroot,L,NZ)=RootChemNonst_rpvr(ic,ipltroot,L,NZ)+RootChemNodul_pvr(ic,L,NZ)
          ELSE
            XlitL=XlitL+RootChemNodul_pvr(ic,L,NZ)
          ENDIF
          RootChemNodul_pvr(ic,L,NZ)=0._r8
        ENDIF
        DO N=1,Myco_pft(NZ)
          ! structural decrease; the N-like group also returns its remobilized share of
          ! the litter-bound export to the nonstructural pool
          ShareC=max(0._r8,ChemRootStrutCarrBeg_rpvr(ielmc,N,L,NZ)-aRS(ielmc,N,L))
          IF(ShareC.GT.0._r8)THEN
            Xlost=RootChemStrut_rpvr(ic,N,L,NZ)*min(1._r8,ShareC/ChemRootStrutCarrBeg_rpvr(ielmc,N,L,NZ))
            Xexp =ExpFrac*Xlost
            Xret =RootRemob(N)*(1._r8-FireFrac)*Xexp
            XoutL=XoutL+Xexp
            XretL=XretL+Xret
            RootChemStrut_rpvr(ic,N,L,NZ)=RootChemStrut_rpvr(ic,N,L,NZ)-Xlost
            IF(PlantChemGroup(ic)==ichem_immobile)THEN
              RootChemStrut_rpvr(ic,N,L,NZ)=RootChemStrut_rpvr(ic,N,L,NZ)+Xlost-Xexp
            ELSE
              RootChemNonst_rpvr(ic,N,L,NZ)=RootChemNonst_rpvr(ic,N,L,NZ)+Xlost-Xexp+Xret
            ENDIF
          ENDIF
          ! nonstructural decrease meeting the remaining export
          ShareC=max(0._r8,ChemRootNonstCarrBeg_rpvr(ielmc,N,L,NZ)-aRN(ielmc,N,L))
          IF(NsExpC.GT.0._r8 .AND. ShareC.GT.0._r8)THEN
            ShareC=NsExpC*ShareC/NsDecrC
            Xexp=RootChemNonst_rpvr(ic,N,L,NZ)*ShareC/(aRN(ielmc,N,L)+ShareC)
            XoutL=XoutL+Xexp
            RootChemNonst_rpvr(ic,N,L,NZ)=RootChemNonst_rpvr(ic,N,L,NZ)-Xexp
          ENDIF
          ! remainder from all root tissue of the layer
          IF(AllFrac.GT.0._r8)THEN
            XoutL=XoutL+AllFrac*(RootChemStrut_rpvr(ic,N,L,NZ)+RootChemNonst_rpvr(ic,N,L,NZ))
            RootChemStrut_rpvr(ic,N,L,NZ)=(1._r8-AllFrac)*RootChemStrut_rpvr(ic,N,L,NZ)
            RootChemNonst_rpvr(ic,N,L,NZ)=(1._r8-AllFrac)*RootChemNonst_rpvr(ic,N,L,NZ)
          ENDIF
          ! chemical left in root tissue whose C is gone
          IF(aRS(ielmc,N,L).LE.TinyC .AND. RootChemStrut_rpvr(ic,N,L,NZ).GT.0._r8)THEN
            IF(aRN(ielmc,N,L).GT.TinyC)THEN
              RootChemNonst_rpvr(ic,N,L,NZ)=RootChemNonst_rpvr(ic,N,L,NZ)+RootChemStrut_rpvr(ic,N,L,NZ)
            ELSE
              XlitL=XlitL+RootChemStrut_rpvr(ic,N,L,NZ)
            ENDIF
            RootChemStrut_rpvr(ic,N,L,NZ)=0._r8
          ENDIF
          IF(aRS(ielmc,N,L).LE.TinyC .AND. aRN(ielmc,N,L).LE.TinyC .AND. RootChemNonst_rpvr(ic,N,L,NZ).GT.0._r8)THEN
            XlitL=XlitL+RootChemNonst_rpvr(ic,N,L,NZ)
            RootChemNonst_rpvr(ic,N,L,NZ)=0._r8
          ENDIF
        ENDDO
        ChemRemov(ic)=ChemRemov(ic)+FireFrac*XoutL
        XlitL=XlitL+(1._r8-FireFrac)*XoutL-XretL
        IF(L.LE.NLit)THEN
          call AddChemLitter(ic,L,NZ,LayerLitrC(L),XlitL)
        ELSE
          call AddChemLitter(ic,L,NZ,0._r8,XlitL)
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine PlantChemTissueDynamics
!------------------------------------------------------------------------------------------
  subroutine RootMycoChemExch(ic,NZ,CarrNonst)
  ! Description:
  ! Exchange one plant chemical between the root and each mycorrhizal
  ! nonstructural pool in every rooted layer, down the difference in chemical
  ! per unit carrier (nonstructural C, or N for the N-like group), as the plant
  ! exchanges nonstructural N and P. Each hour removes the fraction FMYC of
  ! the difference for the N-like and mobile groups and the chemical's own
  ! fraction for the immobile group. The flux never passes the equal
  ! concentration, so neither pool goes negative; chemical in a pool without
  ! carrier moves to the other pool at that rate.
  implicit none
  integer,  intent(in) :: ic                    !plant chemical index, [-]
  integer,  intent(in) :: NZ                    !plant index, [-]
  real(r8), intent(in) :: CarrNonst(:,:)        !nonstructural carrier mass after growth, (root type,layer), [g d-2]

  character(len=*), parameter :: subname='RootMycoChemExch'
  integer  :: N,L
  real(r8) :: Rate                              !fraction of the concentration difference removed this hour, [-]
  real(r8) :: CarrTot                           !root plus mycorrhizal carrier mass, [g d-2]
  real(r8) :: Flx                               !root-to-mycorrhiza chemical flux, [g d-2 h-1]

  call PrintInfo('beg '//subname)
  associate(                                                   &
    NU                 => plt_site%NU                        , & !input  :top soil layer index, [-]
    NK                 => plt_site%NK                        , & !input  :bottom hydrologically active layer index, [-]
    Myco_pft           => plt_morph%Myco_pft                 , & !input  :number of root/mycorrhizal types, (PFT), [-]
    RootChemNonst_rpvr => plt_rbgc%RootChemNonst_rpvr          & !inoput :root nonstructural chemical, (chem,root type,layer,PFT), [g d-2]
  )
  Rate=FMYC
  IF(PlantChemGroup(ic)==ichem_immobile)Rate=PlantChemMycoExch(ic)
  Rate=min(1._r8,max(0._r8,Rate))
  IF(Rate.GT.0._r8)THEN
    DO N=2,Myco_pft(NZ)
      DO L=NU,NK
        CarrTot=CarrNonst(ipltroot,L)+CarrNonst(N,L)
        IF(CarrTot.LE.TinyC)cycle
        Flx=Rate*(RootChemNonst_rpvr(ic,ipltroot,L,NZ)*CarrNonst(N,L) &
          -RootChemNonst_rpvr(ic,N,L,NZ)*CarrNonst(ipltroot,L))/CarrTot
        RootChemNonst_rpvr(ic,ipltroot,L,NZ) = RootChemNonst_rpvr(ic,ipltroot,L,NZ)-Flx
        RootChemNonst_rpvr(ic,N,L,NZ)        = RootChemNonst_rpvr(ic,N,L,NZ)+Flx
      ENDDO
    ENDDO
  ENDIF
  end associate
  call PrintInfo('end '//subname)
  end subroutine RootMycoChemExch
!------------------------------------------------------------------------------------------
  function HarvestedFrac(iclass,NZ) result(Frac)
  ! Description:
  ! Fraction of an organ class taken by harvest that leaves the site, from the
  ! plant management settings; 1 when the setting is undefined.
  implicit none
  integer, intent(in) :: iclass   !harvest organ class (leaf, fine non-leaf, stalk, standing dead), [-]
  integer, intent(in) :: NZ       !plant species index, [-]
  real(r8) :: Frac                !fraction removed off site, [-]

  character(len=*), parameter :: subname='HarvestedFrac'

  call PrintInfo('beg '//subname)
  Frac=plt_distb%FracBiomHarvsted(iHarvst_col,iclass,NZ)
  IF(Frac.LT.0._r8 .OR. Frac.GT.1._r8)Frac=1._r8
  call PrintInfo('end '//subname)
  end function HarvestedFrac
!------------------------------------------------------------------------------------------
  subroutine SplitShootExport(Xexp,Frac,Remob,Xdest,Retained)
  ! Description:
  ! Split chemical exported from shoot tissue among litter, off-site removal
  ! and standing dead in the proportions Frac, keeping the fraction Remob of
  ! the litter and standing-dead share in the plant.
  implicit none
  real(r8), intent(in)    :: Xexp       !exported chemical, [g d-2 h-1]
  real(r8), intent(in)    :: Frac(3)    !split to litter, removal and standing dead, summing to 1, [-]
  real(r8), intent(in)    :: Remob      !retained fraction of the litter and standing-dead share, [-]
  real(r8), intent(inout) :: Xdest(3)   !accumulated chemical to litter, removal and standing dead, [g d-2 h-1]
  real(r8), intent(out)   :: Retained   !chemical kept by the plant, [g d-2 h-1]

  character(len=*), parameter :: subname='SplitShootExport'
  real(r8) :: ToLitrSD   !chemical bound for litter or standing dead, [g d-2 h-1]

  call PrintInfo('beg '//subname)
  Xdest(2) = Xdest(2)+Frac(2)*Xexp
  ToLitrSD = (Frac(1)+Frac(3))*Xexp
  Retained = Remob*ToLitrSD
  ToLitrSD = ToLitrSD-Retained
  IF(Frac(1)+Frac(3).GT.0._r8)THEN
    Xdest(1) = Xdest(1)+ToLitrSD*Frac(1)/(Frac(1)+Frac(3))
    Xdest(3) = Xdest(3)+ToLitrSD*Frac(3)/(Frac(1)+Frac(3))
  ENDIF
  call PrintInfo('end '//subname)
  end subroutine SplitShootExport
!------------------------------------------------------------------------------------------
  subroutine AddChemLitter(ic,L,NZ,LayerC,ChemMass)
  ! Description:
  ! Add chemical to layer L of the litterfall, split among litter components
  ! and complexes in proportion to plant NZ's litterfall C there. Without
  ! litter C the chemical goes to the first component of the fine litter.
  implicit none
  integer,  intent(in) :: ic        !plant chemical index, [-]
  integer,  intent(in) :: L         !layer receiving the litter (0 = surface), [-]
  integer,  intent(in) :: NZ        !plant species index, [-]
  real(r8), intent(in) :: LayerC    !plant litterfall C in layer L, [g d-2 h-1]
  real(r8), intent(in) :: ChemMass  !chemical to add, [g d-2 h-1]

  character(len=*), parameter :: subname='AddChemLitter'
  integer :: K,M

  call PrintInfo('beg '//subname)
  associate(                                               &
    LitrfallElms_pvr => plt_bgcr%LitrfallElms_pvr        , & !input  :plant litterfall element, (element,component,complex,layer 0:JZ,PFT), [g d-2 h-1]
    k_fine_comp      => pltpar%k_fine_comp               , & !input  :fine litter complex index, [-]
    LitrfallChem_vr  => plt_rbgc%LitrfallChem_vr           & !inoput :chemical in litterfall summed over plants, (chem,component,complex,layer 0:JZ), [g d-2 h-1]
  )
  IF(ChemMass.GT.0._r8)THEN
    IF(LayerC.GT.0._r8)THEN
      DO K=1,pltpar%NumOfPlantLitrCmplxs
        DO M=1,pltpar%jsken
          LitrfallChem_vr(ic,M,K,L)=LitrfallChem_vr(ic,M,K,L)+ChemMass*max(0._r8,LitrfallElms_pvr(ielmc,M,K,L,NZ))/LayerC
        ENDDO
      ENDDO
    ELSE
      LitrfallChem_vr(ic,1,k_fine_comp,L)=LitrfallChem_vr(ic,1,k_fine_comp,L)+ChemMass
    ENDIF
  ENDIF
  end associate
  call PrintInfo('end '//subname)
  end subroutine AddChemLitter
end module PlantChemUptakeMod
