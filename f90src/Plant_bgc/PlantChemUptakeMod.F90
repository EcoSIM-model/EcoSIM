module PlantChemUptakeMod
  ! Description:
  ! Passive root uptake of plant chemicals other than C, N and P, and their
  ! xylem transport from root nonstructural pools to the shoot.
  ! Uptake follows the accepted root water uptake of the hour: chemical enters
  ! with water at the soil-solution concentration scaled by the transpiration
  ! stream concentration factor (TSCF), limited by the dissolved mass in each
  ! layer and shared among competing roots in proportion to demand. Xylem
  ! transport carries root-sap chemical upward with the same water flow.
  ! Plant chemical leaves the plant in proportion to the plant C lost each
  ! hour: shoot chemical with aboveground litterfall and off-site removal
  ! (harvest, grazing, fire), root chemical with belowground litterfall.
  ! Litter chemical is split among litter components and complexes like the
  ! litter C. The N-like group keeps a configured fraction of what would fall
  ! as litter. Exudation, phloem transport and organ assimilation are not
  ! yet represented.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use DebugToolMod,       only: PrintInfo
  use PlantChemConfigMod, only: NumPlantChems, PlantChemTSCF, PlantChemGroup, PlantChemRemob, &
                                ichem_nlike
  use PlantAPIData
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  public :: PlantChemUptake
  public :: PlantChemLitterfall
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
  subroutine PlantChemLitterfall(NP)
  ! Description:
  ! Remove plant chemical lost with this hour's litterfall and off-site
  ! removal, after plant growth and disturbance have been computed.
  ! Shoot chemical leaves in the fraction of shoot plus standing-dead C lost
  ! aboveground, LossFrac = loss/(remaining+loss); its litter share goes
  ! where the shoot litter falls and its off-site share is returned as
  ! removal. Root chemical leaves in the fraction of root C lost as soil
  ! litter and goes where the root litter falls. A tissue whose C is gone
  ! loses all its chemical. The N-like group keeps the fraction
  ! PlantChemRemob of its shoot litter share while shoot tissue remains.
  implicit none
  integer, intent(in) :: NP   !number of plant species in the column, [-]

  character(len=*), parameter :: subname='PlantChemLitterfall'
  real(r8), parameter :: TinyC=1.e-12_r8   !plant C below which a tissue is treated as gone, [g d-2]
  integer  :: ic,L,N,NZ,NL,NLit
  real(r8) :: LayerLitrC(0:size(plt_rbgc%LitrfallChem_vr,4)-1)   !litterfall C of one plant by layer, (layer 0:JZ), [g d-2 h-1]
  real(r8) :: RootLossL(size(plt_rbgc%RootChemNonst_rpvr,3))     !root chemical leaving the plant by layer, (layer), [g d-2 h-1]
  real(r8) :: SoilLitrC          !soil litterfall C of one plant, [g d-2 h-1]
  real(r8) :: RemovC             !off-site removal C, [g d-2 h-1]
  real(r8) :: ShootC             !shoot plus standing-dead C after the step, [g d-2]
  real(r8) :: RootC              !root C after the step, [g d-2]
  real(r8) :: ShootLossFrac      !fraction of shoot chemical leaving the plant, [-]
  real(r8) :: RootLossFrac       !fraction of root chemical leaving the plant, [-]
  real(r8) :: ShootLoss          !shoot chemical leaving the plant, [g d-2 h-1]
  real(r8) :: ShootLitr          !shoot chemical going to litter, [g d-2 h-1]
  real(r8) :: Retained           !N-like chemical kept by the plant, [g d-2 h-1]

  call PrintInfo('beg '//subname)
  associate(                                                       &
    ShootElms_pft          => plt_biom%ShootElms_pft             , & !input  :shoot element mass, (element,PFT), [g d-2]
    StandDeadStrutElms_pft => plt_biom%StandDeadStrutElms_pft    , & !input  :standing dead element mass, (element,PFT), [g d-2]
    RootElms_pft           => plt_biom%RootElms_pft              , & !input  :root element mass, (element,PFT), [g d-2]
    LitrfallElms_pvr       => plt_bgcr%LitrfallElms_pvr          , & !input  :plant litterfall element, (element,component,complex,layer 0:JZ,PFT), [g d-2 h-1]
    PlantElmDistLoss_pft   => plt_distb%PlantElmDistLoss_pft     , & !input  :plant element removed off site by disturbance, (element,PFT), [g d-2 h-1]
    ShootChem_pft          => plt_biom%ShootChem_pft             , & !inoput :shoot chemical, (chem,PFT), [g d-2]
    RootChemNonst_rpvr     => plt_rbgc%RootChemNonst_rpvr        , & !inoput :root nonstructural chemical, (chem,root type,layer,PFT), [g d-2]
    LitrfallChem_vr        => plt_rbgc%LitrfallChem_vr           , & !output :chemical in litterfall summed over plants, (chem,component,complex,layer 0:JZ), [g d-2 h-1]
    ChemRemov              => plt_rbgc%ChemRemov                   & !output :chemical removed off site, (chem), [g d-2 h-1]
  )
  LitrfallChem_vr = 0._r8
  ChemRemov       = 0._r8
  NL=size(RootLossL)
  ! Litterfall is defined only down to the deepest root layer; below it the array is not reset.
  NLit=min(plt_site%MaxNumRootLays,NL)
  DO NZ=1,NP
    LayerLitrC=0._r8
    DO L=0,NLit
      LayerLitrC(L)=sum(max(0._r8,LitrfallElms_pvr(ielmc,:,:,L,NZ)))
    ENDDO
    SoilLitrC = sum(LayerLitrC(1:NLit))
    RemovC    = max(0._r8,PlantElmDistLoss_pft(ielmc,NZ))
    ShootC    = max(0._r8,ShootElms_pft(ielmc,NZ)+StandDeadStrutElms_pft(ielmc,NZ))
    RootC     = max(0._r8,RootElms_pft(ielmc,NZ))

    IF(ShootC.LE.TinyC)THEN
      ShootLossFrac=1._r8
    ELSE
      ShootLossFrac=(LayerLitrC(0)+RemovC)/(ShootC+LayerLitrC(0)+RemovC)
    ENDIF
    IF(RootC.LE.TinyC)THEN
      RootLossFrac=1._r8
    ELSE
      RootLossFrac=SoilLitrC/(RootC+SoilLitrC)
    ENDIF

    DO ic=1,NumPlantChems
      ! Shoot: litter share and off-site share of the loss.
      ShootLoss=ShootLossFrac*ShootChem_pft(ic,NZ)
      IF(LayerLitrC(0)+RemovC.GT.0._r8)THEN
        ShootLitr=ShootLoss*LayerLitrC(0)/(LayerLitrC(0)+RemovC)
      ELSE
        ShootLitr=ShootLoss   !shoot gone without surface litter or removal
      ENDIF
      Retained=0._r8
      IF(PlantChemGroup(ic)==ichem_nlike .AND. ShootC.GT.TinyC)Retained=PlantChemRemob(ic)*ShootLitr
      ShootChem_pft(ic,NZ) = ShootChem_pft(ic,NZ)-ShootLoss+Retained
      ChemRemov(ic)        = ChemRemov(ic)+ShootLoss-ShootLitr
      ShootLitr            = ShootLitr-Retained

      ! Shoot litter falls on the surface; without surface litter it follows the soil litter.
      IF(LayerLitrC(0).GT.0._r8 .OR. SoilLitrC.LE.0._r8)THEN
        call AddChemLitter(ic,0,NZ,LayerLitrC(0),ShootLitr)
      ELSE
        DO L=1,NLit
          call AddChemLitter(ic,L,NZ,LayerLitrC(L),ShootLitr*LayerLitrC(L)/SoilLitrC)
        ENDDO
      ENDIF

      ! Root: the same fraction from every root population and layer.
      DO L=1,NL
        RootLossL(L)=RootLossFrac*sum(RootChemNonst_rpvr(ic,:,L,NZ))
        DO N=1,size(RootChemNonst_rpvr,2)
          RootChemNonst_rpvr(ic,N,L,NZ)=(1._r8-RootLossFrac)*RootChemNonst_rpvr(ic,N,L,NZ)
        ENDDO
      ENDDO
      ! Root litter goes where the root litter falls; without it, each layer keeps its own.
      IF(SoilLitrC.GT.0._r8)THEN
        DO L=1,NLit
          call AddChemLitter(ic,L,NZ,LayerLitrC(L),sum(RootLossL)*LayerLitrC(L)/SoilLitrC)
        ENDDO
      ELSE
        DO L=1,NL
          call AddChemLitter(ic,L,NZ,0._r8,RootLossL(L))
        ENDDO
      ENDIF
    ENDDO
  ENDDO
  end associate
  call PrintInfo('end '//subname)
  end subroutine PlantChemLitterfall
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
