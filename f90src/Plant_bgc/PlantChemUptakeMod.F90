module PlantChemUptakeMod
  ! Description:
  ! Passive root uptake of plant chemicals other than C, N and P, and their
  ! xylem transport from root nonstructural pools to the shoot.
  ! Uptake follows the accepted root water uptake of the hour: chemical enters
  ! with water at the soil-solution concentration scaled by the transpiration
  ! stream concentration factor (TSCF), limited by the dissolved mass in each
  ! layer and shared among competing roots in proportion to demand. Xylem
  ! transport carries root-sap chemical upward with the same water flow.
  ! Exudation, phloem transport, assimilation and litterfall are not yet
  ! represented.
  use data_kind_mod,      only: r8 => DAT_KIND_R8
  use DebugToolMod,       only: PrintInfo
  use PlantChemConfigMod, only: NumPlantChems, PlantChemTSCF
  use PlantAPIData
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  public :: PlantChemUptake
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
end module PlantChemUptakeMod
