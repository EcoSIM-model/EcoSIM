module ATSLitterMod
  ! Description:
  ! Litter handling of the ATS-coupled EcoSIM. The litter modes (SharedDataMod litter_mode, PK parameter
  ! "litter mode"):
  !   0  no surface litter layer (EcoSIM layer 0 has no volume), the legacy behavior;
  !   1  static litter: a litter layer of the initial carbon holds and evaporates water and insulates the
  !      soil; its carbon does not change;
  !   2  litterfall from the prescribed LAI and SAI and first-order decay of the litter, the carbon
  !      respired to CO2 (a diagnostic) and its N and P handed to the top soil layer;
  !   3  litterfall as in 2, the litter decomposed by the microbial model: the litter layer is in
  !      equilibrium with the air for its gases, its CO2 is a diagnostic, its mineral N and P and the
  !      dissolved organic matter its drainage carries go to the top soil layer as sources of the
  !      transported tracers, its microbial residue and mixing go to the soil organic matter.
  ! EcoSIM owns the water of the litter layer: rain and melt on the litter and its evaporation are EcoSIM
  ! processes, the water above the holding capacity of the litter drains to the ATS surface (the surface water
  ! and energy source of the PK), see SurfLitrSoilWaterExchangeM. The module gathers the start-up seeding of the
  ! litter complexes, the hourly refresh of the litter properties, the hourly litter inputs and the litter
  ! outputs and ledgers (water, carbon), so that the coupled initialization and advance only call into it.
  use data_kind_mod,   only : r8 => DAT_KIND_R8
  use DebugToolMod,    only : PrintInfo
  use abortutils,      only : endrun, iulog
  use EcoSIMCtrlMod,   only : ldo_sp_mode, microbial_model
  use EcoSIMCtrlDataType, only : ats_litter_microbes, ats_litter_drains
  use EcoSiMParDataMod, only : micpar, pltpar
  use ElmIDMod,        only : ielmc, ielmn, ielmp, ipltroot
  use EcoSimConst,     only : cpo, cpw, cpi, DENSICE
  use CanopyDataType,  only : CanopySapwoodC_pft, PlantElmAllocMat4Litr
  use GridDataType,    only : NU_col, NL_col, AREA_3D
  use Hour1Mod,        only : UpdateLiterPropertz, GetSurfResidualProperties, SetTracerPropertyInLiterAir
  use MicrobialDiagMod, only : sumSurfOMCK
  use RedistMod,       only : SumSurfMicBGCFluxes
  use TracerPropMod,   only : gas_solubility
  use ChemTranspDataType, only : GasSolbility_vr
  use MicrobialDataType, only : LitrC2Soil_col
  use SoilBGCDataType, only : trcs_RMicbUptake_vr, RNut_MicbRelease_vr, trcs_solml_vr, trc_solcl_vr, trcg_gascl_vr
  use MiniFuncMod,     only : gOC_to_m3_OM
  use PlantTraitDataType, only : SLA1_pft, rNCLeaf_pft, rPCLeaf_pft, rNCStalk_pft, rPCStalk_pft
  use RootDataType,    only : PopuRootMycoC_pvr
  use SharedDataMod,   only : num_pfts, a_CumDepz2LayBottom_vr, litter_mode, litter_carbon, &
    litter_background_rate, litter_decay_rate, a_LAI, a_SAI, a_PFT, a_NU, a_Volume, a_MFrac_ss_source, &
    a_LitterC, a_LitterWaterStore, a_LitterRain, a_LitterDrain, a_LitterNetFlux, a_LitterInputC, a_LitterRespC, &
    a_LitterLeachC, a_LitterToSoilC, &
    a_LAIPrev, a_SAIPrev, a_LitterOM, a_LitterOMAct, a_LitterResdu, a_LitterDOM
  use ATSTracerMapMod, only : species_map, n_mapped_species, PHASE_SOLUTE, PHASE_DOM
  use TracerIDMod,     only : ids_NH4, ids_NO3, ids_NO2, ids_H2PO4, ids_H1PO4, idom_DOC, idom_DON, idom_DOP, idom_acetate, &
    idg_beg, idg_NH3, idg_NH3B, idg_CO2, idg_CH4, ids_NH4B, ids_NO3B, ids_NO2B, ids_H2PO4B, ids_H1PO4B
  use SoilHeatDataType, only : VHeatCapacity_vr, TKS_vr, TCS_vr
  use SoilPropertyDataType, only : SoilBulkDensity_vr, FracSoiAsMicP_vr
  use SoilWaterDataType, only : VLWatMicP_vr, VLiceMicP_vr
  use SOMDataType,     only : SolidOM_vr, SolidOMAct_vr, CNOSC_vr, CPOSC_vr, DOM_MicP_vr, DOM_MacP_vr, SorbedOM_vr, OMBioResdu_vr, &
    RSC_vr, RSN_vr, RSP_vr, CSoilOrgM_vr, SoilOrgM_vr
  use SnowDataType,    only : WatConvSno2LitR_snvr
  use SurfLitterDataType, only : SurfLitterC_col, RC0ff_col, Rain2LitR_col, WatFLoLitr2SoilM_col, &
    WatFLoLitr2MacPM_col, WatFLo2LitR_col, VWatLitRHoldCapcity_col
  use EcoSIMSolverPar, only : NPH
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  ! Number of kinetic fractions of a litter complex: protein, carbohydrate,
  ! cellulose, lignin (micpar%jsken).
  integer, parameter :: nkinetic = 4

  ! Start-up litter: fraction of the layer's bulk organic matter placed in each
  ! litter complex (the remainder stays in the bulk SOM complexes).
  real(r8), parameter :: seed_frac_woody  = 0.05_r8
  real(r8), parameter :: seed_frac_fine   = 0.10_r8
  real(r8), parameter :: seed_frac_manure = 0.02_r8

  ! Root turnover (prescribed phenology with the microbial model):
  ! fine roots 0.5 yr-1, coarse roots 0.05 yr-1 and a mass of 20% of the fine roots.
  real(r8), parameter :: hrs_per_yr          = 8760.0_r8
  real(r8), parameter :: k_fine_root_hr      = 0.5_r8/hrs_per_yr    ! fine root turnover [h-1]
  real(r8), parameter :: k_coarse_root_hr    = 0.05_r8/hrs_per_yr   ! coarse root turnover [h-1]
  real(r8), parameter :: coarse_root_ratio   = 0.20_r8              ! coarse root C per fine root C [-]
  ! Kinetic fractions (protein, carbohydrate, cellulose, lignin) of root litter,
  ! as in InitSOMBGCMod for subsurface roots.
  real(r8), parameter :: frac_fine_root(nkinetic)   = (/0.02_r8, 0.06_r8, 0.34_r8, 0.58_r8/)
  real(r8), parameter :: frac_woody_root(nkinetic)  = (/0.00_r8, 0.00_r8, 0.20_r8, 0.80_r8/)

  ! Start-up surface litter (litter modes >= 1): split of the initial litter carbon between the woody and
  ! fine litter complexes, and its N:C and P:C ratios of foliar litter (C:N 50, C:P 800).
  real(r8), parameter :: litter_woody_fraction = 0.20_r8
  real(r8), parameter :: litter_NC_ratio       = 1.0_r8/50.0_r8
  real(r8), parameter :: litter_PC_ratio       = 1.0_r8/800.0_r8

  ! Litterfall of the prescribed canopy (litter modes >= 2). The litter of an hour is the larger of the
  ! carbon of the leaf area lost since the last hour (senescence) and the background turnover of the leaf
  ! carbon (litter_background_rate), so that a season of falling LAI is not counted twice.
  ! Fraction of the leaf N and P taken back by the plant before the leaves fall, applied to the maximum
  ! leaf N:C and P:C ratios of the PFT.
  real(r8), parameter :: resorption_N = 0.5_r8
  real(r8), parameter :: resorption_P = 0.5_r8
  ! Woody litterfall (twigs and branches), fraction of the sapwood carbon per year, besides the stem area lost
  real(r8), parameter :: k_woody_litter_yr = 0.02_r8
  ! N:C and P:C of woody litter when the PFT has no stalk ratios
  real(r8), parameter :: woody_NC_ratio = 1.0_r8/300.0_r8
  real(r8), parameter :: woody_PC_ratio = 1.0_r8/3000.0_r8
  ! Kinetic fractions (protein, carbohydrate, cellulose, lignin) of foliar and woody litter when the PFT
  ! table of the plant model is not filled: deciduous tree foliage and stalk of InitPlantMod.
  real(r8), parameter :: frac_foliar_default(nkinetic) = (/0.07_r8, 0.34_r8, 0.36_r8, 0.23_r8/)
  real(r8), parameter :: frac_woody_default(nkinetic)  = (/0.0_r8, 0.045_r8, 0.66_r8, 0.295_r8/)
  ! First-order decay of the litter without the microbial model (litter mode 2): litter_decay_rate at
  ! 15 C and a litter at its holding capacity, Q10 of the temperature response, no decay when frozen.
  real(r8), parameter :: decay_Tref = 288.15_r8
  real(r8), parameter :: decay_Q10  = 2.0_r8
  real(r8), parameter :: TFreeze    = 273.15_r8

  ! Solutes the litter hands to the top soil layer of ATS (hourly, per grid cell area): their EcoSIM
  ! identity in the species map of the tracer interface. Mass in the units of EcoSIM (g N, g P, g C),
  ! exported with the molar weight of the species as the microbial sources are (PackSourceFromEcoSIM).
  integer, parameter :: nlit_sol = 9
  integer, parameter :: ilit_NH4 = 1, ilit_NO3 = 2, ilit_PO4 = 3, ilit_DOC = 4, ilit_DON = 5, ilit_DOP = 6, ilit_ace = 7, &
    ilit_NO2 = 8, ilit_HPO4 = 9
  integer :: lit_phase(nlit_sol), lit_eid(nlit_sol)
  real(r8), allocatable :: LitterSolute2Soil(:,:)  ! hourly mass to the top soil layer (nlit_sol,NYS) [g d-2 h-1]

  public :: ConfigureLitter
  public :: InitLitterLayers
  public :: UpdateLitterProperties
  public :: ApplyLitterInputs
  public :: PrepareLitterMicrobes
  public :: CollectLitterMicrobes
  public :: FinalizeLitterHour
  public :: DeliverLitterSolutes
  public :: StageLitterState
  public :: RestoreLitterState

  contains

!------------------------------------------------------------------------------------------
  subroutine ConfigureLitter()
  ! Description:
  ! Check the litter mode against the model switches and set the control variables that tell the model
  ! how the litter layer is handled: whether the microbial model processes layer 0 (mode 3 only; the litter of
  ! the modes 1 and 2 does not decompose by microbes) and whether EcoSIM drains the litter water
  ! (every mode with a litter layer). Called before the seeding of the litter layers.
  implicit none
  character(len=*), parameter :: subname='ConfigureLitter'

  call PrintInfo('beg '//subname)
  if (litter_mode < 0 .or. litter_mode > 3) then
    write(iulog,*) trim(mod_filename)//': litter_mode must be 0 to 3, got ',litter_mode
    call endrun(trim(mod_filename)//' at line',__LINE__)
  endif
  if (litter_mode >= 2 .and. .not.ldo_sp_mode) then
    write(iulog,*) trim(mod_filename)//': litter_mode >= 2 takes the litterfall from the prescribed phenology'
    call endrun(trim(mod_filename)//' at line',__LINE__)
  endif
  if (litter_mode == 3 .and. .not.microbial_model) then
    write(iulog,*) trim(mod_filename)//': litter_mode = 3 decomposes the litter with the microbial model'
    call endrun(trim(mod_filename)//' at line',__LINE__)
  endif
  ats_litter_drains   = (litter_mode >= 1)
  ats_litter_microbes = (litter_mode == 0 .or. litter_mode == 3)
  call PrintInfo('end '//subname)
  end subroutine ConfigureLitter

!------------------------------------------------------------------------------------------
  subroutine InitLitterLayers(NYS,NX)
  ! Description:
  ! Seed the woody, fine and manure litter complexes of every soil layer with a
  ! fraction of the layer's bulk organic matter, so that the decomposition of
  ! the litter pools is active. RSC/RSN/RSP_vr are per horizontal area
  ! [g m-2]; InitLitterProfile in startsim turns them into the concentrations
  ! that populate SolidOM_vr. Called before startsim.
  implicit none
  integer, intent(in) :: NYS  ! number of columns
  integer, intent(in) :: NX   ! horizontal index of the column set
  character(len=*), parameter :: subname='InitLitterLayers'
  integer  :: NY,L
  real(r8) :: dzLayer          ! layer thickness [m]
  real(r8) :: SoilMassPerArea  ! soil mass of the layer per horizontal area [Mg m-2]

  call PrintInfo('beg '//subname)
  ! the solutes the litter hands to the soil
  if (allocated(LitterSolute2Soil)) deallocate(LitterSolute2Soil)
  allocate(LitterSolute2Soil(nlit_sol,NYS)); LitterSolute2Soil = 0.0_r8
  lit_phase(ilit_NH4) = PHASE_SOLUTE; lit_eid(ilit_NH4) = ids_NH4
  lit_phase(ilit_NO3) = PHASE_SOLUTE; lit_eid(ilit_NO3) = ids_NO3
  lit_phase(ilit_PO4) = PHASE_SOLUTE; lit_eid(ilit_PO4) = ids_H2PO4
  lit_phase(ilit_DOC) = PHASE_DOM;    lit_eid(ilit_DOC) = idom_DOC
  lit_phase(ilit_DON) = PHASE_DOM;    lit_eid(ilit_DON) = idom_DON
  lit_phase(ilit_DOP) = PHASE_DOM;    lit_eid(ilit_DOP) = idom_DOP
  lit_phase(ilit_ace) = PHASE_DOM;    lit_eid(ilit_ace) = idom_acetate
  lit_phase(ilit_NO2) = PHASE_SOLUTE; lit_eid(ilit_NO2) = ids_NO2
  lit_phase(ilit_HPO4) = PHASE_SOLUTE; lit_eid(ilit_HPO4) = ids_H1PO4
  associate(                                                          &
    k_woody_comp => micpar%k_woody_comp,                              & ! index of the woody litter complex [-]
    k_fine_comp  => micpar%k_fine_comp,                               & ! index of the fine litter complex [-]
    k_manure     => micpar%k_manure                                   & ! index of the manure litter complex [-]
  )
  do NY=1,NYS
    do L=NU_col(NY,NX),NL_col(NY,NX)
      ! the seeds are per horizontal area: the fraction of the layer's concentration [g Mg-1] times the
      ! soil mass of the layer per area [Mg m-2] (VLSoilMicPMass_vr/area), so that InitLitterProfile recovers the same fraction
      dzLayer = a_CumDepz2LayBottom_vr(L,NY)
      if (L > NU_col(NY,NX)) dzLayer = dzLayer - a_CumDepz2LayBottom_vr(L-1,NY)
      SoilMassPerArea = SoilBulkDensity_vr(L,NY,NX)*FracSoiAsMicP_vr(L,NY,NX)*dzLayer

      RSC_vr(k_woody_comp,L,NY,NX) = seed_frac_woody*CSoilOrgM_vr(ielmc,L,NY,NX)*SoilMassPerArea
      RSN_vr(k_woody_comp,L,NY,NX) = seed_frac_woody*CSoilOrgM_vr(ielmn,L,NY,NX)*SoilMassPerArea
      RSP_vr(k_woody_comp,L,NY,NX) = seed_frac_woody*CSoilOrgM_vr(ielmp,L,NY,NX)*SoilMassPerArea

      RSC_vr(k_fine_comp,L,NY,NX)  = seed_frac_fine*CSoilOrgM_vr(ielmc,L,NY,NX)*SoilMassPerArea
      RSN_vr(k_fine_comp,L,NY,NX)  = seed_frac_fine*CSoilOrgM_vr(ielmn,L,NY,NX)*SoilMassPerArea
      RSP_vr(k_fine_comp,L,NY,NX)  = seed_frac_fine*CSoilOrgM_vr(ielmp,L,NY,NX)*SoilMassPerArea

      RSC_vr(k_manure,L,NY,NX)     = seed_frac_manure*CSoilOrgM_vr(ielmc,L,NY,NX)*SoilMassPerArea
      RSN_vr(k_manure,L,NY,NX)     = seed_frac_manure*CSoilOrgM_vr(ielmn,L,NY,NX)*SoilMassPerArea
      RSP_vr(k_manure,L,NY,NX)     = seed_frac_manure*CSoilOrgM_vr(ielmp,L,NY,NX)*SoilMassPerArea
    enddo
    ! the surface litter layer (L=0): the initial litter carbon of the PK per horizontal area, woody and fine complexes
    if (litter_mode >= 1) then
      RSC_vr(k_woody_comp,0,NY,NX) = litter_woody_fraction*litter_carbon
      RSC_vr(k_fine_comp,0,NY,NX)  = (1.0_r8-litter_woody_fraction)*litter_carbon
      RSC_vr(k_manure,0,NY,NX)     = 0.0_r8
      RSN_vr(:,0,NY,NX)            = litter_NC_ratio*RSC_vr(:,0,NY,NX)
      RSP_vr(:,0,NY,NX)            = litter_PC_ratio*RSC_vr(:,0,NY,NX)
    endif
  enddo
  end associate
  call PrintInfo('end '//subname)
  end subroutine InitLitterLayers

!------------------------------------------------------------------------------------------
  subroutine UpdateLitterProperties(I,J,NYS,NX,DepthSurfWatIce)
  ! Description:
  ! Refresh the properties of the litter layer at the start of an hour, as hour1 does in the standalone
  ! model (which the coupled model does not run): the carbon of the litter complexes, the water holding
  ! capacity, volume, porosity and hydraulic limits of the litter from it, then its water contents and
  ! matric potential. The litter keeps its temperature when its carbon changes: the matter that litterfall
  ! adds and decay removes is at the temperature of the litter. A litter that appears (zero heat capacity
  ! before) starts at the temperature of the top soil layer. The hourly accumulators of the litter (the
  ! precipitation to the litter, the litterfall, the respiration and the solutes to the soil) are reset here
  ! (hour1 does it for the precipitation in the standalone). Without a litter layer (mode 0) nothing changes.
  implicit none
  integer,  intent(in)  :: I,J                    ! day of year and hour of the day
  integer,  intent(in)  :: NYS                    ! number of columns
  integer,  intent(in)  :: NX                     ! horizontal index of the column set
  real(r8), intent(out) :: DepthSurfWatIce(NYS)   ! depth of the mobile water and ice of the litter [m]
  character(len=*), parameter :: subname='UpdateLitterProperties'
  integer  :: NY
  real(r8) :: HeatCapOld       ! heat capacity of the litter before the refresh [MJ d-2 K-1]

  call PrintInfo('beg '//subname)
  DepthSurfWatIce(:) = 0.0_r8
  if (litter_mode >= 1) then
    LitterSolute2Soil(:,:) = 0.0_r8
    do NY=1,NYS
      Rain2LitR_col(NY,NX)  = 0.0_r8
      a_LitterInputC(NY)    = 0.0_r8
      a_LitterRespC(NY)     = 0.0_r8
      a_LitterLeachC(NY)    = 0.0_r8
      a_LitterToSoilC(NY)   = 0.0_r8
      LitrC2Soil_col(NY,NX) = 0.0_r8
      HeatCapOld = VHeatCapacity_vr(0,NY,NX)
      call sumSurfOMCK(NY,NX,SurfLitterC_col(:,NY,NX),RC0ff_col(NY,NX))
      call UpdateLiterPropertz(NX,NX,NY,NY)
      call GetSurfResidualProperties(I,J,NY,NX,DepthSurfWatIce(NY))
      VHeatCapacity_vr(0,NY,NX) = cpo*gOC_to_m3_OM(SoilOrgM_vr(ielmc,0,NY,NX))+cpw*VLWatMicP_vr(0,NY,NX) &
        +cpi*VLiceMicP_vr(0,NY,NX)
      if (HeatCapOld <= 0.0_r8 .and. VHeatCapacity_vr(0,NY,NX) > 0.0_r8) &
        TKS_vr(0,NY,NX) = TKS_vr(NU_col(NY,NX),NY,NX)
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine UpdateLitterProperties

!------------------------------------------------------------------------------------------
  subroutine FinalizeLitterHour(NYS,NX)
  ! Description:
  ! Close the hour of the litter layer: the carbon of the litter complexes from the organic matter pools
  ! (the input of the litter properties of the next hour) and the litter outputs and ledger: carbon, water
  ! store, the precipitation (rain and the meltwater of the snowpack) that reached the litter and the water
  ! it drained to the ATS surface this hour and the carbon it handed to the soil this hour. The carbon of the
  ! layer (SurfLitterC_col) is that of every pool of the litter complexes: litter, microbial biomass and residue,
  ! dissolved and sorbed organic carbon.
  implicit none
  integer, intent(in) :: NYS   ! number of columns
  integer, intent(in) :: NX    ! horizontal index of the column set
  character(len=*), parameter :: subname='FinalizeLitterHour'
  integer :: NY

  call PrintInfo('beg '//subname)
  if (litter_mode >= 1) then
    do NY=1,NYS
      call sumSurfOMCK(NY,NX,SurfLitterC_col(:,NY,NX),RC0ff_col(NY,NX))
      a_LitterC(NY)          = SUM(SurfLitterC_col(:,NY,NX))
      a_LitterWaterStore(NY) = VLWatMicP_vr(0,NY,NX)+DENSICE*VLiceMicP_vr(0,NY,NX)
      a_LitterRain(NY)       = Rain2LitR_col(NY,NX)+SUM(WatConvSno2LitR_snvr(:,NY,NX))
      a_LitterDrain(NY)      = SUM(WatFLoLitr2SoilM_col(1:NPH,NY,NX))+SUM(WatFLoLitr2MacPM_col(1:NPH,NY,NX))
      a_LitterNetFlux(NY)    = WatFLo2LitR_col(NY,NX)
      a_LitterToSoilC(NY)    = LitrC2Soil_col(NY,NX)
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine FinalizeLitterHour

!------------------------------------------------------------------------------------------
  subroutine ApplyLitterInputs(NYS,NX)
  ! Description:
  ! The hourly litter inputs of the plants and, without the microbial model, the decay of the litter:
  !   - root turnover (prescribed phenology with the microbial model), into the soil layers;
  !   - litter modes >= 2: the foliar and woody litterfall of the prescribed canopy into the litter layer;
  !   - litter mode 2: the first-order decay of the litter layer.
  ! The litter of mode 3 is decomposed by the microbial model, which runs after this call.
  implicit none
  integer, intent(in) :: NYS  ! number of columns
  integer, intent(in) :: NX   ! horizontal index of the column set
  character(len=*), parameter :: subname='ApplyLitterInputs'
  integer :: NY

  call PrintInfo('beg '//subname)
  do NY=1,NYS
    if (ldo_sp_mode .and. microbial_model) call ApplyRootTurnoverLitter(NY,NX)
    if (litter_mode >= 2) call ApplyCanopyLitterfall(NY,NX)
    if (litter_mode == 2) call DecayLitterFirstOrder(NY,NX)
  enddo
  call PrintInfo('end '//subname)
  end subroutine ApplyLitterInputs

!------------------------------------------------------------------------------------------
  subroutine ApplyCanopyLitterfall(NY,NX)
  ! Description:
  ! Foliar and woody litterfall of the prescribed canopy of one column into the litter layer (layer 0),
  ! for every PFT. Foliar litter, into the fine litter complex, is the larger of the carbon of the leaf
  ! area lost since the previous hour (LAI lost over the specific leaf area SLA1) and the background
  ! turnover of the leaf carbon (litter_background_rate); its N and P are the maximum leaf N:C and P:C
  ! of the PFT less the resorbed share. Woody litter, into the woody complex, is the larger of the
  ! sapwood carbon of the stem area lost and the twig and branch fall of the sapwood carbon. The
  ! carbon enters the litter from the plant: the prescribed canopy has no carbon budget of its own to
  ! take it from (see the C ledger in a_LitterInputC). The first hour only records the canopy areas.
  implicit none
  integer, intent(in) :: NY   ! column index
  integer, intent(in) :: NX   ! horizontal index of the column set
  character(len=*), parameter :: subname='ApplyCanopyLitterfall'
  integer  :: NZ
  real(r8) :: area                  ! horizontal area of the column [m2]
  real(r8) :: leafC                 ! leaf and sheath carbon of the PFT [g C d-2]
  real(r8) :: woodCperSAI           ! sapwood carbon per unit of stem area [g C m-2]
  real(r8) :: dCfol,dNfol,dPfol     ! foliar litter of the hour: C, N, P [g d-2]
  real(r8) :: dCwood,dNwood,dPwood  ! woody litter of the hour: C, N, P [g d-2]
  real(r8) :: rN,rP                 ! N:C and P:C of the litter [g g-1]
  real(r8) :: frac(nkinetic)        ! kinetic fractions of the litter [-]

  call PrintInfo('beg '//subname)
  associate(                                                          &
    k_woody_comp => micpar%k_woody_comp,                              & ! index of the woody litter complex [-]
    k_fine_comp  => micpar%k_fine_comp                                & ! index of the fine litter complex [-]
  )
  area = AREA_3D(3,NU_col(NY,NX),NY,NX)
  do NZ=1,num_pfts
    if (a_PFT(NZ,NY) <= 0) cycle
    if (a_LAIPrev(NZ,NY,1) < 0.0_r8 .or. a_SAIPrev(NZ,NY,1) < 0.0_r8) then
      a_LAIPrev(NZ,NY,1) = a_LAI(NZ,NY)
      a_SAIPrev(NZ,NY,1) = a_SAI(NZ,NY)
      cycle
    endif

    dCfol = 0.0_r8
    if (SLA1_pft(NZ,NY,NX) > 0.0_r8) then
      leafC = a_LAI(NZ,NY)*area/SLA1_pft(NZ,NY,NX)
      dCfol = max(max(0.0_r8,a_LAIPrev(NZ,NY,1)-a_LAI(NZ,NY))*area/SLA1_pft(NZ,NY,NX), &
        litter_background_rate/hrs_per_yr*leafC)
    endif
    if (dCfol > 0.0_r8) then
      rN = litter_NC_ratio
      if (rNCLeaf_pft(NZ,NY,NX) > 0.0_r8) rN = (1.0_r8-resorption_N)*rNCLeaf_pft(NZ,NY,NX)
      rP = litter_PC_ratio
      if (rPCLeaf_pft(NZ,NY,NX) > 0.0_r8) rP = (1.0_r8-resorption_P)*rPCLeaf_pft(NZ,NY,NX)
      dNfol = rN*dCfol
      dPfol = rP*dCfol
      call LitterKineticFractions(NZ,NY,NX,pltpar%ifoliar,frac_foliar_default,frac)
      call AddOMToComplex(NY,NX,0,k_fine_comp,dCfol,dNfol,dPfol,frac)
    endif

    dCwood = 0.0_r8
    woodCperSAI = 0.0_r8
    if (a_SAI(NZ,NY) > 0.0_r8 .and. area > 0.0_r8) woodCperSAI = CanopySapwoodC_pft(NZ,NY,NX)/(a_SAI(NZ,NY)*area)
    dCwood = max(max(0.0_r8,a_SAIPrev(NZ,NY,1)-a_SAI(NZ,NY))*area*woodCperSAI, &
      k_woody_litter_yr/hrs_per_yr*CanopySapwoodC_pft(NZ,NY,NX))
    if (dCwood > 0.0_r8) then
      rN = woody_NC_ratio
      if (rNCStalk_pft(NZ,NY,NX) > 0.0_r8) rN = rNCStalk_pft(NZ,NY,NX)
      rP = woody_PC_ratio
      if (rPCStalk_pft(NZ,NY,NX) > 0.0_r8) rP = rPCStalk_pft(NZ,NY,NX)
      dNwood = rN*dCwood
      dPwood = rP*dCwood
      call LitterKineticFractions(NZ,NY,NX,pltpar%istalk,frac_woody_default,frac)
      call AddOMToComplex(NY,NX,0,k_woody_comp,dCwood,dNwood,dPwood,frac)
    endif

    a_LitterInputC(NY)   = a_LitterInputC(NY)+dCfol+dCwood
    a_LAIPrev(NZ,NY,1)   = a_LAI(NZ,NY)
    a_SAIPrev(NZ,NY,1)   = a_SAI(NZ,NY)
  enddo
  end associate
  call PrintInfo('end '//subname)
  end subroutine ApplyCanopyLitterfall

!------------------------------------------------------------------------------------------
  subroutine LitterKineticFractions(NZ,NY,NX,igroup,default,frac)
  ! Description:
  ! Kinetic fractions (protein, carbohydrate, cellulose, lignin) of the litter of a plant group
  ! (foliar, stalk) of a PFT: the table of the plant model when it is filled (the shares add up to
  ! one), else the default table of deciduous trees.
  implicit none
  integer,  intent(in)  :: NZ,NY,NX                ! PFT, column and horizontal index
  integer,  intent(in)  :: igroup                  ! litter group of the plant (pltpar%ifoliar, istalk)
  real(r8), intent(in)  :: default(nkinetic)       ! fractions when the plant table is empty [-]
  real(r8), intent(out) :: frac(nkinetic)          ! kinetic fractions [-]
  character(len=*), parameter :: subname='LitterKineticFractions'

  call PrintInfo('beg '//subname)
  frac = PlantElmAllocMat4Litr(ielmc,igroup,1:nkinetic,NZ,NY,NX)
  if (abs(sum(frac)-1.0_r8) > 0.01_r8) frac = default
  call PrintInfo('end '//subname)
  end subroutine LitterKineticFractions

!------------------------------------------------------------------------------------------
  subroutine DecayLitterFirstOrder(NY,NX)
  ! Description:
  ! First-order decay of the litter layer without the microbial model (litter mode 2): every
  ! kinetic fraction of the woody and fine complexes loses the fraction 1-exp(-k) of its C, N and P
  ! in an hour, with k = litter_decay_rate at 15 C, times a Q10 of 2 for the litter temperature and the
  ! water of the litter relative to its holding capacity; none when frozen. The carbon is respired
  ! to CO2 and emitted to the air (a_LitterRespC), the N and P are handed to the top soil layer as NH4 and
  ! phosphate (LitterSolute2Soil; without the microbial model there is no tracer to carry them and they leave
  ! the ledger).
  implicit none
  integer, intent(in) :: NY   ! column index
  integer, intent(in) :: NX   ! horizontal index of the column set
  character(len=*), parameter :: subname='DecayLitterFirstOrder'
  integer  :: M,K,iK
  real(r8) :: rate           ! decay constant of the hour [h-1]
  real(r8) :: fdecay         ! fraction of every pool lost in the hour [-]
  real(r8) :: dC,dN,dP       ! loss of one pool [g d-2]
  real(r8) :: sumC,sumN,sumP ! loss of the litter layer [g d-2]

  call PrintInfo('beg '//subname)
  associate(                                                          &
    k_woody_comp => micpar%k_woody_comp,                              & ! index of the woody litter complex [-]
    k_fine_comp  => micpar%k_fine_comp,                               & ! index of the fine litter complex [-]
    jsken        => micpar%jsken                                      & ! number of kinetic fractions [-]
  )
  if (TKS_vr(0,NY,NX) > TFreeze .and. VWatLitRHoldCapcity_col(NY,NX) > 0.0_r8) then
    rate = litter_decay_rate/hrs_per_yr*decay_Q10**((TKS_vr(0,NY,NX)-decay_Tref)/10.0_r8) &
      *min(1.0_r8,VLWatMicP_vr(0,NY,NX)/VWatLitRHoldCapcity_col(NY,NX))
    fdecay = 1.0_r8-exp(-rate)
    sumC = 0.0_r8; sumN = 0.0_r8; sumP = 0.0_r8
    do iK=1,2
      K = k_woody_comp
      if (iK == 2) K = k_fine_comp
      do M=1,jsken
        dC = fdecay*SolidOM_vr(ielmc,M,K,0,NY,NX)
        dN = fdecay*SolidOM_vr(ielmn,M,K,0,NY,NX)
        dP = fdecay*SolidOM_vr(ielmp,M,K,0,NY,NX)
        SolidOM_vr(ielmc,M,K,0,NY,NX) = SolidOM_vr(ielmc,M,K,0,NY,NX)-dC
        SolidOM_vr(ielmn,M,K,0,NY,NX) = SolidOM_vr(ielmn,M,K,0,NY,NX)-dN
        SolidOM_vr(ielmp,M,K,0,NY,NX) = SolidOM_vr(ielmp,M,K,0,NY,NX)-dP
        SolidOMAct_vr(M,K,0,NY,NX)    = SolidOM_vr(ielmc,M,K,0,NY,NX)
        sumC = sumC+dC; sumN = sumN+dN; sumP = sumP+dP
      enddo
    enddo
    a_LitterRespC(NY)               = a_LitterRespC(NY)+sumC
    LitterSolute2Soil(ilit_NH4,NY)  = LitterSolute2Soil(ilit_NH4,NY)+sumN
    LitterSolute2Soil(ilit_PO4,NY)  = LitterSolute2Soil(ilit_PO4,NY)+sumP
  endif
  end associate
  call PrintInfo('end '//subname)
  end subroutine DecayLitterFirstOrder

!------------------------------------------------------------------------------------------
  subroutine PrepareLitterMicrobes(NYS,NX)
  ! Description:
  ! Set the gas and solute state of the litter layer that the microbial model reads (litter mode 3), which the
  ! coupled model does not get from hour1: the litter temperature in Celsius, the gas concentrations of the
  ! atmosphere, the diffusivities and the previous-hour demands of the layer (SetTracerPropertyInLiterAir) and the
  ! dissolved gases of the litter water in equilibrium with the air (ATS carries no gas phase: the litter is as well
  ! aerated as the air above it, its oxygen is renewed every hour). The mineral N and P of the litter layer are not
  ! kept: the litter microbes take them from the top soil layer and hand what they release to it (CollectLitterMicrobes).
  ! Called before the microbial model.
  implicit none
  integer, intent(in) :: NYS   ! number of columns
  integer, intent(in) :: NX    ! horizontal index of the column set
  character(len=*), parameter :: subname='PrepareLitterMicrobes'
  integer :: NY,idg

  call PrintInfo('beg '//subname)
  if (litter_mode == 3) then
    do NY=1,NYS
      TCS_vr(0,NY,NX) = TKS_vr(0,NY,NX)-TFreeze
      call SetTracerPropertyInLiterAir(NY,NX)
      do idg=idg_beg,idg_NH3
        GasSolbility_vr(idg,0,NY,NX)  = gas_solubility(idg,TCS_vr(0,NY,NX))
        trc_solcl_vr(idg,0,NY,NX)     = GasSolbility_vr(idg,0,NY,NX)*trcg_gascl_vr(idg,0,NY,NX)
        trcs_solml_vr(idg,0,NY,NX)    = trc_solcl_vr(idg,0,NY,NX)*VLWatMicP_vr(0,NY,NX)
      enddo
      GasSolbility_vr(idg_NH3B,0,NY,NX) = GasSolbility_vr(idg_NH3,0,NY,NX)
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine PrepareLitterMicrobes

!------------------------------------------------------------------------------------------
  subroutine CollectLitterMicrobes(I,J,NYS,NX)
  ! Description:
  ! Take over what the microbes of the litter layer (litter mode 3) did this hour: sum their demands for the
  ! competition of the next hour (the soil layers are summed by the caller), emit their net CO2 and CH4 to the air
  ! (the diagnostic a_LitterRespC, carbon, positive to the air), hand the mineral N and P they released to the top
  ! soil layer and leach the dissolved organic matter the drainage of the litter carries. The leached share of each
  ! dissolved pool is the drainage over the water of the litter and the drainage, so that a litter that drains most of
  ! its water leaches most of its dissolved matter; the mass leaves the pool and is handed to the top soil layer as
  ! the dissolved matter of the species map (LitterSolute2Soil, DeliverLitterSolutes). The solid matter that leaves
  ! the litter (microbial residue to POM and humus, mixing) is accumulated by the microbial model (LitrC2Soil_col).
  implicit none
  integer, intent(in) :: I,J   ! day of year and hour of the day
  integer, intent(in) :: NYS   ! number of columns
  integer, intent(in) :: NX    ! horizontal index of the column set
  character(len=*), parameter :: subname='CollectLitterMicrobes'
  integer  :: NY,K,KL,idom,j1
  real(r8) :: drain         ! water the litter drained this hour [m3 d-2 h-1]
  real(r8) :: fleach        ! share of the dissolved matter of the litter the drainage carries [-]
  real(r8) :: dm            ! dissolved matter leached [g d-2 h-1]

  call PrintInfo('beg '//subname)
  if (litter_mode == 3) then
    KL = micpar%NumOfLitrCmplxs
    do NY=1,NYS
      call SumSurfMicBGCFluxes(I,J,NY,NX)
      a_LitterRespC(NY) = -(trcs_RMicbUptake_vr(idg_CO2,0,NY,NX)+trcs_RMicbUptake_vr(idg_CH4,0,NY,NX))

      LitterSolute2Soil(ilit_NH4,NY)  = LitterSolute2Soil(ilit_NH4,NY) &
        +RNut_MicbRelease_vr(ids_NH4,0,NY,NX)+RNut_MicbRelease_vr(ids_NH4B,0,NY,NX)
      LitterSolute2Soil(ilit_NO3,NY)  = LitterSolute2Soil(ilit_NO3,NY) &
        +RNut_MicbRelease_vr(ids_NO3,0,NY,NX)+RNut_MicbRelease_vr(ids_NO3B,0,NY,NX)
      LitterSolute2Soil(ilit_NO2,NY)  = LitterSolute2Soil(ilit_NO2,NY) &
        +RNut_MicbRelease_vr(ids_NO2,0,NY,NX)+RNut_MicbRelease_vr(ids_NO2B,0,NY,NX)
      LitterSolute2Soil(ilit_PO4,NY)  = LitterSolute2Soil(ilit_PO4,NY) &
        +RNut_MicbRelease_vr(ids_H2PO4,0,NY,NX)+RNut_MicbRelease_vr(ids_H2PO4B,0,NY,NX)
      LitterSolute2Soil(ilit_HPO4,NY) = LitterSolute2Soil(ilit_HPO4,NY) &
        +RNut_MicbRelease_vr(ids_H1PO4,0,NY,NX)+RNut_MicbRelease_vr(ids_H1PO4B,0,NY,NX)

      drain = SUM(WatFLoLitr2SoilM_col(1:NPH,NY,NX))+SUM(WatFLoLitr2MacPM_col(1:NPH,NY,NX))
      fleach = 0.0_r8
      if (drain > 0.0_r8) fleach = drain/(VLWatMicP_vr(0,NY,NX)+drain)
      if (fleach > 0.0_r8) then
        do K=1,KL
          do j1=ilit_DOC,ilit_ace
            idom = lit_eid(j1)
            dm   = fleach*max(0.0_r8,DOM_MicP_vr(idom,K,0,NY,NX))
            DOM_MicP_vr(idom,K,0,NY,NX) = DOM_MicP_vr(idom,K,0,NY,NX)-dm
            LitterSolute2Soil(j1,NY)    = LitterSolute2Soil(j1,NY)+dm
            if (j1 == ilit_DOC .or. j1 == ilit_ace) a_LitterLeachC(NY) = a_LitterLeachC(NY)+dm
          enddo
        enddo
      endif
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine CollectLitterMicrobes

!------------------------------------------------------------------------------------------
  subroutine DeliverLitterSolutes(NYS)
  ! Description:
  ! Add the solutes the litter hands to the top soil layer this hour (LitterSolute2Soil, g d-2 h-1) to the
  ! tracer sources of that layer for ATS (mol m-3 s-1, same molar-weight convention as
  ! PackSourceFromEcoSIM). Called after PackSourceFromEcoSIM, which sets the microbial sources.
  implicit none
  integer, intent(in) :: NYS   ! number of columns
  character(len=*), parameter :: subname='DeliverLitterSolutes'
  integer :: NY,L,j,k

  call PrintInfo('beg '//subname)
  if (litter_mode >= 1) then
    do NY=1,NYS
      L = a_NU(NY)
      do j=1,nlit_sol
        if (LitterSolute2Soil(j,NY) == 0.0_r8) cycle
        do k=1,n_mapped_species
          if (species_map(k)%phase == lit_phase(j) .and. species_map(k)%ecosim_index == lit_eid(j)) then
            a_MFrac_ss_source(L,NY,species_map(k)%ats_index+1) = a_MFrac_ss_source(L,NY,species_map(k)%ats_index+1) &
              +(LitterSolute2Soil(j,NY)/species_map(k)%mol_weight)/a_Volume(L,NY)/3600.0_r8
          endif
        enddo
      enddo
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine DeliverLitterSolutes

!------------------------------------------------------------------------------------------
  subroutine StageLitterState(NYS)
  ! Description:
  ! Copy the organic matter of the litter layer (layer 0) to the arrays that ATS keeps for EcoSIM between
  ! hours and in its checkpoint (the registry packs them). Only litter modes >= 1 carry litter.
  implicit none
  integer, intent(in) :: NYS   ! number of columns
  character(len=*), parameter :: subname='StageLitterState'
  integer :: NY,nd   ! column; size of one dissolved-organic-matter block (species x complex)

  call PrintInfo('beg '//subname)
  if (litter_mode >= 1) then
    do NY=1,NYS
      a_LitterOM(:,NY,1)    = reshape(SolidOM_vr(:,:,:,0,NY,1),[size(a_LitterOM,1)])
      a_LitterOMAct(:,NY,1) = reshape(SolidOMAct_vr(:,:,0,NY,1),[size(a_LitterOMAct,1)])
      a_LitterResdu(:,NY,1) = reshape(OMBioResdu_vr(:,:,:,0,NY,1),[size(a_LitterResdu,1)])
      nd = size(DOM_MicP_vr,1)*size(DOM_MicP_vr,2)
      a_LitterDOM(1:nd,NY,1)        = reshape(DOM_MicP_vr(:,:,0,NY,1),[nd])
      a_LitterDOM(nd+1:2*nd,NY,1)   = reshape(DOM_MacP_vr(:,:,0,NY,1),[nd])
      a_LitterDOM(2*nd+1:3*nd,NY,1) = reshape(SorbedOM_vr(:,:,0,NY,1),[nd])
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine StageLitterState

!------------------------------------------------------------------------------------------
  subroutine RestoreLitterState(NYS)
  ! Description:
  ! Put the organic matter of the litter layer that ATS keeps back into EcoSIM (the registry unpacks it
  ! at the start of every advance and after a restart). The carbon of the litter complexes and the
  ! litter properties are recomputed from it at the start of the hour (UpdateLitterProperties).
  implicit none
  integer, intent(in) :: NYS   ! number of columns
  character(len=*), parameter :: subname='RestoreLitterState'
  integer :: NY,nd   ! column; size of one dissolved-organic-matter block (species x complex)

  call PrintInfo('beg '//subname)
  if (litter_mode >= 1) then
    do NY=1,NYS
      SolidOM_vr(:,:,:,0,NY,1) = reshape(a_LitterOM(:,NY,1),shape(SolidOM_vr(:,:,:,0,NY,1)))
      SolidOMAct_vr(:,:,0,NY,1) = reshape(a_LitterOMAct(:,NY,1),shape(SolidOMAct_vr(:,:,0,NY,1)))
      OMBioResdu_vr(:,:,:,0,NY,1) = reshape(a_LitterResdu(:,NY,1),shape(OMBioResdu_vr(:,:,:,0,NY,1)))
      nd = size(DOM_MicP_vr,1)*size(DOM_MicP_vr,2)
      DOM_MicP_vr(:,:,0,NY,1) = reshape(a_LitterDOM(1:nd,NY,1),shape(DOM_MicP_vr(:,:,0,NY,1)))
      DOM_MacP_vr(:,:,0,NY,1) = reshape(a_LitterDOM(nd+1:2*nd,NY,1),shape(DOM_MacP_vr(:,:,0,NY,1)))
      SorbedOM_vr(:,:,0,NY,1) = reshape(a_LitterDOM(2*nd+1:3*nd,NY,1),shape(SorbedOM_vr(:,:,0,NY,1)))
    enddo
  endif
  call PrintInfo('end '//subname)
  end subroutine RestoreLitterState

!------------------------------------------------------------------------------------------
  subroutine ApplyRootTurnoverLitter(NY,NX)
  ! Description:
  ! Prescribed phenology sets the root carbon per layer (PopuRootMycoC_pvr) but
  ! does not generate litterfall. Add the root turnover of one hour directly to
  ! SolidOM_vr, weighted by the rooting profile, so that the litter complexes do
  ! not drain to zero: fine roots into the fine litter complex, coarse roots into
  ! the woody litter complex, in every soil layer from NU to NL. The N and P of the
  ! input come from the C:N and C:P ratios of the receiving complex and layer.
  implicit none
  integer, intent(in) :: NY   ! column index
  integer, intent(in) :: NX   ! horizontal index of the column set
  character(len=*), parameter :: subname='ApplyRootTurnoverLitter'
  integer  :: L,NZ
  real(r8) :: rootC_fine      ! fine root C of the layer, all PFTs [g m-2]
  real(r8) :: rootC_coarse    ! coarse root C of the layer [g m-2]

  call PrintInfo('beg '//subname)
  associate(                                                          &
    k_woody_comp => micpar%k_woody_comp,                              & ! index of the woody litter complex [-]
    k_fine_comp  => micpar%k_fine_comp                                & ! index of the fine litter complex [-]
  )
  do L=NU_col(NY,NX),NL_col(NY,NX)
    ! PopuRootMycoC_pvr(ipltroot,L,NZ,NY,NX) is the root C per layer [g m-2]; sum over the PFTs
    rootC_fine = 0.0_r8
    do NZ=1,num_pfts
      rootC_fine = rootC_fine+real(PopuRootMycoC_pvr(ipltroot,L,NZ,NY,NX),r8)
    enddo
    rootC_coarse = coarse_root_ratio*rootC_fine

    call AddRootLitterToComplex(NY,NX,L,k_fine_comp,rootC_fine*k_fine_root_hr,frac_fine_root)
    call AddRootLitterToComplex(NY,NX,L,k_woody_comp,rootC_coarse*k_coarse_root_hr,frac_woody_root)
  enddo
  end associate
  call PrintInfo('end '//subname)
  end subroutine ApplyRootTurnoverLitter

!------------------------------------------------------------------------------------------
  subroutine AddRootLitterToComplex(NY,NX,L,K,dC,frac)
  ! Description:
  ! Add dC of root carbon, split over the kinetic fractions by frac, to litter complex K
  ! of layer L, with the N and P of the complex's own C:N and C:P ratios (AddOMToComplex).
  implicit none
  integer,  intent(in) :: NY,NX            ! column index and horizontal index of the column set
  integer,  intent(in) :: L                ! soil layer
  integer,  intent(in) :: K                ! litter complex
  real(r8), intent(in) :: dC               ! carbon input of the hour [g m-2]
  real(r8), intent(in) :: frac(nkinetic)   ! share of the input per kinetic fraction [-]
  character(len=*), parameter :: subname='AddRootLitterToComplex'
  integer  :: M
  real(r8) :: dN,dP                        ! N and P input [g m-2]
  real(r8) :: cnrat,cprat                  ! N:C and P:C ratios of the input [g g-1]

  call PrintInfo('beg '//subname)
  associate(                                                          &
    jsken => micpar%jsken                                             & ! number of kinetic fractions [-]
  )
  if (dC > 0.0_r8) then
    cnrat = 0.0_r8; cprat = 0.0_r8
    do M=1,jsken
      cnrat = cnrat+frac(M)*CNOSC_vr(M,K,L,NY,NX)
      cprat = cprat+frac(M)*CPOSC_vr(M,K,L,NY,NX)
    enddo
    dN = dC*cnrat
    dP = dC*cprat
    call AddOMToComplex(NY,NX,L,K,dC,dN,dP,frac)
  endif
  end associate
  call PrintInfo('end '//subname)
  end subroutine AddRootLitterToComplex

!------------------------------------------------------------------------------------------
  subroutine AddOMToComplex(NY,NX,L,K,dC,dN,dP,frac)
  ! Description:
  ! Add the carbon dC, nitrogen dN and phosphorus dP of an input to litter complex K of layer L, split
  ! over the kinetic fractions by frac. The active pool is set to the total pool of each kinetic
  ! fraction (the whole litter is taken as active).
  implicit none
  integer,  intent(in) :: NY,NX            ! column index and horizontal index of the column set
  integer,  intent(in) :: L                ! layer (0 is the surface litter)
  integer,  intent(in) :: K                ! litter complex
  real(r8), intent(in) :: dC,dN,dP         ! carbon, nitrogen and phosphorus of the input [g d-2]
  real(r8), intent(in) :: frac(nkinetic)   ! share of the input per kinetic fraction [-]
  character(len=*), parameter :: subname='AddOMToComplex'
  integer  :: M

  call PrintInfo('beg '//subname)
  associate(                                                          &
    jsken => micpar%jsken                                             & ! number of kinetic fractions [-]
  )
  do M=1,jsken
    SolidOM_vr(ielmc,M,K,L,NY,NX) = SolidOM_vr(ielmc,M,K,L,NY,NX)+frac(M)*dC
    SolidOM_vr(ielmn,M,K,L,NY,NX) = SolidOM_vr(ielmn,M,K,L,NY,NX)+frac(M)*dN
    SolidOM_vr(ielmp,M,K,L,NY,NX) = SolidOM_vr(ielmp,M,K,L,NY,NX)+frac(M)*dP
    SolidOMAct_vr(M,K,L,NY,NX)    = SolidOM_vr(ielmc,M,K,L,NY,NX)
  enddo
  end associate
  call PrintInfo('end '//subname)
  end subroutine AddOMToComplex

end module ATSLitterMod
