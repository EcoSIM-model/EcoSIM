module ATSEcoSIMInitMod
  use data_kind_mod, only : r8 => DAT_KIND_R8
  use SoilWaterDataType
  use SharedDataMod
  use GridDataType
  use SOMDataType
  USE SoilPhysDataType
  use LandSurfDataType
  use EcoSIMCtrlMod
  use HydroThermData, only : PSISM1_vr, TKSoil1_vr, VHeatCapacity1_vr, &
      SoilFracAsMicP_vr, VLWatMicP1_vr, VLiceMicP1_vr, FracSoiPAsWat_vr, &
      FracSoiPAsIce_vr, FracAirFilledSoilPore_vr!need the only as some vars
  use CanopyDataType, only: RadSWGrnd_col
  use ClimForcDataType, only : LWRadSky_col, TairK_col, &
      VPA_col, WindSpeedAtm_col, RainH, VPK_col, &
      CO2E_col, CO2EI_col, CH4E_col, OXYE_col, Z2GE_col, Z2OE_col, ZNH3E_col, H2GE_col, ATCAI_col
  use SoilPropertyDataType
  use SoilBGCDataType, only : AEC_vr, CEC_vr
  use SurfLitterDataType
  use SurfSoilDataType, only: VLWatHeldCapSurf_col
  use EcoSIMConfig
  use MiniMathMod
  use SnowDataType
  use EcoSiMParDataMod, only : micpar
  use MicBGCAPI,        only : MicAPI_Init
  use MicBGCMod,        only : initNitro1Layer
  use ATSTracerMapMod,  only : InitSpeciesMap, UnpackMoleFracToEcoSIM, SetPHFromATS
  use MicrobialDataType, only : mBiomeHeter_vr, mBiomeAutor_vr
  use ElmIDMod,          only : ielmc, ielmn, ielmp
implicit none
  character(len=*), private, parameter :: mod_filename=&
  __FILE__

  public :: THETRX
  real(r8), pointer :: THETRX(:)

  public :: Init_EcoSIM_Soil
  contains

  subroutine Init_EcoSIM_Soil(NYS)
  use EcoSimConst
  use GridMod           , only : SetMeshATS
  use InitAllocMod
  !use InitEcoSIM
  use UptakesMod
  !use Hour1Mod,         only: InitHour1
  use PlantBGCPars
  use PlantInfoMod
  use StartsMod, only : startsim, set_ecosim_solver, InitControlParms
  use NitroPars, only : initNitroPars
  implicit none
  integer :: NY,NX,L,NHW,NHE,NVN,NVS
  integer, intent(in) :: NYS
  real(r8) :: YSIN(NumOfSkyAzimuthSects),YCOS(NumOfSkyAzimuthSects),SkyAzimuthAngle(NumOfSkyAzimuthSects)
  real(r8) :: DORGC(JZ),DVLiceMicP(JZ)
  real(r8) :: TXCO2(JY,JX),DORGE(JY,JX)
  real(r8) :: VOLISO,VOLPT,VOLTT
  real(r8) :: TFLWT
  real(r8) :: dzLayer,SoilMassPerArea   !layer thickness [m] and soil mass per horizontal area [Mg m-2]
  real(r8) :: corrector                 !texture conversion of the standalone's reader
  real(r8) :: VPS(JY,JX)

  NHW=1;NHE=1;NVN=1;NVS=NYS
  !Setting some variables
  !That ecosim needs to recognize that it is running in coupled mode
  !with ATS and to turn off features unsupported in the coupler
  ATS_cpl_mode     = .true.
  column_mode      = .true.
  plant_model      = pheno_bool
  ldo_sp_mode      = pheno_bool
  microbial_model  = microbe_bool
  soichem_model    = .false.
  snowRedist_model = .false.
  disp_planttrait  = .false.
  disp_modelconfig = .false.
  mod_snow_albedo  = a_bool

  !Set pft file manually for now
  pft_file_in = ecosim_pft_file_path
  !pft_file_in = '/home/ctg/Work/code/ats_dev_dir/amanzi_tpls-build-master-Debug/ecosim/ecosim-0.1.0-source/input_data/ecosim_pftpar_20260303.nc'
  
  
  !Calling some setup functions
  call SetMeshATS(NHW,NVN,NHE,NVS)
  call set_ecosim_solver(30, 10, 20, 20)

  !call InitModules()
  call InitAlloc()
  if(ldo_sp_mode)call ReadPlantTraitTable()
  call InitUptake
  allocate(THETRX(1:micpar%NumOfLitrCmplxs))
  THETRX=real((/4.0E-06,8.0E-06,8.0E-06/),r8)

  !setting a few variables
  FlowDirIndicator_col = 3 !Basically a switch, setting to 3 removes lateral flow
  MaxNumRootLays_col   = 1 !Is the number of layers down the roots go
  NX               = 1

  VOLISO = 0.0_r8
  TFLWT  = 0.0_r8
  VOLPT  = 0.0_r8
  VOLTT  = 0.0_r8

  !This fixes some issues with the initialization of the mesh
  !After this module startsim is run, which runs InitHGrid and
  !InitSoilLayerDepths. These draw their inital conditions from
  !DH_col, DV_col, and CumDepz2LayBottom_vr
  do NY = 1,NYS
    DH_col(NY,NX) = sqrt(column_area(NY))
    DV_col(NY,NX) = sqrt(column_area(NY))
    NU_col(NY,NX)               = a_NU(NY)
    NL_col(NY,NX)               = a_NL(NY)
    NUI_col(NY,NX)              = a_NU(NY)
    NLI_col(NY,NX)              = a_NL(NY)

    do L=NU_col(NY,NX),NL_col(NY,NX)
      CumDepz2LayBottom_vr(L,NY,NX)=a_CumDepz2LayBottom_vr(L,NY)
    enddo
  end do

  do NY=1,NYS
    TXCO2(NY,NX)            = 0.0_r8
    DORGE(NY,NX)            = 0.0_r8
    QRunSurf_col(NY,NX)     = 0.0_r8
    ! ground slope and aspect from ATS: they set the solar geometry of the ground and the canopy (StartsMod)
    call SetGroundSlopeAspect(a_SLOPE(NY), a_ASP(NY), SL_col(NY,NX), ASP_col(NY,NX))
    ! atm_* are mol/mol from ATS; EcoSIM *E_col are umol/mol (ppm)
    CO2E_col(NY,NX)  = atm_co2 * 1.0e6_r8
    ! The initial CO2 seeds the canopy and leaf CO2 (StartqMod) and the dissolved CO2 of the soil and litter
    ! (StarteMod) through CCO2EI_gperm3_col; the standalone sets it with CO2E from the same value (ClimReadMod).
    ! Left at zero here those start without CO2, whether or not the microbial model is on.
    CO2EI_col(NY,NX) = CO2E_col(NY,NX)
    CH4E_col(NY,NX)  = atm_ch4 * 1.0e6_r8
    OXYE_col(NY,NX)  = atm_o2  * 1.0e6_r8
    Z2GE_col(NY,NX)  = atm_n2  * 1.0e6_r8
    Z2OE_col(NY,NX)  = atm_n2o * 1.0e6_r8
    ZNH3E_col(NY,NX) = atm_nh3 * 1.0e6_r8
    H2GE_col(NY,NX)  = atm_H2  * 1.0e6_r8
    TairK_col(NY,NX)=tairc(NY) !it's already in K??
    ! Mean annual air (and, with it, soil) temperature [oC]: it sets the shift of the microbial Arrhenius curve
    ! (TempOffset_col = f_microbe_TOffset(ATCS_col), StartsMod) and was never set when coupled (0 oC, an offset of +4.2 K,
    ! against -4.2 K for the standalone of a 25 oC soil). The standalone reads it from the grid file (ATCAG); here it is the PK
    ! parameter "mean annual soil temperature [K]", else the initial temperature of the top soil layer.
    if (mean_annual_soil_T > 0._r8) then
      ATCAI_col(NY,NX) = mean_annual_soil_T - 273.15_r8
    else
      ATCAI_col(NY,NX) = a_TEMP(a_NU(NY),NY) - 273.15_r8
    endif
    !convert VPA from ATS units (Pa) to EcoSIM (MPa)
    VPK_col(NY,NX)          = vpair(NY)/1.0e3 !vapor pressure in kPa
    VPA_col(NY,NX)              = VPK_col(NY,NX)*2.173E-03_r8/TairK_col(NY,NX)

    WindSpeedAtm_col(NY,NX)  = uwind(NY)*3600.0_r8
    SnowDepth_col(NY,NX) = surf_snow_depth(NY)
    
    !Need to check if litter area is set or not
    if(VGeomLayer_vr(0,NY,NX).EQ.0.0)then
      VGeomLayer_vr(0,NY,NX) = 0.1
    endif
    fLitRPore4WatHold_col(NY,NX) = 0.5

    DO L=NU_col(NY,NX),NL_col(NY,NX)
      TKSoil1_vr(L,NY,NX) = a_TEMP(L,NY)
      POROS_vr(L,NY,NX)=a_PORO(L,NY)
      ! soil water limits of the layer from the ATS retention curve [m3 m-3] (see the PK): they replace the pedotransfer
      ! estimate of the standalone, which the coupled start-up never ran (the values were zero)
      FieldCapacity_vr(L,NY,NX)=a_FIELDCAP(L,NY)
      WiltPoint_vr(L,NY,NX)=a_WILTPT(L,NY)
      SoilWatAirDry_vr(L,NY,NX)=a_AIRDRY(L,NY)
      ! The coupler never fills a_BKDSI (it stays zero); as ATSEcoSIMAdvanceMod does every step, the bulk
      ! density is the ATS rock density times the solid fraction [Mg m-3], and the micropore fraction and
      ! with it the soil mass of the layer (VLSoilMicPMass_vr, made in startsim) follow the same definitions.
      ! Without them the layer mass was zero at start-up, and SOC, litter and microbes were seeded without it.
      SoiBulkDensityt0_vr(L,NY,NX)=a_RDENS(L,NY)*(1.0_r8-a_PORO(L,NY))/1.0e3_r8
      SoilBulkDensity_vr(L,NY,NX)=a_RDENS(L,NY)*(1.0_r8-a_PORO(L,NY))/1.0e3_r8
      SoilFracAsMicP_vr(L,NY,NX) = 1.0
      FracSoiAsMicP_vr(L,NY,NX)  = SoilFracAsMicP_vr(L,NY,NX)   ! the micropore fraction of the soil volume, not the porosity (see ATSEcoSIMAdvanceMod)

      if (a_CORGC(L,NY) .LT. 1.0e-6_r8) then
        ! default profile 20 exp(-0.3 L) kg C Mg-1; a_CORGC, a_CORGN, a_CORGP are in g Mg-1 (the unit of
        ! CSoilOrgM_vr). The standalone reads CORGC in kg C Mg-1 and converts it to g C Mg-1 (readimod).
        a_CORGC(L,NY) = 1.0e3_r8 * 20.0_r8 * exp(-0.3_r8 * real(L,r8))
        a_CORGN(L,NY) = a_CORGC(L,NY) / 12.0_r8
        a_CORGP(L,NY) = a_CORGC(L,NY) / 150.0_r8
      endif
      ! Exchange capacities and texture, in the units of the standalone's grid file and converted as its reader does (readimod:
      ! meq/100g to cmol/kg x10; texture g/kg to a mass fraction of the mineral part, x1e-3 x (1 - organic volume)).
      ! The anion exchange capacity (SharedDataMod) sets the sorption of dissolved organic matter: at 0 the equilibrium sorbed
      ! pool is zero and all of it is released to solution within hours.
      AEC_vr(L,NY,NX)   = 10.0_r8*soil_aec
      corrector         = 1.0E-03_r8*AZMAX1(1.0_r8-a_CORGC(L,NY)/orgcden)
      CSAND_vr(L,NY,NX) = soil_sand*corrector
      CSILT_vr(L,NY,NX) = soil_silt*corrector
      CCLAY_vr(L,NY,NX) = AZMAX1(1.0E+03_r8-(soil_sand+soil_silt))*corrector
      ! the cation exchange capacity: given, or (negative) estimated from the organic carbon and texture as readimod does
      if (soil_cec >= 0._r8) then
        CEC_vr(L,NY,NX) = 10.0_r8*soil_cec
      else
        CEC_vr(L,NY,NX) = 10.0_r8*(200.0_r8*2.0_r8*a_CORGC(L,NY)/1.0E+06_r8 &
          +80.0_r8*CCLAY_vr(L,NY,NX)+20.0_r8*CSILT_vr(L,NY,NX)+5.0_r8*CSAND_vr(L,NY,NX))
      endif
      CSoilOrgM_vr(ielmc,L,NY,NX)=a_CORGC(L,NY)
      CSoilOrgM_vr(ielmn,L,NY,NX)=a_CORGN(L,NY)
      CSoilOrgM_vr(ielmp,L,NY,NX)=a_CORGP(L,NY)

    ENDDO
  ENDDO

  PSIAtFldCapacity_col = pressure_at_field_capacity
  PSIAtWiltPoint_col = pressure_at_wilting_point
  
  ! Coupled startup also needs native litter densities and numerical constants.
  ! Without this, the litter-free volume calculation divides zero by zero.
  ! The microbe parameters (NitroPars, including SPOSC_in) must exist before InitControlParms copies them into micpar
  ! (MicBGCPars::SetPars); the standalone runs InitModules -> initNitro first. Left to initNitro1Layer, below, SPOSC was zero
  ! and the hydrolysis of solid organic matter to dissolved organic matter never happened.
  if (microbial_model) call initNitroPars()
  call InitControlParms

  ! Seed litter complexes with a fraction of bulk SOM so that
  ! decomposition of woody, fine litter, and manure pools is active.
  ! RSC/N/P_vr units: g m-2 (the fractions of CSoilOrgM_vr, g Mg-1, times the layer soil mass per area).
  ! InitLitterProfile in startsim converts these to per-complex
  ! concentrations (CORGCX) which then populate SolidOM_vr.
  do NY=1,NYS
    do L=NU_col(NY,NX),NL_col(NY,NX)
      ! the seeds are per horizontal area: the fraction of the layer's concentration [g Mg-1] times the
      ! soil mass of the layer per area [Mg m-2] (VLSoilMicPMass_vr/area), so that InitLitterProfile recovers the same fraction
      dzLayer = a_CumDepz2LayBottom_vr(L,NY)
      if (L > NU_col(NY,NX)) dzLayer = dzLayer - a_CumDepz2LayBottom_vr(L-1,NY)
      SoilMassPerArea = SoilBulkDensity_vr(L,NY,NX)*FracSoiAsMicP_vr(L,NY,NX)*dzLayer

      RSC_vr(micpar%k_woody_comp, L, NY, NX) = 0.05_r8 * CSoilOrgM_vr(ielmc, L, NY, NX) * SoilMassPerArea
      RSN_vr(micpar%k_woody_comp, L, NY, NX) = 0.05_r8 * CSoilOrgM_vr(ielmn, L, NY, NX) * SoilMassPerArea
      RSP_vr(micpar%k_woody_comp, L, NY, NX) = 0.05_r8 * CSoilOrgM_vr(ielmp, L, NY, NX) * SoilMassPerArea

      RSC_vr(micpar%k_fine_comp, L, NY, NX)  = 0.10_r8 * CSoilOrgM_vr(ielmc, L, NY, NX) * SoilMassPerArea
      RSN_vr(micpar%k_fine_comp, L, NY, NX)  = 0.10_r8 * CSoilOrgM_vr(ielmn, L, NY, NX) * SoilMassPerArea
      RSP_vr(micpar%k_fine_comp, L, NY, NX)  = 0.10_r8 * CSoilOrgM_vr(ielmp, L, NY, NX) * SoilMassPerArea

      RSC_vr(micpar%k_manure, L, NY, NX)     = 0.02_r8 * CSoilOrgM_vr(ielmc, L, NY, NX) * SoilMassPerArea
      RSN_vr(micpar%k_manure, L, NY, NX)     = 0.02_r8 * CSoilOrgM_vr(ielmn, L, NY, NX) * SoilMassPerArea
      RSP_vr(micpar%k_manure, L, NY, NX)     = 0.02_r8 * CSoilOrgM_vr(ielmp, L, NY, NX) * SoilMassPerArea
    enddo
  enddo

  ! pH from ATS before the start-up chemistry reads PH_vr (microbe model only: the other runs keep their pH)
  if (microbial_model) call SetPHFromATS(NYS)

  call startsim(NHW,NHE,NVN,NVS)
  do NY=1,NYS
    ! Native depression-storage geometry (Hour1Mod:ResetSurfResidualProperty).
    ! Its 0.02 m hydrological roughness is distinct from aerodynamic roughness.
    VLWatHeldCapSurf_col(NY,1)=max(0.001_r8,0.112_r8*0.020_r8 &
      +3.10_r8*0.020_r8**2-0.012_r8*0.020_r8*SLOPE_col(0,NY,1))*column_area(NY)
  enddo

  if (microbial_model) then
    call MicAPI_Init()
    call initNitro1Layer()
    call InitSpeciesMap(num_components)
    call UnpackMoleFracToEcoSIM(NYS)

    write(*,*) '=== MICROBE INIT DIAGNOSTICS ==='
    do NY=1,NYS
      do L=a_NU(NY),a_NL(NY)
        write(*,'(A,2I4,4E14.6)') ' L,NY, POROS, FieldCapacity, WiltPoint, SoilWatAirDry:', &
          L, NY, POROS_vr(L,NY,1), FieldCapacity_vr(L,NY,1), WiltPoint_vr(L,NY,1), SoilWatAirDry_vr(L,NY,1)
        write(*,'(A,2I4,4E12.4)') ' L,NY, CSoilOrgM_C, biomH_C, biomA_C, SolidOM_C:', &
          L, NY, CSoilOrgM_vr(ielmc,L,NY,1), &
          SUM(mBiomeHeter_vr(ielmc,:,:,L,NY,1)), &
          SUM(mBiomeAutor_vr(ielmc,:,L,NY,1)), &
          SUM(SolidOM_vr(ielmc,:,:,L,NY,1))
        write(*,'(A,2I4,5E12.4)') '   SolidOM per complex (woody,fine,manure,POM,humus):', &
          L, NY, &
          SUM(SolidOM_vr(ielmc,:,micpar%k_woody_comp,L,NY,1)), &
          SUM(SolidOM_vr(ielmc,:,micpar%k_fine_comp,L,NY,1)), &
          SUM(SolidOM_vr(ielmc,:,micpar%k_manure,L,NY,1)), &
          SUM(SolidOM_vr(ielmc,:,micpar%k_POM,L,NY,1)), &
          SUM(SolidOM_vr(ielmc,:,micpar%k_humus,L,NY,1))
      enddo
    enddo
    write(*,*) '=== END MICROBE INIT DIAGNOSTICS ==='
  endif

  end subroutine Init_EcoSIM_Soil


end module ATSEcoSIMInitMod
