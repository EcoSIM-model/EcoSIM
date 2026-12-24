program GroundResistanceTest
  ! Description:
  ! Check surface gas networks, species scaling, patch areas and substep storage.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use abortutils, only: iulog
  use DebugToolMod, only: PrintInfo
  use SurfPhysMod, only: UpdateSurfaceGasConductancesM
  use HydroThermData, only: RawH2OSoil2CanAir_col,RawH2OSnow2CanAir_col,RawIsoTSoil2CanAir_col,TKSoil1_vr
  use SurfaceAirExchangeMod, only: CanopyFreeSurface,SurfaceExchangeResistance
  use SurfaceAirExchangeMod, only: LitterSurfaceWind,NeutralLitterFilmResistance
  use SnowPhysMod, only: SnowSurfaceExchange
  use AirResistanceSchemeMod, only: AirResistances,ResetAirResistanceScheme
  use AirResistanceSelectionMod, only: SelectAirResistanceScheme
  use LandSurfDataType, only: WindMesureHeight_col,TKQ_col
  use ClimForcDataType, only: WindSpeedAtm_col
  use SnowDataType, only: SnowDepth_col
  use PhysPars, only: LitterFilmWindFloor
  use SurfaceRadiationMod, only: CalcBoundaryLayerProperties
  use PlantSiteAPIData, only: plt_site
  use PlantMorphologyAPIData, only: plt_morph
  use PlantEnergyWaterAPIData, only: plt_ew
  use EcoSIMConfig, only: iFlagRaiseZ0GbyVeg
  use ElmIDMod, only: ifalse
  use PlantTraitDataType, only: LeafStalkAreaAll_col
  use EcoSIMCtrlDataType, only: ZEROS
  use ClimForcDataType, only: TairK_col
  use SnowPhysData, only: TKSnow1_snvr,SnowAirIncludesReference_col,SnowAirCacheValid_col
  use SurfPhysData, only: RawH2OLitr2CanAir_col,NeutralLitterFilm_col,LitterFilmCurrent_col, &
    LitterFilmState_col,ResistGrndGas2CanAir_col, &
    FracAsExposedSoil_col,FracEffAsLitR_col
  use LandSurfDataType, only: canopy_exposed_col,RawTAtm2CanopySinkZ_col,RawIsoTAtm2CanopySinkZ_col,RIB_col
  use GridDataType, only: AREA_3D,NUM_col
  use EcoSIMSolverPar, only: dts_HeatWatTP
  use SurfSoilDataType, only: CondGasXSnowM_col,FracSurfSnowCovered_col
  use SoilPhysDataType, only: CondGasXSurf_col
  use SurfLitterDataType, only: GasXferCoeffLitr2Atm_col,FracSurfByLitR_col,FracSurfByLitRM_col
  use TracerIDMod, only: idg_beg,idg_NH3,idg_CO2,idg_CH4
  use ChemTracerParsMod, only: WGSG,CGSG,CHSG,OGSG,ZGSG,Z2SG,HGSG,ARSG,ZHSG
  use EcoSimConst, only: BndlResistCO2ToH2ORatio
  use MiniFuncMod, only: TEFGASDIF
  implicit none
  real(r8) :: PoreRatio(idg_beg:idg_NH3),FilmRatio(idg_beg:idg_NH3)
  real(r8) :: SoilBefore(idg_beg:idg_NH3),LitterBefore(idg_beg:idg_NH3)
  real(r8) :: GroundG,LitterG,FullExchange,PartialExchange,FullLitterG,TFAC
  real(r8) :: LocalWind,FilmReference
  integer :: idg,it

  allocate(RawH2OSoil2CanAir_col(1,1),RawH2OLitr2CanAir_col(1,1),RawH2OSnow2CanAir_col(1,1))
  allocate(NeutralLitterFilm_col(1,1),LitterFilmCurrent_col(1,1),LitterFilmState_col(1,1))
  allocate(RawIsoTSoil2CanAir_col(1,1),ResistGrndGas2CanAir_col(1,1),RawTAtm2CanopySinkZ_col(1,1))
  allocate(FracAsExposedSoil_col(1,1),FracEffAsLitR_col(1,1))
  allocate(FracSurfByLitR_col(1,1),FracSurfByLitRM_col(2,1,1),FracSurfSnowCovered_col(1,1))
  allocate(AREA_3D(3,0:1,1,1),NUM_col(1,1),CondGasXSurf_col(1,1))
  allocate(CondGasXSnowM_col(idg_beg:idg_NH3,2,1,1),GasXferCoeffLitr2Atm_col(idg_beg:idg_NH3,2,1,1))
  allocate(LeafStalkAreaAll_col(1,1),ZEROS(1,1),TairK_col(1,1),RIB_col(1,1),RawIsoTAtm2CanopySinkZ_col(1,1))
  allocate(TKSoil1_vr(0:1,1,1),TKSnow1_snvr(1,1,1))
  allocate(canopy_exposed_col(1,1),plt_site%AREA3(0:1))
  PoreRatio=[WGSG/CGSG,WGSG/CHSG,WGSG/OGSG,WGSG/ZGSG,WGSG/Z2SG,WGSG/HGSG,WGSG/ARSG,WGSG/ZHSG]
  FilmRatio=PoreRatio**(2._r8/3._r8)
  FilmRatio(idg_CO2)=BndlResistCO2ToH2ORatio

  ! Independent analytical references in SI units: d=5 mm, U=0.2 m/s.
  FilmReference=48.540962083584624_r8/3600._r8
  call check_close('Aiken film SI-to-hour conversion',NeutralLitterFilmResistance(.005_r8,.2_r8),FilmReference)
  call check_close('fourfold wind halves film',NeutralLitterFilmResistance(.005_r8,.8_r8),FilmReference/2._r8)
  call check_close('fourfold size doubles film',NeutralLitterFilmResistance(.020_r8,.2_r8),FilmReference*2._r8)
  call check_close('calm film is finite and explicitly regularized',NeutralLitterFilmResistance(.005_r8,0._r8), &
    307._r8*SQRT(.005_r8/LitterFilmWindFloor)/3600._r8)
  call check_close('subfloor wind uses same numerical limit',NeutralLitterFilmResistance(.005_r8,.001_r8), &
    NeutralLitterFilmResistance(.005_r8,0._r8))
  LocalWind=LitterSurfaceWind(7200._r8,2._r8,0._r8,0._r8,.001_r8,.001_r8,.01_r8,0._r8,.false.)
  call check_close('canopy-free local wind and m/h conversion',LocalWind,2._r8*LOG(21._r8)/LOG(2001._r8))
  call check_close('zero forcing gives zero local wind', &
    LitterSurfaceWind(0._r8,2._r8,0._r8,0._r8,.001_r8,.001_r8,.01_r8,0._r8,.false.),0._r8)
  LocalWind=LitterSurfaceWind(7200._r8,2._r8,1._r8,.6_r8,.1_r8,.001_r8,.01_r8,2._r8,.true.)
  call check_close('canopy-top wind anchors attenuation',LocalWind,2._r8*LOG(4._r8)/LOG(14._r8)*EXP(-1.96_r8))
  call check_close('snow-buried retained height gives ground profile', &
    LitterSurfaceWind(7200._r8,2._r8,1._r8,0._r8,.001_r8,.001_r8,.01_r8,2._r8,.false.), &
    2._r8*LOG(21._r8)/LOG(2001._r8))
  call check_close('continuous wind at canopy top', &
    LitterSurfaceWind(7200._r8,2._r8,1._r8,.6_r8,.1_r8,.001_r8,.99_r8,2._r8,.true.), &
    2._r8*LOG(4._r8)/LOG(14._r8))

  ! A dynamic film must propagate to every gas without changing turbulent or
  ! atmospheric segments. Retain the historical analytic fixtures below too.
  call reset_surface()
  NeutralLitterFilm_col=FilmReference
  LitterFilmCurrent_col=FilmReference
  RawH2OLitr2CanAir_col=.004_r8+FilmReference
  FracAsExposedSoil_col=0._r8;FracEffAsLitR_col=1._r8;FracSurfByLitR_col=1._r8
  call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('dynamic Aiken film in gas network',GasXferCoeffLitr2Atm_col(idg,1,1,1), &
      .25_r8/(.03_r8+.004_r8+FilmReference*FilmRatio(idg)))
  enddo

  ! Test the actual aerodynamic producer before selecting a ground endpoint.
  call check_exposure_case('exposed live canopy',1._r8,0._r8,0._r8,.5_r8,0._r8,.true.,.true.)
  call check_exposure_case('snow-buried canopy',1._r8,0._r8,0._r8,.5_r8,1._r8,.false.,.false.)
  call check_exposure_case('canopy at snow surface',1._r8,0._r8,0._r8,.5_r8,.5_r8,.true.,.true.)
  call check_exposure_case('height within tolerance',1._r8,0._r8,0._r8,.5_r8,.5_r8+0.5e-10_r8,.true.,.true.)
  call check_exposure_case('height outside tolerance',1._r8,0._r8,0._r8,.5_r8,.5_r8+2.e-10_r8,.false.,.false.)
  call check_exposure_case('standing dead canopy',0._r8,0._r8,1._r8,.5_r8,0._r8,.true.,.true.)
  call check_exposure_case('stem-only canopy',0._r8,1._r8,0._r8,.5_r8,0._r8,.true.,.true.)
  call check_exposure_case('retained height without canopy area',0._r8,0._r8,0._r8,.5_r8,0._r8,.false.,.false.)
  call check_exposure_case('exposed below roughness height',1._r8,0._r8,0._r8,.0005_r8,0._r8,.true.,.false.)

  ! Bare snow-free aerodynamic transport must be identical for every gas.
  call reset_surface()
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0._r8)
  call check_close('bare H2O reference',ResistGrndGas2CanAir_col(1,1),0.004_r8)
  do idg=idg_beg,idg_NH3
    call check_close('common bare aerodynamic path',CondGasXSnowM_col(idg,1,1,1),0.25_r8/0.034_r8)
    call check_close('zero litter footprint',GasXferCoeffLitr2Atm_col(idg,1,1,1),0._r8)
  enddo
  SoilBefore=CondGasXSnowM_col(:,1,1,1)
  RawH2OLitr2CanAir_col=50._r8
  call UpdateSurfaceGasConductancesM(1,1,1,500._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('bare independent of all litter resistance',CondGasXSnowM_col(idg,1,1,1),SoilBefore(idg))
  enddo

  ! With no litter pore resistance, isolate the explicit molecular film.
  call reset_surface()
  FracAsExposedSoil_col=0._r8; FracEffAsLitR_col=1._r8; FracSurfByLitR_col=1._r8
  call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('film-only species coefficient',GasXferCoeffLitr2Atm_col(idg,1,1,1), &
      0.25_r8/(0.03_r8+0.004_r8+0.0139_r8*FilmRatio(idg)))
    call check_close('same soil/litter interface without pores',CondGasXSnowM_col(idg,1,1,1), &
      GasXferCoeffLitr2Atm_col(idg,1,1,1))
  enddo
  call check_close('unchanged H2O total',1._r8/CondGasXSurf_col(1,1),0.03_r8+0.0179_r8)
  SoilBefore=CondGasXSnowM_col(:,1,1,1)
  RawTAtm2CanopySinkZ_col=0.13_r8
  call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('one species-independent atmospheric increment', &
      0.25_r8/CondGasXSnowM_col(idg,1,1,1)-0.25_r8/SoilBefore(idg),0.1_r8)
  enddo

  ! Litter pore resistance uses inverse diffusivity, separate from film scaling.
  RawTAtm2CanopySinkZ_col=0.03_r8
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('litter pores plus film',CondGasXSnowM_col(idg,1,1,1), &
      0.25_r8/(0.03_r8+0.004_r8+0.0139_r8*FilmRatio(idg)+0.5_r8*PoreRatio(idg)))
  enddo
  SoilBefore=CondGasXSnowM_col(:,1,1,1)
  call UpdateSurfaceGasConductancesM(1,1,1,1.5_r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('inverse-D litter pore increment', &
      0.25_r8/CondGasXSnowM_col(idg,1,1,1)-0.25_r8/SoilBefore(idg),PoreRatio(idg))
  enddo
  call UpdateSurfaceGasConductancesM(1,1,1,1.e12_r8,0._r8)
  call check_close('pore-dominated species limit', &
    CondGasXSnowM_col(idg_CO2,1,1,1)/CondGasXSnowM_col(idg_CH4,1,1,1),CGSG/CHSG)

  ! Four parallel patches must be mixed AFTER each gas's pore/film conversion.
  FracAsExposedSoil_col=0.5_r8; FracEffAsLitR_col=0.5_r8
  FracSurfByLitR_col=0.2_r8; FracSurfSnowCovered_col=0.5_r8
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0.02_r8)
  do idg=idg_beg,idg_NH3
    GroundG=0.25_r8/0.004_r8 &
      +0.25_r8/(0.004_r8+0.0139_r8*FilmRatio(idg)+0.5_r8*PoreRatio(idg)) &
      +0.25_r8/(0.01_r8+0.04_r8*PoreRatio(idg)) &
      +0.25_r8/(0.01_r8+0.54_r8*PoreRatio(idg))
    LitterG=0.5_r8/(0.004_r8+0.0139_r8*FilmRatio(idg)) &
      +0.5_r8/(0.01_r8+0.04_r8*PoreRatio(idg))
    call check_close('species ground mosaic',CondGasXSnowM_col(idg,1,1,1),0.25_r8/(0.03_r8+1._r8/GroundG))
    call check_close('species litter mosaic and footprint',GasXferCoeffLitr2Atm_col(idg,1,1,1), &
      0.25_r8*0.2_r8/(0.03_r8+1._r8/LitterG))
  enddo
  FracAsExposedSoil_col=1._r8; FracEffAsLitR_col=0._r8
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,1.e12_r8)
  do idg=idg_beg,idg_NH3
    call check_close('impermeable snow leaves aerodynamic bypass',CondGasXSnowM_col(idg,1,1,1), &
      0.25_r8/(0.03_r8+0.008_r8))
  enddo

  ! Full snow removes snow-free films, but retains material diffusion below it.
  FracSurfSnowCovered_col=1._r8
  FracAsExposedSoil_col=0._r8; FracEffAsLitR_col=1._r8
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0.04_r8)
  do idg=idg_beg,idg_NH3
    call check_close('full snow with subsnow litter pores',CondGasXSnowM_col(idg,1,1,1), &
      0.25_r8/(0.03_r8+0.01_r8+0.54_r8*PoreRatio(idg)))
    call check_close('snow path to litter water',GasXferCoeffLitr2Atm_col(idg,1,1,1), &
      0.25_r8*0.2_r8/(0.03_r8+0.01_r8+0.04_r8*PoreRatio(idg)))
  enddo
  SoilBefore=CondGasXSnowM_col(:,1,1,1); LitterBefore=GasXferCoeffLitr2Atm_col(:,1,1,1)
  RawH2OSoil2CanAir_col=10._r8; RawH2OLitr2CanAir_col=20._r8
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0.04_r8)
  do idg=idg_beg,idg_NH3
    call check_close('full snow ignores bare film',CondGasXSnowM_col(idg,1,1,1),SoilBefore(idg))
    call check_close('full snow ignores litter film',GasXferCoeffLitr2Atm_col(idg,1,1,1),LitterBefore(idg))
  enddo
  RawH2OSnow2CanAir_col=0.03_r8
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0.04_r8)
  do idg=idg_beg,idg_NH3
    call check_close('snow aerodynamic increment is common', &
      0.25_r8/CondGasXSnowM_col(idg,1,1,1)-0.25_r8/SoilBefore(idg),0.02_r8)
  enddo
  SoilBefore=CondGasXSnowM_col(:,1,1,1)
  call UpdateSurfaceGasConductancesM(1,1,1,0.5_r8,0.08_r8)
  do idg=idg_beg,idg_NH3
    call check_close('snow pore increment is species dependent', &
      0.25_r8/CondGasXSnowM_col(idg,1,1,1)-0.25_r8/SoilBefore(idg),0.04_r8*PoreRatio(idg))
  enddo

  ! Material temperature scaling is carried by the H2O pore resistance; its
  ! species ratio cancels the common TEFGASDIF factor at that same temperature.
  FracAsExposedSoil_col=1._r8; FracEffAsLitR_col=0._r8
  do it=1,2
    TFAC=TEFGASDIF(250._r8+60._r8*(it-1))
    call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0.04_r8/TFAC)
    do idg=idg_beg,idg_NH3
      call check_close('temperature-scaled snow diffusion',CondGasXSnowM_col(idg,1,1,1), &
        0.25_r8/(0.03_r8+0.03_r8+0.04_r8*PoreRatio(idg)/TFAC))
    enddo
  enddo

  ! Both sides of litter dissolution must scale linearly with litter footprint.
  call reset_surface()
  FracSurfByLitR_col=1._r8
  call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0._r8)
  FullLitterG=GasXferCoeffLitr2Atm_col(idg_CO2,1,1,1)
  FullExchange=FullLitterG*0.25_r8/(FullLitterG+0.25_r8)
  FracSurfByLitR_col=0.2_r8
  call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0._r8)
  LitterG=GasXferCoeffLitr2Atm_col(idg_CO2,1,1,1)
  PartialExchange=LitterG*0.05_r8/(LitterG+0.05_r8)
  call check_close('air/liquid litter-area scaling',PartialExchange,0.2_r8*FullExchange)

  ! Coefficients include area/time and preserve every species at each M.
  SoilBefore=CondGasXSnowM_col(:,1,1,1); LitterBefore=GasXferCoeffLitr2Atm_col(:,1,1,1)
  AREA_3D=6._r8
  call UpdateSurfaceGasConductancesM(2,1,1,0._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('sixfold soil area/time',CondGasXSnowM_col(idg,2,1,1),6._r8*SoilBefore(idg))
    call check_close('sixfold litter area/time',GasXferCoeffLitr2Atm_col(idg,2,1,1),6._r8*LitterBefore(idg))
  enddo
  FracSurfByLitR_col=0.4_r8; RawH2OLitr2CanAir_col=0.0358_r8
  call UpdateSurfaceGasConductancesM(2,1,1,0._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('soil species M=1 retained',CondGasXSnowM_col(idg,1,1,1),SoilBefore(idg))
    call check_close('litter species M=1 retained',GasXferCoeffLitr2Atm_col(idg,1,1,1),LitterBefore(idg))
    call check_close('M=2 film with bounded-stability multiplier',GasXferCoeffLitr2Atm_col(idg,2,1,1), &
      1.5_r8*0.4_r8/(0.03_r8+2._r8*(0.004_r8+0.0139_r8*FilmRatio(idg))))
  enddo
  call check_close('M=1 litter footprint retained',FracSurfByLitRM_col(1,1,1),0.2_r8)
  call check_close('M=2 litter footprint retained',FracSurfByLitRM_col(2,1,1),0.4_r8)

  ! With no canopy area the reference-air path includes atmosphere exactly
  ! once, and responds to current surface stability rather than a stale node.
  call reset_surface()
  LeafStalkAreaAll_col=0._r8
  canopy_exposed_col=.false.
  if(.not.CanopyFreeSurface(1,1))error stop 'bare column classified as a canopy'
  call check_close('neutral direct surface path',SurfaceExchangeResistance(1,1,300._r8,.004_r8),.034_r8)
  call check_close('current unstable direct surface path',SurfaceExchangeResistance(1,1,305._r8,.004_r8),.028_r8)
  call check_close('current stable direct surface path',SurfaceExchangeResistance(1,1,295._r8,.004_r8),.040_r8)
  RawIsoTAtm2CanopySinkZ_col=.06_r8
  call check_close('current atmospheric wind response',SurfaceExchangeResistance(1,1,300._r8,.004_r8),.064_r8)
  RawIsoTAtm2CanopySinkZ_col=.03_r8
  RawTAtm2CanopySinkZ_col=100._r8 ! a stale shared-node cache must not enter direct paths
  call UpdateSurfaceGasConductancesM(1,1,1,.5_r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('bare direct path one atmosphere all species',CondGasXSnowM_col(idg,1,1,1),.25_r8/.034_r8)
  enddo
  FracAsExposedSoil_col=.5_r8;FracEffAsLitR_col=.5_r8
  FracSurfByLitR_col=.5_r8;FracSurfSnowCovered_col=.5_r8
  call UpdateSurfaceGasConductancesM(1,1,1,.5_r8,.02_r8)
  do idg=idg_beg,idg_NH3
    GroundG=.25_r8/.034_r8 &
      +.25_r8/(.034_r8+.0139_r8*FilmRatio(idg)+.5_r8*PoreRatio(idg)) &
      +.25_r8/(.04_r8+.04_r8*PoreRatio(idg)) &
      +.25_r8/(.04_r8+.54_r8*PoreRatio(idg))
    LitterG=.5_r8/(.034_r8+.0139_r8*FilmRatio(idg))+.5_r8/(.04_r8+.04_r8*PoreRatio(idg))
    call check_close('canopy-free four-patch direct gas network',CondGasXSnowM_col(idg,1,1,1),.25_r8*GroundG)
    call check_close('canopy-free litter footprint and molecular film',GasXferCoeffLitr2Atm_col(idg,1,1,1),.125_r8*LitterG)
  enddo
  ! A complete open-snow cache must bypass the separate atmospheric segment.
  call reset_surface()
  canopy_exposed_col=.false.
  FracSurfSnowCovered_col=1._r8
  allocate(SnowAirIncludesReference_col(1,1));SnowAirIncludesReference_col=.true.
  RawH2OSnow2CanAir_col=.2_r8
  call UpdateSurfaceGasConductancesM(1,1,1,0._r8,0._r8)
  do idg=idg_beg,idg_NH3
    call check_close('complete open-snow gas path no duplicate atmosphere',CondGasXSnowM_col(idg,1,1,1),.25_r8/.2_r8)
  enddo
  call check_snow_substeps()
  write(iulog,*) 'PASS: species molecular components, common aerodynamics, surface patches and substep storage'

contains
!------------------------------------------------------------------------------------------
  subroutine check_snow_substeps()
    ! Description:
    ! Consecutive snow substeps under scalar_consistent keep the cache valid, so
    ! the previous-value bounds damp a step change of stability (each substep
    ! moves at most 20% toward the unbounded path); the first substep after
    ! initialization is unbounded.
    type(AirResistances) :: paths ! accepted snow paths of one substep [h/m]
    real(r8) :: unbounded ! complete open-snow vapor path without an anchor [h/m]
    real(r8) :: previous ! path accepted at the preceding substep [h/m]
    integer :: step
    character(len=*), parameter :: subname='check_snow_substeps'
    call PrintInfo('beg '//subname)
    call ResetAirResistanceScheme()
    call SelectAirResistanceScheme('scalar_consistent')
    if(.not.allocated(SnowAirCacheValid_col))allocate(SnowAirCacheValid_col(1,1))
    allocate(WindMesureHeight_col(1,1),TKQ_col(1,1),WindSpeedAtm_col(1,1),SnowDepth_col(1,1))
    call reset_surface()
    iFlagRaiseZ0GbyVeg=ifalse
    canopy_exposed_col=.false.
    WindMesureHeight_col=10._r8; WindSpeedAtm_col=3._r8*3600._r8; SnowDepth_col=.2_r8
    TairK_col=270._r8; TKQ_col=270._r8
    ! Local turbulent segment large enough that the stability step dominates the
    ! (separately bounded) atmospheric segment.
    RawIsoTSoil2CanAir_col=.02_r8
    ! Hourly initialization: neutral local anchor, cache invalid.
    RawH2OSnow2CanAir_col=RawIsoTSoil2CanAir_col; SnowAirCacheValid_col=.false.; SnowAirIncludesReference_col=.false.
    paths=SnowSurfaceExchange(1,1,270._r8)
    if(.not.(SnowAirCacheValid_col(1,1).and.paths%includes_reference))error stop 'open snow cache not established'
    previous=paths%vapor
    ! Unbounded path for a stable step (snow 15 K below air, Ri at its 0.075 bound).
    SnowAirCacheValid_col=.false.
    paths=SnowSurfaceExchange(1,1,255._r8)
    unbounded=paths%vapor
    if(.not.(unbounded>2._r8*previous))error stop 'stable step does not exercise the bounds'
    ! Restart from the neutral substep and take consecutive stable substeps.
    RawH2OSnow2CanAir_col=previous; SnowAirCacheValid_col=.true.
    do step=1,12
      paths=SnowSurfaceExchange(1,1,255._r8)
      call check_close('damped snow substep',paths%vapor,min(1.2_r8*previous,unbounded))
      call check_close('snow cache holds the accepted path',RawH2OSnow2CanAir_col(1,1),paths%vapor)
      previous=paths%vapor
    enddo
    call check_close('damped snow substeps reach the unbounded path',previous,unbounded)
    call ResetAirResistanceScheme()
    call PrintInfo('end '//subname)
  end subroutine check_snow_substeps
!------------------------------------------------------------------------------------------
  subroutine check_exposure_case(label,LeafArea,StemArea,DeadArea,Height,SnowDepth,ExpectedExposed,ExpectedWithin)
    ! Description:
    ! Check exposed/buried aerodynamic branches, their reset after an exposed
    ! case, and the resulting complete resistance to the selected air endpoint.
    character(len=*), intent(in) :: label ! scenario description [-]
    real(r8), intent(in) :: LeafArea,StemArea,DeadArea ! live leaf/stem and dead surface areas [m2]
    real(r8), intent(in) :: Height,SnowDepth ! canopy height and snow depth [m]
    logical, intent(in) :: ExpectedExposed ! expected exposed-canopy classification [-]
    logical, intent(in) :: ExpectedWithin ! expected nonzero within-canopy aerodynamic terms [-]
    character(len=*), parameter :: subname='check_exposure_case'
    call PrintInfo('beg '//subname)
    associate(Area => plt_site%AREA3,NU => plt_site%NU, &
      ZeroTol => plt_site%ZERO,AreaTol => plt_site%ZEROS, &
      Wind => plt_site%WindSpeedAtm_col,WindHeight => plt_site%WindMesureHeight_col, &
      Koppen => plt_site%KoppenClimZone,SoilRoughness => plt_site%SoilSurfRoughness_col, &
      CanopyHeight => plt_morph%CanopyHeight_col,Leaves => plt_morph%CanopyLeafArea_col, &
      Stems => plt_morph%StemArea_col,Dead => plt_morph%StandDeadSurfArea_col, &
      Snow => plt_ew%SnowDepth,SnowCapacity => plt_ew%VLHeatCapSurfSnow_col, &
      SnowMinCapacity => plt_ew%VLHeatCapSnowMin_col,AirTemperature => plt_ew%TairK, &
      Exposed => plt_ew%canopy_exposed_col,WithinScalar => plt_ew%RawIsoTSurf2CanopyHScal_col, &
      HeightToSink => plt_ew%RawCanopyH2SinkZ_col,Atmosphere => plt_ew%RawIsoTAtm2CanopySinkZ_col)
      Area=1._r8;NU=1;ZeroTol=1.e-10_r8;AreaTol=1.e-12_r8
      Wind=7200._r8;WindHeight=2._r8;Koppen=0;SoilRoughness=.01_r8
      iFlagRaiseZ0GbyVeg=ifalse
      CanopyHeight=Height;Leaves=LeafArea;Stems=StemArea;Dead=DeadArea
      Snow=SnowDepth;SnowCapacity=SnowDepth;SnowMinCapacity=1.e-12_r8;AirTemperature=300._r8
      call CalcBoundaryLayerProperties(0._r8)
      if(Exposed.neqv.ExpectedExposed)then
        write(iulog,*)trim(label),': incorrect canopy exposure'
        error stop 'canopy exposure mismatch'
      endif
      if(ExpectedWithin)then
        if(.not.ieee_is_finite(WithinScalar) .or. .not.ieee_is_finite(HeightToSink) &
          .or. WithinScalar<=0._r8 .or. HeightToSink<=0._r8)error stop 'missing within-canopy resistance'
      else
        call check_close(label//' within-canopy scalar',WithinScalar,0._r8)
        call check_close(label//' height-to-sink resistance',HeightToSink,0._r8)
      endif
      canopy_exposed_col(1,1)=Exposed
      if(CanopyFreeSurface(1,1).eqv.ExpectedExposed)error stop 'inconsistent ground air endpoint'
      RawIsoTAtm2CanopySinkZ_col=Atmosphere
      TairK_col=300._r8;RIB_col=.01_r8
      if(ExpectedExposed)then
        call check_close(label//' local path',SurfaceExchangeResistance(1,1,300._r8,.004_r8),.004_r8)
      else
        call check_close(label//' full reference-air path', &
          SurfaceExchangeResistance(1,1,300._r8,.004_r8),.004_r8+Atmosphere)
      endif
    end associate
    call PrintInfo('end '//subname)
  end subroutine check_exposure_case
!------------------------------------------------------------------------------------------
  subroutine reset_surface()
    ! Description:
    ! Restore an idealized cell with a known neutral aerodynamic/film partition.
    character(len=*), parameter :: subname='reset_surface'
    call PrintInfo('beg '//subname)
    NUM_col=1; AREA_3D=1._r8; dts_HeatWatTP=0.25_r8
    LeafStalkAreaAll_col=1._r8;ZEROS=1.e-12_r8
    canopy_exposed_col=.true.
    TairK_col=300._r8;TKSoil1_vr=300._r8;TKSnow1_snvr=300._r8
    RIB_col=.01_r8;RawIsoTAtm2CanopySinkZ_col=.03_r8
    RawH2OSoil2CanAir_col=0.004_r8; RawIsoTSoil2CanAir_col=0.004_r8
    RawH2OLitr2CanAir_col=0.0179_r8; RawH2OSnow2CanAir_col=0.01_r8
    NeutralLitterFilm_col=0.0139_r8 ! explicit synthetic film for historical network fixtures
    LitterFilmCurrent_col=NeutralLitterFilm_col
    RawTAtm2CanopySinkZ_col=0.03_r8
    FracAsExposedSoil_col=1._r8; FracEffAsLitR_col=0._r8
    FracSurfSnowCovered_col=0._r8; FracSurfByLitR_col=0._r8
    call PrintInfo('end '//subname)
  end subroutine reset_surface
!------------------------------------------------------------------------------------------
  subroutine check_close(label,actual,expected)
    ! Description:
    ! Fail when a transport invariant is violated or a coefficient is nonfinite.
    character(len=*), intent(in) :: label !description of the checked invariant, [-]
    real(r8), intent(in) :: actual !computed resistance [h/m] or conductance [m/h or m3]
    real(r8), intent(in) :: expected !reference value in the same units as actual
    character(len=*), parameter :: subname='check_close'
    call PrintInfo('beg '//subname)
    if(.not.ieee_is_finite(actual) .or. abs(actual-expected)>1.e-12_r8*max(1._r8,abs(expected)))then
      write(iulog,*) trim(label),actual,expected
      error stop 'ground resistance invariant failed'
    endif
    call PrintInfo('end '//subname)
  end subroutine check_close
end program GroundResistanceTest
