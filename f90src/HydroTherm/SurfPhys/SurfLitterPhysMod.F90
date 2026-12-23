module SurfLitterPhysMod
  ! Description:
  ! Evolve litter water, temperature and surface exchange, including internal
  ! litter-soil transfers and conservative surface runoff updates.
  use AirResistanceSchemeMod
  use SurfaceAirExchangeMod, only: LocalSurfaceExchange,SurfaceExchangePaths
  use LitterHydraulicMod, only: LitterHydraulicParameters,LitterMatricPotential,GetLitterHydraulicParameters, &
    LitterResistance,LitterMoistureClass
  use SurfaceVaporExchangeMod, only: SurfaceVaporDensity,PartitionSurfaceVapor
  use data_kind_mod, only : r8 => DAT_KIND_R8
  use EcoSIMCtrlMod, only : etimer,ats_cpl_mode
  use MiniFuncMod,   only : gOC_to_m3_OM,TEFGASDIF
  use DebugToolMod
  use MiniMathMod
  use HydroThermData
  use SurfSoilDataType
  use GridDataType
  use SurfLitterDataType
  use ChemTranspDataType
  use SoilWaterDataType
  use SoilPropertyDataType
  use SurfPhysData
  use SoilPhysDataType
  use EcoSIMCtrlDataType
  use SOMDataType
  use LandSurfDataType
  use EcoSimConst
  use EcoSIMSolverPar
  use abortutils
  use PhysPars
  use UnitMod, only : units  
  use SoilPhysParaMod
  USE SoilHeatDataType
  USE ClimForcDataType
  use SnowPhysData
implicit none
  private
  character(len=*), parameter, private :: mod_filename=&
  __FILE__
  real(r8), parameter :: tiny_wat=1.e-13_r8

  public :: CalcLitRThermConductivity
  public :: SurfLitREnergyBalanceM
  public :: UpdateLitRPhys
  public :: XGridsSurfRunoffM
  public :: UpdateLitRBe4RunoffM
  public :: UpdateLitRAftRunoffM
  public :: PartLitSoilFractionM
  public :: EquilibrateThinLitterM
  contains

!------------------------------------------------------------------------------------------
  subroutine PartLitSoilFractionM(I,J,NY,NX)
  implicit none
  integer, intent(in) :: I,J,NY,NX
  character(len=*), parameter :: subname='PartLitSoilFractionM'

  call PrintInfo('beg '//subname)

  !if there is heat-wise significant litter layer
  IF(VHeatCapacity1_vr(0,NY,NX).GT.VHeatCapLitRMin_col(NY,NX))THEN
    
    if(SoilOrgM_vr(ielmc,0,NY,NX).GT.1.e-2_r8 .or. XVLMobileWaterLitR_col(NY,NX) .GT. 0._r8)then
      FracSurfBareSoil_col(NY,NX)=AMIN1(1.0_r8,AZMAX1(EXP(-0.8E-02_r8*(SoilOrgM_vr(ielmc,0,NY,NX)/AREA_3D(3,0,NY,NX))),&
        XVLMobileWaterLitR_col(NY,NX)/VLWatHeldCapSurf_col(NY,NX)))
    else
      FracSurfBareSoil_col(NY,NX)=1._r8
    endif

  ELSE
    FracSurfBareSoil_col(NY,NX)=1.0_r8
  ENDIF

  if(ats_shared_surface_layer.and.XVLMobileWaterLitR_col(NY,NX)>0._r8)then
    ! Preserve native litter cover while adding occupied pond area using the
    ! existing surface-retention scale. No extra pond reservoir is created.
    FracSurfBareSoil_col(NY,NX)=exp(-0.8E-02_r8*SoilOrgM_vr(ielmc,0,NY,NX)/AREA_3D(3,0,NY,NX)) &
      *(1._r8-min(1._r8,XVLMobileWaterLitR_col(NY,NX)/max(VLWatHeldCapSurf_col(NY,NX),tiny_wat)))
  endif
  FracSurfByLitR_col(NY,NX)=1.0_r8-FracSurfBareSoil_col(NY,NX)
  call PrintInfo('end '//subname)
  end subroutine PartLitSoilFractionM

!------------------------------------------------------------------------------------------
  subroutine SurfLitREnergyBalanceM(I,J,M,NY,NX,PSISV1,TopLayWatVol,Prec2LitR2,RainHeat2LitR2,&
    CumNetWatFlow2LitR,CumNetHeatFlow2LitR,CumWatFlx2SoiMicP,CumWatFlx2SoiMacP,cumNetHeatFlow2Soil,&
    HeatSensLitR2Soi1,HeatSensVapLitR2Soi1,EvapLitR2Soi1,VapXAir2LitR,HeatFluxAir2LitR)
  ! Description:
  ! Solve exposed litter exchange while retaining heat in small inactive stores.
  implicit none
  integer , intent(in) :: I,J
  integer , intent(in) :: M       !soil heat-water iteration id
  integer , intent(in) :: NY,NX
  real(r8), intent(in) :: PSISV1
  real(r8), intent(in) :: TopLayWatVol !topsoil liquid after atmospheric exchange
  real(r8), intent(in) :: Prec2LitR2       !precipitation flux to litter
  real(r8), intent(in) :: RainHeat2LitR2   !heat flux to litter by precipitation
  real(r8), intent(in) :: CumNetWatFlow2LitR
  real(r8), intent(in) :: CumNetHeatFlow2LitR
  real(r8), intent(in) :: CumWatFlx2SoiMicP,CumWatFlx2SoiMacP,cumNetHeatFlow2Soil
  real(r8), intent(out) :: HeatSensLitR2Soi1
  real(r8), intent(out) :: HeatSensVapLitR2Soi1
  real(r8), intent(out) :: EvapLitR2Soi1
  real(r8), intent(out) :: VapXAir2LitR         !water vapor flux from canopy air to litr
  real(r8), intent(out) :: HeatFluxAir2LitR     !Heat flux from canopy air to litr
  
  character(len=*), parameter :: subname='SurfLitREnergyBalanceM'
  real(r8) :: HeatSensAir2LitR
  real(r8) :: HeatSensEvapAir2LitR
  real(r8) :: LWRadLitR  
  real(r8) :: VWatLitr2,CdTLit2Soil,CdVaporLit2Soil,Radt2LitR
  real(r8) :: CNVR,CNV1
  real(r8) :: TCNDR
  real(r8) :: TCND1
  real(r8) :: DTKX
  real(r8) :: LitRAlbedo  
  real(r8) :: Radnet2LitR         !net radiation on to litter [MJ]
  real(r8) :: RadSWByLitR         !shortwave radiation absorbed by litter [MJ]
  real(r8) :: LatentHeatAir2LitR


! begin_execution
! PARAMETERS FOR CALCULATING LATENT AND SENSIBLE HEAT FLUXES
!
  call PrintInfo('beg '//subname)

  VapXAir2LitR         = 0.0_r8
  Radnet2LitR          = 0.0_r8
  LatentHeatAir2LitR   = 0.0_r8
  HeatSensEvapAir2LitR = 0.0_r8
  HeatSensAir2LitR     = 0.0_r8
  HeatFluxAir2LitR     = 0.0_r8

  EvapLitR2Soi1        = 0.0_r8
  HeatSensVapLitR2Soi1 = 0.0_r8
  HeatSensLitR2Soi1    = 0.0_r8
  LWRadLitR            = 0.0_r8

  ! Disabling litter exchange does not remove a positive thermal inventory.
  ! Only an empty store may take an arbitrary soil-temperature placeholder.
  IF(VHeatCapacity1_vr(0,NY,NX).EQ.0._r8.and..not.ats_shared_surface_layer)THEN
    TKSoil1_vr(0,NY,NX)=TKSoil1_vr(NUM_col(NY,NX),NY,NX)
  ENDIF  
!
! NET RADIATION AT RESIDUE SURFACE
!
! LitRAlbedo=litter albedo
! VLWatMicP1,VLiceMicP1=water,ice volume in litter
! RadSW2LitR_col,LWRad2LitR_col=incoming shortwave,longwave radiation
!
  !
  ! THERMAL CONDUCTIVITY BETWEEN SURFACE RESIDUE AND SOIL SURFACE
  !
  IF(FracSurfByLitR_col(NY,NX).GT.ZEROL)THEN
  ! litter layer
  ! albedo
    LitRAlbedo=(0.20_r8*VLSoilMicPMass_vr(0,NY,NX)+0.06_r8*VLWatMicP1_vr(0,NY,NX)+0.30_r8 &
      *VLiceMicP1_vr(0,NY,NX))/(VLSoilMicPMass_vr(0,NY,NX)+VLWatMicP1_vr(0,NY,NX)+VLiceMicP1_vr(0,NY,NX))

    !radiation incident on litter layer  
    RadSWByLitR          = (1.0_r8-LitRAlbedo)*RadSW2LitR_col(NY,NX)
    Radt2LitR            = RadSWByLitR+LWRad2LitR_col(NY,NX)
    !RadSW2LitR_col is per litter sub-cycle (scaled by XNPR) and is applied in each of
    !the NPR sub-cycles of SurfLitterIterationM, so the substep total is NPR times it
    Eco_RadSW_col(NY,NX) = Eco_RadSW_col(NY,NX) + RadSWByLitR*real(NPR,kind=r8)
    
    CNVR = safe_adb(VaporDiffusivityLitR_col(NY,NX)*FracAirFilledSoilPoreM_vr(M,0,NY,NX)**2*POROQ, &
      POROS_vr(0,NY,NX))
    CNV1 = WVapDifusvitySoil_vr(NUM_col(NY,NX),NY,NX)*FracAirFilledSoilPoreM_vr(M,NUM_col(NY,NX),NY,NX)**2 &
      *POROQ/POROS_vr(NUM_col(NY,NX),NY,NX)
    !there is litter layer
    IF(CNVR.GT.ZERO.AND.CNV1.GT.ZERO)THEN
      CdVaporLit2Soil=2.0_r8*CNVR*CNV1/(CNVR*DLYR_3D(3,NUM_col(NY,NX),NY,NX)+CNV1*DLYRR_COL(NY,NX))
    ELSE
      !below is a numerical hack
      CdVaporLit2Soil=2.0_r8*CNVR/(DLYR_3D(3,NUM_col(NY,NX),NY,NX)+DLYRR_COL(NY,NX))*FracSurfByLitR_col(NY,NX)
    ENDIF

    DTKX=ABS(TKSoil1_vr(0,NY,NX)-TKSoil1_vr(NUM_col(NY,NX),NY,NX))*ppmc

    call CalcLitRThermConductivity(NY,NX,DTKX,TCNDR)

    call CalcSoilThermConductivity(NX,NY,NUM_col(NY,NX),DTKX,TCND1)

    CdTLit2Soil=2.0_r8*TCNDR*TCND1/(TCNDR*DLYR_3D(3,NUM_col(NY,NX),NY,NX)+TCND1*DLYRR_COL(NY,NX))
  !
  ! SMALLER TIME STEP FOR SOLVING SURFACE RESIDUE ENERGY EXCHANGE
  !
    call SurfLitterIterationM(I,J,M,NY,NX,CdTLit2Soil,CdVaporLit2Soil,PSISV1,TopLayWatVol,Radt2LitR,Prec2LitR2,RainHeat2LitR2,&
      CumNetWatFlow2LitR,CumNetHeatFlow2LitR,CumWatFlx2SoiMicP,CumWatFlx2SoiMacP,cumNetHeatFlow2Soil,&
      EvapLitR2Soi1,HeatSensAir2LitR,HeatSensEvapAir2LitR,HeatSensLitR2Soi1,&
      HeatSensVapLitR2Soi1,LatentHeatAir2LitR,LWRadLitR,Radnet2LitR,VapXAir2LitR,HeatFluxAir2LitR)

    HeatByRad2Surf_col(NY,NX)      = HeatByRad2Surf_col(NY,NX)+Radnet2LitR
    HeatNet2Surf_col(NY,NX) = HeatNet2Surf_col(NY,NX)+Radnet2LitR &
      +LatentHeatAir2LitR+HeatSensEvapAir2LitR+HeatSensAir2LitR
    HeatSensAir2Surf_col(NY,NX)    = HeatSensAir2Surf_col(NY,NX)+HeatSensAir2LitR
    HeatEvapAir2Surf_col(NY,NX)    = HeatEvapAir2Surf_col(NY,NX)+LatentHeatAir2LitR
    HeatSensVapAir2Surf_col(NY,NX) = HeatSensVapAir2Surf_col(NY,NX)+HeatSensEvapAir2LitR
    LWRadBySurf_col(NY,NX)         = LWRadBySurf_col(NY,NX)+LWRadLitR
  ELSE
    CdVaporLit2Soil=0.0_r8
  ENDIF

  call PrintInfo('end '//subname)
  end subroutine SurfLitREnergyBalanceM
!------------------------------------------------------------------------------------------
  subroutine EquilibrateThinLitterM(NY,NX)
  ! Description:
  ! Couple thermally small or unexposed litter to topsoil by a conservative
  ! internal heat transfer, including snow-covered steps. Accept the transfer
  ! before phase change and before accumulating current-step heat faces.
  integer, intent(in) :: NY,NX ! column indices [north-south, west-east]
  character(len=*), parameter :: subname='EquilibrateThinLitterM'
  real(r8) :: LitterCapacity,SoilCapacity ! pending litter and current soil capacities [MJ/cell/K]
  real(r8) :: LitterEnergy,HeatToSoil ! pending litter energy and signed internal transfer [MJ/cell]
  call PrintInfo('beg '//subname)
  SoilCapacity=VHeatCapacity1_vr(NUM_col(NY,NX),NY,NX)
  LitterCapacity=cpo*m3OM_col(NY,NX)+cpw*AZMAX1(VLWatMicP1_vr(0,NY,NX) &
    +WatFLo2LitrM_col(NY,NX))+cpi*MAX(0._r8,VLiceMicP1_vr(0,NY,NX)+IceVaporMicPM_vr(0,NY,NX)/DENSICE)
  if(LitterCapacity>0._r8 .and. SoilCapacity>0._r8 .and. &
     (LitterCapacity<=VHeatCapLitRMin_col(NY,NX) .or. FracSurfByLitR_col(NY,NX)<=ZEROL))then
    LitterEnergy=VHeatCapacity1_vr(0,NY,NX)*TKSoil1_vr(0,NY,NX)+HeatFLoByWat2LitRM_col(NY,NX)
    HeatToSoil=(LitterEnergy-LitterCapacity*TKSoil1_vr(NUM_col(NY,NX),NY,NX)) &
      /(1._r8+LitterCapacity/SoilCapacity)
    HeatFLoByWat2LitRM_col(NY,NX)=HeatFLoByWat2LitRM_col(NY,NX)-HeatToSoil
    HeatFlow2Soili_3D(3,NUM_col(NY,NX),NY,NX)=HeatFlow2Soili_3D(3,NUM_col(NY,NX),NY,NX)+HeatToSoil
  endif
  call PrintInfo('end '//subname)
  end subroutine EquilibrateThinLitterM
!------------------------------------------------------------------------------------------

  subroutine CalcLitRThermConductivity(NY,NX,DTKX,TCNDR)

  use PhysPars
  implicit none
  integer , intent(in) :: NY,NX
  real(r8), intent(in) :: DTKX    !absolute temperautre gradient between litter and soil
  real(r8), intent(out) :: TCNDR
  real(r8) :: HeatDiffusByWat0,HeatDiffusByAir0
  real(r8) :: RYLXW0,RYLXA0,RYLNA0,RYLNW0
  real(r8) :: XNUSW0,XNUSA0
  real(r8) :: TCNDW0,TCNDA0,WTHET0,THETRR

  !THETRR=litter in relative volume
  !FracSoilAsAirt=relative volume as air  
  THETRR           = AZMAX1(1.0_r8-FracAirFilledSoilPore_vr(0,NY,NX)-FracSoiPAsWat_vr(0,NY,NX)-FracSoiPAsIce_vr(0,NY,NX))
  HeatDiffusByWat0 = AZMAX1(FracSoiPAsWat_vr(0,NY,NX)-TRBW)**3
  HeatDiffusByAir0 = AZMAX1(FracAirFilledSoilPore_vr(0,NY,NX)-TRBA)**3
  RYLXW0           = DTKX*HeatDiffusByWat0
  RYLXA0           = DTKX*HeatDiffusByAir0
  RYLNW0           = AMIN1(1.0E+04_r8,RYLXW*RYLXW0)
  RYLNA0           = AMIN1(1.0E+04_r8,RYLXA*RYLXA0)
  XNUSW0           = AMAX1(1.0_r8,0.68_r8+0.67_r8*RYLNW0**0.25_r8/DNUSW)
  XNUSA0           = AMAX1(1.0_r8,0.68_r8+0.67_r8*RYLNA0**0.25_r8/DNUSA)
  TCNDW0           = 2.067E-03_r8*XNUSW0
  TCNDA0           = 9.050E-05_r8*XNUSA0
  WTHET0           = 1.467_r8-0.467_r8*FracSoilAsAirt(0,NY,NX)
  TCNDR            = (0.779_r8*THETRR*9.050E-04_r8+0.622_r8*FracSoiPAsWat_vr(0,NY,NX)*TCNDW0 &
    +0.380_r8*FracSoiPAsIce_vr(0,NY,NX)*7.844E-03_r8+WTHET0*FracAirFilledSoilPore_vr(0,NY,NX)*TCNDA0) &
    /(0.779_r8*THETRR+0.622_r8*FracSoiPAsWat_vr(0,NY,NX)+0.380_r8*FracSoiPAsIce_vr(0,NY,NX)+WTHET0*FracAirFilledSoilPore_vr(0,NY,NX))
  end subroutine CalcLitRThermConductivity

!------------------------------------------------------------------------------------------

  subroutine SurfLitterIterationM(I,J,M,NY,NX,CdTLit2Soil,CdVaporLit2Soil,PSISV1,TopLayWatVol,Radt2LitR,Prec2LitR2,RainHeat2LitR2,&
    CumNetWatFlow2LitR,CumNetHeatFlow2LitR,CumWatFlx2SoiMicP,CumWatFlx2SoiMacP,cumNetHeatFlow2Soil,&
    EvapLitR2Soi1,HeatSensAir2LitR,HeatSensEvapAir2LitR,HeatSensLitR2Soi1,&
    HeatSensVapLitR2Soi1,LatentHeatAir2LitR,LWRadLitR,Radnet2LitR,VapXAir2LitR,HeatFluxAir2LitR)
  ! Description:
  ! Advance litter water and energy through inner steps, using the selected
  ! atmospheric endpoint and accepting matching implicit thermal corrections.
  implicit none
  integer, intent(in) :: I,J
  integer, intent(in) :: M     !soil heat-flow iteration id
  integer, intent(in) :: NY,NX
  real(r8), intent(in) :: CdTLit2Soil     !heat conductance between litter and soil [1/(m2 K h)]
  real(r8), intent(in) :: CdVaporLit2Soil     !water conductance between litter and soil [m/h]
  real(r8), intent(in) :: PSISV1     !surface soil suction pressure [MPa]
  real(r8), intent(in) :: TopLayWatVol !topsoil liquid after atmospheric exchange
  real(r8), intent(in) :: Radt2LitR    !incident radiation per litter substep [MJ/grid cell]
  real(r8), intent(in) :: Prec2LitR2                !precipitation water flux added to litter [m3H2O d-2]
  real(r8), intent(in) :: RainHeat2LitR2           !heat carried by precipitation per litter substep [MJ/grid cell]
  real(r8), intent(in) :: CumNetWatFlow2LitR      !cumulative net water flux to litter
  real(r8), intent(in) :: CumNetHeatFlow2LitR     !accepted heat entering litter before these substeps [MJ/grid cell]
  real(r8), intent(in) :: CumWatFlx2SoiMicP
  real(r8), intent(in) :: CumWatFlx2SoiMacP
  real(r8), intent(in) :: cumNetHeatFlow2Soil
  real(r8), intent(inout) :: EvapLitR2Soi1         !cumulated evaporation flux from litter to soil [kg H2O]
  real(r8), intent(inout) :: HeatSensAir2LitR      !accepted sensible heat incl. implicit correction [MJ/grid cell]
  real(r8), intent(inout) :: HeatSensEvapAir2LitR  !cumulated sensible heat associated with water flux [MJ]
  real(r8), intent(inout) :: HeatSensLitR2Soi1     !cumulated sensible heat flux from litter to soil [MJ]
  real(r8), intent(inout) :: HeatSensVapLitR2Soi1  !cumulated heat flux from litter to soil due to water vapor flux [MJ]
  real(r8), intent(inout) :: LatentHeatAir2LitR    !cumulated latent heat from air to litter [MJ]
  real(r8), intent(inout) :: LWRadLitR             !accepted emitted longwave incl. implicit correction [MJ/grid cell]
  real(r8), intent(inout) :: Radnet2LitR           !accepted net radiation incl. implicit correction [MJ]
  real(r8), intent(inout) :: VapXAir2LitR
  real(r8), intent(inout) :: HeatFluxAir2LitR       !accepted atmospheric heat incl. implicit corrections [MJ]

  character(len=*), parameter :: subname='SurfLitterIterationM'
  integer  :: NN
  real(r8) :: tk1pre,VHCPRXX
  real(r8) :: VaporSoi1,VapLitR,VPY
  real(r8) :: TKXR,TK1X,TKY
  real(r8) :: FLVC,FLVX,ENGYR
  real(r8) :: HFLWC,HFLWX
  real(r8) :: EvapAtm2LitR2          !(>0)evporation flux from air to litter [ton H2O]
  real(r8) :: LatentHeatAir2LitR2    !latent heat flux from air to litter [MJ]
  real(r8) :: HeatSensEvapAir2LitR2  !sensible heat associated with water flux [MJ]
  real(r8) :: NetHeatAir2LitR2       !residual heat flux into litter by subtracting latent and sensible heat from radiation [MJ]
  real(r8) :: LWRadLitR2             !outgoing long wave radiation from litter [MJ]
  real(r8) :: ThetaWLitR             !volumetric water held in litter [m3 water/m3 litter]
  real(r8) :: HeatSensAir2LitR2      !sensible heat flux from air to litter [MJ]
  real(r8) :: EvapLitR2Soi2          !evaporation flux from litter to soil [kg H2O]
  real(r8) :: HeatSensVapLitR2Soi2   !advective heat by evaporation [MJ]
  real(r8) :: CdLitREvap             !conductance of evaporation [m3]
  type(AirResistances) :: ExchangePaths ! separate full heat/vapor air-side paths [h/m]
  real(r8) :: Radnet2LitR2           !litter net radiation,after taking out outgoing radiation from litter [MJ]
  real(r8) :: HeatFluxAir2LitR2      !total residual heat into litter [MJ]
  real(r8) :: HeatSensLitR2Soi2      !sensible heat flux from litter to soil
  real(r8) :: VLHeatCapcityLitR2,VLHeatCapacitySoil2
  real(r8) :: VLWatMicP12,VWatLitr2
  real(r8) :: TKR1,TKS1,dWLitR,TKR0
  real(r8) :: ENGYS,dLWRaddTKR2
  real(r8) :: dt_litrHeat            !time step for solving litter heat/water fluxes
  real(r8) :: CdLitRHSens,RadHeatCorrection,SensHeatCorrection
  real(r8) :: tHeatLitR2Soil2,TKR1Pre
  real(r8) :: LitREnergyNew,LitRTempDenom
  real(r8) :: IceLitter,VaporDemand,LiquidVapor,IceVapor,LatentDerivative,IceSoil
  real(r8) :: VapLitRBuoyancy ! litter surface vapor density for film buoyancy [ton H2O m-3]
  real(r8) :: PotVaporDemand !aerodynamic-only signed vapor demand [m3 water equivalent/cell/step]
  type(LitterHydraulicParameters) :: litter_parameters
  real(r8) :: RLitterEvap ! current porous-litter internal vapor resistance [h m-1]
  integer :: LitterClass ! wet-to-dry conductivity index [-]

! begin_execution
  call PrintInfo('beg '//subname)

  IceLitter=MAX(0._r8,VLiceMicP1_vr(0,NY,NX)+IceVaporMicPM_vr(0,NY,NX)/DENSICE)
  VWatLitr2          = VLWatMicP1_vr(0,NY,NX)+CumNetWatFlow2LitR
  VLHeatCapcityLitR2 = VHeatCapacity1_vr(0,NY,NX)+cpw*CumNetWatFlow2LitR &
    +cpi*IceVaporMicPM_vr(0,NY,NX)/DENSICE
  ENGYR = TKSoil1_vr(0,NY,NX)*VHeatCapacity1_vr(0,NY,NX)+CumNetHeatFlow2LitR
  IF(VLHeatCapcityLitR2.GT.0._r8)THEN
    TKR1 = ENGYR/VLHeatCapcityLitR2
  ELSEIF(VLHeatCapcityLitR2.EQ.0._r8 .AND. ENGYR.EQ.0._r8)THEN
    TKR1 = TKSoil1_vr(NUM_col(NY,NX),NY,NX)
  ELSE
    write(*,*)subname,': invalid initial litter capacity/energy',I,J,M,NY,NX,VLHeatCapcityLitR2,ENGYR
    call endrun(mod_filename,__LINE__)
  ENDIF
  if(ats_shared_surface_layer)TKR1=TKSoil1_vr(0,NY,NX)
  TKR0 = TKR1
  VLHeatCapacitySoil2 = VHeatCapacity1_vr(NUM_col(NY,NX),NY,NX)
  VLWatMicP12         = AZMAX1(TopLayWatVol+CumWatFlx2SoiMicP)
  TKS1                = TKSoil1_vr(NUM_col(NY,NX),NY,NX)
  !
  !embedded iteration, local time step size
  dt_litrHeat            = dts_HeatWatTP/real(NPR,kind=r8)      !time step for litter flux calculation
  CdLitRHSens_col(NY,NX) = 0._r8
  D5000: DO NN=1,NPR
    RAeroLitter_col(NY,NX)=SurfaceResistanceMissing
    RLitterEvap_col(NY,NX)=SurfaceResistanceMissing
    ! Save current enthalpy even when drying has disabled litter exchange.
    ENGYR = VLHeatCapcityLitR2*TKR1
    ENGYS = VLHeatCapacitySoil2*TKS1
    !significant litter presence

    IF(VLHeatCapcityLitR2.GT.VHeatCapLitRMin_col(NY,NX))THEN
      !
      ! AERODYNAMIC RESISTANCE ABOVE RESIDUE INCLUDING
      ! RESISTANCE IMPOSED BY PLANT CANOPY
      !
      ! RI=Richardsons number
      ! RIB=isothermal RI
      ! TKQ,TKR1=canopy air,litter temperature
      ! RLitterEvap=state-dependent internal resistance; RZ retained only for ATS
      ! RAGX,RA=litter blr
      ! RAG,RAGR=isothermal blr at ground surface
      ! CdLitREvap,CdLitRHSens=conductance for litter latent,sensible heat fluxes
      !
      ! Litter surface vapor for film buoyancy uses the matric potential at the
      ! start of this substep; it is updated below for the vapor flux itself.
      if(.not.ats_cpl_mode)then
        VapLitRBuoyancy=SurfaceVaporDensity(TKR1,PSISM1_vr(0,NY,NX),IceLitter)
      else
        VapLitRBuoyancy=vapsat(TKR1)*EXP(18._r8*PSISM1_vr(0,NY,NX)/(RGASC*TKR1))
      endif
      ExchangePaths=LocalSurfaceExchange(NY,NX,TKR1,AirLitter,RawIsoTLitr2CanAir_col(NY,NX), &
        RawH2OLitr2CanAir_col(NY,NX),interfacial=NeutralLitterFilm_col(NY,NX), &
        local_wind=LitterLocalWind_col(NY,NX),element_dimension=LitterElementDimension_col(NY,NX), &
        litter_height=LitterWindHeight_col(NY,NX),surface_vapor=VapLitRBuoyancy,air_vapor=VPQ_col(NY,NX))
      RawH2OLitr2CanAir_col(NY,NX)=ExchangePaths%vapor
      LitterFilmCurrent_col(NY,NX)=ExchangePaths%vapor_film
      LitterFilmState_col(NY,NX)=ExchangePaths%film_state
      ExchangePaths=SurfaceExchangePaths(NY,NX,TKR1,ExchangePaths)
      if(AScaledCdWOverLitr_col(NY,NX)>0._r8)RAeroLitter_col(NY,NX)=ExchangePaths%vapor
      CdLitRHSens=AScaledCdHOverLitr_col(NY,NX)/ExchangePaths%heat
      !
      !     NET RADIATION AT RESIDUE SURFACE
      !
      !     LWRadLitR2=longwave radiation emitted by litter
      !     ThetaWLitR=litter water content
      !     VWatLitRHoldCapcity=maximum water retention by litter
      !     PSISM1=litter matric water potential
      !
      LWRadLitR2   = LWEmscefLitR_col(NY,NX)*TKR1**4/real(NPR,kind=r8)
      dLWRaddTKR2  = -4._r8*LWRadLitR2/TKR1
      Radnet2LitR2 = Radt2LitR-LWRadLitR2      
      !
      IF(VWatLitRHoldCapcity_col(NY,NX).GT.ZEROS2(NY,NX))THEN
        ThetaWLitR=AMIN1(VWatLitRHoldCapcity_col(NY,NX),VWatLitr2)/VLitR_col(NY,NX)
      ELSE
        ThetaWLitR=fLitRPore4WatHold_col(NY,NX)
      ENDIF
      !
      !litter has significant water
      !
      IF(VLitR_col(NY,NX).GT.ZEROS(NY,NX))THEN
        litter_parameters=GetLitterHydraulicParameters(NY,NX)
        ThetaWLitR=AZMAX1(AMIN1(VWatLitRHoldCapcity_col(NY,NX),VWatLitr2)/VLitR_col(NY,NX))
        IF(VWatLitr2.LE.ZEROS2(NY,NX))THEN
          PSISM1_vr(0,NY,NX)=PSIHY
        ELSE
          PSISM1_vr(0,NY,NX)=LitterMatricPotential(litter_parameters,ThetaWLitR)
        ENDIF
      ELSE
        ThetaWLitR         = fLitRPore4WatHold_col(NY,NX)
        PSISM1_vr(0,NY,NX) = PSI_at_Sautration_vr(0,NY,NX)
      ENDIF
      !
      !vapor pressure in litter and top soil
      if(.not.ats_cpl_mode)then
        VapLitR=SurfaceVaporDensity(TKR1,PSISM1_vr(0,NY,NX),IceLitter)
        IceSoil=MAX(0._r8,VLiceMicP1_vr(NUM_col(NY,NX),NY,NX) &
          +IceVaporMicPM_vr(NUM_col(NY,NX),NY,NX)/DENSICE)
        VaporSoi1=SurfaceVaporDensity(TKS1,PSISV1,IceSoil)
      else
        VapLitR=vapsat(TKR1)*EXP(18._r8*PSISM1_vr(0,NY,NX)/(RGASC*TKR1))
        VaporSoi1=vapsat(TKS1)*EXP(18._r8*PSISV1/(RGASC*TKS1))
      endif
      ! The atmospheric endpoint already includes its litter boundary film.
      ! Only the native porous-litter branch gets Tang-Riley; ATS owns its hydraulics.
      RLitterEvap=0._r8
      if(ats_cpl_mode)then
        RLitterEvap=RZ
      elseif(VLitR_col(NY,NX)>ZEROS(NY,NX))then
        LitterClass = LitterMoistureClass(ThetaWLitR,litter_parameters%holding_fraction)
        RLitterEvap = LitterResistance(litter_parameters,MAX(0._r8,VWatLitr2),IceLitter, &
          VLitR_col(NY,NX),AREA_3D(3,NUM_col(NY,NX),NY,NX)*FracSurfByLitR_col(NY,NX), &
          HydroCond_3D(3,LitterClass,0,NY,NX),TEFGASDIF(TKR1)*7.70E-02_r8,POROQ,VapLitR, &
          temperature=TKR1,source_potential=PSISM1_vr(0,NY,NX))
      endif
      RLitterEvap=MaterialVaporResistance(AirLitter,RLitterEvap)
      if(AScaledCdWOverLitr_col(NY,NX)>0._r8)RLitterEvap_col(NY,NX)=RLitterEvap
      CdLitREvap=AScaledCdWOverLitr_col(NY,NX)/(ExchangePaths%vapor+RLitterEvap)
      !
      !     VapLitR,VaporSoi1,VPQ_col=vapor pressure in litter,soil,canopy air, m3/m-3
      !     TKS1=soil temperature
      !     EvapAtm2LitR2=negative of litter evaporation,<0 into atmosphere
      !     LatentHeatAir2LitR2=litter latent heat flux
      !     VAP=latent heat of evaporation
      !     HeatSensEvapAir2LitR2=convective heat of evaporation flux
      !
      !     VAPOR FLUX AT RESIDUE SURFACE against atmosphere
      !
      VaporDemand=CdLitREvap*(VPQ_col(NY,NX)-VapLitR)
      PotVaporDemand=AScaledCdWOverLitr_col(NY,NX)/ExchangePaths%vapor*(VPQ_col(NY,NX)-VapLitR)
      ! Accumulate signed demand before liquid/ice availability limits.
      PotEvapGrnd_col(NY,NX)=PotEvapGrnd_col(NY,NX)+PotVaporDemand
      if(.not.ats_cpl_mode)then
        call PartitionSurfaceVapor(VaporDemand,VWatLitr2,IceLitter,TKR1,dts_wat, &
          LiquidVapor,IceVapor,LatentDerivative, &
          CdLitREvap*(VPQ_col(NY,NX)-SurfaceVaporDensity(TKR1,PSISM1_vr(0,NY,NX),1._r8)))
      else
        LiquidVapor=MAX(-MAX(0._r8,VWatLitr2)*dts_wat,VaporDemand)
        IceVapor=0._r8
        LatentDerivative=0._r8
        if(VaporDemand>-MAX(0._r8,VWatLitr2)*dts_wat)LatentDerivative=EvapLHTC
      endif
      EvapAtm2LitR2                  = LiquidVapor+IceVapor
      IceVaporMicPM_vr(0,NY,NX)      = IceVaporMicPM_vr(0,NY,NX)+IceVapor
      ! Keep gross ice loss from every litter iteration, excluding frost gains.
      QSUBLIM_col(NY,NX)            = QSUBLIM_col(NY,NX)+MAX(0._r8,-IceVapor)
      IceLitter                      = MAX(0._r8,IceLitter+IceVapor/DENSICE)
      SurfLatHeatVapDeriv_col(NY,NX) = SurfLatHeatVapDeriv_col(NY,NX)+LatentDerivative*CdLitREvap
      LatentHeatAir2LitR2            = LiquidVapor*EvapLHTC+IceVapor*SublmHTC
      HeatSensEvapAir2LitR2          = (LiquidVapor*cpw+IceVapor*cpi/DENSICE)*TKR1
      if(EvapAtm2LitR2>=0._r8.and..not.ats_cpl_mode) &
        HeatSensEvapAir2LitR2=(LiquidVapor*cpw+IceVapor*cpi/DENSICE)*TKQ_col(NY,NX)
      !
      ! SOLVE FOR RESIDUE TO SOIL SURFACE HEAT FLUXES
      !
      ! FLVC,FLVX=vapor unconstrained,vapor constrained vapor flux
      ! dt_litrHeat=time step for litter flux calculations
      ! VPY=equilibrium vapor concentration
      ! VsoiPM=litter,soil air filled porosity
      ! EvapLitR2Soi2=litter soil vapor flux
      ! HeatSensVapLitR2Soi2=convective heat of litter soil vapor flux
      ! TKXR,TK1X=interim calculation of litter,soil temperatures
      ! TKY=equilibrium litter-soil temperature
      ! HFLWC,HFLWX=litter-soil heat flux unlimited,limited by heat
      ! HeatSensLitR2Soi2=litter-soil heat flux
      ! THETPM: air-filled porosity

      ! Water flux by evaporation
      if(ats_shared_surface_layer)then
        EvapLitR2Soi2=0._r8
        HeatSensVapLitR2Soi2=0._r8
        HeatSensLitR2Soi2=0._r8
        tHeatLitR2Soil2=0._r8
      else
      IF(FracAirFilledSoilPoreM_vr(M,0,NY,NX).GT.AirFillPore_Min .AND. FracAirFilledSoilPoreM_vr(M,NUM_col(NY,NX),NY,NX).GT.AirFillPore_Min)THEN
        !
        !vapor flux from litter to soil
        FLVC = CdVaporLit2Soil*(VapLitR-VaporSoi1)*AREA_3D(3,NUM_col(NY,NX),NY,NX)*FracSurfSnoFree_col(NY,NX)*FracSurfByLitR_col(NY,NX)*dt_litrHeat        
        VPY  = (VapLitR*VLsoiAirPM_vr(M,0,NY,NX)+VaporSoi1*VLsoiAirPM_vr(M,NUM_col(NY,NX),NY,NX))/(VLsoiAirPM_vr(M,0,NY,NX)+VLsoiAirPM_vr(M,NUM_col(NY,NX),NY,NX))
        FLVX = (VapLitR-VPY)*VLsoiAirPM_vr(M,0,NY,NX)*XNPB
        !
        !TKR1:= litter layer temperature
        !TKS1:= topsoil temperature
        !
        IF(FLVC.GE.0.0_r8)THEN
          !from litter to soil
          ! Atmospheric loss has first claim on this subcycle's liquid.
          EvapLitR2Soi2=AZMAX1(AMIN1(FLVC,FLVX,AZMAX1(VWatLitr2+LiquidVapor)))
          HeatSensVapLitR2Soi2 = (cpw*TKR1*HeatAdv_scal+EvapLHTC)*EvapLitR2Soi2
        ELSE
          !from soil to litter
          EvapLitR2Soi2=AZMIN1(AMAX1(FLVC,FLVX,-AZMAX1(VLWatMicP12)*dts_wat))
          HeatSensVapLitR2Soi2 = (cpw*TKS1*HeatAdv_scal+EvapLHTC)*EvapLitR2Soi2
        ENDIF
      ELSE
        EvapLitR2Soi2        = 0.0_r8
        HeatSensVapLitR2Soi2 = 0.0_r8
      ENDIF
      !update heat capacity due to water vapor exchange
      VLHeatCapcityLitR2   = VLHeatCapcityLitR2-EvapLitR2Soi2*cpw
      VLHeatCapacitySoil2  = VLHeatCapacitySoil2 + EvapLitR2Soi2*cpw
      TKXR  = TKR1-HeatSensVapLitR2Soi2/VLHeatCapcityLitR2                                          !update litter layer temperature
      TK1X  = TKS1+HeatSensVapLitR2Soi2/VLHeatCapacitySoil2                                         !update soil layer temperature
      !
      !obtain equilibrium temperature
      TKY   = (TKXR*VLHeatCapcityLitR2+TK1X*VLHeatCapacitySoil2)/(VLHeatCapcityLitR2+VLHeatCapacitySoil2)   
      !
      !obtain sensible heat flux beween litter and soil 
      HFLWX = (TKXR-TKY)*VLHeatCapcityLitR2*XNPB                                                    !sensible heat flux > 0 into soil
      HFLWC = CdTLit2Soil*(TKXR-TK1X)*AREA_3D(3,NUM_col(NY,NX),NY,NX)*FracSurfSnoFree_col(NY,NX)*FracSurfByLitR_col(NY,NX)*dt_litrHeat
      IF(HFLWC.GE.0.0_r8)THEN
        !heat from litter to soil
        HeatSensLitR2Soi2=AZMAX1(AMIN1(HFLWX,HFLWC))
      ELSE
        !heat from soil to litter
        HeatSensLitR2Soi2=AZMIN1(AMAX1(HFLWX,HFLWC))
      ENDIF
      !
      tHeatLitR2Soil2=HeatSensLitR2Soi2+HeatSensVapLitR2Soi2
      endif
      !
      !     SOLVE FOR RESIDUE LATENT, SENSIBLE AND STORAGE HEAT FLUXES
      !
      !     HeatSensAir2LitR2,Radnet2LitR2,LatentHeatAir2LitR2=litter sensible,net radn,latent heat fluxes
      !     NetHeatAir2LitR2,HeatFluxAir2LitR2=storage,total litter heat flux
      !
      HeatSensAir2LitR2 = CdLitRHSens*(TKQ_col(NY,NX)-TKR1)    !sensible heat flux between canopy air and litter surface
      NetHeatAir2LitR2  = Radnet2LitR2+LatentHeatAir2LitR2+HeatSensAir2LitR2      !
      HeatFluxAir2LitR2 = NetHeatAir2LitR2+HeatSensEvapAir2LitR2
      !
      !     AGGREGATE WATER AND ENERGY FLUXES FROM TIME STEP FOR LITTER
      !     CALCULATIONS TO THAT FOR SOIL PROFILE
      !
      !litter does not have significant water  
    ELSE
      !not significant litter layer heat capacity
      LiquidVapor=0._r8
      IceVapor=0._r8
      EvapAtm2LitR2                = 0.0_r8
      Radnet2LitR2          = 0.0_r8
      LatentHeatAir2LitR2   = 0.0_r8
      HeatSensEvapAir2LitR2 = 0.0_r8
      HeatSensAir2LitR2     = 0.0_r8
      HeatFluxAir2LitR2     = 0.0_r8
      EvapLitR2Soi2         = 0.0_r8
      HeatSensVapLitR2Soi2  = 0.0_r8
      HeatSensLitR2Soi2     = 0.0_r8
      LWRadLitR2            = 0.0_r8
      tHeatLitR2Soil2       = 0._r8
      dLWRaddTKR2           = 0._r8
      CdLitRHSens           = 0._r8
    ENDIF

    !VWatLitr2,VLWatMicP12=water in litter, topsoil layer 
    dWLitR      = Prec2LitR2+LiquidVapor
    ! Vapor transfer is already included in the heat-capacity update above.
    ! Debit its water here so subsequent subcycles cannot reuse the donor.
    VWatLitr2   = VWatLitr2+dWLitR-EvapLitR2Soi2
    VLWatMicP12 = VLWatMicP12+EvapLitR2Soi2

    VHCPRXX     = VLHeatCapcityLitR2

    !update litter heat capacity, kJ/kg/Kelvin
    VLHeatCapcityLitR2 = VLHeatCapcityLitR2+cpw*dWLitR+cpi*IceVapor/DENSICE
    !
    TKR1Pre = TKR1
    LitREnergyNew = ENGYR+HeatFluxAir2LitR2+RainHeat2LitR2-tHeatLitR2Soil2+(-dLWRaddTKR2+CdLitRHSens)*TKR1Pre
    LitRTempDenom = VLHeatCapcityLitR2+(-dLWRaddTKR2+CdLitRHSens)
    if(ats_shared_surface_layer)then
      TKR1=TKSoil1_vr(0,NY,NX) ! flux evaluation at the prescribed ATS temperature
    elseif(VLHeatCapcityLitR2.GE.0._r8 .AND. LitRTempDenom.GT.0._r8)then
      TKR1 = LitREnergyNew/LitRTempDenom
    ELSEIF(VLHeatCapcityLitR2.EQ.0._r8 .AND. LitRTempDenom.EQ.0._r8 .AND. LitREnergyNew.EQ.0._r8)THEN
      ! An empty layer carries no energy; its reference temperature is immaterial.
      TKR1 = TKS1
    ELSE
      write(*,*)subname,': invalid litter capacity/energy',I,J,M,NY,NX,NN,VLHeatCapcityLitR2,LitREnergyNew
      call endrun(mod_filename,__LINE__)
    ENDIF
    ! Accept the same linearized radiation/sensible fluxes as the implicit solve.
    RadHeatCorrection=dLWRaddTKR2*(TKR1-TKR1Pre)
    SensHeatCorrection=-CdLitRHSens*(TKR1-TKR1Pre)
    Radnet2LitR2=Radnet2LitR2+RadHeatCorrection
    LWRadLitR2=LWRadLitR2-RadHeatCorrection
    HeatSensAir2LitR2=HeatSensAir2LitR2+SensHeatCorrection
    HeatFluxAir2LitR2=HeatFluxAir2LitR2+RadHeatCorrection+SensHeatCorrection

    VapXAir2LitR         = VapXAir2LitR+EvapAtm2LitR2
    Radnet2LitR          = Radnet2LitR+Radnet2LitR2
    LatentHeatAir2LitR   = LatentHeatAir2LitR+LatentHeatAir2LitR2
    HeatSensEvapAir2LitR = HeatSensEvapAir2LitR+HeatSensEvapAir2LitR2
    HeatSensAir2LitR     = HeatSensAir2LitR+HeatSensAir2LitR2
    HeatFluxAir2LitR     = HeatFluxAir2LitR+HeatFluxAir2LitR2

    EvapLitR2Soi1        = EvapLitR2Soi1+EvapLitR2Soi2
    HeatSensVapLitR2Soi1 = HeatSensVapLitR2Soi1+HeatSensVapLitR2Soi2
    HeatSensLitR2Soi1    = HeatSensLitR2Soi1+HeatSensLitR2Soi2
    LWRadLitR            = LWRadLitR+LWRadLitR2
    CdLitRHSens_col(NY,NX)=CdLitRHSens_col(NY,NX)+CdLitRHSens
    SurfSensHeatConduct_col(NY,NX)=SurfSensHeatConduct_col(NY,NX)+CdLitRHSens

    ! This predictor receives litter heat only; soil boundary stabilization is
    ! applied once in UpdateSoilMoistTempM, with matching surface flux records.
    if(.not.ats_shared_surface_layer)TKS1=(ENGYS+tHeatLitR2Soil2)/VLHeatCapacitySoil2

  ENDDO D5000
  
  call PrintInfo('end '//subname)

  end subroutine SurfLitterIterationM

!------------------------------------------------------------------------------------------
  subroutine UpdateLitRPhys(I,J,NY,NX,dWat,dHeat,HEATIN_lnd)
  ! Description:
  ! Apply accepted litterfall enthalpy to the native litter inventory and tally
  ! accepted litter phase heat independently of its exposed surface footprint.
  implicit none
  integer,  intent(in) :: I,J
  integer,  intent(in) :: NY,NX
  real(r8), intent(in) :: dWat   !litterfall water already added by caller [m3/grid cell]
  real(r8), intent(in) :: dHeat  !accepted heat carried by litterfall this update [MJ/grid cell]
  real(r8), intent(inout) :: HEATIN_lnd
  character(len=*), parameter :: subname='UpdateLitRPhys'

  real(r8) :: VHeatCapacityLitrX  !previous litr heat capacity before change in litter OM and water
  real(r8) :: VHeatCapacityLitR   !current litr heat capacity before change in water
  real(r8) :: dVHeatCapacityLitr  !change in heat capacity
  real(r8) :: TKRPre,ENGYR,VLWatMicPr,VLiceMicPr
  real(r8) :: ENGYZ,HS,m3OM,HeatByMassChange
  call PrintInfo('beg '//subname)


  ! CALCULATE SURFACE RESIDUE TEMPERATURE FROM ITS CHANGE
  ! IN HEAT STORAGE
  TKRPre     = TKS_vr(0,NY,NX)
  m3OM       = gOC_to_m3_OM(SoilOrgM_vr(ielmc,0,NY,NX))

  !make a copy of old heat capacity, and energy
  VHeatCapacityLitrX = VHeatCapacity_vr(0,NY,NX)
  ENGYZ              = VHeatCapacityLitrX*TKS_vr(0,NY,NX)

  !new heat capacity
  VHeatCapacity_vr(0,NY,NX) = cpw*VLWatMicP_vr(0,NY,NX)+cpi*VLiceMicP_vr(0,NY,NX)+cpo*m3OM

  THeatSoiThaw_col(NY,NX) = THeatSoiThaw_col(NY,NX)+TLitrIceHeatFlxFrez_col(NY,NX)
  
  ! Inventory updates and accepted phase heat do not depend on exposed area.
  IF(VHeatCapacity_vr(0,NY,NX).GT.0._r8)THEN
    ! Every positive store retains its sensible energy, including thin litter.
    
    ! Litterfall carries its own heat; atmospheric exchange was already solved.
    TKS_vr(0,NY,NX) = (ENGYZ+dHeat)/VHeatCapacity_vr(0,NY,NX)

    if(TKS_vr(0,NY,NX)<100._r8 .or. (TKS_vr(0,NY,NX)>373._r8 .and. VHeatCapacity_vr(0,NY,NX)>2._r8*VHeatCapLitRMin_col(NY,NX)))then
      write(*,*)I,J,NY,NX,TKS_vr(0,NY,NX),TKRPre,TairK_col(NY,NX)
      write(*,*)'WatFLo2Litr =',WatFLo2LitR_col(NY,NX),VHeatCapacity_vr(0,NY,NX),5._r8*VHeatCapLitRMin_col(NY,NX)
      write(*,*)'wat flo2litr icethaw runoff',VLWatMicPr,VLWatMicP_vr(0,NY,NX),WatFLo2LitR_col(NY,NX),TLitrIceFlxThaw_col(NY,NX)
      write(*,*)'ice',VLiceMicPr,VLiceMicP_vr(0,NY,NX)
      write(*,*)'engy',ENGYZ,dHeat                
      write(*,*)'vhc',VHeatCapacityLitrX,VHeatCapacity_vr(0,NY,NX)-VHeatCapacityLitrX
      write(*,*)'tengz',ENGYZ/VHeatCapacity_vr(0,NY,NX),TLitrIceHeatFlxFrez_col(NY,NX)/VHeatCapacity_vr(0,NY,NX)
      call endrun(trim(mod_filename)//' at line',__LINE__)
    endif  

  ELSE
    ! An empty store needs only a temperature placeholder; it contains no heat.
    TKS_vr(0,NY,NX) = TKS_vr(NUM_col(NY,NX),NY,NX)
  ENDIF

  TCS_vr(0,NY,NX)  = units%Kelvin2Celcius(TKS_vr(0,NY,NX))
  HEATIN_lnd    = HEATIN_lnd+TLitrIceHeatFlxFrez_col(NY,NX)
  call PrintInfo('end '//subname)
  end subroutine UpdateLitRPhys

!------------------------------------------------------------------------------------------
  subroutine UpdateLitRBe4RunoffM(I,J,M,NY,NX)
  ! Description:
  ! Advance litter water and sensible heat before runoff, preserving accepted
  ! transfers even when litter is below surface-exchange activity thresholds.
  implicit none
  integer, intent(in) :: M,NY,NX,I,J

  character(len=*), parameter :: subname='UpdateLitRBe4RunoffM'
  real(r8) :: VOLIRZ,ENGYR,VLHeatCapLitRPre
  real(r8) :: TK0Prev,TVWatIceLitR,VWatLitrZ
  real(r8) :: VLWatMicP10,VLiceMicP10,VLWatLitR,VLicelitR
  real(r8) :: deltaT,TMX,dLWRaddTKR,RadHeatCorrection,SensHeatCorrection,NetHeatCorrection

  ! SURFACE RESIDUE WATER AND TEMPERATURE
  !
  call PrintInfo('beg '//subname)
  
  VLWatMicP10                   = VLWatMicP1_vr(0,NY,NX)
  VLiceMicP10                   = VLiceMicP1_vr(0,NY,NX)

  VLWatMicP1_vr(0,NY,NX)        = (VLWatMicP1_vr(0,NY,NX)+WatFLo2LitrM_col(NY,NX)+LitrIceFlxThaw_col(NY,NX))
  VLiceMicP1_vr(0,NY,NX)        = (VLiceMicP1_vr(0,NY,NX)+(IceVaporMicPM_vr(0,NY,NX)-LitrIceFlxThaw_col(NY,NX))/DENSICE)

  VLairMicP1_vr(0,NY,NX)     = AZMAX1(VLPoreLitR_col(NY,NX)-VLWatMicP1_vr(0,NY,NX)-VLiceMicP1_vr(0,NY,NX))

  VLWatMicPM_vr(M+1,0,NY,NX) = VLWatMicP1_vr(0,NY,NX)
  VLsoiAirPM_vr(M+1,0,NY,NX) = VLairMicP1_vr(0,NY,NX)

!  VLWatLitR  = VLWatMicP_vr(0,NY,NX)+TLitrIceFlxThaw_col(NY,NX)+WatFLo2LitR_col(NY,NX)+TXGridSurfRunoff_2DH(NY,NX)
!  VLicelitR  = VLiceMicP_vr(0,NY,NX)-TLitrIceFlxThaw_col(NY,NX)/DENSICE
  
  TVWatIceLitR                  = VLWatMicP1_vr(0,NY,NX)+VLiceMicP1_vr(0,NY,NX)
  XVLMobileWaterLitR_col(NY,NX) = AZMAX1(TVWatIceLitR-VWatLitRHoldCapcity_col(NY,NX))
  IF(TVWatIceLitR.GT.ZEROS(NY,NX))THEN
    VWatLitrZ               = VLWatMicP1_vr(0,NY,NX)/TVWatIceLitR*VWatLitRHoldCapcity_col(NY,NX)
    VOLIRZ                  = VLiceMicP1_vr(0,NY,NX)/TVWatIceLitR*VWatLitRHoldCapcity_col(NY,NX)
    XVLMobileWatMicP(NY,NX) = AZMAX1(VLWatMicP1_vr(0,NY,NX)-VWatLitrZ)
    XVLiceMicP_col(NY,NX)   = AZMAX1(VLiceMicP1_vr(0,NY,NX)-VOLIRZ)
  ELSE
    XVLMobileWatMicP(NY,NX) = 0.0_r8
    XVLiceMicP_col(NY,NX)   = 0.0_r8
  ENDIF

  XVLMobileWaterLitRM(M+1,NY,NX) = XVLMobileWaterLitR_col(NY,NX)
  XVLMobileWatMicPM(M+1,NY,NX)   = XVLMobileWatMicP(NY,NX)
  XVLiceMicPM(M+1,NY,NX)         = XVLiceMicP_col(NY,NX)
  IF(VLitR_col(NY,NX).GT.ZEROS2(NY,NX))THEN
    FracSoiPAsWat_vr(0,NY,NX)     = AMIN1(1._r8,AZMAX1t(VLWatMicP1_vr(0,NY,NX)/VLitR_col(NY,NX)))
    FracSoiPAsIce_vr(0,NY,NX)     = AZMAX1t(VLiceMicP1_vr(0,NY,NX)/VLitR_col(NY,NX))
    FracAirFilledSoilPore_vr(0,NY,NX) = AZMAX1t(VLairMicP1_vr(0,NY,NX)/VLitR_col(NY,NX)) &
      *AZMAX1t((1.0_r8-XVLMobileWaterLitR_col(NY,NX)/VLWatHeldCapSurf_col(NY,NX)))
  ELSE
    FracSoiPAsWat_vr(0,NY,NX)     = 0.0_r8
    FracSoiPAsIce_vr(0,NY,NX)     = 0.0_r8
    FracAirFilledSoilPore_vr(0,NY,NX) = 1.0_r8
  ENDIF

  if(ats_shared_surface_layer)then
  if(VGeomLayer_vr(0,NY,NX)>0._r8)then
    ! Prescribed ATS phase fractions, including litter-free pond/ice columns.
    FracSoiPAsWat_vr(0,NY,NX)=VLWatMicP_vr(0,NY,NX)/VGeomLayer_vr(0,NY,NX)
    FracSoiPAsIce_vr(0,NY,NX)=VLiceMicP_vr(0,NY,NX)/VGeomLayer_vr(0,NY,NX)
    FracAirFilledSoilPore_vr(0,NY,NX)=max(0._r8,1._r8-FracSoiPAsWat_vr(0,NY,NX)-FracSoiPAsIce_vr(0,NY,NX))
  endif
  endif
  FracAirFilledSoilPoreM_vr(M+1,0,NY,NX) = FracAirFilledSoilPore_vr(0,NY,NX)
  VLHeatCapLitRPre                       = VHeatCapacity1_vr(0,NY,NX)                      !heat capacity
  TK0Prev                                = TKSoil1_vr(0,NY,NX)                             !residual temperature
  ENGYR                                  = VHeatCapacity1_vr(0,NY,NX)*TKSoil1_vr(0,NY,NX)  !initial energy content
  VHeatCapacity1_vr(0,NY,NX)             = cpo*m3OM_col(NY,NX)+cpw*VLWatMicP1_vr(0,NY,NX)+cpi*VLiceMicP1_vr(0,NY,NX)  !update heat capacity
  if(ats_shared_surface_layer)then
    call PrintInfo('end '//subname)
    return ! only the working donor budget changes; ATS solves actual temperature
  endif


  IF(VHeatCapacity1_vr(0,NY,NX).GT.VHeatCapLitRMin_col(NY,NX) .and. FracSurfByLitR_col(NY,NX)>1.e-3_r8)THEN
    ! Retain the historical full-step stabilizer in addition to the inner
    ! litter solve. The extra 1/dts_HeatWatTP strengthens longwave damping;
    ! it is numerical stabilization, not another physical radiation Jacobian.
    ! Removing this amplification destabilizes the Blodgett nolig case.
    dLWRaddTKR = -4._r8*LWEmscefLitR_col(NY,NX)*TK0Prev**3/dts_HeatWatTP
    TKSoil1_vr(0,NY,NX) = (ENGYR+HeatFLoByWat2LitRM_col(NY,NX)+LitrIceHeatFlxFrez_col(NY,NX) &
      +(-dLWRaddTKR+CdLitRHSens_col(NY,NX))*TK0Prev) &
      /(VHeatCapacity1_vr(0,NY,NX)+(-dLWRaddTKR+CdLitRHSens_col(NY,NX)))
    if(abs(TKSoil1_vr(0,NY,NX)-TK0Prev)>10._r8)then
      dLWRaddTKR = -2._r8*LWEmscefLitR_col(NY,NX)*(TK0Prev**3+TKSoil1_vr(0,NY,NX)**3)/dts_HeatWatTP
      TKSoil1_vr(0,NY,NX) = (ENGYR+HeatFLoByWat2LitRM_col(NY,NX)+LitrIceHeatFlxFrez_col(NY,NX) &
        +(-dLWRaddTKR+CdLitRHSens_col(NY,NX))*TK0Prev) &
        /(VHeatCapacity1_vr(0,NY,NX)+(-dLWRaddTKR+CdLitRHSens_col(NY,NX)))
    endif

    ! Record exactly the heat implied by the final stabilized solve [MJ/cell].
    ! AccumWaterVaporHeatFluxesM has already accumulated the uncorrected heat,
    ! so both the current-step and hourly litter stores need this correction.
    deltaT = TKSoil1_vr(0,NY,NX)-TK0Prev
    RadHeatCorrection = dLWRaddTKR*deltaT
    SensHeatCorrection = -CdLitRHSens_col(NY,NX)*deltaT
    NetHeatCorrection = RadHeatCorrection+SensHeatCorrection
    HeatFLoByWat2LitRM_col(NY,NX) = HeatFLoByWat2LitRM_col(NY,NX)+NetHeatCorrection
    HeatFLoByWat2LitR_col(NY,NX) = HeatFLoByWat2LitR_col(NY,NX)+NetHeatCorrection
    HeatByRad2Surf_col(NY,NX) = HeatByRad2Surf_col(NY,NX)+RadHeatCorrection
    HeatSensAir2Surf_col(NY,NX) = HeatSensAir2Surf_col(NY,NX)+SensHeatCorrection
    HeatNet2Surf_col(NY,NX) = HeatNet2Surf_col(NY,NX)+NetHeatCorrection
    LWRadBySurf_col(NY,NX) = LWRadBySurf_col(NY,NX)-RadHeatCorrection

    if(TKSoil1_vr(0,NY,NX)<200._r8 .or. (TKSoil1_vr(0,NY,NX)>373._r8 .and. VHeatCapacity1_vr(0,NY,NX)>2._r8*VHeatCapLitRMin_col(NY,NX)) )then
      write(*,*)'IJ, weird litter temp UpdateLitRBe4RunoffM=',I*1000+J,M,NY,NX
      write(*,*)TKSoil1_vr(0,NY,NX),TK0Prev,TairK_col(NY,NX),TKSoil1_vr(NUM_col(NY,NX),NY,NX)
      write(*,*)'VLHeatcap',VHeatCapacity1_vr(0,NY,NX),VLHeatCapLitRPre,FracSurfByLitR_col(NY,NX)
      write(*,*)'engy',ENGYR/VHeatCapacity1_vr(0,NY,NX),HeatFLoByWat2LitRM_col(NY,NX)/VHeatCapacity1_vr(0,NY,NX),&
        LitrIceHeatFlxFrez_col(NY,NX)/VHeatCapacity1_vr(0,NY,NX),XVLMobileWaterLitR_col(NY,NX)
      write(*,*)'cpo',cpo*m3OM_col(NY,NX),cpw*VLWatMicP1_vr(0,NY,NX),cpi*VLiceMicP1_vr(0,NY,NX),VLHeatCapLitRPre,VHeatCapLitRMin_col(NY,NX) 
      write(*,*)'cpw',cpw*VLWatMicP10,VLWatMicP10,VLiceMicP10,SoilOrgM_vr(ielmc,0,NY,NX),VLWatMicP1_vr(0,NY,NX),VLiceMicP1_vr(0,NY,NX)
      write(*,*)'watflw',ENGYR,WatFLo2LitrM_col(NY,NX),HeatFLoByWat2LitRM_col(NY,NX),HeatFLoByWat2LitRM_col(NY,NX)/(WatFLo2LitrM_col(NY,NX)*cpw)
      write(*,*)'vlwat',VLWatMicP10,WatFLo2LitrM_col(NY,NX),cumWatFlx2LitRByRunoff_col(NY,NX),cumHeatFlx2LitRByRunoff_col(NY,NX)
      write(*,*)I,J,M      
      call endrun(trim(mod_filename)//'at line',__LINE__)
    endif
  ELSEIF(VHeatCapacity1_vr(0,NY,NX).GT.0._r8)THEN
    ! Small/hidden litter still receives meltwater, internal transfers and phase
    ! heat. Advance that inventory without introducing atmospheric damping for
    ! a surface whose exchange solve was inactive.
    TKSoil1_vr(0,NY,NX)=(ENGYR+HeatFLoByWat2LitRM_col(NY,NX) &
      +LitrIceHeatFlxFrez_col(NY,NX))/VHeatCapacity1_vr(0,NY,NX)
  ELSE
    TKSoil1_vr(0,NY,NX)=TKSoil1_vr(NUM_col(NY,NX),NY,NX)
  ENDIF

!  watflw(NY, NX)  = watflw(NY,NX)+WatFLo2LitrM_col(NY,NX)
!  waticefl(NY,NX) = waticefl(NY,NX)+LitrIceFlxThaw_col(NY,NX)
  call PrintInfo('end '//subname)
  end subroutine UpdateLitRBe4RunoffM

!------------------------------------------------------------------------------------------
  subroutine UpdateLitRAftRunoffM(I,J,M,NY,NX)
  ! Description:
  ! Commit litter water and heat after runoff without resetting positive stores.
  implicit none
  integer, intent(in) :: I,J,M,NY,NX
  real(r8) :: VOLIRZ,ENGYR,VLHeatCapLitRPre
  real(r8) :: TK0Prev,TVWatIceLitR,VWatLitrZ
  real(r8) :: VLWatMicP10,VLiceMicP10,m3OM
  integer :: K

  ! SURFACE RESIDUE WATER AND TEMPERATURE

  if(ats_shared_surface_layer)return ! no independent runoff or state commit
  VLWatMicP10 = VLWatMicP1_vr(0,NY,NX)
  VLiceMicP10 = VLiceMicP1_vr(0,NY,NX)

  VLWatMicP1_vr(0,NY,NX)     = AZMAX1(VLWatMicP1_vr(0,NY,NX)+cumWatFlx2LitRByRunoff_col(NY,NX))
  VLairMicP1_vr(0,NY,NX)     = AZMAX1(VLPoreLitR_col(NY,NX)-VLWatMicP1_vr(0,NY,NX)-VLiceMicP1_vr(0,NY,NX))

  if(M.NE.NPH)then
    VLWatMicPM_vr(M+1,0,NY,NX) = VLWatMicP1_vr(0,NY,NX)
    VLsoiAirPM_vr(M+1,0,NY,NX) = VLairMicP1_vr(0,NY,NX)
  endif

  TVWatIceLitR                  = VLWatMicP1_vr(0,NY,NX)+VLiceMicP1_vr(0,NY,NX)
  XVLMobileWaterLitR_col(NY,NX) = AZMAX1(TVWatIceLitR-VWatLitRHoldCapcity_col(NY,NX))
  IF(TVWatIceLitR.GT.ZEROS(NY,NX))THEN
    VWatLitrZ               = VLWatMicP1_vr(0,NY,NX)/TVWatIceLitR*VWatLitRHoldCapcity_col(NY,NX)
    VOLIRZ                  = VLiceMicP1_vr(0,NY,NX)/TVWatIceLitR*VWatLitRHoldCapcity_col(NY,NX)
    XVLMobileWatMicP(NY,NX) = AZMAX1(VLWatMicP1_vr(0,NY,NX)-VWatLitrZ)
    XVLiceMicP_col(NY,NX)   = AZMAX1(VLiceMicP1_vr(0,NY,NX)-VOLIRZ)
  ELSE
    XVLMobileWatMicP(NY,NX) = 0.0_r8
    XVLiceMicP_col(NY,NX)   = 0.0_r8
  ENDIF

  if(M.NE.NPH)then
    XVLMobileWaterLitRM(M+1,NY,NX) = XVLMobileWaterLitR_col(NY,NX)
    XVLMobileWatMicPM(M+1,NY,NX)   = XVLMobileWatMicP(NY,NX)
    XVLiceMicPM(M+1,NY,NX)         = XVLiceMicP_col(NY,NX)
  endif

  IF(VLitR_col(NY,NX).GT.ZEROS2(NY,NX))THEN
    FracSoiPAsWat_vr(0,NY,NX)     = AMIN1(1._r8,AZMAX1t(VLWatMicP1_vr(0,NY,NX)/VLitR_col(NY,NX)))
    FracSoiPAsIce_vr(0,NY,NX)     = AMIN1(1._r8,AZMAX1t(VLiceMicP1_vr(0,NY,NX)/VLitR_col(NY,NX)))
    FracAirFilledSoilPore_vr(0,NY,NX) = AZMAX1t(VLairMicP1_vr(0,NY,NX)/VLitR_col(NY,NX)) &
      *AZMAX1t((1.0_r8-XVLMobileWaterLitR_col(NY,NX)/VLWatHeldCapSurf_col(NY,NX)))
  ELSE
    FracSoiPAsWat_vr(0,NY,NX)     = 0.0_r8
    FracSoiPAsIce_vr(0,NY,NX)     = 0.0_r8
    FracAirFilledSoilPore_vr(0,NY,NX) = 1.0_r8
  ENDIF

  if(M.NE.NPH)FracAirFilledSoilPoreM_vr(M+1,0,NY,NX) = FracAirFilledSoilPore_vr(0,NY,NX)
  VLHeatCapLitRPre           = VHeatCapacity1_vr(0,NY,NX)                !heat capacity
  TK0Prev                    = TKSoil1_vr(0,NY,NX)                                 !residual temperature
  ENGYR                      = VHeatCapacity1_vr(0,NY,NX)*TKSoil1_vr(0,NY,NX)  !initial energy content
  VHeatCapacity1_vr(0,NY,NX) = cpo*m3OM_col(NY,NX)+cpw*VLWatMicP1_vr(0,NY,NX)+cpi*VLiceMicP1_vr(0,NY,NX)  !update heat capacity

  ! Accepted runoff heat also belongs to a small positive litter store.
  IF(VHeatCapacity1_vr(0,NY,NX).GT.0._r8)THEN
    TKSoil1_vr(0,NY,NX)=(ENGYR+cumHeatFlx2LitRByRunoff_col(NY,NX))/VHeatCapacity1_vr(0,NY,NX)
!    write(*,'(50A)')('-',K=1,50)
!    write(*,*)I,J,M,NY,NX
!    write(*,*)'weird litter temp UpdateLitRAftRunoffM  =',TKSoil1_vr(0,NY,NX),TK0Prev,VHeatCapacity1_vr(0,NY,NX),VLHeatCapLitRPre
!    write(*,*)'engyr',ENGYR/VHeatCapacity1_vr(0,NY,NX),cumHeatFlx2LitRByRunoff_col(NY,NX)/VHeatCapacity1_vr(0,NY,NX)
!    write(*,*)'cpo',cpo*m3OM_col(NY,NX),cpw*VLWatMicP1_vr(0,NY,NX),cpi*VLiceMicP1_vr(0,NY,NX),VHeatCapLitRMin_col(NY,NX) 
!    write(*,*)'cpw',SoilOrgM_vr(ielmc,0,NY,NX),VLWatMicP10,VLiceMicP10,VLWatMicP1_vr(0,NY,NX),VLiceMicP1_vr(0,NY,NX)
!    write(*,*)'vlwat',VLWatMicP10,cumWatFlx2LitRByRunoff_col(NY,NX),cumHeatFlx2LitRByRunoff_col(NY,NX)
   
    if(TKSoil1_vr(0,NY,NX)<100._r8 .or. TKSoil1_vr(0,NY,NX)>400._r8)then
      write(iulog,*) 'Invalid litter temperature after runoff: I,J,M,NY,NX=',I,J,M,NY,NX
      write(iulog,*) 'Told,Tnew,C_old,C_new,E_old,runoff_heat=',TK0Prev,TKSoil1_vr(0,NY,NX), &
        VLHeatCapLitRPre,VHeatCapacity1_vr(0,NY,NX),ENGYR,cumHeatFlx2LitRByRunoff_col(NY,NX)
      write(iulog,*) 'water_old,water_new,ice_old,ice_new,runoff_water=', &
        VLWatMicP10,VLWatMicP1_vr(0,NY,NX),VLiceMicP10,VLiceMicP1_vr(0,NY,NX), &
        cumWatFlx2LitRByRunoff_col(NY,NX)
      call endrun(trim(mod_filename)//'at line',__LINE__)
    endif
  ELSE
    TKSoil1_vr(0,NY,NX)=TKSoil1_vr(NUM_col(NY,NX),NY,NX)
  ENDIF

  TKS_vr(0,NY,NX)           = TKSoil1_vr(0,NY,NX)
  VLWatMicP_vr(0,NY,NX)     = VLWatMicP1_vr(0,NY,NX)
  VLiceMicP_vr(0,NY,NX)     = VLiceMicP1_vr(0,NY,NX)
  VHeatCapacity_vr(0,NY,NX) = cpo*m3OM_col(NY,NX)+cpw*VLWatMicP_vr(0,NY,NX)+cpi*VLiceMicP_vr(0,NY,NX)
  
  end subroutine UpdateLitRAftRunoffM

!------------------------------------------------------------------------------------------

  subroutine XGridsSurfRunoffM(I,J,M,NY,NX,NHE,NHW,NVS,NVN)
  !
  !Description: 
  !Horizontal water flow between insider grids
  !Identify the upstream flow for each grid
  !Consequently, for each grid (N2,N1)
  !in each direction as specified by N, 
  !water flows out from (N2,N1) to its forward grid (N5,N4) with NN=iBehind
  !and/or flows out from (N2,N1) to its backward grid (N5B,N4B) with NN=iFront
  implicit none
  integer, intent(in) :: I,J  
  integer, intent(in) :: M,NY,NX,NHE,NHW,NVS,NVN
  character(len=*), parameter :: subname='XGridsSurfRunoffM'
  integer :: N1,N2   !source grid, with which the lateral exchange is computed 
  integer :: N,NN,N4,N5,N4B,N5B
  real(r8) :: ALT1,ALT2,ALTB
  real(r8) :: QRQ1  !equilibrium outgoing water flux
  real(r8) :: VLWatLitR,VLWatLitR1

!     begin_execution
!     LOCATE INTERNAL BOUNDARIES BETWEEN ADJACENT GRID CELLS
!
  call PrintInfo('beg '//subname)
  N1=NX;N2=NY
  DO  N=1,2     !1:iWestEastDirection, 2:iNorthSouthDirection
    DO  NN=1,2  !Denotes the position of (N2,N1) relative to the target grid, iFront  :=1; iBehind  :=2, 
      IF(N.EQ.iWestEastDirection)THEN

        !do nothing at the boundary
        IF((NX.EQ.NHE .AND. NN.EQ.iFront)    &      !at the eastern edge, there is no grid forward to (N2,N1)
          .OR. (NX.EQ.NHW .AND. NN.EQ.iBehind))THEN !at the western edge, there is no grid backward to (N2,N1)
          cycle
          !do something when 
          !a: (N2,N1) is an internal grid, 
          !b: (N2,N1) is at the eastern edge, do western flow
          !c: (N2,N1) is at the western edge, do eastern flow
          !
        ELSE
          N4  = NX+1;N5  = NY  !right/east
          N4B = NX-1;N5B = NY  !left/west
        ENDIF
      ELSEIF(N.EQ.iNorthSouthDirection)THEN
        !
        !do nothing at the boundary 
        IF((NY.EQ.NVS .AND. NN.EQ.iFront)  &       !at the southern edge, there is no grid forward to (N2,N1)
         .OR. (NY.EQ.NVN .AND. NN.EQ.iBehind))THEN !at the northern edge, there is no grid backward to (N2,N1)
          cycle
        ELSE
          N4  = NX;N5  = NY+1  !upper/south
          N4B = NX;N5B = NY-1  !lower/north
        ENDIF
      ENDIF
      !
      !     ELEVATION OF EACH PAIR OF ADJACENT GRID CELLS
      !
      !     ALT1,ALT2=elevation of source,destination
      !     QRQ1=equilibrium runoff
      !     WatFlx2LitRByRunoff,HeatFlx2LitRByRunoff=runoff, convective heat from runoff
      !     QR,HQR=hourly-accumulated runoff, convective heat from runoff
      !     WatFlux4ErosionM=runoff water flux
      !     FSLOPE_2DH=partitions surface water flow in (N=1)EW,(N=2)NS direction
      !     XVLMobileWaterLitR_col: mobile water
      !     IFLBM_2DH=runoff direction (0 = E or S, 1 = W or N)

      !     There is water for runoff
      IF(SurfRunoffPotentM_col(M,N2,N1).GT.ZEROS(N2,N1))THEN
        ! there is runoff
        ! check neighbor grids by considering (N2,N1) either as the backward grid (compared to (N5,N4)), &
        ! or the forward grid (compared to (N5B,N4B)). 
        ! source grid elevation
        ALT1=Altitude_col(N2,N1)+XVLMobileWaterLitR_col(N2,N1)/AREA_3D(3,NUM_col(N2,N1),N2,N1)
   
        ! EAST OR SOUTH RUNOFF
        ! 
        IF(NN.EQ.iFront)THEN  !check forward grid (N5,N4), i.e. (N2,N1) is backward of grid (N5,N4)
          !destination grid (N5,N4) elevation, in south or east
          ALT2=Altitude_col(N5,N4)+XVLMobileWaterLitR_col(N5,N4)/AREA_3D(3,NU_col(N5,N4),N5,N4)

          !Flow from (behind) grid (N2,N1) to the (front) grid (N5,N4), 
          IF(ALT1.GT.ALT2)THEN 
            QRQ1=AZMAX1((ALT1-ALT2)*AREA_3D(3,NUM_col(N2,N1),N2,N1)*AREA_3D(3,NU_col(N5,N4),N5,N4)) &            
              /(AREA_3D(3,NUM_col(N2,N1),N2,N1)+AREA_3D(3,NU_col(N5,N4),N5,N4))

            !assign flux to target, note FSLOPE_2DH(N,N2,N1)>0._r8, here iBehind means (N2,N1) is behind (N5,N4)
            WatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)   = AMIN1(QRQ1,SurfRunoffPotentM_col(M,N2,N1))*FSLOPE_2DH(N,N2,N1)  !>0
            HeatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)  = cpw*TKSoil1_vr(0,N2,N1)*WatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)
            XGridSurfRunoff_2DH(N,iBehind,N5,N4)       = XGridSurfRunoff_2DH(N,iBehind,N5,N4)+WatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)
            HeatXGridBySurfRunoff_2DH(N,iBehind,N5,N4) = HeatXGridBySurfRunoff_2DH(N,iBehind,N5,N4)+HeatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)
            QflxSurfRunoffM_2DH(M,N,iBehind,N5,N4)     = WatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)
            IFLBM_2DH(M,N,iBehind,N5,N4)               = 0
            IFLB_2DH(N,iBehind,N5,N4)                  = IFLBM_2DH(M,N,iBehind,N5,N4)
          ELSE
            WatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)  = 0.0_r8
            HeatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4) = 0.0_r8
            QflxSurfRunoffM_2DH(M,N,iBehind,N5,N4)    = 0.0_r8
            IFLBM_2DH(M,N,iBehind,N5,N4)              = -1
          ENDIF
          
        !  WEST OR NORTH RUNOFF
        !
        ELSEIF(NN.EQ.iBehind)THEN  !check backward grid (N5B,N4B), i.e. (N2,N1) is forward of (N5B,N4B)

          IF(N4B.GT.0 .AND. N5B.GT.0)THEN !it is a legtimate grid            
            ALTB = Altitude_col(N5B,N4B)+XVLMobileWaterLitR_col(N5B,N4B)/AREA_3D(3,NU_col(N5B,N4B),N5B,N4B)            

            !Flow from the (front) grid (N2,N1) to the (behind) grid (N5B,N4B) 
            IF(ALT1.GT.ALTB)THEN  
              QRQ1 = AZMAX1((ALT1-ALTB)*AREA_3D(3,NUM_col(N2,N1),N2,N1)*AREA_3D(3,NU_col(N5B,N4B),N5B,N4B)) &
                /(AREA_3D(3,NUM_col(N2,N1),N2,N1)+AREA_3D(3,NU_col(N5B,N4B),N5B,N4B))
              !assign flux to target, here iFront means (N2,N1) is in front of (N5B,N4B)
              WatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)   = AMIN1(QRQ1,SurfRunoffPotentM_col(M,N2,N1))*FSLOPE_2DH(N,N2,N1)  !>0
              HeatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)  = cpw*TKSoil1_vr(0,N2,N1)*WatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)
              XGridSurfRunoff_2DH(N,iFront,N5B,N4B)       = XGridSurfRunoff_2DH(N,iFront,N5B,N4B)+WatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)
              HeatXGridBySurfRunoff_2DH(N,iFront,N5B,N4B) = HeatXGridBySurfRunoff_2DH(N,iFront,N5B,N4B)+HeatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)
              QflxSurfRunoffM_2DH(M,N,iFront,N5B,N4B)     = WatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)
              IFLBM_2DH(M,N,iFront,N5B,N4B)               = 1
              IFLB_2DH(N,iFront,N5B,N4B)                  = IFLBM_2DH(M,N,iFront,N5B,N4B)
            ELSE
              WatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)  = 0.0_r8
              HeatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B) = 0.0_r8
              QflxSurfRunoffM_2DH(M,N,iFront,N5B,N4B)    = 0.0_r8
              IFLBM_2DH(M,N,iFront,N5B,N4B)              = -1
            ENDIF
          ENDIF
        ENDIF
      !no potential runoff   
      ELSE
        !there is no runoff
        WatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4)  = 0.0_r8
        HeatFlx2LitRByRunoff_2DH(N,iBehind,N5,N4) = 0.0_r8
        QflxSurfRunoffM_2DH(M,N,iBehind,N5,N4)    = 0.0_r8
        IFLBM_2DH(M,N,iBehind,N5,N4)              = -1

        IF(N4B.GT.0 .AND. N5B.GT.0)THEN
          WatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B)  = 0.0_r8
          HeatFlx2LitRByRunoff_2DH(N,iFront,N5B,N4B) = 0.0_r8
          QflxSurfRunoffM_2DH(M,N,iFront,N5B,N4B)    = 0.0_r8
          IFLBM_2DH(M,N,iFront,N5B,N4B)              = -1
        ENDIF
      ENDIF
    ENDDO  
  ENDDO
  call PrintInfo('end '//subname)
  end subroutine XGridsSurfRunoffM


end module SurfLitterPhysMod
