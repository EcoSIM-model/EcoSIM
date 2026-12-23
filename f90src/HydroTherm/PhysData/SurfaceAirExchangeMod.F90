module SurfaceAirExchangeMod
  ! Description:
  ! Select the ground-exchange air endpoint and assemble a current full-path
  ! resistance when no live or standing-dead canopy is exposed above snow.
  ! Adapt grid state to the selected polymorphic heat/vapor transport scheme.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use DebugToolMod, only: PrintInfo
  use AirResistanceSchemeMod
  use PhysPars, only: RAM
  use LandSurfDataType, only: canopy_exposed_col,RIB_col,RawIsoTAtm2CanopySinkZ_col, &
    RawTAtm2CanopySinkZ_col,ZeroPlaneDisplacem_col,RoughnessLength_col, &
    SoilSurfRoughness_col,TKQ_col,WindMesureHeight_col
  use PlantTraitDataType, only: CanopyHeight_col
  use EcoSIMConfig, only: iFlagRaiseZ0GbyVeg
  use ElmIDMod, only: iTrue
  use ClimForcDataType, only: TairK_col,WindSpeedAtm_col,PBOT_col
  use CanopyDataType, only: RawIsoTSurf2SinkZ_col,FracSWRad2Grnd_col
  use SnowDataType, only: SnowDepth_col
  implicit none
  private
  character(len=*), private, parameter :: mod_filename = &
  __FILE__
  public :: CanopyFreeSurface,SurfaceExchangeResistance,LitterSurfaceWind,NeutralLitterFilmResistance
  public :: LocalSurfaceExchange,SurfaceExchangePaths,AtmosphereExchange,AtmosphereHeatResistance
contains
!------------------------------------------------------------------------------------------
  function LitterSurfaceWind(ReferenceWind,ReferenceHeight,CanopyHeight,Displacement, &
    Roughness,GroundRoughness,LitterDepth,Attenuation,CanopyExposed) result(wind)
    ! Description:
    ! Estimate wind 10 mm above flat litter using the model's neutral above-canopy
    ! log profile and an exponential profile anchored at canopy-top wind. The
    ! canopy-free fallback uses a ground log profile shifted by its roughness.
    ! This wind-profile approximation is separate from Aiken's film correlation.
    real(r8), intent(in) :: ReferenceWind   ! reference wind [m h-1]
    real(r8), intent(in) :: ReferenceHeight ! wind reference height above soil [m]
    real(r8), intent(in) :: CanopyHeight    ! live/standing-dead canopy height [m]
    real(r8), intent(in) :: Displacement    ! canopy displacement height [m]
    real(r8), intent(in) :: Roughness       ! canopy aerodynamic roughness [m]
    real(r8), intent(in) :: GroundRoughness ! ground roughness for canopy-free profile [m]
    real(r8), intent(in) :: LitterDepth     ! actual flat-litter patch thickness [m]
    real(r8), intent(in) :: Attenuation     ! within-canopy wind attenuation coefficient [-]
    logical, intent(in) :: CanopyExposed    ! live or standing-dead canopy above snow [-]
    real(r8) :: wind                       ! estimated local wind [m s-1]
    type(AirResistanceInput) :: input
    character(len=*), parameter :: subname='LitterSurfaceWind'

    call PrintInfo('beg '//subname)
    input=AirResistanceInput(wind=ReferenceWind,reference_height=ReferenceHeight,canopy_height=CanopyHeight, &
      displacement=Displacement,roughness=Roughness,ground_roughness=GroundRoughness,litter_depth=LitterDepth, &
      attenuation=Attenuation,canopy_exposed=CanopyExposed)
    wind=SchemeLitterWind(input)
    call PrintInfo('end '//subname)
  end function LitterSurfaceWind
!------------------------------------------------------------------------------------------
  function NeutralLitterFilmResistance(ElementDimension,LocalWind) result(resistance)
    ! Description:
    ! Aiken et al., Agron. J. 89:404-415 (1997), Eq. 9: rb=307*sqrt(d/U).
    ! Convert s/m to native h/m. Regularize calm wind explicitly; the floor is
    ! numerical and does not represent a resolved natural-convection pathway.
    real(r8), intent(in) :: ElementDimension ! effective residue-element diameter/width [m]
    real(r8), intent(in) :: LocalWind        ! wind 10 mm above flat litter [m s-1]
    real(r8) :: resistance                  ! neutral residue-element film resistance [h m-1]
    type(AirResistanceInput) :: input
    character(len=*), parameter :: subname='NeutralLitterFilmResistance'

    call PrintInfo('beg '//subname)
    input=AirResistanceInput(element_dimension=ElementDimension,local_wind=LocalWind)
    resistance=SchemeLitterFilm(input)
    call PrintInfo('end '//subname)
  end function NeutralLitterFilmResistance
!------------------------------------------------------------------------------------------
  function CanopyFreeSurface(NY,NX) result(canopy_free)
    ! Description:
    ! Use the same hourly exposure diagnostic as canopy aerodynamics, including
    ! fallow columns and canopies buried beneath snow. Hold it through the hour
    ! so resistance assembly and the selected air endpoint remain consistent.
    integer, intent(in) :: NY,NX       ! row and column indices [-]
    logical :: canopy_free             ! true when ground branches exchange with reference air [-]
    character(len=*), parameter :: subname='CanopyFreeSurface'

    call PrintInfo('beg '//subname)
    canopy_free=.not.canopy_exposed_col(NY,NX)
    call PrintInfo('end '//subname)
  end function CanopyFreeSurface
!------------------------------------------------------------------------------------------
  function SurfaceExchangeResistance(NY,NX,SurfaceTemperature,LocalResistance) result(resistance)
    ! Description:
    ! Return local resistance for a canopy-air endpoint, or add the atmospheric
    ! segment once for reference air. Each canopy-free patch uses its current
    ! temperature in the existing bounded atmospheric stability correction.
    integer, intent(in) :: NY,NX                ! row and column indices [-]
    real(r8), intent(in) :: SurfaceTemperature  ! current soil, litter or snow temperature [K]
    real(r8), intent(in) :: LocalResistance     ! local aerodynamic/film segment [h m-1]
    real(r8) :: resistance                      ! complete aerodynamic resistance to the selected air endpoint [h m-1]
    type(AirResistances) :: atmospheric
    character(len=*), parameter :: subname='SurfaceExchangeResistance'

    call PrintInfo('beg '//subname)
    resistance=LocalResistance
    if(CanopyFreeSurface(NY,NX))then
      atmospheric=AtmosphereExchange(NY,NX,SurfaceTemperature)
      resistance=resistance+atmospheric%vapor
    endif
    call PrintInfo('end '//subname)
  end function SurfaceExchangeResistance
!------------------------------------------------------------------------------------------
  function ColumnResistanceInput(NY,NX,temperature) result(input)
    ! Description:
    ! Adapt column state to a closure request without exposing model arrays to schemes.
    integer,intent(in) :: NY,NX ! grid row/column [-]
    real(r8),intent(in) :: temperature ! current surface temperature [K]
    type(AirResistanceInput) :: input ! closure state in native units
    character(len=*),parameter :: subname='ColumnResistanceInput'
    call PrintInfo('beg '//subname)
    input%rib=RIB_col(NY,NX)
    if(allocated(TKQ_col))input%air_temperature=TKQ_col(NY,NX)
    if(allocated(TairK_col))input%reference_air_temperature=TairK_col(NY,NX)
    if(allocated(RawIsoTAtm2CanopySinkZ_col))input%atmosphere_neutral=RawIsoTAtm2CanopySinkZ_col(NY,NX)
    input%surface_temperature=temperature
    if(allocated(PBOT_col))then
      if(PBOT_col(NY,NX)>0._r8)input%pressure=PBOT_col(NY,NX)*1000._r8
    endif
    if(allocated(SnowDepth_col))input%snow_depth=SnowDepth_col(NY,NX)
    if(allocated(RawIsoTSurf2SinkZ_col))input%turbulent_neutral=RawIsoTSurf2SinkZ_col(NY,NX)
    if(allocated(FracSWRad2Grnd_col))input%attenuation=2._r8*(1._r8-FracSWRad2Grnd_col(NY,NX))
    if(allocated(WindSpeedAtm_col))input%wind=WindSpeedAtm_col(NY,NX)
    if(allocated(WindMesureHeight_col))input%reference_height=WindMesureHeight_col(NY,NX)
    if(allocated(CanopyHeight_col))input%canopy_height=CanopyHeight_col(NY,NX)
    if(allocated(ZeroPlaneDisplacem_col))input%displacement=ZeroPlaneDisplacem_col(NY,NX)
    if(allocated(RoughnessLength_col))input%roughness=RoughnessLength_col(NY,NX)
    if(allocated(SoilSurfRoughness_col))input%ground_roughness=SoilSurfRoughness_col(NY,NX)
    input%canopy_exposed=canopy_exposed_col(NY,NX)
    if(allocated(WindMesureHeight_col))then
      if(iFlagRaiseZ0GbyVeg==iTrue)then
        input%reference_height=input%reference_height+input%canopy_height
      else
        input%reference_height=max(input%reference_height,input%displacement+2._r8)
      endif
    endif
    call PrintInfo('end '//subname)
  end function ColumnResistanceInput
!------------------------------------------------------------------------------------------
  function LocalSurfaceExchange(NY,NX,temperature,surface,neutral,previous,previous_valid,interfacial, &
    local_wind,element_dimension,litter_height,surface_vapor,air_vapor) result(paths)
    ! Description:
    ! Evaluate paired local air-side paths on the existing surface substep schedule.
    integer,intent(in) :: NY,NX,surface ! grid row/column, Air* category [-]
    real(r8),intent(in) :: temperature ! current patch temperature [K]
    real(r8),intent(in) :: neutral,previous ! neutral and preceding local vapor resistance [h/m]
    logical,optional,intent(in) :: previous_valid ! preceding cache uses the selected closure/endpoint [-]
    real(r8),optional,intent(in) :: interfacial ! neutral vapor film contained in neutral [h/m]
    real(r8),optional,intent(in) :: local_wind ! neutral wind at litter_height [m/s]
    real(r8),optional,intent(in) :: element_dimension ! residue-element size [m]
    real(r8),optional,intent(in) :: litter_height ! height of local_wind above soil [m]
    real(r8),optional,intent(in) :: surface_vapor,air_vapor ! surface and air vapor densities [ton H2O m-3]
    type(AirResistances) :: paths ! local heat/vapor paths [h/m]
    type(AirResistanceInput) :: input
    character(len=*),parameter :: subname='LocalSurfaceExchange'
    call PrintInfo('beg '//subname)
    input=ColumnResistanceInput(NY,NX,temperature)
    input%surface=surface
    input%neutral=neutral
    input%previous=previous
    if(present(previous_valid))input%previous_valid=previous_valid
    if(present(interfacial))input%interfacial=interfacial
    if(present(local_wind).and.present(element_dimension).and.present(litter_height))then
      input%film_inputs       = .true.
      input%local_wind        = local_wind
      input%element_dimension = element_dimension
      input%litter_height     = litter_height
    endif
    if(present(surface_vapor))input%surface_vapor=surface_vapor
    if(present(air_vapor))input%air_vapor=air_vapor
    input%minimum=RAM
    paths=EvaluateAirResistance(input)
    call PrintInfo('end '//subname)
  end function LocalSurfaceExchange
!------------------------------------------------------------------------------------------
  function AtmosphereExchange(NY,NX,temperature) result(paths)
    ! Description:
    ! Reevaluate the atmospheric segment at the current endpoint temperature.
    integer,intent(in) :: NY,NX ! grid row/column [-]
    real(r8),intent(in) :: temperature ! endpoint temperature [K]
    type(AirResistances) :: paths ! atmospheric heat/vapor paths [h/m]
    type(AirResistanceInput) :: input
    character(len=*),parameter :: subname='AtmosphereExchange'
    call PrintInfo('beg '//subname)
    input=ColumnResistanceInput(NY,NX,temperature)
    input%surface=AirAtmosphere
    input%air_temperature=TairK_col(NY,NX)
    input%neutral=RawIsoTAtm2CanopySinkZ_col(NY,NX)
    input%previous=input%neutral
    input%minimum=RAM
    paths=EvaluateAirResistance(input)
    call PrintInfo('end '//subname)
  end function AtmosphereExchange
!------------------------------------------------------------------------------------------
  function SurfaceExchangePaths(NY,NX,temperature,local) result(paths)
    ! Description:
    ! Add the atmospheric segment exactly once for patches facing reference air.
    integer,intent(in) :: NY,NX ! grid row/column [-]
    real(r8),intent(in) :: temperature ! patch temperature [K]
    type(AirResistances),intent(in) :: local ! local heat/vapor paths [h/m]
    type(AirResistances) :: paths,atmosphere ! full and atmospheric paths [h/m]
    character(len=*),parameter :: subname='SurfaceExchangePaths'
    call PrintInfo('beg '//subname)
    paths=local
    if(CanopyFreeSurface(NY,NX).and..not.local%includes_reference)then
      atmosphere=AtmosphereExchange(NY,NX,temperature)
      paths%heat=paths%heat+atmosphere%heat
      paths%vapor=paths%vapor+atmosphere%vapor
    endif
    call PrintInfo('end '//subname)
  end function SurfaceExchangePaths
!------------------------------------------------------------------------------------------
  function AtmosphereHeatResistance(NY,NX) result(resistance)
    ! Description:
    ! Reconstruct heat from the accepted atmospheric vapor anchor for feedback.
    ! correct_stability=false preserves the anchor and avoids a second iteration.
    integer,intent(in) :: NY,NX ! grid row/column [-]
    real(r8) :: resistance ! atmospheric heat path [h/m]
    type(AirResistanceInput) :: input
    type(AirResistances) :: paths
    character(len=*),parameter :: subname='AtmosphereHeatResistance'
    call PrintInfo('beg '//subname)
    input=ColumnResistanceInput(NY,NX,TKQ_col(NY,NX))
    input%surface=AirAtmosphere
    input%air_temperature=TairK_col(NY,NX)
    input%neutral=RawTAtm2CanopySinkZ_col(NY,NX)
    input%correct_stability=.false.
    paths=EvaluateAirResistance(input)
    resistance=paths%heat
    call PrintInfo('end '//subname)
  end function AtmosphereHeatResistance
end module SurfaceAirExchangeMod
