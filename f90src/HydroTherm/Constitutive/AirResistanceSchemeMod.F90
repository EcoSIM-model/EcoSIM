module AirResistanceSchemeMod
  ! Description:
  ! Polymorphic air-side transport closures, independent of grid/state arrays.
  ! The default reproduces EcoSIM's legacy bulk Richardson and Aiken laws.
  ! Solvers own temperatures, iteration schedules, donor limits and accounting.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use DebugToolMod, only: PrintInfo
  use abortutils, only: endrun,iulog
  use MiniMathMod, only: RichardsonNumber
  use PhysPars, only: LitterFilmWindFloor
  use EcoSimConst, only: BndlResistH2OToHeatRatio,BndlResistCO2ToH2ORatio
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  character(len=*),private,parameter :: mod_filename = &
  __FILE__
  integer,parameter,public :: AirAtmosphere=1,AirSoil=2,AirLitter=3,AirSnow=4,AirCanopy=5
  character(len=*),parameter,public :: DefaultAirResistanceSignature='ecosim_bulk_aiken_v1'

  type,public :: AirResistanceInput
    ! Description:
    ! Scalar closure arguments. Lengths are m, temperatures K, resistance h/m.
    ! Only fields documented for the requested operation need be supplied.
    integer :: surface                 = AirSoil         ! endpoint/material category, one of Air* [-]
    real   (r8) :: neutral             = 0._r8           ! neutral resistance [h/m]
    real   (r8) :: previous            = 0._r8           !iteration resistance [h/m]
    real   (r8) :: minimum             = 0._r8           !minimum resistance [h/m]
    real   (r8) :: rib                 = 0._r8           ![1/K]
    real   (r8) :: air_temperature     = 273.15_r8       ! [K]
    real   (r8) :: surface_temperature = 273.15_r8       !  [K]
    logical :: correct_stability       = .true.          !apply law [-]
    logical ::  bounded                = .true.          ! bound against previous [-]
    real   (r8) :: lower               = 0.8_r8          !lower iteration bounds as fractions of previous [-]
    real   (r8) :: upper               = 1.2_r8          ! upper iteration bounds as fractions of previous [-]
    real   (r8) :: wind                = 0._r8           ! reference wind [m/h]; film operation instead uses local_wind [m/s]
    real   (r8) :: reference_height    = 0._r8           ! geometry [m]
    real   (r8) :: canopy_height       = 0._r8           ! geometry [m]
    real   (r8) :: displacement        = 0._r8           ! geometry [m]
    real   (r8) :: roughness           = 0._r8           ! geometry [m]
    real   (r8) :: ground_roughness    = 0._r8           ! geometry [m]
    real   (r8) :: litter_depth        = 0._r8           ! geometry [m]
    real   (r8) :: attenuation         = 0._r8           ![-]
    real   (r8) :: element_dimension   = 0.005_r8        ![m]
    real   (r8) :: local_wind          = 0._r8           ! [m/s]
    logical :: previous_valid=.true. ! previous resistance belongs to this closure and endpoint [-]
    real(r8) :: pressure=101325._r8 ! air pressure [Pa], supplied by column adapter
    real(r8) :: snow_depth=0._r8 ! snow-surface height above soil [m]
    real(r8) :: turbulent_neutral=0._r8 ! neutral CM turbulent path before the RAM floor [h/m]
    logical :: canopy_exposed          = .false.         ! live/standing-dead vegetation above snow [-]
    real(r8) :: interfacial=0._r8 ! neutral vapor film contained in neutral; litter only [h/m]
    logical :: film_inputs=.false. ! local_wind, element_dimension and litter_height describe the litter film [-]
    real(r8) :: litter_height=0.01_r8 ! height of local_wind above soil [m]
    real(r8) :: surface_vapor=-1._r8 ! surface vapor density; negative when unavailable [ton H2O m-3]
    real(r8) :: air_vapor=-1._r8 ! air vapor density; negative when unavailable [ton H2O m-3]
    real(r8) :: atmosphere_neutral=0._r8 ! neutral canopy-sink-to-reference path, for complete open-snow paths [h/m]
    real(r8) :: reference_air_temperature=273.15_r8 ! reference-height air temperature for that segment [K]
  end type AirResistanceInput

  type,public :: AirFilmState
    ! Description:
    ! Mixed-convection state of a residue-element vapor film, from which a family
    ! can rebuild the film of another scalar; schmidt=0 marks an absent state.
    real(r8) :: forced_sherwood=0._r8 ! forced-convection vapor Sherwood number [-]
    real(r8) :: grashof=0._r8 ! element Grashof number from the virtual temperature difference [-]
    real(r8) :: schmidt=0._r8 ! vapor Schmidt number nu/D_v at the film temperature [-]
  end type AirFilmState

  type,public :: AirResistances
    ! Description:
    ! Independent complete air-side scalar paths; excludes material/stomatal resistance.
    real(r8) :: heat=0._r8,vapor=0._r8 ! heat and water-vapor resistances [h/m]
    logical :: includes_reference=.false. ! a complete reference-air path; do not add atmosphere again
    logical :: legacy_fallback=.false. ! closure geometry requires its documented fallback
    real(r8) :: vapor_film=0._r8 ! litter film contained in vapor, set by families that rebuild it [h/m]
    type(AirFilmState) :: film_state ! mixed-convection state of vapor_film, set with it [-]
  end type AirResistances

  type,abstract,public :: AirResistanceScheme
    ! Description:
    ! A closure family; implementations may carry their own atmospheric properties.
    ! signature() must identify equations AND configured parameters for restarts.
  contains
    procedure(signature_interface),deferred :: signature
    procedure(scalar_interface),deferred :: neutral
    procedure(exchange_interface),deferred :: exchange
    procedure(scalar_interface),deferred :: litter_wind
    procedure(scalar_interface),deferred :: litter_film
    procedure(gas_interface),deferred :: gas
    procedure(material_interface),deferred :: material
    procedure :: current_film=>ProportionalCurrentFilm
  end type AirResistanceScheme

  type,extends(AirResistanceScheme),public :: EcoSIMAirResistanceScheme
    ! Description:
    ! Existing Earth closure. Extend this type to replace selected laws, or
    ! implement the abstract base to supply an entirely different closure family.
  contains
    procedure :: signature=>LegacySignature
    procedure :: neutral=>LegacyNeutral
    procedure :: exchange=>LegacyExchange
    procedure :: litter_wind=>LegacyLitterWind
    procedure :: litter_film=>LegacyLitterFilm
    procedure :: gas=>LegacyGas
    procedure :: material=>LegacyMaterial
  end type EcoSIMAirResistanceScheme

  abstract interface
    function signature_interface(this) result(signature)
      import AirResistanceScheme
      class(AirResistanceScheme),intent(in) :: this ! immutable scheme/configuration [-]
      character(len=128) :: signature ! equations and parameter identity [-]
    end function signature_interface
    
    function scalar_interface(this,input) result(resistance)
      import AirResistanceScheme,AirResistanceInput,r8
      class(AirResistanceScheme),intent(in) :: this ! immutable scheme/configuration [-]
      type(AirResistanceInput),intent(in) :: input ! operation-specific fields with units above
      real(r8) :: resistance ! h/m for resistance operations, m/s for litter_wind
    end function scalar_interface
    
    function exchange_interface(this,input) result(resistances)
      import AirResistanceScheme,AirResistanceInput,AirResistances
      class(AirResistanceScheme),intent(in) :: this ! immutable scheme/configuration [-]
      type(AirResistanceInput),intent(in) :: input ! endpoint, neutral/cache, stability and bounds
      type(AirResistances) :: resistances ! independent heat/vapor air-side paths [h/m]
    end function exchange_interface
    
    function gas_interface(this,surface,vapor,neutral,film,pore_ratio,is_co2,film_state) result(resistance)
      import AirResistanceScheme,AirFilmState,r8
      class(AirResistanceScheme),intent(in) :: this ! immutable scheme/configuration [-]
      integer,intent(in) :: surface ! Air* surface category [-]
      real(r8),intent(in) :: vapor,neutral,film ! air-side vapor path, local neutral total/current scaled film [h/m]
      real(r8),intent(in) :: pore_ratio ! D_H2O/D_species at the same state [-]
      logical,intent(in) :: is_co2 ! use prescribed CO2 conversion in the legacy law [-]
      type(AirFilmState),optional,intent(in) :: film_state ! mixed-convection state of the litter film [-]
      real(r8) :: resistance ! species air-side path only, excludes material pores [h/m]
    end function gas_interface

    function material_interface(this,surface,native) result(resistance)
      import AirResistanceScheme,r8
      class(AirResistanceScheme),intent(in) :: this ! immutable scheme/configuration [-]
      integer,intent(in) :: surface ! Air* category [-]
      real(r8),intent(in) :: native ! material/availability resistance from its own closure [h/m]
      real(r8) :: resistance ! material term; added only to vapor air-side resistance [h/m]
    end function material_interface
  end interface

  type(EcoSIMAirResistanceScheme),target,save :: legacy
  class(AirResistanceScheme),allocatable,target,save :: installed
  class(AirResistanceScheme),pointer,save :: selected=>legacy
  logical,save :: selection_locked=.false.
  public :: SetAirResistanceScheme,ResetAirResistanceScheme,GetAirResistanceSignature
  public :: EvaluateAirResistance,NeutralAirResistance,SchemeLitterWind,SchemeLitterFilm
  public :: GasAirResistance,MaterialVaporResistance,CurrentLitterFilm
  public :: AcceptedAirHeatResistance,CanopyAirExchange
contains
!------------------------------------------------------------------------------------------
  function ProportionalCurrentFilm(this,vapor,neutral,film,accepted) result(resistance)
    ! Description:
    ! Default film share of an accepted litter vapor path: the stability
    ! multiplier scales film and turbulent parts alike, so the film keeps its
    ! neutral proportion. Families that do not correct the film override this.
    class(AirResistanceScheme),intent(in) :: this ! immutable scheme/configuration [-]
    real(r8),intent(in) :: vapor   ! accepted local litter vapor path [h/m]
    real(r8),intent(in) :: neutral ! neutral local litter path including film [h/m]
    real(r8),intent(in) :: film    ! neutral Aiken vapor film [h/m]
    real(r8),intent(in) :: accepted ! film reported by the litter solver; unused here [h/m]
    real(r8) :: resistance         ! film contained in the accepted vapor path [h/m]
    character(len=*),parameter :: subname='ProportionalCurrentFilm'
    call PrintInfo('beg '//subname)
    resistance=vapor*film/neutral
    call PrintInfo('end '//subname)
  end function ProportionalCurrentFilm
!------------------------------------------------------------------------------------------
  function CurrentLitterFilm(vapor,neutral,film,accepted) result(resistance)
    ! Description:
    ! Dispatch the film contained in the accepted local litter vapor path, for
    ! species gas paths that scale only the film by molecular diffusivity.
    real(r8),intent(in) :: vapor   ! accepted local litter vapor path [h/m]
    real(r8),intent(in) :: neutral ! neutral local litter path including film [h/m]
    real(r8),intent(in) :: film    ! neutral Aiken vapor film [h/m]
    real(r8),intent(in) :: accepted ! film reported by the litter solver's accepted path [h/m]
    real(r8) :: resistance         ! current film [h/m]
    character(len=*),parameter :: subname='CurrentLitterFilm'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    resistance=selected%current_film(vapor,neutral,film,accepted)
    if(.not.ieee_is_finite(resistance).or.resistance<0._r8.or.resistance>vapor) &
      call endrun('Air resistance scheme returned an invalid current litter film')
    call PrintInfo('end '//subname)
  end function CurrentLitterFilm
!------------------------------------------------------------------------------------------
  function CanopyAirExchange(neutral,rib,ta,ts,minimum,previous) result(paths)
    ! Description:
    ! Adapt the canopy's existing temperature solver to the selected closure.
    real(r8),intent(in) :: neutral,minimum ! neutral and minimum vapor path [h/m]
    real(r8),intent(in) :: rib,ta,ts ! Richardson prefactor [1/K], air/surface [K]
    real(r8),optional,intent(in) :: previous ! preceding iteration vapor resistance [h/m]
    type(AirResistances) :: paths ! canopy-to-reference-air scalar paths [h/m]
    type(AirResistanceInput) :: input
    character(len=*),parameter :: subname='CanopyAirExchange'

    call PrintInfo('beg '//subname)
    input=AirResistanceInput(surface=AirCanopy,neutral=neutral,minimum=minimum, &
      rib=rib,air_temperature=ta,surface_temperature=ts,bounded=.false.)
    if(present(previous))then
      input%previous = previous
      input%bounded  = .true.
      input%lower    = .9_r8
      input%upper    = 1.1_r8
    endif
    paths=EvaluateAirResistance(input)
    call PrintInfo('end '//subname)
  end function CanopyAirExchange
!------------------------------------------------------------------------------------------
  function AcceptedAirHeatResistance(vapor,surface,ta,ts) result(resistance)
    ! Description:
    ! Reconstruct heat from an accepted/damped vapor anchor without correcting
    ! stability twice. Schemes must preserve vapor when correct_stability=false.
    real(r8),intent(in) :: vapor ! accepted air-side vapor resistance [h/m]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),optional,intent(in) :: ta,ts ! air/surface temperatures [K], if available
    real(r8) :: resistance ! corresponding heat resistance [h/m]
    type(AirResistanceInput) :: input
    type(AirResistances) :: paths
    character(len=*),parameter :: subname='AcceptedAirHeatResistance'

    call PrintInfo('beg '//subname)
    input=AirResistanceInput(surface=surface,neutral=vapor,correct_stability=.false.)
    if(present(ta))input%air_temperature=ta
    if(present(ts))input%surface_temperature=ts
    paths      = EvaluateAirResistance(input)
    resistance = paths%heat
    call PrintInfo('end '//subname)
  end function AcceptedAirHeatResistance
!------------------------------------------------------------------------------------------
  subroutine SetAirResistanceScheme(scheme)
    ! Description:
    ! Install a private polymorphic configuration copy BEFORE model initialization.
    ! Selection is process-wide, like the current EcoSIM state; never switch mid-run.
    class(AirResistanceScheme),intent(in) :: scheme ! configured closure to clone [-]
    character(len=128) :: identity
    character(len=*),parameter :: subname='SetAirResistanceScheme'
    call PrintInfo('beg '//subname)
    if(selection_locked)call endrun('Reset air resistance scheme before starting a new scheme lifetime')
    identity=scheme%signature()
    if(len_trim(identity)==0)call endrun('Air resistance scheme requires a restart signature')
    select type(scheme)
    type is(EcoSIMAirResistanceScheme)
      ! The exact built-in type owns the default identity.
    class default
      if(identity==DefaultAirResistanceSignature) &
        call endrun('Custom air resistance scheme must override its restart signature')
    end select
    call ResetAirResistanceScheme()
    allocate(installed,source=scheme)
    selected=>installed
    call PrintInfo('end '//subname)
  end subroutine SetAirResistanceScheme
!------------------------------------------------------------------------------------------
  subroutine ResetAirResistanceScheme()
    ! Description:
    ! Explicitly start a new scheme lifetime with the legacy default.
    character(len=*),parameter :: subname='ResetAirResistanceScheme'
    call PrintInfo('beg '//subname)
    selected=>legacy
    selection_locked=.false.
    if(allocated(installed))deallocate(installed)
    call PrintInfo('end '//subname)
  end subroutine ResetAirResistanceScheme
!------------------------------------------------------------------------------------------
  function GetAirResistanceSignature() result(signature)
    ! Description:
    ! Return the selected closure/configuration identity for setup and checkpoints.
    character(len=128) :: signature ! identity [-]
    character(len=*),parameter :: subname='GetAirResistanceSignature'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    signature=selected%signature()
    call PrintInfo('end '//subname)
  end function GetAirResistanceSignature
!------------------------------------------------------------------------------------------
  function EvaluateAirResistance(input) result(resistances)
    ! Description:
    ! Dispatch both scalar paths together; require usable finite air-side paths.
    type(AirResistanceInput),intent(in) :: input ! closure inputs, native units as declared above
    type(AirResistances) :: resistances ! heat/vapor paths [h/m]
    character(len=*),parameter :: subname='EvaluateAirResistance'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    resistances=selected%exchange(input)
    if(.not.all(ieee_is_finite([resistances%heat,resistances%vapor])).or. &
      min(resistances%heat,resistances%vapor)<=0._r8)then
      write(iulog,*)'Invalid air-side resistance from ',trim(selected%signature())
      call endrun('Air resistance scheme returned a nonpositive or nonfinite path')
    endif
    if(.not.input%correct_stability.and.resistances%vapor/=input%neutral) &
      call endrun('Air resistance reconstruction must preserve the accepted vapor anchor')
    call PrintInfo('end '//subname)
  end function EvaluateAirResistance
!------------------------------------------------------------------------------------------
  function NeutralAirResistance(input) result(resistance)
    ! Description:
    ! Dispatch the neutral reference path using geometry, wind and minimum.
    type(AirResistanceInput),intent(in) :: input ! reference geometry [m], wind [m/h], minimum [h/m]
    real(r8) :: resistance ! neutral reference path [h/m]
    character(len=*),parameter :: subname='NeutralAirResistance'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    resistance=selected%neutral(input)
    if(.not.ieee_is_finite(resistance).or.resistance<=0._r8) &
      call endrun('Air resistance scheme returned an invalid neutral path')
    call PrintInfo('end '//subname)
  end function NeutralAirResistance
!------------------------------------------------------------------------------------------
  function SchemeLitterWind(input) result(wind)
    ! Description:
    ! Dispatch the near-litter wind profile, without changing the model's forcing.
    type(AirResistanceInput),intent(in) :: input ! wind/geometry/attenuation fields
    real(r8) :: wind ! local wind [m/s]
    character(len=*),parameter :: subname='SchemeLitterWind'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    wind=selected%litter_wind(input)
    if(.not.ieee_is_finite(wind).or.wind<0._r8)call endrun('Air resistance scheme returned invalid litter wind')
    call PrintInfo('end '//subname)
  end function SchemeLitterWind
!------------------------------------------------------------------------------------------
  function SchemeLitterFilm(input) result(resistance)
    ! Description:
    ! Dispatch the neutral residue film, distinct from material pore diffusion.
    type(AirResistanceInput),intent(in) :: input ! element_dimension [m], local_wind [m/s]
    real(r8) :: resistance ! neutral residue-element film [h/m]
    character(len=*),parameter :: subname='SchemeLitterFilm'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    resistance=selected%litter_film(input)
    if(.not.ieee_is_finite(resistance).or.resistance<0._r8) &
      call endrun('Air resistance scheme returned an invalid litter film')
    call PrintInfo('end '//subname)
  end function SchemeLitterFilm
!------------------------------------------------------------------------------------------
  function GasAirResistance(surface,vapor,neutral,film,pore_ratio,is_co2,film_state) result(resistance)
    ! Description:
    ! Dispatch species air-side transfer; material pore conversion stays separate.
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: vapor,neutral,film ! full vapor path, neutral local total/current scaled film [h/m]
    real(r8),intent(in) :: pore_ratio ! molecular diffusivity ratio D_H2O/D_species [-]
    logical,intent(in) :: is_co2 ! species is CO2 [-]
    type(AirFilmState),optional,intent(in) :: film_state ! mixed-convection state of the litter film [-]
    real(r8) :: resistance ! species air-side resistance [h/m]
    character(len=*),parameter :: subname='GasAirResistance'
    call PrintInfo('beg '//subname)
    selection_locked=.true.
    resistance=selected%gas(surface,vapor,neutral,film,pore_ratio,is_co2,film_state)
    if(.not.ieee_is_finite(resistance).or.resistance<0._r8) &
      call endrun('Air resistance scheme returned an invalid species path')
    call PrintInfo('end '//subname)
  end function GasAirResistance
!------------------------------------------------------------------------------------------
  function MaterialVaporResistance(surface,native) result(resistance)
    ! Description:
    ! Dispatch the separate vapor-only material term; never include it in heat transfer.
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: native ! native material/availability term [h/m]
    real(r8) :: resistance ! selected material term [h/m]
    character(len=*),parameter :: subname='MaterialVaporResistance'

    call PrintInfo('beg '//subname)
    selection_locked=.true.
    resistance=selected%material(surface,native)
    if(.not.ieee_is_finite(resistance).or.resistance<0._r8) &
      call endrun('Air resistance scheme returned an invalid material term')
    call PrintInfo('end '//subname)
    
  end function MaterialVaporResistance
!------------------------------------------------------------------------------------------
  function LegacySignature(this) result(signature)
    ! Description:
    ! Identify the unchanged bulk EcoSIM/Aiken closure family.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    character(len=128) :: signature ! restart identity [-]
    character(len=*),parameter :: subname='LegacySignature'
    call PrintInfo('beg '//subname)
    signature=DefaultAirResistanceSignature
    call PrintInfo('end '//subname)
  end function LegacySignature
!------------------------------------------------------------------------------------------
  function LegacyNeutral(this,input) result(resistance)
    ! Description:
    ! Existing momentum-roughness log-square path; not a resolved scalar film.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    type(AirResistanceInput),intent(in) :: input ! reference geometry, wind, minimum
    real(r8) :: resistance ! neutral bulk path [h/m]
    character(len=*),parameter :: subname='LegacyNeutral'
    call PrintInfo('beg '//subname)
    resistance=max(input%minimum,(log((input%reference_height-input%displacement)/input%roughness))**2 &
      /(0.168_r8*input%wind))
    call PrintInfo('end '//subname)
  end function LegacyNeutral
!------------------------------------------------------------------------------------------
  function LegacyExchange(this,input) result(resistances)
    ! Description:
    ! Preserve the existing clipped Richardson law and caller-specific bounds.
    ! The canopy .92 factor scales the BULK path for legacy compatibility; it
    ! is deliberately not relabeled as a physically isolated molecular film.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    type(AirResistanceInput),intent(in) :: input ! state, neutral/cache resistance and numerical bounds
    type(AirResistances) :: resistances ! separate scalar paths [h/m]
    real(r8) :: ri
    character(len=*),parameter :: subname='LegacyExchange'
    call PrintInfo('beg '//subname)
    resistances%vapor=input%neutral
    if(input%correct_stability)then
      ri=RichardsonNumber(input%rib,input%air_temperature,input%surface_temperature)
      resistances%vapor=input%neutral/(1._r8-10._r8*ri)
      if(input%bounded)resistances%vapor=max(input%lower*input%previous, &
        min(input%upper*input%previous,resistances%vapor))
      resistances%vapor=max(input%minimum,resistances%vapor)
    endif
    resistances%heat=resistances%vapor
    if(input%surface==AirCanopy)resistances%heat=resistances%vapor/BndlResistH2OToHeatRatio
    call PrintInfo('end '//subname)
  end function LegacyExchange
!------------------------------------------------------------------------------------------
  function LegacyLitterWind(this,input) result(wind)
    ! Description:
    ! Existing canopy-top log wind and exponential attenuation to 10 mm above
    ! litter; a shifted ground log profile applies without exposed vegetation.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    type(AirResistanceInput),intent(in) :: input ! wind/geometry/attenuation fields
    real(r8) :: wind ! local wind [m/s]
    real(r8) :: z,z0,zref,denominator,wind_top
    character(len=*),parameter :: subname='LegacyLitterWind'

    call PrintInfo('beg '//subname)

    if(.not.all(ieee_is_finite([input%wind,input%reference_height,input%canopy_height,input%displacement, &
      input%roughness,input%ground_roughness,input%litter_depth,input%attenuation]))) &
      call endrun('Nonfinite litter wind input')

    if(input%wind<0._r8.or.input%reference_height<=0._r8.or.input%litter_depth<0._r8) &
      call endrun('Invalid litter wind input')

    z    = input%litter_depth+0.01_r8
    z0   = max(1.e-6_r8,input%roughness)
    zref = max(input%reference_height,input%displacement+1.000001_r8*z0)
    if(input%canopy_exposed.and.input%canopy_height>input%displacement+z0)then
      denominator=log((zref-input%displacement)/z0)
      if(z<input%canopy_height)then
        wind_top = input%wind*log((input%canopy_height-input%displacement)/z0)/denominator
        wind     = wind_top*exp(-max(0._r8,input%attenuation)*(1._r8-z/input%canopy_height))
      else
        wind=input%wind*log((z-input%displacement)/z0)/denominator
      endif
    else
      z0   = max(1.e-6_r8,input%ground_roughness)
      wind = input%wind*log(1._r8+z/z0)/log(1._r8+input%reference_height/z0)
    endif
    wind=max(0._r8,wind)/3600._r8
    call PrintInfo('end '//subname)
  end function LegacyLitterWind
!------------------------------------------------------------------------------------------
  function LegacyLitterFilm(this,input) result(resistance)
    ! Description:
    ! Aiken (1997) Eq. 9 with the existing calm-wind regularization, in h/m.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    type(AirResistanceInput),intent(in) :: input ! element dimension [m], local wind [m/s]
    real(r8) :: resistance ! neutral film [h/m]
    character(len=*),parameter :: subname='LegacyLitterFilm'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([input%element_dimension,input%local_wind]))) &
      call endrun('Nonfinite litter film input')
    if(input%element_dimension<=0._r8.or.input%local_wind<0._r8)call endrun('Invalid litter film input')
    resistance=307._r8*sqrt(input%element_dimension/max(LitterFilmWindFloor,input%local_wind))/3600._r8
    call PrintInfo('end '//subname)
  end function LegacyLitterFilm
!------------------------------------------------------------------------------------------
  function LegacyGas(this,surface,vapor,neutral,film,pore_ratio,is_co2,film_state) result(resistance)
    ! Description:
    ! Preserve bulk canopy CO2 scaling and species-independent bare/snow air
    ! paths. The caller supplies the already stability-scaled local litter film;
    ! its atmospheric segment must never be counted as a molecular film.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: vapor,neutral,film ! air-side vapor path, local neutral total/current scaled film [h/m]
    real(r8),intent(in) :: pore_ratio ! D_H2O/D_species [-]
    logical,intent(in) :: is_co2 ! species is CO2 [-]
    type(AirFilmState),optional,intent(in) :: film_state ! not used by the legacy law [-]
    real(r8) :: resistance,scaled_film,ratio ! [h/m], [h/m], [-]
    character(len=*),parameter :: subname='LegacyGas'
    call PrintInfo('beg '//subname)
    resistance=vapor
    if(surface==AirLitter)then
      scaled_film  = film
      ratio        = pore_ratio**(2._r8/3._r8)
      if(is_co2)ratio = BndlResistCO2ToH2ORatio
      resistance=(vapor-scaled_film)+scaled_film*ratio
    elseif(surface==AirCanopy.and.is_co2)then
      resistance=BndlResistCO2ToH2ORatio*vapor
    endif
    call PrintInfo('end '//subname)
  end function LegacyGas
!------------------------------------------------------------------------------------------
  function LegacyMaterial(this,surface,native) result(resistance)
    ! Description:
    ! Retain native soil/litter material closures and the existing snow RZ term.
    class(EcoSIMAirResistanceScheme),intent(in) :: this ! scheme configuration [-]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: native ! material/availability resistance [h/m]
    real(r8) :: resistance ! unchanged material term [h/m]
    character(len=*),parameter :: subname='LegacyMaterial'

    call PrintInfo('beg '//subname)
    resistance=native
    call PrintInfo('end '//subname)
  end function LegacyMaterial
end module AirResistanceSchemeMod
