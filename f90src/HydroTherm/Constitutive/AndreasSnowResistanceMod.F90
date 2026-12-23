module AndreasSnowResistanceMod
  ! Description:
  ! Earth snow heat/vapor scalar roughness from Andreas (1987), summarized in
  ! Andreas (2002), Eq. 4.1/Table 2. Retain EcoSIM Richardson stability and its
  ! current iteration schedule; this is not a complete MOST stability scheme.
  use data_kind_mod, only: r8=>DAT_KIND_R8
  use AirResistanceSchemeMod
  use MiniMathMod, only: RichardsonNumber
  use DebugToolMod, only: PrintInfo
  use abortutils, only: endrun
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  character(len=*),private,parameter :: mod_filename = &
  __FILE__
  real(r8),parameter,public :: AndreasSnowZ0M=0.001_r8 ! prescribed snow momentum roughness [m], uncalibrated
  real(r8), parameter :: kappa      = 0.4_r8 ! [-]
  real(r8), parameter:: blend_limit = 0.1_r8 ! [m]
  real(r8), parameter :: wind_floor = 0.01_r8 ! [m/s]
  character(len=*),parameter,public :: AndreasSnowSignature='andreas_snow_v1_z0_1mm_blend_0p1m_ri_rs0'

  type,extends(EcoSIMAirResistanceScheme),public :: AndreasSnowResistanceScheme
    ! Description:
    ! Replace only snow air-side heat/vapor and its availability resistance.
    ! All non-snow closures retain the parent implementation.
  contains
    procedure :: signature => SnowSignature
    procedure :: exchange  => SnowExchange
    procedure :: material  => SnowMaterial
  end type AndreasSnowResistanceScheme
  public :: AndreasScalarRoughness,AndreasNeutralSnowPaths,AndreasSnowSublayers,AndreasSnowNode
contains
!------------------------------------------------------------------------------------------
  function SnowSignature(this) result(signature)
    ! Description:
    ! Identify the fixed equations, geometry priors and stability/availability policy.
    class(AndreasSnowResistanceScheme),intent(in) :: this ! immutable closure [-]
    character(len=128) :: signature ! checkpoint identity [-]
    character(len=*),parameter :: subname='SnowSignature'
    call PrintInfo('beg '//subname)
    signature=AndreasSnowSignature
    call PrintInfo('end '//subname)
  end function SnowSignature
!------------------------------------------------------------------------------------------
  subroutine AndreasScalarRoughness(ustar,z0,nu,zh,zq)
    ! Description:
    ! Natural-log polynomial ln(z_scalar/z0), Andreas (2002), Eq. 4.1/Table 2.
    ! Smooth scalar roughness CAN exceed momentum roughness. Bound R* above
    ! 1000 at the tabulated limit rather than extrapolating the rough-flow fit.
    real(r8),intent(in) :: ustar ! neutral friction velocity [m/s]
    real(r8),intent(in) :: z0 ! momentum roughness [m]
    real(r8),intent(in) :: nu ! air kinematic viscosity [m2/s]
    real(r8),intent(out) :: zh,zq ! heat and water-vapor scalar roughness [m]
    real(r8) :: reynolds,x,lh,lq
    character(len=*),parameter :: subname='AndreasScalarRoughness'

    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([ustar,z0,nu])).or.ustar<0._r8.or.min(z0,nu)<=0._r8) &
      call endrun('Invalid Andreas snow roughness inputs')
    reynolds=min(1000._r8,ustar*z0/nu)
    if(reynolds<=0.135_r8)then
      lh = 1.250_r8
      lq = 1.610_r8
    elseif(reynolds<2.5_r8)then
      x  = log(reynolds)
      lh = 0.149_r8-0.550_r8*x
      lq = 0.351_r8-0.628_r8*x
    else
      x  = log(reynolds)
      lh = 0.317_r8-0.565_r8*x-0.183_r8*x*x
      lq = 0.396_r8-0.512_r8*x-0.180_r8*x*x
    endif
    zh = z0*exp(lh)
    zq = z0*exp(lq)
    call PrintInfo('end '//subname)
  end subroutine AndreasScalarRoughness
!------------------------------------------------------------------------------------------
  function AndreasNeutralSnowPaths(height,wind,temperature,pressure) result(paths)
    ! Description:
    ! Complete neutral log-profile paths to an air node, not an added boundary
    ! film. u*=k U/ln(z/z0m); r_s=ln(z/z0m)ln(z/z0s)/(k^2 U).
    ! Air viscosity uses Sutherland's law (mu0=1.716e-5 at 273 K, S=111 K)
    ! and dry-air ideal-gas density. Calm-wind floor is numerical, not free convection.
    real(r8),intent(in) :: height ! reference height above snow [m], at least 10*z0m
    real(r8),intent(in) :: wind ! wind at that node [m/s]
    real(r8),intent(in) :: temperature ! air temperature [K]
    real(r8),intent(in) :: pressure ! air pressure [Pa]
    type(AirResistances) :: paths ! complete neutral scalar paths [h/m]
    real(r8) :: u,lm,mu,nu,zh,zq,ustar
    character(len=*),parameter :: subname='AndreasNeutralSnowPaths'

    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([height,wind,temperature,pressure])).or. &
      height<10._r8*AndreasSnowZ0M.or.wind<0._r8.or.min(temperature,pressure)<=0._r8) &
      call endrun('Invalid Andreas snow log-profile geometry or forcing')
    u     = max(wind_floor,wind)
    lm    = log(height/AndreasSnowZ0M)
    ustar = kappa*u/lm
    mu    = 1.716e-5_r8*(temperature/273._r8)**1.5_r8*(273._r8+111._r8)/(temperature+111._r8)
    nu    = mu*287.05_r8*temperature/pressure

    call AndreasScalarRoughness(ustar,AndreasSnowZ0M,nu,zh,zq)
    paths%heat  = lm*log(height/zh)/(kappa*kappa*u)/3600._r8
    paths%vapor = lm*log(height/zq)/(kappa*kappa*u)/3600._r8
    call PrintInfo('end '//subname)
  end function AndreasNeutralSnowPaths
!------------------------------------------------------------------------------------------
  function AndreasSnowSublayers(height,wind,temperature,pressure) result(paths)
    ! Description:
    ! Scalar-roughness (interfacial sublayer) part of the Andreas snow paths:
    ! r_sub,s = ln(z0m/z_s)/(k u*), u*=k U/ln(z/z0m). It is the complete
    ! Andreas path minus its momentum path ln(z/z0m)**2/(k**2 U). It is
    ! negative in smooth flow (R*<~1.8), where z_s exceeds z0m, and heat
    ! always exceeds vapor (z_h<z_q for every R*).
    real(r8),intent(in) :: height ! log-layer node height above snow [m], at least 10*z0m
    real(r8),intent(in) :: wind ! wind at that node [m/s]
    real(r8),intent(in) :: temperature ! air temperature [K]
    real(r8),intent(in) :: pressure ! air pressure [Pa]
    type(AirResistances) :: paths ! heat and vapor sublayer resistances [h/m]
    real(r8) :: u,ustar,mu,nu,zh,zq
    character(len=*),parameter :: subname='AndreasSnowSublayers'

    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([height,wind,temperature,pressure])).or. &
      height<10._r8*AndreasSnowZ0M.or.wind<0._r8.or.min(temperature,pressure)<=0._r8) &
      call endrun('Invalid Andreas snow sublayer geometry or forcing')
    u     = max(wind_floor,wind)
    ustar = kappa*u/log(height/AndreasSnowZ0M)
    mu    = 1.716e-5_r8*(temperature/273._r8)**1.5_r8*(273._r8+111._r8)/(temperature+111._r8)
    nu    = mu*287.05_r8*temperature/pressure
    call AndreasScalarRoughness(ustar,AndreasSnowZ0M,nu,zh,zq)
    paths%heat  = log(AndreasSnowZ0M/zh)/(kappa*ustar)/3600._r8
    paths%vapor = log(AndreasSnowZ0M/zq)/(kappa*ustar)/3600._r8
    call PrintInfo('end '//subname)
  end function AndreasSnowSublayers
!------------------------------------------------------------------------------------------
  subroutine AndreasSnowNode(scheme,input,height,wind,valid)
    ! Description:
    ! Near-snow log-layer node of the Andreas closure. Open snow: the reference
    ! height above snow and the atmospheric wind. Beneath exposed canopy: a
    ! blending height min(0.1 m, half the clearance below the canopy-air sink)
    ! with the scheme's attenuated litter wind. valid=.false. where the sink is
    ! almost buried and no near-snow log layer can be imposed.
    class(AirResistanceScheme),intent(in) :: scheme ! closure supplying litter_wind [-]
    type(AirResistanceInput),intent(in) :: input ! geometry, snow depth and wind (m/h)
    real(r8),intent(out) :: height ! node height above snow [m]
    real(r8),intent(out) :: wind ! wind at the node [m/s]
    logical,intent(out) :: valid ! node geometry is usable [-]
    type(AirResistanceInput) :: wind_input
    real(r8) :: clearance
    character(len=*),parameter :: subname='AndreasSnowNode'

    call PrintInfo('beg '//subname)
    valid  = .true.
    height = 0._r8
    wind   = 0._r8
    if(input%canopy_exposed)then
      clearance = input%displacement+input%roughness-input%snow_depth
      if(clearance<=20._r8*AndreasSnowZ0M.or.input%canopy_height<=0._r8)then
        valid=.false.
      else
        height                  = min(blend_limit,0.5_r8*clearance)
        wind_input              = input
        wind_input%litter_depth = input%snow_depth+height-0.01_r8
        wind                    = scheme%litter_wind(wind_input)
      endif
    else
      height = input%reference_height-input%snow_depth
      wind   = input%wind/3600._r8
    endif
    call PrintInfo('end '//subname)
  end subroutine AndreasSnowNode
!------------------------------------------------------------------------------------------
  function SnowExchange(this,input) result(paths)
    ! Description:
    ! Open snow uses a COMPLETE reference-air path; assembly must not append
    ! another atmospheric segment. Beneath canopy, join a near-snow log layer
    ! to the remaining CM turbulent path above its blending node. Wind uses
    ! the existing canopy-top/exponential profile. If the canopy-air sink is
    ! almost buried, retain the parent local path rather than impose an invalid
    ! log layer. This sheltered-canopy adaptation is a modeling approximation.
    class(AndreasSnowResistanceScheme),intent(in) :: this ! immutable closure [-]
    type(AirResistanceInput),intent(in) :: input ! current geometry, wind, temperatures and vapor anchor
    type(AirResistances) :: paths,neutral ! accepted and neutral scalar paths [h/m]
    real(r8) :: height,wind,sink,above,denom,numerator,ri,vapor
    logical :: valid
    character(len=*),parameter :: subname='SnowExchange'

    call PrintInfo('beg '//subname)
    if(input%surface/=AirSnow)then
      paths=this%EcoSIMAirResistanceScheme%exchange(input)
    else
      above=0._r8
      call AndreasSnowNode(this,input,height,wind,valid)
      if(.not.valid)then
        paths                 = this%EcoSIMAirResistanceScheme%exchange(input)
        paths%legacy_fallback = .true.
        call PrintInfo('end '//subname)
        return
      endif
      if(input%canopy_exposed)then
        sink=input%displacement+input%roughness
        if(input%attenuation>0._r8.and.input%turbulent_neutral>0._r8)then
          denom=exp(-input%attenuation*input%ground_roughness/input%canopy_height) &
            -exp(-input%attenuation*sink/input%canopy_height)
          numerator=exp(-input%attenuation*(input%snow_depth+height)/input%canopy_height) &
            -exp(-input%attenuation*sink/input%canopy_height)
          if(denom>tiny(1._r8))above=input%turbulent_neutral*max(0._r8,min(1._r8,numerator/denom))
        endif
      endif

      neutral       = AndreasNeutralSnowPaths(height,wind,input%air_temperature,input%pressure)
      neutral%heat  = neutral%heat+above
      neutral%vapor = neutral%vapor+above
      vapor         = input%neutral
      if(input%correct_stability)then
        ri    = RichardsonNumber(input%rib,input%air_temperature,input%surface_temperature)
        vapor = neutral%vapor/(1._r8-10._r8*ri)

        if(input%bounded.and.input%previous_valid)vapor=max(input%lower*input%previous,min(input%upper*input%previous,vapor))
        vapor=max(input%minimum,vapor)
      endif
      paths%vapor              = vapor
      paths%heat               = vapor*(neutral%heat/neutral%vapor)
      paths%includes_reference = .not.input%canopy_exposed
    endif
    call PrintInfo('end '//subname)
  end function SnowExchange
!------------------------------------------------------------------------------------------
  function SnowMaterial(this,surface,native) result(resistance)
    ! Description:
    ! Snow has an exposed moisture source: rs=0, as in JULES Best et al. (2011)
    ! Sect. 2.3. Retain the solver's donor limits and latent/enthalpy accounting.
    class(AndreasSnowResistanceScheme),intent(in) :: this ! immutable closure [-]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: native ! material availability resistance [h/m]
    real(r8) :: resistance ! selected vapor-only material term [h/m]
    character(len=*),parameter :: subname='SnowMaterial'
    
    call PrintInfo('beg '//subname)
    resistance=native
    if(surface==AirSnow)resistance=0._r8
    call PrintInfo('end '//subname)
  end function SnowMaterial
end module AndreasSnowResistanceMod
