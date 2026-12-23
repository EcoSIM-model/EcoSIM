module ScalarConsistentResistanceMod
  ! Description:
  ! Earth air-side closure family that separates heat and water-vapor transfer
  ! by one physical rule applied to every surface:
  !   r_air,H = r_turb + r_int,H ,  r_air,q = r_turb + r_int,q
  !   r_int,H = r_int,q * (D_v/alpha)**(2/3)   (laminar film, Sh/Nu=(Sc/Pr)**(1/3))
  ! The turbulent segment is shared by heat and vapor and is the only segment
  ! that receives the bulk Richardson stability correction. Molecular ratios
  ! are applied only to an identified interfacial (film) component:
  !  - litter: the residue-element vapor film, consistent with the existing
  !    species gas law that scales the same film by (D_v/D_s)**(2/3). Buoyancy
  !    reaches the film only through physical pathways: (1) without exposed
  !    canopy, the near-litter wind follows a Businger-Dyer stability-adjusted
  !    profile; beneath exposed canopy it stays on the neutral attenuated profile
  !    (stability dependence of in-canopy attenuation is not represented); and
  !    (2) element-scale natural convection (Churchill and Chu, 1975, horizontal
  !    cylinder) is combined with the Aiken forced film as Sh**3 = Sh_f**3 + Sh_n**3,
  !    with buoyancy from the virtual-temperature difference;
  !  - snow: the interfacial sublayer of Andreas (1987; 2002, Eq. 4.1/Table 2)
  !    scalar roughness, r_sub,s = ln(z0m/z_s)/(k u*), added unstability-corrected
  !    to the inherited EcoSIM turbulent snow path. u*, z0m (1 mm) and the node
  !    come from the Andreas closure; z_h<z_q, so heat exceeds vapor. The Andreas
  !    complete-path geometry and its rs=0 material change are NOT adopted;
  !  - soil, atmosphere: no film is identified, so heat equals vapor;
  !  - canopy: the bulk canopy path is a momentum log-profile path with no
  !    identified leaf boundary layer, so heat, vapor and CO2 share it.
  ! Neutral geometry, wind profiles, the Aiken film magnitude, material terms
  ! and iteration bounds are inherited from the EcoSIM family unchanged.
  use data_kind_mod, only: r8=>DAT_KIND_R8
  use AirResistanceSchemeMod
  use AndreasSnowResistanceMod, only: AndreasSnowSublayers,AndreasSnowNode
  use MiniMathMod, only: RichardsonNumber
  use DebugToolMod, only: PrintInfo
  use abortutils, only: endrun
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  character(len=*),private,parameter :: mod_filename = &
  __FILE__
  real(r8),parameter :: reference_temperature = 273.15_r8   ! property reference temperature [K]
  real(r8),parameter :: reference_pressure    = 101325._r8  ! property reference pressure [Pa]
  real(r8),parameter :: alpha_reference       = 1.89e-5_r8  ! air thermal diffusivity at reference state [m2/s]
  real(r8),parameter :: vapor_reference       = 2.178e-5_r8 ! water-vapor diffusivity in air at reference state [m2/s]
  real(r8),parameter :: diffusivity_exponent  = 1.81_r8     ! temperature exponent of both diffusivities [-]
  real(r8),parameter :: film_exponent         = 2._r8/3._r8 ! laminar-film Pr/Sc exponent [-]
  real(r8),parameter :: viscosity_reference   = 1.33e-5_r8  ! air kinematic viscosity at reference state [m2/s]
  real(r8),parameter :: gravity               = 9.80665_r8  ! gravitational acceleration [m/s2]
  real(r8),parameter :: dry_air_gas_constant  = 287.05_r8   ! specific gas constant of dry air [J/(kg K)]
  real(r8),parameter :: pi                    = 3.141592653589793_r8
  character(len=*),parameter,public :: ScalarConsistentSignature= &
    'ecosim_scalar_consistent_v6_turb_shared_mixedconv_natfilm_stabwind_bulkri_canopy_equal_snow_andreas_sublayer'
  ! Configurations without the snow sublayer keep the v2 family name; stability-wind
  ! configurations carry bulkri since the bulk-Ri wind-profile inversion (v4); v5
  ! floors the open-snow path once, as a complete reference-air path; mixed-film
  ! configurations carry natfilm since heat and species films are rebuilt from
  ! their own mixed-convection numbers (v6).
  character(len=*),parameter :: ScalarConsistentV2Signature= &
    'ecosim_scalar_consistent_v2_turb_shared_mixedconv_natfilm_stabwind_bulkri_canopy_equal'
  character(len=*),parameter :: BulkRiTag='_bulkri_natfilm' ! stability-wind and mixed-film identity suffix for ablations [-]

  type,extends(EcoSIMAirResistanceScheme),public :: ScalarConsistentResistanceScheme
    ! Description:
    ! EcoSIM geometry with heat/vapor/gas separation restricted to identified films.
    ! The four components can be switched off individually for attribution
    ! (sensitivity) runs; with all four off the family reproduces EcoSIM.
    logical :: turbulent_stability = .true. ! Richardson law on turbulence only; film buoyancy via wind profile and convection [-]
    logical :: heat_film           = .true. ! give litter heat the (D_v/alpha)**(2/3) film [-]
    logical :: canopy_shared       = .true. ! canopy heat and CO2 share the bulk vapor path [-]
    logical :: snow_roughness      = .true. ! add the Andreas scalar-roughness sublayer to snow [-]
  contains
    procedure :: signature    => ConsistentSignature
    procedure :: exchange     => ConsistentExchange
    procedure :: gas          => ConsistentGas
    procedure :: current_film => ConsistentCurrentFilm
  end type ScalarConsistentResistanceScheme
  public :: AirThermalDiffusivity,AirVaporDiffusivity,AirKinematicViscosity,HeatToVaporFilmRatio
  public :: StabilityWindRatio,ChurchillChuCylinder,MixedConvectionFilm
  public :: BulkRichardsonStability,ProfileBulkRichardson,MixedFilmRatio
contains
!------------------------------------------------------------------------------------------
  function ConsistentSignature(this) result(signature)
    ! Description:
    ! Identify the decomposition, film exponent and canopy policy for checkpoints.
    class(ScalarConsistentResistanceScheme),intent(in) :: this ! immutable closure [-]
    character(len=128) :: signature ! checkpoint identity [-]
    character(len=*),parameter :: subname='ConsistentSignature'
    call PrintInfo('beg '//subname)
    if(this%snow_roughness)then
      signature=ScalarConsistentSignature
      if(.not.(this%turbulent_stability.and.this%heat_film.and.this%canopy_shared)) &
        write(signature,'(A,4L1)')'ecosim_scalar_consistent_v6_ablation_stab_film_canopy_snow=', &
          this%turbulent_stability,this%heat_film,this%canopy_shared,this%snow_roughness
      if(.not.(this%turbulent_stability.and.this%heat_film.and.this%canopy_shared).and.this%turbulent_stability) &
        signature=trim(signature)//BulkRiTag
    else
      signature=ScalarConsistentV2Signature
      if(.not.(this%turbulent_stability.and.this%heat_film.and.this%canopy_shared)) &
        write(signature,'(A,3L1)')'ecosim_scalar_consistent_v2_ablation_stab_film_canopy=', &
          this%turbulent_stability,this%heat_film,this%canopy_shared
      if(.not.(this%turbulent_stability.and.this%heat_film.and.this%canopy_shared).and.this%turbulent_stability) &
        signature=trim(signature)//BulkRiTag
    endif
    call PrintInfo('end '//subname)
  end function ConsistentSignature
!------------------------------------------------------------------------------------------
  function AirThermalDiffusivity(temperature,pressure) result(alpha)
    ! Description:
    ! Air thermal diffusivity, 1.89e-5 m2/s at 273.15 K and 101.325 kPa
    ! (Monteith and Unsworth, 2013, Appendix A), scaled as (T/T0)**1.81 (P0/P);
    ! within 1% of the tabulated 0-40 C values.
    real(r8),intent(in) :: temperature ! air temperature [K]
    real(r8),intent(in) :: pressure    ! air pressure [Pa]
    real(r8) :: alpha                  ! thermal diffusivity [m2/s]
    character(len=*),parameter :: subname='AirThermalDiffusivity'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([temperature,pressure])).or.min(temperature,pressure)<=0._r8) &
      call endrun('Invalid state for air thermal diffusivity')
    alpha=alpha_reference*(temperature/reference_temperature)**diffusivity_exponent &
      *(reference_pressure/pressure)
    call PrintInfo('end '//subname)
  end function AirThermalDiffusivity
!------------------------------------------------------------------------------------------
  function AirVaporDiffusivity(temperature,pressure) result(diffusivity)
    ! Description:
    ! Molecular diffusivity of water vapor in air, Massman (1998), Atmos.
    ! Environ. 32:1111-1127: 2.178e-5 m2/s at 273.15 K, 101.325 kPa, (T/T0)**1.81 (P0/P).
    real(r8),intent(in) :: temperature ! air temperature [K]
    real(r8),intent(in) :: pressure    ! air pressure [Pa]
    real(r8) :: diffusivity            ! water-vapor diffusivity [m2/s]
    character(len=*),parameter :: subname='AirVaporDiffusivity'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([temperature,pressure])).or.min(temperature,pressure)<=0._r8) &
      call endrun('Invalid state for air vapor diffusivity')
    diffusivity=vapor_reference*(temperature/reference_temperature)**diffusivity_exponent &
      *(reference_pressure/pressure)
    call PrintInfo('end '//subname)
  end function AirVaporDiffusivity
!------------------------------------------------------------------------------------------
  function AirKinematicViscosity(temperature,pressure) result(viscosity)
    ! Description:
    ! Air kinematic viscosity, 1.33e-5 m2/s at 273.15 K and 101.325 kPa
    ! (Monteith and Unsworth, 2013, Appendix A), scaled as (T/T0)**1.81 (P0/P).
    real(r8),intent(in) :: temperature ! air temperature [K]
    real(r8),intent(in) :: pressure    ! air pressure [Pa]
    real(r8) :: viscosity              ! kinematic viscosity [m2/s]
    character(len=*),parameter :: subname='AirKinematicViscosity'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([temperature,pressure])).or.min(temperature,pressure)<=0._r8) &
      call endrun('Invalid state for air kinematic viscosity')
    viscosity=viscosity_reference*(temperature/reference_temperature)**diffusivity_exponent &
      *(reference_pressure/pressure)
    call PrintInfo('end '//subname)
  end function AirKinematicViscosity
!------------------------------------------------------------------------------------------
  function MomentumStabilityFunction(zeta) result(psi)
    ! Description:
    ! Integrated momentum stability function: Paulson (1970) for unstable
    ! zeta<0, and -5*zeta (Businger-Dyer) for stable zeta>=0.
    real(r8),intent(in) :: zeta ! height over Obukhov length [-]
    real(r8) :: psi             ! integrated stability correction [-]
    real(r8) :: x
    character(len=*),parameter :: subname='MomentumStabilityFunction'
    call PrintInfo('beg '//subname)
    if(zeta<0._r8)then
      x=(1._r8-16._r8*zeta)**0.25_r8
      psi=2._r8*log(0.5_r8*(1._r8+x))+log(0.5_r8*(1._r8+x*x))-2._r8*atan(x)+0.5_r8*pi
    else
      psi=-5._r8*zeta
    endif
    call PrintInfo('end '//subname)
  end function MomentumStabilityFunction
!------------------------------------------------------------------------------------------
  function HeatStabilityFunction(zeta) result(psi)
    ! Description:
    ! Integrated heat stability function: Paulson (1970) for unstable zeta<0,
    ! and -5*zeta (Businger-Dyer) for stable zeta>=0.
    real(r8),intent(in) :: zeta ! height over Obukhov length [-]
    real(r8) :: psi             ! integrated stability correction [-]
    real(r8) :: x
    character(len=*),parameter :: subname='HeatStabilityFunction'
    call PrintInfo('beg '//subname)
    if(zeta<0._r8)then
      x=(1._r8-16._r8*zeta)**0.25_r8
      psi=2._r8*log(0.5_r8*(1._r8+x*x))
    else
      psi=-5._r8*zeta
    endif
    call PrintInfo('end '//subname)
  end function HeatStabilityFunction
!------------------------------------------------------------------------------------------
  function ProfileBulkRichardson(zeta,ln_reference) result(ri)
    ! Description:
    ! Bulk Richardson number of the shifted log profile at stability zeta,
    ! Ri_b = zeta*(L-psi_h)/(L-psi_m)**2 with L = ln(1+z_ref/z0) and equal
    ! scalar and momentum roughness.
    real(r8),intent(in) :: zeta         ! reference height over Obukhov length [-]
    real(r8),intent(in) :: ln_reference ! L = ln(1+z_ref/z0) [-]
    real(r8) :: ri                      ! bulk Richardson number [-]
    character(len=*),parameter :: subname='ProfileBulkRichardson'
    call PrintInfo('beg '//subname)
    ri=zeta*(ln_reference-HeatStabilityFunction(zeta))/(ln_reference-MomentumStabilityFunction(zeta))**2
    call PrintInfo('end '//subname)
  end function ProfileBulkRichardson
!------------------------------------------------------------------------------------------
  function BulkRichardsonStability(ri,ln_reference) result(zeta)
    ! Description:
    ! Invert the bulk Richardson number on the shifted log profile for zeta at
    ! the reference height. Stable: closed form zeta = Ri*L/(1-5Ri) from the
    ! Businger-Dyer forms. Unstable: on the branch where L-psi_h > 0, Ri_b
    ! decreases monotonically from 0 to a minimum; zeta is found by bisection
    ! between 0 and that minimum, and a Ri below the reachable minimum saturates
    ! at the minimum (free-convection limit of the profile). Both searches stop
    ! at a bracket width of 1e-4*|zeta|, which keeps the wind ratio within ~1e-5.
    real(r8),intent(in) :: ri           ! bounded bulk Richardson number, >0 stable [-]
    real(r8),intent(in) :: ln_reference ! L = ln(1+z_ref/z0) [-]
    real(r8) :: zeta                    ! reference height over Obukhov length [-]
    real(r8) :: lower,upper,middle,left,right
    real(r8) :: bisect_upper            ! upper end of the root bracket kept during the minimum search [-]
    real(r8) :: rib_left,rib_right      ! profile bulk Ri at the golden-section points [-]
    real(r8),parameter :: golden=0.618033988749895_r8 ! golden-section ratio [-]
    real(r8),parameter :: zeta_tolerance=1.e-4_r8     ! relative bracket width at which zeta is accepted [-]
    integer :: it
    character(len=*),parameter :: subname='BulkRichardsonStability'
    call PrintInfo('beg '//subname)
    if(ri>=0._r8)then
      zeta=ri*ln_reference/(1._r8-5._r8*ri)
    else
      ! Bracket: expand downward while Ri_b keeps decreasing on the valid branch.
      upper=0._r8
      lower=-1.e-3_r8
      do it=1,60
        if(ProfileBulkRichardson(lower,ln_reference)<=ri)exit
        if(ln_reference-HeatStabilityFunction(2._r8*lower)<=0._r8 .or. &
          ProfileBulkRichardson(2._r8*lower,ln_reference)>=ProfileBulkRichardson(lower,ln_reference))exit
        upper=lower
        lower=2._r8*lower
      enddo
      zeta=lower
      if(ProfileBulkRichardson(lower,ln_reference)>ri)then
        ! Expansion stopped at a turn of Ri_b before reaching ri: the minimum lies
        ! in [2*lower,upper] (clipped to the valid branch). Locate it by
        ! golden-section search, reusing the surviving interior point each step.
        bisect_upper=upper
        left=lower
        lower=2._r8*lower
        do while(ln_reference-HeatStabilityFunction(lower)<=0._r8)
          lower=0.5_r8*(lower+left)
        enddo
        left =upper-golden*(upper-lower)
        right=lower+golden*(upper-lower)
        rib_left =ProfileBulkRichardson(left,ln_reference)
        rib_right=ProfileBulkRichardson(right,ln_reference)
        do it=1,80
          if(upper-lower<=zeta_tolerance*abs(lower))exit
          if(rib_left<rib_right)then
            upper=right
            right=left
            rib_right=rib_left
            left=upper-golden*(upper-lower)
            rib_left=ProfileBulkRichardson(left,ln_reference)
          else
            lower=left
            left=right
            rib_left=rib_right
            right=lower+golden*(upper-lower)
            rib_right=ProfileBulkRichardson(right,ln_reference)
          endif
        enddo
        zeta=0.5_r8*(lower+upper)
        ! Ri reachable below the turn: bisect between the minimum and the last
        ! point above ri; otherwise saturate at the minimum (free-convection limit).
        lower=zeta
        upper=bisect_upper
      endif
      if(ProfileBulkRichardson(zeta,ln_reference)<=ri)then
        ! Ri_b decreases monotonically on [lower,upper], Ri_b(lower)<=ri<Ri_b(upper).
        do it=1,64
          if(upper-lower<=zeta_tolerance*abs(lower))exit
          middle=0.5_r8*(lower+upper)
          if(ProfileBulkRichardson(middle,ln_reference)>ri)then
            upper=middle
          else
            lower=middle
          endif
        enddo
        zeta=0.5_r8*(lower+upper)
      endif
    endif
    call PrintInfo('end '//subname)
  end function BulkRichardsonStability
!------------------------------------------------------------------------------------------
  function StabilityWindRatio(height,reference_height,roughness,ri) result(ratio)
    ! Description:
    ! Ratio of stability-adjusted to neutral wind at height for a fixed wind at
    ! reference_height, on EcoSIM's shifted ground log profile ln(1+z/z0).
    ! zeta at the reference height is obtained by inverting the bulk Richardson
    ! number on the same profile (BulkRichardsonStability), consistent with the
    ! bulk Ri computed from the reference-height wind and temperature difference.
    real(r8),intent(in) :: height           ! wind height above soil [m]
    real(r8),intent(in) :: reference_height ! reference wind height [m]
    real(r8),intent(in) :: roughness        ! ground momentum roughness [m]
    real(r8),intent(in) :: ri               ! bounded bulk Richardson number, >0 stable [-]
    real(r8) :: ratio                       ! stability-adjusted/neutral wind [-]
    real(r8) :: zeta,ln_local,ln_reference
    character(len=*),parameter :: subname='StabilityWindRatio'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([height,reference_height,roughness,ri])).or.height<=0._r8 &
      .or.reference_height<=height.or.roughness<=0._r8.or.ri>=0.2_r8) &
      call endrun('Invalid stability wind-profile input')
    ln_local     = log(1._r8+height/roughness)
    ln_reference = log(1._r8+reference_height/roughness)
    zeta         = BulkRichardsonStability(ri,ln_reference)
    ratio=(ln_local-MomentumStabilityFunction(zeta*height/reference_height))/ln_local &
      *ln_reference/(ln_reference-MomentumStabilityFunction(zeta))
    call PrintInfo('end '//subname)
  end function StabilityWindRatio
!------------------------------------------------------------------------------------------
  function ChurchillChuCylinder(rayleigh,prandtl) result(nusselt)
    ! Description:
    ! Natural convection from a horizontal cylinder, Churchill and Chu (1975),
    ! Int. J. Heat Mass Transfer 18:1049-1053, valid 1e-5 <= Ra <= 1e12. Used
    ! for mass transfer with Sc in place of Pr and Ra = Gr*Sc.
    real(r8),intent(in) :: rayleigh ! Rayleigh number, nonnegative [-]
    real(r8),intent(in) :: prandtl  ! Prandtl or Schmidt number [-]
    real(r8) :: nusselt             ! Nusselt or Sherwood number [-]
    character(len=*),parameter :: subname='ChurchillChuCylinder'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([rayleigh,prandtl])).or.rayleigh<0._r8.or.prandtl<=0._r8) &
      call endrun('Invalid natural-convection input')
    nusselt=(0.6_r8+0.387_r8*rayleigh**(1._r8/6._r8) &
      /(1._r8+(0.559_r8/prandtl)**(9._r8/16._r8))**(8._r8/27._r8))**2
    call PrintInfo('end '//subname)
  end function ChurchillChuCylinder
!------------------------------------------------------------------------------------------
  function MixedConvectionFilm(this,input,ri,state) result(film)
    ! Description:
    ! Residue-element vapor film from the current state: the Aiken forced film
    ! at the stability-adjusted local wind, combined with element natural
    ! convection as Sh**3 = Sh_f**3 + Sh_n**3. Buoyancy uses the virtual
    ! temperature difference; without vapor inputs it is temperature only.
    ! state returns the forced Sherwood, Grashof and Schmidt numbers, from which
    ! MixedFilmRatio rebuilds the film of heat or another species.
    class(ScalarConsistentResistanceScheme),intent(in) :: this ! immutable closure [-]
    type(AirResistanceInput),intent(in) :: input ! state, geometry and film inputs
    real(r8),intent(in) :: ri ! bounded bulk Richardson number, >0 stable [-]
    type(AirFilmState),optional,intent(out) :: state ! mixed-convection state of the vapor film [-]
    real(r8) :: film ! vapor film resistance [h/m]
    type(AirResistanceInput) :: forced_input
    real(r8) :: temperature,nu,dv,schmidt,d,forced,sh_forced,sh_natural,sherwood
    real(r8) :: air_density,q_surface,q_air,virtual_difference,grashof
    character(len=*),parameter :: subname='MixedConvectionFilm'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([input%local_wind,input%element_dimension,input%litter_height])) &
      .or.input%local_wind<0._r8.or.input%element_dimension<=0._r8.or.input%litter_height<=0._r8) &
      call endrun('Invalid litter film inputs')
    temperature = 0.5_r8*(input%air_temperature+input%surface_temperature)
    nu          = AirKinematicViscosity(temperature,input%pressure)
    dv          = AirVaporDiffusivity(temperature,input%pressure)
    schmidt     = nu/dv
    d           = input%element_dimension
    forced_input=input
    if(.not.(input%canopy_exposed.and.input%canopy_height>input%displacement+max(1.e-6_r8,input%roughness))) &
      forced_input%local_wind=input%local_wind*StabilityWindRatio(input%litter_height, &
      max(input%reference_height,1.000001_r8*input%litter_height),max(1.e-6_r8,input%ground_roughness),ri)
    forced    = 3600._r8*this%EcoSIMAirResistanceScheme%litter_film(forced_input)
    sh_forced = d/(dv*forced)
    q_surface = 0._r8
    q_air     = 0._r8
    if(input%surface_vapor>=0._r8.and.input%air_vapor>=0._r8)then
      air_density = input%pressure/(dry_air_gas_constant*temperature)
      q_surface   = 1000._r8*input%surface_vapor/air_density
      q_air       = 1000._r8*input%air_vapor/air_density
    endif
    virtual_difference=input%surface_temperature*(1._r8+0.61_r8*q_surface) &
      -input%air_temperature*(1._r8+0.61_r8*q_air)
    grashof    = gravity*abs(virtual_difference)/temperature*d**3/nu**2
    sh_natural = ChurchillChuCylinder(grashof*schmidt,schmidt)
    sherwood   = (sh_forced**3+sh_natural**3)**(1._r8/3._r8)
    film       = d/(dv*sherwood)/3600._r8
    if(present(state))state=AirFilmState(forced_sherwood=sh_forced,grashof=grashof,schmidt=schmidt)
    call PrintInfo('end '//subname)
  end function MixedConvectionFilm
!------------------------------------------------------------------------------------------
  function MixedFilmRatio(state,diffusivity_ratio) result(ratio)
    ! Description:
    ! Film resistance of a scalar with diffusivity D_x relative to the vapor
    ! film in the same mixed-convection state: r_x/r_v = (D_v/D_x)*Sh_v/Sh_x,
    ! with Sh_f,x = Sh_f,v*(Sc_x/Sc_v)**(1/3) (laminar forced film), natural
    ! convection from Churchill-Chu at Ra_x = Gr*Sc_x and Sc_x, and
    ! Sh**3 = Sh_f**3 + Sh_n**3 for each scalar. Heat uses D_x = alpha
    ! (Sc_x = Pr). The forced limit recovers (D_v/D_x)**(2/3); the diffusive
    ! limit approaches D_v/D_x.
    type(AirFilmState),intent(in) :: state ! vapor-film forced Sherwood, Grashof and Schmidt numbers [-]
    real(r8),intent(in) :: diffusivity_ratio ! D_v/D_x [-]
    real(r8) :: ratio ! r_x/r_v film resistance ratio [-]
    real(r8) :: schmidt_x,sherwood_v,sherwood_x
    character(len=*),parameter :: subname='MixedFilmRatio'
    call PrintInfo('beg '//subname)
    if(.not.all(ieee_is_finite([state%forced_sherwood,state%grashof,state%schmidt,diffusivity_ratio])) &
      .or.state%forced_sherwood<=0._r8.or.state%grashof<0._r8.or.state%schmidt<=0._r8.or.diffusivity_ratio<=0._r8) &
      call endrun('Invalid mixed-convection film state')
    schmidt_x  = state%schmidt*diffusivity_ratio
    sherwood_v = (state%forced_sherwood**3+ChurchillChuCylinder(state%grashof*state%schmidt,state%schmidt)**3) &
      **(1._r8/3._r8)
    sherwood_x = ((state%forced_sherwood*diffusivity_ratio**(1._r8/3._r8))**3 &
      +ChurchillChuCylinder(state%grashof*schmidt_x,schmidt_x)**3)**(1._r8/3._r8)
    ratio      = diffusivity_ratio*sherwood_v/sherwood_x
    call PrintInfo('end '//subname)
  end function MixedFilmRatio
!------------------------------------------------------------------------------------------
  function HeatToVaporFilmRatio(temperature,pressure) result(ratio)
    ! Description:
    ! Laminar-film resistance ratio r_int,H/r_int,q = (D_v/alpha)**(2/3)
    ! = (Pr/Sc)**(2/3), from Nu ~ Pr**(1/3) and Sh ~ Sc**(1/3) at equal Re.
    real(r8),intent(in) :: temperature ! film temperature [K]
    real(r8),intent(in) :: pressure    ! air pressure [Pa]
    real(r8) :: ratio                  ! heat-to-vapor film resistance ratio [-]
    character(len=*),parameter :: subname='HeatToVaporFilmRatio'
    call PrintInfo('beg '//subname)
    ratio=(AirVaporDiffusivity(temperature,pressure)/AirThermalDiffusivity(temperature,pressure))**film_exponent
    call PrintInfo('end '//subname)
  end function HeatToVaporFilmRatio
!------------------------------------------------------------------------------------------
  function ConsistentExchange(this,input) result(paths)
    ! Description:
    ! Litter: split the local neutral vapor path into turbulent and neutral film
    ! parts, stability-correct the turbulent part only, replace the film by the
    ! current mixed-convection film when film inputs are supplied, apply
    ! iteration bounds and the minimum to the vapor total, and give heat the
    ! same turbulent part plus the heat film. Snow: stability-correct the
    ! inherited turbulent path, add the Andreas vapor sublayer, bound the vapor
    ! total, and give heat the same total plus the heat-vapor sublayer
    ! difference. On open snow the sublayer node is the reference height, so the
    ! sublayer corrects the whole surface-to-reference path: the local segment
    ! (floored at the minimum as inherited), the atmospheric segment and the
    ! signed sublayer form one complete path, bounded and floored once, so a
    ! negative smooth-flow sublayer is not clipped at the local segment. Beneath
    ! canopy the node lies below the canopy-air sink and the local path is
    ! floored. Where no near-snow log layer exists (buried canopy sink) the
    ! inherited path is kept. Other surfaces: inherited vapor law with heat
    ! equal to vapor. With correct_stability=.false. the accepted vapor anchor
    ! is preserved and litter/snow films keep their neutral values.
    class(ScalarConsistentResistanceScheme),intent(in) :: this ! immutable closure [-]
    type(AirResistanceInput),intent(in) :: input ! neutral total and interfacial film [h/m], state
    type(AirResistances) :: paths ! heat/vapor air-side paths [h/m]
    type(AirResistances) :: sublayer ! Andreas snow sublayers [h/m]
    type(AirResistances) :: atmosphere ! atmospheric segment of an open-snow path [h/m]
    type(AirResistanceInput) :: atmosphere_input ! reference-air segment request [-]
    type(AirFilmState) :: film_state ! mixed-convection state of the current litter film [-]
    real(r8) :: film,current,ri,film_temperature,height,wind
    logical :: valid
    character(len=*),parameter :: subname='ConsistentExchange'

    call PrintInfo('beg '//subname)
    if(input%surface==AirLitter)then
      if(.not.ieee_is_finite(input%interfacial).or.input%interfacial<0._r8) &
        call endrun('Invalid litter interfacial resistance')
      film=min(input%interfacial,input%neutral)
      if(this%turbulent_stability)then
        paths%vapor=input%neutral
        current=film
        if(input%correct_stability)then
          ri=RichardsonNumber(input%rib,input%air_temperature,input%surface_temperature)
          if(input%film_inputs)current=MixedConvectionFilm(this,input,ri,film_state)
          paths%vapor=(input%neutral-film)/(1._r8-10._r8*ri)+current
          if(input%bounded.and.input%previous_valid)paths%vapor=max(input%lower*input%previous, &
            min(input%upper*input%previous,paths%vapor))
          paths%vapor=max(input%minimum,paths%vapor)
        endif
        film=min(current,paths%vapor)
      else
        ! Attribution only: EcoSIM's multiplier on the whole path, film included.
        paths=this%EcoSIMAirResistanceScheme%exchange(input)
        if(input%neutral>0._r8)film=paths%vapor*film/input%neutral
      endif
      paths%vapor_film=film
      paths%film_state=film_state
      paths%heat=paths%vapor
      if(this%heat_film)then
        film_temperature=0.5_r8*(input%air_temperature+input%surface_temperature)
        if(film_state%schmidt>0._r8)then
          ! Heat film from its own mixed-convection Nusselt number (Sc -> Pr).
          paths%heat=paths%vapor+film*(MixedFilmRatio(film_state, &
            AirVaporDiffusivity(film_temperature,input%pressure) &
            /AirThermalDiffusivity(film_temperature,input%pressure))-1._r8)
        else
          ! Neutral Aiken (forced) film: laminar forced-convection conversion.
          paths%heat=paths%vapor+film*(HeatToVaporFilmRatio(film_temperature,input%pressure)-1._r8)
        endif
      endif
    elseif(input%surface==AirSnow.and.this%snow_roughness)then
      paths=this%EcoSIMAirResistanceScheme%exchange(input)
      paths%heat=paths%vapor
      if(input%correct_stability)then
        call AndreasSnowNode(this,input,height,wind,valid)
        if(valid)then
          sublayer=AndreasSnowSublayers(height,wind,input%air_temperature,input%pressure)
          ri=RichardsonNumber(input%rib,input%air_temperature,input%surface_temperature)
          paths%vapor=input%neutral/(1._r8-10._r8*ri)
          if(.not.input%canopy_exposed)then
            ! Same atmospheric segment as the column assembly adds (inherited law
            ! with default bounds against its neutral value, heat equal to vapor).
            atmosphere_input=AirResistanceInput(surface=AirAtmosphere,neutral=input%atmosphere_neutral, &
              previous=input%atmosphere_neutral,minimum=input%minimum,rib=input%rib, &
              air_temperature=input%reference_air_temperature,surface_temperature=input%surface_temperature)
            atmosphere=this%EcoSIMAirResistanceScheme%exchange(atmosphere_input)
            paths%vapor=max(input%minimum,paths%vapor)+atmosphere%vapor
            paths%includes_reference=.true.
          endif
          paths%vapor=paths%vapor+sublayer%vapor
          if(input%bounded.and.input%previous_valid)paths%vapor=max(input%lower*input%previous, &
            min(input%upper*input%previous,paths%vapor))
          paths%vapor=max(input%minimum,paths%vapor)
          paths%heat=paths%vapor+(sublayer%heat-sublayer%vapor)
        else
          paths%legacy_fallback=.true.
        endif
      endif
    else
      paths=this%EcoSIMAirResistanceScheme%exchange(input)
      if(this%canopy_shared.or.input%surface/=AirCanopy)paths%heat=paths%vapor
    endif
    call PrintInfo('end '//subname)
  end function ConsistentExchange
!------------------------------------------------------------------------------------------
  function ConsistentGas(this,surface,vapor,neutral,film,pore_ratio,is_co2,film_state) result(resistance)
    ! Description:
    ! Species air-side paths: turbulent part shared with vapor. A litter film
    ! with a mixed-convection state is rebuilt for each species (CO2 included)
    ! from its own Sherwood number at D_x = D_v/pore_ratio; otherwise the film
    ! is scaled by the inherited molecular law. The bulk canopy path has no
    ! identified film, so CO2 shares the vapor path there (no bulk 1.34 factor).
    class(ScalarConsistentResistanceScheme),intent(in) :: this ! immutable closure [-]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: vapor,neutral,film ! air-side vapor path, neutral local total, current film [h/m]
    real(r8),intent(in) :: pore_ratio ! D_H2O/D_species [-]
    logical,intent(in) :: is_co2 ! species is CO2 [-]
    type(AirFilmState),optional,intent(in) :: film_state ! mixed-convection state of the litter film [-]
    real(r8) :: resistance ! species air-side path [h/m]
    logical :: mixed_film
    character(len=*),parameter :: subname='ConsistentGas'
    call PrintInfo('beg '//subname)
    mixed_film=.false.
    if(present(film_state))mixed_film=surface==AirLitter.and.film_state%schmidt>0._r8
    if(surface==AirCanopy.and.this%canopy_shared)then
      resistance=vapor
    elseif(mixed_film)then
      resistance=(vapor-film)+film*MixedFilmRatio(film_state,pore_ratio)
    else
      resistance=this%EcoSIMAirResistanceScheme%gas(surface,vapor,neutral,film,pore_ratio,is_co2)
    endif
    call PrintInfo('end '//subname)
  end function ConsistentGas
!------------------------------------------------------------------------------------------
  function ConsistentCurrentFilm(this,vapor,neutral,film,accepted) result(resistance)
    ! Description:
    ! The film is rebuilt by the litter solver in this family, so the current
    ! film is the one it reported, bounded by the accepted local vapor path.
    class(ScalarConsistentResistanceScheme),intent(in) :: this ! immutable closure [-]
    real(r8),intent(in) :: vapor   ! accepted local litter vapor path [h/m]
    real(r8),intent(in) :: neutral ! neutral local litter path including film [h/m]
    real(r8),intent(in) :: film    ! neutral Aiken vapor film [h/m]
    real(r8),intent(in) :: accepted ! film reported by the litter solver [h/m]
    real(r8) :: resistance         ! film contained in the accepted vapor path [h/m]
    character(len=*),parameter :: subname='ConsistentCurrentFilm'
    call PrintInfo('beg '//subname)
    if(this%turbulent_stability)then
      resistance=min(accepted,vapor)
    else
      resistance=this%EcoSIMAirResistanceScheme%current_film(vapor,neutral,film,accepted)
    endif
    call PrintInfo('end '//subname)
  end function ConsistentCurrentFilm
end module ScalarConsistentResistanceMod
