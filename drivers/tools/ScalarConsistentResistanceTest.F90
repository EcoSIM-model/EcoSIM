program ScalarConsistentResistanceTest
  ! Description:
  ! Reference and invariant checks for the scalar-consistent air-resistance
  ! family: molecular properties against tabulated values, a shared turbulent
  ! segment, stability on the turbulent segment only, heat/vapor differing only
  ! by the film rule, equal paths where no film exists, the Andreas snow
  ! sublayer, species gas paths, selection, restart identity, and the
  ! unchanged default film share.
  use data_kind_mod,only: r8=>DAT_KIND_R8
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
  use AirResistanceSchemeMod
  use ScalarConsistentResistanceMod
  use AndreasSnowResistanceMod,only: AndreasSnowSublayers,AndreasNeutralSnowPaths,AndreasSnowZ0M
  use AirResistanceSelectionMod,only: SelectAirResistanceScheme
  use EcoSIMCtrlMod,only: lverb
  use DebugToolMod,only: PrintInfo
  use RestartMod,only: restartnc_air_resistance_scheme
  use ncdio_pio,only: file_desc_t,ncd_pio_createfile,ncd_pio_openfile,ncd_pio_closefile,ncd_enddef
  use netcdf,only: nf90_nowrite
  implicit none
  type(EcoSIMAirResistanceScheme) :: original
  type(ScalarConsistentResistanceScheme) :: variant
  character(len=128) :: signatures(5)
  character(len=40),parameter :: variants(5)=[character(len=40) :: 'scalar_consistent', &
    'scalar_consistent_stability','scalar_consistent_heat_film','scalar_consistent_canopy', &
    'scalar_consistent_snow']
  type(AirResistanceInput) :: input
  type(AirResistances) :: paths,legacy_paths,sublayer,complete
  type(file_desc_t) :: checkpoint
  real(r8) :: film,neutral,ratio,ri,expected,tfilm,aiken,mixed,calm_stable,calm_unstable,momentum,atmosphere_ri
  type(AirFilmState) :: film_state ! mixed-convection state of the litter film [-]
  integer :: surface,it
  character(len=32) :: mode
  character(len=128) :: filename

  lverb=.false.
  call get_command_argument(1,mode)

  ! Default family: film share keeps the neutral proportion exactly.
  call ResetAirResistanceScheme()
  call check('default current film share',CurrentLitterFilm(.05_r8,.025_r8,.02_r8,.02_r8),.05_r8*.02_r8/.025_r8,0._r8)

  ! All attribution switches off: the family reproduces EcoSIM exactly.
  call ResetAirResistanceScheme()
  variant=ScalarConsistentResistanceScheme(turbulent_stability=.false.,heat_film=.false.,canopy_shared=.false., &
    snow_roughness=.false.)
  call SetAirResistanceScheme(variant)
  input=AirResistanceInput(neutral=.03_r8,interfacial=.02_r8,previous=.05_r8,minimum=.00139_r8,rib=.01_r8, &
    air_temperature=280._r8,surface_temperature=272._r8)
  do surface=AirAtmosphere,AirCanopy
    input%surface=surface
    paths=EvaluateAirResistance(input)
    legacy_paths=original%exchange(input)
    call check('switches off: vapor equals EcoSIM',paths%vapor,legacy_paths%vapor,0._r8)
    call check('switches off: heat equals EcoSIM',paths%heat,legacy_paths%heat,0._r8)
  enddo
  call check('switches off: film share equals EcoSIM',CurrentLitterFilm(.05_r8,.025_r8,.02_r8,.02_r8), &
    .05_r8*.02_r8/.025_r8,0._r8)
  call check('switches off: canopy CO2 equals EcoSIM',GasAirResistance(AirCanopy,.04_r8,.03_r8,0._r8,1.7_r8,.true.), &
    original%gas(AirCanopy,.04_r8,.03_r8,0._r8,1.7_r8,.true.),0._r8)
  ! Each attribution variant carries its own checkpoint identity.
  do it=1,5
    call ResetAirResistanceScheme()
    call SelectAirResistanceScheme(trim(variants(it)))
    signatures(it)=GetAirResistanceSignature()
    if(any(signatures(1:it-1)==signatures(it)).or.signatures(it)==DefaultAirResistanceSignature) &
      error stop 'attribution variants share a signature'
  enddo
  ! Variants without the snow sublayer keep their v2 checkpoint identities.
  if(signatures(2)/='ecosim_scalar_consistent_v2_ablation_stab_film_canopy=TFF_bulkri_natfilm')error stop 'stability variant identity changed'
  if(signatures(4)/='ecosim_scalar_consistent_v2_ablation_stab_film_canopy=FFT')error stop 'canopy variant identity changed'

  call ResetAirResistanceScheme()
  call SelectAirResistanceScheme('scalar_consistent')
  if(GetAirResistanceSignature()/=ScalarConsistentSignature)error stop 'scalar_consistent not selected'

  ! Molecular properties against independent tabulated values.
  ! Massman (1998): D_v = 2.178e-5 m2/s at 273.15 K, 101.325 kPa.
  call check('D_v reference state',AirVaporDiffusivity(273.15_r8,101325._r8),2.178e-5_r8,1.e-12_r8)
  ! Monteith and Unsworth (2013), Appendix A: alpha 18.9, 21.5 and 24.3 x1e-6 m2/s at 0, 20, 40 C.
  call check('alpha 0 C',AirThermalDiffusivity(273.15_r8,101325._r8),18.9e-6_r8,0.01_r8*18.9e-6_r8)
  call check('alpha 20 C',AirThermalDiffusivity(293.15_r8,101325._r8),21.5e-6_r8,0.01_r8*21.5e-6_r8)
  call check('alpha 40 C',AirThermalDiffusivity(313.15_r8,101325._r8),24.3e-6_r8,0.01_r8*24.3e-6_r8)
  ! Monteith and Unsworth tabulate D_v 24.2e-6 at 20 C; Massman agrees within 3%.
  call check('D_v 20 C',AirVaporDiffusivity(293.15_r8,101325._r8),24.2e-6_r8,0.03_r8*24.2e-6_r8)
  call check('alpha inverse pressure',AirThermalDiffusivity(293.15_r8,50662.5_r8), &
    2._r8*AirThermalDiffusivity(293.15_r8,101325._r8),1.e-18_r8)
  ! Film ratio: (Pr/Sc)**(2/3) with Pr=0.71, Sc=0.61 is 1.106; accept 1.08-1.12.
  ratio=HeatToVaporFilmRatio(288.15_r8,101325._r8)
  if(ratio<1.08_r8.or.ratio>1.12_r8)then
    write(*,*)'film ratio',ratio
    error stop 'heat/vapor film ratio outside the Pr/Sc range'
  endif
  call check('film ratio is pressure independent',HeatToVaporFilmRatio(288.15_r8,70000._r8),ratio,1.e-14_r8)

  ! Litter: shared turbulent segment, stability on turbulence only.
  film=.02_r8
  neutral=.03_r8
  input=AirResistanceInput(surface=AirLitter,neutral=neutral,interfacial=film,minimum=.00139_r8, &
    rib=.01_r8,air_temperature=280._r8,bounded=.false.)
  do it=1,7
    input%surface_temperature=250._r8+10._r8*it
    ri=max(-.3_r8,min(.075_r8,input%rib*(input%air_temperature-input%surface_temperature)))
    paths=EvaluateAirResistance(input)
    expected=max(.00139_r8,(neutral-film)/(1._r8-10._r8*ri)+film)
    call check('litter vapor: stability on turbulent part only',paths%vapor,expected,1.e-15_r8)
    tfilm=0.5_r8*(input%air_temperature+input%surface_temperature)
    call check('litter heat minus vapor is the film difference',paths%heat-paths%vapor, &
      film*(HeatToVaporFilmRatio(tfilm,input%pressure)-1._r8),1.e-15_r8)
  enddo
  ! Iteration bounds act on the vapor total; heat keeps the same turbulent part.
  input%bounded=.true.
  input%previous=.01_r8
  input%surface_temperature=290._r8
  paths=EvaluateAirResistance(input)
  call check('bounded litter vapor',paths%vapor,1.2_r8*.01_r8,1.e-15_r8)
  ! The film contained in the bounded path cannot exceed that path.
  call check('bounded litter film is capped by the vapor path',paths%vapor_film,min(film,paths%vapor),0._r8)
  call check('bounded litter heat keeps the film difference',paths%heat-paths%vapor, &
    min(film,paths%vapor)*(HeatToVaporFilmRatio(285._r8,input%pressure)-1._r8),1.e-15_r8)
  ! No film: heat equals vapor (alpha = D_v limit of the rule).
  input%interfacial=0._r8
  input%bounded=.false.
  paths=EvaluateAirResistance(input)
  call check('litter without film has equal paths',paths%heat,paths%vapor,0._r8)
  ! Accepted vapor anchor is preserved in reconstruction.
  input%interfacial=film
  input%correct_stability=.false.
  paths=EvaluateAirResistance(input)
  call check('reconstruction preserves vapor anchor',paths%vapor,neutral,0._r8)

  ! Surfaces without an identified film: vapor inherited, heat equal to vapor.
  input=AirResistanceInput(neutral=.01_r8,previous=.02_r8,minimum=.00139_r8,rib=.01_r8, &
    air_temperature=280._r8,surface_temperature=270._r8)
  do surface=AirAtmosphere,AirCanopy
    if(surface==AirLitter.or.surface==AirSnow)cycle
    input%surface=surface
    paths=EvaluateAirResistance(input)
    legacy_paths=original%exchange(input)
    call check('inherited vapor law',paths%vapor,legacy_paths%vapor,0._r8)
    call check('equal heat and vapor without a film',paths%heat,paths%vapor,0._r8)
  enddo
  call check('canopy accepted heat equals vapor',AcceptedAirHeatResistance(.03_r8,AirCanopy),.03_r8,0._r8)

  ! Open snow: complete reference-air path = inherited local turbulent segment
  ! (stability on it only, floored) + atmospheric segment + Andreas sublayer.
  input=AirResistanceInput(surface=AirSnow,neutral=.01_r8,minimum=.00139_r8,rib=.01_r8, &
    air_temperature=270._r8,wind=3._r8*3600._r8,reference_height=10._r8,snow_depth=.2_r8,bounded=.false., &
    atmosphere_neutral=.02_r8,reference_air_temperature=268._r8)
  sublayer=AndreasSnowSublayers(9.8_r8,3._r8,270._r8,input%pressure)
  ! The sublayer is the Andreas complete path minus its momentum log path.
  complete=AndreasNeutralSnowPaths(9.8_r8,3._r8,270._r8,input%pressure)
  momentum=log(9.8_r8/AndreasSnowZ0M)**2/(0.16_r8*3._r8)/3600._r8
  call check('snow vapor sublayer is the Andreas scalar excess',sublayer%vapor,complete%vapor-momentum,1.e-14_r8)
  call check('snow heat sublayer is the Andreas scalar excess',sublayer%heat,complete%heat-momentum,1.e-14_r8)
  if(.not.(sublayer%vapor>0._r8.and.sublayer%heat>sublayer%vapor))error stop 'rough-flow snow sublayer ordering'
  do it=1,5
    input%surface_temperature=255._r8+5._r8*it
    ri=max(-.3_r8,min(.075_r8,input%rib*(input%air_temperature-input%surface_temperature)))
    atmosphere_ri=max(-.3_r8,min(.075_r8,input%rib*(268._r8-input%surface_temperature)))
    paths=EvaluateAirResistance(input)
    call check('open snow vapor: complete path, stability on turbulent parts only',paths%vapor, &
      max(.00139_r8,.01_r8/(1._r8-10._r8*ri))+max(.00139_r8,.8_r8*.02_r8,min(1.2_r8*.02_r8, &
      .02_r8/(1._r8-10._r8*atmosphere_ri)))+sublayer%vapor,1.e-15_r8)
    if(.not.paths%includes_reference)error stop 'open snow path not marked complete'
    call check('snow heat minus vapor is the sublayer difference',paths%heat-paths%vapor, &
      sublayer%heat-sublayer%vapor,1.e-15_r8)
  enddo
  ! Smooth flow (calm): scalar roughness exceeds z0m, the vapor sublayer is
  ! negative, heat still exceeds vapor and the path stays positive.
  sublayer=AndreasSnowSublayers(9.8_r8,.05_r8,270._r8,input%pressure)
  if(.not.(sublayer%vapor<0._r8.and.sublayer%heat>sublayer%vapor))error stop 'smooth-flow snow sublayer ordering'
  input%wind=.05_r8*3600._r8
  paths=EvaluateAirResistance(input)
  if(.not.(paths%vapor>=.00139_r8.and.paths%heat>paths%vapor))error stop 'smooth-flow snow paths'
  ! Calm, neutral air with a small local segment, and local+atmospheric neutral
  ! paths summing to the Andreas momentum log path: local plus the negative
  ! sublayer falls far below the minimum, yet the complete path must equal the
  ! Andreas complete vapor path, unclipped.
  momentum=log(9.8_r8/AndreasSnowZ0M)**2/(0.16_r8*.05_r8)/3600._r8
  complete=AndreasNeutralSnowPaths(9.8_r8,.05_r8,270._r8,input%pressure)
  input%rib=0._r8
  input%neutral=.002_r8
  input%atmosphere_neutral=momentum-.002_r8
  if(.not.(.002_r8+sublayer%vapor<.00139_r8))error stop 'calm snow case does not exercise the floor'
  paths=EvaluateAirResistance(input)
  call check('calm open snow keeps the negative sublayer',paths%vapor,complete%vapor,1.e-12_r8)
  input%rib=.01_r8
  input%neutral=.01_r8
  input%atmosphere_neutral=.02_r8
  ! Iteration bounds act on the vapor total only with a valid previous value.
  input%wind=3._r8*3600._r8
  input%bounded=.true.
  input%previous=.005_r8
  paths=EvaluateAirResistance(input)
  call check('bounded snow vapor',paths%vapor,1.2_r8*.005_r8,1.e-15_r8)
  input%previous_valid=.false.
  paths=EvaluateAirResistance(input)
  if(paths%vapor==1.2_r8*.005_r8)error stop 'snow bounds applied to an invalid previous value'
  ! Buried canopy sink: no near-snow log layer, inherited path with equal heat.
  input=AirResistanceInput(surface=AirSnow,neutral=.01_r8,previous=.02_r8,minimum=.00139_r8,rib=.01_r8, &
    air_temperature=270._r8,surface_temperature=265._r8,wind=3._r8*3600._r8,reference_height=10._r8, &
    snow_depth=.5_r8,canopy_exposed=.true.,canopy_height=.6_r8,displacement=.45_r8,roughness=.06_r8)
  paths=EvaluateAirResistance(input)
  legacy_paths=original%exchange(input)
  call check('buried snow keeps inherited vapor',paths%vapor,legacy_paths%vapor,0._r8)
  call check('buried snow has equal paths',paths%heat,paths%vapor,0._r8)
  if(.not.paths%legacy_fallback)error stop 'buried snow fallback not reported'
  if(paths%includes_reference)error stop 'buried snow path marked complete'
  ! Accepted vapor anchor is preserved in reconstruction.
  input%canopy_exposed=.false.
  input%correct_stability=.false.
  paths=EvaluateAirResistance(input)
  call check('snow reconstruction preserves vapor anchor',paths%vapor,.01_r8,0._r8)

  ! Species paths: canopy CO2 shares the bulk path; litter scales only the film.
  call check('canopy CO2 shares bulk path',GasAirResistance(AirCanopy,.04_r8,.03_r8,0._r8,1.7_r8,.true.), &
    .04_r8,0._r8)
  call check('litter CO2 scales the film only',GasAirResistance(AirLitter,.04_r8,.02_r8,.005_r8,1.7_r8,.true.), &
    (.04_r8-.005_r8)+.005_r8*1.34_r8,1.e-15_r8)
  call check('current film is the solver-reported film',CurrentLitterFilm(.05_r8,.025_r8,.02_r8,.015_r8),.015_r8,0._r8)
  call check('current film bounded by vapor',CurrentLitterFilm(.01_r8,.025_r8,.02_r8,.02_r8),.01_r8,0._r8)

  ! Stability-adjusted near-litter wind on the shifted ground log profile.
  ! References from an independent evaluation of Businger-Dyer/Paulson forms.
  call check('neutral wind ratio',StabilityWindRatio(.02_r8,2._r8,.02_r8,0._r8),1._r8,1.e-15_r8)
  ! zeta from the bulk Ri on the same profile (independent scipy brentq/bounded solution).
  call check('stable wind ratio',StabilityWindRatio(.02_r8,2._r8,.02_r8,.075_r8),0.6499682930603192_r8,1.e-12_r8)
  call check('unstable wind ratio',StabilityWindRatio(.02_r8,2._r8,.02_r8,-.3_r8),1.2792242341334137_r8,1.e-4_r8)
  call check('rough stable wind ratio',StabilityWindRatio(.02_r8,2._r8,.5_r8,.075_r8),0.7788827748501289_r8,1.e-12_r8)
  ! Unstable zeta is accepted at a bracket width of 1e-4*|zeta|: unstable checks use 1e-4.
  call check('saturated unstable wind ratio',StabilityWindRatio(.02_r8,2._r8,.5_r8,-.3_r8),1.0519001660664671_r8,1.e-4_r8)
  ! Ri reachable only beyond the turn where bracket doubling stops (min Ri_b=-0.2454 at zeta=-0.735).
  call check('rough reachable unstable wind ratio',StabilityWindRatio(.02_r8,2._r8,.3_r8,-.22_r8), &
    1.1346274769751927_r8,1.e-4_r8)
  call check('stable bulk Ri round trip',ProfileBulkRichardson(BulkRichardsonStability(.075_r8,log(101._r8)),log(101._r8)), &
    .075_r8,1.e-14_r8)
  call check('unstable bulk Ri round trip',ProfileBulkRichardson(BulkRichardsonStability(-.3_r8,log(101._r8)),log(101._r8)), &
    -.3_r8,1.e-4_r8)
  ! Churchill-Chu: diffusive limit 0.36; within 10% of Morgan (1975), Nu=0.48 Ra**0.25, 1e4-1e7.
  call check('Churchill-Chu diffusive limit',ChurchillChuCylinder(0._r8,.71_r8),.36_r8,1.e-15_r8)
  call check('Churchill-Chu vs Morgan 1e4',ChurchillChuCylinder(1.e4_r8,.71_r8),4.8_r8,.48_r8)
  call check('Churchill-Chu vs Morgan 1e6',ChurchillChuCylinder(1.e6_r8,.71_r8),15.18_r8,1.52_r8)
  call check('kinematic viscosity 20 C',AirKinematicViscosity(293.15_r8,101325._r8),15.1e-6_r8,0.01_r8*15.1e-6_r8)

  ! Mixed-convection film: forced limit recovers Aiken; calm buoyancy only thins it.
  input=AirResistanceInput(surface=AirLitter,element_dimension=.005_r8,local_wind=5._r8,litter_height=.02_r8, &
    reference_height=2._r8,ground_roughness=.02_r8,air_temperature=290._r8,surface_temperature=290._r8)
  aiken=307._r8*sqrt(.005_r8/5._r8)/3600._r8
  call check('forced limit recovers Aiken',MixedConvectionFilm(variant,input,0._r8),aiken,1.e-3_r8*aiken)
  input%local_wind=0._r8
  input%surface_temperature=300._r8
  calm_unstable=MixedConvectionFilm(variant,input,0._r8)
  input%surface_temperature=280._r8
  calm_stable=MixedConvectionFilm(variant,input,0._r8)
  aiken=307._r8*sqrt(.005_r8/.01_r8)/3600._r8
  if(calm_unstable>=aiken.or.calm_stable>=aiken)error stop 'natural convection did not thin the calm film'
  ! Exposed canopy keeps the neutral attenuated wind: Richardson number has no effect on forced part.
  input%surface_temperature=290._r8
  input%local_wind=.5_r8
  input%canopy_exposed=.true.;input%canopy_height=1._r8;input%displacement=.6_r8;input%roughness=.1_r8
  call check('canopy keeps neutral local wind',MixedConvectionFilm(variant,input,.075_r8), &
    MixedConvectionFilm(variant,input,0._r8),0._r8)
  input%canopy_exposed=.false.
  if(MixedConvectionFilm(variant,input,.075_r8)<=MixedConvectionFilm(variant,input,0._r8)) &
    error stop 'stable profile did not thicken the open-ground film'
  ! Exchange with film inputs: turbulent part corrected, film replaced by the current film.
  input=AirResistanceInput(surface=AirLitter,neutral=.03_r8,interfacial=.02_r8,minimum=.00139_r8,rib=.01_r8, &
    air_temperature=280._r8,surface_temperature=290._r8,bounded=.false.,film_inputs=.true.,local_wind=.3_r8, &
    element_dimension=.005_r8,litter_height=.02_r8,reference_height=2._r8,ground_roughness=.02_r8, &
    surface_vapor=1.e-5_r8,air_vapor=5.e-6_r8)
  ri=max(-.3_r8,min(.075_r8,input%rib*(input%air_temperature-input%surface_temperature)))
  paths=EvaluateAirResistance(input)
  mixed=MixedConvectionFilm(variant,input,ri)
  call check('exchange uses current film',paths%vapor,(.03_r8-.02_r8)/(1._r8-10._r8*ri)+mixed,1.e-15_r8)
  call check('exchange reports current film',paths%vapor_film,mixed,0._r8)
  mixed=MixedConvectionFilm(variant,input,ri,film_state)
  call check('exchange reports the film state',paths%film_state%grashof,film_state%grashof,0._r8)
  call check('heat film from its own mixed-convection number',paths%heat-paths%vapor, &
    mixed*(MixedFilmRatio(film_state,AirVaporDiffusivity(285._r8,input%pressure) &
    /AirThermalDiffusivity(285._r8,input%pressure))-1._r8),1.e-15_r8)
  if(.not.(film_state%grashof>0._r8))error stop 'mixed film state not reported'

  ! Per-scalar mixed films (independent evaluation of Churchill-Chu with
  ! Sh_f,x = Sh_f,v*(Sc_x/Sc_v)**(1/3)); limits (D_v/D_x)**(2/3) and D_v/D_x.
  film_state=AirFilmState(forced_sherwood=.6_r8,grashof=50._r8,schmidt=.6_r8)
  call check('mixed heat film ratio',MixedFilmRatio(film_state,2.178_r8/1.89_r8),1.1125766941509494_r8,1.e-13_r8)
  call check('mixed CO2 film ratio',MixedFilmRatio(film_state,7.70_r8/4.68_r8),1.4532545884596026_r8,1.e-13_r8)
  call check('forced film ratio limit',MixedFilmRatio(AirFilmState(forced_sherwood=1.e4_r8,schmidt=.6_r8), &
    7.70_r8/4.68_r8),(7.70_r8/4.68_r8)**(2._r8/3._r8),1.e-10_r8)
  call check('diffusive film ratio limit',MixedFilmRatio(AirFilmState(forced_sherwood=1.e-8_r8,schmidt=.6_r8), &
    7.70_r8/4.68_r8),7.70_r8/4.68_r8,1.e-12_r8)
  call check('litter CO2 rebuilds the mixed film',GasAirResistance(AirLitter,.04_r8,.02_r8,.005_r8, &
    7.70_r8/4.68_r8,.true.,film_state),(.04_r8-.005_r8)+.005_r8*1.4532545884596026_r8,1.e-15_r8)
  call check('litter gas without film state keeps inherited law',GasAirResistance(AirLitter,.04_r8,.02_r8, &
    .005_r8,1.7_r8,.true.,AirFilmState()),(.04_r8-.005_r8)+.005_r8*1.34_r8,1.e-15_r8)

  if(mode=='bad_film')then
    input=AirResistanceInput(surface=AirLitter,neutral=.03_r8,interfacial=-.01_r8)
    paths=EvaluateAirResistance(input)
    error stop 'negative film accepted'
  endif

  filename='scalar-consistent-'//trim(mode)//'.nc'
  call ncd_pio_createfile(checkpoint,trim(filename))
  call restartnc_air_resistance_scheme(checkpoint,'define')
  call ncd_enddef(checkpoint)
  call ncd_pio_closefile(checkpoint)
  if(mode=='mismatch')call ResetAirResistanceScheme()
  call ncd_pio_openfile(checkpoint,trim(filename),nf90_nowrite)
  call restartnc_air_resistance_scheme(checkpoint,'read')
  call ncd_pio_closefile(checkpoint)
  if(mode/='matching')error stop 'negative test did not stop'
  write(*,*)'ScalarConsistentResistanceTest passed'
contains
!------------------------------------------------------------------------------------------
  subroutine check(label,actual,expected,tolerance)
    ! Description:
    ! Compare against a reference with an absolute tolerance in matching units.
    character(len=*),intent(in) :: label ! assertion name [-]
    real(r8),intent(in) :: actual,expected ! value and reference in matching units
    real(r8),intent(in) :: tolerance ! absolute tolerance in the same units
    character(len=*),parameter :: subname='check'
    call PrintInfo('beg '//subname)
    if(.not.ieee_is_finite(actual).or.abs(actual-expected)>tolerance)then
      write(*,*)trim(label),actual,expected
      error stop 'scalar consistent resistance test failed'
    endif
    call PrintInfo('end '//subname)
  end subroutine check
end program ScalarConsistentResistanceTest
