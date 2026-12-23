module AlternateAirResistanceTestMod
  ! Description:
  ! Synthetic closure with independently altered scalar paths; NOT a Mars model.
  use AirResistanceSchemeMod
  use data_kind_mod,only: r8=>DAT_KIND_R8
  use DebugToolMod,only: PrintInfo
  implicit none
  private
  character(len=*),private,parameter :: mod_filename = &
  __FILE__
  public :: AlternateScheme
  type,extends(EcoSIMAirResistanceScheme) :: AlternateScheme
    real(r8) :: scale=2._r8 ! synthetic configuration parameter [-]
  contains
    procedure :: signature=>AlternateSignature
    procedure :: exchange=>AlternateExchange
    procedure :: neutral=>AlternateNeutral
    procedure :: litter_wind=>AlternateWind
    procedure :: litter_film=>AlternateFilm
    procedure :: gas=>AlternateGas
    procedure :: material=>AlternateMaterial
  end type AlternateScheme
contains
!------------------------------------------------------------------------------------------
  function AlternateSignature(this) result(signature)
    ! Description:
    ! Include synthetic configuration in the checkpoint identity.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    character(len=128) :: signature ! equation/configuration identity [-]
    character(len=*),parameter :: subname='AlternateSignature'
    call PrintInfo('beg '//subname)
    write(signature,'(A,F6.2)')'synthetic_test_v1_scale=',this%scale
    call PrintInfo('end '//subname)
  end function AlternateSignature
!------------------------------------------------------------------------------------------
  function AlternateExchange(this,input) result(resistances)
    ! Description:
    ! Separate H/q and honor accepted-vapor reconstruction without new stability.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    type(AirResistanceInput),intent(in) :: input ! native closure arguments
    type(AirResistances) :: resistances ! synthetic H/q paths [h/m]
    character(len=*),parameter :: subname='AlternateExchange'
    call PrintInfo('beg '//subname)
    resistances%vapor=input%neutral
    if(input%correct_stability)resistances%vapor=this%scale*input%neutral
    resistances%heat=3._r8*resistances%vapor
    call PrintInfo('end '//subname)
  end function AlternateExchange
!------------------------------------------------------------------------------------------
  function AlternateNeutral(this,input) result(resistance)
    ! Description:
    ! Replace the neutral log law with a recognizable test value.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    type(AirResistanceInput),intent(in) :: input ! native closure arguments
    real(r8) :: resistance ! synthetic neutral path [h/m]
    character(len=*),parameter :: subname='AlternateNeutral'
    call PrintInfo('beg '//subname)
    resistance=this%scale*input%minimum
    call PrintInfo('end '//subname)
  end function AlternateNeutral
!------------------------------------------------------------------------------------------
  function AlternateWind(this,input) result(resistance)
    ! Description:
    ! Replace the litter wind profile with a recognizable test value.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    type(AirResistanceInput),intent(in) :: input ! native closure arguments
    real(r8) :: resistance ! synthetic local wind [m/s]
    character(len=*),parameter :: subname='AlternateWind'
    call PrintInfo('beg '//subname)
    resistance=this%scale
    call PrintInfo('end '//subname)
  end function AlternateWind
!------------------------------------------------------------------------------------------
  function AlternateFilm(this,input) result(resistance)
    ! Description:
    ! Replace the litter film with a recognizable test value.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    type(AirResistanceInput),intent(in) :: input ! native closure arguments
    real(r8) :: resistance ! synthetic film [h/m]
    character(len=*),parameter :: subname='AlternateFilm'
    call PrintInfo('beg '//subname)
    resistance=this%scale*input%element_dimension
    call PrintInfo('end '//subname)
  end function AlternateFilm
!------------------------------------------------------------------------------------------
  function AlternateGas(this,surface,vapor,neutral,film,pore_ratio,is_co2,film_state) result(resistance)
    ! Description:
    ! Replace species conversion independently of heat/vapor conversion.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: vapor,neutral,film ! vapor/local neutral/film paths [h/m]
    real(r8),intent(in) :: pore_ratio ! molecular diffusivity ratio [-]
    logical,intent(in) :: is_co2 ! species is CO2 [-]
    type(AirFilmState),optional,intent(in) :: film_state ! not used by the synthetic law [-]
    real(r8) :: resistance ! synthetic species path [h/m]
    character(len=*),parameter :: subname='AlternateGas'
    call PrintInfo('beg '//subname)
    resistance=this%scale*vapor
    call PrintInfo('end '//subname)
  end function AlternateGas
!------------------------------------------------------------------------------------------
  function AlternateMaterial(this,surface,native) result(resistance)
    ! Description:
    ! Demonstrate a separate zero snow-availability term without altering heat.
    class(AlternateScheme),intent(in) :: this ! closure configuration [-]
    integer,intent(in) :: surface ! Air* category [-]
    real(r8),intent(in) :: native ! native material resistance [h/m]
    real(r8) :: resistance ! selected material resistance [h/m]
    character(len=*),parameter :: subname='AlternateMaterial'
    call PrintInfo('beg '//subname)
    resistance=native
    if(surface==AirSnow)resistance=0._r8
    call PrintInfo('end '//subname)
  end function AlternateMaterial
end module AlternateAirResistanceTestMod

program AirResistanceSchemeTest
  ! Description:
  ! Check legacy equations across stability limits, polymorphic dispatch/copy,
  ! ground endpoint assembly, independent H/q feedback and checkpoint identity.
  use AlternateAirResistanceTestMod,only: AlternateScheme
  use AirResistanceSchemeMod
  use data_kind_mod,only: r8=>DAT_KIND_R8
  use DebugToolMod,only: PrintInfo
  use EcoSIMCtrlMod,only: lverb
  use SurfaceAirExchangeMod,only: LocalSurfaceExchange,SurfaceExchangePaths,AtmosphereHeatResistance
  use LandSurfDataType,only: canopy_exposed_col,RIB_col,TKQ_col,RawIsoTAtm2CanopySinkZ_col,RawTAtm2CanopySinkZ_col
  use ClimForcDataType,only: TairK_col
  use RestartMod,only: restartnc_air_resistance_scheme
  use ncdio_pio,only: file_desc_t,ncd_pio_createfile,ncd_pio_openfile,ncd_pio_closefile,ncd_enddef,ncd_putatt,check_ret
  use netcdf,only: nf90_global,nf90_nowrite
  implicit none
  type(AirResistanceInput) :: input
  type(AirResistances) :: paths,full
  type(AlternateScheme) :: alternate
  type(file_desc_t) :: checkpoint
  real(r8) :: ri,expected
  integer :: surface,it
  character(len=32) :: mode
  character(len=128) :: filename

  lverb=.false.
  call get_command_argument(1,mode)
  call ResetAirResistanceScheme()
  input=AirResistanceInput(neutral=.01_r8,previous=.02_r8,minimum=.00139_r8,rib=.01_r8,air_temperature=280._r8)
  do surface=AirAtmosphere,AirCanopy
    input%surface=surface
    do it=1,7
      input%surface_temperature=240._r8+10._r8*it
      ri=max(-.3_r8,min(.075_r8,input%rib*(280._r8-input%surface_temperature)))
      expected=max(.00139_r8,.8_r8*.02_r8,min(1.2_r8*.02_r8,.01_r8/(1._r8-10._r8*ri)))
      paths=EvaluateAirResistance(input)
      call check('legacy bounded vapor',paths%vapor,expected)
      if(surface==AirCanopy)expected=expected/.92_r8
      call check('legacy heat',paths%heat,expected)
    enddo
  enddo
  input%surface=AirCanopy
  input%bounded=.false.
  paths=EvaluateAirResistance(input)
  call check('legacy undamped canopy',paths%vapor,max(.00139_r8,.01_r8/(1._r8-10._r8*ri)))
  call check('legacy accepted heat',AcceptedAirHeatResistance(.03_r8,AirCanopy),.03_r8/.92_r8)
  call check('legacy litter CO2 film only',GasAirResistance(AirLitter,.04_r8,.02_r8,.005_r8,1.7_r8,.true.), &
    (.04_r8-.005_r8)+.005_r8*1.34_r8)

  call ResetAirResistanceScheme()
  call SetAirResistanceScheme(alternate)
  alternate%scale=9._r8 ! installation must own a copy, not the caller's target
  input=AirResistanceInput(neutral=.02_r8,minimum=.01_r8)
  paths=EvaluateAirResistance(input)
  call check('polymorphic vapor and private configuration copy',paths%vapor,.04_r8)
  call check('independent heat',paths%heat,.12_r8)
  call check('neutral dispatch',NeutralAirResistance(input),.02_r8)
  call check('wind dispatch',SchemeLitterWind(input),2._r8)
  call check('film dispatch',SchemeLitterFilm(input),.01_r8)
  call check('gas dispatch',GasAirResistance(AirSoil,.03_r8,0._r8,0._r8,1._r8,.false.),.06_r8)
  call check('separate material dispatch',MaterialVaporResistance(AirSnow,.0139_r8),0._r8)
  call check('accepted vapor heat reconstruction',AcceptedAirHeatResistance(.04_r8,AirCanopy),.12_r8)

  allocate(canopy_exposed_col(1,1),RIB_col(1,1),TKQ_col(1,1),TairK_col(1,1), &
    RawIsoTAtm2CanopySinkZ_col(1,1),RawTAtm2CanopySinkZ_col(1,1))
  canopy_exposed_col=.true.;RIB_col=.01_r8;TKQ_col=280._r8;TairK_col=280._r8
  RawIsoTAtm2CanopySinkZ_col=.03_r8;RawTAtm2CanopySinkZ_col=.06_r8
  paths=LocalSurfaceExchange(1,1,275._r8,AirSnow,.02_r8,.02_r8)
  full=SurfaceExchangePaths(1,1,275._r8,paths)
  call check('canopy endpoint heat',full%heat,.12_r8)
  call check('canopy endpoint vapor',full%vapor,.04_r8)
  canopy_exposed_col=.false.
  full=SurfaceExchangePaths(1,1,275._r8,paths)
  call check('reference endpoint heat adds atmosphere once',full%heat,.30_r8)
  call check('reference endpoint vapor adds atmosphere once',full%vapor,.10_r8)
  call check('feedback uses atmospheric heat',AtmosphereHeatResistance(1,1),.18_r8)

  if(mode=='locked')then
    call SetAirResistanceScheme(alternate)
    error stop 'mid-run selection accepted'
  endif
  filename='air-resistance-'//trim(mode)//'.nc'
  call ncd_pio_createfile(checkpoint,trim(filename))
  if(mode/='legacy'.and.mode/='legacy_custom')call restartnc_air_resistance_scheme(checkpoint,'define')
  if(mode=='mismatch')call check_ret(ncd_putatt(checkpoint,nf90_global,'air_resistance_scheme','other'),trim(mode))
  if(mode=='malformed')call check_ret(ncd_putatt(checkpoint,nf90_global,'air_resistance_scheme',4),trim(mode))
  call ncd_enddef(checkpoint)
  call ncd_pio_closefile(checkpoint)
  if(mode=='legacy')call ResetAirResistanceScheme()
  call ncd_pio_openfile(checkpoint,trim(filename),nf90_nowrite)
  call restartnc_air_resistance_scheme(checkpoint,'read')
  call ncd_pio_closefile(checkpoint)
  if(mode/='matching'.and.mode/='legacy')error stop 'incompatible restart accepted'
  call ResetAirResistanceScheme()
  if(GetAirResistanceSignature()/=DefaultAirResistanceSignature)error stop 'default reset failed'
  write(*,*)'AirResistanceSchemeTest passed'
contains
!------------------------------------------------------------------------------------------
  subroutine check(label,actual,expected)
    ! Description:
    ! Compare analytical references without accepting nonfinite outputs.
    use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
    character(len=*),intent(in) :: label ! assertion description [-]
    real(r8),intent(in) :: actual,expected ! actual and reference values in matching native units
    character(len=*),parameter :: subname='check'
    call PrintInfo('beg '//subname)
    if(.not.ieee_is_finite(actual).or.abs(actual-expected)>1.e-14_r8)then
      write(*,*)trim(label),actual,expected
      error stop 'air resistance test failed'
    endif
    call PrintInfo('end '//subname)
  end subroutine check
end program AirResistanceSchemeTest
