program SnowResistanceTest
  ! Description:
  ! Independent coefficient/unit references and adapter/selection checks for
  ! the Earth snow closure, including smooth flow and canopy geometry limits.
  use data_kind_mod,only: r8=>DAT_KIND_R8
  use, intrinsic :: ieee_arithmetic,only: ieee_is_finite
  use AirResistanceSchemeMod
  use AndreasSnowResistanceMod
  use AirResistanceSelectionMod,only: SelectAirResistanceScheme
  use SurfaceAirExchangeMod,only: SurfaceExchangePaths
  use LandSurfDataType,only: canopy_exposed_col
  use EcoSIMCtrlMod,only: lverb
  use DebugToolMod,only: PrintInfo
  use RestartMod,only: restartnc_air_resistance_scheme
  use ncdio_pio,only: file_desc_t,ncd_pio_createfile,ncd_pio_openfile,ncd_pio_closefile,ncd_enddef
  use netcdf,only: nf90_nowrite
  implicit none
  type(EcoSIMAirResistanceScheme) :: original
  type(AirResistanceInput) :: input
  type(AirResistances) :: paths,reference,full
  type(file_desc_t) :: checkpoint
  real(r8) :: zh,zq,other_h,other_q,ratio
  integer :: surface
  character(len=32) :: mode
  character(len=128) :: filename
  lverb=.false.
  call get_command_argument(1,mode)
  call ResetAirResistanceScheme()
  if(mode=='unknown')then
    call SelectAirResistanceScheme('unknown')
    error stop 'unknown selector accepted'
  endif
  if(mode=='bad_geometry')then
    paths=AndreasNeutralSnowPaths(.001_r8,2._r8,273._r8,101325._r8)
    error stop 'invalid log geometry accepted'
  endif
  if(mode=='bad_viscosity')then
    call AndreasScalarRoughness(.1_r8,.001_r8,0._r8,zh,zq)
    error stop 'zero viscosity accepted'
  endif
  ! References evaluated independently with Decimal arithmetic (60 digits).
  call AndreasScalarRoughness(.1_r8,1._r8,1._r8,zh,zq)
  call check('smooth heat z0 ratio',zh,3.490342957461841376_r8)
  call check('smooth vapor z0 ratio',zq,5.002811227833587700_r8)
  call AndreasScalarRoughness(1._r8,1._r8,1._r8,zh,zq)
  call check('transition heat z0 ratio',zh,1.160672989209085563_r8)
  call check('transition vapor z0 ratio',zq,1.420487325912195200_r8)
  call AndreasScalarRoughness(10._r8,1._r8,1._r8,zh,zq)
  call check('rough heat z0 ratio',zh,.141676649838679490_r8)
  call check('rough vapor z0 ratio',zq,.176001065937534207_r8)
  call AndreasScalarRoughness(1000._r8,1._r8,1._r8,zh,zq)
  call AndreasScalarRoughness(2000._r8,1._r8,1._r8,other_h,other_q)
  call check('upper validity bound heat',zh,other_h)
  call check('upper validity bound vapor',zq,other_q)
  paths=AndreasNeutralSnowPaths(2._r8,2._r8,273._r8,101325._r8)
  call check('neutral heat SI conversion',paths%heat*3600._r8,219.441538182158949_r8)
  call check('neutral vapor SI conversion',paths%vapor*3600._r8,214.652683212820946_r8)
  reference=AndreasNeutralSnowPaths(2._r8,.01_r8,273._r8,101325._r8)
  paths=AndreasNeutralSnowPaths(2._r8,0._r8,273._r8,101325._r8)
  call check('calm wind floor heat',paths%heat,reference%heat)
  call check('calm wind floor vapor',paths%vapor,reference%vapor)
  call SelectAirResistanceScheme('andreas_snow')
  if(GetAirResistanceSignature()/=AndreasSnowSignature)error stop 'wrong snow scheme selected'
  input=AirResistanceInput(neutral=.02_r8,previous=.02_r8,minimum=.00139_r8, &
    air_temperature=273._r8,surface_temperature=273._r8,reference_height=2._r8,wind=7200._r8,bounded=.false.)
  do surface=AirAtmosphere,AirCanopy
    if(surface==AirSnow)cycle
    input%surface=surface
    paths=EvaluateAirResistance(input)
    reference=original%exchange(input)
    call check('non-snow heat unchanged',paths%heat,reference%heat)
    call check('non-snow vapor unchanged',paths%vapor,reference%vapor)
    call check('non-snow material unchanged',MaterialVaporResistance(surface,.0139_r8),.0139_r8)
  enddo
  input%surface=AirSnow
  paths=EvaluateAirResistance(input)
  call check('open snow heat',paths%heat*3600._r8,219.441538182158949_r8)
  call check('open snow vapor',paths%vapor*3600._r8,214.652683212820946_r8)
  if(.not.paths%includes_reference)error stop 'open snow must identify its full reference path'
  input%bounded=.true.;input%previous=.00139_r8;input%previous_valid=.false.
  paths=EvaluateAirResistance(input)
  call check('initialize complete path before damping',paths%vapor*3600._r8,214.652683212820946_r8)
  input%previous_valid=.true.
  paths=EvaluateAirResistance(input)
  call check('retain bounds after initialization',paths%vapor,1.2_r8*.00139_r8)
  input%bounded=.false.
  paths=EvaluateAirResistance(input)
  allocate(canopy_exposed_col(1,1));canopy_exposed_col=.false.
  full=SurfaceExchangePaths(1,1,273._r8,paths)
  call check('no atmospheric double counting heat',full%heat,paths%heat)
  call check('no atmospheric double counting vapor',full%vapor,paths%vapor)
  ratio=paths%heat/paths%vapor
  input%correct_stability=.false.;input%neutral=.04_r8
  paths=EvaluateAirResistance(input)
  call check('accepted snow vapor stays fixed',paths%vapor,.04_r8)
  call check('accepted heat follows scalar roughness',paths%heat,.04_r8*ratio)
  call check('snow availability resistance is separate zero',MaterialVaporResistance(AirSnow,.0139_r8),0._r8)
  input%correct_stability=.true.;input%canopy_exposed=.true.
  input%canopy_height=.5_r8;input%displacement=.2_r8;input%roughness=.05_r8
  input%ground_roughness=.01_r8;input%snow_depth=.01_r8
  input%attenuation=1._r8;input%turbulent_neutral=.01_r8
  paths=EvaluateAirResistance(input)
  if(paths%includes_reference.or.paths%legacy_fallback)error stop 'incorrect sheltered path classification'
  if(paths%heat<=paths%vapor)error stop 'sheltered snow lost distinct scalar paths'
  input%snow_depth=.24_r8
  paths=EvaluateAirResistance(input)
  reference=original%exchange(input)
  if(.not.paths%legacy_fallback)error stop 'missing nearly buried sink fallback'
  call check('fallback heat',paths%heat,reference%heat)
  call check('fallback vapor',paths%vapor,reference%vapor)
  filename='snow-resistance-'//trim(mode)//'.nc'
  call ncd_pio_createfile(checkpoint,trim(filename))
  call restartnc_air_resistance_scheme(checkpoint,'define')
  call ncd_enddef(checkpoint)
  call ncd_pio_closefile(checkpoint)
  if(mode=='mismatch')call ResetAirResistanceScheme()
  call ncd_pio_openfile(checkpoint,trim(filename),nf90_nowrite)
  call restartnc_air_resistance_scheme(checkpoint,'read')
  call ncd_pio_closefile(checkpoint)
  if(mode/='matching')error stop 'negative test did not stop'
  write(*,*)'SnowResistanceTest passed'
contains
!------------------------------------------------------------------------------------------
  subroutine check(label,actual,expected)
    ! Description:
    ! Compare analytical references, preserving physical units and finite checks.
    character(len=*),intent(in) :: label ! assertion name [-]
    real(r8),intent(in) :: actual,expected ! values with matching physical units
    character(len=*),parameter :: subname='check'
    call PrintInfo('beg '//subname)
    if(.not.ieee_is_finite(actual).or.abs(actual-expected)>2.e-12_r8*max(1._r8,abs(expected)))then
      write(*,*)trim(label),actual,expected
      error stop 'snow resistance reference failed'
    endif
    call PrintInfo('end '//subname)
  end subroutine check
end program SnowResistanceTest
