module AirResistanceSelectionMod
  ! Description:
  ! Standalone-driver factory for built-in resistance families. The default
  ! leaves an application-installed polymorphic object intact.
  use AirResistanceSchemeMod, only: SetAirResistanceScheme,EcoSIMAirResistanceScheme
  use AndreasSnowResistanceMod, only: AndreasSnowResistanceScheme
  use ScalarConsistentResistanceMod, only: ScalarConsistentResistanceScheme
  use DebugToolMod, only: PrintInfo
  use abortutils, only: endrun,iulog
  implicit none
  private
  character(len=*),private,parameter :: mod_filename = &
  __FILE__
  public :: SelectAirResistanceScheme
contains
!------------------------------------------------------------------------------------------
  subroutine SelectAirResistanceScheme(name)
    ! Description:
    ! Select once before initialization. Unknown selectors fail explicitly.
    character(len=*),intent(in) :: name ! default, ecosim, andreas_snow or scalar_consistent [-]
    type(EcoSIMAirResistanceScheme) :: original
    type(AndreasSnowResistanceScheme) :: snow
    type(ScalarConsistentResistanceScheme) :: consistent
    character(len=*),parameter :: subname='SelectAirResistanceScheme'
    call PrintInfo('beg '//subname)
    select case(trim(name))
    case('default')
      ! Keep the built-in default or an object installed by the application.
    case('ecosim')
      call SetAirResistanceScheme(original)
    case('andreas_snow')
      call SetAirResistanceScheme(snow)
    case('scalar_consistent')
      call SetAirResistanceScheme(consistent)
    ! Attribution variants: EcoSIM plus exactly one scalar-consistent component.
    case('scalar_consistent_stability')
      consistent=ScalarConsistentResistanceScheme(turbulent_stability=.true.,heat_film=.false.,canopy_shared=.false., &
        snow_roughness=.false.)
      call SetAirResistanceScheme(consistent)
    case('scalar_consistent_heat_film')
      consistent=ScalarConsistentResistanceScheme(turbulent_stability=.false.,heat_film=.true.,canopy_shared=.false., &
        snow_roughness=.false.)
      call SetAirResistanceScheme(consistent)
    case('scalar_consistent_canopy')
      consistent=ScalarConsistentResistanceScheme(turbulent_stability=.false.,heat_film=.false.,canopy_shared=.true., &
        snow_roughness=.false.)
      call SetAirResistanceScheme(consistent)
    case('scalar_consistent_snow')
      consistent=ScalarConsistentResistanceScheme(turbulent_stability=.false.,heat_film=.false.,canopy_shared=.false., &
        snow_roughness=.true.)
      call SetAirResistanceScheme(consistent)
    case default
      write(iulog,*)'Unsupported air_resistance_scheme: ',trim(name)
      call endrun('Unsupported air resistance scheme')
    end select
    call PrintInfo('end '//subname)
  end subroutine SelectAirResistanceScheme
end module AirResistanceSelectionMod
