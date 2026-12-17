module RootExchangeStatusMod
  ! Description:
  ! Solver-independent return codes for root water snapshots and allocations.
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__
  integer, parameter, public :: RootExchangeOK=0,RootExchangeInvalid=1,RootExchangeInfeasible=5
end module RootExchangeStatusMod
