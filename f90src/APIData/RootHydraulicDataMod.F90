module RootHydraulicDataMod
  ! Description:
  ! Optional, caller-owned record of a completed hourly canopy hydraulic solve.
  ! No trial soil state or subsequent chemical exchange is stored here.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  type, public :: RootHydraulicSnapshot
    ! Description:
    ! Arrays use root type, active soil layer and PFT order. The first packed
    ! layer is the column's upper soil layer at the start of the hour.
    real(r8), allocatable :: flux(:,:,:) ! accepted into soil [m3/cell/h], negative uptake
    real(r8), allocatable :: conductance(:,:,:) ! inverse soil plus root resistance [m3/cell/h/MPa]
    real(r8), allocatable :: share(:,:,:) ! root carbon fraction of common layer water and space [-]
    real(r8), allocatable :: minimum(:) ! protected air-dry water per layer [m3/cell]
    logical :: consistent=.false. ! layer transfers match the canopy water balance
  end type RootHydraulicSnapshot
end module RootHydraulicDataMod
