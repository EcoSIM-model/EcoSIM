module RootWaterBudgetMod
  ! Description:
  ! Own hourly plant data and accepted layer transfers separately from trial
  ! allocations. All volumes are per grid cell and positive into the soil.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use DebugToolMod, only: PrintInfo
  use RootHydraulicDataMod, only: RootHydraulicSnapshot
  use RootExchangeStatusMod, only: RootExchangeInvalid,RootExchangeOK
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  type, public :: RootBudget
    ! Description:
    ! Keep the same reference for all accepted steps within one canopy hour.
    type(RootHydraulicSnapshot) :: canopy
    real(r8), allocatable :: reference(:) ! pressure plus signed osmotic potential [MPa]
    real(r8), allocatable :: applied(:,:,:),last(:,:,:) ! hour and last step (type,layer,PFT) [m3]
    real(r8) :: elapsed=0._r8 ! accepted hours since canopy solve
  end type RootBudget

  type, public :: RootTrial
    ! Description:
    ! One trial exchange. Each column of weight represents a PFT and direction.
    integer :: first=1 ! first packed layer in the soil domain
    real(r8), allocatable :: amount(:,:,:) ! signed transfer (type,layer,PFT) [m3]
    real(r8), allocatable :: weight(:,:) ! free layer conductances times duration (layer,2*PFT) [m3/MPa]
  end type RootTrial
  public :: StartRootBudget,CommitRootBudget
contains
!------------------------------------------------------------------------------------------
  subroutine StartRootBudget(budget,snapshot,pressure,osmotic,status)
    ! Description:
    ! Capture the soil state coincident with the canopy solve. At fixed grid
    ! elevations only pressure and osmosis vary in the potential difference.
    type(RootBudget), intent(out) :: budget ! fresh one-hour record
    type(RootHydraulicSnapshot), intent(in) :: snapshot ! accepted canopy data on the same mesh
    real(r8), intent(in) :: pressure(:),osmotic(:) ! soil pressure and osmotic potential (layer) [MPa]
    integer, intent(out) :: status ! initialization status [-]
    integer :: n,j
    logical :: valid
    real(r8), allocatable :: zero(:,:,:)
    character(len=*), parameter :: subname='StartRootBudget'

    call PrintInfo('beg '//subname)
    status=RootExchangeInvalid
    if(.not.allocated(snapshot%flux).or..not.allocated(snapshot%conductance).or. &
       .not.allocated(snapshot%share).or..not.allocated(snapshot%minimum))then
      call PrintInfo('end '//subname)
      return
    endif
    associate(q => snapshot%flux, &           ! input: accepted exchange (type,layer,PFT) [m3/h]
              g => snapshot%conductance, &    ! input: path conductances (type,layer,PFT) [m3/h/MPa]
              f => snapshot%share, &          ! input: competition shares (type,layer,PFT) [-]
              floor => snapshot%minimum, &    ! input: protected water (layer) [m3]
              consistent => snapshot%consistent) ! input: canopy and root totals agree [-]
      n=size(pressure)
      valid=consistent.and.n>0.and.size(q,1)>0.and.size(q,2)<=n.and.size(osmotic)==n.and.size(floor)==size(q,2)
      valid=valid.and.all(shape(g)==shape(q)).and.all(shape(f)==shape(q))
      valid=valid.and.all(ieee_is_finite([pressure,osmotic,floor])).and.all(ieee_is_finite(q))
      valid=valid.and.all(ieee_is_finite(g)).and.all(ieee_is_finite(f))
      if(valid)valid=all(g>=0._r8).and.all(f>=0._r8).and.all(floor>=0._r8)
      if(valid)then
        do j=1,size(q,2)
          if(sum(f(:,j,:),mask=q(:,j,:)/=0._r8)>1._r8+128._r8*epsilon(1._r8))valid=.false.
        enddo
      endif
      if(valid)then
        allocate(zero(size(q,1),size(q,2),size(q,3)),source=0._r8)
        budget=RootBudget(snapshot,pressure+osmotic,zero,zero,0._r8)
        status=RootExchangeOK
      endif
    end associate
    call PrintInfo('end '//subname)
  end subroutine StartRootBudget
!------------------------------------------------------------------------------------------
  subroutine CommitRootBudget(budget,trial,dt)
    ! Description:
    ! Record the final trial once, after every connected column has converged.
    type(RootBudget), intent(inout) :: budget ! accepted per-path transfer record
    type(RootTrial), intent(in) :: trial ! final allocation for this step
    real(r8), intent(in) :: dt ! accepted common duration [h]
    character(len=*), parameter :: subname='CommitRootBudget'

    call PrintInfo('beg '//subname)
    if(.not.allocated(trial%amount))then
      call PrintInfo('end '//subname)
      return
    endif
    associate(last => budget%last, &        ! output: accepted transfers (type,layer,PFT) [m3]
              applied => budget%applied, &  ! inout: hourly transfers (type,layer,PFT) [m3]
              amount => trial%amount, &     ! input: candidate transfers (type,layer,PFT) [m3]
              elapsed => budget%elapsed)    ! inout: elapsed time in canopy hour [h]
      last=amount
      applied=applied+amount
      elapsed=elapsed+dt
      if(abs(elapsed-1._r8)<=8._r8*epsilon(1._r8))elapsed=1._r8
    end associate
    call PrintInfo('end '//subname)
  end subroutine CommitRootBudget
end module RootWaterBudgetMod
