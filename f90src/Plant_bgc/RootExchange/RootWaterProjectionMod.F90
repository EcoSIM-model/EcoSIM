module RootWaterProjectionMod
  ! Description:
  ! Constrain the pressure response of one PFT and one direction of water
  ! exchange. Solve for the common potential correction on the free paths.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use DebugToolMod, only: PrintInfo
  use RootExchangeStatusMod, only: RootExchangeOK,RootExchangeInfeasible
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__
  public :: ProjectRootBudget
contains
!------------------------------------------------------------------------------------------
  subroutine ProjectRootBudget(base,weight,limit,target,amount,status)
    ! Description:
    ! Project base + weight * lambda onto the water budget and path bounds.
    ! If clipping gives excess water the multiplier must decrease, so only
    ! lower bounds are final. With a deficit only upper bounds are final.
    real(r8), intent(in) :: base(:,:) ! unconstrained volumes (root type,layer) [m3]
    real(r8), intent(inout) :: weight(:,:) ! integrated conductance, zeroed at active bounds [m3/MPa]
    real(r8), intent(in) :: limit(:,:) ! available water or space per path (root type,layer) [m3]
    real(r8), intent(in) :: target ! gross substep volume for this PFT [m3]
    real(r8), intent(out) :: amount(:,:) ! nonnegative exchange (root type,layer) [m3]
    integer, intent(out) :: status ! feasibility code [-]
    real(r8) :: lambda,deficit,total,tol
    real(r8) :: proposed(size(base,1),size(base,2))
    logical :: free(size(base,1),size(base,2))
    integer :: iter,idx(2)
    character(len=*), parameter :: subname='ProjectRootBudget'

    call PrintInfo('beg '//subname)
    tol=128._r8*epsilon(1._r8)*abs(target)
    status=RootExchangeInfeasible
    amount=base
    free=weight>0._r8
    if(.not.any((amount>limit+tol.or.amount<0._r8).and..not.free))then
      do iter=0,size(base)
        total=sum(weight,mask=free)
        if(total>0._r8)then
          lambda=(target-sum(amount,mask=.not.free)-sum(base,mask=free))/total
          proposed=base+weight*lambda
          ! Recover the largest free path by conservation when a large common
          ! pressure shift cancels almost all of the predictor for a small PFT.
          if(.not.any(free.and.(proposed<0._r8.or.proposed>limit)))then
            idx=maxloc(weight,mask=free)
            proposed(idx(1),idx(2))=0._r8
            proposed(idx(1),idx(2))=target-sum(amount,mask=.not.free)-sum(proposed,mask=free)
          endif
          where(free)amount=min(limit,max(0._r8,proposed))
        endif
        deficit=target-sum(amount)
        if(abs(deficit)<=tol)then
          status=RootExchangeOK
          exit
        endif
        if(total<=0._r8)exit
        if(deficit>0._r8)then
          if(.not.any(free.and.proposed>=limit))exit
          where(proposed>=limit)free=.false.
        else
          if(.not.any(free.and.proposed<=0._r8))exit
          where(proposed<=0._r8)free=.false.
        endif
      enddo
    endif
    where(.not.free.or.amount<=0._r8.or.amount>=limit)weight=0._r8
    call PrintInfo('end '//subname)
  end subroutine ProjectRootBudget
end module RootWaterProjectionMod
