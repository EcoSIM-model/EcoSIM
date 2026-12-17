module RootWaterExchangeTestMod
  ! Description:
  ! Verify the conservative root pressure response without a soil flow solver.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use DebugToolMod, only: PrintInfo
  use RootHydraulicDataMod, only: RootHydraulicSnapshot
  use RootWaterExchangeMod
  use RootExchangeStatusMod
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__
  real(r8), parameter :: tol=2.e-13_r8
  public :: CheckAllocation,CheckLifecycle
contains
!------------------------------------------------------------------------------------------
  subroutine CheckAllocation(mode)
    ! Description:
    ! Check opposite transfers on one layer, two PFTs competing for water,
    ! separate gross budgets and a central-difference pressure derivative.
    character(len=*), intent(in) :: mode ! tangent or binding limits [-]
    type(RootHydraulicSnapshot) :: snapshot
    type(SemiImplicitRootExchange) :: hydraulic
    type(PrescribedRootExchange) :: prescribed
    type(NoRootExchange) :: bare
    type(RootTrial) :: trial,work
    integer :: code,j
    real(r8) :: q(2,4,2),g(2,4,2),share(2,4,2),ref(4),p(4),water(4),full(4),zero(4)
    real(r8) :: source(4),plus(4),minus(4),direction(4),product(4)
    real(r8), parameter :: step=1.e-6_r8
    character(len=*), parameter :: subname='CheckAllocation'

    call PrintInfo('beg '//subname)
    associate(budget => hydraulic%budget, &    ! inout: semi-implicit hourly record [m3]
              fixed => prescribed%budget)      ! inout: prescribed hourly record [m3]
      ref=-0.03_r8
      zero=0._r8
      p=ref+[-0.003_r8,0.002_r8,0.001_r8,-0.002_r8]
      water=0.3_r8
      full=0.45_r8
      q=0._r8
      q(1,:,1)=[-0.01_r8,-0.01_r8,0.009_r8,0.006_r8]
      q(2,1,1)=0.005_r8
      q(1,:,2)=[-0.01_r8,-0.01_r8,0.002_r8,0.004_r8]
      g=0.4_r8
      g(1,2,1)=0.2_r8
      share=0.5_r8
      share(1,1,:)=0.4_r8
      share(2,1,1)=0.2_r8
      snapshot=RootHydraulicSnapshot(q,g,share,zero,.true.)
      call StartRootBudget(budget,snapshot,ref,zero,code)
      if(code/=RootExchangeOK)error stop 'start hydraulic'
      call StartRootBudget(fixed,snapshot,ref,zero,code)
      if(code/=RootExchangeOK)error stop 'start prescribed'
      call bare%evaluate(p,water,full,1._r8,1,work,source,code)
      if(code/=RootExchangeOK.or.any(source/=0._r8))error stop 'no roots'
      call prescribed%evaluate(p,water,full,1._r8,1,work,source,code)
      if(code/=RootExchangeOK.or.maxval(abs(source-sum(sum(q,dim=1),dim=2)))>tol)error stop 'prescribed'
      if(mode=='roots_limits')then
        water(1)=0.01_r8
        water(4)=0.446_r8
        call prescribed%evaluate(p,water,full,1._r8,1,work,source,code)
        if(code/=RootExchangeInfeasible)error stop 'prescribed overshoot'
      endif
      call hydraulic%evaluate(p,water,full,1._r8,1,trial,source,code)
      if(code/=RootExchangeOK)error stop 'project budgets'
      call VerifyGross(trial,q,mode)
      do j=1,4
        direction=0._r8
        direction(j)=1._r8
        product=0._r8
        call RootPressureProduct(trial,product,direction)
        call hydraulic%evaluate(p+step*direction,water,full,1._r8,1,work,plus,code)
        if(code/=RootExchangeOK)error stop 'positive perturbation'
        call hydraulic%evaluate(p-step*direction,water,full,1._r8,1,work,minus,code)
        if(code/=RootExchangeOK)error stop 'negative perturbation'
        if(maxval(abs(product+(plus-minus)/(2._r8*step)))>1.e-10_r8)error stop 'root pressure tangent'
        if(abs(sum(product))>tol)error stop 'tangent changes canopy total'
      enddo
      if(mode=='roots_tangent')then
        call hydraulic%evaluate(p+0.001_r8,water,full,1._r8,1,work,plus,code)
        if(code/=RootExchangeOK.or.maxval(abs(plus-source))>tol)error stop 'common potential shift'
      endif
      water=0.001_r8
      call hydraulic%evaluate(p,water,full,1._r8,1,work,source,code)
      if(code/=RootExchangeInfeasible.or.any(source/=0._r8))error stop 'infeasible demand'
      snapshot=RootHydraulicSnapshot(q,g,2._r8*share,zero,.true.)
      call StartRootBudget(fixed,snapshot,ref,zero,code)
      if(code/=RootExchangeInvalid)error stop 'duplicate water shares'
    end associate
    call PrintInfo('end '//subname)
  end subroutine CheckAllocation
!------------------------------------------------------------------------------------------
  subroutine VerifyGross(trial,q,mode)
    ! Description:
    ! Check the canopy and soil amounts before summing opposing pathways.
    type(RootTrial), intent(in) :: trial ! tentative transfers
    real(r8), intent(in) :: q(:,:,:) ! reference hour (type,layer,PFT) [m3]
    character(len=*), intent(in) :: mode ! test scenario [-]
    integer :: j
    character(len=*), parameter :: subname='VerifyGross'

    call PrintInfo('beg '//subname)
    associate(x => trial%amount) ! input: resulting gross transfers (type,layer,PFT) [m3]
      if(.not.all(ieee_is_finite(x)).or.any(x*q<0._r8).or.any(x/=0._r8.and.q==0._r8))error stop 'path reversal'
      do j=1,2
        if(abs(sum(max(x(:,:,j),0._r8))-sum(max(q(:,:,j),0._r8)))>tol)error stop 'gross release'
        if(abs(sum(min(x(:,:,j),0._r8))-sum(min(q(:,:,j),0._r8)))>tol)error stop 'gross uptake'
      enddo
      if(x(1,1,1)<=q(1,1,1).or.x(1,2,1)>=q(1,2,1))error stop 'drying response'
      if(mode=='roots_limits')then
        if(maxval(abs(x(1,1,:)+0.004_r8))>tol.or.maxval(abs(x(1,4,:)-0.002_r8))>tol)error stop 'active limits'
      endif
    end associate
    call PrintInfo('end '//subname)
  end subroutine VerifyGross
!------------------------------------------------------------------------------------------
  subroutine CheckLifecycle()
    ! Description:
    ! Exercise unequal steps, discarded trials, exhausted budgets, a deeper
    ! unrooted layer and the zero derivative of a budget with one free layer.
    type(SemiImplicitRootExchange) :: roots
    type(RootHydraulicSnapshot) :: snapshot
    type(RootTrial) :: trial
    real(r8) :: q(2,2,1),g(2,2,1),share(2,2,1),p(3),zero(3),water(3),full(3),source(3),product(3)
    real(r8) :: steps(3),total(2,2,1),elapsed_before,applied_before(2,2,1)
    integer :: code,k
    character(len=*), parameter :: subname='CheckLifecycle'

    call PrintInfo('beg '//subname)
    associate(budget=>roots%budget) ! inout: hourly root water bookkeeping [m3,h]
      zero=0._r8; p=-0.03_r8; water=0.2_r8; full=0.45_r8
      q(1,:,1)=[-0.006_r8,-0.004_r8]
      q(2,:,1)=[0.002_r8,0.001_r8]
      g=0.1_r8; share=0.5_r8
      snapshot=RootHydraulicSnapshot(q,g,share,zero(:2),.true.)
      call StartRootBudget(budget,snapshot,p,zero,code)
      if(code/=RootExchangeOK)error stop 'lifecycle initialization'
      p=p+[0.01_r8,-0.005_r8,0._r8]
      steps=[0.13_r8,0.27_r8,0.6_r8];total=0._r8
      do k=1,3
        elapsed_before=budget%elapsed;applied_before=budget%applied
        ! This feasible candidate is deliberately discarded by its owner.
        call roots%evaluate(p,water,full,0.01_r8,1,trial,source,code)
        if(code/=RootExchangeOK)error stop 'discardable evaluation'
        if(budget%elapsed/=elapsed_before.or.any(budget%applied/=applied_before))error stop 'trial advanced budget'
        call roots%evaluate(p,water,full,steps(k),1,trial,source,code)
        if(code/=RootExchangeOK.or.source(3)/=0._r8)error stop 'step and unrooted layer'
        associate(amount=>trial%amount) ! input: tentative transfers (type,layer,PFT) [m3]
          if(abs(sum(min(amount,0._r8))+0.01_r8*steps(k))>tol)error stop 'gross uptake changed'
          if(abs(sum(max(amount,0._r8))-0.003_r8*steps(k))>tol)error stop 'gross release changed'
          if(maxval(abs(source(:2)-sum(amount(:,:,1),dim=1)))>tol)error stop 'soil source mismatch'
          total=total+amount
        end associate
        call roots%commit(trial,steps(k))
        if(maxval(abs(budget%applied-total))>tol)error stop 'accepted ledger'
        if(maxval(abs(sum(budget%last(:,:,1),dim=1)-source(:2)))>tol)error stop 'budget%last exchange ledger'
        water=water+source
      enddo
      if(budget%elapsed/=1._r8.or.abs(sum(budget%applied)+0.007_r8)>tol)error stop 'hour did not close'
      call roots%evaluate(p,water,full,0.01_r8,1,trial,source,code)
      if(code/=RootExchangeInvalid.or.any(source/=0._r8))error stop 'consumed hour reused'
      if(any(budget%applied/=total))error stop 'failed evaluation changed ledger'

      q=0._r8;q(1,1,1)=-0.001_r8
      snapshot=RootHydraulicSnapshot(q,g,share,zero(:2),.true.)
      call StartRootBudget(budget,snapshot,p,zero,code)
      call roots%evaluate(p+0.02_r8,water,full,0.1_r8,1,trial,source,code)
      if(code/=RootExchangeOK.or.abs(source(1)+0.0001_r8)>tol)error stop 'one layer target'
      product=0._r8
      call RootPressureProduct(trial,product,[1._r8,0._r8,0._r8])
      if(any(product/=0._r8))error stop 'one free layer derivative'
      call roots%evaluate(p,water,full,0._r8,1,trial,source,code)
      if(code/=RootExchangeInvalid)error stop 'zero duration'
      snapshot=RootHydraulicSnapshot(q,g,share,zero(:2),.false.)
      call StartRootBudget(budget,snapshot,p,zero,code)
      if(code/=RootExchangeInvalid)error stop 'inconsistent canopy accepted'
    end associate
    call PrintInfo('end '//subname)
  end subroutine CheckLifecycle
end module RootWaterExchangeTestMod

program RootWaterExchangeTest
  ! Description:
  ! Run the requested solver-independent allocation or bookkeeping check.
  use RootWaterExchangeTestMod, only: CheckAllocation,CheckLifecycle
  implicit none
  character(len=20) :: mode
  call get_command_argument(1,mode)
  select case(mode)
  case('tangent')
    call CheckAllocation('roots_tangent')
  case('limits')
    call CheckAllocation('roots_limits')
  case('lifecycle')
    call CheckLifecycle()
  case default
    error stop 'unknown root exchange test'
  end select
  write(*,'(a)') 'RootWaterExchangeTest passed'
end program RootWaterExchangeTest
