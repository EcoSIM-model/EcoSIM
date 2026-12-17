module RootWaterExchangeMod
  ! Description:
  ! Evaluate signed soil sources from the hourly canopy solution without
  ! advancing plant inventories. Preserve gross uptake and release separately.
  use data_kind_mod, only: r8 => DAT_KIND_R8
  use DebugToolMod, only: PrintInfo
  use RootExchangeStatusMod, only: RootExchangeOK,RootExchangeInvalid
  use RootWaterBudgetMod, only: RootBudget,RootTrial,StartRootBudget,CommitRootBudget
  use RootWaterProjectionMod, only: ProjectRootBudget
  implicit none
  private
  character(len=*),private, parameter :: mod_filename = &
  __FILE__

  type, abstract, public :: RootWaterExchange
    ! Description:
    ! One column of accepted hourly plant water exchanges.
    type(RootBudget) :: budget
  contains
    procedure(EvaluateInterface), deferred :: evaluate
    procedure :: commit => CommitExchange
  end type RootWaterExchange

  abstract interface
    subroutine EvaluateInterface(self,psi,water,full,dt,first,trial,source,status)
      ! Description:
      ! Evaluate integrated sources and pressure derivatives at the trial state.
      import :: RootWaterExchange,RootTrial,r8
      class(RootWaterExchange), intent(in) :: self ! column exchange law
      real(r8), intent(in) :: psi(:) ! pressure plus osmotic potential (layer) [MPa]
      real(r8), intent(in) :: water(:),full(:) ! initial and saturated inventories (layer) [m3]
      real(r8), intent(in) :: dt ! step duration [h]
      integer, intent(in) :: first ! packed index of the first layer [-]
      type(RootTrial), intent(out) :: trial ! tentative per-path amounts and pressure weights
      real(r8), intent(out) :: source(:) ! signed step volume into soil (layer) [m3]
      integer, intent(out) :: status ! feasibility code [-]
    end subroutine EvaluateInterface
  end interface

  type, extends(RootWaterExchange), public :: NoRootExchange
    ! Description:
    ! Bare soil or a column without a plant exchange.
  contains
    procedure :: evaluate => EvaluateBare
  end type NoRootExchange

  type, extends(RootWaterExchange), public :: PrescribedRootExchange
    ! Description:
    ! Replay the original canopy allocation without a pressure correction.
  contains
    procedure :: evaluate => EvaluateFixed
  end type PrescribedRootExchange

  type, extends(RootWaterExchange), public :: SemiImplicitRootExchange
    ! Description:
    ! Reallocate signed transfers over the canopy's hydraulically active paths.
  contains
    procedure :: evaluate => EvaluateHydraulic
  end type SemiImplicitRootExchange
  public :: RootTrial,StartRootBudget,RootPressureProduct
contains
!------------------------------------------------------------------------------------------
  subroutine CommitExchange(self,trial,dt)
    ! Description:
    ! Advance only the accepted soil-side water record.
    class(RootWaterExchange), intent(inout) :: self ! column exchange law
    type(RootTrial), intent(in) :: trial ! converged plant transfers
    real(r8), intent(in) :: dt ! duration [h]
    character(len=*), parameter :: subname='CommitExchange'

    call PrintInfo('beg '//subname)
    associate(budget => self%budget) ! inout: accepted hourly water record [m3]
      call CommitRootBudget(budget,trial,dt)
    end associate
    call PrintInfo('end '//subname)
  end subroutine CommitExchange
!------------------------------------------------------------------------------------------
  subroutine EvaluateBare(self,psi,water,full,dt,first,trial,source,status)
    ! Description:
    ! Supply zero exchange with no hourly plant data.
    class(NoRootExchange), intent(in) :: self ! bare column
    real(r8), intent(in) :: psi(:) ! pressure plus osmotic potential (layer) [MPa]
    real(r8), intent(in) :: water(:),full(:) ! initial and saturated inventories (layer) [m3]
    real(r8), intent(in) :: dt ! duration [h]
    integer, intent(in) :: first ! first packed cell index [-]
    type(RootTrial), intent(out) :: trial ! empty trial
    real(r8), intent(out) :: source(:) ! signed step exchange (layer) [m3]
    integer, intent(out) :: status ! feasibility code [-]
    character(len=*), parameter :: subname='EvaluateBare'

    call PrintInfo('beg '//subname)
    source=0._r8
    status=RootExchangeOK
    call PrintInfo('end '//subname)
  end subroutine EvaluateBare
!------------------------------------------------------------------------------------------
  subroutine EvaluateFixed(self,psi,water,full,dt,first,trial,source,status)
    ! Description:
    ! Apply a duration fraction of each accepted canopy path.
    class(PrescribedRootExchange), intent(in) :: self ! prescribed exchange law
    real(r8), intent(in) :: psi(:) ! pressure plus osmotic potential (layer) [MPa]
    real(r8), intent(in) :: water(:),full(:) ! initial and saturated inventories (layer) [m3]
    real(r8), intent(in) :: dt ! duration [h]
    integer, intent(in) :: first ! first packed cell index [-]
    type(RootTrial), intent(out) :: trial ! tentative allocation
    real(r8), intent(out) :: source(:) ! signed step exchange (layer) [m3]
    integer, intent(out) :: status ! feasibility code [-]
    character(len=*), parameter :: subname='EvaluateFixed'

    call PrintInfo('beg '//subname)
    associate(budget => self%budget) ! input: accepted hourly water record [m3]
      call AllocateExchange(budget,.false.,psi,water,full,dt,first,trial,source,status)
    end associate
    call PrintInfo('end '//subname)
  end subroutine EvaluateFixed
!------------------------------------------------------------------------------------------
  subroutine EvaluateHydraulic(self,psi,water,full,dt,first,trial,source,status)
    ! Description:
    ! Respond to differential layer drying while holding PFT budgets fixed.
    class(SemiImplicitRootExchange), intent(in) :: self ! constrained exchange law
    real(r8), intent(in) :: psi(:) ! pressure plus osmotic potential (layer) [MPa]
    real(r8), intent(in) :: water(:),full(:) ! initial and saturated inventories (layer) [m3]
    real(r8), intent(in) :: dt ! duration [h]
    integer, intent(in) :: first ! first packed cell index [-]
    type(RootTrial), intent(out) :: trial ! tentative allocation and free-path slopes
    real(r8), intent(out) :: source(:) ! signed step exchange (layer) [m3]
    integer, intent(out) :: status ! feasibility code [-]
    character(len=*), parameter :: subname='EvaluateHydraulic'

    call PrintInfo('beg '//subname)
    associate(budget => self%budget) ! input: accepted hourly water record [m3]
      call AllocateExchange(budget,.true.,psi,water,full,dt,first,trial,source,status)
    end associate
    call PrintInfo('end '//subname)
  end subroutine EvaluateHydraulic
!------------------------------------------------------------------------------------------
  subroutine AllocateExchange(budget,respond,psi,water,full,dt,first,trial,source,status)
    ! Description:
    ! Evaluate each direction independently before summing over roots and PFTs.
    ! Beginning-of-step inventories and root carbon shares bound competition.
    type(RootBudget), intent(in) :: budget ! accepted canopy and soil records
    logical, intent(in) :: respond ! enable pressure redistribution [-]
    real(r8), intent(in) :: psi(:) ! pressure plus osmotic potential (layer) [MPa]
    real(r8), intent(in) :: water(:),full(:) ! initial and saturated inventories (layer) [m3]
    real(r8), intent(in) :: dt ! duration [h]
    integer, intent(in) :: first ! first packed cell index [-]
    type(RootTrial), intent(out) :: trial ! tentative transfers and derivative factors
    real(r8), intent(out) :: source(:) ! signed step exchange (layer) [m3]
    integer, intent(out) :: status ! feasibility code [-]
    integer :: n,nr,np,p,dir,j,slot
    real(r8) :: target,gross,available,sign
    real(r8), allocatable :: base(:,:),w(:,:),limit(:,:),x(:,:),amount(:,:,:),weights(:,:)
    character(len=*), parameter :: subname='AllocateExchange'

    call PrintInfo('beg '//subname)
    status=RootExchangeInvalid
    source=0._r8
    if(.not.allocated(budget%reference))then
      call PrintInfo('end '//subname)
      return
    endif
    associate(ref => budget%reference, &           ! input: reference pressure plus osmosis (layer) [MPa]
              elapsed => budget%elapsed, &         ! input: elapsed part of canopy hour [h]
              done => budget%applied, &            ! input: accepted amounts (type,layer,PFT) [m3]
              q => budget%canopy%flux, &           ! input: signed hourly rates (type,layer,PFT) [m3/h]
              g => budget%canopy%conductance, &    ! input: path slopes (type,layer,PFT) [m3/h/MPa]
              share => budget%canopy%share, &      ! input: path fractions (type,layer,PFT) [-]
              floor => budget%canopy%minimum)      ! input: air-dry water (layer) [m3]
      ! EcoSIM's root profile ends at NK. The hydraulic column can extend to NL.
      n=size(q,2)
      nr=size(q,1)
      np=size(q,3)
      if(all([size(psi),size(water),size(full),size(source)]==size(ref)).and. &
         dt>0._r8.and.elapsed<1._r8.and.elapsed+dt<=1._r8+8._r8*epsilon(1._r8))then
        allocate(base(nr,n),w(nr,n),limit(nr,n),x(nr,n))
        allocate(amount(nr,n,np),weights(n,2*np),source=0._r8)
        status=RootExchangeOK
        plants: do p=1,np
          do dir=1,2
            sign=real(2*dir-3,r8)
            slot=2*(p-1)+dir
            base=max(0._r8,sign*q(:,:,p))
            gross=sum(base)
            if(gross==0._r8)cycle
            target=dt*gross
            if(elapsed+dt>=1._r8-8._r8*epsilon(1._r8))target=max(0._r8,gross-sum(max(0._r8,sign*done(:,:,p))))
            w=0._r8
            if(respond)w=merge(dt*g(:,:,p),0._r8,base>0._r8)
            do j=1,n
              available=merge(water(j)-floor(j),full(j)-water(j),dir==1)
              limit(:,j)=max(0._r8,available)*share(:,j,p)
              base(:,j)=(target/gross)*base(:,j)-sign*w(:,j)*(psi(j)-ref(j))
            enddo
            call ProjectRootBudget(base,w,limit,target,x,status)
            if(status/=RootExchangeOK)exit plants
            amount(:,:,p)=amount(:,:,p)+sign*x
            weights(:,slot)=sum(w,dim=1)
            if(count(weights(:,slot)>0._r8)<2)weights(:,slot)=0._r8
          enddo
        enddo plants
        if(status==RootExchangeOK)then
          source(:n)=sum(sum(amount,dim=1),dim=2)
          trial=RootTrial(first,amount,weights)
        endif
      endif
    end associate
    call PrintInfo('end '//subname)
  end subroutine AllocateExchange
!------------------------------------------------------------------------------------------
  subroutine RootPressureProduct(trial,y,x)
    ! Description:
    ! Accumulate the negative derivative of signed root exchange as a sum of
    ! diag(w)-w*w^T/sum(w) terms. The preconditioner uses only their diagonals.
    type(RootTrial), intent(in) :: trial ! pressure weights for one column
    real(r8), intent(inout) :: y(:) ! packed product (n) [m3] or diagonal when x absent [m3/MPa]
    real(r8), optional, intent(in) :: x(:) ! packed pressure perturbation (n) [MPa]
    integer :: j,l,r
    real(r8) :: total,mean
    character(len=*), parameter :: subname='RootPressureProduct'

    call PrintInfo('beg '//subname)
    if(.not.allocated(trial%weight))then
      call PrintInfo('end '//subname)
      return
    endif
    associate(w => trial%weight, &   ! input: layer conductances (layer,2*PFT) [m3/MPa]
              first => trial%first)  ! input: first packed cell [-]
      l=first
      r=l+size(w,1)-1
      do j=1,size(w,2)
        total=sum(w(:,j))
        if(total<=0._r8)cycle
        if(present(x))then
          mean=dot_product(w(:,j),x(l:r))/total
          y(l:r)=y(l:r)+w(:,j)*(x(l:r)-mean)
        else
          y(l:r)=y(l:r)+w(:,j)*(1._r8-w(:,j)/total)
        endif
      enddo
    end associate
    call PrintInfo('end '//subname)
  end subroutine RootPressureProduct
end module RootWaterExchangeMod
