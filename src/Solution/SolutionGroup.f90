module SolutionGroupModule
  use, intrinsic :: iso_c_binding, only: c_int
  use KindModule, only: DP, I4B
  use SimVariablesModule, only: SimControlType
  use ListsModule, only: basesolutionlist
  use BaseSolutionModule, only: BaseSolutionType, AddBaseSolutionToList, &
                                GetBaseSolutionFromList
  use ListModule, only: ListType

  implicit none
  private
  public :: SolutionGroupType, AddSolutionGroupToList, &
            GetSolutionGroupFromList, solutiongroup_create
  private :: CastAsSolutionGroupClass

  !> Picard iterations of a solution group in a time step, decided in Rust
  !! (PicardLoop in rust/src/solution/solution_group.rs)
  type, bind(C) :: PicardLoopType
    integer(c_int) :: mxiter = 0 !< maximum number of Picard iterations
    integer(c_int) :: kpicard = 0 !< current Picard iteration
    integer(c_int) :: isgcnvg = 0 !< 1 if every solution converged in the iteration
  end type PicardLoopType

  interface
    function sgp_rs_begin(p, c, mxiter) result(isuppress) &
      bind(C, name='sgp_rs_begin')
      import PicardLoopType, SimControlType, c_int
      type(PicardLoopType), intent(inout) :: p
      type(SimControlType), intent(inout) :: c
      integer(c_int), value :: mxiter
      integer(c_int) :: isuppress
    end function sgp_rs_begin
    function sgp_rs_next_iteration(p) result(next) &
      bind(C, name='sgp_rs_next_iteration')
      import PicardLoopType, c_int
      type(PicardLoopType), intent(inout) :: p
      integer(c_int) :: next
    end function sgp_rs_next_iteration
    function sgp_rs_finish(p, c) result(rerun) bind(C, name='sgp_rs_finish')
      import PicardLoopType, SimControlType, c_int
      type(PicardLoopType), intent(in) :: p
      type(SimControlType), intent(inout) :: c
      integer(c_int) :: rerun
    end function sgp_rs_finish
  end interface

  type :: SolutionGroupType
    integer(I4B), pointer :: id
    integer(I4B), pointer :: mxiter
    integer(I4B), pointer :: nsolutions
    integer(I4B), dimension(:), allocatable :: idsolutions !array of solution ids in basesolutionlist

  contains

    procedure :: sgp_ca
    procedure :: sgp_da
    procedure, private :: allocate_scalars
    procedure :: add_solution
  end type SolutionGroupType

contains

  !> @brief Create a new solution group
  !<
  subroutine solutiongroup_create(sgp, id)
    ! -- dummy
    type(SolutionGroupType), pointer :: sgp
    integer(I4B), intent(in) :: id
    !
    allocate (sgp)
    call sgp%allocate_scalars()
    sgp%id = id
  end subroutine solutiongroup_create

  !> @brief Calculate the solution group
  !!
  !! Solve each solution group and each solution.  Start with converge
  !! flag equal true and reset to zero if any non-convergence triggers
  !! are encountered.
  !<
  subroutine sgp_ca(this)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimVariablesModule, only: iout, sim_control
    use TdisModule, only: kstp, kper
    ! -- dummy
    class(SolutionGroupType) :: this
    ! -- local
    class(BaseSolutionType), pointer :: sp
    type(PicardLoopType) :: picard
    integer(I4B) :: isgcnvg, isuppress_output
    integer(I4B) :: is, isoln
    ! -- formats
    character(len=*), parameter :: fmtnocnvg = &
      "(1X,'Solution Group ', i0, ' did not converge for stress period ', i0, &
       &' and time step ', i0)"
    !
    ! -- output is suppressed during picard iterations, and the failed
    !    flag is cleared
    isuppress_output = sgp_rs_begin(picard, sim_control, this%mxiter)
    !
    ! -- Picard loop
    do while (sgp_rs_next_iteration(picard) /= 0)
      if (this%mxiter > 1) then
        write (iout, '(/a,i6/)') 'SOLUTION GROUP PICARD ITERATION: ', &
          picard%kpicard
      end if
      isgcnvg = picard%isgcnvg
      do is = 1, this%nsolutions
        isoln = this%idsolutions(is)
        sp => GetBaseSolutionFromList(basesolutionlist, isoln)
        call sp%sln_ca(isgcnvg, isuppress_output)
      end do
      picard%isgcnvg = isgcnvg
    end do
    !
    ! -- if a picard loop was used and the solution group converged
    !    then rerun the timestep and save the output.  Or if there
    !    is only one picard iteration, then do nothing as models
    !    are assumed to be explicitly coupled. A group that did not
    !    converge fails the time step.
    if (sgp_rs_finish(picard, sim_control) /= 0) then
      isuppress_output = 0
      do is = 1, this%nsolutions
        isoln = this%idsolutions(is)
        sp => GetBaseSolutionFromList(basesolutionlist, isoln)
        call sp%sln_ca(isgcnvg, isuppress_output)
      end do
    else if (picard%isgcnvg == 0) then
      write (iout, fmtnocnvg) this%id, kper, kstp
    end if
  end subroutine sgp_ca

  !> @brief Deallocate
  !<
  subroutine sgp_da(this)
    ! -- dummy
    class(SolutionGroupType) :: this
    !
    deallocate (this%id)
    deallocate (this%mxiter)
    deallocate (this%nsolutions)
    deallocate (this%idsolutions)
  end subroutine sgp_da

  !> @brief Allocate scalars
  !<
  subroutine allocate_scalars(this)
    ! -- dummy
    class(SolutionGroupType) :: this
    !
    allocate (this%id)
    allocate (this%mxiter)
    allocate (this%nsolutions)
    this%id = 0
    this%mxiter = 1
    this%nsolutions = 0
  end subroutine allocate_scalars

  !> @brief Add solution
  !<
  subroutine add_solution(this, isoln, sp)
    ! -- modules
    use ArrayHandlersModule, only: ExpandArray
    ! -- dummy
    class(SolutionGroupType) :: this
    integer(I4B), intent(in) :: isoln
    class(BaseSolutionType), pointer, intent(in) :: sp
    ! -- local
    integer(I4B) :: ipos
    !
    call ExpandArray(this%idsolutions)
    ipos = size(this%idsolutions)
    this%idsolutions(ipos) = isoln
    this%nsolutions = this%nsolutions + 1
  end subroutine add_solution

  function CastAsSolutionGroupClass(obj) result(res)
    implicit none
    ! -- dummy
    class(*), pointer, intent(inout) :: obj
    ! -- return
    class(SolutionGroupType), pointer :: res
    !
    res => null()
    if (.not. associated(obj)) return
    !
    select type (obj)
    class is (SolutionGroupType)
      res => obj
    end select
  end function CastAsSolutionGroupClass

  subroutine AddSolutionGroupToList(list, solutiongroup)
    implicit none
    ! -- dummy
    type(ListType), intent(inout) :: list
    type(SolutionGroupType), pointer, intent(inout) :: solutiongroup
    ! -- local
    class(*), pointer :: obj
    !
    obj => solutiongroup
    call list%Add(obj)
  end subroutine AddSolutionGroupToList

  function GetSolutionGroupFromList(list, idx) result(res)
    implicit none
    ! -- dummy
    type(ListType), intent(inout) :: list
    integer(I4B), intent(in) :: idx
    class(SolutionGroupType), pointer :: res
    ! -- local
    class(*), pointer :: obj
    !
    obj => list%GetItem(idx)
    res => CastAsSolutionGroupClass(obj)
  end function GetSolutionGroupFromList

end module SolutionGroupModule
