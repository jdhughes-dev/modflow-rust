!> @brief This module contains the BudgetModule
!!
!! New entries can be added for each time step, however, the same number of
!! entries must be provided, and they must be provided in the same order.  If not,
!! the module will terminate with an error.
!!
!! Maxsize is required as part of the df method and the arrays will be allocated
!! to maxsize.  If additional entries beyond maxsize are added, the arrays
!! will dynamically increase in size, however, to avoid allocation and copying,
!! it is best to set maxsize large enough up front.
!!
!! The entries, their names and labels, and their cumulative volumes and
!! rates are held by a Rust budget, which the BudgetType points to; the
!! BudgetType writes the text Rust returns to its output files.
!!
!<
module BudgetModule

  use iso_c_binding, only: c_int, c_double, c_char, c_ptr, c_null_ptr
  use KindModule, only: DP, I4B
  use SimModule, only: store_error, count_errors
  use ConstantsModule, only: LINELENGTH, LENBUDTXT, LENBUDROWLABEL, DZERO

  implicit none
  private
  public :: BudgetType
  public :: budget_cr
  public :: rate_accumulator
  public :: value_to_string
  public :: BudgetTermArgsType
  public :: budget_term_args

  !> @brief A budget term that Rust adds: the n rates it accumulates, if
  !! any, its budget text, and its row label, when labeled is 1
  type, bind(C) :: BudgetTermArgsType
    integer(c_int) :: n
    type(c_ptr) :: rate
    integer(c_int) :: labeled
    character(kind=c_char) :: text(LENBUDTXT)
    character(kind=c_char) :: rowlabel(LENBUDROWLABEL)
  end type BudgetTermArgsType

  interface
    subroutine budget_rs_rate_accumulator(n, flow, rin, rout) &
      bind(C, name='budget_rs_rate_accumulator')
      import :: c_int, c_double
      integer(c_int), value :: n
      real(c_double), dimension(*), intent(in) :: flow
      real(c_double), intent(out) :: rin, rout
    end subroutine budget_rs_rate_accumulator
    function budget_rs_new() result(b) bind(C, name='budget_rs_new')
      import :: c_ptr
      type(c_ptr) :: b
    end function budget_rs_new
    subroutine budget_rs_free(b) bind(C, name='budget_rs_free')
      import :: c_ptr
      type(c_ptr), value :: b
    end subroutine budget_rs_free
    subroutine budget_rs_define(b, maxsize, bdtype, lbdtype, bddim, lbddim, &
                                labeltitle, llabeltitle, bdzone, lbdzone) &
      bind(C, name='budget_rs_define')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: b
      integer(c_int), value :: maxsize, lbdtype, lbddim, llabeltitle, lbdzone
      character(kind=c_char), dimension(*), intent(in) :: bdtype, bddim, &
                                                          labeltitle, bdzone
    end subroutine budget_rs_define
    subroutine budget_rs_reset(b) bind(C, name='budget_rs_reset')
      import :: c_ptr
      type(c_ptr), value :: b
    end subroutine budget_rs_reset
    function budget_rs_add_entry(b, rin, rout, name, lname, rowlabel, &
                                 lrowlabel, buf, cap) result(n) &
      bind(C, name='budget_rs_add_entry')
      import :: c_ptr, c_int, c_double, c_char
      type(c_ptr), value :: b
      real(c_double), value :: rin, rout
      character(kind=c_char), dimension(*), intent(in) :: name, rowlabel
      integer(c_int), value :: lname, lrowlabel, cap
      character(kind=c_char), dimension(*), intent(inout) :: buf
      integer(c_int) :: n
    end function budget_rs_add_entry
    function budget_rs_nterms(b) result(n) bind(C, name='budget_rs_nterms')
      import :: c_ptr, c_int
      type(c_ptr), value :: b
      integer(c_int) :: n
    end function budget_rs_nterms
    subroutine budget_rs_finalize_step(b, delt) &
      bind(C, name='budget_rs_finalize_step')
      import :: c_ptr, c_double
      type(c_ptr), value :: b
      real(c_double), value :: delt
    end subroutine budget_rs_finalize_step
    function budget_rs_table(b, kstp, kper, buf, cap) result(n) &
      bind(C, name='budget_rs_table')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: b
      integer(c_int), value :: kstp, kper, cap
      character(kind=c_char), dimension(*), intent(inout) :: buf
      integer(c_int) :: n
    end function budget_rs_table
    function budget_rs_csv_header(b, buf, cap) result(n) &
      bind(C, name='budget_rs_csv_header')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: b
      integer(c_int), value :: cap
      character(kind=c_char), dimension(*), intent(inout) :: buf
      integer(c_int) :: n
    end function budget_rs_csv_header
    function budget_rs_csv_row(b, totim, buf, cap) result(n) &
      bind(C, name='budget_rs_csv_row')
      import :: c_ptr, c_int, c_double, c_char
      type(c_ptr), value :: b
      real(c_double), value :: totim
      integer(c_int), value :: cap
      character(kind=c_char), dimension(*), intent(inout) :: buf
      integer(c_int) :: n
    end function budget_rs_csv_row
  end interface

  !> @brief Derived type for the Budget object
  !!
  !! This derived type points to the Rust budget of a model and writes
  !! its table and csv output.
  !!
  !<
  type BudgetType
    type(c_ptr) :: rs = c_null_ptr !< Rust budget
    !
    ! -- csv output
    integer(I4B), pointer :: ibudcsv => null()
    integer(I4B), pointer :: icsvheader => null()

  contains
    procedure :: budget_df
    procedure :: budget_ot
    procedure :: budget_da
    procedure :: set_ibudcsv
    procedure :: reset
    procedure :: add_single_entry
    procedure :: add_multi_entry
    generic :: addentry => add_single_entry, add_multi_entry
    procedure :: finalize_step
    procedure :: writecsv
    ! -- private
    procedure :: allocate_scalars
    procedure, private :: write_csv_header
    procedure, private :: add_entry
  end type BudgetType

contains

  !> @brief Create a new budget object
  !!
  !!  Create a new budget object.
  !!
  !<
  subroutine budget_cr(this, name_model)
    ! -- dummy
    type(BudgetType), pointer :: this !< BudgetType object
    character(len=*), intent(in) :: name_model !< name of the model
    !
    ! -- Create the object
    allocate (this)
    !
    ! -- Allocate scalars
    call this%allocate_scalars(name_model)
  end subroutine budget_cr

  !> @brief Define information for this object
  !!
  !!  Allocate arrays and set member variables
  !!
  !<
  subroutine budget_df(this, maxsize, bdtype, bddim, labeltitle, bdzone)
    class(BudgetType) :: this !< BudgetType object
    integer(I4B), intent(in) :: maxsize !< maximum size of budget arrays
    character(len=*), optional :: bdtype !< type of budget, default is VOLUME
    character(len=*), optional :: bddim !< dimensions of terms, default is L**3
    character(len=*), optional :: labeltitle !< budget label, default is PACKAGE NAME
    character(len=*), optional :: bdzone !< corresponding zone, default is ENTIRE MODEL
    ! -- local
    character(len=LINELENGTH) :: t, d, l, z
    !
    t = 'VOLUME'
    if (present(bdtype)) t = bdtype
    d = 'L**3'
    if (present(bddim)) d = bddim
    l = 'PACKAGE NAME'
    if (present(labeltitle)) l = labeltitle
    z = 'ENTIRE MODEL'
    if (present(bdzone)) z = bdzone
    call budget_rs_define(this%rs, maxsize, t, len(t), d, len(d), l, len(l), &
                          z, len(z))
  end subroutine budget_df

  !> @brief Convert a number to a string
  !!
  !!  This is sometimes needed to avoid numbers that do not fit
  !!  correctly into a text string
  !!
  !<
  subroutine value_to_string(val, string, big, small)
    real(DP), intent(in) :: val !< value to convert
    character(len=*), intent(out) :: string !< string to fill
    real(DP), intent(in) :: big !< big value
    real(DP), intent(in) :: small !< small value
    real(DP) :: absval
    !
    absval = abs(val)
    if (val /= DZERO .and. (absval >= big .or. absval < small)) then
      if (absval >= 9.99995D99 .or. absval < 1.D-99) then
        ! -- if exponent has 3 digits, then need to explicitly use the ES
        !    format to force writing the E character. the upper bound
        !    accounts for values that round up to 1.0000E+100.
        write (string, '(es17.4E3)') val
      else
        write (string, '(1pe17.4)') val
      end if
    else
      ! -- value is within range where number looks good with F format
      write (string, '(f17.4)') val
    end if
  end subroutine value_to_string

  !> @brief Output the budget table
  !!
  !!  Write the budget table for the current set of budget
  !!  information.
  !!
  !<
  subroutine budget_ot(this, kstp, kper, iout)
    class(BudgetType) :: this !< BudgetType object
    integer(I4B), intent(in) :: kstp !< time step
    integer(I4B), intent(in) :: kper !< stress period
    integer(I4B), intent(in) :: iout !< output unit number
    ! -- local
    character(kind=c_char), dimension(:), allocatable :: buf
    integer(I4B) :: n
    !
    ! -- nothing to write without entries
    if (budget_rs_nterms(this%rs) <= 0) return
    !
    ! -- Write the table
    allocate (buf(1))
    n = budget_rs_table(this%rs, kstp, kper, buf, 0)
    deallocate (buf)
    allocate (buf(n))
    n = budget_rs_table(this%rs, kstp, kper, buf, n)
    call write_lines(iout, buf, n)
    !
    ! -- flush the file
    flush (iout)
  end subroutine budget_ot

  !> @brief Deallocate memory
  !!
  !!  Deallocate budget memory
  !!
  !<
  subroutine budget_da(this)
    class(BudgetType) :: this !< BudgetType object
    !
    call budget_rs_free(this%rs)
    this%rs = c_null_ptr
    deallocate (this%ibudcsv)
    deallocate (this%icsvheader)
  end subroutine budget_da

  !> @brief Reset the budget object
  !!
  !!  Reset the budget object in preparation for next set of entries
  !!
  !<
  subroutine reset(this)
    class(BudgetType) :: this !< BudgetType object
    !
    call budget_rs_reset(this%rs)
  end subroutine reset

  !> @brief Add an entry; an error is stored if its name does not match
  !! the entry at the same position of the budget written before
  !<
  subroutine add_entry(this, rin, rout, text, terminate, rowlabel)
    class(BudgetType) :: this !< BudgetType object
    real(DP), intent(in) :: rin !< inflow rate
    real(DP), intent(in) :: rout !< outflow rate
    character(len=*), intent(in) :: text !< name of the entry
    logical, intent(in) :: terminate !< stop at an error
    character(len=*), optional, intent(in) :: rowlabel !< row label
    ! -- local
    character(len=LINELENGTH) :: errmsg
    character(len=*), parameter :: fmtbuderr = &
      &"('Error in MODFLOW 6.', 'Entries do not match: ', (a), (a) )"
    character(len=LENBUDTXT) :: expected
    integer(I4B) :: n
    !
    expected = ''
    if (present(rowlabel)) then
      n = budget_rs_add_entry(this%rs, rin, rout, text, len(text), rowlabel, &
                              len(rowlabel), expected, len(expected))
    else
      n = budget_rs_add_entry(this%rs, rin, rout, text, len(text), text, -1, &
                              expected, len(expected))
    end if
    if (n >= 0) then
      write (errmsg, fmtbuderr) expected(1:n), trim(adjustl(text))
      call store_error(errmsg, terminate=terminate)
    end if
  end subroutine add_entry

  !> @brief Add a single row of information
  !!
  !!  Add information corresponding to one row in the budget table
  !!    rin the inflow rate
  !!    rout is the outflow rate
  !!    delt is the time step length
  !!    text is the name of the entry
  !!    isupress_accumulate is an optional flag.  If specified as 1, then
  !!      the volume is NOT added to the accumulators on vbvl(1, :) and vbvl(2, :).
  !!    rowlabel is a LENBUDROWLABEL character text entry that is written to the
  !!      right of the table.  It can be used for adding package names to budget
  !!      entries.
  !!
  !<
  subroutine add_single_entry(this, rin, rout, delt, text, &
                              isupress_accumulate, rowlabel)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    real(DP), intent(in) :: rin !< inflow rate
    real(DP), intent(in) :: rout !< outflow rate
    real(DP), intent(in) :: delt !< time step length
    character(len=LENBUDTXT), intent(in) :: text !< name of the entry
    integer(I4B), optional, intent(in) :: isupress_accumulate !< accumulate flag
    character(len=*), optional, intent(in) :: rowlabel !< row label
    !
    call this%add_entry(rin, rout, text, .true., rowlabel)
  end subroutine add_single_entry

  !> @brief Add multiple rows of information
  !!
  !!  Add information corresponding to one multiple rows in the budget table
  !!    budterm is an array with inflow in column 1 and outflow in column 2
  !!    delt is the time step length
  !!    budtxt is the name of the entries.  It should have one entry for each
  !!      row in budterm
  !!    isupress_accumulate is an optional flag.  If specified as 1, then
  !!      the volume is NOT added to the accumulators on vbvl(1, :) and vbvl(2, :).
  !!    rowlabel is a LENBUDROWLABEL character text entry that is written to the
  !!      right of the table.  It can be used for adding package names to budget
  !!      entries. For multiple entries, the same rowlabel is used for each entry.
  !!
  !<
  subroutine add_multi_entry(this, budterm, delt, budtxt, &
                             isupress_accumulate, rowlabel)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    real(DP), dimension(:, :), intent(in) :: budterm !< array of budget terms
    real(DP), intent(in) :: delt !< time step length
    character(len=LENBUDTXT), dimension(:), intent(in) :: budtxt !< name of the entries
    integer(I4B), optional, intent(in) :: isupress_accumulate !< suppress accumulate
    character(len=*), optional, intent(in) :: rowlabel !< row label
    ! -- local
    integer(I4B) :: i
    !
    ! -- Process each of the multi-entry budget terms
    do i = 1, size(budtxt)
      call this%add_entry(budterm(1, i), budterm(2, i), budtxt(i), .false., &
                          rowlabel)
    end do
    !
    ! -- Check for errors
    if (count_errors() > 0) then
      call store_error('Could not add multi-entry', terminate=.TRUE.)
    end if
  end subroutine add_multi_entry

  !> @brief Update accumulators
  !!
  !! This must be called before any output is written
  !! in order to update the cumulative volumes.
  !<
  subroutine finalize_step(this, delt)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    real(DP), intent(in) :: delt
    !
    call budget_rs_finalize_step(this%rs, delt)
  end subroutine finalize_step

  !> @brief allocate scalar variables
  !!
  !!  Allocate scalar variables of this budget object
  !!
  !<
  subroutine allocate_scalars(this, name_model)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    character(len=*), intent(in) :: name_model !< name of the model
    !
    this%rs = budget_rs_new()
    allocate (this%ibudcsv)
    allocate (this%icsvheader)
    this%ibudcsv = 0
    this%icsvheader = 0
  end subroutine allocate_scalars

  !> @brief Rate accumulator subroutine
  !!
  !!  Routing for tallying inflows and outflows of an array
  !!
  !<
  subroutine rate_accumulator(flow, rin, rout)
    ! -- dummy
    real(DP), dimension(:), contiguous, intent(in) :: flow !< array of flows
    real(DP), intent(out) :: rin !< calculated sum of inflows
    real(DP), intent(out) :: rout !< calculated sum of outflows
    !
    call budget_rs_rate_accumulator(size(flow), flow, rin, rout)
  end subroutine rate_accumulator

  !> @brief Set unit number for csv output file
  !!
  !!  This routine can be used to activate csv output
  !!  by passing in a valid unit number opened for output
  !!
  !<
  subroutine set_ibudcsv(this, ibudcsv)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    integer(I4B), intent(in) :: ibudcsv !< unit number for csv budget output
    this%ibudcsv = ibudcsv
  end subroutine set_ibudcsv

  !> @brief Write csv output
  !!
  !!  This routine will write a row of output to the
  !!  csv file, if it is available for output.  Upon first
  !!  call, it will write the csv header.
  !!
  !<
  subroutine writecsv(this, totim)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    real(DP), intent(in) :: totim !< time corresponding to this data
    ! -- local
    character(kind=c_char), dimension(:), allocatable :: buf
    integer(I4B) :: n
    !
    if (this%ibudcsv > 0) then
      ! -- write header
      if (this%icsvheader == 0) then
        call this%write_csv_header()
        this%icsvheader = 1
      end if
      !
      ! -- write the time, the rates, and their totals and percent difference
      allocate (buf(1))
      n = budget_rs_csv_row(this%rs, totim, buf, 0)
      deallocate (buf)
      allocate (buf(n))
      n = budget_rs_csv_row(this%rs, totim, buf, n)
      call write_lines(this%ibudcsv, buf, n)
      !
      ! -- flush the file
      flush (this%ibudcsv)
    end if
  end subroutine writecsv

  !> @brief Write csv header
  !!
  !!  This routine will write the csv header based on the
  !!  names of the entries
  !!
  !<
  subroutine write_csv_header(this)
    ! -- dummy
    class(BudgetType) :: this !< BudgetType object
    ! -- local
    character(kind=c_char), dimension(:), allocatable :: buf
    integer(I4B) :: n
    !
    allocate (buf(1))
    n = budget_rs_csv_header(this%rs, buf, 0)
    deallocate (buf)
    allocate (buf(n))
    n = budget_rs_csv_header(this%rs, buf, n)
    call write_lines(this%ibudcsv, buf, n)
  end subroutine write_csv_header

  !> @brief Write text whose lines are separated by newlines, one record each
  !<
  subroutine write_lines(iu, buf, n)
    integer(I4B), intent(in) :: iu !< output unit
    character(kind=c_char), dimension(:), intent(in) :: buf !< text
    integer(I4B), intent(in) :: n !< length of the text
    ! -- local
    integer(I4B) :: i, istart
    !
    istart = 1
    do i = 1, n + 1
      if (i > n) then
        write (iu, '(*(a))') buf(istart:n)
      else if (buf(i) == achar(10)) then
        write (iu, '(*(a))') buf(istart:i - 1)
        istart = i + 1
      end if
    end do
  end subroutine write_lines

  !> @brief The budget term with budget text text, row label rowlabel,
  !! if present, and the n rates at rate, if present
  !<
  function budget_term_args(text, rowlabel, n, rate) result(t)
    character(len=*), intent(in) :: text !< budget text
    character(len=*), optional, intent(in) :: rowlabel !< row label
    integer(I4B), optional, intent(in) :: n !< number of rates
    type(c_ptr), optional, intent(in) :: rate !< rates
    type(BudgetTermArgsType) :: t
    character(len=LENBUDTXT) :: ctext
    character(len=LENBUDROWLABEL) :: clabel
    integer(I4B) :: j
    !
    t%n = 0
    t%rate = c_null_ptr
    if (present(n)) t%n = n
    if (present(rate)) t%rate = rate
    t%labeled = 0
    clabel = ''
    if (present(rowlabel)) then
      t%labeled = 1
      clabel = rowlabel
    end if
    ctext = text
    do j = 1, LENBUDTXT
      t%text(j) = ctext(j:j)
    end do
    do j = 1, LENBUDROWLABEL
      t%rowlabel(j) = clabel(j:j)
    end do
  end function budget_term_args

end module BudgetModule
