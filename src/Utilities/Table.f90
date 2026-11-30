! Comprehensive table object that stores all of the
! intercell flows, and the inflows and the outflows for
! an advanced package.
!
! The table is formatted in Rust (rust/src/utilities/table.rs), which hands
! each record back to write_record to be written to the table's unit.
module TableModule

  use iso_c_binding, only: c_int, c_long_long, c_double, c_char, c_ptr, &
                           c_funptr, c_funloc, c_null_ptr, c_associated, &
                           c_f_pointer
  use KindModule, only: I4B, I8B, DP
  use ConstantsModule, only: LINELENGTH, LENBUDTXT
  use SimModule, only: store_error
  use SimVariablesModule, only: errmsg

  implicit none

  public :: TableType
  public :: table_cr

  type :: TableType
    !
    ! -- name, title, and number of table terms
    character(len=LENBUDTXT) :: name
    character(len=LINELENGTH) :: title
    integer(I4B), pointer :: ntableterm => null()
    type(c_ptr) :: rs = c_null_ptr !< table in Rust

  contains

    procedure :: table_df
    procedure :: table_da
    procedure :: initialize_column
    procedure :: line_to_columns
    procedure :: finalize_table
    procedure :: set_maxbound
    procedure :: set_kstpkper
    procedure :: set_title
    procedure :: set_iout
    procedure :: print_list_entry
    procedure :: print_separator

    procedure, private :: add_error

    generic, public :: add_term => add_integer, add_long_integer, &
      add_real, add_string
    procedure, private :: add_integer, add_long_integer, add_real, add_string

  end type TableType

  interface
    function table_rs_new(title, ltitle, maxbound, ntableterm, iout, &
                          transient, lineseparator, sep, finalize, write) &
      result(h) bind(C, name='table_rs_new')
      import :: c_int, c_char, c_ptr, c_funptr
      character(kind=c_char), dimension(*), intent(in) :: title
      integer(c_int), value :: ltitle, maxbound, ntableterm, iout
      integer(c_int), value :: transient, lineseparator, finalize
      character(kind=c_char), value :: sep
      type(c_funptr), value :: write
      type(c_ptr) :: h
    end function table_rs_new
    subroutine table_rs_destroy(h) bind(C, name='table_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine table_rs_destroy
    function table_rs_initialize_column(h, s, len, width, alignment) &
      result(icol) bind(C, name='table_rs_initialize_column')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: s
      integer(c_int), value :: len, width, alignment
      integer(c_int) :: icol
    end function table_rs_initialize_column
    function table_rs_add_integer(h, ival) result(icol) &
      bind(C, name='table_rs_add_integer')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: ival
      integer(c_int) :: icol
    end function table_rs_add_integer
    function table_rs_add_long_integer(h, ival) result(icol) &
      bind(C, name='table_rs_add_long_integer')
      import :: c_ptr, c_int, c_long_long
      type(c_ptr), value :: h
      integer(c_long_long), value :: ival
      integer(c_int) :: icol
    end function table_rs_add_long_integer
    function table_rs_add_real(h, rval) result(icol) &
      bind(C, name='table_rs_add_real')
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h
      real(c_double), value :: rval
      integer(c_int) :: icol
    end function table_rs_add_real
    function table_rs_add_string(h, s, len) result(icol) &
      bind(C, name='table_rs_add_string')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: s
      integer(c_int), value :: len
      integer(c_int) :: icol
    end function table_rs_add_string
    function table_rs_line_to_columns(h, s, len) result(icol) &
      bind(C, name='table_rs_line_to_columns')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: s
      integer(c_int), value :: len
      integer(c_int) :: icol
    end function table_rs_line_to_columns
    subroutine table_rs_finalize_table(h) &
      bind(C, name='table_rs_finalize_table')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine table_rs_finalize_table
    subroutine table_rs_print_separator(h, iextra) &
      bind(C, name='table_rs_print_separator')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: iextra
    end subroutine table_rs_print_separator
    subroutine table_rs_set_maxbound(h, maxbound) &
      bind(C, name='table_rs_set_maxbound')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: maxbound
    end subroutine table_rs_set_maxbound
    subroutine table_rs_set_kstpkper(h, kstp, kper) &
      bind(C, name='table_rs_set_kstpkper')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: kstp, kper
    end subroutine table_rs_set_kstpkper
    subroutine table_rs_set_title(h, s, len) bind(C, name='table_rs_set_title')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: s
      integer(c_int), value :: len
    end subroutine table_rs_set_title
    subroutine table_rs_set_iout(h, iout) bind(C, name='table_rs_set_iout')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: iout
    end subroutine table_rs_set_iout
  end interface

contains

  !< @brief Create a new table object
  !<
  subroutine table_cr(this, name, title)
    ! -- dummy
    type(TableType), pointer :: this
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: title
    !
    ! -- check if table already associated and reset if necessary
    if (associated(this)) then
      call this%table_da()
      deallocate (this)
      nullify (this)
    end if
    !
    ! -- Create the object
    allocate (this)
    !
    ! -- initialize variables
    this%name = name
    this%title = title
  end subroutine table_cr

  !< @brief Define the new table object
  !<
  subroutine table_df(this, maxbound, ntableterm, iout, transient, &
                      lineseparator, separator, finalize)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: maxbound
    integer(I4B), intent(in) :: ntableterm
    integer(I4B), intent(in) :: iout
    logical, intent(in), optional :: transient
    logical, intent(in), optional :: lineseparator
    character(len=1), intent(in), optional :: separator
    logical, intent(in), optional :: finalize
    ! -- local
    integer(I4B) :: itransient, ilinesep, ifinalize
    character(len=1) :: sep
    !
    itransient = 0
    if (present(transient)) then
      if (transient) itransient = 1
    end if
    ilinesep = 1
    if (present(lineseparator)) then
      if (.not. lineseparator) ilinesep = 0
    end if
    sep = ' '
    if (present(separator)) sep = separator
    ifinalize = 1
    if (present(finalize)) then
      if (.not. finalize) ifinalize = 0
    end if
    !
    allocate (this%ntableterm)
    this%ntableterm = ntableterm
    this%rs = table_rs_new(this%title, len(this%title), maxbound, &
                           ntableterm, iout, itransient, ilinesep, sep, &
                           ifinalize, c_funloc(write_record))
  end subroutine table_df

  !< @brief Initialize data for a column
  !<
  subroutine initialize_column(this, text, width, alignment)
    ! -- modules
    use ConstantsModule, only: TABCENTER
    ! -- dummy
    class(TableType) :: this
    character(len=*), intent(in) :: text !< column header text
    integer(I4B), intent(in) :: width !< column width
    integer(I4B), intent(in), optional :: alignment !< column alignment
    ! -- local
    integer(I4B) :: ialign
    integer(I4B) :: icol
    !
    if (present(alignment)) then
      ialign = alignment
    else
      ialign = TABCENTER
    end if
    !
    icol = table_rs_initialize_column(this%rs, text, len(text), width, ialign)
    if (icol > 0) then
      write (errmsg, '(a,a,a,i0,a,1x,a,1x,a,a,a,1x,i0,1x,a)') &
        'Trying to add column "', trim(adjustl(text)), '" (', &
        icol, ') in the', trim(adjustl(this%name)), 'table ("', &
        trim(adjustl(this%title)), '") that only has', this%ntableterm, &
        'columns.'
      call store_error(errmsg, terminate=.TRUE.)
    end if
  end subroutine initialize_column

  !< @brief Write a table record from Rust to unit iout
  !!
  !! Kind 0 writes the line, 1 a blank line and the line, 2 two blank
  !! lines, and 3 flushes the unit.
  !<
  subroutine write_record(iout, ikind, line, nchar) bind(C)
    ! -- dummy
    integer(c_int), value :: iout !< unit
    integer(c_int), value :: ikind !< kind of record
    type(c_ptr), value :: line !< record text
    integer(c_int), value :: nchar !< number of characters
    ! -- local
    character(kind=c_char), pointer :: chars(:)
    character(len=nchar) :: s
    integer(I4B) :: i
    !
    if (nchar > 0) then
      call c_f_pointer(line, chars, [nchar])
      do i = 1, nchar
        s(i:i) = chars(i)
      end do
    end if
    select case (ikind)
    case (0)
      write (iout, '(1x,a)') s
    case (1)
      write (iout, '(/,1x,a)') s
    case (2)
      write (iout, '(/)')
    case (3)
      flush (iout)
    end select
  end subroutine write_record

  !< @brief Public method to finalize the table
  !<
  subroutine finalize_table(this)
    ! -- dummy
    class(TableType) :: this
    !
    call table_rs_finalize_table(this%rs)
  end subroutine finalize_table

  !< @brief deallocate
  !<
  subroutine table_da(this)
    ! -- dummy
    class(TableType) :: this
    !
    if (c_associated(this%rs)) call table_rs_destroy(this%rs)
    this%rs = c_null_ptr
    deallocate (this%ntableterm)
  end subroutine table_da

  !< @brief convert a line to the correct number of columns
  !<
  subroutine line_to_columns(this, line)
    ! -- dummy
    class(TableType) :: this
    character(len=LINELENGTH), intent(in) :: line
    !
    call this%add_error(table_rs_line_to_columns(this%rs, line, len(line)))
  end subroutine line_to_columns

  !< @brief evaluate if error condition occurs when adding data to dataline
  !<
  subroutine add_error(this, icol)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: icol !< column added, or 0
    !
    if (icol > 0) then
      write (errmsg, '(a,1x,i0,5(1x,a),1x,i0,1x,a)') &
        'Trying to add data to column ', icol, 'in the', &
        trim(adjustl(this%name)), 'table (', trim(adjustl(this%title)), &
        ') that only has', this%ntableterm, 'columns.'
      call store_error(errmsg, terminate=.TRUE.)
    end if
  end subroutine add_error

  !< @brief add integer value to the dataline
  !<
  subroutine add_integer(this, ival)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: ival
    !
    call this%add_error(table_rs_add_integer(this%rs, ival))
  end subroutine add_integer

  !< @brief add long integer value to the dataline
  !<
  subroutine add_long_integer(this, long_ival)
    ! -- dummy
    class(TableType) :: this
    integer(I8B), intent(in) :: long_ival
    !
    call this%add_error(table_rs_add_long_integer(this%rs, long_ival))
  end subroutine add_long_integer

  !< @brief add real value to the dataline
  !<
  subroutine add_real(this, rval)
    ! -- dummy
    class(TableType) :: this
    real(DP), intent(in) :: rval
    !
    call this%add_error(table_rs_add_real(this%rs, rval))
  end subroutine add_real

  !< @brief add string value to the dataline
  !<
  subroutine add_string(this, cval)
    ! -- dummy
    class(TableType) :: this
    character(len=*) :: cval
    !
    call this%add_error(table_rs_add_string(this%rs, cval, len(cval)))
  end subroutine add_string

  !< @brief reset maxbound
  !<
  subroutine set_maxbound(this, maxbound)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: maxbound
    !
    call table_rs_set_maxbound(this%rs, maxbound)
  end subroutine set_maxbound

  !< @brief reset kstp and kper
  !<
  subroutine set_kstpkper(this, kstp, kper)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: kstp
    integer(I4B), intent(in) :: kper
    !
    call table_rs_set_kstpkper(this%rs, kstp, kper)
  end subroutine set_kstpkper

  !< @brief reset title
  !<
  subroutine set_title(this, title)
    ! -- dummy
    class(TableType) :: this
    character(len=*), intent(in) :: title
    !
    this%title = title
    if (c_associated(this%rs)) &
      call table_rs_set_title(this%rs, this%title, len(this%title))
  end subroutine set_title

  !< @brief reset iout
  !<
  subroutine set_iout(this, iout)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: iout
    !
    call table_rs_set_iout(this%rs, iout)
  end subroutine set_iout

  !< @brief print list entry
  !<
  subroutine print_list_entry(this, i, nodestr, q, bname)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), intent(in) :: i
    character(len=*), intent(in) :: nodestr
    real(DP), intent(in) :: q
    character(len=*), intent(in) :: bname
    !
    call this%add_term(i)
    call this%add_term(nodestr)
    call this%add_term(q)
    if (this%ntableterm > 3) then
      call this%add_term(bname)
    end if
  end subroutine print_list_entry

  !< @brief print separator
  !<
  subroutine print_separator(this, iextralines)
    ! -- dummy
    class(TableType) :: this
    integer(I4B), optional :: iextralines
    ! -- local
    integer(I4B) :: iextra
    !
    if (present(iextralines)) then
      iextra = iextralines
    else
      iextra = 0
    end if
    call table_rs_print_separator(this%rs, iextra)
  end subroutine print_separator

end module TableModule
