!> @brief Binary grid file reader.
!!
!! The header is read and indexed in Rust
!! (rust/src/utilities/grid_file_reader.rs).
!<
module GridFileReaderModule

  use iso_c_binding, only: c_ptr, c_int, c_int64_t, c_char, c_funptr, &
                           c_funloc, c_null_ptr, c_associated
  use KindModule
  use SimModule, only: store_error, store_error_unit
  use SimVariablesModule, only: errmsg
  use ConstantsModule, only: LINELENGTH
  use InputOutputModule, only: urword
  use BinaryFileReaderModule, only: bfr_read_bytes, bfr_unit_pos, &
                                    bfr_unit_seek, bfr_unit_rewind

  implicit none

  public :: GridFileReaderType

  integer(I4B), parameter :: TYP_INT = 1 !< integer variable type
  integer(I4B), parameter :: TYP_DBL = 2 !< double precision variable type
  integer(I4B), parameter :: TYP_CHR = 3 !< character variable type

  type :: GridFileReaderType
    private
    integer(I4B), public :: inunit !< file unit
    ! header
    character(len=10), public :: grid_type !< DIS, DISV, DISU, etc
    integer(I4B), public :: version !< binary grid file format version
    character(len=10), allocatable, public :: names(:) !< variable names
    type(c_ptr) :: rs = c_null_ptr !< header and index in Rust
  contains
    procedure, public :: initialize
    procedure, public :: finalize
    procedure, public :: has_variable
    procedure, private :: lookup
    ! scalar read functions
    procedure, public :: read_int
    procedure, public :: read_dbl
    procedure, public :: read_grid_shape
    ! array read functions (allocate and return)
    procedure, public :: read_int_1d
    procedure, public :: read_dbl_1d
    procedure, public :: read_charstr
    ! array read subroutines (populate preallocated)
    procedure, public :: read_int_1d_into
    procedure, public :: read_dbl_1d_into
    procedure, public :: read_charstr_into
  end type GridFileReaderType

  interface
    function gfr_rs_new(read, pos, seek, rewind) result(h) &
      bind(C, name='gfr_rs_new')
      import :: c_ptr, c_funptr
      type(c_funptr), value :: read, pos, seek, rewind
      type(c_ptr) :: h
    end function gfr_rs_new
    subroutine gfr_rs_destroy(h) bind(C, name='gfr_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine gfr_rs_destroy
    function gfr_rs_read_header(h, iu, int_word, nfound) result(istat) &
      bind(C, name='gfr_rs_read_header')
      import :: c_ptr, c_int, c_funptr
      type(c_ptr), value :: h
      integer(c_int), value :: iu
      type(c_funptr), value :: int_word
      integer(c_int), intent(out) :: nfound
      integer(c_int) :: istat
    end function gfr_rs_read_header
    subroutine gfr_rs_found(h, word) bind(C, name='gfr_rs_found')
      import :: c_ptr, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(out) :: word
    end subroutine gfr_rs_found
    subroutine gfr_rs_meta(h, grid_type, version, ntxt) &
      bind(C, name='gfr_rs_meta')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(out) :: grid_type
      integer(c_int), intent(out) :: version, ntxt
    end subroutine gfr_rs_meta
    subroutine gfr_rs_name(h, ivar, name) bind(C, name='gfr_rs_name')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      integer(c_int), value :: ivar
      character(kind=c_char), dimension(*), intent(out) :: name
    end subroutine gfr_rs_name
    function gfr_rs_lookup(h, name, n) result(ivar) &
      bind(C, name='gfr_rs_lookup')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: name
      integer(c_int), value :: n
      integer(c_int) :: ivar
    end function gfr_rs_lookup
    subroutine gfr_rs_var(h, ivar, ndim, typ, pos, nvals) &
      bind(C, name='gfr_rs_var')
      import :: c_ptr, c_int, c_int64_t
      type(c_ptr), value :: h
      integer(c_int), value :: ivar
      integer(c_int), intent(out) :: ndim, typ, nvals
      integer(c_int64_t), intent(out) :: pos
    end subroutine gfr_rs_var
  end interface

contains

  !> @brief Initialize the grid file reader.
  subroutine initialize(this, iu)
    class(GridFileReaderType) :: this
    integer(I4B), intent(in) :: iu
    ! local
    character(len=:), allocatable :: found
    integer(c_int) :: nfound, version, ntxt
    integer(I4B) :: ivar

    this%inunit = iu
    if (c_associated(this%rs)) call gfr_rs_destroy(this%rs)
    this%rs = gfr_rs_new(c_funloc(bfr_read_bytes), c_funloc(bfr_unit_pos), &
                         c_funloc(bfr_unit_seek), c_funloc(bfr_unit_rewind))
    if (gfr_rs_read_header(this%rs, iu, c_funloc(gfr_int_word), &
                           nfound) /= 0) then
      allocate (character(len=nfound) :: found)
      call gfr_rs_found(this%rs, found)
      call store_error('Binary grid file must begin with "GRID". '//&
                       &'Found: '//found)
      call store_error_unit(this%inunit)
    end if
    call gfr_rs_meta(this%rs, this%grid_type, version, ntxt)
    this%version = version
    if (allocated(this%names)) deallocate (this%names)
    allocate (this%names(ntxt))
    do ivar = 1, ntxt
      call gfr_rs_name(this%rs, ivar, this%names(ivar))
    end do

  end subroutine initialize

  !> @brief Finalize the grid file reader.
  subroutine finalize(this)
    class(GridFileReaderType) :: this

    close (this%inunit)
    if (allocated(this%names)) deallocate (this%names)
    if (c_associated(this%rs)) call gfr_rs_destroy(this%rs)
    this%rs = c_null_ptr

  end subroutine finalize

  !> @brief Look up a variable and check its rank and type.
  !!
  !! Returns the position and number of values of the variable. Terminates
  !! with an error if the variable does not exist or does not have the
  !! expected rank and type. Internal use only.
  !<
  subroutine lookup(this, name, ndim, typ, desc, pos, nvals)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer(I4B), intent(in) :: ndim !< expected number of dims
    integer(I4B), intent(in) :: typ !< expected type
    character(len=*), intent(in) :: desc !< expected kind, for error messages
    integer(I8B), intent(out) :: pos !< position of the values
    integer(I4B), intent(out) :: nvals !< number of values of an array
    ! local
    integer(I4B) :: ivar
    integer(c_int) :: vndim, vtyp, n

    ivar = gfr_rs_lookup(this%rs, name, len(name))
    if (ivar == 0) then
      write (errmsg, '(a)') 'Variable '//trim(name)//' not found'
      call store_error(errmsg, terminate=.TRUE.)
    end if
    call gfr_rs_var(this%rs, ivar, vndim, vtyp, pos, n)
    nvals = n
    if (vndim /= ndim .or. vtyp /= typ) then
      write (errmsg, '(a)') 'Variable '//trim(name)//' is not '//desc
      call store_error(errmsg, terminate=.TRUE.)
    end if
  end subroutine lookup

  !> @brief Read an integer scalar from a grid file.
  function read_int(this, name) result(v)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer(I4B) :: v
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 0, TYP_INT, 'an integer scalar', pos, nvals)
    read (this%inunit, pos=pos) v
    rewind (this%inunit)
  end function read_int

  !> @brief Read a double precision scalar from a grid file.
  function read_dbl(this, name) result(v)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    real(DP) :: v
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 0, TYP_DBL, 'a double precision scalar', pos, nvals)
    read (this%inunit, pos=pos) v
    rewind (this%inunit)
  end function read_dbl

  !> @brief Read a 1D integer array from a grid file.
  !!
  !! Allocates and returns a new array containing the data.
  !<
  function read_int_1d(this, name) result(v)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer(I4B), allocatable :: v(:)
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 1, TYP_INT, 'a 1D integer array', pos, nvals)
    allocate (v(nvals))
    read (this%inunit, pos=pos) v
    rewind (this%inunit)
  end function read_int_1d

  !> @brief Read a 1D integer array into a preallocated array.
  !!
  !! Populates a preallocated array. Array must already be allocated to the
  !! correct size. This version is compatible with both allocatable arrays and
  !! memory-manager-allocated pointer targets.
  !<
  subroutine read_int_1d_into(this, name, v)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer(I4B), dimension(:), intent(inout) :: v
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 1, TYP_INT, 'a 1D integer array', pos, nvals)
    if (size(v) /= nvals) then
      write (errmsg, '(a,i0,a,i0)') &
        'Array size mismatch for '//trim(name)//': expected ', &
        nvals, ', got ', size(v)
      call store_error(errmsg, terminate=.TRUE.)
    end if
    read (this%inunit, pos=pos) v
    rewind (this%inunit)
  end subroutine read_int_1d_into

  !> @brief Read a 1D double array from a grid file.
  !!
  !! Allocates and returns a new array containing the data.
  !<
  function read_dbl_1d(this, name) result(v)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    real(DP), allocatable :: v(:)
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 1, TYP_DBL, 'a 1D double array', pos, nvals)
    allocate (v(nvals))
    read (this%inunit, pos=pos) v
    rewind (this%inunit)
  end function read_dbl_1d

  !> @brief Read a 1D double array into a preallocated array.
  !!
  !! Populates a preallocated array. Array must already be allocated to the
  !! correct size. This version is compatible with both allocatable arrays and
  !! memory-manager-allocated pointer targets.
  !<
  subroutine read_dbl_1d_into(this, name, v)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    real(DP), dimension(:), intent(inout) :: v
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 1, TYP_DBL, 'a 1D double array', pos, nvals)
    if (size(v) /= nvals) then
      write (errmsg, '(a,i0,a,i0)') &
        'Array size mismatch for '//trim(name)//': expected ', &
        nvals, ', got ', size(v)
      call store_error(errmsg, terminate=.TRUE.)
    end if
    read (this%inunit, pos=pos) v
    rewind (this%inunit)
  end subroutine read_dbl_1d_into

  !> @brief Read a character string from a grid file.
  !!
  !! Allocates and returns a new character string containing the data.
  !<
  function read_charstr(this, name) result(charstr)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    character(len=:), allocatable :: charstr
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 1, TYP_CHR, 'a character array', pos, nvals)
    allocate (character(nvals) :: charstr)
    read (this%inunit, pos=pos) charstr
    rewind (this%inunit)
  end function read_charstr

  !> @brief Read a character string into a preallocated string.
  !!
  !! Populates a preallocated character string. If the string is not allocated
  !! or is the wrong length, it will be (re)allocated to the correct length.
  !<
  subroutine read_charstr_into(this, name, charstr)
    class(GridFileReaderType), intent(inout) :: this
    character(len=*), intent(in) :: name
    character(len=:), allocatable, intent(inout) :: charstr
    ! local
    integer(I8B) :: pos
    integer(I4B) :: nvals

    call this%lookup(name, 1, TYP_CHR, 'a character array', pos, nvals)
    if (allocated(charstr)) then
      if (len(charstr) /= nvals) deallocate (charstr)
    end if
    if (.not. allocated(charstr)) allocate (character(nvals) :: charstr)
    read (this%inunit, pos=pos) charstr
    rewind (this%inunit)
  end subroutine read_charstr_into

  !> @brief Read the grid shape from a grid file.
  function read_grid_shape(this) result(v)
    ! dummy
    class(GridFileReaderType) :: this
    integer(I4B), allocatable :: v(:)

    select case (this%grid_type)
    case ("DIS")
      allocate (v(3))
      v(1) = this%read_int("NLAY")
      v(2) = this%read_int("NROW")
      v(3) = this%read_int("NCOL")
    case ("DISV")
      allocate (v(2))
      v(1) = this%read_int("NLAY")
      v(2) = this%read_int("NCPL")
    case ("DISU")
      allocate (v(1))
      v(1) = this%read_int("NODES")
    case ("DIS2D")
      allocate (v(2))
      v(1) = this%read_int("NROW")
      v(2) = this%read_int("NCOL")
    case ("DISV2D")
      allocate (v(1))
      v(1) = this%read_int("NODES")
    case ("DISV1D")
      allocate (v(1))
      v(1) = this%read_int("NCELLS")
    end select

  end function read_grid_shape

  !> @brief Check whether the grid file contains a variable.
  function has_variable(this, name) result(has)
    class(GridFileReaderType) :: this
    character(len=*), intent(in) :: name
    logical(LGP) :: has

    has = gfr_rs_lookup(this%rs, name, len(name)) /= 0
  end function has_variable

  !> @brief Convert the integer word of a header line at column icol
  function gfr_int_word(line, n, icol) result(ival) bind(C)
    character(kind=c_char), dimension(*), intent(in) :: line !< header line
    integer(c_int), value :: n !< length of the line
    integer(c_int), intent(inout) :: icol !< column of the word
    integer(c_int) :: ival
    ! local
    character(len=n) :: s
    integer(I4B) :: i, lloc, istart, istop, iv
    real(DP) :: rval

    do i = 1, n
      s(i:i) = line(i)
    end do
    lloc = icol
    iv = 0
    call urword(s, lloc, istart, istop, 2, iv, rval, 0, 0)
    icol = lloc
    ival = iv
  end function gfr_int_word

end module GridFileReaderModule
