!> @brief Budget file reader module.
!!
!! Records are read and the terms of a time step found in Rust
!! (rust/src/utilities/budget_file_reader.rs).
!<
module BudgetFileReaderModule

  use iso_c_binding, only: c_int, c_funloc, c_null_ptr, c_associated
  use KindModule
  use SimModule, only: store_error, store_error_unit
  use ConstantsModule, only: LINELENGTH, LENHUGELINE
  use BinaryFileReaderModule, only: BinaryFileReaderType, &
                                    BinaryFileHeaderType, HeaderC, &
                                    set_base_header, bfr_read_bytes, &
                                    bfr_unit_pos, bfr_unit_seek, &
                                    bfr_unit_rewind, bfr_write_line, &
                                    bfr_rs_new, bfr_rs_destroy, &
                                    bfr_rs_read_header, bfr_rs_read_record, &
                                    bfr_rs_initialize, bfr_rs_counts, &
                                    bfr_rs_array_len, bfr_rs_copy_f64, &
                                    bfr_rs_copy_i32, bfr_rs_copy_text

  implicit none

  private
  public :: BudgetFileReaderType, BudgetFileHeaderType

  integer(I4B), parameter :: KIND_BUDGET = 2 !< budget file reader in Rust
  ! -- what a record read, and the arrays copied for it
  integer(I4B), parameter :: READ_FLOWJA = 1
  integer(I4B), parameter :: READ_FLOW = 2
  integer(I4B), parameter :: READ_LIST = 3
  integer(I4B), parameter :: SYNC_TERMS = 9 !< the terms of a time step
  ! -- arrays in Rust
  integer(I4B), parameter :: A_FLOWJA = 2, A_FLOW = 3, A_AUXVAR = 4, &
                             A_NODESRC = 5, A_NODEDST = 6, A_IMETH = 7, &
                             A_NAUX = 8
  integer(I4B), parameter :: T_BUDTXT = 1, T_DSTPACKAGE = 2, T_AUXTXT = 3, &
                             T_HEADER_AUXTXT = 4

  type, extends(BinaryFileHeaderType) :: BudgetFileHeaderType
    character(len=16) :: budtxt
    integer(I4B) :: nval, idum1, idum2, imeth
    real(DP) :: delt
    character(len=16) :: srcmodelname, srcpackagename
    character(len=16) :: dstmodelname, dstpackagename
    integer(I4B) :: ndat, naux, nlist
    character(len=16), dimension(:), allocatable :: auxtxt
  contains
    procedure :: get_str
  end type BudgetFileHeaderType

  type, extends(BinaryFileReaderType) :: BudgetFileReaderType
    logical :: hasimeth1flowja = .false.
    integer(I4B) :: nbudterms
    character(len=16), dimension(:), allocatable :: budtxtarray
    integer(I4B), dimension(:), allocatable :: imetharray
    integer(I4B), dimension(:), allocatable :: nauxarray
    character(len=16), dimension(:, :), allocatable :: auxtxtarray
    real(DP), dimension(:), allocatable :: flowja
    integer(I4B), dimension(:), allocatable :: nodesrc
    integer(I4B), dimension(:), allocatable :: nodedst
    real(DP), dimension(:), allocatable :: flow
    real(DP), dimension(:, :), allocatable :: auxvar
    character(len=16), dimension(:), allocatable :: dstpackagenamearray
  contains
    procedure :: initialize
    procedure :: read_header
    procedure :: read_record
    procedure :: finalize
    procedure :: connect
    procedure :: sync
    procedure :: invalid_method
  end type BudgetFileReaderType

contains

  !< @brief initialize
  !<
  subroutine initialize(this, iu, iout, ncrbud)
    ! -- dummy
    class(BudgetFileReaderType) :: this
    integer(I4B), intent(in) :: iu
    integer(I4B), intent(in) :: iout
    integer(I4B), intent(out) :: ncrbud
    !
    this%inunit = iu
    this%nbudterms = 0
    ncrbud = 0
    call this%connect()
    if (bfr_rs_initialize(this%rs, iu, iout, c_funloc(bfr_write_line), &
                          ncrbud) /= 0) then
      call this%sync(0)
      call this%invalid_method()
    end if
    call this%sync(SYNC_TERMS)
  end subroutine initialize

  !< @brief read header only
  !<
  subroutine read_header(this, success, iout)
    ! -- dummy
    class(BudgetFileReaderType), intent(inout) :: this
    logical, intent(out) :: success
    integer(I4B), intent(in), optional :: iout
    ! -- local
    integer(I4B) :: istat
    !
    call this%connect()
    istat = bfr_rs_read_header(this%rs, this%inunit)
    call this%sync(0)
    if (istat < 0) call this%invalid_method()
    success = istat == 1
  end subroutine read_header

  !< @brief read record
  !<
  subroutine read_record(this, success, iout)
    ! -- dummy
    class(BudgetFileReaderType), intent(inout) :: this
    logical, intent(out) :: success
    integer(I4B), intent(in), optional :: iout
    ! -- local
    integer(I4B) :: iout_opt, istat
    !
    if (present(iout)) then
      iout_opt = iout
    else
      iout_opt = 0
    end if
    !
    call this%connect()
    istat = bfr_rs_read_record(this%rs, this%inunit, iout_opt, &
                               c_funloc(bfr_write_line))
    if (istat < 0) then
      call this%sync(0)
      call this%invalid_method()
    end if
    success = istat > 0
    call this%sync(max(istat, 0))
  end subroutine read_record

  !< @brief finalize
  !<
  subroutine finalize(this)
    class(BudgetFileReaderType) :: this
    close (this%inunit)
    if (allocated(this%flowja)) deallocate (this%flowja)
    if (allocated(this%nodesrc)) deallocate (this%nodesrc)
    if (allocated(this%nodedst)) deallocate (this%nodedst)
    if (allocated(this%flow)) deallocate (this%flow)
    if (allocated(this%auxvar)) deallocate (this%auxvar)
    if (allocated(this%header)) deallocate (this%header)
    if (allocated(this%headernext)) deallocate (this%headernext)
    if (c_associated(this%rs)) call bfr_rs_destroy(this%rs)
    this%rs = c_null_ptr
  end subroutine finalize

  !> @brief Create the reader in Rust if it does not exist
  subroutine connect(this)
    class(BudgetFileReaderType), intent(inout) :: this

    if (.not. c_associated(this%rs)) &
      this%rs = bfr_rs_new(KIND_BUDGET, c_funloc(bfr_read_bytes), &
                           c_funloc(bfr_unit_pos), c_funloc(bfr_unit_seek), &
                           c_funloc(bfr_unit_rewind))
  end subroutine connect

  !> @brief Copy the headers, flags, and the arrays a record read (iarrays
  !! a READ_ code) or the terms of a time step (SYNC_TERMS)
  !<
  subroutine sync(this, iarrays)
    class(BudgetFileReaderType), intent(inout) :: this
    integer(I4B), intent(in) :: iarrays
    ! -- local
    type(HeaderC) :: hc, hn
    integer(I4B) :: inext, n, naux
    integer(c_int) :: nlay, nbudterms, maxaux, ihasflowja, auxvar_naux
    !
    call this%get_state(hc, hn, inext)
    if (.not. allocated(this%header)) &
      allocate (BudgetFileHeaderType :: this%header)
    call set_budget_header(this%header, hc)
    select type (h => this%header)
    type is (BudgetFileHeaderType)
      if (allocated(h%auxtxt)) deallocate (h%auxtxt)
      if (h%imeth == 6) then
        n = int(bfr_rs_array_len(this%rs, T_HEADER_AUXTXT, 1), I4B)
        allocate (h%auxtxt(n))
        if (n > 0) call bfr_rs_copy_text(this%rs, T_HEADER_AUXTXT, h%auxtxt)
      end if
    end select
    if (inext == 1) then
      if (.not. allocated(this%headernext)) &
        allocate (BudgetFileHeaderType :: this%headernext)
      call set_budget_header(this%headernext, hn)
    else if (allocated(this%headernext)) then
      deallocate (this%headernext)
    end if
    nlay = 0
    nbudterms = this%nbudterms
    maxaux = 0
    ihasflowja = 0
    auxvar_naux = 0
    call bfr_rs_counts(this%rs, nlay, nbudterms, maxaux, ihasflowja, &
                       auxvar_naux)
    this%hasimeth1flowja = ihasflowja /= 0
    !
    select case (iarrays)
    case (READ_FLOWJA)
      call copy_f64(this, A_FLOWJA, this%flowja)
    case (READ_FLOW)
      call copy_f64(this, A_FLOW, this%flow)
      call copy_i32(this, A_NODESRC, this%nodesrc)
    case (READ_LIST)
      call copy_i32(this, A_NODESRC, this%nodesrc)
      call copy_i32(this, A_NODEDST, this%nodedst)
      call copy_f64(this, A_FLOW, this%flow)
      n = int(bfr_rs_array_len(this%rs, A_AUXVAR, 0), I4B)
      naux = auxvar_naux
      if (allocated(this%auxvar)) deallocate (this%auxvar)
      if (naux > 0) then
        allocate (this%auxvar(naux, n / naux))
        call bfr_rs_copy_f64(this%rs, A_AUXVAR, this%auxvar)
      else
        allocate (this%auxvar(0, size(this%flow)))
      end if
    case (SYNC_TERMS)
      ! -- the FLOW-JA-FACE of the first time step, read by initialize
      if (this%hasimeth1flowja) call copy_f64(this, A_FLOWJA, this%flowja)
      this%nbudterms = nbudterms
      n = nbudterms
      if (allocated(this%budtxtarray)) deallocate (this%budtxtarray)
      if (allocated(this%imetharray)) deallocate (this%imetharray)
      if (allocated(this%dstpackagenamearray)) &
        deallocate (this%dstpackagenamearray)
      if (allocated(this%nauxarray)) deallocate (this%nauxarray)
      if (allocated(this%auxtxtarray)) deallocate (this%auxtxtarray)
      allocate (this%budtxtarray(n))
      allocate (this%imetharray(n))
      allocate (this%dstpackagenamearray(n))
      allocate (this%nauxarray(n))
      allocate (this%auxtxtarray(maxaux, n))
      if (n > 0) then
        call bfr_rs_copy_text(this%rs, T_BUDTXT, this%budtxtarray)
        call bfr_rs_copy_i32(this%rs, A_IMETH, this%imetharray)
        call bfr_rs_copy_text(this%rs, T_DSTPACKAGE, this%dstpackagenamearray)
        call bfr_rs_copy_i32(this%rs, A_NAUX, this%nauxarray)
        if (maxaux > 0) &
          call bfr_rs_copy_text(this%rs, T_AUXTXT, this%auxtxtarray)
      end if
    end select
  end subroutine sync

  !> @brief Copy a double array from Rust into a
  subroutine copy_f64(this, which, a)
    class(BudgetFileReaderType), intent(inout) :: this
    integer(I4B), intent(in) :: which
    real(DP), dimension(:), allocatable, intent(inout) :: a
    ! -- local
    integer(I8B) :: n
    !
    n = bfr_rs_array_len(this%rs, which, 0)
    if (allocated(a)) deallocate (a)
    allocate (a(n))
    if (n > 0) call bfr_rs_copy_f64(this%rs, which, a)
  end subroutine copy_f64

  !> @brief Copy an integer array from Rust into a
  subroutine copy_i32(this, which, a)
    class(BudgetFileReaderType), intent(inout) :: this
    integer(I4B), intent(in) :: which
    integer(I4B), dimension(:), allocatable, intent(inout) :: a
    ! -- local
    integer(I8B) :: n
    !
    n = bfr_rs_array_len(this%rs, which, 0)
    if (allocated(a)) deallocate (a)
    allocate (a(n))
    if (n > 0) call bfr_rs_copy_i32(this%rs, which, a)
  end subroutine copy_i32

  !> @brief Report a record with an invalid method code
  subroutine invalid_method(this)
    class(BudgetFileReaderType), intent(inout) :: this
    ! -- local
    character(len=LINELENGTH) :: errmsg
    !
    select type (h => this%header)
    type is (BudgetFileHeaderType)
      write (errmsg, '(a, a)') 'ERROR READING: ', trim(h%budtxt)
      call store_error(errmsg)
      write (errmsg, '(a, i0)') 'INVALID METHOD CODE DETECTED: ', h%imeth
      call store_error(errmsg)
      call store_error_unit(this%inunit)
    end select
  end subroutine invalid_method

  !> @brief Copy a header from Rust
  subroutine set_budget_header(h, c)
    class(BinaryFileHeaderType), intent(inout) :: h
    type(HeaderC), intent(in) :: c
    ! -- local
    integer(I4B) :: i
    !
    call set_base_header(h, c)
    select type (h)
    type is (BudgetFileHeaderType)
      do i = 1, 16
        h%budtxt(i:i) = c%text(i)
        h%srcmodelname(i:i) = c%srcmodelname(i)
        h%srcpackagename(i:i) = c%srcpackagename(i)
        h%dstmodelname(i:i) = c%dstmodelname(i)
        h%dstpackagename(i:i) = c%dstpackagename(i)
      end do
      h%nval = c%nval
      h%idum1 = c%idum1
      h%idum2 = c%idum2
      h%imeth = c%imeth
      h%delt = c%delt
      h%ndat = c%ndat
      h%naux = c%naux
      h%nlist = c%nlist
    end select
  end subroutine set_budget_header

  !> @brief Get a string representation of the budget file header.
  function get_str(this) result(str)
    class(BudgetFileHeaderType), intent(in) :: this
    character(len=:), allocatable :: str
    character(len=LENHUGELINE) :: temp

    write (temp, '(*(G0))') &
      'Budget file header (pos: ', this%pos, &
      ', kper: ', this%kper, &
      ', kstp: ', this%kstp, &
      ', delt: ', this%delt, &
      ', pertim: ', this%pertim, &
      ', totim: ', this%totim, &
      ', budtxt: ', trim(this%budtxt), &
      ', nval: ', this%nval, &
      ', idum1: ', this%idum1, &
      ', idum2: ', this%idum2, &
      ', imeth: ', this%imeth, &
      ', srcmodel: ', trim(this%srcmodelname), &
      ', srcpackage: ', trim(this%srcpackagename), &
      ', dstmodel: ', trim(this%dstmodelname), &
      ', dstpackage: ', trim(this%dstpackagename), &
      ', ndat: ', this%ndat, &
      ', naux: ', this%naux, &
      ', nlist: ', this%nlist, &
      ')'
    str = trim(temp)
  end function get_str

end module BudgetFileReaderModule
