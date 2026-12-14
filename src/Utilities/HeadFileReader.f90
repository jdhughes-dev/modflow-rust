!> @brief Head file reader module.
!!
!! Records are read in Rust (rust/src/utilities/head_file_reader.rs).
!<
module HeadFileReaderModule

  use iso_c_binding, only: c_int, c_funloc, c_null_ptr, c_associated
  use KindModule
  use ConstantsModule, only: LINELENGTH, LENBIGLINE, LENHUGELINE
  use BinaryFileReaderModule, only: BinaryFileReaderType, &
                                    BinaryFileHeaderType, HeaderC, &
                                    set_base_header, bfr_read_bytes, &
                                    bfr_unit_pos, bfr_unit_seek, &
                                    bfr_unit_rewind, bfr_write_line, &
                                    bfr_rs_new, bfr_rs_destroy, &
                                    bfr_rs_read_header, bfr_rs_read_record, &
                                    bfr_rs_initialize, bfr_rs_counts, &
                                    bfr_rs_array_len, bfr_rs_copy_f64

  implicit none

  private
  public :: HeadFileReaderType, HeadFileHeaderType

  integer(I4B), parameter :: KIND_HEAD = 1 !< head file reader in Rust
  integer(I4B), parameter :: A_HEAD = 1 !< head array

  type, extends(BinaryFileHeaderType) :: HeadFileHeaderType
    character(len=16) :: text
    integer(I4B) :: ncol, nrow, ilay
  contains
    procedure :: get_str
  end type HeadFileHeaderType

  type, extends(BinaryFileReaderType) :: HeadFileReaderType
    integer(I4B) :: nlay
    real(DP), dimension(:), allocatable :: head
  contains
    procedure :: initialize
    procedure :: read_header
    procedure :: read_record
    procedure :: finalize
    procedure :: connect
    procedure :: sync
    procedure :: invalid_method
  end type HeadFileReaderType

contains

  !< @brief initialize
  !<
  subroutine initialize(this, iu, iout)
    ! -- dummy
    class(HeadFileReaderType) :: this
    integer(I4B), intent(in) :: iu
    integer(I4B), intent(in) :: iout
    ! -- local
    integer(c_int) :: ncrbud, istat
    !
    this%inunit = iu
    this%nlay = 0
    call this%connect()
    ncrbud = 0
    istat = bfr_rs_initialize(this%rs, iu, iout, c_funloc(bfr_write_line), &
                              ncrbud)
    ! -- the head array of the last record initialize read
    call this%sync(A_HEAD)
  end subroutine initialize

  !< @brief read header only
  !<
  subroutine read_header(this, success, iout)
    ! -- dummy
    class(HeadFileReaderType), intent(inout) :: this
    logical, intent(out) :: success
    integer(I4B), intent(in), optional :: iout
    !
    call this%connect()
    success = bfr_rs_read_header(this%rs, this%inunit) == 1
    call this%sync(0)
  end subroutine read_header

  !< @brief read record
  !<
  subroutine read_record(this, success, iout)
    ! -- dummy
    class(HeadFileReaderType), intent(inout) :: this
    logical, intent(out) :: success
    integer(I4B), intent(in), optional :: iout
    ! -- local
    integer(I4B) :: iout_opt
    !
    if (present(iout)) then
      iout_opt = iout
    else
      iout_opt = 0
    end if
    !
    call this%connect()
    success = bfr_rs_read_record(this%rs, this%inunit, iout_opt, &
                                 c_funloc(bfr_write_line)) > 0
    if (success) then
      call this%sync(A_HEAD)
    else
      call this%sync(0)
    end if
  end subroutine read_record

  !< @brief finalize
  !<
  subroutine finalize(this)
    class(HeadFileReaderType) :: this
    close (this%inunit)
    if (allocated(this%head)) deallocate (this%head)
    if (allocated(this%header)) deallocate (this%header)
    if (allocated(this%headernext)) deallocate (this%headernext)
    if (c_associated(this%rs)) call bfr_rs_destroy(this%rs)
    this%rs = c_null_ptr
  end subroutine finalize

  !> @brief Create the reader in Rust if it does not exist
  subroutine connect(this)
    class(HeadFileReaderType), intent(inout) :: this

    if (.not. c_associated(this%rs)) &
      this%rs = bfr_rs_new(KIND_HEAD, c_funloc(bfr_read_bytes), &
                           c_funloc(bfr_unit_pos), c_funloc(bfr_unit_seek), &
                           c_funloc(bfr_unit_rewind))
  end subroutine connect

  !> @brief Copy the headers, flags, and the head array if iarrays is A_HEAD
  subroutine sync(this, iarrays)
    class(HeadFileReaderType), intent(inout) :: this
    integer(I4B), intent(in) :: iarrays
    ! -- local
    type(HeaderC) :: hc, hn
    integer(I4B) :: inext
    integer(c_int) :: nlay, idum1, idum2, idum3, idum4
    integer(I8B) :: n
    !
    call this%get_state(hc, hn, inext)
    if (.not. allocated(this%header)) &
      allocate (HeadFileHeaderType :: this%header)
    call set_head_header(this%header, hc)
    if (inext == 1) then
      if (.not. allocated(this%headernext)) &
        allocate (HeadFileHeaderType :: this%headernext)
      call set_head_header(this%headernext, hn)
    else if (allocated(this%headernext)) then
      deallocate (this%headernext)
    end if
    nlay = this%nlay
    idum1 = 0
    idum2 = 0
    idum3 = 0
    idum4 = 0
    call bfr_rs_counts(this%rs, nlay, idum1, idum2, idum3, idum4)
    this%nlay = nlay
    if (iarrays == A_HEAD) then
      n = bfr_rs_array_len(this%rs, A_HEAD, 0)
      if (allocated(this%head)) then
        if (size(this%head, kind=I8B) /= n) deallocate (this%head)
      end if
      if (.not. allocated(this%head)) allocate (this%head(n))
      if (n > 0) call bfr_rs_copy_f64(this%rs, A_HEAD, this%head)
    end if
  end subroutine sync

  !> @brief Head records have no method code
  subroutine invalid_method(this)
    class(HeadFileReaderType), intent(inout) :: this
  end subroutine invalid_method

  !> @brief Copy a header from Rust
  subroutine set_head_header(h, c)
    class(BinaryFileHeaderType), intent(inout) :: h
    type(HeaderC), intent(in) :: c
    ! -- local
    integer(I4B) :: i
    !
    call set_base_header(h, c)
    select type (h)
    type is (HeadFileHeaderType)
      do i = 1, 16
        h%text(i:i) = c%text(i)
      end do
      h%ncol = c%ncol
      h%nrow = c%nrow
      h%ilay = c%ilay
    end select
  end subroutine set_head_header

  !> @brief Get a string representation of the head file header.
  function get_str(this) result(str)
    class(HeadFileHeaderType), intent(in) :: this
    character(len=:), allocatable :: str
    character(len=LENBIGLINE) :: temp

    write (temp, '(*(G0))') &
      'Head file header (pos: ', this%pos, &
      ', kper: ', this%kper, &
      ', kstp: ', this%kstp, &
      ', pertim: ', this%pertim, &
      ', totim: ', this%totim, &
      ', text: ', trim(this%text), &
      ', ncol: ', this%ncol, &
      ', nrow: ', this%nrow, &
      ', ilay: ', this%ilay, &
      ')'
    str = trim(temp)
  end function get_str

end module HeadFileReaderModule
