!> @brief Binary file reader module.
!!
!! Records are decoded, scanned, and indexed in Rust
!! (rust/src/utilities/binary_file_reader.rs); the bytes are read from the
!! Fortran unit through the routines here.
!<
module BinaryFileReaderModule

  use iso_c_binding, only: c_int, c_int8_t, c_int64_t, c_double, c_char, &
                           c_ptr, c_funptr, c_null_ptr, c_associated, &
                           c_f_pointer
  use KindModule, only: I4B, I8B, DP, LGP
  use ErrorUtilModule, only: pstop

  implicit none

  private
  public :: BinaryFileHeaderType, BinaryFileReaderType, HeaderC
  public :: set_base_header
  public :: bfr_read_bytes, bfr_unit_pos, bfr_unit_seek, bfr_unit_rewind, &
            bfr_write_line
  public :: bfr_rs_new, bfr_rs_destroy, bfr_rs_read_header, &
            bfr_rs_read_record, bfr_rs_initialize, bfr_rs_counts, &
            bfr_rs_array_len, bfr_rs_copy_f64, bfr_rs_copy_i32, &
            bfr_rs_copy_text

  type :: BinaryFileHeaderType
    integer(I8B) :: pos !< record start position
    integer(I8B) :: size !< header size in file storage units
    integer(I8B) :: datasize !< data size in file storage units
    integer(I4B) :: kper, kstp
    real(DP) :: pertim, totim
  contains
    procedure :: get_str
  end type BinaryFileHeaderType

  !> @brief Header of a head or budget file record, as kept in Rust
  type, bind(C) :: HeaderC
    integer(c_int64_t) :: pos, size
    integer(c_int) :: kper, kstp
    real(c_double) :: pertim, totim
    character(kind=c_char) :: text(16)
    integer(c_int) :: ncol, nrow, ilay
    integer(c_int) :: nval, idum1, idum2, imeth
    real(c_double) :: delt
    character(kind=c_char) :: srcmodelname(16), srcpackagename(16)
    character(kind=c_char) :: dstmodelname(16), dstpackagename(16)
    integer(c_int) :: ndat, naux, nlist
  end type HeaderC

  type, abstract :: BinaryFileReaderType
    integer(I4B) :: inunit
    integer(I4B) :: nrecords = 0
    logical(LGP) :: indexed = .false.
    logical(LGP) :: endoffile = .false.
    integer(I8B), allocatable :: record_positions(:) !< record start positions
    class(BinaryFileHeaderType), allocatable :: header
    class(BinaryFileHeaderType), allocatable :: headernext
    type(c_ptr) :: rs = c_null_ptr !< reader in Rust
  contains
    procedure(read_header_if), deferred :: read_header
    procedure(read_record_if), deferred :: read_record
    procedure(connect_if), deferred :: connect
    procedure(sync_if), deferred :: sync
    procedure(invalid_method_if), deferred :: invalid_method
    procedure :: build_index
    procedure :: peek_record
    procedure :: rewind
    procedure :: seek_to_index
    procedure :: get_state
    procedure :: sync_positions
  end type BinaryFileReaderType

  abstract interface
    subroutine read_header_if(this, success, iout)
      import BinaryFileReaderType
      import I4B, LGP
      class(BinaryFileReaderType), intent(inout) :: this
      logical(LGP), intent(out) :: success
      integer(I4B), intent(in), optional :: iout
    end subroutine read_header_if

    subroutine read_record_if(this, success, iout)
      import BinaryFileReaderType
      import I4B, LGP
      class(BinaryFileReaderType), intent(inout) :: this
      logical(LGP), intent(out) :: success
      integer(I4B), intent(in), optional :: iout
    end subroutine read_record_if

    !> @brief Create the reader in Rust if it does not exist
    subroutine connect_if(this)
      import BinaryFileReaderType
      class(BinaryFileReaderType), intent(inout) :: this
    end subroutine connect_if

    !> @brief Copy the headers, flags, and the arrays given by iarrays
    subroutine sync_if(this, iarrays)
      import BinaryFileReaderType
      import I4B
      class(BinaryFileReaderType), intent(inout) :: this
      integer(I4B), intent(in) :: iarrays
    end subroutine sync_if

    !> @brief Report a record with an invalid method code
    subroutine invalid_method_if(this)
      import BinaryFileReaderType
      class(BinaryFileReaderType), intent(inout) :: this
    end subroutine invalid_method_if
  end interface

  interface
    function bfr_rs_new(kind, read, pos, seek, rewind) result(h) &
      bind(C, name='bfr_rs_new')
      import :: c_ptr, c_int, c_funptr
      integer(c_int), value :: kind
      type(c_funptr), value :: read, pos, seek, rewind
      type(c_ptr) :: h
    end function bfr_rs_new
    subroutine bfr_rs_destroy(h) bind(C, name='bfr_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine bfr_rs_destroy
    subroutine bfr_rs_rewind(h, iu) bind(C, name='bfr_rs_rewind')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: iu
    end subroutine bfr_rs_rewind
    subroutine bfr_rs_peek_record(h, iu) bind(C, name='bfr_rs_peek_record')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: iu
    end subroutine bfr_rs_peek_record
    function bfr_rs_read_header(h, iu) result(istat) &
      bind(C, name='bfr_rs_read_header')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: iu
      integer(c_int) :: istat
    end function bfr_rs_read_header
    function bfr_rs_read_record(h, iu, iout, write) result(istat) &
      bind(C, name='bfr_rs_read_record')
      import :: c_ptr, c_int, c_funptr
      type(c_ptr), value :: h
      integer(c_int), value :: iu, iout
      type(c_funptr), value :: write
      integer(c_int) :: istat
    end function bfr_rs_read_record
    function bfr_rs_initialize(h, iu, iout, write, ncrbud) result(istat) &
      bind(C, name='bfr_rs_initialize')
      import :: c_ptr, c_int, c_funptr
      type(c_ptr), value :: h
      integer(c_int), value :: iu, iout
      type(c_funptr), value :: write
      integer(c_int), intent(inout) :: ncrbud
      integer(c_int) :: istat
    end function bfr_rs_initialize
    function bfr_rs_build_index(h, iu, fsize) result(istat) &
      bind(C, name='bfr_rs_build_index')
      import :: c_ptr, c_int, c_int64_t
      type(c_ptr), value :: h
      integer(c_int), value :: iu
      integer(c_int64_t), value :: fsize
      integer(c_int) :: istat
    end function bfr_rs_build_index
    function bfr_rs_seek_to_index(h, iu, index) result(istat) &
      bind(C, name='bfr_rs_seek_to_index')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: iu, index
      integer(c_int) :: istat
    end function bfr_rs_seek_to_index
    subroutine bfr_rs_state(h, header, headernext, inext, iendoffile, &
                            nrecords, iindexed) bind(C, name='bfr_rs_state')
      import :: c_ptr, c_int, HeaderC
      type(c_ptr), value :: h
      type(HeaderC), intent(out) :: header, headernext
      integer(c_int), intent(out) :: inext, iendoffile, nrecords, iindexed
    end subroutine bfr_rs_state
    subroutine bfr_rs_counts(h, nlay, nbudterms, maxaux, ihasflowja, &
                             auxvar_naux) bind(C, name='bfr_rs_counts')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), intent(inout) :: nlay, nbudterms, maxaux, ihasflowja, &
                                       auxvar_naux
    end subroutine bfr_rs_counts
    function bfr_rs_array_len(h, which, itext) result(n) &
      bind(C, name='bfr_rs_array_len')
      import :: c_ptr, c_int, c_int64_t
      type(c_ptr), value :: h
      integer(c_int), value :: which, itext
      integer(c_int64_t) :: n
    end function bfr_rs_array_len
    subroutine bfr_rs_copy_f64(h, which, out) bind(C, name='bfr_rs_copy_f64')
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h
      integer(c_int), value :: which
      real(c_double), dimension(*), intent(inout) :: out
    end subroutine bfr_rs_copy_f64
    subroutine bfr_rs_copy_i32(h, which, out) bind(C, name='bfr_rs_copy_i32')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: which
      integer(c_int), dimension(*), intent(inout) :: out
    end subroutine bfr_rs_copy_i32
    subroutine bfr_rs_copy_positions(h, out) &
      bind(C, name='bfr_rs_copy_positions')
      import :: c_ptr, c_int64_t
      type(c_ptr), value :: h
      integer(c_int64_t), dimension(*), intent(inout) :: out
    end subroutine bfr_rs_copy_positions
    subroutine bfr_rs_copy_text(h, which, out) bind(C, name='bfr_rs_copy_text')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      integer(c_int), value :: which
      character(kind=c_char), dimension(*), intent(inout) :: out
    end subroutine bfr_rs_copy_text
  end interface

  integer(I4B), parameter :: A_POSITIONS = 9 !< record positions array

contains

  !> @brief Get a string representation of the header.
  function get_str(this) result(str)
    class(BinaryFileHeaderType), intent(in) :: this
    character(len=:), allocatable :: str

    write (str, '(*(G0))') &
      'Binary file header (pos: ', this%pos, &
      ', kper: ', this%kper, &
      ', kstp: ', this%kstp, &
      ', pertim: ', this%pertim, &
      ', totim: ', this%totim, &
      ')'
    str = trim(str)
  end function get_str

  !> @brief Build an index of record positions by scanning headers.
  !!
  !! Reads only headers and seeks past each record's data. A final record
  !! that extends past the end of the file, as from a run that stopped
  !! while writing, is left out of the index.
  !<
  subroutine build_index(this)
    class(BinaryFileReaderType), intent(inout) :: this
    ! local
    integer(I8B) :: fsize

    inquire (unit=this%inunit, size=fsize)
    if (fsize < 0) call pstop(1, 'Cannot determine binary file size')
    call this%connect()
    if (bfr_rs_build_index(this%rs, this%inunit, fsize) /= 0) then
      call this%sync(0)
      call this%invalid_method()
    end if
    call this%sync(0)
    call this%sync_positions()
  end subroutine build_index

  !> @brief Position the file at the start of an indexed record
  subroutine seek_to_index(this, index)
    class(BinaryFileReaderType), intent(inout) :: this
    integer(I4B), intent(in) :: index
    ! local
    integer(I4B) :: istat

    call this%connect()
    istat = bfr_rs_seek_to_index(this%rs, this%inunit, index)
    if (istat == 1) &
      call pstop(1, 'Cannot seek to index in unindexed file')
    if (istat == 2) call pstop(1, 'Error seeking to index position')
    call this%sync(0)
  end subroutine seek_to_index

  !> @brief Peek to see if another record is available.
  subroutine peek_record(this)
    class(BinaryFileReaderType), intent(inout) :: this

    call this%connect()
    call bfr_rs_peek_record(this%rs, this%inunit)
    call this%sync(0)
  end subroutine peek_record

  !> @brief Rewind the file to the beginning.
  subroutine rewind (this)
    class(BinaryFileReaderType), intent(inout) :: this

    call this%connect()
    call bfr_rs_rewind(this%rs, this%inunit)
    call this%sync(0)
  end subroutine rewind

  !> @brief Get the headers from Rust and set the position flags
  subroutine get_state(this, hc, hn, inext)
    class(BinaryFileReaderType), intent(inout) :: this
    type(HeaderC), intent(out) :: hc !< current header
    type(HeaderC), intent(out) :: hn !< next header
    integer(I4B), intent(out) :: inext !< 1 if there is a next header
    ! local
    integer(c_int) :: iendoffile, nrecords, iindexed

    call bfr_rs_state(this%rs, hc, hn, inext, iendoffile, nrecords, iindexed)
    this%endoffile = iendoffile /= 0
    this%nrecords = nrecords
    this%indexed = iindexed /= 0
  end subroutine get_state

  !> @brief Copy the record positions from Rust
  subroutine sync_positions(this)
    class(BinaryFileReaderType), intent(inout) :: this
    ! local
    integer(I8B) :: n

    n = bfr_rs_array_len(this%rs, A_POSITIONS, 0)
    if (allocated(this%record_positions)) deallocate (this%record_positions)
    allocate (this%record_positions(n))
    if (n > 0) call bfr_rs_copy_positions(this%rs, this%record_positions)
  end subroutine sync_positions

  !> @brief Copy the base fields of a header
  subroutine set_base_header(h, c)
    class(BinaryFileHeaderType), intent(inout) :: h
    type(HeaderC), intent(in) :: c

    h%pos = c%pos
    h%size = c%size
    h%kper = c%kper
    h%kstp = c%kstp
    h%pertim = c%pertim
    h%totim = c%totim
  end subroutine set_base_header

  !> @brief Read n bytes from unit iu; the iostat
  function bfr_read_bytes(ctx, iu, buf, n, ifatal) result(iostat) bind(C)
    type(c_ptr), value :: ctx !< unused
    integer(c_int), value :: iu !< unit
    type(c_ptr), value :: buf !< bytes read
    integer(c_int64_t), value :: n !< number of bytes
    integer(c_int), value :: ifatal !< 1 if a failed read stops the run
    integer(c_int) :: iostat
    ! local
    integer(c_int8_t), pointer :: b(:)

    call c_f_pointer(buf, b, [n])
    iostat = 0
    if (ifatal /= 0) then
      read (iu) b
    else
      read (iu, iostat=iostat) b
    end if
  end function bfr_read_bytes

  !> @brief Position of the next byte of unit iu
  function bfr_unit_pos(ctx, iu) result(pos) bind(C)
    type(c_ptr), value :: ctx !< unused
    integer(c_int), value :: iu !< unit
    integer(c_int64_t) :: pos

    inquire (unit=iu, pos=pos)
  end function bfr_unit_pos

  !> @brief Position unit iu at byte pos; the iostat
  function bfr_unit_seek(ctx, iu, pos) result(iostat) bind(C)
    type(c_ptr), value :: ctx !< unused
    integer(c_int), value :: iu !< unit
    integer(c_int64_t), value :: pos !< position
    integer(c_int) :: iostat

    read (iu, pos=pos, iostat=iostat)
  end function bfr_unit_seek

  !> @brief Rewind unit iu
  subroutine bfr_unit_rewind(ctx, iu) bind(C)
    type(c_ptr), value :: ctx !< unused
    integer(c_int), value :: iu !< unit

    rewind (iu)
  end subroutine bfr_unit_rewind

  !> @brief Write a listing line from Rust to unit iout
  subroutine bfr_write_line(iout, line, nchar) bind(C)
    integer(c_int), value :: iout !< unit
    type(c_ptr), value :: line !< line text
    integer(c_int), value :: nchar !< number of characters
    ! local
    character(kind=c_char), pointer :: chars(:)
    character(len=nchar) :: s
    integer(I4B) :: i

    if (nchar > 0) then
      call c_f_pointer(line, chars, [nchar])
      do i = 1, nchar
        s(i:i) = chars(i)
      end do
    end if
    write (iout, '(a)') s
  end subroutine bfr_write_line

end module BinaryFileReaderModule
