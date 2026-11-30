!> @brief Print/save manager module.
!!
!! The steps selected for printing and saving are kept and tested in Rust
!! (rust/src/utilities/output_control/print_save_manager.rs).
!<
module PrintSaveManagerModule

  use iso_c_binding, only: c_int, c_char, c_ptr, c_funptr, c_funloc, &
                           c_null_ptr, c_associated, c_f_pointer
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LINELENGTH
  use SimModule, only: store_error

  implicit none
  private
  public :: PrintSaveManagerType
  public :: create_psm

  !> @brief Print/save manager type.
  !!
  !! Stores user settings as configured in an input file's period block
  !! and determines whether data should be printed to a list (log) file
  !! or saved to disk.
  !<
  type :: PrintSaveManagerType
    private
    type(c_ptr) :: rs = c_null_ptr !< print/save manager in Rust
  contains
    procedure :: allocate
    procedure :: deallocate
    procedure :: init
    procedure :: read
    procedure :: set
    procedure :: should_print
    procedure :: should_save
    procedure :: any_save
    procedure :: ot_flags
  end type PrintSaveManagerType

  interface
    function psm_rs_new() result(h) bind(C, name='psm_rs_new')
      import :: c_ptr
      type(c_ptr) :: h
    end function psm_rs_new
    subroutine psm_rs_destroy(h) bind(C, name='psm_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine psm_rs_destroy
    subroutine psm_rs_init(h) bind(C, name='psm_rs_init')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine psm_rs_init
    function psm_rs_read(h, line, len, iout, write, msg, lmsg) result(ierr) &
      bind(C, name='psm_rs_read')
      import :: c_ptr, c_int, c_char, c_funptr
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: line
      integer(c_int), value :: len, iout
      type(c_funptr), value :: write
      character(kind=c_char), dimension(*), intent(inout) :: msg
      integer(c_int), value :: lmsg
      integer(c_int) :: ierr
    end function psm_rs_read
    function psm_rs_set(h, action, laction, setting, lsetting, iout, write, &
                        msg, lmsg) result(ierr) bind(C, name='psm_rs_set')
      import :: c_ptr, c_int, c_char, c_funptr
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: action, setting
      integer(c_int), value :: laction, lsetting, iout
      type(c_funptr), value :: write
      character(kind=c_char), dimension(*), intent(inout) :: msg
      integer(c_int), value :: lmsg
      integer(c_int) :: ierr
    end function psm_rs_set
    function psm_rs_should_print(h, kstp, iend) result(i) &
      bind(C, name='psm_rs_should_print')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: kstp, iend
      integer(c_int) :: i
    end function psm_rs_should_print
    function psm_rs_should_save(h, kstp, iend) result(i) &
      bind(C, name='psm_rs_should_save')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: kstp, iend
      integer(c_int) :: i
    end function psm_rs_should_save
    function psm_rs_any_save(h) result(i) bind(C, name='psm_rs_any_save')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int) :: i
    end function psm_rs_any_save
    subroutine psm_rs_ot_flags(h, kstp, iend, iprint_opt, isav_opt, idataun, &
                               iprint, isave_unit) &
      bind(C, name='psm_rs_ot_flags')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: kstp, iend, iprint_opt, isav_opt, idataun
      integer(c_int), intent(out) :: iprint, isave_unit
    end subroutine psm_rs_ot_flags
  end interface

contains

  !> @brief Create a new print/save manager.
  function create_psm() result(psm)
    type(PrintSaveManagerType), pointer :: psm !< the print/save manager

    allocate (psm)
    call psm%allocate()
  end function create_psm

  subroutine allocate (this)
    class(PrintSaveManagerType) :: this

    this%rs = psm_rs_new()
  end subroutine allocate

  subroutine deallocate (this)
    class(PrintSaveManagerType) :: this !< this instance

    if (c_associated(this%rs)) call psm_rs_destroy(this%rs)
    this%rs = c_null_ptr
  end subroutine deallocate

  !> @brief Initialize or clear the print/save manager.
  subroutine init(this)
    class(PrintSaveManagerType) :: this

    if (c_associated(this%rs)) then
      call psm_rs_init(this%rs)
    else
      call this%allocate()
    end if
  end subroutine init

  !> @brief Read a line of input and prepare the manager.
  !!
  !! Expects a line such as "PRINT LAST" or "SAVE STEPS 1 3".
  !<
  subroutine read (this, linein, iout)
    class(PrintSaveManagerType) :: this !< this instance
    character(len=*), intent(in) :: linein !< input line
    integer(I4B), intent(in) :: iout !< output file unit
    ! local
    character(len=LINELENGTH) :: msg

    if (psm_rs_read(this%rs, linein, len(linein), iout, &
                    c_funloc(write_line), msg, len(msg)) /= 0) &
      call store_error(trim(msg), terminate=.TRUE.)
  end subroutine read

  !> @brief set data from an input record.
  subroutine set(this, ocaction, ocsetting, iout)
    class(PrintSaveManagerType) :: this !< this instance
    character(len=*) :: ocaction
    character(len=*) :: ocsetting
    integer(I4B), intent(in) :: iout !< output file unit
    ! local
    character(len=LINELENGTH) :: msg

    if (psm_rs_set(this%rs, ocaction, len(ocaction), ocsetting, &
                   len(ocsetting), iout, c_funloc(write_line), msg, &
                   len(msg)) /= 0) &
      call store_error(trim(msg), terminate=.TRUE.)
  end subroutine set

  !> @brief Write a listing line from Rust to unit iout
  subroutine write_line(iout, line, nchar) bind(C)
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
  end subroutine write_line

  !> @brief Determine if printing is enabled for this time step.
  logical function should_print(this, kstp, endofperiod)
    class(PrintSaveManagerType) :: this !< this instance
    integer(I4B), intent(in) :: kstp !< current time step
    logical(LGP), intent(in) :: endofperiod !< whether last step of stress period

    should_print = psm_rs_should_print(this%rs, kstp, iend(endofperiod)) /= 0
  end function should_print

  !> @brief Determine if saving is enabled for this time step.
  logical function should_save(this, kstp, endofperiod)
    class(PrintSaveManagerType) :: this !< this instance
    integer(I4B), intent(in) :: kstp !< current time step
    logical(LGP), intent(in) :: endofperiod !< whether last step of stress period

    should_save = psm_rs_should_save(this%rs, kstp, iend(endofperiod)) /= 0
  end function should_save

  !> @brief Determine if any step is saved.
  logical function any_save(this)
    class(PrintSaveManagerType) :: this !< this instance

    any_save = psm_rs_any_save(this%rs) /= 0
  end function any_save

  !> @brief Print flag and save unit for this time step
  !!
  !! An override flag below zero is not given.
  !<
  subroutine ot_flags(this, kstp, endofperiod, iprint_opt, isav_opt, &
                      idataun, iprint, isave_unit)
    class(PrintSaveManagerType) :: this !< this instance
    integer(I4B), intent(in) :: kstp !< current time step
    logical(LGP), intent(in) :: endofperiod !< whether last step of stress period
    integer(I4B), intent(in) :: iprint_opt !< print flag override
    integer(I4B), intent(in) :: isav_opt !< save flag override
    integer(I4B), intent(in) :: idataun !< save unit
    integer(I4B), intent(out) :: iprint !< print flag
    integer(I4B), intent(out) :: isave_unit !< unit to save to, or 0

    call psm_rs_ot_flags(this%rs, kstp, iend(endofperiod), iprint_opt, &
                         isav_opt, idataun, iprint, isave_unit)
  end subroutine ot_flags

  !> @brief 1 at the end of a period, else 0
  integer(c_int) function iend(endofperiod)
    logical(LGP), intent(in) :: endofperiod

    iend = 0
    if (endofperiod) iend = 1
  end function iend

end module PrintSaveManagerModule
