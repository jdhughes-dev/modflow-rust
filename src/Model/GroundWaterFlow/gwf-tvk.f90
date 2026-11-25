!> @brief This module contains time-varying conductivity package methods
!!
!! This module contains the methods used to allow hydraulic conductivity
!! parameters in the NPF package (K11, K22, K33) to be varied throughout
!! a simulation.
!!
!<
module TvkModule
  use BaseDisModule, only: DisBaseType
  use ConstantsModule, only: LINELENGTH, LENMEMPATH
  use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
  use KindModule, only: I4B, DP
  use MemoryManagerModule, only: mem_setptr
  use MemoryHelperModule, only: create_mem_path
  use SimModule, only: store_error
  use SimVariablesModule, only: errmsg
  use TdisModule, only: kper
  use TvBaseModule, only: TvBaseType, tvbase_da, TV_UNCHANGED, TV_INVALID, &
                          TV_INACTIVE

  implicit none

  private

  public :: TvkType
  public :: tvk_cr

  !> @brief TVK arrays passed to Rust
  type, bind(C) :: TvkArgsType
    integer(c_int) :: nodes, nodesuser, ik22overk, ik33overk
    type(c_ptr) :: k11, k22, k33, nodekchange, k11_src, k22_src, k33_src
  end type TvkArgsType

  interface
    subroutine gwf_tvk_rs_apply(a, nrow, nodeu, node, status) &
      bind(C, name='gwf_tvk_rs_apply')
      import :: c_int, TvkArgsType
      type(TvkArgsType), intent(in) :: a
      integer(c_int), value :: nrow
      integer(c_int), dimension(*), intent(in) :: nodeu, node
      integer(c_int), dimension(*), intent(inout) :: status
    end subroutine gwf_tvk_rs_apply
  end interface

  type, extends(TvBaseType) :: TvkType
    integer(I4B), pointer :: ik22overk => null() !< NPF flag that k22 is specified as anisotropy ratio
    integer(I4B), pointer :: ik33overk => null() !< NPF flag that k33 is specified as anisotropy ratio
    real(DP), dimension(:), pointer, contiguous :: k11 => null() !< NPF hydraulic conductivity (before VSC adjustment if VSC is active); if anisotropic, then this is Kx prior to rotation
    real(DP), dimension(:), pointer, contiguous :: k22 => null() !< NPF hydraulic conductivity (before VSC adjustment if VSC is active); if specified then this is Ky prior to rotation
    real(DP), dimension(:), pointer, contiguous :: k33 => null() !< NPF hydraulic conductivity (before VSC adjustment if VSC is active); if specified then this is Kz prior to rotation
    integer(I4B), pointer :: kchangeper => null() !< NPF last stress period in which any node K (or K22, or K33) values were changed (0 if unchanged from start of simulation)
    integer(I4B), pointer :: kchangestp => null() !< NPF last time step in which any node K (or K22, or K33) values were changed (0 if unchanged from start of simulation)
    integer(I4B), dimension(:), pointer, contiguous :: nodekchange => null() !< NPF grid array of flags indicating for each node whether its K (or K22, or K33) value changed (1) at (kchangeper, kchangestp) or not (0)
    real(DP), dimension(:), pointer, contiguous :: k11_src => null() !< input K values
    real(DP), dimension(:), pointer, contiguous :: k22_src => null() !< input K22 values
    real(DP), dimension(:), pointer, contiguous :: k33_src => null() !< input K33 values

  contains

    procedure :: da => tvk_da
    procedure :: ar_set_pointers => tvk_ar_set_pointers
    procedure :: apply_changes => tvk_apply_changes
    procedure, private :: tvk_message
    procedure :: set_changed_at => tvk_set_changed_at
    procedure :: reset_change_flags => tvk_reset_change_flags
  end type TvkType

contains

  !> @brief Create a new TvkType object
  !!
  !! Create a new time-varying conductivity (TvkType) object.
  !<
  subroutine tvk_cr(tvk, name_model, mempath, inunit, iout)
    ! -- dummy
    type(TvkType), pointer, intent(out) :: tvk
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    !
    allocate (tvk)
    call tvk%init(name_model, 'TVK', 'TVK', mempath, inunit, iout)
  end subroutine tvk_cr

  !> @brief Announce package and set pointers to variables
  !!
  !! Announce package version and set array and variable pointers from the NPF
  !! package for access by TVK.
  !<
  subroutine tvk_ar_set_pointers(this)
    ! -- dummy
    class(TvkType) :: this
    ! -- local
    character(len=LENMEMPATH) :: npfMemoryPath
    integer(I4B), pointer :: invsc
    ! -- formats
    character(len=*), parameter :: fmttvk = &
      "(1x,/1x,'TVK -- TIME-VARYING K PACKAGE, VERSION 1, 08/18/2021', &
      &' INPUT READ FROM MEMPATH ', A, //)"
    !
    write (this%iout, fmttvk) this%input_mempath
    !
    npfMemoryPath = create_mem_path(this%name_model, 'NPF')
    call mem_setptr(this%ik22overk, 'IK22OVERK', npfMemoryPath)
    call mem_setptr(this%ik33overk, 'IK33OVERK', npfMemoryPath)
    !
    ! -- with VSC active, change the K values that VSC scales by the
    !    viscosity ratio each time step
    call mem_setptr(invsc, 'INVSC', npfMemoryPath)
    if (invsc > 0) then
      call mem_setptr(this%k11, 'K11INPUT', npfMemoryPath)
      call mem_setptr(this%k22, 'K22INPUT', npfMemoryPath)
      call mem_setptr(this%k33, 'K33INPUT', npfMemoryPath)
    else
      call mem_setptr(this%k11, 'K11', npfMemoryPath)
      call mem_setptr(this%k22, 'K22', npfMemoryPath)
      call mem_setptr(this%k33, 'K33', npfMemoryPath)
    end if
    call mem_setptr(this%kchangeper, 'KCHANGEPER', npfMemoryPath)
    call mem_setptr(this%kchangestp, 'KCHANGESTP', npfMemoryPath)
    call mem_setptr(this%nodekchange, 'NODEKCHANGE', npfMemoryPath)
    !
    ! -- set input mempath pointers
    call mem_setptr(this%k11_src, 'K', this%input_mempath)
    call mem_setptr(this%k22_src, 'K22', this%input_mempath)
    call mem_setptr(this%k33_src, 'K33', this%input_mempath)
  end subroutine tvk_ar_set_pointers

  !> @brief Set K, K22, and K33 of the tracked rows and report each change
  !<
  subroutine tvk_apply_changes(this, nodeu, node)
    ! -- dummy
    class(TvkType) :: this
    integer(I4B), dimension(:), intent(in) :: nodeu
    integer(I4B), dimension(:), intent(in) :: node
    ! -- local
    type(TvkArgsType) :: a
    integer(I4B), dimension(3, size(nodeu)) :: status
    integer(I4B) :: i, n
    !
    a%nodes = this%dis%nodes
    a%nodesuser = size(this%k11_src)
    a%ik22overk = this%ik22overk
    a%ik33overk = this%ik33overk
    a%k11 = c_loc(this%k11)
    a%k22 = c_loc(this%k22)
    a%k33 = c_loc(this%k33)
    a%nodekchange = c_loc(this%nodekchange)
    a%k11_src = c_loc(this%k11_src)
    a%k22_src = c_loc(this%k22_src)
    a%k33_src = c_loc(this%k33_src)
    call gwf_tvk_rs_apply(a, size(nodeu), nodeu, node, status)
    do i = 1, size(nodeu)
      n = node(i)
      call this%tvk_message(status(1, i), 'K', n, this%k11)
      call this%tvk_message(status(2, i), 'K22', n, this%k22)
      call this%tvk_message(status(3, i), 'K33', n, this%k33)
    end do
  end subroutine tvk_apply_changes

  !> @brief Write the messages for the status of one property of one row
  !<
  subroutine tvk_message(this, istatus, varname, node, vals)
    ! -- dummy
    class(TvkType) :: this
    integer(I4B), intent(in) :: istatus
    character(len=*), intent(in) :: varname
    integer(I4B), intent(in) :: node
    real(DP), dimension(:), intent(in) :: vals
    ! -- local
    character(len=LINELENGTH) :: cellstr
    ! -- formats
    character(len=*), parameter :: fmtvalchg = &
      "(a, ' package: Setting ', a, ' value for cell ', a, ' at start of &
      &stress period ', i0, ' = ', g12.5)"
    character(len=*), parameter :: fmtkerr = &
      "(1x, a, ' changed hydraulic property ', a, ' is <= 0 for cell ', a, &
      &' ', 1pg15.6)"
    !
    if (istatus == TV_UNCHANGED) return
    call this%dis%noder_to_string(node, cellstr)
    select case (istatus)
    case (TV_INACTIVE)
      write (errmsg, '(a,2(1x,a))') &
        'CELLID', trim(cellstr), 'is not in the active model domain.'
      call store_error(errmsg)
      return
    case (TV_INVALID)
      write (errmsg, fmtkerr) &
        trim(adjustl(this%packName)), varname, trim(cellstr), vals(node)
      call store_error(errmsg)
    end select
    if (this%iprpak /= 0) then
      write (this%iout, fmtvalchg) &
        trim(adjustl(this%packName)), varname, trim(cellstr), kper, vals(node)
    end if
  end subroutine tvk_message

  !> @brief Mark property changes as having occurred at (kper, kstp)
  !!
  !! Deferred procedure implementation called by the TvBaseType code when a
  !! property value change occurs at (kper, kstp).
  !<
  subroutine tvk_set_changed_at(this, kper, kstp)
    ! -- dummy
    class(TvkType) :: this
    integer(I4B), intent(in) :: kper
    integer(I4B), intent(in) :: kstp
    !
    this%kchangeper = kper
    this%kchangestp = kstp
  end subroutine tvk_set_changed_at

  !> @brief Clear all per-node change flags
  !!
  !! Deferred procedure implementation called by the TvBaseType code when a
  !! new time step commences, indicating that any previously set per-node
  !! property value change flags should be reset.
  !<
  subroutine tvk_reset_change_flags(this)
    ! -- dummy variables
    class(TvkType) :: this
    ! -- local variables
    integer(I4B) :: i
    !
    do i = 1, this%dis%nodes
      this%nodekchange(i) = 0
    end do
  end subroutine tvk_reset_change_flags

  !> @brief Deallocate package memory
  !!
  !! Deallocate TVK package scalars and arrays.
  !<
  subroutine tvk_da(this)
    ! -- dummy
    class(TvkType) :: this
    !
    nullify (this%ik22overk)
    nullify (this%ik33overk)
    nullify (this%k11)
    nullify (this%k22)
    nullify (this%k33)
    nullify (this%kchangeper)
    nullify (this%kchangestp)
    nullify (this%nodekchange)
    nullify (this%k11_src)
    nullify (this%k22_src)
    nullify (this%k33_src)
    call tvbase_da(this)
  end subroutine tvk_da

end module TvkModule
