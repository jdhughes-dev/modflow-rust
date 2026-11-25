!> @brief This module contains the time-varying storage package methods
!!
!! This module contains the methods used to allow storage parameters in the
!! STO package (specific storage and specific yield) to be varied throughout
!! a simulation.
!!
!<
module TvsModule
  use BaseDisModule, only: DisBaseType
  use ConstantsModule, only: LINELENGTH, LENMEMPATH
  use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_loc
  use KindModule, only: I4B, DP
  use MemoryManagerModule, only: mem_setptr, get_isize
  use MemoryHelperModule, only: create_mem_path
  use SimModule, only: store_error
  use SimVariablesModule, only: errmsg
  use TdisModule, only: kper
  use TvBaseModule, only: TvBaseType, tvbase_da, TV_UNCHANGED, TV_INVALID, &
                          TV_INACTIVE, TV_UNUSED

  implicit none

  private

  public :: TvsType
  public :: tvs_cr

  !> @brief TVS arrays passed to Rust
  type, bind(C) :: TvsArgsType
    integer(c_int) :: nodes, nodesuser, iusesy
    type(c_ptr) :: ss, sy, ss_src, sy_src
  end type TvsArgsType

  interface
    subroutine gwf_tvs_rs_apply(a, nrow, nodeu, node, status) &
      bind(C, name='gwf_tvs_rs_apply')
      import :: c_int, TvsArgsType
      type(TvsArgsType), intent(in) :: a
      integer(c_int), value :: nrow
      integer(c_int), dimension(*), intent(in) :: nodeu, node
      integer(c_int), dimension(*), intent(inout) :: status
    end subroutine gwf_tvs_rs_apply
  end interface

  type, extends(TvBaseType) :: TvsType
    integer(I4B), pointer :: integratechanges => null() !< STO flag indicating if mid-simulation ss and sy changes should be integrated via an additional matrix formulation term
    integer(I4B), pointer :: iusesy => null() !< STO flag set if any cell is convertible (0, 1)
    real(DP), dimension(:), pointer, contiguous :: ss => null() !< STO specific storage or storage coefficient
    real(DP), dimension(:), pointer, contiguous :: sy => null() !< STO specific yield
    real(DP), dimension(:), pointer, contiguous :: ss_src => null() !< input SS values
    real(DP), dimension(:), pointer, contiguous :: sy_src => null() !< input SY values

  contains

    procedure :: da => tvs_da
    procedure :: ar_set_pointers => tvs_ar_set_pointers
    procedure :: source_package_options => tvs_source_package_options
    procedure :: apply_changes => tvs_apply_changes
    procedure, private :: tvs_message
    procedure :: set_changed_at => tvs_set_changed_at
    procedure :: reset_change_flags => tvs_reset_change_flags
  end type TvsType

contains

  !> @brief Create a new TvsType object
  !!
  !! Create a new time-varying storage (TVS) object.
  !<
  subroutine tvs_cr(tvs, name_model, mempath, inunit, iout)
    ! -- dummy
    type(TvsType), pointer, intent(out) :: tvs
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    !
    allocate (tvs)
    call tvs%init(name_model, 'TVS', 'TVS', mempath, inunit, iout)
  end subroutine tvs_cr

  !> @brief Announce package and set pointers to variables
  !!
  !! Announce package version, set array and variable pointers from the STO
  !! package for access by TVS, and enable storage change integration.
  !<
  subroutine tvs_ar_set_pointers(this)
    ! -- dummy
    class(TvsType) :: this
    ! -- local
    character(len=LENMEMPATH) :: stoMemoryPath
    ! -- formats
    character(len=*), parameter :: fmttvs = &
      "(1x,/1x,'TVS -- TIME-VARYING S PACKAGE, VERSION 1, 08/18/2021', &
      &' INPUT READ FROM MEMPATH ', A, //)"
    !
    write (this%iout, fmttvs) this%input_mempath
    !
    stoMemoryPath = create_mem_path(this%name_model, 'STO')
    call mem_setptr(this%integratechanges, 'INTEGRATECHANGES', stoMemoryPath)
    call mem_setptr(this%iusesy, 'IUSESY', stoMemoryPath)
    call mem_setptr(this%ss, 'SS', stoMemoryPath)
    call mem_setptr(this%sy, 'SY', stoMemoryPath)
    !
    ! -- Instruct STO to integrate storage changes, since TVS is active
    this%integratechanges = 1
    !
    ! -- set input mempath pointers
    call mem_setptr(this%ss_src, 'SS', this%input_mempath)
    call mem_setptr(this%sy_src, 'SY', this%input_mempath)
  end subroutine tvs_ar_set_pointers

  !> @brief Source TVS-specific options from the input memory path.
  !<
  subroutine tvs_source_package_options(this)
    ! -- dummy
    class(TvsType) :: this
    ! -- locals
    integer(I4B) :: isize
    ! -- formats
    character(len=*), parameter :: fmtdsci = &
      "(4X, 'DISABLE_STORAGE_CHANGE_INTEGRATION OPTION:', /, 6X, &
      &'Storage derivative terms will not be added to STO matrix formulation')"
    !
    ! -- DISABLE_STORAGE_CHANGE_INTEGRATION is a keyword; check via get_isize
    call get_isize('DISABLE_SC_INT', this%input_mempath, isize)
    if (isize > 0) then
      this%integratechanges = 0
      write (this%iout, fmtdsci)
    end if
  end subroutine tvs_source_package_options

  !> @brief Set SS and SY of the tracked rows and report each change
  !<
  subroutine tvs_apply_changes(this, nodeu, node)
    ! -- dummy
    class(TvsType) :: this
    integer(I4B), dimension(:), intent(in) :: nodeu
    integer(I4B), dimension(:), intent(in) :: node
    ! -- local
    type(TvsArgsType) :: a
    integer(I4B), dimension(2, size(nodeu)) :: status
    integer(I4B) :: i, n
    !
    a%nodes = this%dis%nodes
    a%nodesuser = size(this%ss_src)
    a%iusesy = this%iusesy
    a%ss = c_loc(this%ss)
    a%sy = c_loc(this%sy)
    a%ss_src = c_loc(this%ss_src)
    a%sy_src = c_loc(this%sy_src)
    call gwf_tvs_rs_apply(a, size(nodeu), nodeu, node, status)
    do i = 1, size(nodeu)
      n = node(i)
      call this%tvs_message(status(1, i), 'SS', n, this%ss)
      call this%tvs_message(status(2, i), 'SY', n, this%sy)
    end do
  end subroutine tvs_apply_changes

  !> @brief Write the messages for the status of one property of one row
  !<
  subroutine tvs_message(this, istatus, varname, node, vals)
    ! -- dummy
    class(TvsType) :: this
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
    character(len=*), parameter :: fmtserr = &
      "(1x, a, ' changed storage property ', a, ' is < 0 for cell ', a,' ', &
      &1pg15.6)"
    character(len=*), parameter :: fmtsyerr = &
      "(1x, a, ' cannot change ', a ,' for cell ', a, ' because SY is unused &
      &in this model (all ICONVERT flags are 0).')"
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
      write (errmsg, fmtserr) &
        trim(adjustl(this%packName)), varname, trim(cellstr), vals(node)
      call store_error(errmsg)
    case (TV_UNUSED)
      write (errmsg, fmtsyerr) trim(adjustl(this%packName)), varname, &
        trim(cellstr)
      call store_error(errmsg)
    end select
    if (this%iprpak /= 0) then
      write (this%iout, fmtvalchg) &
        trim(adjustl(this%packName)), varname, trim(cellstr), kper, vals(node)
    end if
  end subroutine tvs_message

  !> @brief Mark property changes as having occurred at (kper, kstp)
  !!
  !! Deferred procedure implementation called by the TvBaseType code when a
  !! property value change occurs at (kper, kstp).
  !<
  subroutine tvs_set_changed_at(this, kper, kstp)
    ! -- dummy
    class(TvsType) :: this
    integer(I4B), intent(in) :: kper
    integer(I4B), intent(in) :: kstp
    !
    ! -- No need to record TVS/STO changes, as no other packages cache
    ! -- Ss or Sy values
  end subroutine tvs_set_changed_at

  !> @brief Clear all per-node change flags
  !!
  !! Deferred procedure implementation called by the TvBaseType code when a
  !! new time step commences, indicating that any previously set per-node
  !! property value change flags should be reset.
  !<
  subroutine tvs_reset_change_flags(this)
    ! -- dummy
    class(TvsType) :: this
    !
    ! -- No need to record TVS/STO changes, as no other packages cache
    ! -- Ss or Sy values
  end subroutine tvs_reset_change_flags

  !> @brief Deallocate package memory
  !!
  !! Deallocate TVS package scalars and arrays.
  !<
  subroutine tvs_da(this)
    ! -- dummy
    class(TvsType) :: this
    !
    nullify (this%integratechanges)
    nullify (this%iusesy)
    nullify (this%ss)
    nullify (this%sy)
    nullify (this%ss_src)
    nullify (this%sy_src)
    call tvbase_da(this)
  end subroutine tvs_da

end module TvsModule
