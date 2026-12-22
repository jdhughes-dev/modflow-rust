module TspAdvModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DNODATA, LINELENGTH
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType, GridArgsType
  use TspFmiModule, only: TspFmiType
  use TspAdvOptionsModule, only: TspAdvOptionsType
  use MatrixBaseModule, only: MatrixBaseType, matrix_rs_add_values
  use LeastSquaresGradientModule, only: LeastSquaresGradientType
  use DisUtilsModule, only: node_distance
  use AdvSchemeEnumModule

  implicit none
  private
  public :: TspAdvType
  public :: AdvArgsType
  public :: adv_cr

  type, extends(NumericalPackageType) :: TspAdvType
    integer(I4B), pointer :: iadvwt => null() !< advection scheme. See ADV_SCHEME_* constants
    real(DP), pointer :: ats_percel => null() !< user-specified fractional number of cells advection can move a particle during one time step
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to model ibound
    type(TspFmiType), pointer :: fmi => null() !< pointer to fmi object
    real(DP), pointer :: eqnsclfac => null() !< governing equation scale factor; =1. for solute; =rhow*cpw for energy

    real(DP), dimension(:, :), allocatable :: rgrad !< UTVD gradient reconstruction matrix of each connection
    real(DP), dimension(:, :), allocatable :: dnm !< UTVD vector between the cells of each symmetric connection
    integer(I4B), dimension(:), allocatable :: addpos !< connection position of each matrix addition
    real(DP), dimension(:), allocatable :: addval !< value of each matrix addition
  contains

    procedure :: adv_df
    procedure :: adv_ar
    procedure :: adv_dt
    procedure :: adv_fc
    procedure :: adv_cq
    procedure :: adv_da

    procedure :: allocate_scalars
    procedure, private :: source_options
    procedure :: adv_args

  end type TspAdvType

  !> @brief Arrays of the Rust advection kernels
  !<
  type, bind(C) :: AdvArgsType
    integer(c_int) :: iadvwt
    real(c_double) :: eqnsclfac
    type(c_ptr) :: mask, ibound, flowja, rgrad, dnm
  end type AdvArgsType

  interface
    function tsp_adv_rs_fc(g, a, cnew, rhs, ipos, val, nadd) result(count) &
      bind(C, name='tsp_adv_rs_fc')
      import :: GridArgsType, AdvArgsType, c_int, c_double
      type(GridArgsType), intent(in) :: g
      type(AdvArgsType), intent(in) :: a
      real(c_double), dimension(*), intent(in) :: cnew
      real(c_double), dimension(*), intent(inout) :: rhs
      integer(c_int), dimension(*), intent(inout) :: ipos
      real(c_double), dimension(*), intent(inout) :: val
      integer(c_int), value :: nadd
      integer(c_int) :: count
    end function tsp_adv_rs_fc
    subroutine tsp_adv_rs_cq(g, a, cnew, flowja) bind(C, name='tsp_adv_rs_cq')
      import :: GridArgsType, AdvArgsType, c_double
      type(GridArgsType), intent(in) :: g
      type(AdvArgsType), intent(in) :: a
      real(c_double), dimension(*), intent(in) :: cnew
      real(c_double), dimension(*), intent(inout) :: flowja
    end subroutine tsp_adv_rs_cq
    function tsp_adv_rs_dt(g, a, ats_percel, gwfsat, thetam, nrmax) &
      result(dtmax) bind(C, name='tsp_adv_rs_dt')
      import :: GridArgsType, AdvArgsType, c_int, c_double
      type(GridArgsType), intent(in) :: g
      type(AdvArgsType), intent(in) :: a
      real(c_double), value :: ats_percel
      real(c_double), dimension(*), intent(in) :: gwfsat
      real(c_double), dimension(*), intent(in) :: thetam
      integer(c_int), intent(out) :: nrmax
      real(c_double) :: dtmax
    end function tsp_adv_rs_dt
  end interface

contains

  !> @brief Create a new ADV object
  !!
  !!  Create a new ADV package
  !<
  subroutine adv_cr(advobj, name_model, input_mempath, inunit, iout, fmi, &
                    eqnsclfac)
    ! -- dummy
    type(TspAdvType), pointer :: advobj
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: input_mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    type(TspFmiType), intent(in), target :: fmi
    real(DP), intent(in), pointer :: eqnsclfac !< governing equation scale factor
    !
    ! -- Create the object
    allocate (advobj)
    !
    ! -- create name and memory path
    call advobj%set_names(1, name_model, 'ADV', 'ADV', input_mempath)
    !
    ! -- Allocate scalars
    call advobj%allocate_scalars()
    !
    ! -- Set variables
    advobj%inunit = inunit
    advobj%iout = iout
    advobj%fmi => fmi
    advobj%eqnsclfac => eqnsclfac
  end subroutine adv_cr

  !> @brief Define ADV object
  !!
  !! Define the ADV package
  !<
  subroutine adv_df(this, adv_options)
    ! -- dummy
    class(TspAdvType) :: this
    type(TspAdvOptionsType), optional, intent(in) :: adv_options !< the optional options, for when not constructing from file
    ! -- local
    character(len=*), parameter :: fmtadv = &
      "(1x,/1x,'ADV -- ADVECTION PACKAGE, VERSION 1, 8/25/2017', &
      &' INPUT READ FROM MEMPATH: ', A, //)"
    !
    ! -- Read or set advection options
    if (.not. present(adv_options)) then
      !
      ! --print a message identifying the advection package.
      write (this%iout, fmtadv) this%input_mempath
      !
      ! --read options from file
      call this%source_options()
    else
      !
      ! --set options from input arg
      this%iadvwt = adv_options%iAdvScheme
    end if
  end subroutine adv_df

  !> @brief Allocate and read method for package
  !!
  !!  Method to allocate and read static data for the ADV package.
  !<
  subroutine adv_ar(this, dis, ibound)
    ! -- modules
    use SimModule, only: store_error
    ! -- dummy
    class(TspAdvType) :: this
    class(DisBaseType), pointer, intent(in) :: dis
    integer(I4B), dimension(:), pointer, contiguous, intent(in) :: ibound
    ! -- local
    integer(I4B) :: iadvwt_value
    integer(I4B) :: i
    integer(I4B) :: n
    integer(I4B) :: m
    integer(I4B) :: ipos
    integer(I4B) :: isympos
    integer(I4B) :: nja
    type(LeastSquaresGradientType) :: gradient
    real(DP), dimension(3) :: d
    ! -- adv pointers to arguments that were passed in
    this%dis => dis
    this%ibound => ibound
    nja = this%dis%con%nja
    allocate (this%addpos(2 * nja))
    allocate (this%addval(2 * nja))
    !
    ! -- check the interpolation scheme
    iadvwt_value = this%iadvwt ! Dereference iadvwt to work with case statement
    select case (iadvwt_value)
    case (ADV_SCHEME_UPSTREAM, ADV_SCHEME_CENTRAL, ADV_SCHEME_TVD)
    case (ADV_SCHEME_UTVD)
      !
      ! -- gradient reconstruction matrix of each cell, by connection
      gradient = LeastSquaresGradientType(this%dis)
      allocate (this%rgrad(3, nja))
      do ipos = 1, nja
        do i = 1, 3
          this%rgrad(i, ipos) = DZERO
        end do
      end do
      do n = 1, this%dis%nodes
        do ipos = this%dis%con%ia(n) + 1, this%dis%con%ia(n + 1) - 1
          do i = 1, 3
            this%rgrad(i, ipos) = &
              gradient%R(n)%data(i, ipos - this%dis%con%ia(n))
          end do
        end do
      end do
      !
      ! -- vector between the cells of each connection
      allocate (this%dnm(3, this%dis%con%njas))
      do isympos = 1, this%dis%con%njas
        do i = 1, 3
          this%dnm(i, isympos) = DZERO
        end do
      end do
      do n = 1, this%dis%nodes
        do ipos = this%dis%con%ia(n) + 1, this%dis%con%ia(n + 1) - 1
          m = this%dis%con%ja(ipos)
          if (m <= n) cycle
          isympos = this%dis%con%jas(ipos)
          d = node_distance(this%dis, n, m)
          do i = 1, 3
            this%dnm(i, isympos) = d(i)
          end do
        end do
      end do
    case default
      call store_error("Unknown advection scheme", terminate=.TRUE.)
    end select
  end subroutine adv_ar

  !> @brief  Calculate maximum time step length
  !!
  !!  Return the largest time step that meets stability constraints
  !<
  subroutine adv_dt(this, dtmax, msg, thetam)
    ! dummy
    class(TspAdvType) :: this !< this instance
    real(DP), intent(out) :: dtmax !< maximum allowable dt subject to stability constraint
    character(len=*), intent(inout) :: msg !< package/cell dt constraint message
    real(DP), dimension(:), intent(in) :: thetam !< porosity
    ! local
    integer(I4B) :: nrmax
    character(len=LINELENGTH) :: cellstr
    !
    msg = ''
    dtmax = DNODATA
    !
    ! -- no constraint without a fractional cell distance (also when ADV is
    !    inactive and the grid is not set)
    if (this%ats_percel == DNODATA) return
    !
    dtmax = tsp_adv_rs_dt(this%dis%rs_args(), this%adv_args(), &
                          this%ats_percel, this%fmi%gwfsat, thetam, nrmax)
    if (nrmax > 0) then
      call this%dis%noder_to_string(nrmax, cellstr)
      write (msg, *) adjustl(trim(this%memoryPath))//'-'//trim(cellstr)
    end if
  end subroutine adv_dt

  !> @brief  Fill coefficient method for ADV package
  !!
  !!  Method to calculate coefficients and fill amat and rhs.
  !<
  subroutine adv_fc(this, nodes, matrix_sln, idxglo, cnew, rhs)
    ! -- dummy
    class(TspAdvType) :: this !< this instance
    integer(I4B), intent(in) :: nodes !< number of nodes
    class(MatrixBaseType), pointer :: matrix_sln !< pointer to solution matrix
    integer(I4B), intent(in), dimension(:) :: idxglo !< global indices for matrix
    real(DP), intent(in), dimension(:), target :: cnew !< new concentration/temperature values
    real(DP), dimension(:), intent(inout) :: rhs !< right-hand side vector
    ! -- local
    integer(I4B) :: nadd
    real(DP), dimension(:), pointer, contiguous :: amat
    !
    nadd = tsp_adv_rs_fc(this%dis%rs_args(), this%adv_args(), cnew, rhs, &
                         this%addpos, this%addval, size(this%addpos))
    amat => matrix_sln%get_values()
    call matrix_rs_add_values(nadd, this%addpos, this%addval, size(idxglo), &
                              idxglo, size(amat), amat)
  end subroutine adv_fc

  !> @brief Calculate advection contribution to flowja
  !<
  subroutine adv_cq(this, cnew, flowja)
    ! -- dummy
    class(TspAdvType) :: this
    real(DP), intent(in), dimension(:), target :: cnew
    real(DP), intent(inout), dimension(:) :: flowja
    !
    call tsp_adv_rs_cq(this%dis%rs_args(), this%adv_args(), cnew, flowja)
  end subroutine adv_cq

  !> @brief Arguments of the Rust advection kernels
  !<
  function adv_args(this) result(a)
    class(TspAdvType), target :: this
    type(AdvArgsType) :: a
    !
    a%iadvwt = this%iadvwt
    a%eqnsclfac = this%eqnsclfac
    a%mask = c_loc(this%dis%con%mask)
    a%ibound = c_loc(this%ibound)
    a%flowja = c_loc(this%fmi%gwfflowja)
    a%rgrad = c_null_ptr
    a%dnm = c_null_ptr
    if (allocated(this%rgrad)) a%rgrad = c_loc(this%rgrad)
    if (allocated(this%dnm)) a%dnm = c_loc(this%dnm)
  end function adv_args

  !> @brief Deallocate memory
  !<
  subroutine adv_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(TspAdvType) :: this
    !
    ! -- Deallocate arrays
    if (allocated(this%rgrad)) deallocate (this%rgrad)
    if (allocated(this%dnm)) deallocate (this%dnm)
    if (allocated(this%addpos)) deallocate (this%addpos)
    if (allocated(this%addval)) deallocate (this%addval)
    !
    ! -- nullify pointers
    this%ibound => null()
    !
    ! -- Scalars
    call mem_deallocate(this%iadvwt)
    call mem_deallocate(this%ats_percel)
    !
    ! -- deallocate parent
    call this%NumericalPackageType%da()
  end subroutine adv_da

  !> @brief Allocate scalars specific to the streamflow energy transport (SFE)
  !! package.
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    ! -- dummy
    class(TspAdvType) :: this
    ! -- local
    !
    ! -- allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()
    !
    ! -- Allocate
    call mem_allocate(this%iadvwt, 'IADVWT', this%memoryPath)
    call mem_allocate(this%ats_percel, 'ATS_PERCEL', this%memoryPath)
    !
    ! -- Initialize
    this%iadvwt = ADV_SCHEME_UPSTREAM
    this%ats_percel = DNODATA
    !
    ! -- Advection creates an asymmetric coefficient matrix
    this%iasym = 1
  end subroutine allocate_scalars

  !> @brief Source input options
  !<
  subroutine source_options(this)
    ! -- modules
    use KindModule, only: LGP
    use ConstantsModule, only: LENVARNAME
    use SimVariablesModule, only: errmsg
    use SimModule, only: store_error, store_error_filename
    use MemoryManagerExtModule, only: mem_set_value
    ! -- dummy
    class(TspAdvType) :: this
    ! -- locals
    character(len=LENVARNAME), dimension(4) :: scheme = &
      &[character(len=LENVARNAME) :: 'UPSTREAM', 'CENTRAL', 'TVD', 'UTVD']
    logical(LGP) :: found_scheme, found_atspercel
    ! -- formats
    character(len=*), parameter :: fmtiadvwt = &
      &"(4x,'ADVECTION WEIGHTING SCHEME HAS BEEN SET TO: ', a)"

    ! update defaults with input sourced values
    call mem_set_value(this%iadvwt, 'SCHEME', this%input_mempath, &
                       scheme, found_scheme)
    call mem_set_value(this%ats_percel, 'ATS_PERCEL', this%input_mempath, &
                       found_atspercel)

    if (found_scheme) then
      ! should currently be set to index of scheme names
      if (this%iadvwt == 0) then
        write (errmsg, '(a, a)') &
          'Unknown scheme, must be "UPSTREAM", "CENTRAL", "TVD" or "UTVD"'
        call store_error(errmsg)
        call store_error_filename(this%input_fname)
      else
        ! scheme parameters are 0 based
        this%iadvwt = this%iadvwt - 1
      end if
    end if

    if (found_atspercel) then
      if (this%ats_percel == DZERO) this%ats_percel = DNODATA
    end if

    ! log options
    write (this%iout, '(1x,a)') 'PROCESSING ADVECTION OPTIONS'
    if (found_scheme) then
      write (this%iout, fmtiadvwt) trim(scheme(this%iadvwt + 1))
    end if
    if (found_atspercel) then
      write (this%iout, '(4x,a,1pg15.6)') &
        'User-specified fractional cell distance for adaptive time &
        &steps: ', this%ats_percel
    end if
    write (this%iout, '(1x,a)') 'END OF ADVECTION OPTIONS'
  end subroutine source_options

end module TspAdvModule
