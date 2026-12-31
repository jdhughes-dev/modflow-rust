module GwfModule

  use KindModule, only: DP, I4B
  use ConstantsModule, only: LENFTYPE, LENMEMPATH, LENPAKLOC, DZERO, &
                             DTEN, LENPACKAGETYPE, LENPACKAGENAME
  use SimModule, only: count_errors, store_error, store_error_filename, &
                       give_rust_warnings
  use BaseModelModule, only: BaseModelType
  use SimVariablesModule, only: errmsg
  use NumericalModelModule, only: NumericalModelType
  use BndModule, only: BndType, BndFcArgsType, BndCfArgsType, AddBndToList, &
                       GetBndFromList
  use BndExtModule, only: BndExtType
  use BaseDisModule, only: GridArgsType
  use GwfIcModule, only: GwfIcType
  use GwfNpfModule, only: GwfNpfType, NpfObjectArgsType, NpfCfArgsType
  use Xt3dModule, only: Xt3dType, Xt3dStageArgsType
  use GwfBuyModule, only: GwfBuyType, BuyObjectArgsType, &
                          BuyBndCfArgsType
  use GwfVscModule, only: GwfVscType
  use GwfHfbModule, only: GwfHfbType
  use GwfStoModule, only: GwfStoType, StoObjectArgsType
  use StorageProviderModule, only: StorageProviderType
  use GwfCsubModule, only: GwfCsubType, CsubStageArgsType
  use GwfMvrModule, only: GwfMvrType
  use BudgetModule, only: BudgetType
  use GwfOcModule, only: GwfOcType
  use GhostNodeModule, only: GhostNodeType, gnc_cr, GncObjectArgsType
  use GwfObsModule, only: GwfObsType, gwf_obs_cr
  use MatrixBaseModule
  use VectorBaseModule
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr, &
                           c_associated, c_char, c_null_char

  implicit none

  private
  public :: gwf_cr
  public :: GwfModelType
  public :: CastAsGwfModel
  public :: GWF_NBASEPKG, GWF_NMULTIPKG
  public :: GWF_BASEPKG, GWF_MULTIPKG

  !> @brief Packages of a GWF model, for the order of its stages in Rust
  type, bind(C) :: GwfPackagesType
    integer(c_int) :: innpf, inbuy, inhfb, ingnc, insto, incsub, inmvr, nbnd
    integer(c_int) :: npf_inewton, sto_inewton, csub_inewton, invsc, inoc
  end type GwfPackagesType

  !> @brief Stage arguments of a GWF model for Rust; each is null when the
  !! Fortran runs the stage
  type, bind(C) :: GwfModelArgsType
    ! -- in the order of GwfModelArgs (rust/src/model/ground_water_flow/gwf/ffi.rs)
    type(GwfPackagesType) :: p
    type(c_ptr) :: bnd_inewton !< Newton-Raphson flag of each boundary package
    type(c_ptr) :: bnd_fc !< fc arguments of each boundary package
    type(c_ptr) :: bnd_cf !< cf arguments of each boundary package
    type(c_ptr) :: buy_bnd !< BUY terms of each boundary package
    type(c_ptr) :: npf_cf !< NPF cf arguments
    type(c_ptr) :: sto !< what the STO object holds
    type(c_ptr) :: csub !< fc stage arguments
    type(c_ptr) :: buy !< what the BUY object holds
    type(c_ptr) :: npf !< what the NPF object holds
    type(c_ptr) :: gnc !< what the GNC object holds
    type(c_ptr) :: mvr !< the model's own movers in Rust, or null
    type(c_ptr) :: xt3d !< XT3D stage arguments of NPF, or null
  end type GwfModelArgsType

  !> @brief Solution arrays of a GWF model for the fc stages run from Rust
  type, bind(C) :: GwfMatrixArgsType
    integer(c_int) :: nodes, nja, namat, nrhs
    type(c_ptr) :: xold, x, rhs, ia, idxglo, amat
  end type GwfMatrixArgsType

  !> Newton under-relaxation of the model for a solution run from Rust:
  !! kind 0 for none, 1 for NPF's alone, 2 when packages with their own
  !! equations take part, so the Fortran runs it
  type, bind(C) :: GwfNurArgsType
    integer(c_int) :: kind, nodes
    type(c_ptr) :: ibound, icelltype, ibotnode, bot
  end type GwfNurArgsType

  !> Pseudo-transient continuation of the model for a solution run from
  !! Rust: iptct above 0 when the model uses it in this time step
  type, bind(C) :: GwfPtcArgsType
    integer(c_int) :: iptct, nodes
    real(c_double) :: delt
    type(c_ptr) :: ibound
    type(GridArgsType) :: grid
  end type GwfPtcArgsType

  !> The mover arrays of a package for the model reset of a solution run
  !! from Rust
  type, bind(C) :: MvrResetArgsType
    integer(c_int) :: nproviders, nreceivers
    type(c_ptr) :: qfrommvr0, qfrommvr, qtomvr, qtformvr, qformvr
  end type MvrResetArgsType

  !> The model reset of a solution run from Rust: the movers of its
  !! packages
  type, bind(C) :: GwfResetArgsType
    integer(c_int) :: n
    type(c_ptr) :: movers
  end type GwfResetArgsType

  type, bind(C) :: GwfFlowArgsType
    integer(c_int) :: nodes, nja, isuppress_output
    type(c_ptr) :: xold, x, ia, flowja
  end type GwfFlowArgsType

  ! -- stage codes (rust/src/model/ground_water_flow/gwf.rs)
  integer(I4B), parameter :: NPF_CF = 1, BUY_CF = 2, BND_CF = 3, &
                             BUY_CF_BND = 4, NPF_CF_MSG = 5
  integer(I4B), parameter :: NPF_FC = 11, BUY_FC = 12, HFB_FC = 13, &
                             GNC_FC = 14, STO_FC = 15, CSUB_FC = 16, &
                             MVR_FC = 17, BND_FC = 18, CSUB_CHECK = 19
  integer(I4B), parameter :: NPF_FN = 21, BUY_FN = 22, GNC_FN = 23, &
                             STO_FN = 24, CSUB_FN = 25, BND_FN = 26
  integer(I4B), parameter :: FLOWJA_ZERO = 30, NPF_CQ = 31, BUY_CQ = 32, &
                             HFB_CQ = 33, GNC_CQ = 34, STO_CQ = 35, &
                             CSUB_CQ = 36, BND_CQ = 37, BND_BUDOBJ = 38
  integer(I4B), parameter :: FLOWJA_DIAGSUM = 40, BUDGET_RESET = 41, &
                             STO_BD = 42, CSUB_BD = 43, MVR_BD = 44, &
                             BND_BD = 45, NPF_SPDIS = 46
  integer(I4B), parameter :: OBS_OT = 50, CSUB_OBS_OT = 51, BND_OBS_OT = 52, &
                             STO_SAVE = 53, NPF_SAVE = 54, CSUB_SAVE = 55, &
                             BND_SAVE_MODEL = 56, BND_SAVE_PACKAGE = 57, &
                             MVR_SAVE = 58, NPF_PRINT = 59, GNC_PRINT = 60, &
                             BND_PRINT_MODEL = 61, BND_PRINT_PACKAGE = 62, &
                             MVR_PRINT = 63, CSUB_DV = 64, BUY_DV = 65, &
                             VSC_DV = 66, BND_DV = 67, OC_OT = 68, &
                             BND_BDSUMMARY = 69, MVR_BDSUMMARY = 70, &
                             BUDGET_FINALIZE = 71, BUDGET_PRINT = 72, &
                             BUDGET_CSV = 73, TIMES_PRINT = 74, NOT_CONVERGED = 75
  integer(I4B), parameter :: NPF_RP = 80, BUY_RP = 81, VSC_RP = 82, &
                             HFB_RP = 83, OC_RP = 84, STO_RP = 85, &
                             CSUB_RP = 86, MVR_RP = 87, BND_RP = 88, &
                            BND_RP_LOG = 89, BND_RP_OBS = 90, STEADY_CHECK = 91, &
                             CSUB_RP_OBS = 92
  integer(I4B), parameter :: VSC_AD = 100, NPF_AD = 101, STO_AD = 102, &
                             CSUB_AD = 103, BUY_AD = 104, MVR_AD = 105, &
                             BND_AD = 106, VSC_AD_BND = 107, BND_CK = 108, &
                             OBS_AD = 109, BND_CK_MSG = 110
  !> how a boundary package reads its period input (gwf_rs_bnd_flags)
  integer(I4B), parameter :: BND_ARRAYS = 1, BND_ARRAYGRID = 2, BND_EXT = 4, &
                             BND_OBS = 8

  interface
    function gwf_rs_create(path, con_path) result(h) &
      bind(C, name='gwf_rs_create')
      import :: c_ptr, c_char
      character(kind=c_char), dimension(*), intent(in) :: path, con_path
      type(c_ptr) :: h
    end function gwf_rs_create
    subroutine gwf_rs_free(h) bind(C, name='gwf_rs_free')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine gwf_rs_free
    subroutine gwf_rs_set(h, a) bind(C, name='gwf_rs_set')
      import :: c_ptr, GwfModelArgsType
      type(c_ptr), value :: h
      type(GwfModelArgsType), intent(in) :: a
    end subroutine gwf_rs_set
    function gwf_rs_rp_next(h, p, readnewdata, next, code, ip) result(more) &
      bind(C, name='gwf_rs_rp_next')
      import :: c_ptr, GwfPackagesType, c_int
      type(c_ptr), value :: h
      type(GwfPackagesType), intent(in) :: p
      integer(c_int), value :: readnewdata
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_rp_next
    subroutine gwf_rs_oc_set(h, input, n, lencname, cnames, psms, idataun) &
      bind(C, name='gwf_rs_oc')
      import :: c_ptr, c_char, c_int
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: input, cnames
      integer(c_int), value :: n, lencname
      type(c_ptr), dimension(*), intent(in) :: psms
      integer(c_int), dimension(*), intent(in) :: idataun
    end subroutine gwf_rs_oc_set
    subroutine gwf_rs_bnd_flags_set(h, n, flags, tops) &
      bind(C, name='gwf_rs_bnd_flags')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int), value :: n
      integer(c_int), dimension(*), intent(in) :: flags
      type(c_ptr), dimension(*), intent(in) :: tops
    end subroutine gwf_rs_bnd_flags_set
    subroutine gwf_rs_input(h, ftype, path) bind(C, name='gwf_rs_input')
      import :: c_ptr, c_char
      type(c_ptr), value :: h
      character(kind=c_char), dimension(*), intent(in) :: ftype, path
    end subroutine gwf_rs_input
    subroutine gwf_rs_packages(h, nbnd, lenpath, bnd_path, lentext, &
                               bnd_text, lenftype, ftype, distype) &
      bind(C, name='gwf_rs_packages')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      integer(c_int), value :: nbnd, lenpath, lentext, lenftype, distype
      character(kind=c_char), dimension(*), intent(in) :: bnd_path, bnd_text, &
                                                          ftype
    end subroutine gwf_rs_packages
    function gwf_rs_message_count(h) result(n) &
      bind(C, name='gwf_rs_message_count')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      integer(c_int) :: n
    end function gwf_rs_message_count
    subroutine gwf_rs_message(h, i, out, len) bind(C, name='gwf_rs_message')
      import :: c_ptr, c_int, c_char
      type(c_ptr), value :: h
      integer(c_int), value :: i, len
      character(kind=c_char), dimension(*), intent(inout) :: out
    end subroutine gwf_rs_message
    function gwf_rs_ad_next(h, p, isimcheck, irestore, nodes, x, xold, next, &
                            code, ip) result(more) &
      bind(C, name='gwf_rs_ad_next')
      import :: c_ptr, GwfPackagesType, c_int, c_double
      type(c_ptr), value :: h
      type(GwfPackagesType), intent(in) :: p
      integer(c_int), value :: isimcheck, irestore, nodes
      real(c_double), dimension(*), intent(inout) :: x, xold
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_ad_next
    function gwf_rs_cf_next(h, kiter, hnew, next, code, ip) result(more) &
      bind(C, name='gwf_rs_cf_next')
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h
      integer(c_int), value :: kiter
      real(c_double), dimension(*), intent(in) :: hnew
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_cf_next
    function gwf_rs_fc_next(h, inwtflag, a, next, code, ip) result(more) &
      bind(C, name='gwf_rs_fc_next')
      import :: c_ptr, c_int, GwfMatrixArgsType
      type(c_ptr), value :: h
      integer(c_int), value :: inwtflag
      type(GwfMatrixArgsType), intent(in) :: a
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_fc_next
    function gwf_rs_cq_next(h, a, next, code, ip) result(more) &
      bind(C, name='gwf_rs_cq_next')
      import :: c_ptr, c_int, GwfFlowArgsType
      type(c_ptr), value :: h
      type(GwfFlowArgsType), intent(in) :: a
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_cq_next
    function gwf_rs_bd_next(h, budget, nodes, nja, ia, flowja, next, code, &
                            ip) result(more) bind(C, name='gwf_rs_bd_next')
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h
      type(c_ptr), value :: budget
      integer(c_int), value :: nodes, nja
      integer(c_int), dimension(*), intent(in) :: ia
      real(c_double), dimension(*), intent(inout) :: flowja
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_bd_next
    function gwf_rs_ot_next(h, budget, ibudfl, icnvg, ipflag, next, code, &
                            ip) result(more) bind(C, name='gwf_rs_ot_next')
      import :: c_ptr, c_int
      type(c_ptr), value :: h
      type(c_ptr), value :: budget
      integer(c_int), value :: ibudfl, icnvg, ipflag
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function gwf_rs_ot_next
  end interface

  type, extends(NumericalModelType) :: GwfModelType

    type(GwfIcType), pointer :: ic => null() ! initial conditions package
    type(GwfNpfType), pointer :: npf => null() ! node property flow package
    type(Xt3dType), pointer :: xt3d => null() ! xt3d option for npf
    type(GwfBuyType), pointer :: buy => null() ! buoyancy package
    type(GwfVscType), pointer :: vsc => null() ! viscosity package
    type(GwfStoType), pointer :: sto => null() ! storage package
    class(StorageProviderType), pointer :: storage_provider => null() ! STO volumes
    type(GwfCsubType), pointer :: csub => null() ! subsidence package
    type(GwfOcType), pointer :: oc => null() ! output control package
    type(GhostNodeType), pointer :: gnc => null() ! ghost node correction package
    type(GwfHfbType), pointer :: hfb => null() ! hydraulic flow barrier package
    type(GwfMvrType), pointer :: mvr => null() ! water mover package
    type(GwfObsType), pointer :: obs => null() ! observation package
    type(BudgetType), pointer :: budget => null() ! budget object
    integer(I4B), pointer :: inic => null() ! IC enabled flag
    integer(I4B), pointer :: inoc => null() ! unit number OC
    integer(I4B), pointer :: innpf => null() ! NPF enabled flag
    integer(I4B), pointer :: inbuy => null() ! unit number BUY
    integer(I4B), pointer :: invsc => null() ! unit number VSC
    integer(I4B), pointer :: insto => null() ! STO enabled flag
    integer(I4B), pointer :: incsub => null() ! unit number CSUB
    integer(I4B), pointer :: inmvr => null() ! unit number MVR
    integer(I4B), pointer :: inhfb => null() ! unit number HFB
    integer(I4B), pointer :: ingnc => null() ! unit number GNC
    integer(I4B), pointer :: inobs => null() ! unit number OBS
    integer(I4B), pointer :: iss => null() ! steady state flag
    integer(I4B), pointer :: inewtonur => null() ! newton under relaxation flag

    type(c_ptr) :: rs = c_null_ptr !< stage arguments in Rust
    logical :: rs_each_cf = .true. !< set them for each cf, until gwf_ad is used
    type(GwfMatrixArgsType) :: rsmatrix !< matrix arguments of a solution run from Rust
    type(GwfNurArgsType) :: rsnur !< Newton under-relaxation of a solution run from Rust
    type(GwfPtcArgsType) :: rsptc !< PTC of a solution run from Rust
    type(MvrResetArgsType), dimension(:), allocatable :: rsmvr !< package movers to reset
    type(GwfResetArgsType) :: rsreset !< model reset of a solution run from Rust
  contains

    procedure :: model_df => gwf_df
    procedure :: model_ac => gwf_ac
    procedure :: model_mc => gwf_mc
    procedure :: model_ar => gwf_ar
    procedure :: model_rp => gwf_rp
    procedure :: model_ad => gwf_ad
    procedure :: model_cf => gwf_cf
    procedure :: model_fc => gwf_fc
    procedure, private :: gwf_packages
    procedure :: gwf_rs_refresh
    procedure, private :: gwf_rs_init
    procedure, private :: gwf_rs_oc
    procedure, private :: gwf_rs_bnd_flags
    procedure, private :: bnd_ck_errors
    procedure :: gwf_rp_stage
    procedure :: gwf_ad_stage
    procedure :: gwf_cf_stage
    procedure :: gwf_fc_stage
    procedure :: gwf_rs_solve_args
    procedure :: gwf_rs_interface_args
    procedure, private :: gwf_rs_matrix_args
    procedure :: gwf_rs_da
    procedure :: model_cc => gwf_cc
    procedure :: model_ptcchk => gwf_ptcchk
    procedure :: model_ptc => gwf_ptc
    procedure :: model_nur => gwf_nur
    procedure :: model_cq => gwf_cq
    procedure :: model_bd => gwf_bd
    procedure :: model_ot => gwf_ot
    procedure :: model_dt => gwf_dt
    procedure :: model_fp => gwf_fp
    procedure :: model_da => gwf_da
    procedure :: model_bdentry => gwf_bdentry
    procedure :: get_iasym => gwf_get_iasym
    ! -- private
    procedure :: allocate_scalars
    procedure :: package_create
    procedure :: ftype_check
    procedure, private :: create_packages
    procedure, private :: create_bndpkgs
    procedure, private :: log_namfile_options
    procedure, private :: steady_period_check
    !
  end type GwfModelType

  !> @brief GWF base package array descriptors
  !!
  !! GWF6 model base package types.  Only listed packages are candidates
  !! for input and these will be loaded in the order specified.
  !<
  integer(I4B), parameter :: GWF_NBASEPKG = 50
  character(len=LENPACKAGETYPE), dimension(GWF_NBASEPKG) :: GWF_BASEPKG
  data GWF_BASEPKG/'DIS6 ', 'DISV6', 'DISU6', '     ', '     ', & !  5
                  &'NPF6 ', 'BUY6 ', 'VSC6 ', 'GNC6 ', '     ', & ! 10
                  &'HFB6 ', 'STO6 ', 'IC6  ', 'CSUB6', '     ', & ! 15
                  &'MVR6 ', 'OC6  ', 'OBS6 ', '     ', '     ', & ! 20
                  &30*'     '/ ! 50

  !> @brief GWF multi package array descriptors
  !!
  !! GWF6 model multi-instance package types.  Only listed packages are
  !! candidates for input and these will be loaded in the order specified.
  !<
  integer(I4B), parameter :: GWF_NMULTIPKG = 50
  character(len=LENPACKAGETYPE), dimension(GWF_NMULTIPKG) :: GWF_MULTIPKG
  data GWF_MULTIPKG/'WEL6 ', 'DRN6 ', 'RIV6 ', 'GHB6 ', '     ', & !  5
                   &'RCH6 ', 'EVT6 ', 'CHD6 ', '     ', '     ', & ! 10
                   &'MAW6 ', 'SFR6 ', 'LAK6 ', 'UZF6 ', 'API6 ', & ! 15
                   &35*'     '/ ! 50

  ! -- size of supported model package arrays
  integer(I4B), parameter :: NIUNIT_GWF = GWF_NBASEPKG + GWF_NMULTIPKG

contains

  !> @brief Create a new groundwater flow model object
  !!
  !! (1) creates model object and add to modellist
  !! (2) assign values
  !!
  !<
  subroutine gwf_cr(filename, id, modelname)
    ! -- modules
    use ListsModule, only: basemodellist
    use BaseModelModule, only: AddBaseModelToList
    use ConstantsModule, only: LINELENGTH
    use MemoryHelperModule, only: create_mem_path
    use MemoryManagerExtModule, only: mem_set_value
    use SimVariablesModule, only: idm_context
    use GwfNamInputModule, only: GwfNamParamFoundType
    use BudgetModule, only: budget_cr
    ! -- dummy
    character(len=*), intent(in) :: filename !< input file
    integer(I4B), intent(in) :: id !< consecutive model number listed in mfsim.nam
    character(len=*), intent(in) :: modelname !< name of the model
    ! -- local
    type(GwfModelType), pointer :: this
    class(BaseModelType), pointer :: model
    character(len=LENMEMPATH) :: input_mempath
    character(len=LINELENGTH) :: lst_fname
    type(GwfNamParamFoundType) :: found
    ! -- format
    !
    ! -- Allocate a new GWF Model (this) and add it to basemodellist
    allocate (this)
    !
    ! -- Set memory path before allocation in memory manager can be done
    this%memoryPath = create_mem_path(modelname)
    !
    call this%allocate_scalars(modelname)
    model => this
    call AddBaseModelToList(basemodellist, model)
    !
    ! -- Assign values
    this%filename = filename
    this%name = modelname
    this%macronym = 'GWF'
    this%id = id
    !
    ! -- set input model namfile memory path
    input_mempath = create_mem_path(modelname, 'NAM', idm_context)
    !
    ! -- copy option params from input context
    call mem_set_value(lst_fname, 'LIST', input_mempath, found%list)
    call mem_set_value(this%inewton, 'NEWTON', input_mempath, found%newton)
    call mem_set_value(this%inewtonur, 'UNDER_RELAXATION', input_mempath, &
                       found%under_relaxation)
    call mem_set_value(this%iprpak, 'PRINT_INPUT', input_mempath, &
                       found%print_input)
    call mem_set_value(this%iprflow, 'PRINT_FLOWS', input_mempath, &
                       found%print_flows)
    call mem_set_value(this%ipakcb, 'SAVE_FLOWS', input_mempath, found%save_flows)
    !
    ! -- create the list file
    call this%create_lstfile(lst_fname, filename, found%list, &
                             'GROUNDWATER FLOW MODEL (GWF)')
    !
    ! -- activate save_flows if found
    if (found%save_flows) then
      this%ipakcb = -1
    end if
    !
    ! -- log set options
    if (this%iout > 0) then
      call this%log_namfile_options(found)
    end if
    !
    ! -- Create utility objects
    call budget_cr(this%budget, this%name)
    !
    ! -- create model packages
    call this%create_packages()
  end subroutine gwf_cr

  !> @brief Define packages of the model
  !!
  !! (1) call df routines for each package
  !! (2) set gwf variables and pointers
  !!
  !<
  subroutine gwf_df(this)
    ! -- modules
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    !
    ! -- Define packages and utility objects
    call this%dis%dis_df()
    call this%npf%npf_df(this%dis, this%xt3d, this%ingnc, this%invsc)
    call this%oc%oc_df()
    call this%budget%budget_df(NIUNIT_GWF, 'VOLUME', 'L**3')
    if (this%inbuy > 0) call this%buy%buy_df(this%dis)
    if (this%invsc > 0) call this%vsc%vsc_df(this%dis)
    if (this%ingnc > 0) call this%gnc%gnc_df(this)
    !
    ! -- Assign or point model members to dis members
    !    this%neq will be incremented if packages add additional unknowns
    this%neq = this%dis%nodes
    this%nja = this%dis%nja
    this%ia => this%dis%con%ia
    this%ja => this%dis%con%ja
    !
    ! -- Allocate model arrays, now that neq and nja are known
    call this%allocate_arrays()
    !
    ! -- Define packages and assign iout for time series managers
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_df(this%neq, this%dis)
    end do
    !
    ! -- Store information needed for observations
    call this%obs%obs_df(this%iout, this%name, 'GWF', this%dis)
  end subroutine gwf_df

  !> @brief Add the internal connections of this model to the sparse matrix
  !<
  subroutine gwf_ac(this, sparse)
    ! -- modules
    use SparseModule, only: sparsematrix
    ! -- dummy
    class(GwfModelType) :: this
    type(sparsematrix), intent(inout) :: sparse
    ! -- local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    !
    ! -- Add the primary grid connections of this model to sparse
    call this%dis%dis_ac(this%moffset, sparse)
    !
    ! -- Add any additional connections that NPF may need
    if (this%innpf > 0) call this%npf%npf_ac(this%moffset, sparse)
    !
    ! -- Add any package connections
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ac(this%moffset, sparse)
    end do
    !
    ! -- If GNC is active, then add the gnc connections to sparse
    if (this%ingnc > 0) call this%gnc%gnc_ac(sparse)
  end subroutine gwf_ac

  !> @brief Map the positions of this models connections in the
  !! numerical solution coefficient matrix.
  !<
  subroutine gwf_mc(this, matrix_sln)
    ! -- dummy
    class(GwfModelType) :: this
    class(MatrixBaseType), pointer :: matrix_sln
    ! -- local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    !
    ! -- Find the position of each connection in the global ia, ja structure
    !    and store them in idxglo.
    call this%dis%dis_mc(this%moffset, this%idxglo, matrix_sln)
    !
    ! -- Map any additional connections that NPF may need
    if (this%innpf > 0) call this%npf%npf_mc(this%moffset, matrix_sln)
    !
    ! -- Map any package connections
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_mc(this%moffset, matrix_sln)
    end do
    !
    ! -- For implicit gnc, need to store positions of gnc connections
    !    in solution matrix connection
    if (this%ingnc > 0) call this%gnc%gnc_mc(matrix_sln)
  end subroutine gwf_mc

  !> @brief GroundWater Flow Model Allocate and Read
  !!
  !! (1) allocates and reads packages part of this model,
  !! (2) allocates memory for arrays part of this model object
  !!
  !<
  subroutine gwf_ar(this)
    ! -- modules
    use StoStorageProviderModule, only: create_sto_storage_provider
    ! -- dummy
    class(GwfModelType) :: this
    ! -- locals
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    !
    ! -- Allocate and read modules attached to model
    if (this%inic > 0) call this%ic%ic_ar(this%x)
    if (this%innpf > 0) call this%npf%npf_ar(this%ic, this%vsc, this%ibound, &
                                             this%x)
    if (this%invsc > 0) call this%vsc%vsc_ar(this%ibound)
    if (this%inbuy > 0) call this%buy%buy_ar(this%npf, this%ibound)
    if (this%inhfb > 0) call this%hfb%hfb_ar(this%ibound, this%xt3d, this%dis, &
                                             this%invsc, this%vsc)
    if (this%insto > 0) then
      call this%sto%sto_ar(this%dis, this%ibound)
      call create_sto_storage_provider(this%storage_provider, this%sto)
    end if
    if (this%incsub > 0) call this%csub%csub_ar(this%dis, this%ibound)
    if (this%inmvr > 0) call this%mvr%mvr_ar()
    if (this%inobs > 0) call this%obs%gwf_obs_ar(this%ic, this%x, this%flowja)
    !
    ! -- Call dis_ar to write binary grid file
    call this%dis%dis_ar(this%npf%icelltype)
    !
    ! -- set up output control
    call this%oc%oc_ar(this%x, this%dis, this%npf%hnoflo)
    call this%budget%set_ibudcsv(this%oc%ibudcsv)
    !
    ! -- Package input files now open, so allocate and read
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%set_pointers(this%dis%nodes, this%ibound, this%x, &
                                this%xold, this%flowja)
      ! -- Read and allocate package
      call packobj%bnd_ar()
      if (this%inbuy > 0) call this%buy%buy_ar_bnd(packobj, this%x)
      if (this%invsc > 0) call this%vsc%vsc_ar_bnd(packobj)
    end do
    !
    ! -- create the model in Rust with its boundary packages
    call this%gwf_rs_init()
  end subroutine gwf_ar

  !> @brief GroundWater Flow Model Read and Prepare
  !!
  !! (1) calls package read and prepare routines
  !!
  !<
  subroutine gwf_rp(this)
    ! -- modules
    use TdisModule, only: readnewdata
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    type(GwfPackagesType) :: p
    integer(I4B) :: irdnew, next, code, ipak
    !
    ! -- run the read and prepare stages in the order Rust gives; there are
    !    none unless TDIS reads new data this time step. Rust writes the
    !    period input of the list-based boundary packages itself.
    irdnew = 0
    if (readnewdata) irdnew = 1
    call this%gwf_rs_init()
    call this%gwf_packages(p)
    next = 0
    do while (gwf_rs_rp_next(this%rs, p, irdnew, next, code, ipak) /= 0)
      call this%gwf_rp_stage(code, ipak)
    end do
  end subroutine gwf_rp

  !> @brief Run a read and prepare stage Rust hands the Fortran
  !<
  subroutine gwf_rp_stage(this, code, ipak)
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: code !< stage code
    integer(I4B), intent(in) :: ipak !< boundary package number
    class(BndType), pointer :: packobj
    !
    select case (code)
    case (NPF_RP)
      call this%npf%npf_rp()
    case (BUY_RP)
      call this%buy%buy_rp()
    case (VSC_RP)
      call this%vsc%vsc_rp()
    case (HFB_RP)
      call this%hfb%hfb_rp()
    case (OC_RP)
      call this%oc%oc_rp()
    case (STO_RP)
      call this%sto%sto_rp()
    case (CSUB_RP)
      call this%csub%csub_rp()
    case (CSUB_RP_OBS)
      call this%csub%csub_rp_obs()
    case (MVR_RP)
      call this%mvr%mvr_rp()
    case (BND_RP)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_rp()
    case (BND_RP_LOG)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_rp_log()
    case (BND_RP_OBS)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_rp_obs()
    case (STEADY_CHECK)
      call this%steady_period_check()
    end select
  end subroutine gwf_rp_stage

  !> @brief GroundWater Flow Model Time Step Advance
  !!
  !! (1) calls package advance subroutines
  !!
  !<
  subroutine gwf_ad(this)
    ! -- modules
    use SimVariablesModule, only: isimcheck, iFailedStepRetry
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    type(GwfPackagesType) :: p
    integer(I4B) :: irestore, ichk, next, code, ipak
    !
    ! -- Rust starts the heads (x into xold, or xold into x when this time
    !    step is a redo), then gives the advance stages in order
    irestore = 0
    if (iFailedStepRetry > 0) irestore = 1
    ichk = 0
    if (isimcheck > 0) ichk = 1
    call this%gwf_rs_init()
    call this%gwf_packages(p)
    next = 0
    do while (gwf_rs_ad_next(this%rs, p, ichk, irestore, this%dis%nodes, this%x, &
                             this%xold, next, code, ipak) /= 0)
      call this%gwf_ad_stage(code, ipak, irestore)
    end do
    !
    ! -- give Rust the stage arguments for this time step
    this%rs_each_cf = .false.
    call this%gwf_rs_refresh()
  end subroutine gwf_ad

  !> @brief Run an advance stage Rust hands the Fortran
  !<
  subroutine gwf_ad_stage(this, code, ipak, irestore)
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: code !< stage code
    integer(I4B), intent(in) :: ipak !< boundary package number
    integer(I4B), intent(in) :: irestore !< 1 when the time step is a redo
    class(BndType), pointer :: packobj
    !
    select case (code)
    case (VSC_AD)
      call this%vsc%vsc_ad()
    case (NPF_AD)
      call this%npf%npf_ad(this%dis%nodes, this%xold, this%x, irestore)
    case (STO_AD)
      call this%sto%sto_ad()
    case (CSUB_AD)
      call this%csub%csub_ad(this%dis%nodes, this%x)
    case (BUY_AD)
      call this%buy%buy_ad()
    case (MVR_AD)
      call this%mvr%mvr_ad()
    case (BND_AD)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_ad()
    case (VSC_AD_BND)
      packobj => GetBndFromList(this%bndlist, ipak)
      call this%vsc%vsc_ad_bnd(packobj, this%x)
    case (BND_CK)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_ck()
    case (BND_CK_MSG)
      packobj => GetBndFromList(this%bndlist, ipak)
      call this%bnd_ck_errors(packobj)
    case (OBS_AD)
      call this%obs%obs_ad()
    end select
  end subroutine gwf_ad_stage

  !> @brief Store the errors Rust found when it checked a boundary package
  !!
  !! As the package's bnd_ck does, naming the package's input file.
  !<
  subroutine bnd_ck_errors(this, packobj)
    use ConstantsModule, only: MAXCHARLEN
    use SimModule, only: store_error_unit
    class(GwfModelType) :: this
    class(BndType), pointer :: packobj !< checked boundary package
    character(len=MAXCHARLEN) :: msg
    integer(I4B) :: i
    !
    do i = 1, gwf_rs_message_count(this%rs)
      call gwf_rs_message(this%rs, i, msg, len(msg))
      call store_error(trim(msg))
    end do
    if (packobj%filtyp == 'RIV' .or. packobj%filtyp == 'GHB') then
      call store_error_unit(packobj%inunit)
    else
      call store_error_filename(packobj%input_fname)
    end if
  end subroutine bnd_ck_errors

  !> @brief GroundWater Flow Model calculate coefficients
  !<
  subroutine gwf_cf(this, kiter)
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: kiter
    ! -- local
    integer(I4B) :: next, code, ipak
    !
    ! -- a model that does not advance in time (an interface model) sets the
    !    stage arguments for each cf
    if (this%rs_each_cf .or. .not. c_associated(this%rs)) &
      call this%gwf_rs_refresh()
    !
    ! -- run the package cf routines in the order Rust gives; Rust runs the
    !    stages it can itself
    next = 0
    do while (gwf_rs_cf_next(this%rs, kiter, this%x, next, code, ipak) /= 0)
      call this%gwf_cf_stage(kiter, code, ipak)
    end do
  end subroutine gwf_cf

  !> @brief Run a calculate-coefficients stage Rust hands the Fortran
  !<
  subroutine gwf_cf_stage(this, kiter, code, ipak)
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: kiter !< outer iteration number
    integer(I4B), intent(in) :: code !< stage code
    integer(I4B), intent(in) :: ipak !< boundary package number
    class(BndType), pointer :: packobj
    !
    select case (code)
    case (NPF_CF)
      call this%npf%npf_cf(kiter, this%dis%nodes, this%x)
    case (NPF_CF_MSG)
      call this%npf%npf_cf_msg(kiter)
    case (BUY_CF)
      call this%buy%buy_cf(kiter)
    case (BND_CF)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_cf()
    case (BUY_CF_BND)
      packobj => GetBndFromList(this%bndlist, ipak)
      call this%buy%buy_cf_bnd(packobj, this%x)
    end select
  end subroutine gwf_cf_stage

  !> @brief GroundWater Flow Model fill coefficients
  !<
  subroutine gwf_fc(this, kiter, matrix_sln, inwtflag)
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in) :: inwtflag
    ! -- local
    type(GwfMatrixArgsType) :: a
    real(DP), dimension(:), pointer, contiguous :: amat
    integer(I4B) :: next, code, ipak
    !
    if (.not. c_associated(this%rs)) call this%gwf_rs_refresh()
    amat => matrix_sln%get_values()
    a%nodes = this%dis%nodes
    a%nja = size(this%idxglo)
    a%namat = size(amat)
    a%nrhs = size(this%rhs)
    a%xold = c_loc(this%xold)
    a%x = c_loc(this%x)
    a%rhs = c_loc(this%rhs)
    a%ia = c_loc(this%ia)
    a%idxglo = c_loc(this%idxglo)
    a%amat = c_loc(amat)
    !
    ! -- run the package fc routines in the order Rust gives; Rust runs the
    !    stages it can itself
    next = 0
    do while (gwf_rs_fc_next(this%rs, inwtflag, a, next, code, ipak) /= 0)
      call this%gwf_fc_stage(kiter, matrix_sln, code, ipak)
    end do
  end subroutine gwf_fc

  !> @brief Run a fill-coefficients stage Rust hands the Fortran
  !<
  subroutine gwf_fc_stage(this, kiter, matrix_sln, code, ipak)
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: kiter !< outer iteration number
    class(MatrixBaseType), pointer :: matrix_sln !< solution matrix
    integer(I4B), intent(in) :: code !< stage code
    integer(I4B), intent(in) :: ipak !< boundary package number
    class(BndType), pointer :: packobj
    !
    select case (code)
    case (NPF_FC)
      call this%npf%npf_fc(kiter, matrix_sln, this%idxglo, this%rhs, this%x)
    case (BUY_FC)
      call this%buy%buy_fc(kiter, matrix_sln, this%idxglo, this%rhs, this%x)
    case (HFB_FC)
      call this%hfb%hfb_fc(kiter, matrix_sln, this%idxglo, this%rhs, this%x)
    case (GNC_FC)
      call this%gnc%gnc_fc(kiter, matrix_sln)
    case (STO_FC)
      call this%sto%sto_fc(kiter, this%xold, this%x, matrix_sln, &
                           this%idxglo, this%rhs)
    case (CSUB_FC)
      call this%csub%csub_fc(kiter, this%xold, this%x, matrix_sln, &
                             this%idxglo, this%rhs)
    case (CSUB_CHECK)
      call this%csub%csub_check()
    case (MVR_FC)
      call this%mvr%mvr_fc()
    case (BND_FC)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_fc(this%rhs, this%ia, this%idxglo, matrix_sln)
    case (NPF_FN)
      call this%npf%npf_fn(kiter, matrix_sln, this%idxglo, this%rhs, this%x)
    case (BUY_FN)
      call this%buy%buy_fn(kiter, matrix_sln, this%idxglo, this%rhs, this%x)
    case (GNC_FN)
      call this%gnc%gnc_fn(kiter, matrix_sln, this%npf%condsat, &
                           ivarcv_opt=this%npf%ivarcv, &
                           ictm1_opt=this%npf%icelltype, &
                           ictm2_opt=this%npf%icelltype)
    case (STO_FN)
      call this%sto%sto_fn(kiter, this%xold, this%x, matrix_sln, &
                           this%idxglo, this%rhs)
    case (CSUB_FN)
      call this%csub%csub_fn(kiter, this%xold, this%x, matrix_sln, &
                             this%idxglo, this%rhs)
    case (BND_FN)
      packobj => GetBndFromList(this%bndlist, ipak)
      call packobj%bnd_fn(this%rhs, this%ia, this%idxglo, matrix_sln)
    end select
  end subroutine gwf_fc_stage

  !> @brief The stage handle and matrix arguments for a solution run from
  !! Rust
  !!
  !! Both are null when the handle is not set for the time step (gwf_ad
  !! was not used), so the solution runs the model's stages from Fortran.
  !<
  subroutine gwf_rs_solve_args(this, matrix_sln, h, margs, nargs, pargs, &
                               rargs)
    use TdisModule, only: delt
    class(GwfModelType), target :: this
    class(MatrixBaseType), pointer :: matrix_sln !< solution matrix
    type(c_ptr), intent(out) :: h !< stage handle
    type(c_ptr), intent(out) :: margs !< matrix arguments
    type(c_ptr), intent(out) :: nargs !< Newton under-relaxation arguments
    type(c_ptr), intent(out) :: pargs !< PTC arguments
    type(c_ptr), intent(out) :: rargs !< model reset arguments
    integer(I4B) :: nmvr
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    !
    h = c_null_ptr
    margs = c_null_ptr
    nargs = c_null_ptr
    pargs = c_null_ptr
    rargs = c_null_ptr
    if (this%rs_each_cf .or. .not. c_associated(this%rs)) return
    call this%gwf_rs_matrix_args(matrix_sln)
    this%rsnur%kind = 0
    this%rsnur%nodes = this%dis%nodes
    this%rsnur%ibound = c_null_ptr
    this%rsnur%icelltype = c_null_ptr
    this%rsnur%ibotnode = c_null_ptr
    this%rsnur%bot = c_null_ptr
    if (this%inewton /= 0 .and. this%inewtonur /= 0) then
      this%rsnur%kind = 2
      if (this%innpf > 0) then
        this%rsnur%kind = 1
        this%rsnur%ibound = c_loc(this%ibound)
        this%rsnur%icelltype = c_loc(this%npf%icelltype)
        this%rsnur%ibotnode = c_loc(this%npf%ibotnode)
        this%rsnur%bot = c_loc(this%dis%bot)
      end if
      do ip = 1, this%bndlist%Count()
        packobj => GetBndFromList(this%bndlist, ip)
        if (packobj%npakeq > 0) this%rsnur%kind = 2
      end do
    end if
    ! -- PTC as gwf_ptc decides it
    this%rsptc%iptct = 0
    if (this%iss > 0) then
      if (this%inewton > 0) then
        this%rsptc%iptct = this%inewton
      else
        this%rsptc%iptct = this%npf%inewton
      end if
    end if
    this%rsptc%nodes = this%dis%nodes
    this%rsptc%delt = delt
    this%rsptc%ibound = c_loc(this%npf%ibound)
    this%rsptc%grid = this%dis%rs_args()
    ! -- the movers the model reset (bnd_reset) clears
    nmvr = 0
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      if (packobj%imover == 1) nmvr = nmvr + 1
    end do
    if (allocated(this%rsmvr)) then
      if (size(this%rsmvr) /= nmvr) deallocate (this%rsmvr)
    end if
    if (.not. allocated(this%rsmvr)) allocate (this%rsmvr(nmvr))
    nmvr = 0
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      if (packobj%imover /= 1) cycle
      nmvr = nmvr + 1
      this%rsmvr(nmvr)%nproviders = packobj%pakmvrobj%nproviders
      this%rsmvr(nmvr)%nreceivers = packobj%pakmvrobj%nreceivers
      this%rsmvr(nmvr)%qfrommvr0 = c_loc(packobj%pakmvrobj%qfrommvr0)
      this%rsmvr(nmvr)%qfrommvr = c_loc(packobj%pakmvrobj%qfrommvr)
      this%rsmvr(nmvr)%qtomvr = c_loc(packobj%pakmvrobj%qtomvr)
      this%rsmvr(nmvr)%qtformvr = c_loc(packobj%pakmvrobj%qtformvr)
      this%rsmvr(nmvr)%qformvr = c_loc(packobj%pakmvrobj%qformvr)
    end do
    this%rsreset%n = nmvr
    this%rsreset%movers = c_null_ptr
    if (nmvr > 0) this%rsreset%movers = c_loc(this%rsmvr)
    h = this%rs
    margs = c_loc(this%rsmatrix)
    nargs = c_loc(this%rsnur)
    pargs = c_loc(this%rsptc)
    rargs = c_loc(this%rsreset)
  end subroutine gwf_rs_solve_args

  !> @brief The stage handle and matrix arguments of an interface model
  !! for an outer iteration
  !!
  !! An interface model does not advance in time, so its stage arguments
  !! are set again here; matrix is the matrix of its connection.
  !<
  subroutine gwf_rs_interface_args(this, matrix, h, margs)
    class(GwfModelType), target :: this
    class(MatrixBaseType), pointer :: matrix !< connection matrix
    type(c_ptr), intent(out) :: h !< stage handle
    type(c_ptr), intent(out) :: margs !< matrix arguments
    !
    call this%gwf_rs_refresh()
    call this%gwf_rs_matrix_args(matrix)
    h = this%rs
    margs = c_loc(this%rsmatrix)
  end subroutine gwf_rs_interface_args

  !> @brief Set the matrix arguments of the fill-coefficients stages
  !<
  subroutine gwf_rs_matrix_args(this, matrix_sln)
    class(GwfModelType), target :: this
    class(MatrixBaseType), pointer :: matrix_sln !< matrix the stages add to
    real(DP), dimension(:), pointer, contiguous :: amat
    !
    amat => matrix_sln%get_values()
    this%rsmatrix%nodes = this%dis%nodes
    this%rsmatrix%nja = size(this%idxglo)
    this%rsmatrix%namat = size(amat)
    this%rsmatrix%nrhs = size(this%rhs)
    this%rsmatrix%xold = c_loc(this%xold)
    this%rsmatrix%x = c_loc(this%x)
    this%rsmatrix%rhs = c_loc(this%rhs)
    this%rsmatrix%ia = c_loc(this%ia)
    this%rsmatrix%idxglo = c_loc(this%idxglo)
    this%rsmatrix%amat = c_loc(amat)
  end subroutine gwf_rs_matrix_args

  !> @brief Packages of the model, for the order of its stages
  !<
  subroutine gwf_packages(this, p)
    ! -- dummy
    class(GwfModelType) :: this
    type(GwfPackagesType), intent(out) :: p
    !
    p%innpf = this%innpf
    p%inbuy = this%inbuy
    p%inhfb = this%inhfb
    p%ingnc = this%ingnc
    p%insto = this%insto
    p%incsub = this%incsub
    p%inmvr = this%inmvr
    p%nbnd = this%bndlist%Count()
    p%npf_inewton = 0
    if (associated(this%npf)) p%npf_inewton = this%npf%inewton
    p%sto_inewton = 0
    if (this%insto > 0) p%sto_inewton = this%sto%inewton
    p%csub_inewton = 0
    if (this%incsub > 0) p%csub_inewton = this%csub%inewton
    p%invsc = this%invsc
    p%inoc = this%inoc
  end subroutine gwf_packages

  !> @brief Give Rust the arguments of the stages it runs
  !!
  !! The arrays they point to stay where they are until the next time step,
  !! when gwf_ad gives them again.
  !<
  subroutine gwf_rs_refresh(this)
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    class(BndType), pointer :: packobj
    type(GwfModelArgsType) :: a
    integer(I4B), dimension(:), allocatable, target :: bnd_inewton
    type(BndFcArgsType), dimension(:), allocatable, target :: bnd_fc
    type(BndCfArgsType), dimension(:), allocatable, target :: bnd_cf
    type(BuyBndCfArgsType), dimension(:), allocatable, target :: buy_bnd
    type(NpfCfArgsType), target :: npf_cf
    type(StoObjectArgsType), target :: sto
    type(CsubStageArgsType), target :: csub
    type(Xt3dStageArgsType), target :: xt3d_args
    type(BuyObjectArgsType), target :: buy
    type(NpfObjectArgsType), target :: npf
    type(GncObjectArgsType), target :: gnc
    integer(I4B) :: i, nbnd
    !
    call this%gwf_rs_init()
    call this%gwf_packages(a%p)
    nbnd = a%p%nbnd
    !
    ! -- boundary packages
    allocate (bnd_inewton(max(nbnd, 1)))
    allocate (bnd_fc(max(nbnd, 1)))
    allocate (bnd_cf(max(nbnd, 1)))
    do i = 1, nbnd
      packobj => GetBndFromList(this%bndlist, i)
      bnd_inewton(i) = packobj%inewton
      bnd_fc(i) = packobj%bnd_fc_args()
      bnd_cf(i) = packobj%bnd_cf_args()
    end do
    a%bnd_inewton = c_loc(bnd_inewton)
    a%bnd_fc = c_loc(bnd_fc)
    a%bnd_cf = c_loc(bnd_cf)
    !
    ! -- NPF
    a%npf_cf = c_null_ptr
    a%npf = c_null_ptr
    a%xt3d = c_null_ptr
    if (this%innpf > 0) then
      if (this%npf%ixt3d /= 0) then
        xt3d_args = this%npf%xt3d%xt3d_stage_args()
        a%xt3d = c_loc(xt3d_args)
      end if
      npf_cf = this%npf%npf_cf_args(this%x)
      a%npf_cf = c_loc(npf_cf)
      npf = this%npf%npf_object_args()
      a%npf = c_loc(npf)
    end if
    !
    ! -- BUY
    a%buy_bnd = c_null_ptr
    a%buy = c_null_ptr
    if (this%inbuy > 0) then
      allocate (buy_bnd(max(nbnd, 1)))
      do i = 1, nbnd
        packobj => GetBndFromList(this%bndlist, i)
        buy_bnd(i) = this%buy%buy_bnd_cf_args(packobj, i, nbnd)
      end do
      a%buy_bnd = c_loc(buy_bnd)
      buy = this%buy%buy_object_args()
      a%buy = c_loc(buy)
    end if
    !
    ! -- GNC, STO, and CSUB
    a%gnc = c_null_ptr
    if (this%ingnc > 0) then
      gnc = this%gnc%gnc_object_args()
      a%gnc = c_loc(gnc)
    end if
    a%sto = c_null_ptr
    if (this%insto > 0) then
      sto = this%sto%sto_object_args()
      a%sto = c_loc(sto)
    end if
    a%csub = c_null_ptr
    if (this%incsub > 0) then
      csub = this%csub%csub_stage_args()
      a%csub = c_loc(csub)
    end if
    !
    ! -- mover
    a%mvr = c_null_ptr
    if (this%inmvr > 0) a%mvr = this%mvr%rs
    !
    call gwf_rs_set(this%rs, a)
  end subroutine gwf_rs_refresh

  !> @brief Create the model in Rust, once, with its boundary packages
  !!
  !! The memory path and input context memory path, the budget text and
  !! name, and the type of each boundary package.
  !<
  subroutine gwf_rs_init(this)
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    class(BndType), pointer :: packobj
    character(kind=c_char), dimension(:), allocatable :: bnd_path
    character(kind=c_char), dimension(:), allocatable :: bnd_text
    character(kind=c_char), dimension(:), allocatable :: ftype
    integer(I4B) :: i, j, k, nbnd
    !
    if (c_associated(this%rs)) return
    this%rs = gwf_rs_create(trim(this%memoryPath)//c_null_char, &
                            trim(this%dis%con%memoryPath)//c_null_char)
    nbnd = this%bndlist%Count()
    allocate (bnd_path(max(2 * nbnd * LENMEMPATH, 1)))
    allocate (bnd_text(max(2 * nbnd * LENPACKAGENAME, 1)))
    allocate (ftype(max(nbnd * LENFTYPE, 1)))
    do i = 1, nbnd
      packobj => GetBndFromList(this%bndlist, i)
      k = 2 * (i - 1) * LENMEMPATH
      do j = 1, LENMEMPATH
        bnd_path(k + j) = packobj%memoryPath(j:j)
        bnd_path(k + LENMEMPATH + j) = packobj%input_mempath(j:j)
      end do
      k = 2 * (i - 1) * LENPACKAGENAME
      do j = 1, LENPACKAGENAME
        bnd_text(k + j) = packobj%text(j:j)
        bnd_text(k + LENPACKAGENAME + j) = packobj%packName(j:j)
      end do
      k = (i - 1) * LENFTYPE
      do j = 1, LENFTYPE
        ftype(k + j) = packobj%filtyp(j:j)
      end do
    end do
    call gwf_rs_packages(this%rs, nbnd, LENMEMPATH, bnd_path, LENPACKAGENAME, &
                         bnd_text, LENFTYPE, ftype, this%dis%get_dis_enum())
    if (this%insto > 0) then
      call gwf_rs_input(this%rs, 'STO'//c_null_char, &
                        trim(this%sto%input_mempath)//c_null_char)
      if (this%sto%intvs /= 0) then
        call gwf_rs_input(this%rs, 'TVS'//c_null_char, &
                          trim(this%sto%tvs%input_mempath)//c_null_char)
      end if
    end if
    if (this%innpf > 0) then
      if (this%npf%intvk /= 0) then
        call gwf_rs_input(this%rs, 'TVK'//c_null_char, &
                          trim(this%npf%tvk%input_mempath)//c_null_char)
      end if
    end if
    if (this%inhfb > 0) then
      call gwf_rs_input(this%rs, 'HFB'//c_null_char, &
                        trim(this%hfb%input_mempath)//c_null_char)
    end if
    if (this%incsub > 0) then
      call gwf_rs_input(this%rs, 'CSUB'//c_null_char, &
                        trim(this%csub%input_mempath)//c_null_char)
    end if
    if (this%inmvr > 0) then
      call gwf_rs_input(this%rs, 'MVR'//c_null_char, &
                        trim(this%mvr%input_mempath)//c_null_char)
    end if
    call give_rust_warnings()
    call this%gwf_rs_bnd_flags()
    if (this%inoc > 0) call this%gwf_rs_oc()
  end subroutine gwf_rs_init

  !> @brief Tell Rust how each boundary package reads its period input
  !<
  subroutine gwf_rs_bnd_flags(this)
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    class(BndType), pointer :: packobj
    integer(c_int), dimension(:), allocatable :: flags
    type(c_ptr), dimension(:), allocatable :: tops
    integer(I4B) :: i, nbnd
    !
    nbnd = this%bndlist%Count()
    allocate (flags(max(nbnd, 1)))
    allocate (tops(max(nbnd, 1)))
    flags = 0
    tops = c_null_ptr
    do i = 1, nbnd
      packobj => GetBndFromList(this%bndlist, i)
      tops(i) = packobj%top_loc()
      if (associated(packobj%obs)) then
        if (packobj%obs%npakobs > 0) flags(i) = flags(i) + BND_OBS
      end if
      select type (packobj)
      class is (BndExtType)
        flags(i) = flags(i) + BND_EXT
        if (packobj%readasarrays) flags(i) = flags(i) + BND_ARRAYS
        if (packobj%readarraygrid) flags(i) = flags(i) + BND_ARRAYGRID
      end select
    end do
    call gwf_rs_bnd_flags_set(this%rs, nbnd, flags, tops)
  end subroutine gwf_rs_bnd_flags

  !> @brief Give Rust the output control of the model: the name, print/save
  !! manager, and save unit of each variable it controls
  !<
  subroutine gwf_rs_oc(this)
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    integer(I4B), parameter :: lencname = 16
    character(kind=c_char), dimension(:), allocatable :: cnames
    type(c_ptr), dimension(:), allocatable :: psms
    integer(c_int), dimension(:), allocatable :: idataun
    integer(I4B) :: i, j, n
    !
    if (.not. associated(this%oc%ocds)) return
    n = size(this%oc%ocds)
    allocate (cnames(max(n * lencname, 1)))
    allocate (psms(max(n, 1)))
    allocate (idataun(max(n, 1)))
    do i = 1, n
      do j = 1, lencname
        cnames((i - 1) * lencname + j) = this%oc%ocds(i)%cname(j:j)
      end do
      psms(i) = this%oc%ocds(i)%psm%handle()
      idataun(i) = this%oc%ocds(i)%idataun
    end do
    call gwf_rs_oc_set(this%rs, trim(this%oc%input_mempath)//c_null_char, &
                       n, lencname, cnames, psms, idataun)
  end subroutine gwf_rs_oc

  !> @brief Free the stage arguments in Rust
  !<
  subroutine gwf_rs_da(this)
    ! -- dummy
    class(GwfModelType) :: this
    !
    if (c_associated(this%rs)) call gwf_rs_free(this%rs)
    this%rs = c_null_ptr
  end subroutine gwf_rs_da

  !> @brief GroundWater Flow Model Final Convergence Check for Boundary Packages
  !!
  !! (1) calls package cc routines
  !!
  !<
  subroutine gwf_cc(this, innertot, kiter, iend, icnvgmod, cpak, ipak, dpak)
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: innertot
    integer(I4B), intent(in) :: kiter
    integer(I4B), intent(in) :: iend
    integer(I4B), intent(in) :: icnvgmod
    character(len=LENPAKLOC), intent(inout) :: cpak
    integer(I4B), intent(inout) :: ipak
    real(DP), intent(inout) :: dpak
    ! -- local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    ! -- formats
    !
    ! -- If mover is on, then at least 2 outers required
    if (this%inmvr > 0) then
      call this%mvr%mvr_cc(innertot, kiter, iend, icnvgmod, cpak, ipak, dpak)
    end if
    !
    ! -- csub convergence check
    if (this%incsub > 0) then
      call this%csub%csub_cc(innertot, kiter, iend, icnvgmod, &
                             this%dis%nodes, this%x, this%xold, &
                             cpak, ipak, dpak)
    end if
    !
    ! -- Call package cc routines
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_cc(innertot, kiter, iend, icnvgmod, cpak, ipak, dpak)
    end do
  end subroutine gwf_cc

  !> @brief check if pseudo-transient continuation factor should be used
  !!
  !! (1) Check if pseudo-transient continuation factor should be used
  !!
  !<
  subroutine gwf_ptcchk(this, iptc)
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(inout) :: iptc
    !
    ! -- determine if pseudo-transient continuation should be applied to this
    !    model - pseudo-transient continuation only applied to problems that
    !    use the Newton-Raphson formulation during steady-state stress periods
    iptc = 0
    if (this%iss > 0) then
      if (this%inewton > 0) then
        iptc = this%inewton
      else
        iptc = this%npf%inewton
      end if
    end if
  end subroutine gwf_ptcchk

  !> @brief calculate maximum pseudo-transient continuation factor
  !!
  !! (1) Calculate maximum pseudo-transient continuation factor
  !! for the current outer iteration
  !!
  !<
  subroutine gwf_ptc(this, vec_residual, iptc, ptcf)
    ! -- modules
    use ConstantsModule, only: DONE
    use TdisModule, only: DELT
    ! -- dummy
    class(GwfModelType) :: this
    class(VectorBaseType), pointer :: vec_residual
    integer(I4B), intent(inout) :: iptc
    real(DP), intent(inout) :: ptcf
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: iptct
    integer(I4B) :: irow_start
    integer(I4B) :: irow_end
    integer(I4B) :: ioffset
    real(DP) :: v
    real(DP) :: resid
    real(DP) :: ptcdelem1
    !
    ! -- set temporary flag indicating if pseudo-transient continuation should
    !    be used for this model and time step
    iptct = 0
    ! -- only apply pseudo-transient continuation to problems using the
    !    Newton-Raphson formulations for steady-state stress periods
    if (this%iss > 0) then
      if (this%inewton > 0) then
        iptct = this%inewton
      else
        iptct = this%npf%inewton
      end if
    end if
    !
    ! -- calculate pseudo-transient continuation factor for model
    if (iptct > 0) then
      !
      ! -- offset of this model in the local residual vector
      call vec_residual%get_ownership_range(irow_start, irow_end)
      ioffset = this%moffset - (irow_start - 1)
      !
      ! -- calculate the pseudo-time step using the residual
      do n = 1, this%dis%nodes
        if (this%npf%ibound(n) < 1) cycle
        !
        ! -- get the volume of the cell
        v = this%dis%get_cell_volume(n)
        !
        ! -- set the residual
        resid = vec_residual%get_value_local(n + ioffset)
        !
        ! -- calculate the reciprocal of the pseudo-time step
        !    resid [L3/T] / volume [L3] = [1/T]
        ptcdelem1 = abs(resid) / v
        !
        ! -- set ptcf if the reciprocal of the pseudo-time step
        !    exceeds the current value (equivalent to using the
        !    smallest pseudo-time step)
        if (ptcdelem1 > ptcf) ptcf = ptcdelem1
      end do
      !
      ! -- protection for the case where the residuals are zero
      if (ptcf == DZERO) then
        ptcf = DONE / (DELT * DTEN)
      end if
    end if
    !
    ! -- reset ipc if needed
    if (iptc == 0) then
      if (iptct > 0) iptc = 1
    end if
  end subroutine gwf_ptc

  !> @brief under-relaxation
  !!
  !! (1) Under-relaxation of Groundwater Flow Model Heads for current
  !! outer iteration using the cell bottoms at the bottom of the
  !! model
  !!
  !<
  subroutine gwf_nur(this, neqmod, x, xtemp, dx, inewtonur, dxmax, locmax)
    ! modules
    use ConstantsModule, only: DONE, DP9
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: neqmod
    real(DP), dimension(neqmod), intent(inout) :: x
    real(DP), dimension(neqmod), intent(in) :: xtemp
    real(DP), dimension(neqmod), intent(inout) :: dx
    integer(I4B), intent(inout) :: inewtonur
    real(DP), intent(inout) :: dxmax
    integer(I4B), intent(inout) :: locmax
    ! -- local
    integer(I4B) :: i0
    integer(I4B) :: i1
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    !
    ! -- apply Newton-Raphson under-relaxation if model is using
    !    the Newton-Raphson formulation and this Newton-Raphson
    !    under-relaxation is turned on.
    if (this%inewton /= 0 .and. this%inewtonur /= 0) then
      if (this%innpf > 0) then
        call this%npf%npf_nur(neqmod, x, xtemp, dx, inewtonur, dxmax, locmax)
      end if
      !
      ! -- Call package nur routines
      i0 = this%dis%nodes + 1
      do ip = 1, this%bndlist%Count()
        packobj => GetBndFromList(this%bndlist, ip)
        if (packobj%npakeq > 0) then
          i1 = i0 + packobj%npakeq - 1
          call packobj%bnd_nur(packobj%npakeq, x(i0:i1), xtemp(i0:i1), &
                               dx(i0:i1), inewtonur, dxmax, locmax)
          i0 = i1 + 1
        end if
      end do
    end if
  end subroutine gwf_nur

  !> @brief Groundwater flow model calculate flow
  !!
  !! (1) Calculate intercell flows (flowja)
  !!
  !<
  subroutine gwf_cq(this, icnvg, isuppress_output)
    ! -- modules
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    ! -- local
    class(BndType), pointer :: packobj
    type(GwfFlowArgsType) :: a
    integer(I4B) :: i, next, code, ipak
    !
    if (this%rs_each_cf .or. .not. c_associated(this%rs)) &
      call this%gwf_rs_refresh()
    a%nodes = this%dis%nodes
    a%nja = this%nja
    a%isuppress_output = isuppress_output
    a%xold = c_loc(this%xold)
    a%x = c_loc(this%x)
    a%ia = c_loc(this%ia)
    a%flowja = c_loc(this%flowja)
    !
    ! -- Construct the flowja array.  Flowja is calculated each time, even if
    !    output is suppressed.  (flowja is positive into a cell.)  The diagonal
    !    position of the flowja array will contain the flow residual after
    !    these routines are called, so each package is responsible for adding
    !    its flow to this diagonal position.  Each boundary package's cf
    !    routine runs first to regenerate non-linear terms to be consistent
    !    with the final head solution.  The package routines run in the order
    !    Rust gives; Rust runs the stages it can itself.
    next = 0
    do while (gwf_rs_cq_next(this%rs, a, next, code, ipak) /= 0)
      select case (code)
      case (FLOWJA_ZERO)
        do i = 1, this%nja
          this%flowja(i) = DZERO
        end do
      case (NPF_CQ)
        call this%npf%npf_cq(this%x, this%flowja)
      case (BUY_CQ)
        call this%buy%buy_cq(this%x, this%flowja)
      case (HFB_CQ)
        call this%hfb%hfb_cq(this%x, this%flowja)
      case (GNC_CQ)
        call this%gnc%gnc_cq(this%flowja)
      case (STO_CQ)
        call this%sto%sto_cq(this%flowja, this%x, this%xold)
      case (CSUB_CQ)
        call this%csub%csub_cq(this%dis%nodes, this%x, this%xold, &
                               isuppress_output, this%flowja)
      case (CSUB_CHECK)
        call this%csub%csub_check()
      case (BND_CF)
        packobj => GetBndFromList(this%bndlist, ipak)
        call packobj%bnd_cf()
      case (BUY_CF_BND)
        packobj => GetBndFromList(this%bndlist, ipak)
        call this%buy%buy_cf_bnd(packobj, this%x)
      case (BND_CQ)
        packobj => GetBndFromList(this%bndlist, ipak)
        call packobj%bnd_cq(this%x, this%flowja)
      case (BND_BUDOBJ)
        packobj => GetBndFromList(this%bndlist, ipak)
        call packobj%bnd_fill_budobj()
      end select
    end do
  end subroutine gwf_cq

  !> @brief GroundWater Flow Model Budget
  !!
  !! (1) Calculate stress package contributions to model budget
  !!
  !<
  subroutine gwf_bd(this, icnvg, isuppress_output)
    ! -- modules
    use SparseModule, only: csr_diagsum
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    ! -- local
    class(BndType), pointer :: packobj
    integer(I4B) :: next, code, ipak
    !
    if (.not. c_associated(this%rs)) call this%gwf_rs_refresh()
    !
    ! -- Save the solution convergence flag
    this%icnvg = icnvg
    !
    ! -- Finalize calculation of flowja by adding face flows to the diagonal,
    !    so that it holds the flow residual of each cell.  Then add the ins
    !    and outs of each package to the model budget; in a subsequent
    !    exchange call, exchange flows might also be added.  NPF velocities
    !    are calculated last, after gwf-gwf exchanges have passed in their
    !    contributions from exg_cq().  The package routines run in the order
    !    Rust gives; Rust runs the stages it can itself.
    next = 0
    do while (gwf_rs_bd_next(this%rs, this%budget%rs, this%dis%nodes, &
                             this%nja, this%dis%con%ia, this%flowja, next, &
                             code, ipak) /= 0)
      select case (code)
      case (FLOWJA_DIAGSUM)
        call csr_diagsum(this%dis%con%ia, this%flowja)
      case (BUDGET_RESET)
        call this%budget%reset()
      case (STO_BD)
        call this%sto%sto_bd(isuppress_output, this%budget)
      case (CSUB_BD)
        call this%csub%csub_bd(isuppress_output, this%budget)
      case (MVR_BD)
        call this%mvr%mvr_bd()
      case (BND_BD)
        packobj => GetBndFromList(this%bndlist, ipak)
        call packobj%bnd_bd(this%budget)
      case (NPF_SPDIS)
        call this%npf%calc_spdis(this%flowja)
      end select
    end do
  end subroutine gwf_bd

  !> @brief GroundWater Flow Model Output
  !!
  !! Calculate and save observations, save and print flows, save and print
  !! dependent variables, and print budget summaries. The package routines
  !! run in the order Rust gives; Rust runs the stages it can itself.
  !<
  subroutine gwf_ot(this)
    ! -- modules
    use TdisModule, only: kstp, kper, totim, tdis_ot, endofperiod
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    class(BndType), pointer :: packobj
    integer(I4B) :: idvsave
    integer(I4B) :: idvprint
    integer(I4B) :: icbcfl
    integer(I4B) :: icbcun
    integer(I4B) :: ibudfl
    integer(I4B) :: ipflag
    integer(I4B) :: next, code, ipak
    ! -- formats
    character(len=*), parameter :: fmtnocnvg = &
      "(1X,/9X,'****FAILED TO MEET SOLVER CONVERGENCE CRITERIA IN TIME STEP ', &
      &I0,' OF STRESS PERIOD ',I0,'****')"
    !
    if (.not. c_associated(this%rs)) call this%gwf_rs_refresh()
    !
    ! -- Set write and print flags
    idvsave = 0
    idvprint = 0
    icbcfl = 0
    ibudfl = 0
    ipflag = 0
    if (this%oc%oc_save('HEAD')) idvsave = 1
    if (this%oc%oc_print('HEAD')) idvprint = 1
    if (this%oc%oc_save('BUDGET')) icbcfl = 1
    if (this%oc%oc_print('BUDGET')) ibudfl = 1
    icbcun = this%oc%oc_save_unit('BUDGET')
    !
    ! -- Override ibudfl and idvprint flags for nonconvergence
    !    and end of period
    ibudfl = this%oc%set_print_flag('BUDGET', this%icnvg, endofperiod)
    idvprint = this%oc%set_print_flag('HEAD', this%icnvg, endofperiod)
    !
    next = 0
    do while (gwf_rs_ot_next(this%rs, this%budget%rs, ibudfl, this%icnvg, &
                             ipflag, next, code, ipak) /= 0)
      if (ipak > 0) packobj => GetBndFromList(this%bndlist, ipak)
      select case (code)
      case (OBS_OT)
        call this%obs%obs_bd()
        call this%obs%obs_ot()
      case (CSUB_OBS_OT)
        call this%csub%csub_bd_obs()
        call this%csub%obs%obs_ot()
      case (BND_OBS_OT)
        call packobj%bnd_bd_obs()
        call packobj%bnd_ot_obs()
      case (STO_SAVE)
        call this%sto%sto_save_model_flows(icbcfl, icbcun)
      case (NPF_SAVE)
        call this%npf%npf_save_model_flows(this%flowja, icbcfl, icbcun)
      case (CSUB_SAVE)
        call this%csub%csub_save_model_flows(icbcfl, icbcun)
      case (BND_SAVE_MODEL)
        call packobj%bnd_ot_model_flows(icbcfl=icbcfl, ibudfl=0, &
                                        icbcun=icbcun)
      case (BND_SAVE_PACKAGE)
        call packobj%bnd_ot_package_flows(icbcfl=icbcfl, ibudfl=0)
      case (MVR_SAVE)
        call this%mvr%mvr_ot_saveflow(icbcfl, ibudfl)
      case (NPF_PRINT)
        call this%npf%npf_print_model_flows(ibudfl, this%flowja)
      case (GNC_PRINT)
        call this%gnc%gnc_ot(ibudfl)
      case (BND_PRINT_MODEL)
        call packobj%bnd_ot_model_flows(icbcfl=icbcfl, ibudfl=ibudfl, &
                                        icbcun=0)
      case (BND_PRINT_PACKAGE)
        call packobj%bnd_ot_package_flows(icbcfl=0, ibudfl=ibudfl)
      case (MVR_PRINT)
        call this%mvr%mvr_ot_printflow(icbcfl, ibudfl)
      case (CSUB_DV)
        call this%csub%csub_ot_dv(idvsave, idvprint)
      case (BUY_DV)
        call this%buy%buy_ot_dv(idvsave)
      case (VSC_DV)
        call this%vsc%vsc_ot_dv(idvsave)
      case (BND_DV)
        call packobj%bnd_ot_dv(idvsave, idvprint)
      case (OC_OT)
        call this%oc%oc_ot(ipflag, this%icnvg)
      case (BND_BDSUMMARY)
        call packobj%bnd_ot_bdsummary(kstp, kper, this%iout, ibudfl)
      case (MVR_BDSUMMARY)
        call this%mvr%mvr_ot_bdsummary(ibudfl)
      case (BUDGET_PRINT)
        ipflag = 1
        call this%budget%budget_ot(kstp, kper, this%iout)
      case (BUDGET_CSV)
        call this%budget%writecsv(totim)
      case (TIMES_PRINT)
        call tdis_ot(this%iout)
      case (NOT_CONVERGED)
        write (this%iout, fmtnocnvg) kstp, kper
      end select
    end do
  end subroutine gwf_ot

  !> @brief Submit boundary-package ATS time step requests
  !<
  subroutine gwf_dt(this)
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj => null()
    !
    ! -- boundary package time step submission
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_dt()
    end do
  end subroutine gwf_dt

  subroutine gwf_fp(this)
    ! -- modules
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj => null()
    !
    ! -- csub final processing
    if (this%incsub > 0) then
      call this%csub%csub_fp()
    end if
    !
    ! -- boundary package final processing
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_fp()
    end do
  end subroutine gwf_fp

  !> @brief Deallocate
  !<
  subroutine gwf_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    use MemoryManagerExtModule, only: memorystore_remove
    use SimVariablesModule, only: idm_context
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    !
    ! -- Deallocate idm memory
    call memorystore_remove(this%name, 'NAM', idm_context)
    call memorystore_remove(component=this%name, context=idm_context)
    !
    ! -- stage arguments in Rust
    call this%gwf_rs_da()
    !
    ! -- Internal flow packages deallocate
    call this%dis%dis_da()
    call this%ic%ic_da()
    call this%npf%npf_da()
    call this%xt3d%xt3d_da()
    call this%buy%buy_da()
    call this%vsc%vsc_da()
    call this%gnc%gnc_da()
    if (associated(this%storage_provider)) then
      deallocate (this%storage_provider)
    end if
    call this%sto%sto_da()
    call this%csub%csub_da()
    call this%budget%budget_da()
    call this%hfb%hfb_da()
    call this%mvr%mvr_da()
    call this%oc%oc_da()
    call this%obs%obs_da()
    !
    ! -- Internal package objects
    deallocate (this%dis)
    deallocate (this%ic)
    deallocate (this%npf)
    deallocate (this%xt3d)
    deallocate (this%buy)
    deallocate (this%vsc)
    deallocate (this%gnc)
    deallocate (this%sto)
    deallocate (this%csub)
    deallocate (this%budget)
    deallocate (this%hfb)
    deallocate (this%mvr)
    deallocate (this%obs)
    deallocate (this%oc)
    !
    ! -- Boundary packages
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_da()
      deallocate (packobj)
    end do
    !
    ! -- Scalars
    call mem_deallocate(this%inic)
    call mem_deallocate(this%inoc)
    call mem_deallocate(this%inobs)
    call mem_deallocate(this%innpf)
    call mem_deallocate(this%inbuy)
    call mem_deallocate(this%invsc)
    call mem_deallocate(this%insto)
    call mem_deallocate(this%incsub)
    call mem_deallocate(this%inmvr)
    call mem_deallocate(this%inhfb)
    call mem_deallocate(this%ingnc)
    call mem_deallocate(this%iss)
    call mem_deallocate(this%inewtonur)
    !
    ! -- NumericalModelType
    call this%NumericalModelType%model_da()
  end subroutine gwf_da

  !> @brief GroundWater Flow Model Budget Entry
  !!
  !! This subroutine adds a budget entry to the flow budget.  It was added as
  !! a method for the gwf model object so that the exchange object could add its
  !< contributions.
  subroutine gwf_bdentry(this, budterm, budtxt, rowlabel)
    ! -- modules
    use ConstantsModule, only: LENBUDTXT
    use TdisModule, only: delt
    ! -- dummy
    class(GwfModelType) :: this
    real(DP), dimension(:, :), intent(in) :: budterm
    character(len=LENBUDTXT), dimension(:), intent(in) :: budtxt
    character(len=*), intent(in) :: rowlabel
    !
    call this%budget%addentry(budterm, delt, budtxt, rowlabel=rowlabel)
  end subroutine gwf_bdentry

  !> @brief return 1 if any package causes the matrix to be asymmetric.
  !! Otherwise return 0.
  !<
  function gwf_get_iasym(this) result(iasym)
    class(GwfModelType) :: this
    ! -- local
    integer(I4B) :: iasym
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    !
    ! -- Start by setting iasym to zero
    iasym = 0
    !
    ! -- NPF
    if (this%innpf > 0) then
      if (this%npf%iasym /= 0) iasym = 1
      if (this%npf%ixt3d /= 0) iasym = 1
    end if
    !
    ! -- GNC
    if (this%ingnc > 0) then
      if (this%gnc%iasym /= 0) iasym = 1
    end if
    !
    ! -- Check for any packages that introduce matrix asymmetry
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      if (packobj%iasym /= 0) iasym = 1
    end do
  end function gwf_get_iasym

  !> @brief Allocate memory for non-allocatable members
  !<
  subroutine allocate_scalars(this, modelname)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(GwfModelType) :: this
    character(len=*), intent(in) :: modelname
    !
    ! -- allocate members from parent class
    call this%NumericalModelType%allocate_scalars(modelname)
    !
    ! -- allocate members that are part of model class
    call mem_allocate(this%inic, 'INIC', this%memoryPath)
    call mem_allocate(this%inoc, 'INOC', this%memoryPath)
    call mem_allocate(this%innpf, 'INNPF', this%memoryPath)
    call mem_allocate(this%inbuy, 'INBUY', this%memoryPath)
    call mem_allocate(this%invsc, 'INVSC', this%memoryPath)
    call mem_allocate(this%insto, 'INSTO', this%memoryPath)
    call mem_allocate(this%incsub, 'INCSUB', this%memoryPath)
    call mem_allocate(this%inmvr, 'INMVR', this%memoryPath)
    call mem_allocate(this%inhfb, 'INHFB', this%memoryPath)
    call mem_allocate(this%ingnc, 'INGNC', this%memoryPath)
    call mem_allocate(this%inobs, 'INOBS', this%memoryPath)
    call mem_allocate(this%iss, 'ISS', this%memoryPath)
    call mem_allocate(this%inewtonur, 'INEWTONUR', this%memoryPath)
    !
    this%inic = 0
    this%inoc = 0
    this%innpf = 0
    this%inbuy = 0
    this%invsc = 0
    this%insto = 0
    this%incsub = 0
    this%inmvr = 0
    this%inhfb = 0
    this%ingnc = 0
    this%inobs = 0
    this%iss = 1 !default is steady-state (i.e., no STO package)
    this%inewtonur = 0 !default is to not use newton bottom head dampening
  end subroutine allocate_scalars

  !> @brief Create boundary condition packages for this model
  !!
  !! (1) create new-style package
  !! (2) add a pointer to the package
  !!
  !<
  subroutine package_create(this, filtyp, ipakid, ipaknum, pakname, mempath, &
                            inunit, iout)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error
    use ChdModule, only: chd_create
    use WelModule, only: wel_create
    use DrnModule, only: drn_create
    use RivModule, only: riv_create
    use GhbModule, only: ghb_create
    use RchModule, only: rch_create
    use EvtModule, only: evt_create
    use MawModule, only: maw_create
    use SfrModule, only: sfr_create
    use LakModule, only: lak_create
    use UzfModule, only: uzf_create
    use ApiModule, only: api_create
    ! -- dummy
    class(GwfModelType) :: this
    character(len=*), intent(in) :: filtyp
    integer(I4B), intent(in) :: ipakid
    integer(I4B), intent(in) :: ipaknum
    character(len=*), intent(in) :: pakname
    character(len=*), intent(in) :: mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    ! -- local
    class(BndType), pointer :: packobj
    class(BndType), pointer :: packobj2
    integer(I4B) :: ip
    !
    ! -- This part creates the package object
    select case (filtyp)
    case ('CHD6')
      call chd_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('WEL6')
      call wel_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('DRN6')
      call drn_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('RIV6')
      call riv_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('GHB6')
      call ghb_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('RCH6')
      call rch_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('EVT6')
      call evt_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('MAW6')
      call maw_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('SFR6')
      call sfr_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('LAK6')
      call lak_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('UZF6')
      call uzf_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case ('API6')
      call api_create(packobj, ipakid, ipaknum, inunit, iout, this%name, &
                      pakname, mempath)
    case default
      write (errmsg, *) 'Invalid package type: ', filtyp
      call store_error(errmsg, terminate=.TRUE.)
    end select
    !
    ! -- Check to make sure that the package name is unique, then store a
    !    pointer to the package in the model bndlist
    do ip = 1, this%bndlist%Count()
      packobj2 => GetBndFromList(this%bndlist, ip)
      if (packobj2%packName == pakname) then
        write (errmsg, '(a,a)') 'Cannot create package.  Package name  '// &
          'already exists: ', trim(pakname)
        call store_error(errmsg, terminate=.TRUE.)
      end if
    end do
    call AddBndToList(this%bndlist, packobj)
  end subroutine package_create

  !> @brief Check to make sure required input files have been specified
  !<
  subroutine ftype_check(this, indis)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error, count_errors
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), intent(in) :: indis
    ! -- local
    !
    ! -- Check for IC8, DIS(u), and NPF. Stop if not present.
    if (this%inic == 0) then
      write (errmsg, '(a)') &
        'Initial Conditions (IC6) package not specified.'
      call store_error(errmsg)
    end if
    if (indis == 0) then
      write (errmsg, '(a)') &
        'Discretization (DIS6, DISV6, or DISU6) Package not specified.'
      call store_error(errmsg)
    end if
    if (this%innpf == 0) then
      write (errmsg, '(a)') &
        'Node Property Flow (NPF6) Package not specified.'
      call store_error(errmsg)
    end if
    !
    if (count_errors() > 0) then
      write (errmsg, '(a)') 'One or more required package(s) not specified.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if
  end subroutine ftype_check

  !> @brief Cast to GWF model
  !<
  function CastAsGwfModel(model) result(gwfModel)
    implicit none
    class(*), pointer, intent(inout) :: model
    class(GwfModelType), pointer :: gwfModel

    gwfModel => null()
    if (.not. associated(model)) return
    select type (model)
    class is (GwfModelType)
      gwfModel => model
    end select
  end function CastAsGwfModel

  !> @brief Source package info and begin to process
  !<
  subroutine create_bndpkgs(this, bndpkgs, pkgtypes, pkgnames, &
                            mempaths, inunits)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, LENPACKAGENAME
    use CharacterStringModule, only: CharacterStringType
    ! -- dummy
    class(GwfModelType) :: this
    integer(I4B), dimension(:), allocatable, intent(inout) :: bndpkgs
    type(CharacterStringType), dimension(:), contiguous, &
      pointer, intent(inout) :: pkgtypes
    type(CharacterStringType), dimension(:), contiguous, &
      pointer, intent(inout) :: pkgnames
    type(CharacterStringType), dimension(:), contiguous, &
      pointer, intent(inout) :: mempaths
    integer(I4B), dimension(:), contiguous, &
      pointer, intent(inout) :: inunits
    ! -- local
    integer(I4B) :: ipakid, ipaknum
    character(len=LENFTYPE) :: pkgtype, bndptype
    character(len=LENPACKAGENAME) :: pkgname
    character(len=LENMEMPATH) :: mempath
    integer(I4B), pointer :: inunit
    integer(I4B) :: n

    if (allocated(bndpkgs)) then
      !
      ! -- create stress packages
      ipakid = 1
      bndptype = ''
      do n = 1, size(bndpkgs)
        !
        pkgtype = pkgtypes(bndpkgs(n))
        pkgname = pkgnames(bndpkgs(n))
        mempath = mempaths(bndpkgs(n))
        inunit => inunits(bndpkgs(n))
        !
        if (bndptype /= pkgtype) then
          ipaknum = 1
          bndptype = pkgtype
        end if
        !
        call this%package_create(pkgtype, ipakid, ipaknum, pkgname, mempath, &
                                 inunit, this%iout)
        ipakid = ipakid + 1
        ipaknum = ipaknum + 1
      end do
      !
      ! -- cleanup
      deallocate (bndpkgs)
    end if
  end subroutine create_bndpkgs

  !> @brief Source package info and begin to process
  !<
  subroutine create_packages(this)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, LENPACKAGENAME
    use CharacterStringModule, only: CharacterStringType
    use ArrayHandlersModule, only: expandarray
    use MemoryManagerModule, only: mem_setptr
    use MemoryHelperModule, only: create_mem_path
    use SimVariablesModule, only: idm_context
    use DisModule, only: dis_cr
    use DisvModule, only: disv_cr
    use DisuModule, only: disu_cr
    use GwfNpfModule, only: npf_cr
    use Xt3dModule, only: xt3d_cr
    use GwfBuyModule, only: buy_cr
    use GwfVscModule, only: vsc_cr
    use GwfStoModule, only: sto_cr
    use GwfCsubModule, only: csub_cr
    use GwfMvrModule, only: mvr_cr
    use GwfHfbModule, only: hfb_cr
    use GwfIcModule, only: ic_cr
    use GwfOcModule, only: oc_cr
    ! -- dummy
    class(GwfModelType) :: this
    ! -- local
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: pkgtypes => null()
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: pkgnames => null()
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: mempaths => null()
    integer(I4B), dimension(:), contiguous, &
      pointer :: inunits => null()
    character(len=LENMEMPATH) :: model_mempath
    character(len=LENFTYPE) :: pkgtype
    character(len=LENPACKAGENAME) :: pkgname
    character(len=LENMEMPATH) :: mempath
    integer(I4B), pointer :: inunit
    integer(I4B), dimension(:), allocatable :: bndpkgs
    integer(I4B) :: n
    integer(I4B) :: indis = 0 ! DIS enabled flag
    character(len=LENMEMPATH) :: mempathbuy = ''
    character(len=LENMEMPATH) :: mempathcsub = ''
    character(len=LENMEMPATH) :: mempathgnc = ''
    character(len=LENMEMPATH) :: mempathhfb = ''
    character(len=LENMEMPATH) :: mempathic = ''
    character(len=LENMEMPATH) :: mempathmvr = ''
    character(len=LENMEMPATH) :: mempathnpf = ''
    character(len=LENMEMPATH) :: mempathoc = ''
    character(len=LENMEMPATH) :: mempathobs
    character(len=LENMEMPATH) :: mempathsto = ''
    character(len=LENMEMPATH) :: mempathvsc = ''
    !
    ! -- set input model memory path
    model_mempath = create_mem_path(component=this%name, context=idm_context)
    !
    ! -- set pointers to model path package info
    call mem_setptr(pkgtypes, 'PKGTYPES', model_mempath)
    call mem_setptr(pkgnames, 'PKGNAMES', model_mempath)
    call mem_setptr(mempaths, 'MEMPATHS', model_mempath)
    call mem_setptr(inunits, 'INUNITS', model_mempath)
    !
    mempathobs = ''
    do n = 1, size(pkgtypes)
      !
      ! attributes for this input package
      pkgtype = pkgtypes(n)
      pkgname = pkgnames(n)
      mempath = mempaths(n)
      inunit => inunits(n)
      !
      ! -- create dis package as it is a prerequisite for other packages
      select case (pkgtype)
      case ('DIS6')
        indis = 1
        call dis_cr(this%dis, this%name, mempath, indis, this%iout)
      case ('DISV6')
        indis = 1
        call disv_cr(this%dis, this%name, mempath, indis, this%iout)
      case ('DISU6')
        indis = 1
        call disu_cr(this%dis, this%name, mempath, indis, this%iout)
      case ('NPF6')
        this%innpf = 1
        mempathnpf = mempath
      case ('BUY6')
        this%inbuy = 1
        mempathbuy = mempath
      case ('VSC6')
        this%invsc = 1
        mempathvsc = mempath
      case ('GNC6')
        this%ingnc = 1
        mempathgnc = mempath
      case ('HFB6')
        this%inhfb = 1
        mempathhfb = mempath
      case ('STO6')
        this%insto = 1
        mempathsto = mempath
      case ('CSUB6')
        this%incsub = 1
        mempathcsub = mempath
      case ('IC6')
        this%inic = 1
        mempathic = mempath
      case ('MVR6')
        this%inmvr = 1
        mempathmvr = mempath
      case ('OC6')
        this%inoc = 1
        mempathoc = mempath
      case ('OBS6')
        mempathobs = mempath
      case ('WEL6', 'DRN6', 'RIV6', 'GHB6', 'RCH6', &
            'EVT6', 'API6', 'CHD6', 'MAW6', 'SFR6', &
            'LAK6', 'UZF6')
        call expandarray(bndpkgs)
        bndpkgs(size(bndpkgs)) = n
      case default
        ! TODO
      end select
    end do
    !
    ! -- Create packages that are tied directly to model
    call npf_cr(this%npf, this%name, mempathnpf, this%innpf, this%iout)
    call xt3d_cr(this%xt3d, this%name, this%innpf, this%iout)
    call buy_cr(this%buy, this%name, mempathbuy, this%inbuy, this%iout)
    call vsc_cr(this%vsc, this%name, mempathvsc, this%invsc, this%iout)
    call gnc_cr(this%gnc, this%name, mempathgnc, this%ingnc, this%iout)
    call hfb_cr(this%hfb, this%name, mempathhfb, this%inhfb, this%iout)
    call sto_cr(this%sto, this%name, mempathsto, this%insto, this%iout)
    call csub_cr(this%csub, this%name, mempathcsub, this%insto, &
                 this%sto%packName, this%incsub, this%iout)
    call ic_cr(this%ic, this%name, mempathic, this%inic, this%iout, this%dis)
    call mvr_cr(this%mvr, this%name, mempathmvr, this%inmvr, this%iout, &
                this%dis)
    call oc_cr(this%oc, this%name, mempathoc, this%inoc, this%iout)
    call gwf_obs_cr(this%obs, this%inobs)
    ! -- obs inUnitObs points to inobs, so opening the OBS input sets inobs
    if (mempathobs /= '') &
      call this%obs%obs_set_input_mempath(mempathobs, this%iout)
    !
    ! -- Check to make sure that required ftype's have been specified
    call this%ftype_check(indis)
    !
    call this%create_bndpkgs(bndpkgs, pkgtypes, pkgnames, mempaths, inunits)
  end subroutine create_packages

  !> @brief Write model namfile options to list file
  !<
  subroutine log_namfile_options(this, found)
    use GwfNamInputModule, only: GwfNamParamFoundType
    class(GwfModelType) :: this
    type(GwfNamParamFoundType), intent(in) :: found

    write (this%iout, '(1x,a)') 'NAMEFILE OPTIONS:'

    if (found%newton) then
      write (this%iout, '(4x,a)') &
        'NEWTON-RAPHSON method enabled for the model.'
      if (found%under_relaxation) then
        write (this%iout, '(4x,a,a)') &
          'NEWTON-RAPHSON UNDER-RELAXATION based on the bottom ', &
          'elevation of the model will be applied to the model.'
      end if
    end if

    if (found%print_input) then
      write (this%iout, '(4x,a)') 'STRESS PACKAGE INPUT WILL BE PRINTED '// &
        'FOR ALL MODEL STRESS PACKAGES'
    end if

    if (found%print_flows) then
      write (this%iout, '(4x,a)') 'PACKAGE FLOWS WILL BE PRINTED '// &
        'FOR ALL MODEL PACKAGES'
    end if

    if (found%save_flows) then
      write (this%iout, '(4x,a)') &
        'FLOWS WILL BE SAVED TO BUDGET FILE SPECIFIED IN OUTPUT CONTROL'
    end if

    write (this%iout, '(1x,a)') 'END NAMEFILE OPTIONS:'
  end subroutine log_namfile_options

  !> @brief Check for steady state period
  !!
  !! Write warning message if steady state
  !! period and adaptive time stepping is
  !! active for the period
  !!
  !<
  subroutine steady_period_check(this)
    ! -- modules
    use TdisModule, only: kper, ats
    use SimVariablesModule, only: warnmsg
    use SimModule, only: store_warning
    ! -- dummy
    class(GwfModelType) :: this
    if (this%iss == 1) then
      if (ats%isAdaptivePeriod(kper)) then
        write (warnmsg, '(a,a,a,i0,a)') &
          'GWF Model (', trim(this%name), ') is steady state for period ', &
          kper, ' and adaptive time stepping is active.  Adaptive time &
          &stepping may not work properly for steady-state conditions.'
        call store_warning(warnmsg)
      end if
    end if
  end subroutine steady_period_check

end module GwfModule
