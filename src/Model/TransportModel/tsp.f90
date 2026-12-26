!> @brief This module contains the base transport model type
!!
!! This module contains the base class for transport models.
!!
!<

module TransportModelModule
  use KindModule, only: DP, I4B
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use BaseDisModule, only: GridArgsType
  use ConstantsModule, only: LENFTYPE, LINELENGTH, DZERO, LENPAKLOC, &
                             LENMEMPATH, LENVARNAME
  use SimVariablesModule, only: errmsg
  use NumericalModelModule, only: NumericalModelType
  use BndModule, only: BndType, GetBndFromList, BndFcArgsType, BndCfArgsType, &
                       BndFlowArgsType
  use TspIcModule, only: TspIcType
  use TspFmiModule, only: TspFmiType, FmiArgsType
  use TspAdvModule, only: TspAdvType, AdvArgsType
  use TspSsmModule, only: TspSsmType
  use TspMvtModule, only: TspMvtType
  use TspAptModule, only: TspAptType, AptFcArgsType
  use TspOcModule, only: TspOcType
  use TspObsModule, only: TspObsType
  use BudgetModule, only: BudgetType, BudgetTermArgsType, budget_term_args
  use MatrixBaseModule
  use Xt3dModule, only: Xt3dType, Xt3dStageArgsType

  implicit none

  private

  public :: TransportModelType
  public :: TspStageArgsType
  public :: TspOutputFlagsType
  public :: TSP_FMI_FC, TSP_MVT_FC, TSP_STO_FC, TSP_ADV_FC, TSP_DSP_FC, &
            TSP_SSM_FC, TSP_BND_FC, TSP_BND_CF, TSP_STO_MST, TSP_STO_EST
  public :: TSP_DSP_CQ, TSP_STO_CQ, TSP_STO_BD, TSP_STO_SAVE, TSP_STO_DV

  ! -- the fill-coefficients stages of a transport model (gwt_fc, gwe_fc),
  !    shared with rust/src/model/transport_model/tsp.rs; the storage
  !    stage is MST or EST and the dispersion stage DSP or CND
  integer(I4B), parameter :: TSP_FMI_FC = 1
  integer(I4B), parameter :: TSP_MVT_FC = 2
  integer(I4B), parameter :: TSP_STO_FC = 3
  integer(I4B), parameter :: TSP_ADV_FC = 4
  integer(I4B), parameter :: TSP_DSP_FC = 5
  integer(I4B), parameter :: TSP_SSM_FC = 6
  integer(I4B), parameter :: TSP_BND_FC = 7
  ! -- the calculate-coefficients stage of a boundary package (bnd_cf)
  integer(I4B), parameter :: TSP_BND_CF = 8
  ! -- the storage package of TspStageArgsType
  ! -- the flow (cq), budget (bd), and output (ot) stages of a time step,
  !    shared with Rust (transport_model/tsp.rs)
  integer(I4B), parameter :: TSP_FLOWJA_ZERO = 11
  integer(I4B), parameter :: TSP_ADV_CQ = 12
  integer(I4B), parameter :: TSP_DSP_CQ = 13
  integer(I4B), parameter :: TSP_STO_CQ = 14
  integer(I4B), parameter :: TSP_SSM_CQ = 15
  integer(I4B), parameter :: TSP_FMI_CQ = 16
  integer(I4B), parameter :: TSP_BND_CQ = 17
  integer(I4B), parameter :: TSP_FLOWJA_DIAGSUM = 18
  integer(I4B), parameter :: TSP_BUDGET_RESET = 21
  integer(I4B), parameter :: TSP_STO_BD = 22
  integer(I4B), parameter :: TSP_SSM_BD = 23
  integer(I4B), parameter :: TSP_FMI_BD = 24
  integer(I4B), parameter :: TSP_MVT_BD = 25
  integer(I4B), parameter :: TSP_BND_BD = 26
  integer(I4B), parameter :: TSP_OBS_OT = 31
  integer(I4B), parameter :: TSP_BND_OBS_OT = 32
  integer(I4B), parameter :: TSP_STO_SAVE = 33
  integer(I4B), parameter :: TSP_FLOWJA_SAVE = 34
  integer(I4B), parameter :: TSP_FMI_SAVE = 35
  integer(I4B), parameter :: TSP_SSM_SAVE = 36
  integer(I4B), parameter :: TSP_BND_SAVE_MODEL = 37
  integer(I4B), parameter :: TSP_BND_SAVE_PACKAGE = 38
  integer(I4B), parameter :: TSP_MVT_SAVE = 39
  integer(I4B), parameter :: TSP_SSM_PRINT = 40
  integer(I4B), parameter :: TSP_BND_PRINT_MODEL = 41
  integer(I4B), parameter :: TSP_BND_PRINT_PACKAGE = 42
  integer(I4B), parameter :: TSP_MVT_PRINT = 43
  integer(I4B), parameter :: TSP_STO_DV = 44
  integer(I4B), parameter :: TSP_BND_DV = 45
  integer(I4B), parameter :: TSP_OC_OT = 46
  integer(I4B), parameter :: TSP_BND_BDSUMMARY = 47
  integer(I4B), parameter :: TSP_MVT_BDSUMMARY = 48
  integer(I4B), parameter :: TSP_BUDGET_FINALIZE = 49
  integer(I4B), parameter :: TSP_BUDGET_PRINT = 50
  integer(I4B), parameter :: TSP_BUDGET_CSV = 51
  integer(I4B), parameter :: TSP_TIMES_PRINT = 52
  integer(I4B), parameter :: TSP_NOT_CONVERGED = 53
  integer(I4B), parameter :: TSP_STO_MST = 1
  integer(I4B), parameter :: TSP_STO_EST = 2

  !> A flow package of the SSM terms for a solution run from Rust: the
  !! advanced transport package flag, its boundaries' cells and flows, and
  !! the source of their concentrations (isrctype, as tsp-ssm.f90): an
  !! auxiliary variable (iauxpos of naux) or SPC values
  !> An array the model reset zeroes: n values at x
  type, bind(C) :: TspZeroArgsType
    integer(c_int) :: n
    type(c_ptr) :: x
  end type TspZeroArgsType

  type, bind(C) :: SsmPackageArgsType
    integer(c_int) :: iatp, nbound, isrctype, naux, iauxpos
    integer(c_int) :: readasarrays, maxbound
    type(c_ptr) :: nodelist, flow, auxvar, dblvec
  end type SsmPackageArgsType

  !> The fill-coefficients stage arguments of a transport model for a
  !! solution run from Rust: the packages in use (indsp -1 when the
  !! Fortran runs XT3D, before xt3d_ar), the model arrays and the solution's matrix
  !! values, the storage package (isto, its arguments at sto) and the
  !! dispersion arguments, which the GWT or GWE model sets, with the
  !! matrix addition buffers of each package (none for EST), and the FMI,
  !! ADV, SSM, and boundary package arguments, with those of the expanded
  !! advanced transport packages (apt), and the mover terms (nmvt at mvt,
  !! with the mover's scale factor mvtscale), the cf arguments of each
  !! boundary package (bndcf), and the model reset: ireset 1 when it only
  !! zeroes the nzero arrays at zero (apt_reset), 0 when the Fortran runs it,
  !! and the XT3D stage arguments of the dispersion package (xt3d, null
  !! without XT3D)
  type, bind(C) :: TspStageArgsType
    integer(c_int) :: nodes, nja, namat
    integer(c_int) :: iflowerr, inmvt, insto, inadv, indsp, inssm, nbnd
    type(c_ptr) :: x, xold, rhs, idxglo, amat
    integer(c_int) :: isto, nsto
    type(c_ptr) :: sto, stopos, stoval
    integer(c_int) :: ndsp
    type(c_ptr) :: dsp, dsppos, dspval
    integer(c_int) :: nadv
    type(c_ptr) :: advpos, advval
    type(GridArgsType) :: grid
    type(FmiArgsType) :: fmi
    type(AdvArgsType) :: adv
    integer(c_int) :: nflowpack, iconc
    real(c_double) :: eqnsclfac
    type(c_ptr) :: ibound, ssm, bndfc, apt
    integer(c_int) :: nmvt
    real(c_double) :: mvtscale
    type(c_ptr) :: mvt
    type(c_ptr) :: bndcf
    integer(c_int) :: ireset, nzero
    type(c_ptr) :: zero
    type(c_ptr) :: xt3d
  end type TspStageArgsType

  !> @brief The flow, budget, and output stage arguments of a transport
  !! model run from Rust: the fc stage arguments (TspStageArgsType, with no
  !! matrix), the model flows (nja), the FMI flow correction (null unless
  !! applied), the EST rates (null for MST), and the budget terms of the
  !! storage package, of FMI, of each SSM flow package (texts only), and of
  !! each boundary package (texts only), with each boundary package's flow
  !! arguments
  type, bind(C) :: TspFlowArgsType
    type(c_ptr) :: stage
    integer(c_int) :: nja, infmi
    type(c_ptr) :: flowja, flowcorrect
    type(c_ptr) :: ratesto, ratedcyw, ratedcys
    integer(c_int) :: nstoterm, nfmiterm
    type(c_ptr) :: stoterm, fmiterm, ssmterm, bndterm, bnd
    type(c_ptr) :: mvt !< the mover's budget stage arguments (MvtBdArgsType), or null
  end type TspFlowArgsType

  !> @brief The flags of the flow, budget, and output stages of a time step
  type :: TspOutputFlagsType
    integer(I4B) :: isuppress_output = 0
    integer(I4B) :: idvsave = 0
    integer(I4B) :: idvprint = 0
    integer(I4B) :: icbcfl = 0
    integer(I4B) :: icbcun = 0
    integer(I4B) :: ibudfl = 0
    integer(I4B) :: ipflag = 0
  end type TspOutputFlagsType

  interface
    function tsp_rs_cq_next(f, next, code, ip) result(more) &
      bind(C, name='tsp_rs_cq_next')
      import :: c_int, TspFlowArgsType
      type(TspFlowArgsType), intent(in) :: f
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function tsp_rs_cq_next
    function tsp_rs_bd_next(f, budget, next, code, ip) result(more) &
      bind(C, name='tsp_rs_bd_next')
      import :: c_int, c_ptr, TspFlowArgsType
      type(TspFlowArgsType), intent(in) :: f
      type(c_ptr), value :: budget
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function tsp_rs_bd_next
    function tsp_rs_ot_next(f, budget, ibudfl, icnvg, ipflag, next, code, &
                            ip) result(more) bind(C, name='tsp_rs_ot_next')
      import :: c_int, c_ptr, TspFlowArgsType
      type(TspFlowArgsType), intent(in) :: f
      type(c_ptr), value :: budget
      integer(c_int), value :: ibudfl, icnvg, ipflag
      integer(c_int), intent(inout) :: next
      integer(c_int), intent(out) :: code, ip
      integer(c_int) :: more
    end function tsp_rs_ot_next
  end interface

  type, extends(NumericalModelType) :: TransportModelType

    ! Generalized transport package types common to either GWT or GWE
    type(TspAdvType), pointer :: adv => null() !< advection package
    type(TspFmiType), pointer :: fmi => null() !< flow model interface
    type(TspIcType), pointer :: ic => null() !< initial conditions package
    type(TspMvtType), pointer :: mvt => null() !< mover transport package
    type(TspObsType), pointer :: obs => null() !< observation package
    type(TspOcType), pointer :: oc => null() !< output control package
    type(TspSsmType), pointer :: ssm => null() !< source sink mixing package
    type(BudgetType), pointer :: budget => null() !< budget object
    integer(I4B), pointer :: infmi => null() ! unit number FMI
    integer(I4B), pointer :: inadv => null() !< unit number ADV
    integer(I4B), pointer :: inic => null() !< unit number IC
    integer(I4B), pointer :: inmvt => null() !< unit number MVT
    integer(I4B), pointer :: inoc => null() !< unit number OC
    integer(I4B), pointer :: inobs => null() !< unit number OBS

    integer(I4B), pointer :: inssm => null() !< unit number SSM
    real(DP), pointer :: eqnsclfac => null() !< constant factor by which all terms in the model's governing equation are scaled (divided) for formulation and solution
    ! Labels that will be defined
    character(len=LENVARNAME) :: tsptype = '' !< "solute" or "heat"
    character(len=LENVARNAME) :: depvartype = '' !< "concentration" or "temperature"
    character(len=LENVARNAME) :: depvarunit = '' !< "mass" or "energy"
    character(len=LENVARNAME) :: depvarunitabbrev = '' !< "M" or "E"

    integer(I4B), pointer :: idv_scale => null() ! x and rhs scaling flag

    type(TspStageArgsType) :: rsstage !< fc stage arguments of a solution run from Rust
    type(Xt3dStageArgsType) :: rsxt3d !< XT3D stage arguments of the dispersion package
    type(SsmPackageArgsType), dimension(:), allocatable :: rsssm !< SSM flow packages of a solution run from Rust
    type(BndFcArgsType), dimension(:), allocatable :: rsbndfc !< boundary package fc arguments of a solution run from Rust
    type(BndCfArgsType), dimension(:), allocatable :: rsbndcf !< boundary package cf arguments of a solution run from Rust
    type(TspZeroArgsType), dimension(:), allocatable :: rszero !< arrays the reset of a solution run from Rust zeroes
    type(AptFcArgsType), dimension(:), allocatable :: rsaptfc !< advanced transport package fc arguments of a solution run from Rust
    type(TspFlowArgsType) :: rsflow !< flow, budget, and output stage arguments
    type(BudgetTermArgsType), dimension(:), allocatable :: rsstoterm !< storage package budget terms
    type(BudgetTermArgsType), dimension(:), allocatable :: rsfmiterm !< FMI budget terms
    type(BudgetTermArgsType), dimension(:), allocatable :: rsssmterm !< SSM budget texts of each flow package
    type(BudgetTermArgsType), dimension(:), allocatable :: rsbndterm !< budget texts of each boundary package
    type(BndFlowArgsType), dimension(:), allocatable :: rsbndflow !< flow arguments of each boundary package

  contains

    ! -- public
    procedure, public :: tsp_cr
    procedure, public :: tsp_df
    procedure, public :: tsp_da
    procedure, public :: tsp_ac
    procedure, public :: tsp_mc
    procedure, public :: tsp_ar
    procedure, public :: tsp_rp
    procedure, public :: tsp_ad
    procedure, public :: tsp_fc
    procedure, public :: tsp_cc
    procedure, public :: model_cq => tsp_cq
    procedure, public :: model_bd => tsp_bd
    procedure, public :: model_ot => tsp_ot
    procedure, public :: tsp_rs_flow_args
    procedure, public :: tsp_flow_stage
    procedure, public :: allocate_tsp_scalars
    procedure, public :: set_tsp_labels
    procedure, public :: ftype_check
    procedure, public :: get_idv_scale => tsp_get_idv_scale
    procedure, public :: tsp_rs_stage_args
    procedure, public :: tsp_rs_xt3d_args
    procedure, public :: tsp_fc_stage
    ! -- private
    procedure, private :: tsp_ot_flowja
    procedure, private :: create_tsp_packages
    procedure, private :: log_namfile_options

  end type TransportModelType

contains

  !> @brief Create a new generalized transport model object
  !!
  !! Create a new transport model that will be further refined into GWT or GWE
  !<
  subroutine tsp_cr(this, filename, id, modelname, macronym, indis)
    ! -- modules
    use MemoryHelperModule, only: create_mem_path
    use MemoryManagerExtModule, only: mem_set_value
    use SimVariablesModule, only: idm_context
    use GwtNamInputModule, only: GwtNamParamFoundType
    use BudgetModule, only: budget_cr
    ! -- dummy
    class(TransportModelType) :: this
    character(len=*), intent(in) :: filename
    integer(I4B), intent(in) :: id
    integer(I4B), intent(inout) :: indis
    character(len=*), intent(in) :: modelname
    character(len=*), intent(in) :: macronym
    ! -- local
    character(len=LENMEMPATH) :: input_mempath
    character(len=LINELENGTH) :: lst_fname
    type(GwtNamParamFoundType) :: found
    !
    ! -- Assign values
    this%filename = filename
    this%name = modelname
    this%id = id
    this%macronym = macronym
    !
    ! -- set input model namfile memory path
    input_mempath = create_mem_path(modelname, 'NAM', idm_context)
    !
    ! -- copy option params from input context
    call mem_set_value(lst_fname, 'LIST', input_mempath, found%list)
    call mem_set_value(this%iprpak, 'PRINT_INPUT', input_mempath, &
                       found%print_input)
    call mem_set_value(this%iprflow, 'PRINT_FLOWS', input_mempath, &
                       found%print_flows)
    call mem_set_value(this%ipakcb, 'SAVE_FLOWS', input_mempath, &
                       found%save_flows)
    call mem_set_value(this%idv_scale, 'IDV_SCALE', input_mempath, &
                       found%idv_scale)
    !
    ! -- create the list file
    call this%create_lstfile(lst_fname, filename, found%list, &
                             'TRANSPORT MODEL ('//trim(macronym)//')')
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
    call this%create_tsp_packages(indis)
  end subroutine tsp_cr

  !> @brief Generalized transport model define model
  !!
  !! This subroutine extended by either GWT or GWE.  This routine calls the
  !! define (df) routines for each attached package and sets variables and
  !! pointers.
  !<
  subroutine tsp_df(this)
    ! -- dummy
    class(TransportModelType) :: this
  end subroutine tsp_df

  !> @brief Generalized transport model add connections
  !!
  !! This subroutine extended by either GWT or GWE.  This routine adds the
  !! internal connections of this model to the sparse matrix
  !<
  subroutine tsp_ac(this, sparse)
    ! -- modules
    use SparseModule, only: sparsematrix
    ! -- dummy
    class(TransportModelType) :: this
    type(sparsematrix), intent(inout) :: sparse
  end subroutine tsp_ac

  !> @brief Generalized transport model map coefficients
  !!
  !! This subroutine extended by either GWT or GWE.  This routine maps the
  !! positions of this models connections in the numerical solution coefficient
  !! matrix.
  !<
  subroutine tsp_mc(this, matrix_sln)
    ! -- dummy
    class(TransportModelType) :: this
    class(MatrixBaseType), pointer :: matrix_sln !< global system matrix
  end subroutine tsp_mc

  !> @brief Generalized transport model allocate and read
  !!
  !! This subroutine extended by either GWT or GWE.  This routine calls
  !! the allocate and reads (ar) routines of attached packages and allocates
  !! memory for arrays required by the model object.
  !<
  subroutine tsp_ar(this)
    ! -- dummy
    class(TransportModelType) :: this
  end subroutine tsp_ar

  !> @brief Generalized transport model read and prepare
  !!
  !! This subroutine extended by either GWT or GWE.  This routine calls
  !! the read and prepare (rp) routines of attached packages.
  !<
  subroutine tsp_rp(this)
    ! -- dummy
    class(TransportModelType) :: this
  end subroutine tsp_rp

  !> @brief Generalized transport model time step advance
  !!
  !! This subroutine extended by either GWT or GWE.  This routine calls
  !! the advance time step (ad) routines of attached packages.
  !<
  subroutine tsp_ad(this)
    ! -- dummy
    class(TransportModelType) :: this
  end subroutine tsp_ad

  !> @brief Generalized transport model fill coefficients
  !!
  !! This subroutine extended by either GWT or GWE.  This routine calls
  !! the fill coefficients (fc) routines of attached packages.
  !<
  subroutine tsp_fc(this, kiter, matrix_sln, inwtflag)
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in) :: inwtflag
  end subroutine tsp_fc

  !> @brief Generalized transport model final convergence check
  !!
  !! This subroutine extended by either GWT or GWE.  This routine calls
  !! the convergence check (cc) routines of attached packages.
  !<
  subroutine tsp_cc(this, innertot, kiter, iend, icnvgmod, cpak, ipak, dpak)
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: innertot
    integer(I4B), intent(in) :: kiter
    integer(I4B), intent(in) :: iend
    integer(I4B), intent(in) :: icnvgmod
    character(len=LENPAKLOC), intent(inout) :: cpak
    integer(I4B), intent(inout) :: ipak
    real(DP), intent(inout) :: dpak
  end subroutine tsp_cc

  !> @brief Generalized transport model calculate flows
  !!
  !! Construct the flowja array.  Flowja is calculated each time, even if
  !! output is suppressed.  (flowja is positive into a cell.)  The diagonal
  !! position of the flowja array will contain the flow residual after these
  !! routines are called, so each package is responsible for adding its flow
  !! to this diagonal position.  Each boundary package's cf routine runs
  !! first to regenerate non-linear terms to be consistent with the final
  !! solution.  The package routines run in the order Rust gives; Rust runs
  !! the stages it can itself.
  !<
  subroutine tsp_cq(this, icnvg, isuppress_output)
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    ! -- local
    type(TspOutputFlagsType) :: o
    integer(I4B) :: next, code, ip
    !
    call this%tsp_rs_flow_args()
    o%isuppress_output = isuppress_output
    next = 0
    do while (tsp_rs_cq_next(this%rsflow, next, code, ip) /= 0)
      call this%tsp_flow_stage(code, ip, o)
    end do
  end subroutine tsp_cq

  !> @brief Generalized transport model budget
  !!
  !! Add the ins and outs of each package to the model budget, after
  !! resetting it.  In a subsequent exchange call, exchange flows might
  !! also be added.  The package routines run in the order Rust gives; Rust
  !! runs the stages it can itself.
  !<
  subroutine tsp_bd(this, icnvg, isuppress_output)
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    ! -- local
    type(TspOutputFlagsType) :: o
    integer(I4B) :: next, code, ip
    !
    ! -- Save the solution convergence flag
    this%icnvg = icnvg
    !
    call this%tsp_rs_flow_args()
    o%isuppress_output = isuppress_output
    next = 0
    do while (tsp_rs_bd_next(this%rsflow, this%budget%rs, next, code, ip) /= 0)
      call this%tsp_flow_stage(code, ip, o)
    end do
  end subroutine tsp_bd

  !> @brief Generalized transport model output routine
  !!
  !! Calculate and save observations, save and print flows, save and print
  !! dependent variables, and print budget summaries.  The package routines
  !! run in the order Rust gives; Rust runs the stages it can itself.
  !<
  subroutine tsp_ot(this)
    ! -- modules
    use TdisModule, only: endofperiod
    ! -- dummy
    class(TransportModelType) :: this
    ! -- local
    type(TspOutputFlagsType) :: o
    integer(I4B) :: next, code, ip
    !
    ! -- Set write and print flags
    if (this%oc%oc_save(trim(this%depvartype))) o%idvsave = 1
    if (this%oc%oc_print(trim(this%depvartype))) o%idvprint = 1
    if (this%oc%oc_save('BUDGET')) o%icbcfl = 1
    if (this%oc%oc_print('BUDGET')) o%ibudfl = 1
    o%icbcun = this%oc%oc_save_unit('BUDGET')
    !
    ! -- Override ibudfl and idvprint flags for nonconvergence
    !    and end of period
    o%ibudfl = this%oc%set_print_flag('BUDGET', this%icnvg, endofperiod)
    o%idvprint = this%oc%set_print_flag(trim(this%depvartype), &
                                        this%icnvg, endofperiod)
    !
    call this%tsp_rs_flow_args()
    next = 0
    do while (tsp_rs_ot_next(this%rsflow, this%budget%rs, o%ibudfl, &
                             this%icnvg, o%ipflag, next, code, ip) /= 0)
      call this%tsp_flow_stage(code, ip, o)
    end do
  end subroutine tsp_ot

  !> @brief The flow, budget, and output stage arguments of the model, in
  !! rsflow, for the fc stage arguments in rsstage, which the GWT or GWE
  !! model sets first with no matrix, and then its storage package terms
  !<
  subroutine tsp_rs_flow_args(this)
    class(TransportModelType), target :: this
    type(TspFlowArgsType), pointer :: f
    class(BndType), pointer :: packobj
    integer(I4B) :: ip, n
    !
    f => this%rsflow
    f%stage = c_loc(this%rsstage)
    f%nja = this%nja
    f%infmi = this%infmi
    f%flowja = c_loc(this%flowja)
    f%flowcorrect = c_null_ptr
    if (this%fmi%iflowerr /= 0) f%flowcorrect = c_loc(this%fmi%flowcorrect)
    f%ratesto = c_null_ptr
    f%ratedcyw = c_null_ptr
    f%ratedcys = c_null_ptr
    f%nstoterm = 0
    f%stoterm = c_null_ptr
    !
    ! -- FMI budget terms
    this%rsfmiterm = this%fmi%fmi_bd_terms()
    f%nfmiterm = size(this%rsfmiterm)
    f%fmiterm = c_null_ptr
    if (f%nfmiterm > 0) f%fmiterm = c_loc(this%rsfmiterm)
    !
    ! -- SSM budget text of each flow package
    n = this%rsstage%nflowpack
    if (allocated(this%rsssmterm)) then
      if (size(this%rsssmterm) /= n) deallocate (this%rsssmterm)
    end if
    if (.not. allocated(this%rsssmterm)) allocate (this%rsssmterm(n))
    do ip = 1, n
      this%rsssmterm(ip) = &
        budget_term_args(this%fmi%gwfpackages(ip)%budtxt, &
                         'SSM_'//adjustl(trim(this%fmi%flowpacknamearray(ip))))
    end do
    f%ssmterm = c_null_ptr
    if (n > 0) f%ssmterm = c_loc(this%rsssmterm)
    !
    ! -- budget text and flow arguments of each boundary package
    n = this%rsstage%nbnd
    if (allocated(this%rsbndterm)) then
      if (size(this%rsbndterm) /= n) deallocate (this%rsbndterm)
    end if
    if (.not. allocated(this%rsbndterm)) allocate (this%rsbndterm(n))
    if (allocated(this%rsbndflow)) then
      if (size(this%rsbndflow) /= n) deallocate (this%rsbndflow)
    end if
    if (.not. allocated(this%rsbndflow)) allocate (this%rsbndflow(n))
    do ip = 1, n
      packobj => GetBndFromList(this%bndlist, ip)
      this%rsbndterm(ip) = budget_term_args(packobj%text, packobj%packName)
      this%rsbndflow(ip) = packobj%bnd_flow_args()
    end do
    f%bndterm = c_null_ptr
    f%bnd = c_null_ptr
    if (n > 0) then
      f%bndterm = c_loc(this%rsbndterm)
      f%bnd = c_loc(this%rsbndflow)
    end if
    f%mvt = c_null_ptr
    if (this%inmvt > 0) f%mvt = this%mvt%mvt_bd_args()
  end subroutine tsp_rs_flow_args

  !> @brief Run one flow, budget, or output stage of the model that Rust
  !! hands back, for the package numbered ip when a boundary package's;
  !! the GWT or GWE model runs its storage and dispersion stages
  !<
  subroutine tsp_flow_stage(this, code, ip, o)
    ! -- modules
    use TdisModule, only: kstp, kper, totim, delt, tdis_ot
    use SparseModule, only: csr_diagsum
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: code
    integer(I4B), intent(in) :: ip
    type(TspOutputFlagsType), intent(inout) :: o
    ! -- local
    class(BndType), pointer :: packobj
    integer(I4B) :: i
    ! -- formats
    character(len=*), parameter :: fmtnocnvg = &
      "(1X,/9X,'****FAILED TO MEET SOLVER CONVERGENCE CRITERIA IN TIME STEP ', &
      &I0,' OF STRESS PERIOD ',I0,'****')"
    !
    if (ip > 0) packobj => GetBndFromList(this%bndlist, ip)
    select case (code)
    case (TSP_FLOWJA_ZERO)
      do i = 1, this%nja
        this%flowja(i) = DZERO
      end do
    case (TSP_ADV_CQ)
      call this%adv%adv_cq(this%x, this%flowja)
    case (TSP_SSM_CQ)
      call this%ssm%ssm_cq(this%flowja)
    case (TSP_FMI_CQ)
      call this%fmi%fmi_cq(this%x, this%flowja)
    case (TSP_BND_CF)
      call packobj%bnd_cf()
    case (TSP_BND_CQ)
      call packobj%bnd_cq(this%x, this%flowja)
    case (TSP_FLOWJA_DIAGSUM)
      call csr_diagsum(this%dis%con%ia, this%flowja)
    case (TSP_BUDGET_RESET)
      call this%budget%reset()
    case (TSP_SSM_BD)
      call this%ssm%ssm_bd(o%isuppress_output, this%budget)
    case (TSP_FMI_BD)
      call this%fmi%fmi_bd(o%isuppress_output, this%budget)
    case (TSP_MVT_BD)
      call this%mvt%mvt_bd()
    case (TSP_BND_BD)
      call packobj%bnd_bd(this%budget)
    case (TSP_OBS_OT)
      call this%obs%obs_bd()
      call this%obs%obs_ot()
    case (TSP_BND_OBS_OT)
      call packobj%bnd_bd_obs()
      call packobj%bnd_ot_obs()
    case (TSP_FLOWJA_SAVE)
      call this%tsp_ot_flowja(this%nja, this%flowja, o%icbcfl, o%icbcun)
    case (TSP_FMI_SAVE)
      call this%fmi%fmi_ot_flow(o%icbcfl, o%icbcun)
    case (TSP_SSM_SAVE)
      call this%ssm%ssm_ot_flow(icbcfl=o%icbcfl, ibudfl=0, icbcun=o%icbcun)
    case (TSP_BND_SAVE_MODEL)
      call packobj%bnd_ot_model_flows(icbcfl=o%icbcfl, ibudfl=0, &
                                      icbcun=o%icbcun)
    case (TSP_BND_SAVE_PACKAGE)
      call packobj%bnd_ot_package_flows(icbcfl=o%icbcfl, ibudfl=0)
    case (TSP_MVT_SAVE)
      call this%mvt%mvt_ot_saveflow(o%icbcfl, o%ibudfl)
    case (TSP_SSM_PRINT)
      call this%ssm%ssm_ot_flow(icbcfl=o%icbcfl, ibudfl=o%ibudfl, icbcun=0)
    case (TSP_BND_PRINT_MODEL)
      call packobj%bnd_ot_model_flows(icbcfl=o%icbcfl, ibudfl=o%ibudfl, &
                                      icbcun=0)
    case (TSP_BND_PRINT_PACKAGE)
      call packobj%bnd_ot_package_flows(icbcfl=0, ibudfl=o%ibudfl)
    case (TSP_MVT_PRINT)
      call this%mvt%mvt_ot_printflow(o%icbcfl, o%ibudfl)
    case (TSP_BND_DV)
      call packobj%bnd_ot_dv(o%idvsave, o%idvprint)
    case (TSP_OC_OT)
      call this%oc%oc_ot(o%ipflag, this%icnvg)
    case (TSP_BND_BDSUMMARY)
      call packobj%bnd_ot_bdsummary(kstp, kper, this%iout, o%ibudfl)
    case (TSP_MVT_BDSUMMARY)
      call this%mvt%mvt_ot_bdsummary(o%ibudfl)
    case (TSP_BUDGET_FINALIZE)
      call this%budget%finalize_step(delt)
    case (TSP_BUDGET_PRINT)
      o%ipflag = 1
      call this%budget%budget_ot(kstp, kper, this%iout)
    case (TSP_BUDGET_CSV)
      call this%budget%writecsv(totim)
    case (TSP_TIMES_PRINT)
      call tdis_ot(this%iout)
    case (TSP_NOT_CONVERGED)
      write (this%iout, fmtnocnvg) kstp, kper
    end select
  end subroutine tsp_flow_stage

  !> @brief Generalized transport model output routine
  !!
  !! Write intercell flows for the transport model
  !<
  subroutine tsp_ot_flowja(this, nja, flowja, icbcfl, icbcun)
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: nja
    real(DP), dimension(nja), intent(in) :: flowja
    integer(I4B), intent(in) :: icbcfl
    integer(I4B), intent(in) :: icbcun
    ! -- local
    integer(I4B) :: ibinun
    ! -- formats
    !
    ! -- Set unit number for binary output
    if (this%ipakcb < 0) then
      ibinun = icbcun
    elseif (this%ipakcb == 0) then
      ibinun = 0
    else
      ibinun = this%ipakcb
    end if
    if (icbcfl == 0) ibinun = 0
    !
    ! -- Write the face flows if requested
    if (ibinun /= 0) then
      call this%dis%record_connection_array(flowja, ibinun, this%iout)
    end if
  end subroutine tsp_ot_flowja

  !> @brief Allocate scalar variables for transport model
  !!
  !!  Method to allocate memory for non-allocatable members.
  !<
  subroutine allocate_tsp_scalars(this, modelname)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(TransportModelType) :: this
    character(len=*), intent(in) :: modelname
    !
    ! -- allocate members from (grand)parent class
    call this%NumericalModelType%allocate_scalars(modelname)
    !
    ! -- allocate members that are part of model class
    call mem_allocate(this%inic, 'INIC', this%memoryPath)
    call mem_allocate(this%infmi, 'INFMI', this%memoryPath)
    call mem_allocate(this%inmvt, 'INMVT', this%memoryPath)
    call mem_allocate(this%inadv, 'INADV', this%memoryPath)
    call mem_allocate(this%inssm, 'INSSM', this%memoryPath)
    call mem_allocate(this%inoc, 'INOC ', this%memoryPath)
    call mem_allocate(this%inobs, 'INOBS', this%memoryPath)
    call mem_allocate(this%eqnsclfac, 'EQNSCLFAC', this%memoryPath)
    call mem_allocate(this%idv_scale, 'IDV_SCALE', this%memoryPath)

    this%inic = 0
    this%infmi = 0
    this%inmvt = 0
    this%inadv = 0
    this%inssm = 0
    this%inoc = 0
    this%inobs = 0
    this%eqnsclfac = DZERO
    this%idv_scale = 0
  end subroutine allocate_tsp_scalars

  !> @brief Define the labels corresponding to the flavor of
  !! transport model
  !!
  !! Set variable names according to type of transport model
  !<
  subroutine set_tsp_labels(this, tsptype, depvartype, depvarunit, &
                            depvarunitabbrev)
    class(TransportModelType) :: this
    character(len=*), intent(in), pointer :: tsptype !< type of model, default is GWT (alternative is GWE)
    character(len=*), intent(in) :: depvartype !< dependent variable type, default is "CONCENTRATION"
    character(len=*), intent(in) :: depvarunit !< units of dependent variable for writing to list file
    character(len=*), intent(in) :: depvarunitabbrev !< abbreviation of associated units
    !
    ! -- Set the model type
    this%tsptype = tsptype
    !
    ! -- Set the type of dependent variable being solved for
    this%depvartype = depvartype
    !
    ! -- Set the units associated with the dependent variable
    this%depvarunit = depvarunit
    !
    ! -- Set the units abbreviation
    this%depvarunitabbrev = depvarunitabbrev
  end subroutine set_tsp_labels

  !> @brief Deallocate memory
  !!
  !! Deallocate memory at conclusion of model run
  !<
  subroutine tsp_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(TransportModelType) :: this
    ! -- local
    !
    ! -- Scalars
    call mem_deallocate(this%inic)
    call mem_deallocate(this%infmi)
    call mem_deallocate(this%inadv)
    call mem_deallocate(this%inssm)
    call mem_deallocate(this%inmvt)
    call mem_deallocate(this%inoc)
    call mem_deallocate(this%inobs)
    call mem_deallocate(this%eqnsclfac)
  end subroutine tsp_da

  !> @brief Generalized transport model routine
  !!
  !! Check to make sure required input files have been specified
  !<
  subroutine ftype_check(this, indis, inmst)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error, count_errors, store_error_filename
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: indis
    integer(I4B), intent(in) :: inmst !< representative of both inmst and inest depending on model type
    ! -- local
    character(len=LINELENGTH) :: errmsg
    !
    ! -- Check for IC6, DIS(u), and MST. Stop if not present.
    if (this%inic == 0) then
      write (errmsg, '(a)') &
        'Initial conditions (IC6) package not specified.'
      call store_error(errmsg)
    end if
    if (indis == 0) then
      write (errmsg, '(a)') &
        'Discretization (DIS6 or DISU6) package not specified.'
      call store_error(errmsg)
    end if
    if (inmst == 0) then
      write (errmsg, '(a)') 'Mass storage and transfer (MST6) &
        &package not specified.'
      call store_error(errmsg)
    end if
    !
    if (count_errors() > 0) then
      write (errmsg, '(a)') 'Required package(s) not specified.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if
  end subroutine ftype_check

  !> @brief Write model name file options to list file
  !<
  subroutine log_namfile_options(this, found)
    ! -- modules
    use GwtNamInputModule, only: GwtNamParamFoundType
    ! -- dummy
    class(TransportModelType) :: this
    type(GwtNamParamFoundType), intent(in) :: found
    !
    write (this%iout, '(1x,a)') 'NAMEFILE OPTIONS:'
    !
    !
    if (found%print_input) then
      write (this%iout, '(4x,a)') 'STRESS PACKAGE INPUT WILL BE PRINTED '// &
        'FOR ALL MODEL STRESS PACKAGES'
    end if
    !
    if (found%print_flows) then
      write (this%iout, '(4x,a)') 'PACKAGE FLOWS WILL BE PRINTED '// &
        'FOR ALL MODEL PACKAGES'
    end if
    !
    if (found%save_flows) then
      write (this%iout, '(4x,a)') &
        'FLOWS WILL BE SAVED TO BUDGET FILE SPECIFIED IN OUTPUT CONTROL'
    end if

    if (found%idv_scale) then
      write (this%iout, '(2(3x,a,/),3x,a,/,9x,a,/)') &
        'X and RHS will be scaled to avoid very large positive or negative', &
        'dependent variable values in the model IMS package.', &
        'NOTE: Specified outer and inner DVCLOSE values in the model IMS &
        &package', 'will be relative closure criteria.'
    end if
    !
    write (this%iout, '(1x,a)') 'END NAMEFILE OPTIONS:'
  end subroutine log_namfile_options

  !> @brief Source package info and begin to process
  !<
  subroutine create_tsp_packages(this, indis)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, LENPACKAGENAME
    use CharacterStringModule, only: CharacterStringType
    use MemoryManagerModule, only: mem_setptr
    use MemoryHelperModule, only: create_mem_path
    use SimVariablesModule, only: idm_context
    use DisModule, only: dis_cr
    use DisvModule, only: disv_cr
    use DisuModule, only: disu_cr
    use TspIcModule, only: ic_cr
    use TspFmiModule, only: fmi_cr
    use TspAdvModule, only: adv_cr
    use TspSsmModule, only: ssm_cr
    use TspMvtModule, only: mvt_cr
    use TspOcModule, only: oc_cr
    use TspObsModule, only: tsp_obs_cr
    ! -- dummy
    class(TransportModelType) :: this
    integer(I4B), intent(inout) :: indis ! DIS enabled flag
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
    integer(I4B) :: n
    character(len=LENMEMPATH) :: mempathadv = ''
    character(len=LENMEMPATH) :: mempathfmi = ''
    character(len=LENMEMPATH) :: mempathic = ''
    character(len=LENMEMPATH) :: mempathmvt = ''
    character(len=LENMEMPATH) :: mempathoc = ''
    character(len=LENMEMPATH) :: mempathobs
    character(len=LENMEMPATH) :: mempathssm = ''
    !
    ! -- Initialize
    indis = 0
    !
    ! -- Set input memory paths, input/model and input/model/namfile
    model_mempath = create_mem_path(component=this%name, context=idm_context)
    !
    ! -- Set pointers to model path package info
    call mem_setptr(pkgtypes, 'PKGTYPES', model_mempath)
    call mem_setptr(pkgnames, 'PKGNAMES', model_mempath)
    call mem_setptr(mempaths, 'MEMPATHS', model_mempath)
    call mem_setptr(inunits, 'INUNITS', model_mempath)
    !
    mempathobs = ''
    do n = 1, size(pkgtypes)
      !
      ! -- Attributes for this input package
      pkgtype = pkgtypes(n)
      pkgname = pkgnames(n)
      mempath = mempaths(n)
      inunit => inunits(n)
      !
      ! -- Create dis package as it is a prerequisite for other packages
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
      case ('IC6')
        this%inic = 1
        mempathic = mempath
      case ('FMI6')
        this%infmi = 1
        mempathfmi = mempath
      case ('MVT6', 'MVE6')
        this%inmvt = 1
        mempathmvt = mempath
      case ('ADV6')
        this%inadv = 1
        mempathadv = mempath
      case ('SSM6')
        this%inssm = 1
        mempathssm = mempath
      case ('OC6')
        this%inoc = 1
        mempathoc = mempath
      case ('OBS6')
        mempathobs = mempath
      case default
      end select
    end do
    !
    ! -- Create packages that are tied directly to model
    call ic_cr(this%ic, this%name, mempathic, this%inic, this%iout, this%dis, &
               this%depvartype)
    call fmi_cr(this%fmi, this%name, mempathfmi, this%infmi, this%iout, &
                this%eqnsclfac, this%depvartype)
    call adv_cr(this%adv, this%name, mempathadv, this%inadv, this%iout, &
                this%fmi, this%eqnsclfac)
    call ssm_cr(this%ssm, this%name, mempathssm, this%inssm, this%iout, &
                this%fmi, this%eqnsclfac, this%depvartype)
    call mvt_cr(this%mvt, this%name, mempathmvt, this%inmvt, this%iout, &
                this%fmi, this%eqnsclfac, this%depvartype)
    call oc_cr(this%oc, this%name, mempathoc, this%inoc, this%iout)
    call tsp_obs_cr(this%obs, this%inobs, this%depvartype)
    ! -- obs inUnitObs points to inobs, so opening the OBS input sets inobs
    if (mempathobs /= '') &
      call this%obs%obs_set_input_mempath(mempathobs, this%iout)
  end subroutine create_tsp_packages

  !> @brief return 1 if option to normalize the x and rhs has been specified.
  !! Otherwise return 0.
  !<
  function tsp_get_idv_scale(this) result(idv_scale)
    class(TransportModelType) :: this
    ! -- local
    integer(I4B) :: idv_scale
    !
    ! -- Start by setting iasym to zero
    idv_scale = this%idv_scale
  end function tsp_get_idv_scale

  !> @brief The fc stage arguments of the transport model for a solution
  !! run from Rust, in rsstage: those of FMI, ADV, SSM, and the boundary
  !! packages, with no storage or dispersion package, which the GWT or
  !! GWE model sets.  With no matrix (for the flow, budget, and output
  !! stages) there are no matrix values, mover terms, or boundary package
  !! fc arguments.
  !<
  subroutine tsp_rs_stage_args(this, matrix_sln)
    class(TransportModelType), target :: this
    class(MatrixBaseType), pointer :: matrix_sln !< solution matrix
    real(DP), dimension(:), pointer, contiguous :: amat
    type(TspStageArgsType), pointer :: a
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    !
    a => this%rsstage
    a%nodes = this%dis%nodes
    a%nja = size(this%idxglo)
    a%namat = 0
    a%amat = c_null_ptr
    if (associated(matrix_sln)) then
      amat => matrix_sln%get_values()
      a%namat = size(amat)
      a%amat = c_loc(amat)
    end if
    a%iflowerr = this%fmi%iflowerr
    a%inmvt = this%inmvt
    a%insto = 0
    a%inadv = this%inadv
    a%indsp = 0
    a%inssm = this%inssm
    a%nbnd = this%bndlist%Count()
    a%x = c_loc(this%x)
    a%xold = c_loc(this%xold)
    a%rhs = c_loc(this%rhs)
    a%idxglo = c_loc(this%idxglo)
    a%isto = 0
    a%nsto = 0
    a%sto = c_null_ptr
    a%stopos = c_null_ptr
    a%stoval = c_null_ptr
    a%ndsp = 0
    a%dsp = c_null_ptr
    a%dsppos = c_null_ptr
    a%dspval = c_null_ptr
    a%xt3d = c_null_ptr
    a%grid = this%dis%rs_args()
    a%fmi = this%fmi%fmi_args()
    a%nadv = 0
    a%advpos = c_null_ptr
    a%advval = c_null_ptr
    if (this%inadv > 0) then
      a%adv = this%adv%adv_args()
      a%nadv = size(this%adv%addpos)
      a%advpos = c_loc(this%adv%addpos)
      a%advval = c_loc(this%adv%addval)
    end if
    call tsp_rs_ssm_args(this, a)
    a%nmvt = 0
    a%mvtscale = DZERO
    a%mvt = c_null_ptr
    if (this%inmvt > 0 .and. associated(matrix_sln)) then
      call this%mvt%mvt_fc_args(this%x, this%x, a%nmvt)
      a%mvtscale = this%mvt%eqnsclfac
      if (a%nmvt > 0) a%mvt = c_loc(this%mvt%rsterms)
    end if
    ! -- each boundary package's fc arguments, or the Fortran's
    if (allocated(this%rsbndfc)) then
      if (size(this%rsbndfc) /= a%nbnd) deallocate (this%rsbndfc)
    end if
    if (.not. allocated(this%rsbndfc)) allocate (this%rsbndfc(a%nbnd))
    if (allocated(this%rsaptfc)) then
      if (size(this%rsaptfc) /= a%nbnd) deallocate (this%rsaptfc)
    end if
    if (.not. allocated(this%rsaptfc)) allocate (this%rsaptfc(a%nbnd))
    do ip = 1, a%nbnd
      packobj => GetBndFromList(this%bndlist, ip)
      this%rsaptfc(ip)%active = 0
      if (.not. associated(matrix_sln)) cycle
      this%rsbndfc(ip) = packobj%bnd_fc_args()
      select type (packobj)
      class is (TspAptType)
        if (packobj%imatrows /= 0) then
          call packobj%apt_fc_args(this%rsaptfc(ip))
          this%rsaptfc(ip)%neq = size(this%rhs)
        end if
      end select
    end do
    call tsp_rs_cf_reset_args(this, a)
    a%bndfc = c_null_ptr
    a%apt = c_null_ptr
    if (a%nbnd > 0) then
      a%bndfc = c_loc(this%rsbndfc)
      a%apt = c_loc(this%rsaptfc)
    end if
  end subroutine tsp_rs_stage_args

  !> @brief Set the XT3D stage arguments of the dispersion package for a
  !! solution run from Rust, once XT3D has its arrays (xt3d_ar, at the
  !! first time step); false before, when the Fortran runs the XT3D terms
  !<
  function tsp_rs_xt3d_args(this, xt3d) result(lrust)
    ! -- dummy
    class(TransportModelType), target :: this
    type(Xt3dType), pointer, intent(in) :: xt3d !< XT3D of DSP or CND
    ! -- return
    logical :: lrust
    !
    lrust = associated(xt3d%k11)
    if (.not. lrust) return
    this%rsxt3d = xt3d%xt3d_stage_args()
    this%rsstage%xt3d = c_loc(this%rsxt3d)
  end function tsp_rs_xt3d_args

  !> @brief The cf arguments of each boundary package and the model reset
  !! of the stage arguments a: Rust zeroes each advanced transport
  !! package's mover inflows (apt_reset), unless a package has a mover,
  !! whose reset the Fortran runs
  !<
  subroutine tsp_rs_cf_reset_args(this, a)
    class(TransportModelType), target :: this
    type(TspStageArgsType), intent(inout) :: a
    class(BndType), pointer :: packobj
    integer(I4B) :: ip
    !
    if (allocated(this%rsbndcf)) then
      if (size(this%rsbndcf) /= a%nbnd) deallocate (this%rsbndcf)
    end if
    if (.not. allocated(this%rsbndcf)) allocate (this%rsbndcf(a%nbnd))
    if (allocated(this%rszero)) then
      if (size(this%rszero) /= a%nbnd) deallocate (this%rszero)
    end if
    if (.not. allocated(this%rszero)) allocate (this%rszero(a%nbnd))
    a%ireset = 1
    a%nzero = 0
    do ip = 1, a%nbnd
      packobj => GetBndFromList(this%bndlist, ip)
      this%rsbndcf(ip) = packobj%bnd_cf_args()
      select type (packobj)
      class is (TspAptType)
        a%nzero = a%nzero + 1
        this%rszero(a%nzero)%n = size(packobj%qmfrommvr)
        this%rszero(a%nzero)%x = c_null_ptr
        if (size(packobj%qmfrommvr) > 0) then
          this%rszero(a%nzero)%x = c_loc(packobj%qmfrommvr)
        end if
      class default
        if (packobj%imover == 1) a%ireset = 0
      end select
    end do
    a%bndcf = c_null_ptr
    a%zero = c_null_ptr
    if (a%nbnd > 0) then
      a%bndcf = c_loc(this%rsbndcf)
      a%zero = c_loc(this%rszero)
    end if
  end subroutine tsp_rs_cf_reset_args

  !> @brief The SSM arguments of the fc stage arguments a: each flow
  !! package's boundaries and the source of their concentrations
  !<
  subroutine tsp_rs_ssm_args(this, a)
    class(TransportModelType), target :: this
    type(TspStageArgsType), intent(inout) :: a
    type(SsmPackageArgsType), pointer :: e
    integer(I4B) :: ip, nflow
    !
    a%nflowpack = 0
    a%iconc = 0
    a%eqnsclfac = DZERO
    a%ibound = c_loc(this%ibound)
    a%ssm = c_null_ptr
    if (this%inssm == 0) return
    if (this%ssm%depvartype == 'CONCENTRATION') a%iconc = 1
    a%eqnsclfac = this%ssm%eqnsclfac
    nflow = this%fmi%nflowpack
    if (allocated(this%rsssm)) then
      if (size(this%rsssm) /= nflow) deallocate (this%rsssm)
    end if
    if (.not. allocated(this%rsssm)) allocate (this%rsssm(nflow))
    do ip = 1, nflow
      e => this%rsssm(ip)
      e%iatp = this%fmi%iatp(ip)
      e%nbound = this%fmi%gwfpackages(ip)%nbound
      e%isrctype = this%ssm%isrctype(ip)
      e%naux = 0
      e%iauxpos = 0
      e%readasarrays = 0
      e%maxbound = 0
      e%nodelist = c_null_ptr
      e%flow = c_null_ptr
      e%auxvar = c_null_ptr
      e%dblvec = c_null_ptr
      if (e%nbound > 0) then
        e%nodelist = c_loc(this%fmi%gwfpackages(ip)%nodelist)
        e%flow = c_loc(this%fmi%gwfpackages(ip)%flow)
      end if
      select case (e%isrctype)
      case (1, 2)
        e%naux = size(this%fmi%gwfpackages(ip)%auxvar, 1)
        e%iauxpos = this%ssm%iauxpak(ip)
        if (e%nbound > 0) e%auxvar = c_loc(this%fmi%gwfpackages(ip)%auxvar)
      case (3, 4)
        if (this%ssm%ssmivec(ip)%readasarrays) e%readasarrays = 1
        e%maxbound = this%ssm%ssmivec(ip)%maxbound
        e%dblvec = c_loc(this%ssm%ssmivec(ip)%dblvec)
      end select
    end do
    a%nflowpack = nflow
    if (nflow > 0) a%ssm = c_loc(this%rsssm)
  end subroutine tsp_rs_ssm_args

  !> @brief Run one fill-coefficients stage of the transport model for a
  !! solution run from Rust: FMI, MVT, ADV, SSM, or, for a boundary
  !! package, the package numbered ip (its cf stage with TSP_BND_CF)
  !<
  subroutine tsp_fc_stage(this, kiter, matrix_sln, code, ip)
    class(TransportModelType) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in) :: code
    integer(I4B), intent(in) :: ip
    class(BndType), pointer :: packobj
    !
    select case (code)
    case (TSP_FMI_FC)
      call this%fmi%fmi_fc(this%dis%nodes, this%xold, this%nja, matrix_sln, &
                           this%idxglo, this%rhs)
    case (TSP_MVT_FC)
      call this%mvt%mvt_fc(this%x, this%x)
    case (TSP_ADV_FC)
      call this%adv%adv_fc(this%dis%nodes, matrix_sln, this%idxglo, this%x, &
                           this%rhs)
    case (TSP_SSM_FC)
      call this%ssm%ssm_fc(matrix_sln, this%idxglo, this%rhs)
    case (TSP_BND_FC)
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_fc(this%rhs, this%ia, this%idxglo, matrix_sln)
    case (TSP_BND_CF)
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_cf()
    end select
  end subroutine tsp_fc_stage

end module TransportModelModule
