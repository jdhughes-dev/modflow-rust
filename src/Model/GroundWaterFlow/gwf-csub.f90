!> @brief This module contains the CSUB package methods
!!
!! This module contains the methods used to add the effects of elastic
!! skeletal storage, compaction, and subsidence on the groundwater flow
!! equation. The contribution of elastic skelatal, inelastic and elastic
!! interbed storage and water compressibility can be represented.
!!
!! This file holds the type, the interfaces, the create, allocate and read,
!! read and prepare, advance, and fill routines, and the shared helpers. The
!! other procedures are in submodules/gwf-csub-*.f90:
!!
!! - memory: allocation and deallocation
!! - input: options, dimensions, griddata, and packagedata
!! - stress: initial states and coarse-grained stresses
!! - coarse: coarse-grained storage
!! - nodelay: no-delay interbed storage
!! - delay: delay interbeds
!! - budget: convergence check, flows, and budget
!! - output: final processing and dependent variable output
!! - obs: observations
!!
!<
module GwfCsubModule
  use iso_c_binding, only: c_int, c_double, c_ptr, c_funptr, c_loc, &
                           c_funloc, c_null_ptr, c_null_funptr, c_f_pointer
  use KindModule, only: I4B, DP, LGP
  use ConstantsModule, only: DPREC, DZERO, DEM20, DEM15, DEM10, DEM8, DEM7, &
                             DEM6, DEM5, DEM4, DEM3, DP9, DHALF, DEM1, DONE, &
                             DTWO, DTHREE, DGRAVITY, DTEN, DHUNDRED, DNODATA, &
                             DHNOFLO, LENFTYPE, LENPACKAGENAME, LENMEMPATH, &
                             LINELENGTH, LENBOUNDNAME, NAMEDBOUNDFLAG, &
                             LENBUDTXT, LENAUXNAME, LENPAKLOC, LENLISTLABEL, &
                             TABLEFT, TABCENTER, TABRIGHT, &
                             TABSTRING, TABUCSTRING, TABINTEGER, TABREAL
  use MemoryHelperModule, only: create_mem_path
  use MathUtilModule, only: is_close
  use MessageModule, only: write_message
  use NumericalPackageModule, only: NumericalPackageType
  use ObserveModule, only: ObserveType
  use ObsModule, only: ObsType, obs_cr
  use GeomUtilModule, only: get_node
  use InputOutputModule, only: extract_idnum_or_bndname
  use BaseDisModule, only: DisBaseType, GridArgsType
  use SimModule, only: count_errors, store_error, store_warning, &
                       store_error_filename
  use SimVariablesModule, only: errmsg, warnmsg
  use SortModule, only: selectn
  !
  use TableModule, only: TableType, table_cr
  use BudgetModule, only: BudgetType
  !
  use MatrixBaseModule
  !
  implicit none
  !
  private
  public :: csub_cr
  public :: GwfCsubType
  !
  ! -- local parameter
  real(DP), parameter :: dlog10es = 0.4342942_DP !< derivative of the log of effective stress

  !> @brief Interbed storage state
  !<
  enum, bind(C)
    enumerator :: STORAGE_UNSET = -1 !< no state recorded
    enumerator :: STORAGE_ELASTIC = 0 !< effective stress not above preconsolidation stress
    enumerator :: STORAGE_INELASTIC = 1 !< effective stress above preconsolidation stress
  end enum

  !> @brief Interbed type
  !<
  enum, bind(C)
    enumerator :: INTERBED_ELASTIC_INELASTIC = 0 !< elastic and inelastic storage
    enumerator :: INTERBED_ELASTIC = 1 !< elastic storage only
  end enum

  !> @brief Interbed storage input
  !<
  enum, bind(C)
    enumerator :: STORAGE_INPUT_COMPRESSION_INDEX = 0 !< compression indices
    enumerator :: STORAGE_INPUT_SPECIFIC_STORAGE = 1 !< specific storage coefficients
  end enum
  !
  !> @brief Scalars and arrays of a GwfCsubType passed to Rust
  type, bind(C) :: CsubArgsType
    integer(c_int) :: nodes, ninterbeds, ndelaycells, ndelaybeds, nbound, &
                      ndim, inewton, ieslag, iupdatematprop, iupdatestress, &
                      istoragec, lhead_based, ispecified_pcs, &
                      ispecified_dbh, ipch, istrict_stress
    real(c_double) :: satomega, pcsomega, brg, delt
    type(c_ptr) :: ctx = c_null_ptr
    type(c_funptr) :: error = c_null_funptr
    type(c_ptr) :: ibound = c_null_ptr, stoiconv = c_null_ptr, &
                   sgm = c_null_ptr, sgs = c_null_ptr, &
                   cg_ske_cr = c_null_ptr, cg_gs = c_null_ptr, &
                   cg_es = c_null_ptr, cg_es0 = c_null_ptr, &
                   cg_comp = c_null_ptr, cg_tcomp = c_null_ptr, &
                   cg_ske = c_null_ptr, cg_sk = c_null_ptr, &
                   cg_thickini = c_null_ptr, cg_thetaini = c_null_ptr, &
                   cg_thick = c_null_ptr, cg_thick0 = c_null_ptr, &
                   cg_theta = c_null_ptr, cg_theta0 = c_null_ptr
    type(c_ptr) :: nodelist = c_null_ptr, idelay = c_null_ptr, &
                   ielastic = c_null_ptr, iconvert = c_null_ptr, &
                   iconvert_nr = c_null_ptr, &
                   ci = c_null_ptr, rci = c_null_ptr, pcs = c_null_ptr, &
                   rnb = c_null_ptr, kv = c_null_ptr, comp = c_null_ptr, &
                   tcomp = c_null_ptr, ske = c_null_ptr, sk = c_null_ptr, &
                   thickini = c_null_ptr, thetaini = c_null_ptr, &
                   thick = c_null_ptr, thick0 = c_null_ptr, &
                   theta = c_null_ptr, theta0 = c_null_ptr
    type(c_ptr) :: idb_nconv_count = c_null_ptr, idbconvert = c_null_ptr, &
                   dbdhmax = c_null_ptr, dbz = c_null_ptr, &
                   dbrelz = c_null_ptr, dbh = c_null_ptr, dbh0 = c_null_ptr, &
                   dbgeo = c_null_ptr, dbes = c_null_ptr, dbes0 = c_null_ptr, &
                   dbpcs = c_null_ptr, dbdzini = c_null_ptr, &
                   dbthetaini = c_null_ptr, dbdz = c_null_ptr, &
                   dbdz0 = c_null_ptr, dbtheta = c_null_ptr, &
                   dbtheta0 = c_null_ptr, dbcomp = c_null_ptr, &
                   dbtcomp = c_null_ptr, dbal = c_null_ptr, dbad = c_null_ptr, &
                   dbau = c_null_ptr, dbrhs = c_null_ptr, dbdh = c_null_ptr, &
                   dbaw = c_null_ptr
    type(c_ptr) :: nodelistsig0 = c_null_ptr, sig0 = c_null_ptr
  end type CsubArgsType

  !> @brief Budget arrays of a GwfCsubType passed to Rust
  type, bind(C) :: CsubBudgetArgsType
    type(c_ptr) :: cg_stor = c_null_ptr, cell_wcstor = c_null_ptr, &
                   cell_thick = c_null_ptr, storagee = c_null_ptr, &
                   storagei = c_null_ptr, tcompe = c_null_ptr, &
                   tcompi = c_null_ptr, dbflowtop = c_null_ptr, &
                   dbflowbot = c_null_ptr
  end type CsubBudgetArgsType

  ! CSUB type
  type, extends(NumericalPackageType) :: GwfCsubType
    ! -- characters scalars
    character(len=LENLISTLABEL), pointer :: listlabel => null() !< title of table written for RP
    character(len=LENMEMPATH), pointer :: stoMemPath => null() !< memory path of storage package
    ! -- character arrays
    character(len=LENBOUNDNAME), dimension(:), &
      pointer, contiguous :: boundname => null() !< vector of boundnames
    character(len=LENAUXNAME), dimension(:), &
      pointer, contiguous :: auxname => null() !< vector of auxname
    ! -- logical scalars
    logical(LGP), pointer :: lhead_based => null() !< logical variable indicating if head-based solution
    ! -- integer scalars
    integer(I4B), pointer :: istounit => null() !< unit number of storage package
    integer(I4B), pointer :: istrict_stress => null() !< 1 terminates on negative effective stress, 0 regularizes (default)
    integer(I4B), pointer :: nreg_ts => null() !< count of time steps with effective-stress regularization
    integer(I4B), pointer :: istrainib => null() !< unit number of interbed strain output
    integer(I4B), pointer :: istrainsk => null() !< unit number of coarse-grained strain output
    integer(I4B), pointer :: ioutcomp => null() !< unit number for cell-by-cell compaction output
    integer(I4B), pointer :: ioutcompi => null() !< unit number for cell-by-cell inelastic compaction output
    integer(I4B), pointer :: ioutcompe => null() !< unit number for cell-by-cell elastic compaction output
    integer(I4B), pointer :: ioutcompib => null() !< unit number for cell-by-cell interbed compaction output
    integer(I4B), pointer :: ioutcomps => null() !< unit number for cell-by-cell coarse-grained compaction output
    integer(I4B), pointer :: ioutzdisp => null() !< unit number for z-displacement output
    integer(I4B), pointer :: ipakcsv => null() !< unit number for csv output
    integer(I4B), pointer :: iupdatematprop => null() !< flag indicating if material properties will be updated
    integer(I4B), pointer :: istoragec => null() !< interbed storage input (STORAGE_INPUT_*)
    integer(I4B), pointer :: icellf => null() !< flag indicating cell fractions will be specified
    integer(I4B), pointer :: ispecified_pcs => null() !< flag indicating preconsolidation state is specified (not relative)
    integer(I4B), pointer :: ispecified_dbh => null() !< flag indicating delay bed head is specified (not relative)
    integer(I4B), pointer :: inamedbound => null() !< flag to read boundnames
    integer(I4B), pointer :: iconvchk => null() !< flag indicating if a final convergence check will be made
    integer(I4B), pointer :: naux => null() !< number of auxiliary variables
    integer(I4B), pointer :: ninterbeds => null() !< number of interbeds
    integer(I4B), pointer :: maxsig0 => null() !< maximum number of cells with specified sig0 values
    integer(I4B), pointer :: nbound => null() !< number of boundaries for current stress period
    integer(I4B), pointer :: iscloc => null() !< bound column to scale with SFAC
    integer(I4B), pointer :: iauxmultcol => null() !< column to use as multiplier for column iscloc
    integer(I4B), pointer :: ndelaycells => null() !< number of cells in delay interbeds
    integer(I4B), pointer :: ndelaybeds => null() !< number of delay interbeds
    integer(I4B), pointer :: initialized => null() !< flag indicating if the initial stresses have been initialized
    integer(I4B), pointer :: ieslag => null() !< flag indicating if the effective stress is lagged
    integer(I4B), pointer :: ipch => null() !< flag indicating if initial precosolidation value is a head
    integer(I4B), pointer :: iupdatestress => null() !< flag indicating if the geostatic stress is active
    ! -- real scalars
    real(DP), pointer :: epsilon => null() !< epsilon for stress smoothing
    real(DP), pointer :: cc_crit => null() !< convergence criteria for csub-gwf convergence check
    real(DP), pointer :: gammaw => null() !< product of fluid density, and gravity
    real(DP), pointer :: beta => null() !< water compressibility
    real(DP), pointer :: brg => null() !< product of gammaw and water compressibility
    real(DP), pointer :: satomega => null() !< newton-raphson saturation omega
    real(DP), pointer :: pcsomega => null() !< elastic<->inelastic switch smoothing window (fraction of pcs; 0 = hard switch)
    ! -- integer pointer to storage package variables
    integer(I4B), pointer :: gwfiss => NULL() !< pointer to model iss flag
    integer(I4B), pointer :: gwfiss0 => NULL() !< iss flag for last stress period
    ! -- integer arrays
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to model ibound
    integer(I4B), dimension(:), pointer, contiguous :: stoiconv => null() !< pointer to iconvert in storage
    ! -- real arrays
    real(DP), dimension(:), pointer, contiguous :: stoss => null() !< pointer to ss in storage
    real(DP), dimension(:), pointer, contiguous :: buff => null() !< buff array
    real(DP), dimension(:), pointer, contiguous :: buffusr => null() !< buffusr array
    integer, dimension(:), pointer, contiguous :: nodelist => null() !< reduced node that the interbed is attached to
    integer, dimension(:), pointer, contiguous :: unodelist => null() !< user node that the interbed is attached to
    !
    ! -- coarse-grained storage variables
    real(DP), dimension(:), pointer, contiguous :: sgm => null() !< specific gravity moist sediments
    real(DP), dimension(:), pointer, contiguous :: sgs => null() !< specific gravity saturated sediments
    real(DP), dimension(:), pointer, contiguous :: cg_ske_cr => null() !< coarse-grained specified storage
    real(DP), dimension(:), pointer, contiguous :: cg_gs => null() !< geostatic stress for a cell
    real(DP), dimension(:), pointer, contiguous :: cg_es => null() !< coarse-grained (aquifer) effective stress
    real(DP), dimension(:), pointer, contiguous :: cg_es0 => null() !< coarse-grained (aquifer) effective stress for the previous time step
    real(DP), dimension(:), pointer, contiguous :: cg_pcs => null() !< coarse-grained (aquifer) preconsolidation stress
    real(DP), dimension(:), pointer, contiguous :: cg_comp => null() !< coarse-grained (aquifer) incremental compaction
    real(DP), dimension(:), pointer, contiguous :: cg_tcomp => null() !< coarse-grained (aquifer) total compaction
    real(DP), dimension(:), pointer, contiguous :: cg_tcomp0 => null() !< coarse-grained (aquifer) total compaction at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: cg_stor => null() !< coarse-grained (aquifer) storage
    real(DP), dimension(:), pointer, contiguous :: cg_ske => null() !< coarse-grained (aquifer) elastic storage coefficient
    real(DP), dimension(:), pointer, contiguous :: cg_sk => null() !< coarse-grained (aquifer) first storage coefficient
    real(DP), dimension(:), pointer, contiguous :: cg_thickini => null() !< initial coarse-grained (aquifer) thickness
    real(DP), dimension(:), pointer, contiguous :: cg_thetaini => null() !< initial coarse-grained (aquifer) porosity
    real(DP), dimension(:), pointer, contiguous :: cg_thick => null() !< current coarse-grained (aquifer) thickness
    real(DP), dimension(:), pointer, contiguous :: cg_thick0 => null() !< previous coarse-grained (aquifer) thickness
    real(DP), dimension(:), pointer, contiguous :: cg_theta => null() !< current coarse-grained (aquifer) porosity
    real(DP), dimension(:), pointer, contiguous :: cg_theta0 => null() !< previous coarse-grained (aquifer) porosity
    !
    ! -- cell storage variables
    real(DP), dimension(:), pointer, contiguous :: cell_wcstor => null() !< cell water compressibility storage
    real(DP), dimension(:), pointer, contiguous :: cell_thick => null() !< cell compressible material thickness
    !
    ! -- interbed variables
    integer(I4B), dimension(:), pointer, contiguous :: idelay => null() !< delay interbed flag - 0 = nodelay, > 0 = delay
    integer(I4B), dimension(:), pointer, contiguous :: ielastic => null() !< interbed type (INTERBED_*)
    integer(I4B), dimension(:), pointer, contiguous :: iconvert => null() !< no-delay interbed storage state (STORAGE_*)
    integer(I4B), dimension(:), pointer, contiguous :: iconvert_nr => null() !< iconvert at the last Newton-Raphson term (STORAGE_*)
    real(DP), dimension(:), pointer, contiguous :: ci => null() !< compression index
    real(DP), dimension(:), pointer, contiguous :: rci => null() !< recompression index
    real(DP), dimension(:), pointer, contiguous :: pcs => null() !< preconsolidation stress
    real(DP), dimension(:), pointer, contiguous :: rnb => null() !< interbed system material factor
    real(DP), dimension(:), pointer, contiguous :: kv => null() !< vertical hydraulic conductivity of interbed
    real(DP), dimension(:), pointer, contiguous :: h0 => null() !< initial head in interbed
    real(DP), dimension(:), pointer, contiguous :: comp => null() !< interbed incremental compaction
    real(DP), dimension(:), pointer, contiguous :: tcomp => null() !< total interbed compaction
    real(DP), dimension(:), pointer, contiguous :: tcompi => null() !< total inelastic interbed compaction
    real(DP), dimension(:), pointer, contiguous :: tcompe => null() !< total elastic interbed compaction
    real(DP), dimension(:), pointer, contiguous :: tcomp0 => null() !< total interbed compaction at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: tcompi0 => null() !< total inelastic interbed compaction at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: tcompe0 => null() !< total elastic interbed compaction at the start of the time step
    real(DP), dimension(:), pointer, contiguous :: storagee => null() !< elastic storage
    real(DP), dimension(:), pointer, contiguous :: storagei => null() !< inelastic storage
    real(DP), dimension(:), pointer, contiguous :: ske => null() !< elastic storage coefficient
    real(DP), dimension(:), pointer, contiguous :: sk => null() !< first storage coefficient
    real(DP), dimension(:), pointer, contiguous :: thickini => null() !< initial interbed thickness
    real(DP), dimension(:), pointer, contiguous :: thetaini => null() !< initial interbed theta
    real(DP), dimension(:), pointer, contiguous :: thick => null() !< current interbed thickness
    real(DP), dimension(:), pointer, contiguous :: thick0 => null() !< previous interbed thickness
    real(DP), dimension(:), pointer, contiguous :: theta => null() !< current interbed porosity
    real(DP), dimension(:), pointer, contiguous :: theta0 => null() !< previous interbed porosity
    real(DP), dimension(:, :), pointer, contiguous :: auxvar => null() !< auxiliary variable array
    !
    ! -- delay interbed
    integer(I4B), dimension(:), pointer, contiguous :: idb_nconv_count => null() !< non-convertible count of interbeds with heads below delay cell top
    integer(I4B), dimension(:, :), pointer, contiguous :: idbconvert => null() !< delay cell storage state (STORAGE_*)
    real(DP), dimension(:), pointer, contiguous :: dbdhmax => null() !< delay bed maximum head change
    real(DP), dimension(:, :), pointer, contiguous :: dbz => null() !< delay bed cell z
    real(DP), dimension(:, :), pointer, contiguous :: dbrelz => null() !< delay bed cell z relative to znode
    real(DP), dimension(:, :), pointer, contiguous :: dbh => null() !< delay bed cell h
    real(DP), dimension(:, :), pointer, contiguous :: dbh0 => null() !< delay bed cell previous h
    real(DP), dimension(:, :), pointer, contiguous :: dbgeo => null() !< delay bed cell geostatic stress
    real(DP), dimension(:, :), pointer, contiguous :: dbes => null() !< delay bed cell effective stress
    real(DP), dimension(:, :), pointer, contiguous :: dbes0 => null() !< delay bed cell previous effective stress
    real(DP), dimension(:, :), pointer, contiguous :: dbpcs => null() !< delay bed cell preconsolidation stress
    real(DP), dimension(:), pointer, contiguous :: dbflowtop => null() !< delay bed flow through interbed top
    real(DP), dimension(:), pointer, contiguous :: dbflowbot => null() !< delay bed flow through interbed bottom
    real(DP), dimension(:, :), pointer, contiguous :: dbdzini => null() !< initial delay bed cell thickness
    real(DP), dimension(:, :), pointer, contiguous :: dbthetaini => null() !< initial delay bed cell porosity
    real(DP), dimension(:, :), pointer, contiguous :: dbdz => null() !< delay bed dz
    real(DP), dimension(:, :), pointer, contiguous :: dbdz0 => null() !< delay bed previous dz
    real(DP), dimension(:, :), pointer, contiguous :: dbtheta => null() !< delay bed cell porosity
    real(DP), dimension(:, :), pointer, contiguous :: dbtheta0 => null() !< delay bed cell previous porosity
    real(DP), dimension(:, :), pointer, contiguous :: dbcomp => null() !< delay bed incremental compaction
    real(DP), dimension(:, :), pointer, contiguous :: dbtcomp => null() !< delay bed total interbed compaction
    real(DP), dimension(:, :), pointer, contiguous :: dbtcomp0 => null() !< delay bed total interbed compaction at the start of the time step
    !
    ! -- delay interbed solution arrays
    real(DP), dimension(:), pointer, contiguous :: dbal => null() !< delay bed lower diagonal
    real(DP), dimension(:), pointer, contiguous :: dbad => null() !< delay bed diagonal
    real(DP), dimension(:), pointer, contiguous :: dbau => null() !< delay bed upper diagonal
    real(DP), dimension(:), pointer, contiguous :: dbrhs => null() !< delay bed right hand side
    real(DP), dimension(:), pointer, contiguous :: dbdh => null() !< delay bed dh
    real(DP), dimension(:), pointer, contiguous :: dbaw => null() !< delay bed work vector
    !
    ! -- period data
    integer(I4B), dimension(:), pointer, contiguous :: nodelistsig0 => null() !< vector of reduced node numbers
    real(DP), dimension(:), pointer, contiguous :: sig0 => null() !< array of package specific boundary numbers
    !
    ! -- observation data
    integer(I4B), pointer :: inobspkg => null() !< unit number for obs package
    type(ObsType), pointer :: obs => null() !< observation package
    !
    ! -- table objects
    type(TableType), pointer :: inputtab => null() !< table for input variables
    type(TableType), pointer :: outputtab => null() !< table for output variables
    type(TableType), pointer :: pakcsvtab => null() !< table for csv output
    ! -- Rust error context
    type(c_ptr) :: rsctx = c_null_ptr !< package reference passed to Rust

  contains
    !> @brief Define the list label for the package
    !!
    !!  Method defined the list label for the CSUB package. The list label is
    !!  the heading that is written to iout when PRINT_INPUT option is used.
    !!
    !<
    procedure :: define_listlabel
    !> @brief Source options for package
    !!
    !!  Source options for CSUB package.
    !!
    !<
    procedure :: source_options
    !> @brief log options for package
    !!
    !!  log options block for CSUB package.
    !!
    !<
    procedure :: log_options
    procedure :: csub_ar
    !> @brief Deallocate package memory
    !!
    !!  Deallocate CSUB package scalars and arrays.
    !!
    !<
    procedure :: csub_da
    procedure :: csub_rp
    procedure :: csub_ad
    procedure, private :: csub_restore_state
    procedure :: csub_fc
    procedure :: csub_fn
    !> @brief Final convergence check
    !!
    !! Final convergence check for the CSUB package. The final convergence
    !! check is only required when the simulation includes delay interbeds.
    !! The final convergence check compares the sum of water contributed
    !! by storage and water compressibility in the delay bed to the fluid
    !! exchange between the delay interbed and the gwf cell.
    !<
    procedure :: csub_cc
    !> @brief Calculate flows for package
    !!
    !!  Flow calculation for the CSUB package components. Components include
    !!  coarse-grained storage, delay and no-delay interbeds, and water
    !!  compressibility.
    !!
    !<
    procedure :: csub_cq
    !> @brief Model budget calculation for package
    !!
    !!  Budget calculation for the CSUB package components. Components include
    !!  coarse-grained storage, delay and no-delay interbeds, and water
    !!  compressibility.
    !<
    procedure :: csub_bd
    !> @brief Save model flows for package
  !!
  !!  Save cell-by-cell budget terms for the CSUB package.
  !!
    !<
    procedure :: csub_save_model_flows
    !> @brief Save and print dependent values for package
  !!
  !!  Method saves cell-by-cell compaction and z-displacement terms. The method
  !!  also calls the method to process observation output.
  !!
    !<
    procedure :: csub_ot_dv
    !> @brief Final processing for package
    !!
    !!  Final processing for the  CSUB package. This method generates the final
    !!  strain tables that are output so that the user can evaluate if calculated
    !!  strain rates in coarse-grained sediments and interbeds exceed 1 percent.
    !!
    !<
    procedure :: csub_fp
    !> @brief Source dimensions for package
    !!
    !!  Read the number of interbeds and maximum number of cells with a specified
    !!  overlying geostatic stress.
    !!
    !<
    procedure :: source_dimensions => csub_source_dimensions
    !> @brief Allocate scalars
    !!
    !! Allocate and initialize scalars for the CSUB package. The base model
    !! allocate scalars method is also called.
    !!
    !<
    procedure, private :: csub_allocate_scalars
    !> @brief Allocate package arrays
    !!
    !!  Allocate and initialize CSUB package arrays.
    !!
    !<
    procedure, private :: csub_allocate_arrays
    !> @brief Source griddata for package
    !<
    procedure, private :: csub_source_griddata
    !> @brief source packagedata for package
    !!
    !!  Read delay and no-delay interbed input data for the CSUB package. Method
    !!  also validates interbed input data.
    !!
    !<
    procedure, private :: csub_source_packagedata
    !> @brief Print packagedata
    !<
    procedure, private :: csub_print_packagedata
    procedure, private :: csub_calc_sat
    procedure, private :: csub_args
    procedure, private :: csub_budget_args
    procedure, private :: csub_calc_interbed_thickness
    !> @brief Calculate the flow from delay interbed top or bottom
    !!
    !! Function to calculate the flow from across the top or bottom of
    !! a delay interbed.
    !!
    !! @return  q  flow across the top or bottom of a delay interbed
    !<
    procedure, private :: csub_calc_delay_flow
    !
    ! -- stress methods
    !> @brief Calculate the stress for model cells
    !!
    !!  Method calculates the geostatic stress, pressure head, and effective
    !!  stress at the bottom of each cell. The method also applies the overlying
    !!  geostatic stress (sig0) not represented in the model.
    !!
    !<
    procedure, private :: csub_cg_calc_stress
    !> @brief Check effective stress values
    !!
    !!  Method checks calculated effective stress values to ensure that
    !!  effective stress values are positive. An error condition and message
    !!  are issued if calculated effective stress values are less than a small
    !!  positive value (DEM6).
    !!
    !<
    procedure, private :: csub_cg_chk_stress
    !
    ! -- initial states
    !> @brief Set initial states for the package
    !!
    !!  Method sets the initial states for coarse-grained materials and fine-
    !!  grained sediments in the interbeds.
    !!
    !<
    procedure, private :: csub_set_initial_state
    !
    ! -- coarse-grained coarse-grained methods
    !> @brief Update coarse-grained material properties
    !!
    !!  Method updates coarse-grained material properties in a cell.
    !!
    !<
    procedure, private :: csub_cg_update
    !> @brief Calculate coarse-grained compaction in a cell
    !!
    !!  Method calculates coarse-grained compaction in a cell.
    !<
    procedure, private :: csub_cg_calc_comp
    !> @brief Formulate the coefficients for coarse-grained materials
    !!
    !!  Method formulates the coefficient matrix and right-hand side terms
    !!  for coarse grained materials in a cell.
    !<
    procedure, private :: csub_cg_fc
    !> @brief Formulate coarse-grained Newton-Raphson terms
    !!
    !!  Method formulates the coefficient matrix and right-hand side terms
    !!  for coarse grained materials in a cell when using the Newton-Raphson
    !!  formulation.
    !<
    procedure, private :: csub_cg_fn
    !> @brief Formulate coarse-grained water compressibility coefficients
    !!
    !!  Method formulates the standard formulation coefficient matrix and
    !!  right-hand side terms for water compressibility in coarse-grained
    !!  sediments.
    !<
    procedure, private :: csub_cg_wcomp_fc
    !> @brief Formulate coarse-grained water compressibility coefficients
    !!
    !!  Method formulates the Newton-Raphson formulation coefficient matrix and
    !!  right-hand side terms for water compressibility in coarse-grained
    !!  sediments.
    !<
    procedure, private :: csub_cg_wcomp_fn
    !
    ! -- interbed methods
    !> @brief Formulate the coefficients for a interbed
    !!
    !!  Method formulates the coefficient matrix and right-hand side terms
    !!  for a interbed in a cell.
    !<
    procedure, private :: csub_interbed_fc
    !> @brief Formulate the coefficients for a interbed
    !!
    !!  Method formulates the Newton-Raphson formulation coefficient matrix and
    !!  right-hand side terms for a interbed in a cell.
    !<
    procedure, private :: csub_interbed_fn
    !
    ! -- no-delay interbed methods
    !> @brief Update no-delay material properties
    !!
    !!  Method updates no-delay material properties based on the current
    !!  compaction value.
    !!
    !<
    procedure, private :: csub_nodelay_update
    !> @brief Formulate no-delay interbed water compressibility coefficients
    !!
    !!  Method formulates the standard formulation coefficient matrix and
    !!  right-hand side terms for water compressibility in no-delay
    !!  interbeds.
    !<
    procedure, private :: csub_nodelay_wcomp_fc
    !> @brief Formulate no-delay interbed water compressibility coefficients
    !!
    !!  Method formulates the Newton-Raphson formulation coefficient matrix and
    !!  right-hand side terms for water compressibility in no-delay
    !!  interbeds.
    !<
    procedure, private :: csub_nodelay_wcomp_fn
    !> @brief Calculate no-delay interbed compaction
    !!
    !!  Method calculates the compaction for a no-delay interbed. The method
    !!  also calculates the storage coefficients for the no-delay interbed.
    !<
    procedure, private :: csub_nodelay_calc_comp
    !> @brief Calculate delay interbed znode and z relative to interbed center
    !!
    !! Method to calculate the initial center of each delay interbed cell,
    !! assuming the delay bed head is equal to the top of the delay interbed.
    !! The method also calculates the distance of the center of each delay
    !! bed cell from the center of the delay interbed (z_offset) that is used
    !! to calculate average skeletal specific storage values for a delay interbed
    !! centered on the center of the saturated thickness for a cell.
    !!
    !<
    procedure, private :: csub_delay_init_zcell
    !> @brief Calculate delay interbed compaction
    !!
    !! Method to calculate the compaction in a delay interbed.
    !<
    procedure, private :: csub_delay_calc_comp
    !> @brief Update delay interbed material properties
    !!
    !! Method to update the thickness and porosity of each delay interbed cell.
    !!
    !<
    procedure, private :: csub_delay_update
    !> @brief Calculate delay interbed storage change
    !!
    !! Method to calculate the storage change in a delay interbed.
    !<
    procedure, private :: csub_delay_calc_dstor
    !> @brief Calculate delay interbed water compressibility
    !!
    !! Method to calculate the change in water compressibility in a delay
    !! interbed.
    !<
    procedure, private :: csub_delay_calc_wcomp
    !> @brief Calculate delay interbed contribution to the cell
    !!
    !! Method to calculate the coefficients to calculate the delay interbed
    !! contribution to a cell. The product of hcof* h - rhs equals the
    !! delay contribution to the cell
    !<
    procedure, private :: csub_delay_fc
    !> @brief Check delay interbed head
    !!
    !! Method to determine if the delay interbed head in any delay cell
    !! in a non-convertible gwf cell is less than the top of each delay
    !! interbed cell.
    !!
    !<
    procedure, private :: csub_delay_head_check

    ! methods for tables
    !> @brief Initialize optional tables
    !!
    !! Subroutine to initialize optional tables. Tables include:
    !!   o delay interbeds convergence tables
    !!
    !<
    procedure, private :: csub_initialize_tables
    !
    ! -- methods for observations
    !> @brief Determine if observations are supported.
    !!
    !! Function to determine if observations are supported by the CSUB package.
    !! Observations are supported by the CSUB package.
    !!
    !<
    procedure, public :: csub_obs_supported
    !> @brief Define the observation types available in the package
    !!
    !! Method to define the observation types available in the CSUB package.
    !!
    !<
    procedure, public :: csub_df_obs
    !> @brief Read and prepare the observations
    !!
    !! Method to read and prepare the observations for the CSUB package.
    !!
    !<
    procedure, private :: csub_rp_obs
    !> @brief Set the observations for this time step
    !!
    !! Method to set the CSUB package observations for this time step.
    !!
    !<
    procedure, public :: csub_bd_obs
  end type GwfCsubType

  !> @brief Reference to a package, the context of Rust error reports
  type :: CsubRefType
    class(GwfCsubType), pointer :: p => null()
  end type CsubRefType

  interface
    subroutine csub_rs_cg_calc_stress(a, g, hnew) &
      bind(C, name='csub_rs_cg_calc_stress')
      import :: CsubArgsType, GridArgsType, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      real(c_double), dimension(*), intent(in) :: hnew
    end subroutine csub_rs_cg_calc_stress
    subroutine csub_rs_set_initial_state(a, g, hnew) &
      bind(C, name='csub_rs_set_initial_state')
      import :: CsubArgsType, GridArgsType, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      real(c_double), dimension(*), intent(in) :: hnew
    end subroutine csub_rs_set_initial_state
    subroutine csub_rs_calc_sat(a, g, node, hcell, hcellold, snnew, snold) &
      bind(C, name='csub_rs_calc_sat')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: node
      real(c_double), value :: hcell, hcellold
      real(c_double), intent(out) :: snnew, snold
    end subroutine csub_rs_calc_sat
    subroutine csub_rs_cg_fc(a, g, node, tled, area, hcell, hcellold, hcof, &
                             rhs) bind(C, name='csub_rs_cg_fc')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: node
      real(c_double), value :: tled, area, hcell, hcellold
      real(c_double), intent(out) :: hcof, rhs
    end subroutine csub_rs_cg_fc
    subroutine csub_rs_cg_fn(a, g, node, tled, area, hcell, hcof, rhs) &
      bind(C, name='csub_rs_cg_fn')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: node
      real(c_double), value :: tled, area, hcell
      real(c_double), intent(out) :: hcof, rhs
    end subroutine csub_rs_cg_fn
    function csub_rs_cg_calc_comp(a, g, node, hcell, hcellold) result(comp) &
      bind(C, name='csub_rs_cg_calc_comp')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: node
      real(c_double), value :: hcell, hcellold
      real(c_double) :: comp
    end function csub_rs_cg_calc_comp
    subroutine csub_rs_cg_update(a, g, node) bind(C, name='csub_rs_cg_update')
      import :: CsubArgsType, GridArgsType, c_int
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: node
    end subroutine csub_rs_cg_update
    subroutine csub_rs_wcomp(a, g, what, ib, node, tled, area, hcell, &
                             hcellold, hcof, rhs) bind(C, name='csub_rs_wcomp')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: what, ib, node
      real(c_double), value :: tled, area, hcell, hcellold
      real(c_double), intent(out) :: hcof, rhs
    end subroutine csub_rs_wcomp
    subroutine csub_rs_interbed(a, g, newton, ib, node, area, hcell, &
                                hcellold, hcof, rhs) &
      bind(C, name='csub_rs_interbed')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: newton, ib, node
      real(c_double), value :: area, hcell, hcellold
      real(c_double), intent(out) :: hcof, rhs
    end subroutine csub_rs_interbed
    subroutine csub_rs_nodelay_calc_comp(a, g, ib, hcell, hcellold, comp, &
                                         rho1, rho2) &
      bind(C, name='csub_rs_nodelay_calc_comp')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib
      real(c_double), value :: hcell, hcellold
      real(c_double), intent(out) :: comp, rho1, rho2
    end subroutine csub_rs_nodelay_calc_comp
    subroutine csub_rs_interbed_update(a, g, ib) &
      bind(C, name='csub_rs_interbed_update')
      import :: CsubArgsType, GridArgsType, c_int
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib
    end subroutine csub_rs_interbed_update
    subroutine csub_rs_delay(a, g, what, ib) bind(C, name='csub_rs_delay')
      import :: CsubArgsType, GridArgsType, c_int
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: what, ib
    end subroutine csub_rs_delay
    function csub_rs_calc_delay_flow(a, g, ib, n, hcell) result(q) &
      bind(C, name='csub_rs_calc_delay_flow')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib, n
      real(c_double), value :: hcell
      real(c_double) :: q
    end function csub_rs_calc_delay_flow
    subroutine csub_rs_delay_calc_comp(a, g, ib, hcell, hcellold, comp, &
                                       compi, compe) &
      bind(C, name='csub_rs_delay_calc_comp')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib
      real(c_double), value :: hcell, hcellold
      real(c_double), intent(out) :: comp, compi, compe
    end subroutine csub_rs_delay_calc_comp
    subroutine csub_rs_delay_calc_dstor(a, g, ib, hcell, stoe, stoi) &
      bind(C, name='csub_rs_delay_calc_dstor')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib
      real(c_double), value :: hcell
      real(c_double), intent(out) :: stoe, stoi
    end subroutine csub_rs_delay_calc_dstor
    function csub_rs_delay_calc_wcomp(a, g, ib) result(dwc) &
      bind(C, name='csub_rs_delay_calc_wcomp')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib
      real(c_double) :: dwc
    end function csub_rs_delay_calc_wcomp
    subroutine csub_rs_delay_fc(a, g, ib, hcof, rhs) &
      bind(C, name='csub_rs_delay_fc')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      integer(c_int), value :: ib
      real(c_double), intent(out) :: hcof, rhs
    end subroutine csub_rs_delay_fc
    subroutine csub_rs_cq(a, g, b, hnew, hold, gwfiss, isuppress_output, &
                          flowja, nja) bind(C, name='csub_rs_cq')
      import :: CsubArgsType, GridArgsType, CsubBudgetArgsType, c_int, &
        c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      type(CsubBudgetArgsType), intent(in) :: b
      real(c_double), dimension(*), intent(in) :: hnew, hold
      integer(c_int), value :: gwfiss, isuppress_output
      real(c_double), dimension(*), intent(inout) :: flowja
      integer(c_int), value :: nja
    end subroutine csub_rs_cq
    subroutine csub_rs_cc(a, g, hnew, dmax, loc) bind(C, name='csub_rs_cc')
      import :: CsubArgsType, GridArgsType, c_int, c_double
      type(CsubArgsType), intent(in) :: a
      type(GridArgsType), intent(in) :: g
      real(c_double), dimension(*), intent(in) :: hnew
      real(c_double), dimension(2), intent(inout) :: dmax
      integer(c_int), dimension(2), intent(inout) :: loc
    end subroutine csub_rs_cc
  end interface

  interface

    ! -- memory allocation and deallocation (submodules/gwf-csub-memory.f90)

    module subroutine csub_allocate_scalars(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_allocate_scalars

    module subroutine csub_allocate_arrays(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_allocate_arrays

    module subroutine csub_da(this)
      class(GwfCsubType) :: this
    end subroutine csub_da

    ! -- input processing (submodules/gwf-csub-input.f90)

    module subroutine source_options(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine source_options

    module subroutine log_options(this, warn_estress_lag)
      class(GwfCsubType), intent(inout) :: this
      logical(LGP), intent(in) :: warn_estress_lag
    end subroutine log_options

    module subroutine csub_source_dimensions(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_source_dimensions

    module subroutine csub_source_griddata(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_source_griddata

    module subroutine csub_source_packagedata(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_source_packagedata

    module subroutine csub_print_packagedata(this)
      class(GwfCsubType) :: this
    end subroutine csub_print_packagedata

    module subroutine csub_initialize_tables(this)
      class(GwfCsubType) :: this
    end subroutine csub_initialize_tables

    module subroutine define_listlabel(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine define_listlabel

    ! -- initial states and stresses (submodules/gwf-csub-stress.f90)

    module subroutine csub_cg_calc_stress(this, nodes, hnew)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: nodes !< number of active model nodes
      real(DP), dimension(nodes), intent(in) :: hnew !< current head
    end subroutine csub_cg_calc_stress

    module subroutine csub_set_initial_state(this, nodes, hnew)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: nodes !< number of active model nodes
      real(DP), dimension(nodes), intent(in) :: hnew !< current heads
    end subroutine csub_set_initial_state

    ! -- coarse-grained storage (submodules/gwf-csub-coarse.f90)

    module subroutine csub_cg_fc(this, node, tled, area, hcell, hcellold, hcof, &
                                 rhs)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: tled !< recripicol of the time step length
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head
      real(DP), intent(in) :: hcellold !< previous head
      real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
      real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    end subroutine csub_cg_fc

    module subroutine csub_cg_fn(this, node, tled, area, hcell, hcof, rhs)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: node !< node number
      real(DP), intent(in) :: tled !< reciprocal of the time step length
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
      real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    end subroutine csub_cg_fn

    module subroutine csub_cg_calc_comp(this, node, hcell, hcellold, comp)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: comp !< coarse-grained compaction
    end subroutine csub_cg_calc_comp

    module subroutine csub_cg_update(this, node)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: node !< cell node number
    end subroutine csub_cg_update

    module subroutine csub_cg_wcomp_fc(this, node, tled, area, hcell, hcellold, &
                                       hcof, rhs)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: tled !< reciprocal of the time step length
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
      real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    end subroutine csub_cg_wcomp_fc

    module subroutine csub_cg_wcomp_fn(this, node, tled, area, hcell, hcellold, &
                                       hcof, rhs)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: tled !< reciprocal of the time step length
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
      real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    end subroutine csub_cg_wcomp_fn

    ! -- no-delay interbed storage (submodules/gwf-csub-nodelay.f90)

    module subroutine csub_nodelay_update(this, i)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: i
    end subroutine csub_nodelay_update

    module subroutine csub_nodelay_calc_comp(this, ib, hcell, hcellold, comp, &
                                             rho1, rho2)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      real(DP), intent(in) :: hcell !< current head for the cell
      real(DP), intent(in) :: hcellold !< previous head for the cell
      real(DP), intent(inout) :: comp !< no-delay interbed compaction
      real(DP), intent(inout) :: rho1 !< current storage coefficient based on Sske
      real(DP), intent(inout) :: rho2 !< current storage coefficient based on Ssk
    end subroutine csub_nodelay_calc_comp

    module subroutine csub_interbed_fc(this, ib, node, area, hcell, hcellold, &
                                       hcof, rhs)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: hcof !< interbed A matrix entry
      real(DP), intent(inout) :: rhs !< interbed right-hand side
    end subroutine csub_interbed_fc

    module subroutine csub_interbed_fn(this, ib, node, area, hcell, hcellold, &
                                       hcof, rhs)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in a cell
      real(DP), intent(in) :: hcellold !< previous head in a cell
      real(DP), intent(inout) :: hcof !< interbed A matrix entry
      real(DP), intent(inout) :: rhs !< interbed right-hand side entry
    end subroutine csub_interbed_fn

    module subroutine csub_nodelay_wcomp_fc(this, ib, node, tled, area, hcell, &
                                            hcellold, hcof, rhs)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: tled !< reciprocal of time step length
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: hcof !< no-delay A matrix entry
      real(DP), intent(inout) :: rhs !< no-delay right-hand side entry
    end subroutine csub_nodelay_wcomp_fc

    module subroutine csub_nodelay_wcomp_fn(this, ib, node, tled, area, hcell, &
                                            hcellold, hcof, rhs)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      integer(I4B), intent(in) :: node !< cell node number
      real(DP), intent(in) :: tled !< reciprocal of time step length
      real(DP), intent(in) :: area !< horizontal cell area
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: hcof !< no-delay A matrix entry
      real(DP), intent(inout) :: rhs !< no-delay right-hand side entry
    end subroutine csub_nodelay_wcomp_fn

    ! -- delay interbeds (submodules/gwf-csub-delay.f90)

    module subroutine csub_delay_head_check(this, ib)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
    end subroutine csub_delay_head_check

    module subroutine csub_delay_init_zcell(this, ib)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
    end subroutine csub_delay_init_zcell

    module subroutine csub_delay_calc_dstor(this, ib, hcell, stoe, stoi)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(inout) :: stoe !< current elastic storage change in delay interbed
      real(DP), intent(inout) :: stoi !< current inelastic storage change in delay interbed
    end subroutine csub_delay_calc_dstor

    module subroutine csub_delay_calc_wcomp(this, ib, dwc)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      real(DP), intent(inout) :: dwc !< current water compressibility change in delay interbed
    end subroutine csub_delay_calc_wcomp

    module subroutine csub_delay_calc_comp(this, ib, hcell, hcellold, comp, &
                                           compi, compe)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP), intent(in) :: hcellold !< previous head in cell
      real(DP), intent(inout) :: comp !< compaction in delay interbed
      real(DP), intent(inout) :: compi !< inelastic compaction in delay interbed
      real(DP), intent(inout) :: compe !< elastic compaction in delay interbed
    end subroutine csub_delay_calc_comp

    module subroutine csub_delay_update(this, ib)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
    end subroutine csub_delay_update

    module subroutine csub_delay_fc(this, ib, hcof, rhs)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      real(DP), intent(inout) :: hcof !< head dependent coefficient
      real(DP), intent(inout) :: rhs !< right-hand side
    end subroutine csub_delay_fc

    module function csub_calc_delay_flow(this, ib, n, hcell) result(q)
      class(GwfCsubType), intent(inout) :: this
      integer(I4B), intent(in) :: ib !< interbed number
      integer(I4B), intent(in) :: n !< delay interbed cell
      real(DP), intent(in) :: hcell !< current head in cell
      real(DP) :: q
    end function csub_calc_delay_flow

    ! -- convergence check and budget (submodules/gwf-csub-budget.f90)

    module subroutine csub_cc(this, innertot, kiter, iend, icnvgmod, nodes, &
                              hnew, hold, cpak, ipak, dpak)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: innertot !< total number of inner iterations
      integer(I4B), intent(in) :: kiter !< outer iteration number
      integer(I4B), intent(in) :: iend !< flag indicating if it is the last iteration
      integer(I4B), intent(in) :: icnvgmod !< flag indicating if the solution is considered converged
      integer(I4B), intent(in) :: nodes !< number of active nodes
      real(DP), dimension(nodes), intent(in) :: hnew !< current gwf head
      real(DP), dimension(nodes), intent(in) :: hold !< gwf for previous time step
      character(len=LENPAKLOC), intent(inout) :: cpak !< string location of the maximum change in csub package
      integer(I4B), intent(inout) :: ipak !< node with the maximum change in csub package
      real(DP), intent(inout) :: dpak !< maximum change in csub package
    end subroutine csub_cc

    module subroutine csub_cq(this, nodes, hnew, hold, isuppress_output, flowja)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: nodes !< number of active model nodes
      real(DP), intent(in), dimension(nodes) :: hnew !< current head
      real(DP), intent(in), dimension(nodes) :: hold !< head for the previous time step
      integer(I4B), intent(in) :: isuppress_output !< flag indicating if budget output should be suppressed
      real(DP), dimension(:), contiguous, intent(inout) :: flowja
    end subroutine csub_cq

    module subroutine csub_bd(this, isuppress_output, model_budget)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: isuppress_output
      type(BudgetType), intent(inout) :: model_budget !< model budget object
    end subroutine csub_bd

    module subroutine csub_save_model_flows(this, icbcfl, icbcun)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: icbcfl !< flag to output budget data
      integer(I4B), intent(in) :: icbcun !< unit number for cell-by-cell file
    end subroutine csub_save_model_flows

    ! -- output (submodules/gwf-csub-output.f90)

    module subroutine csub_fp(this)
      class(GwfCsubType) :: this
    end subroutine csub_fp

    module subroutine csub_ot_dv(this, idvfl, idvprint)
      class(GwfCsubType) :: this
      integer(I4B), intent(in) :: idvfl !< flag to save dependent variable data
      integer(I4B), intent(in) :: idvprint !< flag to print dependent variable data
    end subroutine csub_ot_dv

    module subroutine csub_cg_chk_stress(this)
      class(GwfCsubType) :: this
    end subroutine csub_cg_chk_stress

    ! -- observations (submodules/gwf-csub-obs.f90)

    module logical function csub_obs_supported(this)
      class(GwfCsubType) :: this
    end function csub_obs_supported

    module subroutine csub_df_obs(this)
      class(GwfCsubType) :: this
    end subroutine csub_df_obs

    module subroutine csub_bd_obs(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_bd_obs

    module subroutine csub_rp_obs(this)
      class(GwfCsubType), intent(inout) :: this
    end subroutine csub_rp_obs

    module subroutine csub_process_obsID(obsrv, dis, inunitobs, iout)
      type(ObserveType), intent(inout) :: obsrv !< observation type
      class(DisBaseType), intent(in) :: dis !< pointer to the model discretization
      integer(I4B), intent(in) :: inunitobs !< unit number of the observation file
      integer(I4B), intent(in) :: iout !< unit number to the model listing file
    end subroutine csub_process_obsID

  end interface

contains

  !> @brief Create a new package object
  !!
  !!  Create a new CSUB object
  !!
  !<
  subroutine csub_cr(csubobj, name_model, mempath, istounit, stoPckName, inunit, &
                     iout)
    ! -- dummy variables
    type(GwfCsubType), pointer :: csubobj !< pointer to default package type
    character(len=*), intent(in) :: name_model !< model name
    character(len=*), intent(in) :: mempath !< input context mem path
    integer(I4B), intent(in) :: inunit !< unit number of csub input file
    integer(I4B), intent(in) :: istounit !< unit number of storage package
    character(len=*), intent(in) :: stoPckName !< name of the storage package
    integer(I4B), intent(in) :: iout !< unit number of lst output file
    ! -- local variables
    type(CsubRefType), pointer :: ref
    !
    ! -- allocate the object and assign values to object variables
    allocate (csubobj)
    !
    ! -- reference passed to Rust for error reports
    allocate (ref)
    ref%p => csubobj
    csubobj%rsctx = c_loc(ref)

    ! -- create name and memory path
    call csubobj%set_names(1, name_model, 'CSUB', 'CSUB', mempath)
    !
    ! -- Allocate scalars
    call csubobj%csub_allocate_scalars()
    !
    ! -- Create memory path to variables from STO package
    csubobj%stoMemPath = create_mem_path(name_model, stoPckName)
    !
    ! -- Set variables
    csubobj%istounit = istounit
    csubobj%inunit = inunit
    csubobj%iout = iout
  end subroutine csub_cr

  !> @brief Allocate and read method for package
  !!
  !!  Method to allocate and read static data for the CSUB package.
  !!
  !<
  subroutine csub_ar(this, dis, ibound)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr
    use ConstantsModule, only: LINELENGTH
    use KindModule, only: I4B
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    class(DisBaseType), pointer, intent(in) :: dis !< model discretization
    integer(I4B), dimension(:), pointer, contiguous :: ibound !< model ibound array
    ! -- local variables
    character(len=20) :: cellid
    integer(I4B) :: idelay
    integer(I4B) :: ib
    integer(I4B) :: node
    integer(I4B) :: n
    integer(I4B) :: istoerr
    real(DP) :: top
    real(DP) :: bot
    real(DP) :: thick
    real(DP) :: cg_ske_cr
    real(DP) :: theta
    real(DP) :: v
    real(DP) :: vtot
    real(DP) :: cell_thickness
    real(DP) :: overshoot
    real(DP) :: f
    real(DP) :: rval
    ! -- format
    character(len=*), parameter :: fmtcsub = &
      "(1x,/1x,'CSUB -- COMPACTION PACKAGE, VERSION 1.15, 7/27/2026', &
     &' INPUT READ FROM MEMPATH: ', A, /)"
    !
    ! --print a message identifying the csub package.
    write (this%iout, fmtcsub) this%input_mempath
    !
    ! -- store pointers to arguments that were passed in
    this%dis => dis
    this%ibound => ibound
    !
    ! -- create obs package
    call obs_cr(this%obs, this%inobspkg)
    !
    ! -- source csub options
    call this%source_options()
    !
    ! -- source the csub dimensions
    call this%source_dimensions()
    !
    ! - observation data
    call this%obs%obs_ar()
    !
    ! -- terminate if errors dimensions block data
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

    ! -- Allocate arrays in
    call this%csub_allocate_arrays()
    !
    ! -- source griddata
    call this%csub_source_griddata()
    !
    ! -- evaluate the coarse-grained material properties and if
    !    non-zero specific storage values are specified in the
    !    STO package
    istoerr = 0
    do node = 1, this%dis%nodes
      call this%dis%noder_to_string(node, cellid)
      cg_ske_cr = this%cg_ske_cr(node)
      theta = this%cg_thetaini(node)
      !
      ! -- coarse-grained storage error condition
      if (cg_ske_cr < DZERO) then
        write (errmsg, '(a,g0,a,1x,a,1x,a,a)') &
          'Coarse-grained material CG_SKE_CR (', cg_ske_cr, ') is less', &
          'than zero in cell', trim(adjustl(cellid)), '.'
      end if
      !
      ! -- storage (STO) package error condition
      if (this%stoss(node) /= DZERO) then
        istoerr = 1
      end if
      !
      ! -- porosity error condition
      if (theta > DONE .or. theta < DZERO) then
        write (errmsg, '(a,g0,a,1x,a,1x,a,a)') &
          'Coarse-grained material THETA (', theta, ') is less', &
          'than zero or greater than 1 in cell', trim(adjustl(cellid)), '.'
      end if
    end do
    !
    ! -- write single message if storage (STO) package has non-zero specific
    !    storage values
    if (istoerr /= 0) then
      write (errmsg, '(a,3(1x,a))') &
        'Specific storage values in the storage (STO) package must', &
        'be zero in all active cells when using the', &
        trim(adjustl(this%packName)), &
        'package.'
      call store_error(errmsg)
    end if
    !
    ! -- source interbed data
    if (this%ninterbeds > 0) then
      call this%csub_source_packagedata()
    end if
    !
    ! setup package convergence tables
    call this%csub_initialize_tables()
    !
    ! -- calculate the coarse-grained material thickness without the interbeds
    do node = 1, this%dis%nodes
      top = this%dis%top(node)
      bot = this%dis%bot(node)
      this%cg_thickini(node) = top - bot
      this%cell_thick(node) = top - bot
    end do
    !
    ! -- subtract the interbed thickness from aquifer thickness
    do ib = 1, this%ninterbeds
      node = this%nodelist(ib)
      idelay = this%idelay(ib)
      if (idelay == 0) then
        v = this%thickini(ib)
      else
        v = this%rnb(ib) * this%thickini(ib)
      end if
      this%cg_thickini(node) = this%cg_thickini(node) - v
    end do
    !
    ! -- evaluate if the interbed thicknesses in a cell exceed the cell
    !    thickness (cg_thickini < 0). A small excess (numerical roundoff in the
    !    summed interbed thicknesses) is resolved by proportionally scaling the
    !    cell's interbed thicknesses to fit; a larger excess is a genuine
    !    over-specification and is an error
    do node = 1, this%dis%nodes
      thick = this%cg_thickini(node)
      if (thick >= DZERO) cycle
      cell_thickness = this%cell_thick(node)
      overshoot = -thick
      if (overshoot <= DEM5 * cell_thickness) then
        ! -- roundoff: scale the cell's interbed thicknesses so they fill the
        !    cell exactly (cell_thickness - thick is the summed interbed
        !    thickness, which exceeds cell_thickness by overshoot)
        f = cell_thickness / (cell_thickness - thick)
        do ib = 1, this%ninterbeds
          if (node /= this%nodelist(ib)) cycle
          this%thickini(ib) = this%thickini(ib) * f
          if (this%iupdatematprop /= 0) then
            this%thick(ib) = this%thick(ib) * f
          end if
          idelay = this%idelay(ib)
          if (idelay /= 0) then
            rval = this%thickini(ib) / real(this%ndelaycells, DP)
            do n = 1, this%ndelaycells
              this%dbdzini(n, idelay) = rval
              this%dbdz(n, idelay) = rval
              this%dbdz0(n, idelay) = rval
            end do
            ! -- recompute delay-bed cell elevations from the scaled thickness
            call this%csub_delay_init_zcell(ib)
          end if
        end do
        this%cg_thickini(node) = DZERO
      else
        call this%dis%noder_to_string(node, cellid)
        write (errmsg, '(a,g0,a,1x,a,a)') &
          'Coarse grained material thickness is less than zero (', &
          thick, ') in cell', trim(adjustl(cellid)), '. Interbed thicknesses:'

        vtot = DZERO
        do ib = 1, this%ninterbeds
          if (node /= this%nodelist(ib)) then
            cycle
          end if
          idelay = this%idelay(ib)
          v = this%thickini(ib)
          if (idelay /= 0) then
            v = v * this%rnb(ib)
          end if
          vtot = vtot + v
          write (errmsg, '(a,1x,a,i0,a,g0)') &
            trim(adjustl(errmsg)), &
            'icbno(', ib, ')=', v
        end do
        write (errmsg, '(a,a,g0,a)') &
          trim(adjustl(errmsg)), &
          '. Total interbed thickness=', vtot, '.'
        call store_error(errmsg)
      end if
    end do
    !
    ! -- terminate if errors griddata, packagedata blocks, TDIS, or STO data
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- set current coarse-grained thickness (cg_thick) and
    !    current coarse-grained porosity (cg_theta). Only needed
    !    if updating material properties
    if (this%iupdatematprop /= 0) then
      do node = 1, this%dis%nodes
        this%cg_thick(node) = this%cg_thickini(node)
        this%cg_theta(node) = this%cg_thetaini(node)
      end do
    end if
  end subroutine csub_ar

  !> @brief Read and prepare stress period data for package
  !!
  !!  Method reads and prepares stress period data for the CSUB package.
  !!  The overlying geostatic stress (sig0) is the only stress period data
  !!  read by the CSUB package.
  !!
  !<
  subroutine csub_rp(this)
    ! -- modules
    use TdisModule, only: kper
    use ConstantsModule, only: LINELENGTH
    use MemoryManagerModule, only: mem_setptr
    use MemoryManagerExtModule, only: mem_set_value
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    ! -- local variables
    integer(I4B), dimension(:, :), pointer, contiguous :: cellids
    integer(I4B), dimension(:), pointer, contiguous :: cellid
    integer(I4B), pointer :: iper
    integer(I4B) :: n, nodeu, noder
    character(len=LINELENGTH) :: title, text
    character(len=20) :: cellstr
    logical(LGP) :: found
    ! -- formats
    character(len=*), parameter :: fmtlsp = &
      &"(1X,/1X,'REUSING ',a,'S FROM LAST STRESS PERIOD')"

    call mem_setptr(iper, 'IPER', this%input_mempath)
    if (iper /= kper) then
      write (this%iout, fmtlsp) trim(this%filtyp)
      call this%csub_rp_obs()
      return
    end if

    call mem_setptr(cellids, 'CELLID', this%input_mempath)
    call mem_set_value(this%nbound, 'NBOUND', this%input_mempath, &
                       found, release=.false.)

    ! -- setup table for period data
    if (this%iprpak /= 0) then
      ! -- reset the input table object
      title = 'CSUB'//' PACKAGE ('// &
              trim(adjustl(this%packName))//') DATA FOR PERIOD'
      write (title, '(a,1x,i6)') trim(adjustl(title)), kper
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(1, 2, this%iout, finalize=.FALSE.)
      text = 'CELLID'
      call this%inputtab%initialize_column(text, 20)
      text = 'SIG0'
      call this%inputtab%initialize_column(text, 15, alignment=TABLEFT)
    end if

    ! -- update nodelist
    do n = 1, this%nbound

      ! -- set cellid
      cellid => cellids(:, n)

      ! -- set user node number
      if (this%dis%ndim == 1) then
        nodeu = cellid(1)
      elseif (this%dis%ndim == 2) then
        nodeu = get_node(cellid(1), 1, cellid(2), &
                         this%dis%mshape(1), 1, &
                         this%dis%mshape(2))
      else
        nodeu = get_node(cellid(1), cellid(2), cellid(3), &
                         this%dis%mshape(1), &
                         this%dis%mshape(2), &
                         this%dis%mshape(3))
      end if

      ! -- set noder
      noder = this%dis%get_nodenumber(nodeu, 1)
      if (noder <= 0) then
        cycle
      end if

      this%nodelistsig0(n) = noder

      ! -- write line to table
      if (this%iprpak /= 0) then
        call this%dis%noder_to_string(noder, cellstr)
        call this%inputtab%add_term(cellstr)
        call this%inputtab%add_term(this%sig0(n))
      end if
    end do
    !
    ! -- terminate if errors encountered
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- finalize the table
    if (this%iprpak /= 0) then
      call this%inputtab%finalize_table()
    end if
    !
    ! -- read observations
    call this%csub_rp_obs()
  end subroutine csub_rp

  !> @brief Advance the package
  !!
  !!  Advance data in the CSUB package. The method sets data for the previous
  !!  time step to the current value for the data (e.g., HOLD = HNEW). The
  !!  method also calls the method to initialize the initial stress conditions
  !!  if this is the first transient stress period.
  !!
  !<
  subroutine csub_ad(this, nodes, hnew)
    ! -- modules
    use TdisModule, only: nper, kper
    use SimVariablesModule, only: iFailedStepRetry
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: nodes !< number of active model nodes
    real(DP), dimension(nodes), intent(in) :: hnew !< current head
    ! -- local variables
    integer(I4B) :: ib
    integer(I4B) :: n
    integer(I4B) :: idelay
    integer(I4B) :: node
    real(DP) :: h
    real(DP) :: es
    real(DP) :: pcs
    !
    ! -- evaluate if steady-state stress periods are specified for more
    !    than the first and last stress period if interbeds are simulated
    if (this%ninterbeds > 0) then
      if (kper > 1 .and. kper < nper) then
        if (this%gwfiss /= 0) then
          write (errmsg, '(a,i0,a,1x,a,1x,a,1x,i0,1x,a)') &
            'Only the first and last (', nper, ')', &
            'stress period can be steady if interbeds are simulated.', &
            'Stress period', kper, 'has been defined to be steady state.'
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end if
    end if
    !
    ! -- set initial states
    if (this%initialized == 0) then
      if (this%gwfiss == 0) then
        call this%csub_set_initial_state(nodes, hnew)
      end if
    end if
    !
    ! -- a retried time step starts again from the state saved by the try
    if (iFailedStepRetry > 0) then
      call this%csub_restore_state(nodes)
      call this%obs%obs_ad()
      return
    end if
    !
    ! -- update state variables
    !
    ! -- coarse-grained materials
    do node = 1, nodes
      this%cg_comp(node) = DZERO
      this%cg_tcomp0(node) = this%cg_tcomp(node)
      this%cg_es0(node) = this%cg_es(node)
      if (this%iupdatematprop /= 0) then
        this%cg_thick0(node) = this%cg_thick(node)
        this%cg_theta0(node) = this%cg_theta(node)
      end if
    end do
    !
    ! -- interbeds
    do ib = 1, this%ninterbeds
      idelay = this%idelay(ib)
      !
      ! -- update common terms for no-delay and delay interbeds
      this%comp(ib) = DZERO
      this%tcomp0(ib) = this%tcomp(ib)
      this%tcompi0(ib) = this%tcompi(ib)
      this%tcompe0(ib) = this%tcompe(ib)
      node = this%nodelist(ib)
      if (this%initialized /= 0) then
        es = this%cg_es(node)
        pcs = this%pcs(ib)
        if (es > pcs) then
          this%pcs(ib) = es
        end if
      end if
      if (this%iupdatematprop /= 0) then
        this%thick0(ib) = this%thick(ib)
        this%theta0(ib) = this%theta(ib)
      end if
      !
      ! -- update delay interbed terms
      if (idelay /= 0) then
        !
        ! -- update state if previous period was steady state
        if (kper > 1) then
          if (this%gwfiss0 /= 0) then
            node = this%nodelist(ib)
            h = hnew(node)
            do n = 1, this%ndelaycells
              this%dbh(n, idelay) = h
            end do
          end if
        end if
        !
        ! -- update preconsolidation stress, stresses, head, dbdz0, and theta0
        do n = 1, this%ndelaycells
          ! update preconsolidation stress
          if (this%initialized /= 0) then
            if (this%dbes(n, idelay) > this%dbpcs(n, idelay)) then
              this%dbpcs(n, idelay) = this%dbes(n, idelay)
            end if
          end if
          this%dbh0(n, idelay) = this%dbh(n, idelay)
          this%dbes0(n, idelay) = this%dbes(n, idelay)
          this%dbtcomp0(n, idelay) = this%dbtcomp(n, idelay)
          if (this%iupdatematprop /= 0) then
            this%dbdz0(n, idelay) = this%dbdz(n, idelay)
            this%dbtheta0(n, idelay) = this%dbtheta(n, idelay)
          end if
        end do
      end if
    end do
    !
    ! -- set gwfiss0
    this%gwfiss0 = this%gwfiss
    !
    ! -- For each observation, push simulated value and corresponding
    !    simulation time from "current" to "preceding" and reset
    !    "current" value.
    call this%obs%obs_ad()
  end subroutine csub_ad

  !> @brief Restore the state at the start of a retried time step
  !!
  !! The failed try changed the stresses, the incremental and total
  !! compaction, and, if material properties are updated, the thickness and
  !! porosity; the preconsolidation stresses were updated before the try and
  !! are kept.
  !<
  subroutine csub_restore_state(this, nodes)
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: nodes !< number of active model nodes
    ! -- local variables
    integer(I4B) :: ib
    integer(I4B) :: n
    integer(I4B) :: idelay
    integer(I4B) :: node
    !
    ! -- coarse-grained materials
    do node = 1, nodes
      this%cg_comp(node) = DZERO
      this%cg_tcomp(node) = this%cg_tcomp0(node)
      this%cg_es(node) = this%cg_es0(node)
      if (this%iupdatematprop /= 0) then
        this%cg_thick(node) = this%cg_thick0(node)
        this%cg_theta(node) = this%cg_theta0(node)
      end if
    end do
    !
    ! -- interbeds
    do ib = 1, this%ninterbeds
      this%comp(ib) = DZERO
      this%tcomp(ib) = this%tcomp0(ib)
      this%tcompi(ib) = this%tcompi0(ib)
      this%tcompe(ib) = this%tcompe0(ib)
      if (this%iupdatematprop /= 0) then
        this%thick(ib) = this%thick0(ib)
        this%theta(ib) = this%theta0(ib)
      end if
      idelay = this%idelay(ib)
      if (idelay /= 0) then
        do n = 1, this%ndelaycells
          this%dbh(n, idelay) = this%dbh0(n, idelay)
          this%dbes(n, idelay) = this%dbes0(n, idelay)
          this%dbtcomp(n, idelay) = this%dbtcomp0(n, idelay)
          if (this%iupdatematprop /= 0) then
            this%dbdz(n, idelay) = this%dbdz0(n, idelay)
            this%dbtheta(n, idelay) = this%dbtheta0(n, idelay)
          end if
        end do
      end if
    end do
  end subroutine csub_restore_state

  !> @brief Fill A and r for the package
  !!
  !!  Fill the coefficient matrix and right-hand side with the CSUB package terms.
  !!
  !<
  subroutine csub_fc(this, kiter, hold, hnew, matrix_sln, idxglo, rhs)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: kiter !< outer iteration numbed
    real(DP), intent(in), dimension(:) :: hold !< previous heads
    real(DP), intent(in), dimension(:) :: hnew !< current heads
    class(MatrixBaseType), pointer :: matrix_sln !< A matrix
    integer(I4B), intent(in), dimension(:) :: idxglo !< global index model to solution
    real(DP), intent(inout), dimension(:) :: rhs !< right-hand side
    ! -- local variables
    integer(I4B) :: ib
    integer(I4B) :: node
    integer(I4B) :: idiag
    integer(I4B) :: idelay
    real(DP) :: tled
    real(DP) :: area
    real(DP) :: hcof
    real(DP) :: rhsterm
    real(DP) :: comp
    !
    ! -- update geostatic load calculation
    call this%csub_cg_calc_stress(this%dis%nodes, hnew)
    !
    ! -- formulate csub terms
    if (this%gwfiss == 0) then
      !
      ! -- initialize tled
      tled = DONE / delt
      !
      ! -- coarse-grained storage
      do node = 1, this%dis%nodes
        idiag = this%dis%con%ia(node)
        area = this%dis%get_area(node)
        !
        ! -- skip inactive cells
        if (this%ibound(node) < 1) cycle
        !
        ! -- update coarse-grained material properties
        if (this%iupdatematprop /= 0) then
          if (this%ieslag == 0) then
            !
            ! -- calculate compaction
            call this%csub_cg_calc_comp(node, hnew(node), hold(node), comp)
            this%cg_comp(node) = comp
            !
            ! -- update coarse-grained thickness and void ratio
            call this%csub_cg_update(node)
          end if
        end if
        !
        ! -- calculate coarse-grained storage terms
        call this%csub_cg_fc(node, tled, area, hnew(node), hold(node), &
                             hcof, rhsterm)
        !
        ! -- add coarse-grained storage terms to amat and rhs for coarse-grained storage
        call matrix_sln%add_value_pos(idxglo(idiag), hcof)
        rhs(node) = rhs(node) + rhsterm
        !
        ! -- calculate coarse-grained water compressibility
        !    storage terms
        if (this%brg /= DZERO) then
          call this%csub_cg_wcomp_fc(node, tled, area, hnew(node), hold(node), &
                                     hcof, rhsterm)
          !
          ! -- add water compression storage terms to amat and rhs for
          !   coarse-grained storage
          call matrix_sln%add_value_pos(idxglo(idiag), hcof)
          rhs(node) = rhs(node) + rhsterm
        end if
      end do
      !
      ! -- interbed storage
      if (this%ninterbeds /= 0) then
        !
        ! -- calculate the contribution of interbeds to the
        !    groundwater flow equation
        do ib = 1, this%ninterbeds
          node = this%nodelist(ib)
          idelay = this%idelay(ib)
          idiag = this%dis%con%ia(node)
          area = this%dis%get_area(node)
          call this%csub_interbed_fc(ib, node, area, hnew(node), hold(node), &
                                     hcof, rhsterm)
          call matrix_sln%add_value_pos(idxglo(idiag), hcof)
          rhs(node) = rhs(node) + rhsterm
          !
          ! -- calculate interbed water compressibility terms
          if (.not. is_close(this%brg, DZERO) .and. idelay == 0) then
            call this%csub_nodelay_wcomp_fc(ib, node, tled, area, &
                                            hnew(node), hold(node), &
                                            hcof, rhsterm)
            !
            ! -- add water compression storage terms to amat and rhs for interbed
            call matrix_sln%add_value_pos(idxglo(idiag), hcof)
            rhs(node) = rhs(node) + rhsterm
          end if
        end do
      end if
    end if
    !
    ! -- terminate if errors encountered when updating material properties
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine csub_fc

  !> @brief Fill Newton-Raphson terms in A and r for the package
  !!
  !!  Fill the coefficient matrix and right-hand side with CSUB package
  !!  with Newton-Raphson terms.
  !<
  subroutine csub_fn(this, kiter, hold, hnew, matrix_sln, idxglo, rhs)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: kiter !< outer iteration number
    real(DP), intent(in), dimension(:) :: hold !< previous heads
    real(DP), intent(in), dimension(:) :: hnew !< current heads
    class(MatrixBaseType), pointer :: matrix_sln !< A matrix
    integer(I4B), intent(in), dimension(:) :: idxglo !< global index model to solution
    real(DP), intent(inout), dimension(:) :: rhs !< right-hand side
    ! -- local variables
    integer(I4B) :: idelay
    integer(I4B) :: node
    integer(I4B) :: idiag
    integer(I4B) :: ib
    real(DP) :: tled
    real(DP) :: area
    real(DP) :: hcof
    real(DP) :: rhsterm
    !
    ! -- formulate csub terms
    if (this%gwfiss == 0) then
      tled = DONE / delt
      !
      ! -- coarse-grained storage
      do node = 1, this%dis%nodes
        idiag = this%dis%con%ia(node)
        area = this%dis%get_area(node)
        !
        ! -- skip inactive cells
        if (this%ibound(node) < 1) cycle
        !
        ! -- calculate coarse-grained storage newton terms
        call this%csub_cg_fn(node, tled, area, &
                             hnew(node), hcof, rhsterm)
        !
        ! -- add coarse-grained storage newton terms to amat and rhs for
        !   coarse-grained storage
        call matrix_sln%add_value_pos(idxglo(idiag), hcof)
        rhs(node) = rhs(node) + rhsterm
        !
        ! -- calculate coarse-grained water compressibility storage
        !    newton terms
        if (this%brg /= DZERO) then
          call this%csub_cg_wcomp_fn(node, tled, area, hnew(node), hold(node), &
                                     hcof, rhsterm)
          !
          ! -- add water compression storage newton terms to amat and rhs for
          !    coarse-grained storage
          call matrix_sln%add_value_pos(idxglo(idiag), hcof)
          rhs(node) = rhs(node) + rhsterm
        end if
      end do
      !
      ! -- interbed storage
      if (this%ninterbeds /= 0) then
        !
        ! -- calculate the interbed newton terms for the
        !    groundwater flow equation
        do ib = 1, this%ninterbeds
          idelay = this%idelay(ib)
          node = this%nodelist(ib)
          !
          ! -- skip inactive cells
          if (this%ibound(node) < 1) cycle
          !
          ! -- calculate interbed newton terms
          idiag = this%dis%con%ia(node)
          area = this%dis%get_area(node)
          call this%csub_interbed_fn(ib, node, area, hnew(node), hold(node), &
                                     hcof, rhsterm)
          !
          ! -- add interbed newton terms to amat and rhs
          call matrix_sln%add_value_pos(idxglo(idiag), hcof)
          rhs(node) = rhs(node) + rhsterm
          !
          ! -- calculate interbed water compressibility terms
          if (this%brg /= DZERO .and. idelay == 0) then
            call this%csub_nodelay_wcomp_fn(ib, node, tled, area, &
                                            hnew(node), hold(node), &
                                            hcof, rhsterm)
            !
            ! -- add interbed water compression newton terms to amat and rhs
            call matrix_sln%add_value_pos(idxglo(idiag), hcof)
            rhs(node) = rhs(node) + rhsterm
          end if
        end do
      end if
    end if
  end subroutine csub_fn

  !> @brief Calculate the interbed thickness
  !!
  !! Function to calculate the interbed thickness.
  !!
  !! @return      thick               interbed thickness
  !<
  function csub_calc_interbed_thickness(this, ib) result(thick)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    ! -- local variables
    integer(I4B) :: idelay
    real(DP) :: thick
    !
    ! -- calculate interbed thickness
    idelay = this%idelay(ib)
    thick = this%thick(ib)
    if (idelay /= 0) then
      thick = thick * this%rnb(ib)
    end if
  end function csub_calc_interbed_thickness

  !> @brief Calculate cell saturation
  !!
  !! Method to calculate the cell saturation for the current and
  !! previous time step.
  !<
  subroutine csub_calc_sat(this, node, hcell, hcellold, snnew, snold)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: hcell !< current head
    real(DP), intent(in) :: hcellold !< previous head
    real(DP), intent(inout) :: snnew !< current saturation
    real(DP), intent(inout) :: snold !< previous saturation
    !
    call csub_rs_calc_sat(this%csub_args(), this%dis%rs_args(), node, hcell, &
                          hcellold, snnew, snold)
  end subroutine csub_calc_sat

  !> @brief Scalars and arrays of the package for the Rust kernels
  !<
  function csub_args(this) result(a)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy variables
    class(GwfCsubType) :: this
    ! -- return
    type(CsubArgsType) :: a
    !
    a%nodes = this%dis%nodes
    a%ninterbeds = this%ninterbeds
    a%ndelaycells = this%ndelaycells
    a%ndelaybeds = this%ndelaybeds
    a%nbound = this%nbound
    a%ndim = this%dis%ndim
    a%inewton = this%inewton
    a%ieslag = this%ieslag
    a%iupdatematprop = this%iupdatematprop
    a%iupdatestress = this%iupdatestress
    a%istoragec = this%istoragec
    a%lhead_based = 0
    if (this%lhead_based) a%lhead_based = 1
    a%ispecified_pcs = this%ispecified_pcs
    a%ispecified_dbh = this%ispecified_dbh
    a%ipch = this%ipch
    a%istrict_stress = this%istrict_stress
    a%satomega = this%satomega
    a%pcsomega = this%pcsomega
    a%brg = this%brg
    a%delt = delt
    a%ctx = this%rsctx
    a%error = c_funloc(csub_rs_error)
    !
    ! -- cells
    if (associated(this%ibound)) a%ibound = c_loc(this%ibound)
    if (associated(this%stoiconv)) a%stoiconv = c_loc(this%stoiconv)
    if (associated(this%sgm)) a%sgm = c_loc(this%sgm)
    if (associated(this%sgs)) a%sgs = c_loc(this%sgs)
    if (associated(this%cg_ske_cr)) a%cg_ske_cr = c_loc(this%cg_ske_cr)
    if (associated(this%cg_gs)) a%cg_gs = c_loc(this%cg_gs)
    if (associated(this%cg_es)) a%cg_es = c_loc(this%cg_es)
    if (associated(this%cg_es0)) a%cg_es0 = c_loc(this%cg_es0)
    if (associated(this%cg_comp)) a%cg_comp = c_loc(this%cg_comp)
    if (associated(this%cg_tcomp)) a%cg_tcomp = c_loc(this%cg_tcomp)
    if (associated(this%cg_ske)) a%cg_ske = c_loc(this%cg_ske)
    if (associated(this%cg_sk)) a%cg_sk = c_loc(this%cg_sk)
    if (associated(this%cg_thickini)) a%cg_thickini = c_loc(this%cg_thickini)
    if (associated(this%cg_thetaini)) a%cg_thetaini = c_loc(this%cg_thetaini)
    !
    ! -- interbeds
    if (this%ninterbeds > 0) then
      if (associated(this%nodelist)) a%nodelist = c_loc(this%nodelist)
      if (associated(this%idelay)) a%idelay = c_loc(this%idelay)
      if (associated(this%ielastic)) a%ielastic = c_loc(this%ielastic)
      if (associated(this%iconvert)) a%iconvert = c_loc(this%iconvert)
      if (associated(this%iconvert_nr)) a%iconvert_nr = c_loc(this%iconvert_nr)
      if (associated(this%ci)) a%ci = c_loc(this%ci)
      if (associated(this%rci)) a%rci = c_loc(this%rci)
      if (associated(this%pcs)) a%pcs = c_loc(this%pcs)
      if (associated(this%rnb)) a%rnb = c_loc(this%rnb)
      if (associated(this%kv)) a%kv = c_loc(this%kv)
      if (associated(this%comp)) a%comp = c_loc(this%comp)
      if (associated(this%tcomp)) a%tcomp = c_loc(this%tcomp)
      if (associated(this%ske)) a%ske = c_loc(this%ske)
      if (associated(this%sk)) a%sk = c_loc(this%sk)
      if (associated(this%thickini)) a%thickini = c_loc(this%thickini)
      if (associated(this%thetaini)) a%thetaini = c_loc(this%thetaini)
    end if
    !
    ! -- current and previous properties, which alias the initial ones
    !    when they are not updated
    if (this%iupdatematprop /= 0) then
      if (associated(this%cg_thick)) a%cg_thick = c_loc(this%cg_thick)
      if (associated(this%cg_thick0)) a%cg_thick0 = c_loc(this%cg_thick0)
      if (associated(this%cg_theta)) a%cg_theta = c_loc(this%cg_theta)
      if (associated(this%cg_theta0)) a%cg_theta0 = c_loc(this%cg_theta0)
      if (this%ninterbeds > 0) then
        if (associated(this%thick)) a%thick = c_loc(this%thick)
        if (associated(this%thick0)) a%thick0 = c_loc(this%thick0)
        if (associated(this%theta)) a%theta = c_loc(this%theta)
        if (associated(this%theta0)) a%theta0 = c_loc(this%theta0)
      end if
      if (associated(this%dbdz)) a%dbdz = c_loc(this%dbdz)
      if (associated(this%dbdz0)) a%dbdz0 = c_loc(this%dbdz0)
      if (associated(this%dbtheta)) a%dbtheta = c_loc(this%dbtheta)
      if (associated(this%dbtheta0)) a%dbtheta0 = c_loc(this%dbtheta0)
    end if
    !
    ! -- delay interbeds
    if (this%ndelaybeds > 0) then
      if (associated(this%idb_nconv_count)) &
        a%idb_nconv_count = c_loc(this%idb_nconv_count)
      if (associated(this%idbconvert)) a%idbconvert = c_loc(this%idbconvert)
      if (associated(this%dbdhmax)) a%dbdhmax = c_loc(this%dbdhmax)
      if (associated(this%dbz)) a%dbz = c_loc(this%dbz)
      if (associated(this%dbrelz)) a%dbrelz = c_loc(this%dbrelz)
      if (associated(this%dbh)) a%dbh = c_loc(this%dbh)
      if (associated(this%dbh0)) a%dbh0 = c_loc(this%dbh0)
      if (associated(this%dbgeo)) a%dbgeo = c_loc(this%dbgeo)
      if (associated(this%dbes)) a%dbes = c_loc(this%dbes)
      if (associated(this%dbes0)) a%dbes0 = c_loc(this%dbes0)
      if (associated(this%dbpcs)) a%dbpcs = c_loc(this%dbpcs)
      if (associated(this%dbdzini)) a%dbdzini = c_loc(this%dbdzini)
      if (associated(this%dbthetaini)) a%dbthetaini = c_loc(this%dbthetaini)
      if (associated(this%dbcomp)) a%dbcomp = c_loc(this%dbcomp)
      if (associated(this%dbtcomp)) a%dbtcomp = c_loc(this%dbtcomp)
      if (associated(this%dbal)) a%dbal = c_loc(this%dbal)
      if (associated(this%dbad)) a%dbad = c_loc(this%dbad)
      if (associated(this%dbau)) a%dbau = c_loc(this%dbau)
      if (associated(this%dbrhs)) a%dbrhs = c_loc(this%dbrhs)
      if (associated(this%dbdh)) a%dbdh = c_loc(this%dbdh)
      if (associated(this%dbaw)) a%dbaw = c_loc(this%dbaw)
    else
      a%ndelaybeds = 0
    end if
    !
    ! -- overlying geostatic stress
    if (this%nbound > 0) then
      if (associated(this%nodelistsig0)) &
        a%nodelistsig0 = c_loc(this%nodelistsig0)
      if (associated(this%sig0)) a%sig0 = c_loc(this%sig0)
    end if
  end function csub_args

  !> @brief Budget arrays of the package for Rust
  !<
  function csub_budget_args(this) result(b)
    ! -- dummy variables
    class(GwfCsubType) :: this
    ! -- return
    type(CsubBudgetArgsType) :: b
    !
    if (associated(this%cg_stor)) b%cg_stor = c_loc(this%cg_stor)
    if (associated(this%cell_wcstor)) b%cell_wcstor = c_loc(this%cell_wcstor)
    if (associated(this%cell_thick)) b%cell_thick = c_loc(this%cell_thick)
    if (this%ninterbeds > 0) then
      if (associated(this%storagee)) b%storagee = c_loc(this%storagee)
      if (associated(this%storagei)) b%storagei = c_loc(this%storagei)
      if (associated(this%tcompe)) b%tcompe = c_loc(this%tcompe)
      if (associated(this%tcompi)) b%tcompi = c_loc(this%tcompi)
    end if
    if (this%ndelaybeds > 0) then
      if (associated(this%dbflowtop)) b%dbflowtop = c_loc(this%dbflowtop)
      if (associated(this%dbflowbot)) b%dbflowbot = c_loc(this%dbflowbot)
    end if
  end function csub_budget_args

  !> @brief Store an error reported by the Rust kernels
  !!
  !! Kind 0 terminates if errors have been stored; the other kinds are the
  !! thickness, porosity, and storage coefficient errors of the package.
  !<
  subroutine csub_rs_error(ctx, kind, i, n, value) bind(C)
    ! -- dummy variables
    type(c_ptr), value :: ctx !< package reference
    integer(c_int), value :: kind !< error kind
    integer(c_int), value :: i !< cell or interbed number
    integer(c_int), value :: n !< delay cell or cell number
    real(c_double), value :: value !< value in error
    ! -- local variables
    type(CsubRefType), pointer :: ref
    character(len=20) :: cellid
    !
    call c_f_pointer(ctx, ref)
    select case (kind)
    case (0)
      if (count_errors() > 0) then
        call store_error_filename(ref%p%input_fname)
      end if
      return
    case (1, 2)
      call ref%p%dis%noder_to_string(i, cellid)
      if (kind == 1) then
        write (errmsg, '(a,1x,a,1x,a,g0,a)') &
          'Adjusted thickness for cell', trim(adjustl(cellid)), &
          'is less than or equal to 0 (', value, ').'
      else
        write (errmsg, '(a,1x,a,1x,a,g0,a)') &
          'Adjusted theta for cell', trim(adjustl(cellid)), &
          'is less than or equal to 0 (', value, ').'
      end if
    case (3)
      write (errmsg, '(a,1x,i0,1x,a,g0,a)') &
        'Adjusted thickness for no-delay interbed', i, &
        'is less than or equal to 0 (', value, ').'
    case (4)
      write (errmsg, '(a,1x,i0,1x,a,g0,a)') &
        'Adjusted theta for no-delay interbed', i, &
        'is less than or equal to 0 (', value, ').'
    case (5)
      write (errmsg, '(2(a,i0),a,g0,a)') &
        'Adjusted thickness for delay interbed (', i, &
        ') cell (', n, ') is less than or equal to 0 (', value, ').'
    case (6)
      write (errmsg, '(2(a,i0),a,g0,a)') &
        'Adjusted theta for delay interbed (', i, &
        ') cell (', n, 'is less than or equal to 0 (', value, ').'
    case (7)
      call ref%p%dis%noder_to_string(i, cellid)
      write (errmsg, '(a,1x,a,a)') &
        'Negative recompression index calculated for cell', &
        trim(adjustl(cellid)), '.'
    case default
      call ref%p%dis%noder_to_string(n, cellid)
      write (errmsg, '(a,1x,i0,2(1x,a),a)') &
        'Negative compression indices calculated for interbed', i, &
        'in cell', trim(adjustl(cellid)), '.'
    end select
    call store_error(errmsg)
  end subroutine csub_rs_error

end module GwfCsubModule
