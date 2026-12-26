!> @brief This module contains the SFR package methods
!!
!! This module contains the overridden methods for the streamflow routing (SFR)
!! package. Most of the methods in the base Boundary Package are overridden.
!!
!<
module SfrModule
  !
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LINELENGTH, LENBOUNDNAME, &
                             MAXADPIT, &
                             DZERO, DPREC, DEM30, DEM6, DEM5, DEM4, DEM2, &
                             DONETHIRD, DHALF, DP6, DTWOTHIRDS, DP7, &
                             DP9, DP99, DP999, &
                             DONE, D1P1, DFIVETHIRDS, DTWO, DPI, DEIGHT, &
                             DHUNDRED, DEP20, &
                             NAMEDBOUNDFLAG, LENBOUNDNAME, LENFTYPE, &
                             LENPACKAGENAME, LENPAKLOC, MAXCHARLEN, &
                             LENBUDTXT, &
                             DHNOFLO, DHDRY, DNODATA, &
                             TABLEFT, TABCENTER, TABRIGHT, &
                             MNORMAL
  use CharacterStringModule, only: CharacterStringType
  use BndModule, only: BndType, BndCfArgsType, BND_CF_SFR
  use BndExtModule, only: BndExtType
  use MemoryManagerExtModule, only: memorystore_release

  use BudgetObjectModule, only: BudgetObjectType, budgetobject_cr
  use TableModule, only: TableType, table_cr
  use ObserveModule, only: ObserveType
  use InputOutputModule, only: extract_idnum_or_bndname, upcase
  use BaseDisModule, only: DisBaseType
  use SimModule, only: count_errors, store_error, &
                       store_error_filename, store_warning, deprecation_warning
  use SimVariablesModule, only: errmsg, warnmsg
  use GwfSfrCrossSectionUtilsModule, only: scale_stations
  use dag_module, only: dag
  use MatrixBaseModule
  !
  implicit none
  !
  character(len=LENFTYPE) :: ftype = 'SFR' !< package ftype string
  character(len=LENPACKAGENAME) :: text = '             SFR' !< package budget string
  !
  private
  public :: sfr_create
  public :: SfrType

  !> @brief Input context array pointers for SFR.
  !!
  !! PACKAGEDATA pointers are set in sfr_source_packagedata; PERIOD
  !! pointers are set once in sfr_ar.
  !<
  type :: SfrInputType
    ! -- packagedata (TS-linked; set in sfr_source_packagedata)
    real(DP), dimension(:), pointer, contiguous :: rhk => null()
    real(DP), dimension(:), pointer, contiguous :: man => null()
    real(DP), dimension(:), pointer, contiguous :: ustrf => null()
    real(DP), dimension(:), pointer, contiguous :: rwid => null()
    integer(I4B), dimension(:), pointer :: rhk_tslink => null() !< nonzero for RHK rows linked to a time series
    integer(I4B), dimension(:), pointer :: man_tslink => null() !< nonzero for MAN rows linked to a time series
    integer(I4B), dimension(:), pointer :: ustrf_tslink => null() !< nonzero for USTRF rows linked to a time series
    integer(I4B), dimension(:), pointer :: rwid_tslink => null() !< nonzero for RWID rows linked to a time series
    ! -- period
    real(DP), dimension(:), pointer, contiguous :: width => null() !< PERIOD WIDTH, indexed by reach
    integer(I4B), pointer :: nbound => null()
    integer(I4B), dimension(:), pointer, contiguous :: ifno => null()
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: status => null()
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: setting => null()
    integer(I4B), dimension(:), pointer, contiguous :: idv => null()
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: tab6_filename => null()
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: auxname => null()
    real(DP), dimension(:), pointer, contiguous :: auxval => null()
  contains
    procedure :: init => sfr_input_init
    procedure :: destroy => sfr_input_destroy
  end type SfrInputType

  !> @brief The scalars and arrays of an SfrType passed to Rust
  !<
  type, bind(C) :: SfrArgsType
    integer(c_int) :: nodes, maxbound, nconn, ncross, ndiv
    integer(c_int) :: imover, ivsc, idense, gwfiss, istorage
    integer(c_int) :: maxsfrit, maxsfrpicard
    real(c_double) :: ats_courant, unitconv, deps, dmaxchg, storage_weight
    real(c_double) :: delt
    type(c_ptr) :: ibound, iboundpak, igwfnode, ia, ja, idir, idiv, qconn
    type(c_ptr) :: length, strtop, bthick, hk, slope, rough, ustrf, ftotnd
    type(c_ptr) :: rain, evap, inflow, runoff, sstage
    type(c_ptr) :: ncrosspts, iacross, station, xsheight, xsrough
    type(c_ptr) :: iadiv, divcprior, divflow, divq
    type(c_ptr) :: usflow, dsflow, dsflowold, usinflow, usinflowold
    type(c_ptr) :: xsausold, xsadsold, xsaold, ikinup
    type(c_ptr) :: itvd_upstream, crmin, crmax, crsum, crcnt
    type(c_ptr) :: depth, stage, stageold, gwflow, simevap, simrunoff
    type(c_ptr) :: storage, denseterms, viscratios
    type(c_ptr) :: qfrommvr, qformvr, qtomvr
  end type SfrArgsType

  type, extends(BndExtType) :: SfrType
    type(SfrArgsType) :: rsargs !< arguments of the stages run from Rust
    ! -- scalars
    ! -- for budgets
    ! -- characters
    character(len=16), dimension(:), pointer, contiguous :: csfrbudget => NULL() !< advanced package budget names
    character(len=16), dimension(:), pointer, contiguous :: cauxcbc => NULL() !< aux names
    character(len=LENBOUNDNAME), dimension(:), pointer, &
      contiguous :: sfrname => null() !< internal SFR reach name
    ! -- integers
    integer(I4B), pointer :: istorage => null() !< flag for using kinematic wave approximation
    integer(I4B), pointer :: iprhed => null() !< flag for printing stages to listing file
    integer(I4B), pointer :: istageout => null() !< flag and unit number for binary stage output
    integer(I4B), pointer :: ibudgetout => null() !< flag and unit number for binary sfr budget output
    integer(I4B), pointer :: ibudcsv => null() !< unit number for csv budget output file
    integer(I4B), pointer :: ipakcsv => null() !< flag and unit number for package convergence information
    integer(I4B), pointer :: idiversions => null() !< flag indicating if there are any diversions
    integer(I4B), pointer :: nconn => NULL() !< number of reach connections
    integer(I4B), pointer :: maxsfrpicard => NULL() !< maximum number of Picard iteration calls to SFR solve
    integer(I4B), pointer :: maxsfrit => NULL() !< maximum number of iterations in SFR solve
    integer(I4B), pointer :: bditems => NULL() !< number of SFR budget items
    integer(I4B), pointer :: cbcauxitems => NULL() !< number of aux items in cell-by-cell budget file
    integer(I4B), pointer :: icheck => NULL() !< flag indicating if input should be checked (default is yes)
    integer(I4B), pointer :: iconvchk => NULL() !< flag indicating of final convergence run is executed
    integer(I4B), pointer :: gwfiss => NULL() !< groundwater model steady-state flag
    integer(I4B), pointer :: ianynone => null() !< number of reaches with 'none' connection
    ! -- double precision
    real(DP), pointer :: unitconv => NULL() !< unit conversion factor (SI to model units)
    real(DP), pointer :: lengthconv => NULL() !< length conversion factor (SI to model units)
    real(DP), pointer :: timeconv => NULL() !< time conversion factor (SI to model units)
    real(DP), pointer :: dmaxchg => NULL() !< maximum depth change allowed
    real(DP), pointer :: deps => NULL() !< perturbation value
    real(DP), pointer :: storage_weight => NULL() !< time weighting factor for kinematic wave approximation
    ! -- integer vectors
    integer(I4B), dimension(:), pointer, contiguous :: isfrorder => null() !< sfr reach order determined from DAG of upstream reaches
    integer(I4B), dimension(:), pointer, contiguous :: ia => null() !< CRS row pointer for SFR reaches
    integer(I4B), dimension(:), pointer, contiguous :: ja => null() !< CRS column pointers for SFR reach connections
    ! -- double precision output vectors
    real(DP), dimension(:), pointer, contiguous :: qoutflow => null() !< reach downstream flow
    real(DP), dimension(:), pointer, contiguous :: qextoutflow => null() !< reach discharge to external boundary
    real(DP), dimension(:), pointer, contiguous :: qauxcbc => null() !< aux value
    real(DP), dimension(:), pointer, contiguous :: dbuff => null() !< temporary vector
    !
    ! -- sfr budget object
    type(BudgetObjectType), pointer :: budobj => null() !< SFR budget object
    !
    ! -- sfr table objects
    type(TableType), pointer :: stagetab => null() !< reach stage table written to the listing file
    type(TableType), pointer :: couranttab => null() !< Courant number table written to the listing file
    type(TableType), pointer :: pakcsvtab => null() !< SFR package convergence table
    !
    ! -- sfr reach data
    integer(I4B), dimension(:), pointer, contiguous :: iboundpak => null() !< ibound array for SFR reaches that defines active, inactive, and constant reaches
    integer(I4B), dimension(:), pointer, contiguous :: igwfnode => null() !< groundwater node connected to SFR reaches
    integer(I4B), dimension(:), pointer, contiguous :: igwftopnode => null() !< highest active groundwater node under SFR reaches
    real(DP), dimension(:), pointer, contiguous :: length => null() !< reach length
    real(DP), dimension(:), pointer, contiguous :: width => null() !< reach width
    real(DP), dimension(:), pointer, contiguous :: strtop => null() !< reach bed top elevation
    real(DP), dimension(:), pointer, contiguous :: bthick => null() !< reach bed thickness
    real(DP), dimension(:), pointer, contiguous :: hk => null() !< vertical hydraulic conductivity of reach bed sediments
    real(DP), dimension(:), pointer, contiguous :: slope => null() !< reach slope
    integer(I4B), dimension(:), pointer, contiguous :: nconnreach => null() !< number of connections for each reach
    real(DP), dimension(:), pointer, contiguous :: ustrf => null() !< upstream flow fraction for upstream connections
    logical(LGP), dimension(:), pointer, contiguous :: bedk_set => null() !< reach has an active PERIOD BEDK override
    logical(LGP), dimension(:), pointer, contiguous :: manning_set => null() !< reach has an active PERIOD MANNING override
    logical(LGP), dimension(:), pointer, contiguous :: width_set => null() !< reach has an active PERIOD WIDTH override
    logical(LGP), dimension(:), pointer, contiguous :: ustrf_set => null() !< reach has an active PERIOD UPSTREAM_FRACTION override
    real(DP), dimension(:), pointer, contiguous :: ftotnd => null() !< total fraction of connected reaches that are not diversions
    integer(I4B), dimension(:), pointer, contiguous :: ndiv => null() !< number of diversions for each reach
    real(DP), dimension(:), pointer, contiguous :: usflow => null() !< upstream reach flow
    real(DP), dimension(:), pointer, contiguous :: dsflow => null() !< downstream reach flow
    real(DP), dimension(:), pointer, contiguous :: dsflowold => null() !< downstream reach flow for previous time step
    real(DP), dimension(:), pointer, contiguous :: usinflow => null() !< upstream reach flow for previous time step
    real(DP), dimension(:), pointer, contiguous :: usinflowold => null() !< upstream reach flow for previous time step
    real(DP), dimension(:), pointer, contiguous :: xsaus => null() !< wetted area at the upstream inflow at the end of the last solve
    real(DP), dimension(:), pointer, contiguous :: xsads => null() !< wetted area at the downstream flow at the end of the last solve
    real(DP), dimension(:), pointer, contiguous :: xsausold => null() !< wetted area at the upstream inflow for previous time step
    real(DP), dimension(:), pointer, contiguous :: xsadsold => null() !< wetted area at the downstream flow for previous time step
    real(DP), dimension(:), pointer, contiguous :: xsa => null() !< wetted area the reach storage is calculated from at the end of the last solve
    integer(I4B), dimension(:), pointer, contiguous :: ikinup => null() !< 1 if the kinematic storage term used the upstream area only (Courant number above one)
    real(DP), dimension(:), pointer, contiguous :: xsaold => null() !< wetted area at the reach stage for previous time step
    real(DP), pointer :: ats_courant => null() !< target Courant number for ATS time step submission
    integer(I4B), dimension(:), pointer, contiguous :: itvd_upstream => null() !< upstream reach index for TVD limiter (0 = headwater or confluence)
    real(DP), dimension(:), pointer, contiguous :: crmin => null() !< simulation-wide minimum Courant number per reach
    real(DP), dimension(:), pointer, contiguous :: crmax => null() !< simulation-wide maximum Courant number per reach
    real(DP), dimension(:), pointer, contiguous :: crsum => null() !< simulation-wide sum of Courant numbers per reach
    integer(I4B), dimension(:), pointer, contiguous :: crcnt => null() !< simulation-wide count of non-zero Courant evaluations per reach
    real(DP), dimension(:), pointer, contiguous :: depth => null() !< reach depth
    real(DP), dimension(:), pointer, contiguous :: stage => null() !< reach stage
    real(DP), dimension(:), pointer, contiguous :: stageold => null() !< reach stage for last timestep
    real(DP), dimension(:), pointer, contiguous :: gwflow => null() !< flow from groundwater to reach
    real(DP), dimension(:), pointer, contiguous :: simevap => null() !< simulated reach evaporation
    real(DP), dimension(:), pointer, contiguous :: simrunoff => null() !< simulated reach runoff
    real(DP), dimension(:), pointer, contiguous :: stage0 => null() !< previous reach stage iterate
    real(DP), dimension(:), pointer, contiguous :: usflow0 => null() !< previous upstream reach flow iterate
    real(DP), dimension(:), pointer, contiguous :: storage => null() !< previous upstream reach flow iterate
    ! -- cross-section data
    integer(I4B), pointer :: ncrossptstot => null() !< total number of cross-section points
    integer(I4B), dimension(:), pointer, contiguous :: ncrosspts => null() !< number of cross-section points for each reach
    integer(I4B), dimension(:), pointer, contiguous :: iacross => null() !< pointers to cross-section data for each reach
    real(DP), dimension(:), pointer, contiguous :: station => null() !< cross-section station (x-position) data
    real(DP), dimension(:), pointer, contiguous :: xsheight => null() !< cross-section height data
    real(DP), dimension(:), pointer, contiguous :: xsrough => null() !< cross-section roughness data
    ! -- connection data
    integer(I4B), dimension(:), pointer, contiguous :: idir => null() !< reach connection direction
    integer(I4B), dimension(:), pointer, contiguous :: idiv => null() !< reach connection diversion number
    real(DP), dimension(:), pointer, contiguous :: qconn => null() !< reach connection flow
    ! -- boundary data
    real(DP), dimension(:), pointer, contiguous :: rough => null() !< reach Manning's roughness coefficient (SI units)
    real(DP), dimension(:), pointer, contiguous :: rain => null() !< reach rainfall
    real(DP), dimension(:), pointer, contiguous :: evap => null() !< reach potential evaporation
    real(DP), dimension(:), pointer, contiguous :: inflow => null() !< reach upstream inflow
    real(DP), dimension(:), pointer, contiguous :: runoff => null() !< reach maximum runoff
    real(DP), dimension(:), pointer, contiguous :: sstage => null() !< reach specified stage
    ! -- diversion data
    integer(I4B), dimension(:), pointer, contiguous :: iadiv => null() !< row pointer for reach diversions
    integer(I4B), dimension(:), pointer, contiguous :: divreach => null() !< diversion reach
    character(len=10), dimension(:), pointer, contiguous :: divcprior => null() !< diversion rule
    real(DP), dimension(:), pointer, contiguous :: divflow => null() !< specified diversion flow value
    real(DP), dimension(:), pointer, contiguous :: divq => null() !< simulated diversion flow
    !
    ! -- density variables
    integer(I4B), pointer :: idense !< flag indicating if density corrections are active
    real(DP), dimension(:, :), pointer, contiguous :: denseterms => null() !< density terms
    !
    ! -- viscosity variables
    real(DP), dimension(:, :), pointer, contiguous :: viscratios => null() !< viscosity ratios (1: sfr vsc ratio; 2: gwf vsc ratio)
    !
    ! -- input context data pointers (PACKAGEDATA + PERIOD arrays)
    type(SfrInputType) :: input
    !
    ! -- type bound procedures
  contains
    procedure :: sfr_allocate_scalars
    procedure :: sfr_allocate_arrays
    procedure :: sfr_checkin_deprecated_names
    procedure :: source_options => sfr_source_options
    procedure :: source_dimensions => sfr_source_dimensions

    ! procedure :: set_pointers => sfr_set_pointers
    procedure :: bnd_ar => sfr_ar
    procedure :: bnd_rp => sfr_rp
    procedure :: bnd_ad => sfr_ad
    procedure :: bnd_cf => sfr_cf
    procedure :: bnd_fc => sfr_fc
    procedure :: bnd_fn => sfr_fn
    procedure :: bnd_cc => sfr_cc
    procedure :: bnd_cq => sfr_cq
    procedure :: bnd_ot_package_flows => sfr_ot_package_flows
    procedure :: bnd_ot_dv => sfr_ot_dv
    procedure :: bnd_ot_bdsummary => sfr_ot_bdsummary
    procedure :: bnd_dt => sfr_dt
    procedure :: bnd_fp => sfr_fp
    procedure :: bnd_da => sfr_da
    procedure :: define_listlabel
    ! -- methods for observations
    procedure, public :: bnd_obs_supported => sfr_obs_supported
    procedure, public :: bnd_df_obs => sfr_df_obs
    procedure, public :: bnd_rp_obs => sfr_rp_obs
    procedure, public :: bnd_bd_obs => sfr_bd_obs
    ! -- private procedures

    procedure, private :: sfr_solve
    procedure, private :: sfr_calc_celerity
    procedure, private :: sfr_precompute_tvd
    procedure, private :: sfr_update_flows
    procedure, private :: sfr_calc_cond
    procedure, private :: sfr_calc_qman
    ! -- geometry
    procedure, private :: calc_area_wet
    procedure, private :: calc_perimeter_wet
    procedure, private :: calc_surface_area
    procedure, private :: calc_surface_area_wet
    procedure, private :: calc_top_width_wet
    ! -- input context sourcing
    procedure, private :: sfr_source_packagedata
    procedure, private :: sfr_source_crosssections
    procedure, private :: sfr_source_connectiondata
    procedure, private :: sfr_source_diversions
    procedure, private :: sfr_source_initialstages
    ! -- calculations
    procedure, private :: sfr_calc_reach_depth
    ! -- error checking
    procedure, private :: sfr_check_conversion
    procedure, private :: sfr_check_storage_weight
    procedure, private :: sfr_check_reaches
    procedure, private :: sfr_check_connections
    procedure, private :: sfr_check_diversions
    procedure, private :: sfr_check_initialstages
    procedure, private :: sfr_check_ustrf
    procedure, private :: sfr_set_period_value
    procedure, private :: sfr_set_width
    procedure, private :: sfr_update_widths
    ! -- budget
    procedure, private :: sfr_setup_budobj
    procedure, private :: sfr_fill_budobj
    procedure :: bnd_fill_budobj => sfr_fill_budobj
    procedure :: bnd_cf_args => sfr_cf_args
    ! -- table
    procedure, private :: sfr_setup_tableobj
    ! -- density
    procedure :: sfr_activate_density
    ! -- viscosity
    procedure :: sfr_activate_viscosity
    procedure, private :: sfr_args
  end type SfrType

  interface
    subroutine sfr_rs_solve(a, n, h, update, hcof, rhs) &
      bind(C, name='sfr_rs_solve')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: n, update
      real(c_double), value :: h
      real(c_double), intent(inout) :: hcof, rhs
    end subroutine sfr_rs_solve
    subroutine sfr_rs_update_flows(a, n, qd, qgwf) &
      bind(C, name='sfr_rs_update_flows')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: n
      real(c_double), value :: qd, qgwf
    end subroutine sfr_rs_update_flows
    function sfr_rs_calc_qman(a, n, depth) result(q) &
      bind(C, name='sfr_rs_calc_qman')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: n
      real(c_double), value :: depth
      real(c_double) :: q
    end function sfr_rs_calc_qman
    function sfr_rs_calc_cond(a, n, depth, hsfr, h_temp) result(cond) &
      bind(C, name='sfr_rs_calc_cond')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: n
      real(c_double), value :: depth, hsfr, h_temp
      real(c_double) :: cond
    end function sfr_rs_calc_cond
    function sfr_rs_calc_reach_depth(a, n, q) result(d) &
      bind(C, name='sfr_rs_calc_reach_depth')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: n
      real(c_double), value :: q
      real(c_double) :: d
    end function sfr_rs_calc_reach_depth
    function sfr_rs_calc_celerity(a, n, q) result(c) &
      bind(C, name='sfr_rs_calc_celerity')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: n
      real(c_double), value :: q
      real(c_double) :: c
    end function sfr_rs_calc_celerity
    function sfr_rs_geometry(a, what, n, depth) result(v) &
      bind(C, name='sfr_rs_geometry')
      import :: SfrArgsType, c_int, c_double
      type(SfrArgsType), intent(in) :: a
      integer(c_int), value :: what, n
      real(c_double), value :: depth
      real(c_double) :: v
    end function sfr_rs_geometry
  end interface

contains

  !> @brief Create a new package object
  !!
  !!  Create a new SFR Package object
  !<
  subroutine sfr_create(packobj, id, ibcnum, inunit, iout, namemodel, pakname, &
                        mempath)
    ! -- modules
    use MemoryHelperModule, only: create_mem_path
    ! -- dummy
    class(BndType), pointer :: packobj !< pointer to default package type
    integer(I4B), intent(in) :: id !< package id
    integer(I4B), intent(in) :: ibcnum !< boundary condition number
    integer(I4B), intent(in) :: inunit !< unit number of SFR package input file
    integer(I4B), intent(in) :: iout !< unit number of model listing file
    character(len=*), intent(in) :: namemodel !< model name
    character(len=*), intent(in) :: pakname !< package name
    character(len=*), intent(in) :: mempath !< input mempath
    ! -- local
    type(SfrType), pointer :: sfrobj
    !
    ! -- allocate the object and assign values to object variables
    allocate (sfrobj)
    packobj => sfrobj
    !
    ! -- create name and memory path
    call packobj%set_names(ibcnum, namemodel, pakname, ftype, mempath)
    packobj%text = text
    !
    ! -- allocate scalars
    call sfrobj%sfr_allocate_scalars()
    !
    ! -- initialize package
    call packobj%pack_initialize()

    packobj%inunit = inunit
    packobj%iout = iout
    packobj%id = id
    packobj%ibcnum = ibcnum
    packobj%ncolbnd = 4
    packobj%iscloc = 0 ! not supported
    packobj%isadvpak = 1
    packobj%ictMemPath = create_mem_path(namemodel, 'NPF')
  end subroutine sfr_create

  !> @brief Allocate scalars
  !!
  !! Allocate and initialize scalars for the SFR package. The base model
  !! allocate scalars method is also called.
  !<
  subroutine sfr_allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    use MemoryHelperModule, only: create_mem_path
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    !
    ! -- call standard BndExtType allocate scalars
    call this%BndExtType%allocate_scalars()
    !
    ! -- allocate the object and assign values to object variables
    call mem_allocate(this%istorage, 'ISTORAGE', this%memoryPath)
    call mem_allocate(this%iprhed, 'IPRHED', this%memoryPath)
    call mem_allocate(this%istageout, 'ISTAGEOUT', this%memoryPath)
    call mem_allocate(this%ibudgetout, 'IBUDGETOUT', this%memoryPath)
    call mem_allocate(this%ibudcsv, 'IBUDCSV', this%memoryPath)
    call mem_allocate(this%ipakcsv, 'IPAKCSV', this%memoryPath)
    call mem_allocate(this%idiversions, 'IDIVERSIONS', this%memoryPath)
    call mem_allocate(this%maxsfrpicard, 'MAXSFRPICARD', this%memoryPath)
    call mem_allocate(this%maxsfrit, 'MAXSFRIT', this%memoryPath)
    call mem_allocate(this%bditems, 'BDITEMS', this%memoryPath)
    call mem_allocate(this%cbcauxitems, 'CBCAUXITEMS', this%memoryPath)
    call mem_allocate(this%unitconv, 'UNITCONV', this%memoryPath)
    call mem_allocate(this%lengthconv, 'LENGTHCONV', this%memoryPath)
    call mem_allocate(this%timeconv, 'TIMECONV', this%memoryPath)
    call mem_allocate(this%dmaxchg, 'DMAXCHG', this%memoryPath)
    call mem_allocate(this%deps, 'DEPS', this%memoryPath)
    call mem_allocate(this%storage_weight, 'STORAGE_WEIGHT', this%memoryPath)
    call mem_allocate(this%ats_courant, 'ATS_COURANT', this%memoryPath)
    call mem_allocate(this%nconn, 'NCONN', this%memoryPath)
    call mem_allocate(this%icheck, 'ICHECK', this%memoryPath)
    call mem_allocate(this%iconvchk, 'ICONVCHK', this%memoryPath)
    call mem_allocate(this%idense, 'IDENSE', this%memoryPath)
    call mem_allocate(this%ianynone, 'IANYNONE', this%memoryPath)
    call mem_allocate(this%ncrossptstot, 'NCROSSPTSTOT', this%memoryPath)
    !
    ! -- set pointer to gwf iss
    call mem_setptr(this%gwfiss, 'ISS', create_mem_path(this%name_model))
    !
    ! -- Set values
    this%istorage = 0
    this%iprhed = 0
    this%istageout = 0
    this%ibudgetout = 0
    this%ibudcsv = 0
    this%ipakcsv = 0
    this%idiversions = 0
    this%maxsfrpicard = 100
    this%maxsfrit = MAXADPIT
    this%bditems = 8
    this%cbcauxitems = 1
    this%unitconv = DONE
    this%lengthconv = DNODATA
    this%timeconv = DNODATA
    this%dmaxchg = DEM5
    this%deps = DP999 * this%dmaxchg
    this%storage_weight = DNODATA
    this%ats_courant = DNODATA
    this%nconn = 0
    this%icheck = 1
    this%iconvchk = 1
    this%idense = 0
    this%ivsc = 0
    this%ianynone = 0
    this%ncrossptstot = 0
  end subroutine sfr_allocate_scalars

  !> @brief Allocate arrays
  !!
  !! Allocate and initialize array for the SFR package.
  !<
  subroutine sfr_allocate_arrays(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: i
    !
    ! -- allocate character array for budget text
    allocate (this%csfrbudget(this%bditems))
    call mem_allocate(this%sfrname, LENBOUNDNAME, this%maxbound, &
                      'SFRNAME', this%memoryPath)
    !
    ! -- variables originally in SfrDataType
    call mem_allocate(this%iboundpak, this%maxbound, 'IBOUNDPAK', &
                      this%memoryPath)
    call mem_allocate(this%igwfnode, this%maxbound, 'IGWFNODE', this%memoryPath)
    call mem_allocate(this%igwftopnode, this%maxbound, 'IGWFTOPNODE', &
                      this%memoryPath)
    call mem_allocate(this%length, this%maxbound, 'LENGTH', this%memoryPath)
    call mem_allocate(this%width, this%maxbound, 'WIDTH', this%memoryPath)
    call mem_allocate(this%strtop, this%maxbound, 'STRTOP', this%memoryPath)
    call mem_allocate(this%bthick, this%maxbound, 'BTHICK', this%memoryPath)
    call mem_allocate(this%slope, this%maxbound, 'SLOPE', this%memoryPath)
    call mem_allocate(this%nconnreach, this%maxbound, 'NCONNREACH', &
                      this%memoryPath)
    call mem_allocate(this%bedk_set, this%maxbound, 'BEDK_SET', this%memoryPath)
    call mem_allocate(this%manning_set, this%maxbound, 'MANNING_SET', &
                      this%memoryPath)
    call mem_allocate(this%ustrf_set, this%maxbound, 'USTRF_SET', &
                      this%memoryPath)
    call mem_allocate(this%width_set, this%maxbound, 'WIDTH_SET', &
                      this%memoryPath)
    this%bedk_set = .false.
    this%manning_set = .false.
    this%ustrf_set = .false.
    call mem_allocate(this%ftotnd, this%maxbound, 'FTOTND', this%memoryPath)
    call mem_allocate(this%ndiv, this%maxbound, 'NDIV', this%memoryPath)
    call mem_allocate(this%usflow, this%maxbound, 'USFLOW', this%memoryPath)
    call mem_allocate(this%dsflow, this%maxbound, 'DSFLOW', this%memoryPath)
    call mem_allocate(this%depth, this%maxbound, 'DEPTH', this%memoryPath)
    call mem_allocate(this%stage, this%maxbound, 'STAGE', this%memoryPath)
    call mem_allocate(this%gwflow, this%maxbound, 'GWFLOW', this%memoryPath)
    call mem_allocate(this%simevap, this%maxbound, 'SIMEVAP', this%memoryPath)
    call mem_allocate(this%simrunoff, this%maxbound, 'SIMRUNOFF', &
                      this%memoryPath)
    call mem_allocate(this%stage0, this%maxbound, 'STAGE0', this%memoryPath)
    call mem_allocate(this%usflow0, this%maxbound, 'USFLOW0', this%memoryPath)
    !
    ! -- stage, usflow, inflow, and dsflow for previous timestep
    if (this%istorage == 1) then
      call mem_allocate(this%stageold, this%maxbound, 'STAGEOLD', &
                        this%memoryPath)
      call mem_allocate(this%usinflow, this%maxbound, 'USINFLOW', &
                        this%memoryPath)
      call mem_allocate(this%usinflowold, this%maxbound, 'USINFLOWOLD', &
                        this%memoryPath)
      call mem_allocate(this%dsflowold, this%maxbound, 'DSFLOWOLD', &
                        this%memoryPath)
      call mem_allocate(this%xsaus, this%maxbound, 'XSAUS', this%memoryPath)
      call mem_allocate(this%xsads, this%maxbound, 'XSADS', this%memoryPath)
      call mem_allocate(this%xsausold, this%maxbound, 'XSAUSOLD', &
                        this%memoryPath)
      call mem_allocate(this%xsadsold, this%maxbound, 'XSADSOLD', &
                        this%memoryPath)
      call mem_allocate(this%xsa, this%maxbound, 'XSA', this%memoryPath)
      call mem_allocate(this%ikinup, this%maxbound, 'IKINUP', this%memoryPath)
      call mem_allocate(this%xsaold, this%maxbound, 'XSAOLD', this%memoryPath)
      call mem_allocate(this%storage, this%maxbound, 'STORAGE', &
                        this%memoryPath)
      call mem_allocate(this%crmin, this%maxbound, 'CRMIN', this%memoryPath)
      call mem_allocate(this%crmax, this%maxbound, 'CRMAX', this%memoryPath)
      call mem_allocate(this%crsum, this%maxbound, 'CRSUM', this%memoryPath)
      call mem_allocate(this%crcnt, this%maxbound, 'CRCNT', this%memoryPath)
      if (this%ats_courant /= DNODATA) then
        call mem_allocate(this%itvd_upstream, this%maxbound, &
                          'ITVD_UPSTREAM', this%memoryPath)
      else
        call mem_allocate(this%itvd_upstream, 0, 'ITVD_UPSTREAM', this%memoryPath)
      end if
    end if
    !
    ! -- reach order and connection data
    call mem_allocate(this%isfrorder, this%maxbound, 'ISFRORDER', &
                      this%memoryPath)
    call mem_allocate(this%ia, this%maxbound + 1, 'IA', this%memoryPath)
    call mem_allocate(this%ja, 0, 'JA', this%memoryPath)
    call mem_allocate(this%idir, 0, 'IDIR', this%memoryPath)
    call mem_allocate(this%idiv, 0, 'IDIV', this%memoryPath)
    call mem_allocate(this%qconn, 0, 'QCONN', this%memoryPath)
    !
    ! -- alias into the input context's permanent, feature-indexed arrays
    ! (allocated and DZERO-initialized by the loader)
    call mem_setptr(this%rain, 'RAINFALL', this%input_mempath)
    call mem_setptr(this%evap, 'EVAPORATION', this%input_mempath)
    call mem_setptr(this%inflow, 'INFLOW', this%input_mempath)
    call mem_setptr(this%runoff, 'RUNOFF', this%input_mempath)
    call mem_setptr(this%sstage, 'STAGE', this%input_mempath)
    call mem_setptr(this%hk, 'BEDK', this%input_mempath)
    call mem_setptr(this%rough, 'MANNING', this%input_mempath)
    call mem_setptr(this%ustrf, 'UPSTREAM_FRAC', this%input_mempath)
    !
    !
    ! -- diversion variables
    call mem_allocate(this%iadiv, this%maxbound + 1, 'IADIV', this%memoryPath)
    call mem_allocate(this%divreach, 0, 'DIVREACH', this%memoryPath)
    call mem_allocate(this%divq, 0, 'DIVQ', this%memoryPath)
    !
    ! -- cross-section data
    call mem_allocate(this%ncrosspts, this%maxbound, 'NCROSSPTS', &
                      this%memoryPath)
    call mem_allocate(this%iacross, this%maxbound + 1, 'IACROSS', &
                      this%memoryPath)
    call mem_allocate(this%station, this%ncrossptstot, 'STATION', &
                      this%memoryPath)
    call mem_allocate(this%xsheight, this%ncrossptstot, 'XSHEIGHT', &
                      this%memoryPath)
    call mem_allocate(this%xsrough, this%ncrossptstot, 'XSROUGH', &
                      this%memoryPath)
    !
    ! -- initialize variables
    this%iacross(1) = 0
    do i = 1, this%maxbound
      this%iboundpak(i) = 1
      this%igwfnode(i) = 0
      this%igwftopnode(i) = 0
      this%length(i) = DZERO
      this%width(i) = DZERO
      this%width_set(i) = .false.
      this%strtop(i) = DZERO
      this%bthick(i) = DZERO
      this%hk(i) = DZERO
      this%slope(i) = DZERO
      this%nconnreach(i) = 0
      this%ustrf(i) = DZERO
      this%ftotnd(i) = DZERO
      this%ndiv(i) = 0
      this%usflow(i) = DZERO
      this%dsflow(i) = DZERO
      this%depth(i) = DZERO
      this%stage(i) = DZERO
      this%gwflow(i) = DZERO
      this%simevap(i) = DZERO
      this%simrunoff(i) = DZERO
      this%stage0(i) = DZERO
      this%usflow0(i) = DZERO
      !
      ! -- stage
      if (this%istorage == 1) then
        this%stageold(i) = DZERO
        this%usinflow(i) = DZERO
        this%usinflowold(i) = DZERO
        this%dsflowold(i) = DZERO
        this%xsaus(i) = DZERO
        this%xsads(i) = DZERO
        this%xsausold(i) = DZERO
        this%xsadsold(i) = DZERO
        this%xsa(i) = DZERO
        this%ikinup(i) = 0
        this%xsaold(i) = DZERO
        this%storage(i) = DZERO
        this%crmin(i) = DEP20
        this%crmax(i) = -DEP20
        this%crsum(i) = DZERO
        this%crcnt(i) = 0
        if (this%ats_courant /= DNODATA) then
          this%itvd_upstream(i) = 0
        end if
      end if
      !
      ! -- boundary data
      this%rough(i) = DZERO
      !
      !
      ! -- cross-section data
      this%ncrosspts(i) = 0
      this%iacross(i + 1) = 0
    end do
    !
    ! -- initialize additional cross-section data
    do i = 1, this%ncrossptstot
      this%station(i) = DZERO
      this%xsheight(i) = DZERO
      this%xsrough(i) = DZERO
    end do
    !
    !-- fill csfrbudget
    this%csfrbudget(1) = '        RAINFALL'
    this%csfrbudget(2) = '     EVAPORATION'
    this%csfrbudget(3) = '          RUNOFF'
    this%csfrbudget(4) = '      EXT-INFLOW'
    this%csfrbudget(5) = '             GWF'
    this%csfrbudget(6) = '     EXT-OUTFLOW'
    this%csfrbudget(7) = '        FROM-MVR'
    this%csfrbudget(8) = '          TO-MVR'
    !
    ! -- allocate and initialize budget output data
    call mem_allocate(this%qoutflow, this%maxbound, 'QOUTFLOW', this%memoryPath)
    call mem_allocate(this%qextoutflow, this%maxbound, 'QEXTOUTFLOW', &
                      this%memoryPath)
    do i = 1, this%maxbound
      this%qoutflow(i) = DZERO
      this%qextoutflow(i) = DZERO
    end do
    !
    ! -- allocate and initialize dbuff
    if (this%istageout > 0) then
      call mem_allocate(this%dbuff, this%maxbound, 'DBUFF', this%memoryPath)
      do i = 1, this%maxbound
        this%dbuff(i) = DZERO
      end do
    else
      call mem_allocate(this%dbuff, 0, 'DBUFF', this%memoryPath)
    end if
    !
    ! -- allocate character array for budget text
    allocate (this%cauxcbc(this%cbcauxitems))
    !
    ! -- allocate and initialize qauxcbc
    call mem_allocate(this%qauxcbc, this%cbcauxitems, 'QAUXCBC', &
                      this%memoryPath)
    do i = 1, this%cbcauxitems
      this%qauxcbc(i) = DZERO
    end do
    !
    ! -- fill cauxcbc
    this%cauxcbc(1) = 'FLOW-AREA       '
    !
    ! -- allocate denseterms to size 0
    call mem_allocate(this%denseterms, 3, 0, 'DENSETERMS', this%memoryPath)
    !
    ! -- allocate viscratios to size 0
    call mem_allocate(this%viscratios, 2, 0, 'VISCRATIOS', this%memoryPath)
  end subroutine sfr_allocate_arrays

  !> @brief Alias deprecated SFR variable names to their current storage
  !!
  !! IDM integration moved several reach variables into the input context,
  !! renaming some. These aliases share memory with the relocated variables so
  !! that programs addressing them through the API by their old package-path
  !! names continue to resolve; each use is reported as deprecated. DIVFLOW is
  !! only set from the input context when diversions are present; otherwise an
  !! empty DIVFLOW is allocated at the package path, as before IDM integration.
  !<
  subroutine sfr_checkin_deprecated_names(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr, get_isize
    use MemoryAliasModule, only: mem_alias_deprecated
    ! -- dummy
    class(SfrType), intent(inout) :: this
    ! -- local
    real(DP), dimension(:, :), pointer, contiguous :: aux => null()
    integer(I4B) :: isize
    ! -- code
    !
    ! -- reach auxiliary values, present (possibly empty) in the input context
    call get_isize('AUX', this%input_mempath, isize)
    if (isize >= 0) then
      call mem_setptr(aux, 'AUX', this%input_mempath)
      call mem_alias_deprecated(aux, 'RAUXVAR', this%memoryPath, &
                                'AUX', this%input_mempath, '6.8.2')
    end if
    !
    ! -- diversion flows
    if (associated(this%divflow)) then
      call mem_alias_deprecated(this%divflow, 'DIVFLOW', this%memoryPath, &
                                'DIVFLOW', this%input_mempath, '6.8.2')
    else
      call mem_allocate(this%divflow, 0, 'DIVFLOW', this%memoryPath)
    end if
    !
    call mem_alias_deprecated(this%rain, 'RAIN', this%memoryPath, &
                              'RAINFALL', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%evap, 'EVAP', this%memoryPath, &
                              'EVAPORATION', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%inflow, 'INFLOW', this%memoryPath, &
                              'INFLOW', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%runoff, 'RUNOFF', this%memoryPath, &
                              'RUNOFF', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%sstage, 'SSTAGE', this%memoryPath, &
                              'STAGE', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%hk, 'HK', this%memoryPath, &
                              'BEDK', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%rough, 'ROUGH', this%memoryPath, &
                              'MANNING', this%input_mempath, '6.8.2')
    call mem_alias_deprecated(this%ustrf, 'USTRF', this%memoryPath, &
                              'UPSTREAM_FRAC', this%input_mempath, '6.8.2')
  end subroutine sfr_checkin_deprecated_names

  !> @brief Source OPTIONS from input context
  !<
  subroutine sfr_source_options(this)
    ! -- modules
    use MemoryManagerModule, only: get_isize
    use MemoryManagerExtModule, only: mem_set_value
    use InputOutputModule, only: GetUnit, assign_iounit, openfile
    use OpenSpecModule, only: access, form
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    character(len=LINELENGTH) :: fname
    logical(LGP) :: found
    ! -- formats
    character(len=*), parameter :: fmtpicard = &
      &"(4x, 'MAXIMUM SFR PICARD ITERATION VALUE (',i0,') SPECIFIED.')"
    character(len=*), parameter :: fmtiter = &
      &"(4x, 'MAXIMUM SFR ITERATION VALUE (',i0,') SPECIFIED.')"
    character(len=*), parameter :: fmtdmaxchg = &
      &"(4x, 'MAXIMUM DEPTH CHANGE VALUE (',g0,') SPECIFIED.')"
    character(len=*), parameter :: fmtlengthconv = &
      &"(4x, 'LENGTH CONVERSION VALUE (',g0,') SPECIFIED.')"
    character(len=*), parameter :: fmttimeconv = &
      &"(4x, 'TIME CONVERSION VALUE (',g0,') SPECIFIED.')"
    character(len=*), parameter :: fmtstoweight = &
      &"(4x, 'KINEMATIC STORAGE WEIGHT (',g0,') SPECIFIED.')"
    character(len=*), parameter :: fmtsfrbin = &
      "(4x, 'SFR ', 1x, a, 1x, ' WILL BE SAVED TO FILE: ', a, /4x, &
      &'OPENED ON UNIT: ', I0)"
    integer(I4B) :: isize
    !
    ! -- source base BndExtType options (NAUX, BOUNDNAMES, PRINT_INPUT, etc.)
    call this%BndExtType%source_options()
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' OPTIONS'
    !
    ! -- STORAGE
    call mem_set_value(this%istorage, 'STORAGE', this%input_mempath, found)
    if (found) then
      write (this%iout, '(4x,a)') trim(adjustl(this%text))// &
        ' REACH STORAGE IS ACTIVE.'
    end if
    !
    ! -- ATS_COURANT
    call mem_set_value(this%ats_courant, 'ATS_COURANT', &
                       this%input_mempath, found)
    if (found) then
      if (this%ats_courant <= DZERO) then
        write (errmsg, '(a,g0,a)') &
          "ATS_COURANT SPECIFIED TO BE '", this%ats_courant, &
          "' BUT MUST BE GREATER THAN ZERO"
        call store_error(errmsg)
        call store_error_filename(this%input_fname)
      else
        write (this%iout, '(4x,a,1pg15.6)') &
          'TARGET COURANT NUMBER FOR ADAPTIVE TIME STEPS: ', &
          this%ats_courant
      end if
    end if
    !
    ! -- PRINT_STAGE
    call mem_set_value(this%iprhed, 'PRINT_STAGE', this%input_mempath, found)
    if (found) then
      write (this%iout, '(4x,a)') trim(adjustl(this%text))// &
        ' STAGES WILL BE PRINTED TO LISTING FILE.'
    end if
    !
    ! -- STAGEFILE
    call mem_set_value(fname, 'STAGEFILE', this%input_mempath, found)
    if (found) then
      this%istageout = GetUnit()
      call openfile(this%istageout, this%iout, fname, 'DATA(BINARY)', &
                    form, access, 'REPLACE', MNORMAL, &
                    rust_opt=.true.)
      write (this%iout, fmtsfrbin) 'STAGE', trim(fname), this%istageout
    end if
    !
    ! -- BUDGETFILE
    call mem_set_value(fname, 'BUDGETFILE', this%input_mempath, found)
    if (found) then
      call assign_iounit(this%ibudgetout, this%inunit, 'BUDGET fileout')
      call openfile(this%ibudgetout, this%iout, fname, 'DATA(BINARY)', &
                    form, access, 'REPLACE', MNORMAL, &
                    rust_opt=.true.)
      write (this%iout, fmtsfrbin) 'BUDGET', trim(fname), this%ibudgetout
    end if
    !
    ! -- BUDGETCSVFILE
    call mem_set_value(fname, 'BUDGETCSVFILE', this%input_mempath, found)
    if (found) then
      call assign_iounit(this%ibudcsv, this%inunit, 'BUDGETCSV fileout')
      call openfile(this%ibudcsv, this%iout, fname, 'CSV', &
                    filstat_opt='REPLACE')
      write (this%iout, fmtsfrbin) 'BUDGET CSV', trim(fname), this%ibudcsv
    end if
    !
    ! -- PACKAGE_CONVERGENCE_FILENAME (mf6internal: pkgconvfname)
    call mem_set_value(fname, 'PKGCONVFNAME', this%input_mempath, found)
    if (found) then
      this%ipakcsv = GetUnit()
      call openfile(this%ipakcsv, this%iout, fname, 'CSV', &
                    filstat_opt='REPLACE', mode_opt=MNORMAL)
      write (this%iout, fmtsfrbin) 'PACKAGE_CONVERGENCE', trim(fname), &
        this%ipakcsv
    end if
    !
    ! -- MOVER
    call mem_set_value(this%imover, 'MOVER', this%input_mempath, found)
    if (found) then
      write (this%iout, '(4x,A)') 'MOVER OPTION ENABLED'
    end if
    !
    ! -- MAXIMUM_PICARD_ITERATIONS (mf6internal: maxsfrpicard)
    call mem_set_value(this%maxsfrpicard, 'MAXSFRPICARD', &
                       this%input_mempath, found)
    if (found) write (this%iout, fmtpicard) this%maxsfrpicard
    !
    ! -- MAXIMUM_ITERATIONS (mf6internal: maxsfrit)
    call mem_set_value(this%maxsfrit, 'MAXSFRIT', &
                       this%input_mempath, found)
    if (found) write (this%iout, fmtiter) this%maxsfrit
    !
    ! -- MAXIMUM_DEPTH_CHANGE (mf6internal: dmaxchg)
    call mem_set_value(this%dmaxchg, 'DMAXCHG', &
                       this%input_mempath, found)
    if (found) then
      this%deps = DP999 * this%dmaxchg
      write (this%iout, fmtdmaxchg) this%dmaxchg
    end if
    !
    ! -- LENGTH_CONVERSION (mf6internal: lengthconv)
    call mem_set_value(this%lengthconv, 'LENGTHCONV', &
                       this%input_mempath, found)
    if (found) write (this%iout, fmtlengthconv) this%lengthconv
    !
    ! -- TIME_CONVERSION
    call mem_set_value(this%timeconv, 'TIME_CONVERSION', &
                       this%input_mempath, found)
    if (found) write (this%iout, fmttimeconv) this%timeconv
    !
    ! -- UNIT_CONVERSION (deprecated)
    call mem_set_value(this%unitconv, 'UNIT_CONVERSION', &
                       this%input_mempath, found)
    if (found) then
      write (warnmsg, '(a)') 'SETTING UNIT_CONVERSION DIRECTLY'
      call deprecation_warning('OPTIONS', 'UNIT_CONVERSION', '6.4.2', &
                               warnmsg, this%inunit)
    end if
    !
    ! -- DEV_STORAGE_WEIGHT (mf6internal: storage_weight)
    call mem_set_value(this%storage_weight, 'STORAGE_WEIGHT', &
                       this%input_mempath, found)
    if (found) then
      if (this%storage_weight < DHALF .or. this%storage_weight > DONE) then
        write (errmsg, '(a,g0,a)') &
          "STORAGE_WEIGHT SPECIFIED TO BE '", this%storage_weight, &
          "' BUT CANNOT BE LESS THAN 0.5 OR GREATER THAN 1.0"
        call store_error(errmsg)
        call store_error_filename(this%input_fname)
      else
        write (this%iout, fmtstoweight) this%storage_weight
      end if
    end if
    !
    ! -- DEV_NO_CHECK (mf6internal: icheck)
    call get_isize('ICHECK', this%input_mempath, isize)
    if (isize > 0) then
      this%icheck = 0
      write (this%iout, '(4x,a)') &
        'REACH GEOMETRY AND PARAMETER CHECKS WILL NOT BE MADE'
    end if
    !
    ! -- DEV_NO_FINAL_CHECK (mf6internal: iconvchk)
    call get_isize('ICONVCHK', this%input_mempath, isize)
    if (isize > 0) then
      this%iconvchk = 0
      write (this%iout, '(4x,a)') &
        'A FINAL CONVERGENCE CHECK OF THE CHANGE IN STREAM FLOW ROUTING '// &
        'STAGES AND FLOWS WILL NOT BE MADE'
    end if
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' OPTIONS'
  end subroutine sfr_source_options

  !> @brief Source DIMENSIONS block from input context and load static data
  !<
  subroutine sfr_source_dimensions(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    logical(LGP) :: found
    !
    ! -- initialize dimensions to 0
    this%maxbound = 0
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' DIMENSIONS'
    !
    ! -- source NREACHES
    call mem_set_value(this%maxbound, 'MAXBOUND', this%input_mempath, found, &
                       release=.false.)
    if (found) then
      write (this%iout, '(4x,a,i0)') 'NREACHES = ', this%maxbound
    end if
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' DIMENSIONS'
    !
    if (this%maxbound < 1) then
      write (errmsg, '(a)') &
        'NREACHES was not specified or was specified incorrectly.'
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- set npakeq (SFR adds no extra equations)
    this%npakeq = 0
    !
    ! -- define the default label
    call this%define_listlabel()
    !
    ! -- define default cross-section data size
    this%ncrossptstot = this%maxbound
    !
    ! -- allocate arrays
    call this%sfr_allocate_arrays()
    !
    ! -- source packagedata
    call this%sfr_source_packagedata()
    !
    ! -- source crosssections
    call this%sfr_source_crosssections()
    !
    ! -- source connectiondata
    call this%sfr_source_connectiondata()
    !
    ! -- source diversions
    call this%sfr_source_diversions()
    !
    ! -- alias deprecated variable names
    call this%sfr_checkin_deprecated_names()
    !
    ! -- source initialstages
    call this%sfr_source_initialstages()
    !
    ! -- setup the budget object
    call this%sfr_setup_budobj()
    !
    ! -- setup the stage table object
    call this%sfr_setup_tableobj()
  end subroutine sfr_source_dimensions

  !> @brief Source PACKAGEDATA block from input context
  !<
  subroutine sfr_source_packagedata(this)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr
    use CharacterStringModule, only: CharacterStringType
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: i, n, nconzero
    integer(I4B) :: ipos
    character(len=10) :: cnum
    character(len=LENBOUNDNAME) :: bndName
    character(len=LINELENGTH) :: cellid_str
    integer(I4B), allocatable :: nboundchk(:)
    integer(I4B), dimension(:), pointer, contiguous :: ifno => null()
    integer(I4B), dimension(:, :), pointer, contiguous :: cellid => null()
    real(DP), dimension(:), pointer, contiguous :: rlen => null()
    real(DP), dimension(:), pointer, contiguous :: rgrd => null()
    real(DP), dimension(:), pointer, contiguous :: rtp => null()
    real(DP), dimension(:), pointer, contiguous :: rbth => null()
    integer(I4B), dimension(:), pointer, contiguous :: ncon => null()
    integer(I4B), dimension(:), pointer, contiguous :: ndv => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      boundname => null()
    integer(I4B), dimension(:, :), pointer, contiguous :: tslink => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      tslinkvars => null()
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' PACKAGEDATA'
    !
    ! -- get input context PACKAGEDATA column arrays
    call mem_setptr(ifno, 'PACKAGEDATA_IFNO', this%input_mempath)
    call mem_setptr(cellid, 'CELLID', this%input_mempath)
    call mem_setptr(rlen, 'RLEN', this%input_mempath)
    call mem_setptr(this%input%rwid, 'RWID', this%input_mempath)
    call mem_setptr(rgrd, 'RGRD', this%input_mempath)
    call mem_setptr(rtp, 'RTP', this%input_mempath)
    call mem_setptr(rbth, 'RBTH', this%input_mempath)
    call mem_setptr(this%input%rhk, 'RHK', this%input_mempath)
    call mem_setptr(this%input%man, 'MAN', this%input_mempath)
    call mem_setptr(ncon, 'NCON', this%input_mempath)
    call mem_setptr(this%input%ustrf, 'USTRF', this%input_mempath)
    call mem_setptr(tslink, 'TSLINK_PD', this%input_mempath)
    call mem_setptr(tslinkvars, 'TSLINKVARS_PD', this%input_mempath)
    do n = 1, size(tslinkvars)
      if (tslinkvars(n) == 'RHK') this%input%rhk_tslink => tslink(n, :)
      if (tslinkvars(n) == 'MAN') this%input%man_tslink => tslink(n, :)
      if (tslinkvars(n) == 'USTRF') this%input%ustrf_tslink => tslink(n, :)
      if (tslinkvars(n) == 'RWID') this%input%rwid_tslink => tslink(n, :)
    end do
    if (.not. (associated(this%input%rhk_tslink) .and. &
               associated(this%input%man_tslink) .and. &
               associated(this%input%ustrf_tslink) .and. &
               associated(this%input%rwid_tslink))) then
      call store_error('Time series links for RHK, MAN, USTRF, and RWID not &
                       &found in input.')
      call store_error_filename(this%input_fname)
    end if
    call mem_setptr(ndv, 'NDV', this%input_mempath)
    if (this%inamedbound /= 0) then
      call mem_setptr(boundname, 'BOUNDNAME', this%input_mempath)
    end if
    !
    ! -- allocate check array
    allocate (nboundchk(this%maxbound))
    nboundchk = 0
    nconzero = 0
    !
    ! -- populate reach data from input context arrays
    do i = 1, this%maxbound
      n = ifno(i)
      !
      n = this%validate_ifno(n, this%maxbound, nboundchk, &
                             'rno', 'PACKAGEDATA')
      if (n == 0) cycle
      !
      ! -- cellid → igwfnode: convert integer cellid array to string
      ! -- all-zero or negative cellid means unconnected reach (NONE keyword or 0 0 0)
      if (all(cellid(1:this%dis%ndim, i) <= 0)) then
        this%igwfnode(n) = 0
      else
        write (cellid_str, '(10(i0,1x))') cellid(1:this%dis%ndim, i)
        this%igwfnode(n) = this%dis%noder_from_cellid(cellid_str, &
                                                      this%inunit, this%iout, &
                                                      flag_string=.false., &
                                                      allow_zero=.true.)
      end if
      this%igwftopnode(n) = this%igwfnode(n)
      if (this%igwfnode(n) < 1) this%ianynone = this%ianynone + 1
      !
      ! -- scalar reach properties
      this%length(n) = rlen(i)
      this%width(n) = this%input%rwid(i)
      this%slope(n) = rgrd(i)
      this%strtop(n) = rtp(i)
      this%bthick(n) = rbth(i)
      !
      ! -- ncon and nconn
      this%nconnreach(n) = ncon(i)
      this%nconn = this%nconn + ncon(i)
      if (ncon(i) < 0) then
        write (errmsg, '(a,1x,i0,1x,a,i0,a)') &
          'NCON for reach', n, &
          'must be greater than or equal to 0 (', ncon(i), ').'
        call store_error(errmsg)
      else if (ncon(i) == 0) then
        nconzero = nconzero + 1
      end if
      !
      ! -- ndv (diversions)
      this%ndiv(n) = ndv(i)
      if (ndv(i) > 0) this%idiversions = 1
      !
      ! -- bound name
      write (cnum, '(i10.10)') n
      bndName = 'Reach'//cnum
      if (this%inamedbound /= 0) then
        bndName = boundname(i)
      end if
      this%sfrname(n) = bndName
      !
      ! -- hk, roughness (Manning), upstream fraction: copied from
      !    input context; sfr_ad re-syncs TS-linked values each timestep
      this%hk(n) = this%input%rhk(i)
      this%rough(n) = this%input%man(i)
      this%ustrf(n) = this%input%ustrf(i)
      !
      ! -- initialize sstage to reach top
      this%sstage(n) = this%strtop(n)
    end do
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' PACKAGEDATA'
    !
    ! -- check every reach is specified exactly once
    call this%report_ifno_coverage(nboundchk, this%maxbound, 'reach', &
                                   'PACKAGEDATA')
    deallocate (nboundchk)
    !
    if (nconzero > 0) then
      write (warnmsg, '(a,1x,a,1x,a,1x,i0,1x,a)') &
        'SFR Package', trim(this%packName), &
        'has', nconzero, 'reach(es) with zero connections.'
      call store_warning(warnmsg)
    end if
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- initialize default cross-section data
    ipos = 1
    this%iacross(1) = ipos
    do i = 1, this%maxbound
      this%ncrosspts(i) = 1
      this%station(ipos) = this%width(i)
      this%xsheight(ipos) = DZERO
      this%xsrough(ipos) = DONE
      ipos = ipos + 1
      this%iacross(i + 1) = ipos
    end do
    !
    ! -- release input context packagedata memory; PACKAGEDATA_IFNO excluded
    !    (allocate_featureauxvar); RHK/MAN/USTRF/RWID excluded
    call memorystore_release('CELLID', this%input_mempath)
    call memorystore_release('RLEN', this%input_mempath)
    call memorystore_release('RGRD', this%input_mempath)
    call memorystore_release('RTP', this%input_mempath)
    call memorystore_release('RBTH', this%input_mempath)
    call memorystore_release('NCON', this%input_mempath)
    call memorystore_release('NDV', this%input_mempath)
    call memorystore_release('BOUNDNAME', this%input_mempath)
  end subroutine sfr_source_packagedata

  !> @brief Source CROSSSECTIONS block from input context
  !<
  subroutine sfr_source_crosssections(this)
    ! -- modules
    use ConstantsModule, only: LENMEMPATH
    use MemoryManagerModule, only: mem_setptr, mem_reallocate, get_isize
    use CharacterStringModule, only: CharacterStringType
    use sfrCrossSectionManager, only: cross_section_cr, SfrCrossSection
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B), dimension(:), pointer, contiguous :: ifno => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      tab6_filename => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      sfrtab6_mempaths => null()
    type(SfrCrossSection), pointer :: cross_data => null()
    integer(I4B) :: i, n, ncrossptstot
    integer(I4B), allocatable :: nboundchk(:)
    integer(I4B) :: isize
    character(len=LINELENGTH) :: tabfname
    character(len=LENMEMPATH) :: mempath
    !
    ! -- check if CROSSSECTIONS block was loaded (optional block)
    call get_isize('CROSSSECT_IFNO', this%input_mempath, isize)
    if (isize < 1) return
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' CROSSSECTIONS'
    !
    ! -- get input context arrays
    call mem_setptr(ifno, 'CROSSSECT_IFNO', this%input_mempath)
    call mem_setptr(tab6_filename, 'SFRTAB6_FILENAME', this%input_mempath)
    call mem_setptr(sfrtab6_mempaths, 'SFRTAB6_MEMPATH', this%input_mempath)
    !
    ! -- create cross-section object
    call cross_section_cr(cross_data, this%iout, this%iprpak, this%maxbound)
    call cross_data%initialize(this%ncrossptstot, this%ncrosspts, &
                               this%iacross, this%station, this%xsheight, &
                               this%xsrough)
    !
    allocate (nboundchk(this%maxbound))
    nboundchk = 0
    !
    do i = 1, isize
      n = this%validate_ifno(ifno(i), this%maxbound, nboundchk, &
                             'reach', 'CROSSSECTIONS')
      if (n == 0) cycle
      tabfname = tab6_filename(i)
      mempath = sfrtab6_mempaths(i)
      call cross_data%source_table(n, this%width(n), mempath, &
                                   trim(adjustl(tabfname)))
    end do
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' CROSSSECTIONS'
    !
    ! -- CROSSSECTIONS is optional; only duplicates are reported
    call this%report_ifno_coverage(nboundchk, this%maxbound, 'reach', &
                                   'CROSSSECTIONS', check_missing=.false.)
    deallocate (nboundchk)
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- reallocate cross-section arrays if needed
    ncrossptstot = cross_data%get_ncrossptstot()
    if (ncrossptstot /= this%ncrossptstot) then
      this%ncrossptstot = ncrossptstot
      call mem_reallocate(this%station, this%ncrossptstot, 'STATION', &
                          this%memoryPath)
      call mem_reallocate(this%xsheight, this%ncrossptstot, 'XSHEIGHT', &
                          this%memoryPath)
      call mem_reallocate(this%xsrough, this%ncrossptstot, 'XSROUGH', &
                          this%memoryPath)
    end if
    !
    call cross_data%output(this%width, this%rough)
    call cross_data%pack(this%ncrossptstot, this%ncrosspts, this%iacross, &
                         this%station, this%xsheight, this%xsrough)
    call cross_data%destroy()
    deallocate (cross_data)
    nullify (cross_data)
    !
    ! -- release input context crosssections memory
    call memorystore_release('CROSSSECT_IFNO', this%input_mempath)
    call memorystore_release('SFRTAB6_FILENAME', this%input_mempath)
  end subroutine sfr_source_crosssections

  !> @brief Source CONNECTIONDATA block from input context
  !<
  subroutine sfr_source_connectiondata(this)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr, mem_reallocate, get_isize
    use SparseModule, only: sparsematrix
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B), dimension(:), pointer, contiguous :: cd_ifno => null()
    integer(I4B), dimension(:), pointer, contiguous :: ic_flat => null()
    integer(I4B), dimension(:), pointer, contiguous :: cd_ia => null()
    type(sparsematrix), pointer :: sparse => null()
    integer(I4B), dimension(:), pointer, contiguous :: rowmaxnnz => null()
    integer(I4B), allocatable :: nboundchk(:)
    integer(I4B), allocatable :: iconndata(:, :)
    integer(I4B), allocatable :: iup(:)
    integer(I4B), allocatable :: order(:)
    type(dag) :: sfr_dag
    integer(I4B) :: i, n, j, jj, jcol, jcol2, nja, nconnmax
    integer(I4B) :: ival, idir, nup, ipos, istat, ierr, jlocal, nread
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' CONNECTIONDATA'
    !
    ! -- get input context CONNECTIONDATA arrays
    call mem_setptr(cd_ifno, 'CONNDATA_IFNO', this%input_mempath)
    call mem_setptr(ic_flat, 'IC', this%input_mempath)
    call mem_setptr(cd_ia, 'IC_IA', this%input_mempath)
    !
    ! -- allocate and initialize check array
    allocate (nboundchk(this%maxbound))
    nboundchk = 0
    !
    ! -- build rowmaxnnz from nconnreach
    nja = 0
    nconnmax = 0
    allocate (rowmaxnnz(this%maxbound))
    do n = 1, this%maxbound
      ival = this%nconnreach(n)
      if (ival < 0) ival = 0
      rowmaxnnz(n) = ival + 1
      nja = nja + ival + 1
      if (ival > nconnmax) nconnmax = ival
    end do
    !
    ! -- reallocate connection arrays
    call mem_reallocate(this%ja, nja, 'JA', this%memoryPath)
    call mem_reallocate(this%idir, nja, 'IDIR', this%memoryPath)
    call mem_reallocate(this%idiv, nja, 'IDIV', this%memoryPath)
    call mem_reallocate(this%qconn, nja, 'QCONN', this%memoryPath)
    this%idir = 0
    this%idiv = 0
    this%qconn = DZERO
    !
    ! -- allocate iconndata
    allocate (iconndata(nconnmax, this%maxbound))
    iconndata = 0
    !
    allocate (sparse)
    call sparse%init(this%maxbound, this%maxbound, rowmaxnnz)
    !
    ! -- process connection data rows
    do i = 1, this%maxbound
      n = this%validate_ifno(cd_ifno(i), this%maxbound, nboundchk, &
                             'reach', 'CONNECTIONDATA')
      if (n == 0) cycle
      nread = cd_ia(i + 1) - cd_ia(i)
      if (nread /= this%nconnreach(n)) then
        write (errmsg, '(a,1x,i0,1x,a,1x,i0,1x,a,1x,i0,a)') &
          'Reach', n, 'connectiondata specifies', nread, &
          'connections but NCON for this reach in packagedata is', &
          this%nconnreach(n), '.'
        call store_error(errmsg)
        cycle
      end if
      call sparse%addconnection(n, n, 1)
      jlocal = 0
      do j = cd_ia(i), cd_ia(i + 1) - 1
        jlocal = jlocal + 1
        ival = ic_flat(j)
        iconndata(jlocal, n) = ival
        if (ival < 0) then
          idir = -1
          ival = abs(ival)
        else if (ival == 0) then
          call store_error('Missing or zero connection reach in connectiondata.')
          cycle
        else
          idir = 1
        end if
        if (ival > this%maxbound) then
          call store_error('Reach number exceeds NREACHES in connectiondata.')
          cycle
        end if
        call sparse%addconnection(n, ival, 1)
      end do
    end do
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' CONNECTIONDATA'
    !
    call this%report_ifno_coverage(nboundchk, this%maxbound, 'reach', &
                                   'CONNECTIONDATA')
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- fill ia and ja from sparse
    call sparse%filliaja(this%ia, this%ja, ierr, sort=.TRUE.)
    if (ierr /= 0) then
      write (errmsg, '(a,3(1x,a))') &
        'Could not fill', trim(this%packName), &
        'package IA and JA connection data.', &
        'Check connectivity data in connectiondata block.'
      call store_error(errmsg)
    end if
    !
    ! -- fill flat connection storage with direction
    do n = 1, this%maxbound
      do j = this%ia(n) + 1, this%ia(n + 1) - 1
        jcol = this%ja(j)
        do jj = 1, this%nconnreach(n)
          jcol2 = iconndata(jj, n)
          if (abs(jcol2) == jcol) then
            idir = 1
            if (jcol2 < 0) idir = -1
            this%idir(j) = idir
            exit
          end if
        end do
      end do
    end do
    !
    ! -- deallocate temporaries
    deallocate (rowmaxnnz)
    deallocate (nboundchk)
    deallocate (iconndata)
    call sparse%destroy()
    deallocate (sparse)
    !
    ! -- compute reach order using DAG
    call sfr_dag%set_vertices(this%maxbound)
    fill_dag: do n = 1, this%maxbound
      nup = 0
      do j = this%ia(n) + 1, this%ia(n + 1) - 1
        if (this%idir(j) > 0) nup = nup + 1
      end do
      if (nup == 0) cycle fill_dag
      allocate (iup(nup))
      ipos = 1
      do j = this%ia(n) + 1, this%ia(n + 1) - 1
        if (this%idir(j) > 0) then
          iup(ipos) = this%ja(j)
          ipos = ipos + 1
        end if
      end do
      call sfr_dag%set_edges(n, iup)
      deallocate (iup)
    end do fill_dag
    call sfr_dag%toposort(order, istat)
    if (istat == -1) then
      write (warnmsg, '(a)') &
        trim(adjustl(this%text))//' PACKAGE ('// &
        trim(adjustl(this%packName))//') cannot calculate a '// &
        'Directed Asyclic Graph for reach connectivity because '// &
        'of circular dependency. Using the reach number for '// &
        'solution ordering.'
      call store_warning(warnmsg)
    end if
    do n = 1, this%maxbound
      if (istat == 0) then
        this%isfrorder(n) = order(n)
      else
        this%isfrorder(n) = n
      end if
    end do
    call sfr_dag%destroy()
    if (istat == 0) deallocate (order)
    !
    ! -- release input context connectiondata memory
    call memorystore_release('CONNDATA_IFNO', this%input_mempath)
    call memorystore_release('IC', this%input_mempath)
    call memorystore_release('IC_IA', this%input_mempath)
  end subroutine sfr_source_connectiondata

  !> @brief Source DIVERSIONS block from input context
  !<
  subroutine sfr_source_diversions(this)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr, mem_reallocate, get_isize
    use CharacterStringModule, only: CharacterStringType
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B), dimension(:), pointer, contiguous :: d_ifno => null()
    integer(I4B), dimension(:), pointer, contiguous :: d_idv => null()
    integer(I4B), dimension(:), pointer, contiguous :: d_iconr => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      d_cprior => null()
    integer(I4B) :: i, n, idiv, ndiversions, i0, ipos, jpos
    integer(I4B) :: isize
    integer(I4B), allocatable :: iachk(:), nboundchk(:)
    character(len=16) :: cval
    !
    ! -- build iadiv and count total diversions
    ndiversions = 0
    i0 = 1
    this%iadiv(1) = i0
    do n = 1, this%maxbound
      ndiversions = ndiversions + this%ndiv(n)
      i0 = i0 + this%ndiv(n)
      this%iadiv(n + 1) = i0
    end do
    !
    ! -- reallocate diversion arrays
    if (ndiversions > 0) then
      call mem_reallocate(this%divreach, ndiversions, 'DIVREACH', &
                          this%memoryPath)
      allocate (this%divcprior(ndiversions))
      call mem_setptr(this%divflow, 'DIVFLOW', this%input_mempath)
      call mem_reallocate(this%divq, ndiversions, 'DIVQ', this%memoryPath)
      this%divq = DZERO
    end if
    !
    ! -- check if DIVERSIONS block was loaded (optional block)
    call get_isize('DIVERSIONS_IFNO', this%input_mempath, isize)
    if (isize < 1) then
      if (this%idiversions /= 0) then
        call store_error('REQUIRED DIVERSIONS BLOCK NOT FOUND.')
        call store_error_filename(this%input_fname)
      end if
      return
    end if
    !
    if (this%idiversions == 0) then
      write (errmsg, '(a,1x,a)') &
        'A diversions block should not be', &
        'specified if diversions are not specified.'
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
      return
    end if
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' DIVERSIONS'
    !
    ! -- get input context arrays
    call mem_setptr(d_ifno, 'DIVERSIONS_IFNO', this%input_mempath)
    call mem_setptr(d_idv, 'DIVERSIONS_IDV', this%input_mempath)
    call mem_setptr(d_iconr, 'ICONR', this%input_mempath)
    call mem_setptr(d_cprior, 'CPRIOR', this%input_mempath)
    !
    ! -- build check arrays
    allocate (iachk(this%maxbound + 1))
    allocate (nboundchk(ndiversions))
    nboundchk = 0
    iachk(1) = 1
    do n = 1, this%maxbound
      iachk(n + 1) = iachk(n) + this%ndiv(n)
    end do
    !
    do i = 1, isize
      n = d_ifno(i)
      if (n < 1 .or. n > this%maxbound) then
        write (errmsg, '(a,i0,a)') 'Reach number should be between 1 and ', &
          this%maxbound, '.'
        call store_error(errmsg)
        cycle
      end if
      if (this%ndiv(n) < 1) then
        write (errmsg, '(a,i0)') &
          'Diversions cannot be specified for reach ', n
        call store_error(errmsg)
        cycle
      end if
      idiv = d_idv(i)
      if (idiv < 1 .or. idiv > this%ndiv(n)) then
        write (errmsg, '(a,i0,a,i0,a)') &
          'Reach ', n, ' diversion number should be between 1 and ', &
          this%ndiv(n), '.'
        call store_error(errmsg)
        cycle
      end if
      ipos = iachk(n) + idiv - 1
      nboundchk(ipos) = nboundchk(ipos) + 1
      jpos = this%iadiv(n) + idiv - 1
      if (d_iconr(i) < 1 .or. d_iconr(i) > this%maxbound) then
        write (errmsg, '(a,i0,a)') &
          'Diversion target reach number should be between 1 and ', &
          this%maxbound, '.'
        call store_error(errmsg)
        cycle
      end if
      this%divreach(jpos) = d_iconr(i)
      cval = d_cprior(i)
      select case (trim(cval))
      case ('UPTO', 'THRESHOLD', 'FRACTION', 'EXCESS')
      case default
        errmsg = 'Invalid cprior type '//trim(cval)//'.'
        call store_error(errmsg)
      end select
      this%divcprior(jpos) = trim(cval)
    end do
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' DIVERSIONS'
    !
    do n = 1, this%maxbound
      do idiv = 1, this%ndiv(n)
        ipos = iachk(n) + idiv - 1
        if (nboundchk(ipos) == 0) then
          write (errmsg, '(a,1x,i0,1x,a,1x,i0)') &
            'No data specified for reach', n, 'diversion', idiv
          call store_error(errmsg)
        else if (nboundchk(ipos) > 1) then
          write (errmsg, '(a,1x,i0,1x,a,1x,i0,1x,a,1x,i0,1x,a)') &
            'Data for reach', n, 'diversion', idiv, &
            'specified', nboundchk(ipos), 'times'
          call store_error(errmsg)
        end if
      end do
    end do
    deallocate (iachk)
    deallocate (nboundchk)
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- release input context diversions memory; DIVFLOW excluded
    call memorystore_release('DIVERSIONS_IFNO', this%input_mempath)
    call memorystore_release('DIVERSIONS_IDV', this%input_mempath)
    call memorystore_release('ICONR', this%input_mempath)
    call memorystore_release('CPRIOR', this%input_mempath)
  end subroutine sfr_source_diversions

  !> @brief Source INITIALSTAGES block from input context
  !<
  subroutine sfr_source_initialstages(this)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr, get_isize
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B), dimension(:), pointer, contiguous :: is_ifno => null()
    real(DP), dimension(:), pointer, contiguous :: is_stage => null()
    integer(I4B) :: i, n
    integer(I4B) :: isize
    integer(I4B), allocatable :: nboundchk(:)
    real(DP) :: rval
    !
    ! -- check if INITIALSTAGES block was loaded (optional block)
    call get_isize('INITSTAGE_IFNO', this%input_mempath, isize)
    if (isize < 1) then
      ! -- set default initial stage to reach top if STORAGE active
      if (this%istorage == 1) then
        do n = 1, this%maxbound
          this%stage(n) = this%strtop(n)
        end do
      end if
      return
    end if
    !
    write (this%iout, '(/1x,a)') &
      'PROCESSING '//trim(adjustl(this%text))//' INITIALSTAGES'
    !
    call mem_setptr(is_ifno, 'INITSTAGE_IFNO', this%input_mempath)
    call mem_setptr(is_stage, 'INITIALSTAGE', this%input_mempath)
    !
    allocate (nboundchk(this%maxbound))
    nboundchk = 0
    !
    do i = 1, isize
      n = this%validate_ifno(is_ifno(i), this%maxbound, nboundchk, &
                             'reach', 'INITIALSTAGES')
      if (n == 0) cycle
      rval = is_stage(i)
      this%stage(n) = rval
      this%depth(n) = rval - this%strtop(n)
      if (rval < this%strtop(n)) then
        write (errmsg, '(a,g0,a,1x,i0,1x,a,g0,a)') &
          'Initial stage (', rval, ') for reach', n, &
          'is less than the reach top (', this%strtop(n), ').'
        call store_error(errmsg)
      end if
    end do
    !
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' INITIALSTAGES'
    !
    call this%report_ifno_coverage(nboundchk, this%maxbound, 'reach', &
                                   'INITIALSTAGES')
    deallocate (nboundchk)
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- release input context initialstages memory
    call memorystore_release('INITSTAGE_IFNO', this%input_mempath)
    call memorystore_release('INITIALSTAGE', this%input_mempath)
  end subroutine sfr_source_initialstages

  !> @brief Allocate and read method for package
  !!
  !!  Method to read and prepare period data for the SFR package.
  !<
  subroutine sfr_ar(this)
    ! -- modules
    use TdisModule, only: inats
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: ierr
    !
    ! -- allocate and read observations
    call this%obs%obs_ar()
    !
    ! -- allocate BndType connection-level arrays (nodelist, bound, auxvar, etc.)
    call this%BndExtType%allocate_arrays()
    !
    ! -- allocate featureauxvar and set pkg_ifno/pkg_auxvar input context
    !    pointers
    call this%BndExtType%allocate_featureauxvar()
    !
    ! -- set persistent PERIOD pointers into input context (valid for
    !    simulation lifetime)
    call this%input%init(this%input_mempath, this%naux)
    !
    ! -- set boundname for each connection
    if (this%inamedbound /= 0) then
      do n = 1, this%maxbound
        this%boundname(n) = this%sfrname(n)
      end do
    end if
    !
    ! -- copy boundname into boundname_cst
    call this%copy_boundname()
    !
    ! -- copy igwfnode into nodelist
    do n = 1, this%maxbound
      this%nodelist(n) = this%igwfnode(n)
    end do
    !
    ! -- check the sfr unit conversion data
    call this%sfr_check_conversion()
    !
    ! -- check the storage_weight
    call this%sfr_check_storage_weight()
    !
    ! -- check that ATS_COURANT is only used with STORAGE
    if (this%ats_courant /= DNODATA .and. this%istorage /= 1) then
      write (errmsg, '(a)') &
        'ATS_COURANT OPTION REQUIRES STORAGE OPTION TO BE ACTIVE'
      call store_error(errmsg)
    end if
    !
    ! -- warn when ATS_COURANT is specified but ATS is not active in TDIS
    if (this%ats_courant /= DNODATA .and. inats == 0) then
      write (warnmsg, '(a)') &
        'ATS_COURANT IS SPECIFIED IN THE SFR OPTIONS BLOCK BUT THE '// &
        'ATS PACKAGE IS NOT ACTIVE IN TDIS, SO THE TIME STEP IS NOT '// &
        'ADAPTED TO THE COURANT NUMBER. IF THE COURANT NUMBER EXCEEDS 1 '// &
        'THE EXPLICIT KINEMATIC-WAVE ROUTING MAY OSCILLATE WHILE STILL '// &
        'CLOSING THE BUDGET. ACTIVATE THE ATS PACKAGE OR USE A SMALLER '// &
        'TIME STEP.'
      call store_warning(warnmsg)
    end if
    !
    ! -- pre-compute TVD upstream connectivity when ATS_COURANT is active
    if (this%ats_courant /= DNODATA .and. this%istorage == 1) then
      call this%sfr_precompute_tvd()
    end if
    !
    ! -- check the sfr reach data
    call this%sfr_check_reaches()

    ! -- check the connection data
    call this%sfr_check_connections()

    ! -- check the diversion data
    if (this%idiversions /= 0) then
      call this%sfr_check_diversions()
    end if

    ! -- check the diversion data
    if (this%istorage == 1) then
      call this%sfr_check_initialstages()
    end if
    !
    ! -- terminate if errors were detected in any of the static sfr data
    ierr = count_errors()
    if (ierr > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- setup pakmvrobj
    if (this%imover /= 0) then
      allocate (this%pakmvrobj)
      call this%pakmvrobj%ar(this%maxbound, this%maxbound, this%memoryPath)
    end if
  end subroutine sfr_ar

  !> @brief Read and prepare period data for package
  !!
  !!  Method to read and prepare period data for the SFR package.
  !<
  subroutine sfr_rp(this)
    ! -- modules
    use ConstantsModule, only: LENVARNAME, LENTIMESERIESNAME
    use TdisModule, only: kper
    use MemoryManagerModule, only: mem_reallocate, mem_setptr, get_isize
    use sfrCrossSectionManager, only: cross_section_cr, SfrCrossSection
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      tsnames => null()
    character(len=LENTIMESERIESNAME) :: tsname
    character(len=LINELENGTH) :: crossfile
    character(len=LINELENGTH) :: str
    real(DP) :: auxvaldbl
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: text
    character(len=LENVARNAME) :: setting
    character(len=10) :: cnum
    character(len=10) :: cp
    integer(I4B) :: n
    integer(I4B) :: i
    integer(I4B) :: ii
    integer(I4B) :: jj
    integer(I4B) :: idiv
    integer(I4B) :: ichkustrm
    integer(I4B) :: ncrossptstot
    integer(I4B) :: isize
    type(SfrCrossSection), pointer :: cross_data => null()
    ! -- formats
    character(len=*), parameter :: fmtlsp = &
      &"(1X,/1X,'REUSING ',A,'S FROM LAST STRESS PERIOD')"
    !
    ! -- initialize flags
    ichkustrm = 0
    if (kper == 1) then
      ichkustrm = 1
    end if
    !
    ! -- set nbound to maxbound
    this%nbound = this%maxbound
    !
    ! -- check if input context has been updated for this stress period
    if (this%iper == kper) then
      !
      ! -- apply WIDTH before the cross sections are copied, so that the
      !    listing shows the new geometry; a value from a time series is not
      !    evaluated until after this routine and is applied in sfr_ad
      do i = 1, this%input%nbound
        n = this%input%ifno(i)
        if (n < 1 .or. n > this%maxbound) cycle
        setting = this%input%setting(i)
        if (trim(setting) /= 'WIDTH') cycle
        this%width_set(n) = .true.
        if (this%input%width(n) > DZERO) then
          call this%sfr_set_width(n, this%input%width(n))
        end if
      end do
      !
      ! -- create and initialize cross-section data
      call cross_section_cr(cross_data, this%iout, this%iprpak, this%maxbound)
      call cross_data%initialize(this%ncrossptstot, this%ncrosspts, &
                                 this%iacross, &
                                 this%station, this%xsheight, &
                                 this%xsrough)
      !
      ! -- setup table to echo period data
      if (this%iprpak /= 0) then
        title = trim(adjustl(this%text))//' PACKAGE ('// &
                trim(adjustl(this%packName))//') DATA FOR PERIOD'
        write (title, '(a,1x,i6)') trim(adjustl(title)), kper
        call table_cr(this%inputtab, this%packName, title)
        call this%inputtab%table_df(1, 4, this%iout, finalize=.FALSE.)
        text = 'NUMBER'
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
        text = 'KEYWORD'
        call this%inputtab%initialize_column(text, 20, alignment=TABLEFT)
        do jj = 1, 2
          write (text, '(a,1x,i6)') 'VALUE', jj
          call this%inputtab%initialize_column(text, 15, alignment=TABCENTER)
        end do
      end if
      !
      ! -- time series name of each period data entry, blank if none
      call get_isize('TSLINKNAME_PR', this%input_mempath, isize)
      if (isize >= 0) then
        call mem_setptr(tsnames, 'TSLINKNAME_PR', this%input_mempath)
      end if
      !
      ! -- process each period data entry
      do i = 1, this%input%nbound
        n = this%input%ifno(i)
        if (n < 1 .or. n > this%maxbound) then
          write (errmsg, '(a,1x,a,1x,i0,a)') &
            'Reach number (RNO) must be greater than 0 and', &
            'less than or equal to', this%maxbound, '.'
          call store_error(errmsg)
          cycle
        end if
        !
        ! -- dispatch key for this row
        setting = this%input%setting(i)
        tsname = ''
        if (associated(tsnames)) then
          if (i <= size(tsnames)) tsname = tsnames(i)
        end if
        !
        ! -- STATUS
        if (trim(setting) == 'STATUS') then
          str = this%input%status(i)
          ichkustrm = 1
          if (str == 'INACTIVE') then
            this%iboundpak(n) = 0
          else if (str == 'ACTIVE') then
            this%iboundpak(n) = 1
          else if (str == 'SIMPLE') then
            this%iboundpak(n) = -1
          else
            write (errmsg, '(2a)') &
              'Unknown '//trim(this%text)//' sfr status keyword: ', trim(str)
            call store_error(errmsg)
          end if
        end if
        !
        ! -- BEDK, MANNING, STAGE, INFLOW, RAINFALL, EVAPORATION, RUNOFF,
        !    UPSTREAM_FRAC; sfr_ad re-syncs these each timestep if TS-linked
        call this%sfr_set_period_value(i, n, setting)
        if (trim(setting) == 'UPSTREAM_FRAC') ichkustrm = 1
        !
        ! -- DIVERSION (compound group)
        if (trim(setting) == 'DIVERSION') then
          if (this%ndiv(n) < 1) then
            write (cnum, '(i0)') n
            errmsg = 'diversions cannot be specified for reach '//trim(cnum)
            call store_error(errmsg)
          else
            idiv = this%input%idv(i)
            if (idiv < 1 .or. idiv > this%ndiv(n)) then
              write (cnum, '(i0)') n
              errmsg = 'Reach  '//trim(cnum)
              write (cnum, '(i0)') this%ndiv(n)
              errmsg = trim(errmsg)//' diversion number should be between 1 '// &
                       'and '//trim(cnum)//'.'
              call store_error(errmsg)
            else
              ii = this%iadiv(n) + idiv - 1
              ! -- if cprior is 'FRACTION', check 0.0 <= divflow <= 1.0
              cp = this%divcprior(ii)
              if (cp == 'FRACTION' .and. &
                  (this%divflow(ii) < DZERO .or. this%divflow(ii) > DONE)) then
                write (errmsg, '(a,1x,i0,a)') &
                  'cprior is type FRACTION for diversion no.', ii, &
                  ', but divflow not within the range 0.0 to 1.0'
                call store_error(errmsg)
              end if
            end if
          end if
        end if
        !
        ! -- CROSS_SECTION (compound group)
        if (trim(setting) == 'CROSS_SECTION') then
          crossfile = this%input%tab6_filename(i)
          call cross_data%read_table(n, this%width(n), trim(adjustl(crossfile)))
        end if
        !
        ! -- AUXILIARY (compound group): featureauxvar already holds the
        ! -- current value; only extract auxname for echoing this row
        if (this%naux > 0) then
          if (trim(setting) == 'PERIOD_AUXILIARY') then
            str = this%input%auxname(i)
            auxvaldbl = this%input%auxval(i)
          end if
        end if
        !
        ! -- echo row to period data table; a value given by a time series
        !    is echoed as the time series name
        if (this%iprpak /= 0) then
          call this%inputtab%add_term(n)
          if (trim(setting) == 'PERIOD_AUXILIARY') then
            call this%inputtab%add_term('AUXILIARY')
          else
            call this%inputtab%add_term(trim(setting))
          end if
          select case (trim(setting))
          case ('STATUS')
            call this%inputtab%add_term(trim(str))
            call this%inputtab%add_term(' ')
          case ('BEDK')
            call add_period_value(this%inputtab, this%hk(n), tsname)
            call this%inputtab%add_term(' ')
          case ('MANNING')
            call add_period_value(this%inputtab, this%rough(n), tsname)
            call this%inputtab%add_term(' ')
          case ('WIDTH')
            call add_period_value(this%inputtab, this%input%width(n), tsname)
            call this%inputtab%add_term(' ')
          case ('STAGE')
            call add_period_value(this%inputtab, this%sstage(n), tsname)
            call this%inputtab%add_term(' ')
          case ('INFLOW')
            call add_period_value(this%inputtab, this%inflow(n), tsname)
            call this%inputtab%add_term(' ')
          case ('RAINFALL')
            call add_period_value(this%inputtab, this%rain(n), tsname)
            call this%inputtab%add_term(' ')
          case ('EVAPORATION')
            call add_period_value(this%inputtab, this%evap(n), tsname)
            call this%inputtab%add_term(' ')
          case ('RUNOFF')
            call add_period_value(this%inputtab, this%runoff(n), tsname)
            call this%inputtab%add_term(' ')
          case ('UPSTREAM_FRAC')
            call add_period_value(this%inputtab, this%ustrf(n), tsname)
            call this%inputtab%add_term(' ')
          case ('DIVERSION')
            call this%inputtab%add_term(idiv)
            call add_period_value(this%inputtab, this%divflow(ii), tsname)
          case ('CROSS_SECTION')
            call this%inputtab%add_term(trim(crossfile))
            call this%inputtab%add_term(' ')
          case ('PERIOD_AUXILIARY')
            call this%inputtab%add_term(trim(str))
            call add_period_value(this%inputtab, auxvaldbl, tsname)
          case default
            call this%inputtab%add_term(' ')
            call this%inputtab%add_term(' ')
          end select
        end if
      end do
      if (this%iprpak /= 0) then
        call this%inputtab%finalize_table()
      end if
      !
      ! -- determine the current size of cross-section data
      ncrossptstot = cross_data%get_ncrossptstot()
      !
      ! -- reallocate sfr package cross-section data if size changed
      if (ncrossptstot /= this%ncrossptstot) then
        this%ncrossptstot = ncrossptstot
        call mem_reallocate(this%station, this%ncrossptstot, 'STATION', &
                            this%memoryPath)
        call mem_reallocate(this%xsheight, this%ncrossptstot, 'XSHEIGHT', &
                            this%memoryPath)
        call mem_reallocate(this%xsrough, this%ncrossptstot, 'XSROUGH', &
                            this%memoryPath)
      end if
      !
      ! -- write cross-section data to the model listing file
      call cross_data%output(this%width, this%rough, kstp=1, kper=kper)
      !
      ! -- pack cross-section data
      call cross_data%pack(this%ncrossptstot, this%ncrosspts, &
                           this%iacross, &
                           this%station, &
                           this%xsheight, &
                           this%xsrough)
      !
      ! -- deallocate temporary local storage for reach cross-sections
      call cross_data%destroy()
      deallocate (cross_data)
      nullify (cross_data)
    else
      write (this%iout, fmtlsp) trim(this%filtyp)
    end if
    !
    ! -- check upstream fraction values every period; ftotnd must be
    !    initialized for sfr_update_flows even when there is no period data
    if (ichkustrm /= 0) then
      call this%sfr_check_ustrf()
    end if
    !
    ! -- write summary of package block error messages
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine sfr_rp

  !> @brief Add a period value, or its time series name, to a table
  !<
  subroutine add_period_value(inputtab, val, tsname)
    type(TableType), pointer, intent(inout) :: inputtab !< period data table
    real(DP), intent(in) :: val !< value
    character(len=*), intent(in) :: tsname !< time series name, blank if none
    if (len_trim(tsname) > 0) then
      call inputtab%add_term(trim(tsname))
    else
      call inputtab%add_term(val)
    end if
  end subroutine add_period_value

  !> @brief Advance the package
  !!
  !!  Advance data in the SFR package. The method sets advances
  !!  time series, time array series, and observation data.
  !<
  subroutine sfr_ad(this)
    ! -- modules
    use ConstantsModule, only: LENVARNAME
    use SimVariablesModule, only: iFailedStepRetry
    use TdisModule, only: kper, kstp
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: i
    integer(I4B) :: ii
    integer(I4B) :: idiv
    integer(I4B) :: iaux
    character(len=LENVARNAME) :: setting

    ! -- sync PACKAGEDATA AUX TS and advance observations;
    ! -- step auxvar period block overrides
    call this%BndExtType%bnd_ad()
    !
    ! -- update previous values, unless this time step is repeated, when the
    !    values are those the failed attempt ended with
    if (this%istorage == 1 .and. iFailedStepRetry == 0) then
      do n = 1, this%maxbound
        this%stageold(n) = this%stage(n)
        this%usinflowold(n) = this%usinflow(n)
        this%dsflowold(n) = this%dsflow(n)
        this%xsausold(n) = this%xsaus(n)
        this%xsadsold(n) = this%xsads(n)
        ! -- the first time step starts from the initial stage
        if (kper == 1 .and. kstp == 1) then
          this%xsaold(n) = &
            this%calc_area_wet(n, max(this%stage(n) - this%strtop(n), DZERO))
        else
          this%xsaold(n) = this%xsa(n)
        end if
      end do
    end if
    !
    ! -- sync PACKAGEDATA and PERIOD TS fields from input context each
    !    timestep; skipped when no TS6 files are configured. PACKAGEDATA
    !    values are synced only for rows linked to a time series
    if (this%ts_active) then
      do i = 1, this%maxbound
        n = this%pkg_ifno(i)
        if (.not. this%bedk_set(n) .and. &
            this%input%rhk_tslink(i) /= 0) &
          this%hk(n) = this%input%rhk(i)
        if (.not. this%manning_set(n) .and. &
            this%input%man_tslink(i) /= 0) &
          this%rough(n) = this%input%man(i)
        if (.not. this%ustrf_set(n) .and. &
            this%input%ustrf_tslink(i) /= 0) &
          this%ustrf(n) = this%input%ustrf(i)
      end do
      !
      if (this%input%nbound > 0) then
        do i = 1, this%input%nbound
          n = this%input%ifno(i)
          if (n < 1 .or. n > this%maxbound) cycle
          ! -- BEDK, MANNING, UPSTREAM_FRAC, STAGE, INFLOW, RAINFALL, EVAPORATION, RUNOFF
          setting = this%input%setting(i)
          call this%sfr_set_period_value(i, n, setting)
          ! -- DIVFLOW
          if (trim(setting) == 'DIVERSION') then
            if (this%ndiv(n) >= 1) then
              idiv = this%input%idv(i)
              if (idiv >= 1 .and. idiv <= this%ndiv(n)) then
                ii = this%iadiv(n) + idiv - 1
              end if
            end if
          end if
        end do
      end if
    end if
    !
    ! -- apply PERIOD WIDTH and time-series RWID values; after the previous
    !    values are saved, so the previous-step areas keep the old geometry
    call this%sfr_update_widths()
    !
    ! -- check upstream fractions (only needed when USTRF may be TS-updated;
    !    sfr_rp already validates ustrf once per period via ichkustrm)
    if (this%ts_active) call this%sfr_check_ustrf()
    !
    ! -- update auxiliary variables by copying from the derived-type time
    !    series variable into the bndpackage auxvar variable so that this
    !    information is properly written to the GWF budget file
    if (this%naux > 0) then
      do n = 1, this%maxbound
        do iaux = 1, this%naux
          if (this%noupdateauxvar(iaux) /= 0) cycle
          this%auxvar(iaux, n) = this%featureauxvar(iaux, n)
        end do
      end do
    end if
    !
    ! -- reset upstream flow to zero and set specified stage
    do n = 1, this%maxbound
      this%usflow(n) = DZERO
      if (this%iboundpak(n) < 0) then
        this%stage(n) = this%sstage(n)
      end if
    end do
    !
    ! -- pakmvrobj ad
    if (this%imover == 1) then
      call this%pakmvrobj%ad()
    end if
  end subroutine sfr_ad

  !> @brief Formulate the package hcof and rhs terms.
  !!
  !!  Formulate the hcof and rhs terms for the WEL package that will be
  !!  added to the coefficient matrix and right-hand side vector.
  !<
  subroutine sfr_cf(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: igwfnode
    !
    ! -- return if no sfr reaches
    if (this%nbound == 0) return
    !
    ! -- find highest active cell
    do n = 1, this%nbound
      igwfnode = this%igwftopnode(n)
      if (igwfnode > 0) then
        if (this%ibound(igwfnode) == 0) then
          call this%dis%highest_active(igwfnode, this%ibound)
        end if
      end if
      this%igwfnode(n) = igwfnode
      this%nodelist(n) = igwfnode
    end do
  end subroutine sfr_cf

  !> @brief Copy hcof and rhs terms into solution.
  !!
  !!  Add the hcof and rhs terms for the SFR package to the
  !!  coefficient matrix and right-hand side vector.
  !<
  subroutine sfr_fc(this, rhs, ia, idxglo, matrix_sln)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    real(DP), dimension(:), intent(inout) :: rhs !< right-hand side vector for model
    integer(I4B), dimension(:), intent(in) :: ia !< solution CRS row pointers
    integer(I4B), dimension(:), intent(in) :: idxglo !< mapping vector for model (local) to solution (global)
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: j
    integer(I4B) :: n
    integer(I4B) :: node
    real(DP) :: s0
    real(DP) :: ds
    real(DP) :: dsmax
    real(DP) :: hgwf
    real(DP) :: v
    real(DP) :: hhcof
    real(DP) :: rrhs
    !
    ! -- picard iterations for sfr to achieve good solution regardless
    !    of reach order
    sfrpicard: do i = 1, this%maxsfrpicard
      !
      ! -- initialize maximum stage change for iteration to zero
      dsmax = DZERO
      !
      ! -- pakmvrobj fc - reset qformvr to zero
      if (this%imover == 1) then
        call this%pakmvrobj%fc()
      end if
      !
      ! -- solve for each sfr reach
      reachsolve: do j = 1, this%nbound
        n = this%isfrorder(j)
        node = this%igwfnode(n)
        if (node > 0) then
          hgwf = this%xnew(node)
        else
          hgwf = DEP20
        end if
        !
        ! -- save previous stage and upstream flow
        if (i == 1) then
          this%stage0(n) = this%stage(n)
          this%usflow0(n) = this%usflow(n)
        end if
        !
        ! -- set initial stage to calculate stage change
        s0 = this%stage(n)
        !
        ! -- solve for flow in swr
        if (this%iboundpak(n) /= 0) then
          call this%sfr_solve(n, hgwf, hhcof, rrhs)
        else
          this%depth(n) = DZERO
          this%stage(n) = this%strtop(n)
          v = DZERO
          call this%sfr_update_flows(n, v, v)
          if (this%istorage == 1) then
            this%usinflow(n) = DZERO
            this%storage(n) = DZERO
            this%ikinup(n) = 0
          end if
          hhcof = DZERO
          rrhs = DZERO
        end if
        !
        ! -- set package hcof and rhs
        this%hcof(n) = hhcof
        this%rhs(n) = rrhs
        !
        ! -- calculate stage change
        ds = s0 - this%stage(n)
        !
        ! -- evaluate if stage change exceeds dsmax
        if (abs(ds) > abs(dsmax)) then
          dsmax = ds
        end if

      end do reachsolve
      !
      ! -- evaluate if the sfr picard iterations should be terminated
      if (abs(dsmax) <= this%dmaxchg) then
        exit sfrpicard
      end if

    end do sfrpicard
    !
    ! -- Copy package rhs and hcof into solution rhs and amat
    call this%bnd_fc_rs(rhs, ia, idxglo, matrix_sln, 0)
  end subroutine sfr_fc

  !> @brief Add Newton-Raphson terms for package into solution.
  !!
  !!  Calculate and add the Newton-Raphson terms for the SFR package to the
  !!  coefficient matrix and right-hand side vector.
  !<
  subroutine sfr_fn(this, rhs, ia, idxglo, matrix_sln)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    real(DP), dimension(:), intent(inout) :: rhs !< right-hand side vector for model
    integer(I4B), dimension(:), intent(in) :: ia !< solution CRS row pointers
    integer(I4B), dimension(:), intent(in) :: idxglo !< mapping vector for model (local) to solution (global)
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: j
    integer(I4B) :: n
    integer(I4B) :: ipos
    real(DP) :: rterm
    real(DP) :: drterm
    real(DP) :: rhs1
    real(DP) :: hcof1
    real(DP) :: q1
    real(DP) :: q2
    real(DP) :: hgwf
    real(DP) :: storage
    integer(I4B) :: ikinup
    !
    storage = DZERO
    ikinup = 0
    !
    ! -- Copy package rhs and hcof into solution rhs and amat
    do j = 1, this%nbound
      i = this%isfrorder(j)
      ! -- skip inactive reaches
      if (this%iboundpak(i) < 1) cycle
      ! -- skip if reach is not connected to gwf
      n = this%nodelist(i)
      if (n < 1) cycle
      ipos = ia(n)
      rterm = this%hcof(i) * this%xnew(n)
      ! -- calculate perturbed head
      hgwf = this%xnew(n) + DEM4
      ! -- keep the storage term of the unperturbed head for the budget
      if (this%istorage == 1) then
        storage = this%storage(i)
        ikinup = this%ikinup(i)
      end if
      call this%sfr_solve(i, hgwf, hcof1, rhs1, update=.false.)
      if (this%istorage == 1) then
        this%storage(i) = storage
        this%ikinup(i) = ikinup
      end if
      q1 = rhs1 - hcof1 * hgwf
      ! -- calculate unperturbed head
      q2 = this%rhs(i) - this%hcof(i) * this%xnew(n)
      ! -- calculate derivative
      drterm = (q2 - q1) / DEM4
      ! -- add terms to convert conductance formulation into
      !    newton-raphson formulation
      call matrix_sln%add_value_pos(idxglo(ipos), drterm - this%hcof(i))
      rhs(n) = rhs(n) - rterm + drterm * this%xnew(n)
    end do
  end subroutine sfr_fn

  !> @brief Convergence check for package.
  !!
  !!  Perform additional convergence checks on the flow between the SFR package
  !!  and the model it is attached to.
  !<
  subroutine sfr_cc(this, innertot, kiter, iend, icnvgmod, cpak, ipak, dpak)
    ! -- modules
    use TdisModule, only: totim, kstp, kper, delt
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    integer(I4B), intent(in) :: innertot !< total number of inner iterations
    integer(I4B), intent(in) :: kiter !< Picard iteration number
    integer(I4B), intent(in) :: iend !< flag indicating if this is the last Picard iteration
    integer(I4B), intent(in) :: icnvgmod !< flag inficating if the model has met specific convergence criteria
    character(len=LENPAKLOC), intent(inout) :: cpak !< string for user node
    integer(I4B), intent(inout) :: ipak !< location of the maximum dependent variable change
    real(DP), intent(inout) :: dpak !< maximum dependent variable change
    ! -- local
    character(len=LENPAKLOC) :: cloc
    character(len=LINELENGTH) :: tag
    integer(I4B) :: icheck
    integer(I4B) :: ipakfail
    integer(I4B) :: locdhmax
    integer(I4B) :: locrmax
    integer(I4B) :: locdqfrommvrmax
    integer(I4B) :: ntabrows
    integer(I4B) :: ntabcols
    integer(I4B) :: n
    real(DP) :: q
    real(DP) :: q0
    real(DP) :: qtolfact
    real(DP) :: dh
    real(DP) :: r
    real(DP) :: dhmax
    real(DP) :: rmax
    real(DP) :: dqfrommvr
    real(DP) :: dqfrommvrmax
    !
    ! -- initialize local variables
    icheck = this%iconvchk
    ipakfail = 0
    locdhmax = 0
    locrmax = 0
    r = DZERO
    dhmax = DZERO
    rmax = DZERO
    locdqfrommvrmax = 0
    dqfrommvrmax = DZERO
    !
    ! -- if not saving package convergence data on check convergence if
    !    the model is considered converged
    if (this%ipakcsv == 0) then
      if (icnvgmod == 0) then
        icheck = 0
      end if
      !
      ! -- saving package convergence data
    else
      !
      ! -- header for package csv
      if (.not. associated(this%pakcsvtab)) then
        !
        ! -- determine the number of columns and rows
        ntabrows = 1
        ntabcols = 9
        if (this%imover == 1) then
          ntabcols = ntabcols + 2
        end if
        !
        ! -- setup table
        call table_cr(this%pakcsvtab, this%packName, '')
        call this%pakcsvtab%table_df(ntabrows, ntabcols, this%ipakcsv, &
                                     lineseparator=.FALSE., separator=',', &
                                     finalize=.FALSE.)
        !
        ! -- add columns to package csv
        tag = 'total_inner_iterations'
        call this%pakcsvtab%initialize_column(tag, 10, alignment=TABLEFT)
        tag = 'totim'
        call this%pakcsvtab%initialize_column(tag, 10, alignment=TABLEFT)
        tag = 'kper'
        call this%pakcsvtab%initialize_column(tag, 10, alignment=TABLEFT)
        tag = 'kstp'
        call this%pakcsvtab%initialize_column(tag, 10, alignment=TABLEFT)
        tag = 'nouter'
        call this%pakcsvtab%initialize_column(tag, 10, alignment=TABLEFT)
        tag = 'dvmax'
        call this%pakcsvtab%initialize_column(tag, 15, alignment=TABLEFT)
        tag = 'dvmax_loc'
        call this%pakcsvtab%initialize_column(tag, 15, alignment=TABLEFT)
        tag = 'dinflowmax'
        call this%pakcsvtab%initialize_column(tag, 15, alignment=TABLEFT)
        tag = 'dinflowmax_loc'
        call this%pakcsvtab%initialize_column(tag, 15, alignment=TABLEFT)
        if (this%imover == 1) then
          tag = 'dqfrommvrmax'
          call this%pakcsvtab%initialize_column(tag, 15, alignment=TABLEFT)
          tag = 'dqfrommvrmax_loc'
          call this%pakcsvtab%initialize_column(tag, 16, alignment=TABLEFT)
        end if
      end if
    end if
    !
    ! -- perform package convergence check
    if (icheck /= 0) then
      final_check: do n = 1, this%maxbound
        if (this%iboundpak(n) == 0) cycle
        !
        ! -- set the Q to length factor
        qtolfact = delt / this%calc_surface_area(n)
        !
        ! -- calculate stage change
        dh = this%stage0(n) - this%stage(n)
        !
        ! -- evaluate flow difference if the time step is transient
        if (this%gwfiss == 0) then
          r = this%usflow0(n) - this%usflow(n)
          !
          ! -- normalize flow difference and convert to a depth
          r = r * qtolfact
        end if
        !
        ! -- q from mvr
        dqfrommvr = DZERO
        if (this%imover == 1) then
          q = this%pakmvrobj%get_qfrommvr(n)
          q0 = this%pakmvrobj%get_qfrommvr0(n)
          dqfrommvr = qtolfact * (q0 - q)
        end if
        !
        ! -- evaluate magnitude of differences
        if (n == 1) then
          locdhmax = n
          dhmax = dh
          locrmax = n
          rmax = r
          dqfrommvrmax = dqfrommvr
          locdqfrommvrmax = n
        else
          if (abs(dh) > abs(dhmax)) then
            locdhmax = n
            dhmax = dh
          end if
          if (abs(r) > abs(rmax)) then
            locrmax = n
            rmax = r
          end if
          if (ABS(dqfrommvr) > abs(dqfrommvrmax)) then
            dqfrommvrmax = dqfrommvr
            locdqfrommvrmax = n
          end if
        end if
      end do final_check
      !
      ! -- set dpak and cpak
      if (ABS(dhmax) > abs(dpak)) then
        ipak = locdhmax
        dpak = dhmax
        write (cloc, "(a,'-',a)") trim(this%packName), 'stage'
        cpak = trim(cloc)
      end if
      if (ABS(rmax) > abs(dpak)) then
        ipak = locrmax
        dpak = rmax
        write (cloc, "(a,'-',a)") trim(this%packName), 'inflow'
        cpak = trim(cloc)
      end if
      if (this%imover == 1) then
        if (ABS(dqfrommvrmax) > abs(dpak)) then
          ipak = locdqfrommvrmax
          dpak = dqfrommvrmax
          write (cloc, "(a,'-',a)") trim(this%packName), 'qfrommvr'
          cpak = trim(cloc)
        end if
      end if
      !
      ! -- write convergence data to package csv
      if (this%ipakcsv /= 0) then
        !
        ! -- write the data
        call this%pakcsvtab%add_term(innertot)
        call this%pakcsvtab%add_term(totim)
        call this%pakcsvtab%add_term(kper)
        call this%pakcsvtab%add_term(kstp)
        call this%pakcsvtab%add_term(kiter)
        call this%pakcsvtab%add_term(dhmax)
        call this%pakcsvtab%add_term(locdhmax)
        call this%pakcsvtab%add_term(rmax)
        call this%pakcsvtab%add_term(locrmax)
        if (this%imover == 1) then
          call this%pakcsvtab%add_term(dqfrommvrmax)
          call this%pakcsvtab%add_term(locdqfrommvrmax)
        end if
        !
        ! -- finalize the package csv
        if (iend == 1) then
          call this%pakcsvtab%finalize_table()
        end if
      end if
    end if
  end subroutine sfr_cc

  !> @brief Calculate package flows.
  !!
  !!  Calculate the flow between connected SFR package control volumes.
  !<
  subroutine sfr_cq(this, x, flowja, iadv)
    ! -- modules
    use BudgetModule, only: BudgetType
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    real(DP), dimension(:), intent(in) :: x !< current dependent-variable value
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    integer(I4B), optional, intent(in) :: iadv !< flag that indicates if this is an advance package
    ! -- local
    integer(I4B) :: i
    real(DP) :: qext
    ! -- for budget
    integer(I4B) :: n
    integer(I4B) :: n2
    real(DP) :: qoutflow
    real(DP) :: qfrommvr
    real(DP) :: qtomvr
    real(DP) :: d
    !
    ! -- call base functionality in bnd_cq.  This will calculate sfr-gwf flows
    !    and put them into this%simvals
    call this%BndType%bnd_cq(x, flowja, iadv=1)
    !
    ! -- save the wetted areas at the end of the solve with the geometry of
    !    this time step, so a change in geometry before the next time step
    !    does not change the water stored in the reach
    if (this%istorage == 1) then
      do n = 1, this%maxbound
        call this%sfr_calc_reach_depth(n, this%usinflow(n), d)
        this%xsaus(n) = this%calc_area_wet(n, d)
        call this%sfr_calc_reach_depth(n, this%dsflow(n), d)
        this%xsads(n) = this%calc_area_wet(n, d)
        ! -- the area the reach storage is calculated from: the area at
        !    the stage for TVD, the end areas for the kinematic wave
        if (this%ats_courant /= DNODATA) then
          d = max(this%stage(n) - this%strtop(n), DZERO)
          this%xsa(n) = this%calc_area_wet(n, d)
        else if (this%ikinup(n) == 1) then
          this%xsa(n) = this%xsaus(n)
        else
          this%xsa(n) = DHALF * (this%xsaus(n) + this%xsads(n))
        end if
      end do
    end if
    !
    ! -- Calculate qextoutflow and qoutflow for subsequent budgets
    do n = 1, this%maxbound
      !
      ! -- mover
      qfrommvr = DZERO
      qtomvr = DZERO
      if (this%imover == 1) then
        qfrommvr = this%pakmvrobj%get_qfrommvr(n)
        qtomvr = this%pakmvrobj%get_qtomvr(n)
        if (qtomvr > DZERO) then
          qtomvr = -qtomvr
        end if
      end if
      !
      ! -- external downstream stream flow
      qext = this%dsflow(n)
      qoutflow = DZERO
      if (qext > DZERO) then
        qext = -qext
      end if
      do i = this%ia(n) + 1, this%ia(n + 1) - 1
        if (this%idir(i) > 0) cycle
        n2 = this%ja(i)
        if (this%iboundpak(n2) == 0) cycle
        qext = DZERO
        exit
      end do
      !
      ! -- adjust external downstream stream flow using qtomvr
      if (qext < DZERO) then
        if (qtomvr < DZERO) then
          qext = qext - qtomvr
        end if
      else
        qoutflow = this%dsflow(n)
        if (qoutflow > DZERO) then
          qoutflow = -qoutflow
        end if
      end if
      !
      ! -- set qextoutflow and qoutflow for cell by cell budget
      !    output and observations
      this%qextoutflow(n) = qext
      this%qoutflow(n) = qoutflow
      !
    end do
    !
    ! -- fill the budget object
    call this%sfr_fill_budobj()
  end subroutine sfr_cq

  !> @brief Output package flow terms.
  !!
  !!  Output SFR package flow terms.
  !<
  subroutine sfr_ot_package_flows(this, icbcfl, ibudfl)
    ! -- modules
    use TdisModule, only: kstp, kper, delt, pertim, totim
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: icbcfl !< flag and unit number for cell-by-cell output
    integer(I4B), intent(in) :: ibudfl !< flag indication if cell-by-cell data should be saved
    ! -- local
    integer(I4B) :: ibinun
    character(len=20), dimension(:), allocatable :: cellidstr
    integer(I4B) :: n
    integer(I4B) :: node
    !
    ! -- write the flows from the budobj
    ibinun = 0
    if (this%ibudgetout /= 0) then
      ibinun = this%ibudgetout
    end if
    if (icbcfl == 0) ibinun = 0
    if (ibinun > 0) then
      call this%budobj%save_flows(this%dis, ibinun, kstp, kper, delt, &
                                  pertim, totim, this%iout)
    end if
    !
    ! -- Print sfr flows table
    if (ibudfl /= 0 .and. this%iprflow /= 0) then
      !
      ! -- If there are any 'none' gwf connections then need to calculate
      !    a vector of cellids and pass that in to the budget flow table because
      !    the table assumes that there are maxbound gwf entries, which is not
      !    the case if any 'none's are specified.
      if (this%ianynone > 0) then
        allocate (cellidstr(this%maxbound))
        do n = 1, this%maxbound
          node = this%igwfnode(n)
          if (node > 0) then
            call this%dis%noder_to_string(node, cellidstr(n))
          else
            cellidstr(n) = 'NONE'
          end if
        end do
        call this%budobj%write_flowtable(this%dis, kstp, kper, cellidstr)
        deallocate (cellidstr)
      else
        call this%budobj%write_flowtable(this%dis, kstp, kper)
      end if
    end if
  end subroutine sfr_ot_package_flows

  !> @brief Output package dependent-variable terms.
  !!
  !!  Output SFR boundary package dependent-variable terms.
  !<
  subroutine sfr_ot_dv(this, idvsave, idvprint)
    ! -- modules
    use TdisModule, only: kstp, kper, pertim, totim
    use InputOutputModule, only: ulasav
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: idvsave !< flag and unit number for dependent-variable output
    integer(I4B), intent(in) :: idvprint !< flag indicating if dependent-variable should be written to the model listing file
    ! -- local
    character(len=20) :: cellid
    integer(I4B) :: ibinun
    integer(I4B) :: n
    integer(I4B) :: node
    real(DP) :: d
    real(DP) :: v
    real(DP) :: hgwf
    real(DP) :: sbot
    real(DP) :: depth
    real(DP) :: stage
    real(DP) :: w
    real(DP) :: cond
    real(DP) :: grad
    !
    ! -- set unit number for binary dependent variable output
    ibinun = 0
    if (this%istageout /= 0) then
      ibinun = this%istageout
    end if
    if (idvsave == 0) ibinun = 0
    !
    ! -- write sfr binary output
    if (ibinun > 0) then
      do n = 1, this%maxbound
        d = this%depth(n)
        v = this%stage(n)
        if (this%iboundpak(n) == 0) then
          v = DHNOFLO
        else if (d == DZERO) then
          v = DHDRY
        end if
        this%dbuff(n) = v
      end do
      call ulasav(this%dbuff, '           STAGE', kstp, kper, pertim, totim, &
                  this%maxbound, 1, 1, ibinun)
    end if
    !
    ! -- print sfr stage and depth table
    if (idvprint /= 0 .and. this%iprhed /= 0) then
      !
      ! -- set table kstp and kper
      call this%stagetab%set_kstpkper(kstp, kper)
      !
      ! -- fill stage data
      do n = 1, this%maxbound
        node = this%igwfnode(n)
        if (node > 0) then
          call this%dis%noder_to_string(node, cellid)
          hgwf = this%xnew(node)
        else
          cellid = 'NONE'
        end if
        if (this%inamedbound == 1) then
          call this%stagetab%add_term(this%boundname(n))
        end if
        call this%stagetab%add_term(n)
        call this%stagetab%add_term(cellid)
        if (this%iboundpak(n) /= 0) then
          depth = this%depth(n)
          stage = this%stage(n)
          w = this%calc_top_width_wet(n, depth)
          call this%sfr_calc_cond(n, depth, cond, stage, hgwf)
        else
          depth = DHNOFLO
          stage = DHNOFLO
          w = DHNOFLO
          cond = DHNOFLO
        end if
        if (depth == DZERO) then
          call this%stagetab%add_term(DHDRY)
        else
          call this%stagetab%add_term(stage)
        end if
        call this%stagetab%add_term(depth)
        call this%stagetab%add_term(w)
        if (node > 0) then
          if (this%iboundpak(n) /= 0) then
            sbot = this%strtop(n) - this%bthick(n)
            if (hgwf < sbot) then
              grad = stage - sbot
            else
              grad = stage - hgwf
            end if
            grad = grad / this%bthick(n)
          else
            grad = DHNOFLO
          end if
          call this%stagetab%add_term(hgwf)
          call this%stagetab%add_term(cond)
          call this%stagetab%add_term(grad)
        else
          call this%stagetab%add_term('--')
          call this%stagetab%add_term('--')
          call this%stagetab%add_term('--')
        end if
      end do
    end if
  end subroutine sfr_ot_dv

  !> @brief Output advanced package budget summary.
  !!
  !!  Output SFR package budget summary.
  !<
  subroutine sfr_ot_bdsummary(this, kstp, kper, iout, ibudfl)
    ! -- module
    use TdisModule, only: totim, delt
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: kstp !< time step number
    integer(I4B), intent(in) :: kper !< period number
    integer(I4B), intent(in) :: iout !< flag and unit number for the model listing file
    integer(I4B), intent(in) :: ibudfl !< flag indicating budget should be written
    !
    call this%budobj%write_budtable(kstp, kper, iout, ibudfl, totim, delt)
  end subroutine sfr_ot_bdsummary

  !> @brief Write the Courant-number summary table to the listing file
  !<
  subroutine sfr_fp(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: n
    real(DP) :: crmean
    !
    if (this%istorage == 1) then
      do n = 1, this%maxbound
        if (this%inamedbound == 1) then
          call this%couranttab%add_term(this%boundname(n))
        end if
        call this%couranttab%add_term(n)
        if (this%crmin(n) == DEP20) then
          call this%couranttab%add_term('--')
        else
          call this%couranttab%add_term(this%crmin(n))
        end if
        if (this%crmax(n) < DZERO) then
          call this%couranttab%add_term('--')
        else
          call this%couranttab%add_term(this%crmax(n))
        end if
        if (this%crcnt(n) > 0) then
          crmean = this%crsum(n) / real(this%crcnt(n), DP)
          call this%couranttab%add_term(crmean)
        else
          call this%couranttab%add_term('--')
        end if
      end do
    end if
  end subroutine sfr_fp

  !> @brief Submit the ATS time step for the most Courant-constraining reach
  !<
  subroutine sfr_dt(this)
    ! -- modules
    use TdisModule, only: kstp, kper, ats
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: nrmin
    real(DP) :: celerity
    real(DP) :: dt_n
    real(DP) :: dtmin
    character(len=LINELENGTH) :: msg
    !
    if (this%ats_courant == DNODATA) return
    if (this%istorage /= 1) return
    !
    dtmin = DNODATA
    nrmin = 0
    !
    do n = 1, this%maxbound
      call this%sfr_calc_celerity(n, this%dsflow(n), celerity)
      if (celerity > DZERO) then
        dt_n = this%ats_courant * this%length(n) / celerity
        if (dt_n < dtmin) then
          dtmin = dt_n
          nrmin = n
        end if
      end if
    end do
    !
    if (nrmin > 0) then
      write (msg, '(a,i0)') trim(this%packName)//'-REACH-', nrmin
      call ats%ats_submit_delt(kstp, kper, dtmin, trim(msg))
    end if
  end subroutine sfr_dt

  !> @brief Kinematic-wave celerity from a flow perturbation (0 if dry)
  !<
  subroutine sfr_calc_celerity(this, n, q, celerity)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: q !< reach flow
    real(DP), intent(out) :: celerity !< kinematic-wave celerity
    !
    celerity = sfr_rs_calc_celerity(this%sfr_args(), n, q)
  end subroutine sfr_calc_celerity

  !> @brief Deallocate package memory
  !!
  !!  Deallocate SFR package scalars and arrays.
  !<
  subroutine sfr_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    !
    ! -- deallocate arrays
    call mem_deallocate(this%qoutflow)
    call mem_deallocate(this%qextoutflow)
    deallocate (this%csfrbudget)
    call mem_deallocate(this%sfrname, 'SFRNAME', this%memoryPath)
    call mem_deallocate(this%dbuff)
    deallocate (this%cauxcbc)
    call mem_deallocate(this%qauxcbc)
    call mem_deallocate(this%iboundpak)
    call mem_deallocate(this%igwfnode)
    call mem_deallocate(this%igwftopnode)
    call mem_deallocate(this%length)
    call mem_deallocate(this%width)
    call mem_deallocate(this%strtop)
    call mem_deallocate(this%bthick)
    call mem_deallocate(this%slope)
    call mem_deallocate(this%nconnreach)
    call mem_deallocate(this%bedk_set)
    call mem_deallocate(this%manning_set)
    call mem_deallocate(this%ustrf_set)
    call mem_deallocate(this%width_set)
    call mem_deallocate(this%ftotnd)
    call mem_deallocate(this%usflow)
    call mem_deallocate(this%dsflow)
    call mem_deallocate(this%depth)
    call mem_deallocate(this%stage)
    call mem_deallocate(this%gwflow)
    call mem_deallocate(this%simevap)
    call mem_deallocate(this%simrunoff)
    call mem_deallocate(this%stage0)
    call mem_deallocate(this%usflow0)
    call mem_deallocate(this%denseterms)
    call mem_deallocate(this%viscratios)
    !
    ! -- stage, usflow, and dsflow for previous timestep
    if (this%istorage == 1) then
      call mem_deallocate(this%stageold)
      call mem_deallocate(this%dsflowold)
      call mem_deallocate(this%storage)
      call mem_deallocate(this%usinflow)
      call mem_deallocate(this%usinflowold)
      call mem_deallocate(this%xsaus)
      call mem_deallocate(this%xsads)
      call mem_deallocate(this%xsausold)
      call mem_deallocate(this%xsadsold)
      call mem_deallocate(this%xsa)
      call mem_deallocate(this%ikinup)
      call mem_deallocate(this%xsaold)
      call mem_deallocate(this%crmin)
      call mem_deallocate(this%crmax)
      call mem_deallocate(this%crsum)
      call mem_deallocate(this%crcnt)
      call mem_deallocate(this%itvd_upstream)
    end if
    !
    ! -- deallocate reach order and connection data
    call mem_deallocate(this%isfrorder)
    call mem_deallocate(this%ia)
    call mem_deallocate(this%ja)
    call mem_deallocate(this%idir)
    call mem_deallocate(this%idiv)
    call mem_deallocate(this%qconn)
    !
    nullify (this%rain)
    nullify (this%evap)
    nullify (this%inflow)
    nullify (this%runoff)
    nullify (this%sstage)
    nullify (this%hk)
    nullify (this%rough)
    nullify (this%ustrf)
    !
    ! -- deallocate diversion variables
    call mem_deallocate(this%iadiv)
    call mem_deallocate(this%divreach)
    if (associated(this%divcprior)) then
      deallocate (this%divcprior)
    end if
    ! -- divflow is package-owned only when empty (no diversions); it is not
    !    associated if the simulation stopped before it was set
    if (associated(this%divflow)) then
      if (size(this%divflow) == 0) then
        call mem_deallocate(this%divflow)
      else
        nullify (this%divflow)
      end if
    end if
    call mem_deallocate(this%divq)
    call mem_deallocate(this%ndiv)
    !
    ! -- deallocate cross-section data
    call mem_deallocate(this%ncrosspts)
    call mem_deallocate(this%iacross)
    call mem_deallocate(this%station)
    call mem_deallocate(this%xsheight)
    call mem_deallocate(this%xsrough)
    !
    ! -- deallocate budobj
    call this%budobj%budgetobject_da()
    deallocate (this%budobj)
    nullify (this%budobj)
    !
    ! -- deallocate stage table
    if (this%iprhed > 0) then
      call this%stagetab%table_da()
      deallocate (this%stagetab)
      nullify (this%stagetab)
    end if
    !
    ! -- deallocate Courant number table
    if (associated(this%couranttab)) then
      call this%couranttab%table_da()
      deallocate (this%couranttab)
      nullify (this%couranttab)
    end if
    !
    ! -- deallocate package csv table
    if (this%ipakcsv > 0) then
      if (associated(this%pakcsvtab)) then
        call this%pakcsvtab%table_da()
        deallocate (this%pakcsvtab)
        nullify (this%pakcsvtab)
      end if
    end if
    !
    ! -- deallocate scalars
    call mem_deallocate(this%ats_courant)
    call mem_deallocate(this%istorage)
    call mem_deallocate(this%storage_weight)
    call mem_deallocate(this%iprhed)
    call mem_deallocate(this%istageout)
    call mem_deallocate(this%ibudgetout)
    call mem_deallocate(this%ibudcsv)
    call mem_deallocate(this%ipakcsv)
    call mem_deallocate(this%idiversions)
    call mem_deallocate(this%maxsfrpicard)
    call mem_deallocate(this%maxsfrit)
    call mem_deallocate(this%bditems)
    call mem_deallocate(this%cbcauxitems)
    call mem_deallocate(this%unitconv)
    call mem_deallocate(this%lengthconv)
    call mem_deallocate(this%timeconv)
    call mem_deallocate(this%dmaxchg)
    call mem_deallocate(this%deps)
    call mem_deallocate(this%nconn)
    call mem_deallocate(this%icheck)
    call mem_deallocate(this%iconvchk)
    call mem_deallocate(this%idense)
    call mem_deallocate(this%ianynone)
    call mem_deallocate(this%ncrossptstot)
    nullify (this%gwfiss)
    !
    ! -- nullify SFR input context pointers (input context owns the memory)
    call this%input%destroy()
    !
    ! -- call base BndExtType deallocate
    call this%BndExtType%bnd_da()
  end subroutine sfr_da

  !> @brief Pre-compute the single upstream reach index for the TVD limiter
  !!
  !! Index 0 for reaches with zero or multiple upstream connections.
  !<
  subroutine sfr_precompute_tvd(this)
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: j
    integer(I4B) :: iup_count
    integer(I4B) :: m
    !
    do n = 1, this%maxbound
      iup_count = 0
      m = 0
      do j = this%ia(n) + 1, this%ia(n + 1) - 1
        if (this%idir(j) > 0) then
          iup_count = iup_count + 1
          m = this%ja(j)
        end if
      end do
      if (iup_count == 1) then
        this%itvd_upstream(n) = m
      else
        this%itvd_upstream(n) = 0
      end if
    end do
  end subroutine sfr_precompute_tvd

  !> @brief Define the list label for the package
  !!
  !!  Method defined the list label for the SFR package. The list label is
  !!  the heading that is written to iout when PRINT_INPUT option is used.
  !<
  subroutine define_listlabel(this)
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    !
    ! -- create the header list label
    this%listlabel = trim(this%filtyp)//' NO.'
    if (this%dis%ndim == 3) then
      write (this%listlabel, '(a, a7)') trim(this%listlabel), 'LAYER'
      write (this%listlabel, '(a, a7)') trim(this%listlabel), 'ROW'
      write (this%listlabel, '(a, a7)') trim(this%listlabel), 'COL'
    elseif (this%dis%ndim == 2) then
      write (this%listlabel, '(a, a7)') trim(this%listlabel), 'LAYER'
      write (this%listlabel, '(a, a7)') trim(this%listlabel), 'CELL2D'
    else
      write (this%listlabel, '(a, a7)') trim(this%listlabel), 'NODE'
    end if
    write (this%listlabel, '(a, a16)') trim(this%listlabel), 'STRESS RATE'
    if (this%inamedbound == 1) then
      write (this%listlabel, '(a, a16)') trim(this%listlabel), 'BOUNDARY NAME'
    end if
  end subroutine define_listlabel

  !
  ! -- Procedures related to observations (type-bound)

  !> @brief Determine if observations are supported.
  !!
  !! Function to determine if observations are supported by the SFR package.
  !! Observations are supported by the SFR package.
  !!
  !! @return  sfr_obs_supported       boolean indicating if observations are supported
  !<
  logical function sfr_obs_supported(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    !
    ! -- set boolean
    sfr_obs_supported = .true.
  end function sfr_obs_supported

  !> @brief Define the observation types available in the package
  !!
  !! Method to define the observation types available in the SFR package.
  !<
  subroutine sfr_df_obs(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: indx
    !
    ! -- Store obs type and assign procedure pointer
    !    for stage observation type.
    call this%obs%StoreObsType('stage', .false., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for inflow observation type.
    call this%obs%StoreObsType('inflow', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for inflow observation type.
    call this%obs%StoreObsType('ext-inflow', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for rainfall observation type.
    call this%obs%StoreObsType('rainfall', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for runoff observation type.
    call this%obs%StoreObsType('runoff', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for evaporation observation type.
    call this%obs%StoreObsType('evaporation', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for outflow observation type.
    call this%obs%StoreObsType('outflow', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for ext-outflow observation type.
    call this%obs%StoreObsType('ext-outflow', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for to-mvr observation type.
    call this%obs%StoreObsType('to-mvr', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for sfr-frommvr observation type.
    call this%obs%StoreObsType('from-mvr', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for sfr observation type.
    call this%obs%StoreObsType('sfr', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for upstream flow observation type.
    call this%obs%StoreObsType('upstream-flow', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for downstream flow observation type.
    call this%obs%StoreObsType('downstream-flow', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for depth observation type.
    call this%obs%StoreObsType('depth', .false., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for wetted-perimeter observation type.
    call this%obs%StoreObsType('wet-perimeter', .false., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for wetted-area observation type.
    call this%obs%StoreObsType('wet-area', .false., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for wetted-width observation type.
    call this%obs%StoreObsType('wet-width', .false., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
    !
    ! -- Store obs type and assign procedure pointer
    !    for maximum-width observation type.
    call this%obs%StoreObsType('max-width', .false., indx)
    this%obs%obsData(indx)%ProcessIdPtr => sfr_process_obsID
  end subroutine sfr_df_obs

  !> @brief Save observations for the package
  !!
  !! Method to save simulated values for the SFR package.
  !<
  subroutine sfr_bd_obs(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: j
    integer(I4B) :: n
    real(DP) :: v
    character(len=100) :: msg
    type(ObserveType), pointer :: obsrv => null()
    !
    ! Write simulated values for all sfr observations
    if (this%obs%npakobs > 0) then
      call this%obs%obs_bd_clear()
      do i = 1, this%obs%npakobs
        obsrv => this%obs%pakobs(i)%obsrv
        do j = 1, obsrv%indxbnds_count
          n = obsrv%indxbnds(j)
          v = DZERO
          select case (obsrv%ObsTypeId)
          case ('STAGE')
            v = this%stage(n)
          case ('TO-MVR')
            v = DNODATA
            if (this%imover == 1) then
              v = this%pakmvrobj%get_qtomvr(n)
              if (v > DZERO) then
                v = -v
              end if
            end if
          case ('FROM-MVR')
            v = DNODATA
            if (this%imover == 1) then
              v = this%pakmvrobj%get_qfrommvr(n)
            end if
          case ('EXT-INFLOW')
            v = this%inflow(n)
          case ('INFLOW')
            v = this%usflow(n)
          case ('OUTFLOW')
            v = this%qoutflow(n)
          case ('EXT-OUTFLOW')
            v = this%qextoutflow(n)
          case ('RAINFALL')
            if (this%iboundpak(n) /= 0) then
              v = this%rain(n)
            else
              v = DZERO
            end if
          case ('RUNOFF')
            v = this%simrunoff(n)
          case ('EVAPORATION')
            v = this%simevap(n)
          case ('SFR')
            v = this%gwflow(n)
          case ('UPSTREAM-FLOW')
            v = this%usflow(n)
            if (this%imover == 1) then
              v = v + this%pakmvrobj%get_qfrommvr(n)
            end if
          case ('DOWNSTREAM-FLOW')
            v = this%dsflow(n)
            if (v > DZERO) then
              v = -v
            end if
          case ('DEPTH')
            v = this%depth(n)
          case ('WET-PERIMETER')
            v = this%calc_perimeter_wet(n, this%depth(n))
          case ('WET-AREA')
            v = this%calc_area_wet(n, this%depth(n))
          case ('WET-WIDTH')
            v = this%calc_top_width_wet(n, this%depth(n))
          case ('MAX-WIDTH')
            v = this%calc_surface_area(n) / this%length(n)
          case default
            msg = 'Unrecognized observation type: '//trim(obsrv%ObsTypeId)
            call store_error(msg)
          end select
          call this%obs%SaveOneSimval(obsrv, v)
        end do
      end do
      !
      ! -- write summary of package error messages
      if (count_errors() > 0) then
        call store_error_filename(this%input_fname)
      end if
    end if
  end subroutine sfr_bd_obs

  !> @brief Read and prepare observations for a package
  !!
  !! Method to read and prepare observations for a SFR package.
  !<
  subroutine sfr_rp_obs(this)
    ! -- modules
    use TdisModule, only: kper
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: j
    integer(I4B) :: nn1
    character(len=LENBOUNDNAME) :: bname
    logical(LGP) :: jfound
    class(ObserveType), pointer :: obsrv => null()
    ! -- formats
10  format('Boundary "', a, '" for observation "', a, &
           '" is invalid in package "', a, '"')
30  format('Boundary name not provided for observation "', a, &
           '" in package "', a, '"')
    !
    ! -- process each package observation
    !    only done the first stress period since boundaries are fixed
    !    for the simulation
    if (kper == 1) then
      do i = 1, this%obs%npakobs
        obsrv => this%obs%pakobs(i)%obsrv
        !
        ! -- get node number 1
        nn1 = obsrv%NodeNumber
        if (nn1 == NAMEDBOUNDFLAG) then
          bname = obsrv%FeatureName
          if (bname /= '') then
            ! -- Observation location(s) is(are) based on a boundary name.
            !    Iterate through all boundaries to identify and store
            !    corresponding index(indices) in bound array.
            jfound = .false.
            if (this%inamedbound /= 0) then
              do j = 1, this%maxbound
                if (this%boundname(j) == bname) then
                  jfound = .true.
                  call obsrv%AddObsIndex(j)
                end if
              end do
            end if
            if (.not. jfound) then
              write (errmsg, 10) &
                trim(bname), trim(obsrv%name), trim(this%packName)
              call store_error(errmsg)
            end if
          else
            write (errmsg, 30) trim(obsrv%name), trim(this%packName)
            call store_error(errmsg)
          end if
        else if (nn1 < 1 .or. nn1 > this%maxbound) then
          write (errmsg, '(a,1x,a,1x,i0,1x,a,1x,i0,a)') &
            trim(adjustl(obsrv%ObsTypeId)), &
            'reach must be greater than 0 and less than or equal to', &
            this%maxbound, '(specified value is ', nn1, ')'
          call store_error(errmsg)
        else
          if (obsrv%indxbnds_count == 0) then
            call obsrv%AddObsIndex(nn1)
          else
            errmsg = 'Programming error in sfr_rp_obs'
            call store_error(errmsg)
          end if
        end if
        !
        ! -- catch non-cumulative observation assigned to observation defined
        !    by a boundname that is assigned to more than one element
        if (obsrv%ObsTypeId == 'STAGE' .or. &
            obsrv%ObsTypeId == 'DEPTH' .or. &
            obsrv%ObsTypeId == 'WET-PERIMETER' .or. &
            obsrv%ObsTypeId == 'WET-AREA' .or. &
            obsrv%ObsTypeId == 'WET-WIDTH' .or. &
            obsrv%ObsTypeId == 'MAX-WIDTH') then
          nn1 = obsrv%NodeNumber
          if (nn1 == NAMEDBOUNDFLAG) then
            if (obsrv%indxbnds_count > 1) then
              write (errmsg, '(a,3(1x,a))') &
                trim(adjustl(obsrv%ObsTypeId)), &
                'for observation', trim(adjustl(obsrv%Name)), &
                ' must be assigned to a reach with a unique boundname.'
              call store_error(errmsg)
            end if
          end if
        end if
        !
        ! -- check that node number 1 is valid; call store_error if not
        do j = 1, obsrv%indxbnds_count
          nn1 = obsrv%indxbnds(j)
          if (nn1 < 1 .or. nn1 > this%maxbound) then
            write (errmsg, '(a,1x,a,1x,i0,1x,a,1x,i0,a)') &
              trim(adjustl(obsrv%ObsTypeId)), &
              'reach must be greater than 0 and less than or equal to', &
              this%maxbound, '(specified value is ', nn1, ')'
            call store_error(errmsg)
          end if
        end do
      end do
      !
      ! -- evaluate if there are any observation errors
      if (count_errors() > 0) then
        call store_error_filename(this%input_fname)
      end if
    end if
  end subroutine sfr_rp_obs

  !
  ! -- Procedures related to observations (NOT type-bound)

  !> @brief Process observation IDs for a package
  !!
  !! Method to process observation ID strings for a SFR package.
  !<
  subroutine sfr_process_obsID(obsrv, dis, inunitobs, iout)
    ! -- dummy
    type(ObserveType), intent(inout) :: obsrv !< Observation object
    class(DisBaseType), intent(in) :: dis !< Discretization object
    integer(I4B), intent(in) :: inunitobs !< file unit number for the package observation file
    integer(I4B), intent(in) :: iout !< model listing file unit number
    ! -- local
    integer(I4B) :: nn1
    integer(I4B) :: icol
    integer(I4B) :: istart
    integer(I4B) :: istop
    character(len=LINELENGTH) :: string
    character(len=LENBOUNDNAME) :: bndname
    !
    ! -- initialize local variables
    string = obsrv%IDstring
    !
    ! -- Extract reach number from string and store it.
    !    If 1st item is not an integer(I4B), it should be a
    !    boundary name--deal with it.
    icol = 1
    !
    ! -- get reach number or boundary name
    call extract_idnum_or_bndname(string, icol, istart, istop, nn1, bndname)
    if (nn1 == NAMEDBOUNDFLAG) then
      obsrv%FeatureName = bndname
    end if
    !
    ! -- store reach number (NodeNumber)
    obsrv%NodeNumber = nn1
  end subroutine sfr_process_obsID

  !> @brief Solve reach continuity equation
  !!
  !! Method to solve the continuity equation for a SFR package reach.
  !<
  subroutine sfr_solve(this, n, h, hcof, rhs, update)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: h !< groundwater head in cell connected to reach
    real(DP), intent(inout) :: hcof !< coefficient term added to the diagonal
    real(DP), intent(inout) :: rhs !< right-hand side term
    logical(LGP), intent(in), optional :: update !< boolean indicating if the reach depth and stage variables should be updated to current iterate
    ! -- local
    integer(c_int) :: iupdate
    !
    iupdate = 1
    if (present(update)) then
      if (.not. update) iupdate = 0
    end if
    hcof = DZERO
    rhs = DZERO
    call sfr_rs_solve(this%sfr_args(), n, h, iupdate, hcof, rhs)
  end subroutine sfr_solve

  !> @brief Update flow terms
  !!
  !! Method to update downstream flow and groundwater leakage terms for
  !! a SFR package reach.
  !<
  subroutine sfr_update_flows(this, n, qd, qgwf)
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(inout) :: qd !< downstream reach flow
    real(DP), intent(in) :: qgwf !< groundwater leakage for reach
    !
    call sfr_rs_update_flows(this%sfr_args(), n, qd, qgwf)
  end subroutine sfr_update_flows

  !> @brief Calculate streamflow
  !!
  !! Method to calculate the streamflow using Manning's equation for a
  !! SFR package reach.
  !<
  subroutine sfr_calc_qman(this, n, depth, qman)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: depth !< reach depth
    real(DP), intent(inout) :: qman !< streamflow
    !
    qman = sfr_rs_calc_qman(this%sfr_args(), n, depth)
  end subroutine sfr_calc_qman

  !> @brief Calculate reach-aquifer conductance
  !!
  !! Method to calculate the reach-aquifer conductance for a SFR package reach.
  !<
  subroutine sfr_calc_cond(this, n, depth, cond, hsfr, h_temp)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: depth !< reach depth
    real(DP), intent(inout) :: cond !< reach-aquifer conductance
    real(DP), intent(in), optional :: hsfr !< stream stage
    real(DP), intent(in), optional :: h_temp !< head in gw cell
    !
    cond = sfr_rs_calc_cond(this%sfr_args(), n, depth, hsfr, h_temp)
  end subroutine sfr_calc_cond

  !> @brief Calculate the depth at the midpoint
  !!
  !! Method to calculate the depth at the midpoint of a reach.
  !<
  subroutine sfr_calc_reach_depth(this, n, q1, d1)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: q1 !< streamflow
    real(DP), intent(inout) :: d1 !< stream depth at midpoint of reach
    !
    d1 = sfr_rs_calc_reach_depth(this%sfr_args(), n, q1)
  end subroutine sfr_calc_reach_depth

  !> @brief Check unit conversion data
  !!
  !! Method to check unit conversion data for a SFR package. This method
  !! also calculates unitconv that is used in the Manning's equation.
  !<
  subroutine sfr_check_conversion(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    ! -- formats
    character(len=*), parameter :: fmtunitconv_error = &
      &"('SFR (',a,') UNIT_CONVERSION SPECIFIED VALUE (',g0,') AND', &
      &1x,'LENGTH_CONVERSION OR TIME_CONVERSION SPECIFIED.')"
    character(len=*), parameter :: fmtunitconv = &
      &"(1x,'SFR PACKAGE (',a,') CONVERSION DATA',&
      &/4x,'UNIT CONVERSION VALUE (',g0,').',/)"
    !
    ! -- check the reach data for simple errors
    if (this%lengthconv /= DNODATA .or. this%timeconv /= DNODATA) then
      if (this%unitconv /= DONE) then
        write (errmsg, fmtunitconv_error) &
          trim(adjustl(this%packName)), this%unitconv
        call store_error(errmsg)
      else
        if (this%lengthconv /= DNODATA) then
          this%unitconv = this%unitconv * this%lengthconv**DONETHIRD
        end if
        if (this%timeconv /= DNODATA) then
          this%unitconv = this%unitconv * this%timeconv
        end if
        write (this%iout, fmtunitconv) &
          trim(adjustl(this%packName)), this%unitconv
      end if
    end if
  end subroutine sfr_check_conversion

  !> @brief Check storage weight
  !!
  !! Method to check the kinematic storage weight for a SFR package.
  !! If the kinematic storage weight has not been set it is set to
  !! the default value.
  !<
  subroutine sfr_check_storage_weight(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- formats
    character(len=*), parameter :: fmtweight = &
      &"(1x,'SFR PACKAGE (',a,') SETTING DEFAULT',&
      &/4x,'STORAGE_WEIGHT VALUE (',g0,').',/)"
    !
    ! -- set storage weight if it has not been defined yet
    if (this%istorage == 1) then
      if (this%storage_weight == DNODATA) then
        this%storage_weight = DONE
        write (this%iout, fmtweight) &
          trim(adjustl(this%packName)), this%storage_weight
      end if
    end if
  end subroutine sfr_check_storage_weight

  !> @brief Check reach data
  !!
  !! Method to check specified data for a SFR package. This method
  !! also creates the tables used to print input data, if this
  !! option in enabled in the SFR package.
  !<
  subroutine sfr_check_reaches(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    character(len=5) :: crch
    character(len=10) :: cval
    character(len=30) :: nodestr
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: text
    integer(I4B) :: n
    integer(I4B) :: nn
    real(DP) :: btgwf
    real(DP) :: bt
    !
    ! -- setup inputtab tableobj
    if (this%iprpak /= 0) then
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') STATIC REACH DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(this%maxbound, 10, this%iout)
      text = 'NUMBER'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'CELLID'
      call this%inputtab%initialize_column(text, 20, alignment=TABLEFT)
      text = 'LENGTH'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'WIDTH'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'SLOPE'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'TOP'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'THICKNESS'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'HK'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'ROUGHNESS'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      text = 'UPSTREAM FRACTION'
      call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
    end if
    !
    ! -- check the reach data for simple errors
    do n = 1, this%maxbound
      write (crch, '(i5)') n
      nn = this%igwfnode(n)
      if (nn > 0) then
        btgwf = this%dis%bot(nn)
        call this%dis%noder_to_string(nn, nodestr)
      else
        nodestr = 'none'
      end if
      ! -- check reach length
      if (this%length(n) <= DZERO) then
        errmsg = 'Reach '//crch//' length must be greater than 0.0.'
        call store_error(errmsg)
      end if
      ! -- check reach width
      if (this%width(n) <= DZERO) then
        errmsg = 'Reach '//crch//' width must be greater than 0.0.'
        call store_error(errmsg)
      end if
      ! -- check reach slope
      if (this%slope(n) <= DZERO) then
        errmsg = 'Reach '//crch//' slope must be greater than 0.0.'
        call store_error(errmsg)
      end if
      ! -- check bed thickness and bed hk for reaches connected to GWF
      if (nn > 0) then
        bt = this%strtop(n) - this%bthick(n)
        if (bt <= btgwf .and. this%icheck /= 0) then
          write (cval, '(f10.4)') bt
          errmsg = 'Reach '//crch//' bed bottom (rtp-rbth ='// &
                   cval//') must be greater than the bottom of cell ('// &
                   nodestr
          write (cval, '(f10.4)') btgwf
          errmsg = trim(adjustl(errmsg))//'='//cval//').'
          call store_error(errmsg)
        end if
        if (this%hk(n) < DZERO) then
          errmsg = 'Reach '//crch//' hk must be greater than or equal to 0.0.'
          call store_error(errmsg)
        end if
      end if
      ! -- check reach roughness
      if (this%rough(n) <= DZERO) then
        errmsg = 'Reach '//crch//" Manning's roughness "// &
                 'coefficient must be greater than 0.0.'
        call store_error(errmsg)
      end if
      ! -- check reach upstream fraction
      if (this%ustrf(n) < DZERO) then
        errmsg = 'Reach '//crch//' upstream fraction must be greater '// &
                 'than or equal to 0.0.'
        call store_error(errmsg)
      end if
      ! -- write summary of reach information
      if (this%iprpak /= 0) then
        call this%inputtab%add_term(n)
        call this%inputtab%add_term(nodestr)
        call this%inputtab%add_term(this%length(n))
        call this%inputtab%add_term(this%width(n))
        call this%inputtab%add_term(this%slope(n))
        call this%inputtab%add_term(this%strtop(n))
        call this%inputtab%add_term(this%bthick(n))
        call this%inputtab%add_term(this%hk(n))
        call this%inputtab%add_term(this%rough(n))
        call this%inputtab%add_term(this%ustrf(n))
      end if
    end do
  end subroutine sfr_check_reaches

  !> @brief Check connection data
  !!
  !! Method to check connection data for a SFR package. This method
  !! also creates the tables used to print input data, if this
  !! option in enabled in the SFR package.
  !<
  subroutine sfr_check_connections(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    logical(LGP) :: lreorder
    character(len=5) :: crch
    character(len=5) :: crch2
    character(len=LINELENGTH) :: text
    character(len=LINELENGTH) :: title
    integer(I4B) :: n
    integer(I4B) :: nn
    integer(I4B) :: nc
    integer(I4B) :: i
    integer(I4B) :: ii
    integer(I4B) :: j
    integer(I4B) :: ifound
    integer(I4B) :: ierr
    integer(I4B) :: maxconn
    integer(I4B) :: ntabcol
    !
    ! -- determine if the reaches have been reordered
    lreorder = .FALSE.
    do j = 1, this%MAXBOUND
      n = this%isfrorder(j)
      if (n /= j) then
        lreorder = .TRUE.
        exit
      end if
    end do
    !
    ! -- write message that the solution order h
    if (lreorder) then
      write (this%iout, '(/,1x,a)') &
        trim(adjustl(this%text))//' PACKAGE ('// &
        trim(adjustl(this%packName))//') REACH SOLUTION HAS BEEN '// &
        'REORDERED USING A DAG'
      !
      ! -- print table
      if (this%iprpak /= 0) then
        !
        ! -- reset the input table object
        ntabcol = 2
        title = trim(adjustl(this%text))//' PACKAGE ('// &
                trim(adjustl(this%packName))//') REACH SOLUTION ORDER'
        call table_cr(this%inputtab, this%packName, title)
        call this%inputtab%table_df(this%maxbound, ntabcol, this%iout)
        text = 'ORDER'
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
        text = 'REACH'
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
        !
        ! -- upstream connection data
        do j = 1, this%maxbound
          n = this%isfrorder(j)
          call this%inputtab%add_term(j)
          call this%inputtab%add_term(n)
        end do
      end if
    end if
    !
    ! -- create input table for reach connections data
    if (this%iprpak /= 0) then
      !
      ! -- calculate the maximum number of connections
      maxconn = 0
      do n = 1, this%maxbound
        maxconn = max(maxconn, this%nconnreach(n))
      end do
      ntabcol = 1 + maxconn
      !
      ! -- reset the input table object
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') STATIC REACH CONNECTION DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(this%maxbound, ntabcol, this%iout)
      text = 'REACH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      do n = 1, maxconn
        write (text, '(a,1x,i6)') 'CONN', n
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      end do
    end if
    !
    ! -- verify every listed connection is reciprocated: if reach n lists
    ! -- reach nn, reach nn must list reach n back
    do n = 1, this%MAXBOUND
      write (crch, '(i5)') n
      eachconn: do i = this%ia(n) + 1, this%ia(n + 1) - 1
        nn = this%ja(i)
        write (crch2, '(i5)') nn
        ifound = 0
        connreach: do ii = this%ia(nn) + 1, this%ia(nn + 1) - 1
          nc = this%ja(ii)
          if (nc == n) then
            ifound = 1
            exit connreach
          end if
        end do connreach
        if (ifound /= 1) then
          errmsg = 'Reach '//crch//' is connected to '// &
                   'reach '//crch2//' but reach '//crch2// &
                   ' is not connected to reach '//crch//'.'
          call store_error(errmsg)
        end if
      end do eachconn
      !
      ! -- write connection data to the table
      if (this%iprpak /= 0) then
        call this%inputtab%add_term(n)
        do i = this%ia(n) + 1, this%ia(n + 1) - 1
          call this%inputtab%add_term(this%ja(i))
        end do
        nn = maxconn - this%nconnreach(n)
        do i = 1, nn
          call this%inputtab%add_term(' ')
        end do
      end if
    end do
    !
    ! -- verify upstream connections don't form a mutual pair: two reaches
    ! -- cannot each list the other as upstream
    ierr = 0
    do n = 1, this%maxbound
      write (crch, '(i5)') n
      eachconnv: do i = this%ia(n) + 1, this%ia(n + 1) - 1
        !
        ! -- skip downstream connections
        if (this%idir(i) < 0) cycle eachconnv
        nn = this%ja(i)
        write (crch2, '(i5)') nn
        connreachv: do ii = this%ia(nn) + 1, this%ia(nn + 1) - 1
          ! -- skip downstream connections
          if (this%idir(ii) < 0) cycle connreachv
          nc = this%ja(ii)
          !
          ! -- if nc == n then that means reach n is an upstream connection for
          !    reach nn and reach nn is an upstream connection for reach n
          if (nc == n) then
            ierr = ierr + 1
            errmsg = 'Reach '//crch//' is connected to '// &
                     'reach '//crch2//' but streamflow from reach '// &
                     crch//' to reach '//crch2//' is not permitted.'
            call store_error(errmsg)
            exit connreachv
          end if
        end do connreachv
      end do eachconnv
    end do
    !
    ! -- terminate if connectivity errors
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- check that downstream reaches for a reach are
    !    the upstream reaches for the reach
    do n = 1, this%maxbound
      write (crch, '(i5)') n
      eachconnds: do i = this%ia(n) + 1, this%ia(n + 1) - 1
        nn = this%ja(i)
        if (this%idir(i) > 0) cycle eachconnds
        write (crch2, '(i5)') nn
        ifound = 0
        connreachds: do ii = this%ia(nn) + 1, this%ia(nn + 1) - 1
          nc = this%ja(ii)
          if (nc == n) then
            if (this%idir(i) /= this%idir(ii)) then
              ifound = 1
            end if
            exit connreachds
          end if
        end do connreachds
        if (ifound /= 1) then
          errmsg = 'Reach '//crch//' downstream connected reach '// &
                   'is reach '//crch2//' but reach '//crch//' is not'// &
                   ' the upstream connected reach for reach '//crch2//'.'
          call store_error(errmsg)
        end if
      end do eachconnds
    end do
    !
    ! -- create input table for upstream and downstream connections
    if (this%iprpak /= 0) then
      !
      ! -- calculate the maximum number of upstream connections
      maxconn = 0
      do n = 1, this%maxbound
        ii = 0
        do i = this%ia(n) + 1, this%ia(n + 1) - 1
          if (this%idir(i) > 0) then
            ii = ii + 1
          end if
        end do
        maxconn = max(maxconn, ii)
      end do
      ntabcol = 1 + maxconn
      !
      ! -- reset the input table object
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') STATIC UPSTREAM REACH '// &
              'CONNECTION DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(this%maxbound, ntabcol, this%iout)
      text = 'REACH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      do n = 1, maxconn
        write (text, '(a,1x,i6)') 'UPSTREAM CONN', n
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      end do
      !
      ! -- upstream connection data
      do n = 1, this%maxbound
        call this%inputtab%add_term(n)
        ii = 0
        do i = this%ia(n) + 1, this%ia(n + 1) - 1
          if (this%idir(i) > 0) then
            call this%inputtab%add_term(this%ja(i))
            ii = ii + 1
          end if
        end do
        nn = maxconn - ii
        do i = 1, nn
          call this%inputtab%add_term(' ')
        end do
      end do
      !
      ! -- calculate the maximum number of downstream connections
      maxconn = 0
      do n = 1, this%maxbound
        ii = 0
        do i = this%ia(n) + 1, this%ia(n + 1) - 1
          if (this%idir(i) < 0) then
            ii = ii + 1
          end if
        end do
        maxconn = max(maxconn, ii)
      end do
      ntabcol = 1 + maxconn
      !
      ! -- reset the input table object
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') STATIC DOWNSTREAM '// &
              'REACH CONNECTION DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(this%maxbound, ntabcol, this%iout)
      text = 'REACH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      do n = 1, maxconn
        write (text, '(a,1x,i6)') 'DOWNSTREAM CONN', n
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      end do
      !
      ! -- downstream connection data
      do n = 1, this%maxbound
        call this%inputtab%add_term(n)
        ii = 0
        do i = this%ia(n) + 1, this%ia(n + 1) - 1
          if (this%idir(i) < 0) then
            call this%inputtab%add_term(this%ja(i))
            ii = ii + 1
          end if
        end do
        nn = maxconn - ii
        do i = 1, nn
          call this%inputtab%add_term(' ')
        end do
      end do
    end if
  end subroutine sfr_check_connections

  !> @brief Check diversions data
  !!
  !! Method to check diversion data for a SFR package. This method
  !! also creates the tables used to print input data, if this
  !! option in enabled in the SFR package.
  !<
  subroutine sfr_check_diversions(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: text
    character(len=5) :: crch
    character(len=5) :: cdiv
    character(len=5) :: crch2
    character(len=10) :: cprior
    integer(I4B) :: maxdiv
    integer(I4B) :: n
    integer(I4B) :: nn
    integer(I4B) :: nc
    integer(I4B) :: ii
    integer(I4B) :: idiv
    integer(I4B) :: ifound
    integer(I4B) :: jpos
    ! -- format
10  format('Diversion ', i0, ' of reach ', i0, &
           ' is invalid or has not been defined.')
    !
    ! -- write header
    if (this%iprpak /= 0) then
      !
      ! -- determine the maximum number of diversions
      maxdiv = 0
      do n = 1, this%maxbound
        maxdiv = maxdiv + this%ndiv(n)
      end do
      !
      ! -- reset the input table object
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') REACH DIVERSION DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(maxdiv, 4, this%iout)
      text = 'REACH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'DIVERSION'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'REACH 2'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'CPRIOR'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
    end if
    !
    ! -- check that diversion data are correct
    do n = 1, this%maxbound
      if (this%ndiv(n) < 1) cycle
      write (crch, '(i5)') n

      do idiv = 1, this%ndiv(n)
        !
        ! -- determine diversion index
        jpos = this%iadiv(n) + idiv - 1
        !
        ! -- write idiv to cdiv
        write (cdiv, '(i5)') idiv
        !
        !
        nn = this%divreach(jpos)
        write (crch2, '(i5)') nn
        !
        ! -- make sure diversion reach is connected to current reach
        ifound = 0
        if (nn < 1 .or. nn > this%maxbound) then
          write (errmsg, 10) idiv, n
          call store_error(errmsg)
          cycle
        end if
        connreach: do ii = this%ia(nn) + 1, this%ia(nn + 1) - 1
          nc = this%ja(ii)
          if (nc == n) then
            if (this%idir(ii) > 0) then
              ifound = 1
            end if
            exit connreach
          end if
        end do connreach
        if (ifound /= 1) then
          errmsg = 'Reach '//crch//' is not a upstream reach for '// &
                   'reach '//crch2//' as a result diversion '//cdiv// &
                   ' from reach '//crch//' to reach '//crch2// &
                   ' is not possible. Check reach connectivity.'
          call store_error(errmsg)
        end if
        ! -- iprior
        cprior = this%divcprior(jpos)
        !
        ! -- add terms to the table
        if (this%iprpak /= 0) then
          call this%inputtab%add_term(n)
          call this%inputtab%add_term(idiv)
          call this%inputtab%add_term(nn)
          call this%inputtab%add_term(cprior)
        end if
      end do
    end do
  end subroutine sfr_check_diversions

  !> @brief Check initial stage data
  !!
  !! Method to check initial data for a SFR package and calculates
  !! the initial upstream and downstream flows for the reach based
  !! on the initial staalso creates the tables used to print input
  !! data, if this option in enabled in the SFR package.
  !<
  subroutine sfr_check_initialstages(this)
    class(SfrType) :: this !< SfrType object

    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: text
    character(len=5) :: crch
    integer(I4B) :: n
    real(DP) :: qman
    real(DP) :: d

    ! skip check if storage is not activated
    if (this%istorage == 0) return

    ! write header
    if (this%iprpak /= 0) then
      !
      ! -- reset the input table object
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') REACH INITIAL STAGE DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(this%maxbound, 4, this%iout)
      text = 'REACH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'INITIAL STAGE'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'INITIAL DEPTH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      text = 'INITIAL FLOW'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
    end if
    !
    ! -- check that data are correct
    do n = 1, this%maxbound
      write (crch, '(i5)') n

      ! calculate the initial flows
      call this%sfr_calc_qman(n, this%depth(n), qman)
      this%usinflow(n) = qman
      this%dsflow(n) = qman
      call this%sfr_calc_reach_depth(n, qman, d)
      this%xsaus(n) = this%calc_area_wet(n, d)
      this%xsads(n) = this%xsaus(n)

      ! add terms to the table
      if (this%iprpak /= 0) then
        call this%inputtab%add_term(n)
        call this%inputtab%add_term(this%stage(n))
        call this%inputtab%add_term(this%depth(n))
        call this%inputtab%add_term(qman)
      end if
    end do
  end subroutine sfr_check_initialstages

  !> @brief Check upstream fraction data
  !!
  !! Method to check upstream fraction data for a SFR package.
  !! This method  also creates the tables used to print input data,
  !! if this option in enabled in the SFR package.
  !<
  subroutine sfr_check_ustrf(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: text
    logical(LGP) :: lcycle
    logical(LGP) :: ladd
    character(len=5) :: crch
    character(len=5) :: crch2
    character(len=10) :: cval
    integer(I4B) :: maxcols
    integer(I4B) :: npairs
    integer(I4B) :: ipair
    integer(I4B) :: i
    integer(I4B) :: n
    integer(I4B) :: n2
    integer(I4B) :: idiv
    integer(I4B) :: i0
    integer(I4B) :: i1
    integer(I4B) :: jpos
    integer(I4B) :: ids
    real(DP) :: f
    real(DP) :: rval
    !
    ! -- write table header
    if (this%iprpak /= 0) then
      !
      ! -- determine the maximum number of columns
      npairs = 0
      do n = 1, this%maxbound
        ipair = 0
        ec: do i = this%ia(n) + 1, this%ia(n + 1) - 1
          !
          ! -- skip upstream connections
          if (this%idir(i) > 0) cycle ec
          n2 = this%ja(i)
          !
          ! -- skip inactive downstream reaches
          if (this%iboundpak(n2) == 0) cycle ec
          !
          ! -- increment ipair and see if it exceeds npairs
          ipair = ipair + 1
          npairs = max(npairs, ipair)
        end do ec
      end do
      maxcols = 1 + npairs * 2
      !
      ! -- reset the input table object
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') CONNECTED REACH UPSTREAM '// &
              'FRACTION DATA'
      call table_cr(this%inputtab, this%packName, title)
      call this%inputtab%table_df(this%maxbound, maxcols, this%iout)
      text = 'REACH'
      call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
      do i = 1, npairs
        write (cval, '(i10)') i
        text = 'DOWNSTREAM REACH '//trim(adjustl(cval))
        call this%inputtab%initialize_column(text, 10, alignment=TABCENTER)
        text = 'FRACTION '//trim(adjustl(cval))
        call this%inputtab%initialize_column(text, 12, alignment=TABCENTER)
      end do
    end if
    !
    ! -- fill diversion number for each connection
    do n = 1, this%maxbound
      do idiv = 1, this%ndiv(n)
        i0 = this%iadiv(n)
        i1 = this%iadiv(n + 1) - 1
        do jpos = i0, i1
          do i = this%ia(n) + 1, this%ia(n + 1) - 1
            n2 = this%ja(i)
            if (this%divreach(jpos) == n2) then
              this%idiv(i) = jpos - i0 + 1
              exit
            end if
          end do
        end do
      end do
    end do
    !
    ! -- check that the upstream fraction for reach connected by
    !    a diversion is zero
    do n = 1, this%maxbound
      !
      ! -- determine the number of downstream reaches
      ids = 0
      do i = this%ia(n) + 1, this%ia(n + 1) - 1
        if (this%idir(i) < 0) then
          ids = ids + 1
        end if
      end do
      !
      ! -- evaluate the diversions
      do idiv = 1, this%ndiv(n)
        jpos = this%iadiv(n) + idiv - 1
        n2 = this%divreach(jpos)
        f = this%ustrf(n2)
        if (f /= DZERO) then
          write (errmsg, '(a,2(1x,i0,1x,a),1x,a,g0,a,2(1x,a))') &
            'Reach', n, 'is connected to reach', n2, 'by a diversion', &
            'but the upstream fraction is not equal to zero (', f, '). Check', &
            trim(this%packName), 'package diversion and package data.'
          if (ids > 1) then
            call store_error(errmsg)
          else
            write (warnmsg, '(a,3(1x,a))') &
              trim(warnmsg), &
              'A warning instead of an error is issued because', &
              'the reach is only connected to the diversion reach in the ', &
              'downstream direction.'
            call store_warning(warnmsg)
          end if
        end if
      end do
    end do
    !
    ! -- calculate the total fraction of connected reaches that are
    !    not diversions and check that the sum of upstream fractions
    !    is equal to 1 for each reach
    do n = 1, this%maxbound
      ids = 0
      rval = DZERO
      f = DZERO
      write (crch, '(i5)') n
      if (this%iprpak /= 0) then
        call this%inputtab%add_term(n)
      end if
      ipair = 0
      eachconn: do i = this%ia(n) + 1, this%ia(n + 1) - 1
        lcycle = .FALSE.
        !
        ! -- initialize downstream connection q
        this%qconn(i) = DZERO
        !
        ! -- skip upstream connections
        if (this%idir(i) > 0) then
          lcycle = .TRUE.
        end if
        n2 = this%ja(i)
        !
        ! -- skip inactive downstream reaches
        if (this%iboundpak(n2) == 0) then
          lcycle = .TRUE.
        end if
        if (lcycle) then
          cycle eachconn
        end if
        ipair = ipair + 1
        write (crch2, '(i5)') n2
        ids = ids + 1
        ladd = .true.
        f = f + this%ustrf(n2)
        write (cval, '(f10.4)') this%ustrf(n2)
        !
        ! -- write upstream fractions
        if (this%iprpak /= 0) then
          call this%inputtab%add_term(n2)
          call this%inputtab%add_term(this%ustrf(n2))
        end if
        eachdiv: do idiv = 1, this%ndiv(n)
          jpos = this%iadiv(n) + idiv - 1
          if (this%divreach(jpos) == n2) then
            ladd = .false.
            exit eachdiv
          end if
        end do eachdiv
        if (ladd) then
          rval = rval + this%ustrf(n2)
        end if
      end do eachconn
      this%ftotnd(n) = rval
      !
      ! -- write remaining table columns
      if (this%iprpak /= 0) then
        ipair = ipair + 1
        do i = ipair, npairs
          call this%inputtab%add_term('  ')
          call this%inputtab%add_term('  ')
        end do
      end if
      !
      ! -- evaluate if an error condition has occurred
      !    the sum of fractions is not equal to 1
      if (ids /= 0) then
        if (abs(f - DONE) > DEM6) then
          write (errmsg, '(a,1x,i0,1x,a,g0,a,3(1x,a))') &
            'Upstream fractions for reach ', n, 'is not equal to one (', f, &
            '). Check', trim(this%packName), 'package reach connectivity and', &
            'package data.'
          call store_error(errmsg)
        end if
      end if
    end do
  end subroutine sfr_check_ustrf

  !> @brief Apply a PERIOD setting value to reach n.
  !!
  !! Shared by sfr_rp and sfr_ad; DIVERSION is handled separately by
  !! both callers because its target index requires its own validation.
  !<
  subroutine sfr_set_period_value(this, i, n, setting)
    ! -- dummy
    class(SfrType), intent(inout) :: this
    integer(I4B), intent(in) :: i !< row index into input context arrays
    integer(I4B), intent(in) :: n !< reach number
    character(len=*), intent(in) :: setting !< uppercase mf6varname dispatch key
    !
    select case (trim(setting))
    case ('BEDK')
      this%bedk_set(n) = .true.
    case ('MANNING')
      this%manning_set(n) = .true.
    case ('WIDTH')
      this%width_set(n) = .true.
    case ('UPSTREAM_FRAC')
      this%ustrf_set(n) = .true.
    end select
  end subroutine sfr_set_period_value

  !> @brief Set the width of a reach and scale its cross-section stations
  !<
  subroutine sfr_set_width(this, n, w)
    ! -- dummy
    class(SfrType), intent(inout) :: this
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: w !< new reach width
    ! -- local
    integer(I4B) :: i0
    integer(I4B) :: i1
    !
    if (w <= DZERO) then
      write (errmsg, '(a,1x,i0,1x,a,g0,a)') &
        'Width of reach', n, 'must be greater than zero (', w, ').'
      call store_error(errmsg)
      return
    end if
    if (w == this%width(n)) return
    !
    ! -- the stations are the width times the cross-section fractions
    i0 = this%iacross(n)
    i1 = this%iacross(n + 1) - 1
    if (this%ncrosspts(n) == 1) then
      this%station(i0) = w
    else
      call scale_stations(this%ncrosspts(n), this%station(i0:i1), &
                          w / this%width(n))
    end if
    this%width(n) = w
  end subroutine sfr_set_width

  !> @brief Apply the current PERIOD WIDTH and time-series RWID values
  !!
  !! A PERIOD WIDTH takes precedence over a time series on RWID.
  !<
  subroutine sfr_update_widths(this)
    ! -- dummy
    class(SfrType), intent(inout) :: this
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: n
    !
    do i = 1, this%maxbound
      n = this%pkg_ifno(i)
      if (this%width_set(n)) then
        call this%sfr_set_width(n, this%input%width(n))
      else if (this%input%rwid_tslink(i) /= 0) then
        call this%sfr_set_width(n, this%input%rwid(i))
      end if
    end do
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine sfr_update_widths

  !> @brief Setup budget object for package
  !!
  !! Method to set up the budget object that stores all the sfr flows
  !! The terms listed here must correspond in number and order to the ones
  !! listed in the sfr_fill_budobj method.
  !<
  subroutine sfr_setup_budobj(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: nbudterm
    integer(I4B) :: i
    integer(I4B) :: n
    integer(I4B) :: n1
    integer(I4B) :: n2
    integer(I4B) :: maxlist
    integer(I4B) :: naux
    integer(I4B) :: idx
    real(DP) :: q
    character(len=LENBUDTXT) :: text
    character(len=LENBUDTXT), dimension(1) :: auxtxt
    !
    ! -- Determine the number of sfr budget terms. These are fixed for
    !    the simulation and cannot change.  This includes FLOW-JA-FACE
    !    so they can be written to the binary budget files, but these internal
    !    flows are not included as part of the budget table.
    nbudterm = 8
    if (this%imover == 1) nbudterm = nbudterm + 2
    if (this%naux > 0) nbudterm = nbudterm + 1
    !
    ! -- set up budobj
    call budgetobject_cr(this%budobj, this%packName)
    call this%budobj%budgetobject_df(this%maxbound, nbudterm, 0, 0, &
                                     ibudcsv=this%ibudcsv)
    idx = 0
    !
    ! -- Go through and set up each budget term
    text = '    FLOW-JA-FACE'
    idx = idx + 1
    maxlist = this%nconn
    naux = 1
    auxtxt(1) = '       FLOW-AREA'
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux, auxtxt)
    !
    ! -- store connectivity
    call this%budobj%budterm(idx)%reset(this%nconn)
    q = DZERO
    do n = 1, this%maxbound
      n1 = n
      do i = this%ia(n) + 1, this%ia(n + 1) - 1
        n2 = this%ja(i)
        call this%budobj%budterm(idx)%update_term(n1, n2, q)
      end do
    end do
    !
    ! --
    text = '             GWF'
    idx = idx + 1
    maxlist = this%maxbound - this%ianynone
    naux = 1
    auxtxt(1) = '       FLOW-AREA'
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%name_model, &
                                             maxlist, .false., .true., &
                                             naux, auxtxt)
    call this%budobj%budterm(idx)%reset(maxlist)
    q = DZERO
    do n = 1, this%maxbound
      n2 = this%igwfnode(n)
      if (n2 > 0) then
        call this%budobj%budterm(idx)%update_term(n, n2, q)
      end if
    end do
    !
    ! --
    text = '        RAINFALL'
    idx = idx + 1
    maxlist = this%maxbound
    naux = 0
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux)
    !
    ! --
    text = '     EVAPORATION'
    idx = idx + 1
    maxlist = this%maxbound
    naux = 0
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux)
    !
    ! --
    text = '          RUNOFF'
    idx = idx + 1
    maxlist = this%maxbound
    naux = 0
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux)
    !
    ! --
    text = '      EXT-INFLOW'
    idx = idx + 1
    maxlist = this%maxbound
    naux = 0
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux)
    !
    ! --
    text = '     EXT-OUTFLOW'
    idx = idx + 1
    maxlist = this%maxbound
    naux = 0
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux)
    !
    ! --
    text = '         STORAGE'
    idx = idx + 1
    maxlist = this%maxbound
    naux = 1
    auxtxt(1) = '          VOLUME'
    call this%budobj%budterm(idx)%initialize(text, &
                                             this%name_model, &
                                             this%packName, &
                                             this%name_model, &
                                             this%packName, &
                                             maxlist, .false., .false., &
                                             naux, auxtxt)
    !
    ! --
    if (this%imover == 1) then
      !
      ! --
      text = '        FROM-MVR'
      idx = idx + 1
      maxlist = this%maxbound
      naux = 0
      call this%budobj%budterm(idx)%initialize(text, &
                                               this%name_model, &
                                               this%packName, &
                                               this%name_model, &
                                               this%packName, &
                                               maxlist, .false., .false., &
                                               naux)
      !
      ! --
      text = '          TO-MVR'
      idx = idx + 1
      maxlist = this%maxbound
      naux = 0
      call this%budobj%budterm(idx)%initialize(text, &
                                               this%name_model, &
                                               this%packName, &
                                               this%name_model, &
                                               this%packName, &
                                               maxlist, .false., .false., &
                                               naux)
    end if
    !
    ! --
    naux = this%naux
    if (naux > 0) then
      !
      ! --
      text = '       AUXILIARY'
      idx = idx + 1
      maxlist = this%maxbound
      call this%budobj%budterm(idx)%initialize(text, &
                                               this%name_model, &
                                               this%packName, &
                                               this%name_model, &
                                               this%packName, &
                                               maxlist, .false., .false., &
                                               naux, this%auxname)
    end if
    !
    ! -- if sfr flow for each reach are written to the listing file
    if (this%iprflow /= 0) then
      call this%budobj%flowtable_df(this%iout, cellids='GWF')
    end if
  end subroutine sfr_setup_budobj

  !> @brief Copy flow terms into budget object for package
  !!
  !! Method to copy flows into the budget object that stores all the sfr flows
  !! The terms listed here must correspond in number and order to the ones
  !! added in the sfr_setup_budobj method.
  !<
  subroutine sfr_fill_budobj(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: naux
    integer(I4B) :: i
    integer(I4B) :: n
    integer(I4B) :: n1
    integer(I4B) :: n2
    integer(I4B) :: ii
    integer(I4B) :: idx
    integer(I4B) :: idiv
    integer(I4B) :: jpos
    real(DP) :: q
    real(DP) :: qt
    real(DP) :: d
    real(DP) :: ca
    real(DP) :: a
    real(DP) :: wp
    real(DP) :: l
    !
    ! -- initialize counter
    idx = 0
    !
    ! -- FLOW JA FACE
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%nconn)
    do n = 1, this%maxbound
      n1 = n
      q = DZERO
      ca = DZERO
      do i = this%ia(n) + 1, this%ia(n + 1) - 1
        n2 = this%ja(i)
        if (this%iboundpak(n) /= 0) then
          ! flow to downstream reaches
          if (this%idir(i) < 0) then
            qt = this%dsflow(n)
            q = -this%qconn(i)
            ! flow from upstream reaches
          else
            qt = this%usflow(n)
            do ii = this%ia(n2) + 1, this%ia(n2 + 1) - 1
              if (this%idir(ii) > 0) cycle
              if (this%ja(ii) /= n) cycle
              q = this%qconn(ii)
              exit
            end do
          end if
          ! calculate flow area
          call this%sfr_calc_reach_depth(n, qt, d)
          ca = this%calc_area_wet(n, d)
        else
          q = DZERO
          ca = DZERO
        end if
        this%qauxcbc(1) = ca
        call this%budobj%budterm(idx)%update_term(n1, n2, q, this%qauxcbc)
      end do
    end do
    !
    ! -- GWF (LEAKAGE)
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound - this%ianynone)
    do n = 1, this%maxbound
      n2 = this%igwfnode(n)
      if (n2 > 0) then
        if (this%iboundpak(n) /= 0) then
          ! -- calc_perimeter_wet() does not enforce depth dependence
          if (this%depth(n) > DZERO) then
            wp = this%calc_perimeter_wet(n, this%depth(n))
          else
            wp = DZERO
          end if
          l = this%length(n)
          a = wp * l
          this%qauxcbc(1) = a
          q = -this%gwflow(n)
        else
          this%qauxcbc(1) = DZERO
          q = DZERO
        end if
        call this%budobj%budterm(idx)%update_term(n, n2, q, this%qauxcbc)
      end if
    end do
    !
    ! -- RAIN
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound)
    do n = 1, this%maxbound
      if (this%iboundpak(n) /= 0) then
        a = this%calc_surface_area(n)
        q = this%rain(n) * a
      else
        q = DZERO
      end if
      call this%budobj%budterm(idx)%update_term(n, n, q)
    end do
    !
    ! -- EVAPORATION
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound)
    do n = 1, this%maxbound
      if (this%iboundpak(n) /= 0) then
        q = -this%simevap(n)
      else
        q = DZERO
      end if
      call this%budobj%budterm(idx)%update_term(n, n, q)
    end do
    !
    ! -- RUNOFF
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound)
    do n = 1, this%maxbound
      if (this%iboundpak(n) /= 0) then
        q = this%simrunoff(n)
      else
        q = DZERO
      end if
      call this%budobj%budterm(idx)%update_term(n, n, q)
    end do
    !
    ! -- INFLOW
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound)
    do n = 1, this%maxbound
      if (this%iboundpak(n) /= 0) then
        q = this%inflow(n)
      else
        q = DZERO
      end if
      call this%budobj%budterm(idx)%update_term(n, n, q)
    end do
    !
    ! -- EXTERNAL OUTFLOW
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound)
    do n = 1, this%maxbound
      q = DZERO
      if (this%iboundpak(n) /= 0) then
        do i = this%ia(n) + 1, this%ia(n + 1) - 1
          if (this%idir(i) > 0) cycle
          idiv = this%idiv(i)
          if (idiv > 0) then
            jpos = this%iadiv(n) + idiv - 1
            q = q + this%divq(jpos)
          else
            q = q + this%qconn(i)
          end if
        end do
        q = q - this%dsflow(n)
        if (this%imover == 1) then
          q = q + this%pakmvrobj%get_qtomvr(n)
        end if
      else
        if (this%imover == 1) then
          q = this%pakmvrobj%get_qfrommvr(n)
        end if
      end if
      call this%budobj%budterm(idx)%update_term(n, n, q)
    end do
    !
    ! -- STORAGE
    idx = idx + 1
    call this%budobj%budterm(idx)%reset(this%maxbound)
    do n = 1, this%maxbound
      q = DZERO
      if (this%iboundpak(n) /= 0) then
        if (this%istorage == 1 .and. this%iboundpak(n) > 0) then
          ! -- the water held in the reach, from the area the storage
          !    term is calculated from
          this%qauxcbc(1) = this%xsa(n) * this%length(n)
        else
          d = this%depth(n)
          a = this%calc_surface_area_wet(n, d)
          this%qauxcbc(1) = a * d
        end if
        if (this%gwfiss == 0 .and. this%istorage == 1) then
          q = this%storage(n)
        end if
      else
        q = DZERO
        this%qauxcbc(1) = DZERO
      end if
      call this%budobj%budterm(idx)%update_term(n, n, q, this%qauxcbc)
    end do
    !
    ! -- MOVER
    if (this%imover == 1) then
      !
      ! -- FROM MOVER
      idx = idx + 1
      call this%budobj%budterm(idx)%reset(this%maxbound)
      do n = 1, this%maxbound
        q = DZERO
        if (this%iboundpak(n) /= 0) then
          q = this%pakmvrobj%get_qfrommvr(n)
        end if
        call this%budobj%budterm(idx)%update_term(n, n, q)
      end do
      !
      ! -- TO MOVER
      idx = idx + 1
      call this%budobj%budterm(idx)%reset(this%maxbound)
      do n = 1, this%maxbound
        if (this%iboundpak(n) /= 0) then
          q = this%pakmvrobj%get_qtomvr(n)
          if (q > DZERO) then
            q = -q
          end if
        else
          q = DZERO
        end if
        call this%budobj%budterm(idx)%update_term(n, n, q)
      end do
    end if
    !
    ! -- AUXILIARY VARIABLES
    naux = this%naux
    if (naux > 0) then
      idx = idx + 1
      call this%budobj%budterm(idx)%reset(this%maxbound)
      do n = 1, this%maxbound
        q = DZERO
        call this%budobj%budterm(idx)%update_term(n, n, q, this%auxvar(:, n))
      end do
    end if
    !
    ! --Terms are filled, now accumulate them for this time step
    call this%budobj%accumulate_terms()
  end subroutine sfr_fill_budobj

  !> @brief Setup stage table object for package
  !!
  !! Method to set up the table object that is used to write the sfr
  !! stage data. The terms listed here must correspond in number and
  !! order to the ones written to the stage table in the sfr_ot method.
  !<
  subroutine sfr_setup_tableobj(this)
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- local
    integer(I4B) :: nterms
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: text
    !
    ! -- setup stage table
    if (this%iprhed > 0) then
      !
      ! -- Determine the number of sfr budget terms. These are fixed for
      !    the simulation and cannot change.  This includes FLOW-JA-FACE
      !    so they can be written to the binary budget files, but these internal
      !    flows are not included as part of the budget table.
      nterms = 8
      if (this%inamedbound == 1) then
        nterms = nterms + 1
      end if
      !
      ! -- set up table title
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') STAGES FOR EACH CONTROL VOLUME'
      !
      ! -- set up stage tableobj
      call table_cr(this%stagetab, this%packName, title)
      call this%stagetab%table_df(this%maxbound, nterms, this%iout, &
                                  transient=.TRUE.)
      !
      ! -- Go through and set up table budget term
      if (this%inamedbound == 1) then
        text = 'NAME'
        call this%stagetab%initialize_column(text, LENBOUNDNAME, &
                                             alignment=TABLEFT)
      end if
      !
      ! -- reach number
      text = 'NUMBER'
      call this%stagetab%initialize_column(text, 10, alignment=TABCENTER)
      !
      ! -- cellids
      text = 'CELLID'
      call this%stagetab%initialize_column(text, 20, alignment=TABLEFT)
      !
      ! -- reach stage
      text = 'STAGE'
      call this%stagetab%initialize_column(text, 12, alignment=TABCENTER)
      !
      ! -- reach depth
      text = 'DEPTH'
      call this%stagetab%initialize_column(text, 12, alignment=TABCENTER)
      !
      ! -- reach width
      text = 'WIDTH'
      call this%stagetab%initialize_column(text, 12, alignment=TABCENTER)
      !
      ! -- gwf head
      text = 'GWF HEAD'
      call this%stagetab%initialize_column(text, 12, alignment=TABCENTER)
      !
      ! -- streambed conductance
      text = 'STREAMBED CONDUCTANCE'
      call this%stagetab%initialize_column(text, 12, alignment=TABCENTER)
      !
      ! -- streambed gradient
      text = 'STREAMBED GRADIENT'
      call this%stagetab%initialize_column(text, 12, alignment=TABCENTER)
    end if
    !
    ! -- setup Courant number table
    if (this%istorage == 1) then
      nterms = 4
      if (this%inamedbound == 1) then
        nterms = nterms + 1
      end if
      !
      ! -- set up table title
      title = trim(adjustl(this%text))//' PACKAGE ('// &
              trim(adjustl(this%packName))//') COURANT NUMBER FOR EACH REACH'
      !
      ! -- set up Courant tableobj
      call table_cr(this%couranttab, this%packName, title)
      call this%couranttab%table_df(this%maxbound, nterms, this%iout)
      !
      if (this%inamedbound == 1) then
        text = 'NAME'
        call this%couranttab%initialize_column(text, LENBOUNDNAME, &
                                               alignment=TABLEFT)
      end if
      !
      ! -- reach number
      text = 'NUMBER'
      call this%couranttab%initialize_column(text, 10, alignment=TABCENTER)
      !
      ! -- minimum Courant number
      text = 'MINIMUM'
      call this%couranttab%initialize_column(text, 16, alignment=TABCENTER)
      !
      ! -- maximum Courant number
      text = 'MAXIMUM'
      call this%couranttab%initialize_column(text, 16, alignment=TABCENTER)
      !
      ! -- mean Courant number
      text = 'MEAN'
      call this%couranttab%initialize_column(text, 16, alignment=TABCENTER)
    end if
  end subroutine sfr_setup_tableobj

  ! -- reach geometry functions

  !> @brief Calculate wetted area
  !!
  !! Function to calculate the wetted area for a SFR package reach.
  !<
  function calc_area_wet(this, n, depth)
    ! -- return variable
    real(DP) :: calc_area_wet !< wetted area
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: depth !< reach depth
    !
    calc_area_wet = sfr_rs_geometry(this%sfr_args(), 1, n, depth)
  end function calc_area_wet

  !> @brief Calculate wetted perimeter
  !!
  !! Function to calculate the wetted perimeter for a SFR package reach.
  !<
  function calc_perimeter_wet(this, n, depth)
    ! -- return variable
    real(DP) :: calc_perimeter_wet !< wetted perimeter
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: depth !< reach depth
    !
    calc_perimeter_wet = sfr_rs_geometry(this%sfr_args(), 2, n, depth)
  end function calc_perimeter_wet

  !> @brief Calculate maximum surface area
  !!
  !! Function to calculate the maximum surface area for a SFR package reach.
  !<
  function calc_surface_area(this, n)
    ! -- return variable
    real(DP) :: calc_surface_area !< surface area
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    !
    calc_surface_area = sfr_rs_geometry(this%sfr_args(), 3, n, DZERO)
  end function calc_surface_area

  !> @brief Calculate wetted surface area
  !!
  !! Function to calculate the wetted surface area for a SFR package reach.
  !<
  function calc_surface_area_wet(this, n, depth)
    ! -- return variable
    real(DP) :: calc_surface_area_wet !< wetted surface area
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: depth !< reach depth
    !
    calc_surface_area_wet = sfr_rs_geometry(this%sfr_args(), 4, n, depth)
  end function calc_surface_area_wet

  !> @brief Calculate wetted top width
  !!
  !! Function to calculate the wetted top width for a SFR package reach.
  !<
  function calc_top_width_wet(this, n, depth)
    ! -- return variable
    real(DP) :: calc_top_width_wet !< wetted top width
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    integer(I4B), intent(in) :: n !< reach number
    real(DP), intent(in) :: depth !< reach depth
    !
    calc_top_width_wet = sfr_rs_geometry(this%sfr_args(), 5, n, depth)
  end function calc_top_width_wet

  !> @brief Activate density terms
  !!
  !! Method to activate addition of density terms for a SFR package reach.
  !<
  subroutine sfr_activate_density(this)
    ! -- modules
    use MemoryManagerModule, only: mem_reallocate
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: j
    !
    ! -- Set idense and reallocate denseterms to be of size MAXBOUND
    this%idense = 1
    call mem_reallocate(this%denseterms, 3, this%MAXBOUND, 'DENSETERMS', &
                        this%memoryPath)
    do i = 1, this%maxbound
      do j = 1, 3
        this%denseterms(j, i) = DZERO
      end do
    end do
    write (this%iout, '(/1x,a)') 'DENSITY TERMS HAVE BEEN ACTIVATED FOR SFR &
      &PACKAGE: '//trim(adjustl(this%packName))
  end subroutine sfr_activate_density

  !> @brief Activate viscosity terms
  !!
  !! Method to activate addition of viscosity terms for exchange
  !! with groundwater along a SFR package reach.
  !<
  subroutine sfr_activate_viscosity(this)
    ! -- modules
    use MemoryManagerModule, only: mem_reallocate
    ! -- dummy
    class(SfrType), intent(inout) :: this !< SfrType object
    ! -- local
    integer(I4B) :: i
    integer(I4B) :: j
    !
    ! -- Set ivsc and reallocate viscratios to be of size MAXBOUND
    this%ivsc = 1
    call mem_reallocate(this%viscratios, 2, this%MAXBOUND, 'VISCRATIOS', &
                        this%memoryPath)
    do i = 1, this%maxbound
      do j = 1, 2
        this%viscratios(j, i) = DONE
      end do
    end do
    write (this%iout, '(/1x,a)') 'VISCOSITY HAS BEEN ACTIVATED FOR SFR &
      &PACKAGE: '//trim(adjustl(this%packName))
  end subroutine sfr_activate_viscosity

  !> @brief Bind SfrInputType PERIOD pointers to input context arrays.
  !!
  !! Called once from sfr_ar; PACKAGEDATA pointers are set separately
  !! in sfr_source_packagedata.
  !<
  subroutine sfr_input_init(this, mempath, naux)
    use MemoryManagerModule, only: mem_setptr
    class(SfrInputType), intent(inout) :: this
    character(len=*), intent(in) :: mempath
    integer(I4B), intent(in) :: naux
    call mem_setptr(this%nbound, 'NBOUND', mempath)
    call mem_setptr(this%ifno, 'IFNO', mempath)
    call mem_setptr(this%setting, 'SETTING', mempath)
    call mem_setptr(this%status, 'STATUS', mempath)
    call mem_setptr(this%idv, 'IDV', mempath)
    call mem_setptr(this%tab6_filename, 'TAB6_FILENAME', mempath)
    call mem_setptr(this%width, 'WIDTH', mempath)
    if (naux > 0) then
      call mem_setptr(this%auxname, 'AUXNAME', mempath)
      call mem_setptr(this%auxval, 'AUXVAL', mempath)
    end if
  end subroutine sfr_input_init

  !> @brief Nullify all SfrInputType pointers.
  !<
  subroutine sfr_input_destroy(this)
    class(SfrInputType), intent(inout) :: this
    nullify (this%rhk)
    nullify (this%man)
    nullify (this%ustrf)
    nullify (this%rwid)
    nullify (this%rhk_tslink)
    nullify (this%man_tslink)
    nullify (this%ustrf_tslink)
    nullify (this%rwid_tslink)
    nullify (this%width)
    nullify (this%nbound)
    nullify (this%ifno)
    nullify (this%status)
    nullify (this%setting)
    nullify (this%idv)
    nullify (this%tab6_filename)
    nullify (this%auxname)
    nullify (this%auxval)
  end subroutine sfr_input_destroy

  !> @brief Arguments of the stages run from Rust
  !!
  !! Rust runs the cf, fc, Newton-Raphson, flow, and budget stages with
  !! these arguments; the Fortran fills the budget object after the flow
  !! stage.
  !<
  function sfr_cf_args(this) result(a)
    class(SfrType), target :: this
    type(BndCfArgsType) :: a
    !
    a = this%cf_args_rs(BND_CF_SFR)
    if (a%kind /= BND_CF_SFR) return
    this%rsargs = this%sfr_args()
    a%sfr = c_loc(this%rsargs)
  end function sfr_cf_args

  !> @brief The scalars and arrays of the package for Rust
  !<
  function sfr_args(this) result(a)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(SfrType) :: this !< SfrType object
    ! -- return
    type(SfrArgsType) :: a
    !
    a%nodes = size(this%ibound)
    a%maxbound = this%maxbound
    a%nconn = size(this%ja)
    a%ncross = size(this%station)
    a%ndiv = size(this%divflow)
    a%imover = this%imover
    a%ivsc = this%ivsc
    a%idense = this%idense
    a%gwfiss = this%gwfiss
    a%istorage = this%istorage
    a%maxsfrit = this%maxsfrit
    a%maxsfrpicard = this%maxsfrpicard
    a%ats_courant = this%ats_courant
    a%unitconv = this%unitconv
    a%deps = this%deps
    a%dmaxchg = this%dmaxchg
    a%storage_weight = this%storage_weight
    a%delt = DZERO
    if (associated(delt)) a%delt = delt
    a%ibound = c_loc(this%ibound)
    a%iboundpak = c_loc(this%iboundpak)
    a%igwfnode = c_loc(this%igwfnode)
    a%ia = c_loc(this%ia)
    a%ja = c_loc(this%ja)
    a%idir = c_loc(this%idir)
    a%idiv = c_loc(this%idiv)
    a%qconn = c_loc(this%qconn)
    a%length = c_loc(this%length)
    a%strtop = c_loc(this%strtop)
    a%bthick = c_loc(this%bthick)
    a%hk = c_loc(this%hk)
    a%slope = c_loc(this%slope)
    a%rough = c_loc(this%rough)
    a%ustrf = c_loc(this%ustrf)
    a%ftotnd = c_loc(this%ftotnd)
    a%rain = c_loc(this%rain)
    a%evap = c_loc(this%evap)
    a%inflow = c_loc(this%inflow)
    a%runoff = c_loc(this%runoff)
    a%sstage = c_loc(this%sstage)
    a%ncrosspts = c_loc(this%ncrosspts)
    a%iacross = c_loc(this%iacross)
    a%station = c_loc(this%station)
    a%xsheight = c_loc(this%xsheight)
    a%xsrough = c_loc(this%xsrough)
    a%iadiv = c_loc(this%iadiv)
    a%divcprior = c_loc(this%divcprior)
    a%divflow = c_loc(this%divflow)
    a%divq = c_loc(this%divq)
    a%usflow = c_loc(this%usflow)
    a%dsflow = c_loc(this%dsflow)
    a%dsflowold = c_loc(this%dsflowold)
    a%usinflow = c_loc(this%usinflow)
    a%usinflowold = c_loc(this%usinflowold)
    a%xsausold = c_null_ptr
    a%xsadsold = c_null_ptr
    a%xsaold = c_null_ptr
    a%ikinup = c_null_ptr
    if (this%istorage == 1) then
      a%xsausold = c_loc(this%xsausold)
      a%xsadsold = c_loc(this%xsadsold)
      a%xsaold = c_loc(this%xsaold)
      a%ikinup = c_loc(this%ikinup)
    end if
    a%itvd_upstream = c_loc(this%itvd_upstream)
    a%crmin = c_loc(this%crmin)
    a%crmax = c_loc(this%crmax)
    a%crsum = c_loc(this%crsum)
    a%crcnt = c_loc(this%crcnt)
    a%depth = c_loc(this%depth)
    a%stage = c_loc(this%stage)
    a%stageold = c_loc(this%stageold)
    a%gwflow = c_loc(this%gwflow)
    a%simevap = c_loc(this%simevap)
    a%simrunoff = c_loc(this%simrunoff)
    a%storage = c_loc(this%storage)
    a%denseterms = c_loc(this%denseterms)
    a%viscratios = c_loc(this%viscratios)
    a%qfrommvr = c_null_ptr
    a%qformvr = c_null_ptr
    a%qtomvr = c_null_ptr
    if (this%imover == 1) then
      a%qfrommvr = c_loc(this%pakmvrobj%qfrommvr)
      a%qformvr = c_loc(this%pakmvrobj%qformvr)
      a%qtomvr = c_loc(this%pakmvrobj%qtomvr)
    end if
  end function sfr_args

end module SfrModule
