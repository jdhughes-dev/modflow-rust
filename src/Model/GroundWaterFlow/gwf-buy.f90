! Buoyancy Package for representing variable-density groundwater flow
! The BUY Package does not work yet with the NPF XT3D option

module GwfBuyModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use KindModule, only: DP, I4B
  use SimModule, only: store_error, count_errors, store_error_filename
  use MemoryManagerModule, only: mem_allocate, mem_reallocate, &
                                 mem_deallocate
  use ConstantsModule, only: DHALF, DZERO, DONE, LENMODELNAME, &
                             LENAUXNAME, DHNOFLO, MAXCHARLEN, LINELENGTH
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use GwfNpfModule, only: GwfNpfType, NpfArgsType
  use GwfBuyInputDataModule, only: GwfBuyInputDataType
  use MatrixBaseModule

  implicit none

  private
  public :: GwfBuyType
  public :: BuyStageArgsType
  public :: BuyCfArgsType
  public :: BuyBndCfArgsType
  public :: buy_cr

  type :: ConcentrationPointer
    real(DP), dimension(:), pointer :: conc => null() !< pointer to concentration array
    integer(I4B), dimension(:), pointer :: icbund => null() !< store pointer to gwt ibound array
  end type ConcentrationPointer

  type, extends(NumericalPackageType) :: GwfBuyType
    type(GwfNpfType), pointer :: npf => null() !< npf object
    integer(I4B), pointer :: ioutdense => null() !< unit number for saving density
    integer(I4B), pointer :: iform => null() !< formulation: 0 freshwater head, 1 hh rhs, 2 hydraulic head
    integer(I4B), pointer :: ireadelev => null() !< if 1 then elev has been allocated and filled
    integer(I4B), pointer :: ireadconcbuy => null() !< if 1 then dense has been read from this buy input file
    integer(I4B), pointer :: iconcset => null() !< if 1 then conc is pointed to a gwt model%x
    real(DP), pointer :: denseref => null() !< reference fluid density
    real(DP), dimension(:), pointer, contiguous :: dense => null() !< density
    real(DP), dimension(:), pointer, contiguous :: concbuy => null() !< concentration array if specified in buy package
    real(DP), dimension(:), pointer, contiguous :: elev => null() !< cell center elevation (optional; if not specified, then use (top+bot)/2)
    integer(I4B), dimension(:), pointer :: ibound => null() !< store pointer to ibound

    integer(I4B), pointer :: nrhospecies => null() !< number of species used in equation of state to calculate density
    real(DP), dimension(:), pointer, contiguous :: drhodc => null() !< change in density with change in concentration
    real(DP), dimension(:), pointer, contiguous :: crhoref => null() !< reference concentration used in equation of state
    real(DP), dimension(:), pointer, contiguous :: ctemp => null() !< temporary array of size (nrhospec) to pass to calcdens
    character(len=LENMODELNAME), dimension(:), allocatable :: cmodelname !< names of gwt models used in equation of state
    character(len=LENAUXNAME), dimension(:), allocatable :: cauxspeciesname !< names of gwt models used in equation of state

    type(ConcentrationPointer), allocatable, dimension(:) :: modelconc !< concentration pointer for each transport model
    real(DP), dimension(:, :), pointer, contiguous :: normal_nm => null() !< unit normal from n to m of each connection
    real(DP), dimension(:, :), pointer, contiguous :: normal_mn => null() !< unit normal from m to n of each connection

    integer(I4B), dimension(:, :), allocatable :: locconc_rs !< aux column of each species of each package, for Rust
  contains
    procedure :: buy_df
    procedure :: buy_ar
    procedure :: buy_ar_bnd
    procedure :: buy_rp
    procedure :: buy_ad
    procedure :: buy_cf
    procedure :: buy_cf_bnd
    procedure :: buy_fc
    procedure :: buy_stage_args
    procedure :: buy_cf_args
    procedure :: buy_bnd_cf_args
    procedure, private :: bnd_locs
    procedure :: buy_fn
    procedure, private :: add_terms
    procedure :: buy_ot_dv
    procedure :: buy_cq
    procedure :: buy_da
    procedure, private :: buy_calcdens
    procedure, private :: buy_calcelev
    procedure, private :: npf_args
    procedure, private :: bnd_args
    procedure :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: source_options
    procedure, private :: set_options
    procedure, private :: log_options
    procedure, private :: source_dimensions
    procedure, private :: source_packagedata
    procedure, private :: set_packagedata
    procedure :: set_concentration_pointer
  end type GwfBuyType

  !> @brief Boundaries of a package passed to the Rust density kernels
  !> @brief Arguments of the BUY stage of a GWF model run from Rust
  type, bind(C) :: BuyStageArgsType
    type(NpfArgsType) :: npf
    integer(c_int) :: iform, ireadelev
    real(c_double) :: denseref
    type(c_ptr) :: dense, elev
    integer(c_int) :: npf_inewton
  end type BuyStageArgsType

  !> @brief Arguments of the BUY cf stage run from Rust
  type, bind(C) :: BuyCfArgsType
    integer(c_int) :: run !< 1 to recalculate the cell elevations
    integer(c_int) :: nodes
    type(c_ptr) :: top, bot, sat, elev
  end type BuyCfArgsType

  type, bind(C) :: BuyBndArgsType
    integer(c_int) :: nodes, nbound, naux, nrhospecies, locdense, locelev
    real(c_double) :: denseref
    type(c_ptr) :: nodelist, ibound, auxvar, locconc, drhodc, crhoref, dense, &
                   elev
  end type BuyBndArgsType

  !> @brief Arguments of the BUY boundary stage of one package run from Rust
  type, bind(C) :: BuyBndCfArgsType
    integer(c_int) :: kind !< 0 none, 1 GHB, 2 RIV, 3 DRN, 4 LAK, SFR, or MAW
    type(BuyBndArgsType) :: args
    type(c_ptr) :: head, rbot, cond
    integer(c_int) :: iauxmultcol
    type(c_ptr) :: hcof, rhs, denseterms
  end type BuyBndCfArgsType

  interface
    subroutine buy_rs_add_species(nodes, drhodc, crhoref, conc, icbund, &
                                  dense) bind(C, name='buy_rs_add_species')
      import :: c_int, c_double
      integer(c_int), value :: nodes
      real(c_double), value :: drhodc, crhoref
      real(c_double), dimension(*), intent(in) :: conc
      integer(c_int), dimension(*), intent(in) :: icbund
      real(c_double), dimension(*), intent(inout) :: dense
    end subroutine buy_rs_add_species
    subroutine buy_rs_calcelev(nodes, top, bot, sat, elev) &
      bind(C, name='buy_rs_calcelev')
      import :: c_int, c_double
      integer(c_int), value :: nodes
      real(c_double), dimension(*), intent(in) :: top, bot, sat
      real(c_double), dimension(*), intent(inout) :: elev
    end subroutine buy_rs_calcelev
    function buy_rs_fc(npfargs, newton, iform, ireadelev, denseref, dense, &
                       elev, hnew, rhs, cap, pos, val) result(nadd) &
      bind(C, name='buy_rs_fc')
      import :: NpfArgsType, c_int, c_double
      type(NpfArgsType), intent(in) :: npfargs
      integer(c_int), value :: newton, iform, ireadelev, cap
      real(c_double), value :: denseref
      real(c_double), dimension(*), intent(in) :: dense, elev, hnew
      real(c_double), dimension(*), intent(inout) :: rhs
      integer(c_int), dimension(*), intent(inout) :: pos
      real(c_double), dimension(*), intent(inout) :: val
      integer(c_int) :: nadd
    end function buy_rs_fc
    subroutine buy_rs_cq(npfargs, iform, ireadelev, denseref, dense, elev, &
                         hnew, flowja) bind(C, name='buy_rs_cq')
      import :: NpfArgsType, c_int, c_double
      type(NpfArgsType), intent(in) :: npfargs
      integer(c_int), value :: iform, ireadelev
      real(c_double), value :: denseref
      real(c_double), dimension(*), intent(in) :: dense, elev, hnew
      real(c_double), dimension(*), intent(inout) :: flowja
    end subroutine buy_rs_cq
    subroutine buy_rs_cf_ghb(args, bhead, cond, hcof, rhs) &
      bind(C, name='buy_rs_cf_ghb')
      import :: BuyBndArgsType, c_double
      type(BuyBndArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(in) :: bhead, cond
      real(c_double), dimension(*), intent(inout) :: hcof, rhs
    end subroutine buy_rs_cf_ghb
    subroutine buy_rs_cf_riv(args, hnew, stage, rbot, cond, hcof, rhs) &
      bind(C, name='buy_rs_cf_riv')
      import :: BuyBndArgsType, c_double
      type(BuyBndArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(in) :: hnew, stage, rbot, cond
      real(c_double), dimension(*), intent(inout) :: hcof, rhs
    end subroutine buy_rs_cf_riv
    subroutine buy_rs_cf_drn(args, hcof, rhs) bind(C, name='buy_rs_cf_drn')
      import :: BuyBndArgsType, c_double
      type(BuyBndArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(inout) :: hcof, rhs
    end subroutine buy_rs_cf_drn
    subroutine buy_rs_cf_adv(args, denseterms) bind(C, name='buy_rs_cf_adv')
      import :: BuyBndArgsType, c_double
      type(BuyBndArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(inout) :: denseterms
    end subroutine buy_rs_cf_adv
  end interface

contains

  !> @brief Create a new BUY object
  !<
  subroutine buy_cr(buyobj, name_model, input_mempath, inunit, iout)
    ! -- dummy
    type(GwfBuyType), pointer :: buyobj
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: input_mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    !
    ! -- Create the object
    allocate (buyobj)
    !
    ! -- create name and memory path
    call buyobj%set_names(1, name_model, 'BUY', 'BUY', input_mempath)
    !
    ! -- Allocate scalars
    call buyobj%allocate_scalars()
    !
    ! -- Set variables
    buyobj%inunit = inunit
    buyobj%iout = iout
  end subroutine buy_cr

  !> @brief Read options and package data, or set from argument
  !<
  subroutine buy_df(this, dis, buy_input)
    ! -- dummy
    class(GwfBuyType) :: this !< this buoyancy package
    class(DisBaseType), pointer, intent(in) :: dis !< pointer to discretization
    type(GwfBuyInputDataType), optional, intent(in) :: buy_input !< optional buy input data, otherwise read from file
    ! -- local
    ! -- formats
    character(len=*), parameter :: fmtbuy = &
      "(1x,/1x,'BUY -- Buoyancy Package, Version 1, 5/16/2018', &
      &' input read from mempath: ', a, /)"
    !
    ! --print a message identifying the buoyancy package.
    if (.not. present(buy_input)) then
      write (this%iout, fmtbuy) this%input_mempath
    end if
    !
    ! -- store pointers to arguments that were passed in
    this%dis => dis

    if (.not. present(buy_input)) then
      !
      ! -- Read buoyancy options
      call this%source_options()
      !
      ! -- Read buoyancy dimensions
      call this%source_dimensions()
    else
      ! set from input data instead
      call this%set_options(buy_input)
      this%nrhospecies = buy_input%nrhospecies
    end if
    !
    ! -- Allocate arrays
    call this%allocate_arrays(dis%nodes)

    if (.not. present(buy_input)) then
      !
      ! -- Read buoyancy packagedata
      call this%source_packagedata()
    else
      ! set from input data instead
      call this%set_packagedata(buy_input)
    end if
  end subroutine buy_df

  !> @brief Allocate and Read
  !<
  subroutine buy_ar(this, npf, ibound)
    ! -- dummy
    class(GwfBuyType) :: this
    type(GwfNpfType), pointer, intent(in) :: npf
    integer(I4B), dimension(:), pointer :: ibound
    !
    ! -- store pointers to arguments that were passed in
    this%npf => npf
    this%ibound => ibound
    !
    ! -- Ensure NPF XT3D is not on
    if (this%npf%ixt3d /= 0) then
      call store_error('Error in model '//trim(this%name_model)// &
                       '.  The XT3D option cannot be used with the BUY Package.')
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- Calculate cell elevations
    call this%buy_calcelev()
  end subroutine buy_ar

  !> @brief Buoyancy ar_bnd routine to activate density in packages
  !!
  !! This routine is called from gwf_ar() as it goes through each package
  !<
  subroutine buy_ar_bnd(this, packobj, hnew)
    ! -- modules
    use BndModule, only: BndType
    use LakModule, only: LakType
    use SfrModule, only: SfrType
    use MawModule, only: MawType
    ! -- dummy
    class(GwfBuyType) :: this
    class(BndType), pointer :: packobj
    real(DP), intent(in), dimension(:) :: hnew
    !
    ! -- Add density terms based on boundary package type
    select case (packobj%filtyp)
    case ('LAK')
      !
      ! -- activate density for lake package
      select type (packobj)
      type is (LakType)
        call packobj%lak_activate_density()
      end select
      !
    case ('SFR')
      !
      ! -- activate density for sfr package
      select type (packobj)
      type is (SfrType)
        call packobj%sfr_activate_density()
      end select
      !
    case ('MAW')
      !
      ! -- activate density for maw package
      select type (packobj)
      type is (MawType)
        call packobj%maw_activate_density()
      end select
      !
    case default
      !
      ! -- nothing
    end select
  end subroutine buy_ar_bnd

  !> @brief Check for new buy period data
  !<
  subroutine buy_rp(this)
    ! -- modules
    use TdisModule, only: kstp, kper
    ! -- dummy
    class(GwfBuyType) :: this
    ! -- local
    character(len=LINELENGTH) :: errmsg
    integer(I4B) :: i
    ! -- formats
    character(len=*), parameter :: fmtc = &
      "('Buoyancy Package does not have a concentration set &
       &for species ',i0,'. One or more model names may be specified &
       &incorrectly in the PACKAGEDATA block or a gwf-gwt exchange may need &
       &to be activated.')"
    !
    ! -- Check to make sure all concentration pointers have been set
    if (kstp * kper == 1) then
      do i = 1, this%nrhospecies
        if (.not. associated(this%modelconc(i)%conc)) then
          write (errmsg, fmtc) i
          call store_error(errmsg)
        end if
      end do
      if (count_errors() > 0) then
        call store_error_filename(this%input_fname)
      end if
    end if
  end subroutine buy_rp

  !> @brief Advance
  !<
  subroutine buy_ad(this)
    ! -- dummy
    class(GwfBuyType) :: this
    !
    ! -- update density using the last concentration
    call this%buy_calcdens()
  end subroutine buy_ad

  !> @brief Fill coefficients
  !<
  subroutine buy_cf(this, kiter)
    ! -- dummy
    class(GwfBuyType) :: this
    integer(I4B) :: kiter
    !
    ! -- Recalculate the elev array for this iteration
    if (this%ireadelev == 0) then
      if (this%iform == 1 .or. this%iform == 2) then
        call this%buy_calcelev()
      end if
    end if
  end subroutine buy_cf

  !> @brief Correct the terms of a boundary package for density
  !<
  subroutine buy_cf_bnd(this, packobj, hnew)
    ! -- modules
    use BndModule, only: BndType
    use GhbModule, only: GhbType
    use RivModule, only: RivType
    use DrnModule, only: DrnType
    use LakModule, only: LakType
    use SfrModule, only: SfrType
    use MawModule, only: MawType
    ! -- dummy
    class(GwfBuyType) :: this
    class(BndType), pointer :: packobj
    real(DP), intent(in), dimension(:) :: hnew
    ! -- local
    integer(I4B) :: n, locdense, locelev
    integer(I4B), dimension(:), allocatable, target :: locconc
    real(DP), dimension(:), allocatable :: cond
    type(BuyBndArgsType) :: args
    !
    ! -- Return if freshwater head formulation; all boundary heads must be
    !    entered as freshwater equivalents
    if (this%iform == 0) return
    !
    allocate (locconc(max(this%nrhospecies, 1)))
    call this%bnd_locs(packobj, locdense, locelev, locconc)
    args = this%bnd_args(packobj, locdense, locelev, locconc)
    !
    ! -- Add density terms based on boundary package type
    select case (packobj%filtyp)
    case ('GHB')
      select type (packobj)
      type is (GhbType)
        allocate (cond(packobj%nbound))
        do n = 1, packobj%nbound
          cond(n) = packobj%cond_mult(n)
        end do
        call buy_rs_cf_ghb(args, packobj%bhead, cond, packobj%hcof, &
                           packobj%rhs)
      end select
    case ('RIV')
      select type (packobj)
      type is (RivType)
        allocate (cond(packobj%nbound))
        do n = 1, packobj%nbound
          cond(n) = packobj%cond_mult(n)
        end do
        call buy_rs_cf_riv(args, hnew, packobj%stage, packobj%rbot, cond, &
                           packobj%hcof, packobj%rhs)
      end select
    case ('DRN')
      select type (packobj)
      type is (DrnType)
        call buy_rs_cf_drn(args, packobj%hcof, packobj%rhs)
      end select
    case ('LAK')
      select type (packobj)
      type is (LakType)
        call buy_rs_cf_adv(args, packobj%denseterms)
      end select
    case ('SFR')
      select type (packobj)
      type is (SfrType)
        call buy_rs_cf_adv(args, packobj%denseterms)
      end select
    case ('MAW')
      select type (packobj)
      type is (MawType)
        call buy_rs_cf_adv(args, packobj%denseterms)
      end select
    case default
      !
      ! -- nothing
    end select
    !
    ! -- deallocate
    deallocate (locconc)
  end subroutine buy_cf_bnd

  !> @brief Auxiliary columns of the density, elevation, and species of a
  !! package
  !<
  subroutine bnd_locs(this, packobj, locdense, locelev, locconc)
    use BndModule, only: BndType
    class(GwfBuyType) :: this
    class(BndType), pointer :: packobj
    integer(I4B), intent(out) :: locdense
    integer(I4B), intent(out) :: locelev
    integer(I4B), dimension(:), intent(inout) :: locconc
    ! -- local
    integer(I4B) :: i, j, n
    !
    ! -- initialize
    locdense = 0
    locelev = 0
    do i = 1, size(locconc)
      locconc(i) = 0
    end do
    !
    ! -- Add buoyancy terms for head-dependent boundaries
    do n = 1, packobj%naux
      if (packobj%auxname(n) == 'DENSITY') then
        locdense = n
      else if (packobj%auxname(n) == 'ELEVATION') then
        locelev = n
      end if
    end do
    !
    ! -- find aux columns for concentrations that affect density
    do i = 1, this%nrhospecies
      locconc(i) = 0
      do j = 1, packobj%naux
        if (this%cauxspeciesname(i) == packobj%auxname(j)) then
          locconc(i) = j
          exit
        end if
      end do
      if (locconc(i) == 0) then
        ! -- one not found, so don't use and mark all as 0
        do j = 1, size(locconc)
          locconc(j) = 0
        end do
        exit
      end if
    end do
  end subroutine bnd_locs

  !> @brief Arguments of the BUY boundary stage of package ip for Rust
  !!
  !! The auxiliary columns are kept in the BUY object until the stage runs.
  !<
  function buy_bnd_cf_args(this, packobj, ip, nbnd) result(a)
    use BndModule, only: BndType
    use GhbModule, only: GhbType
    use RivModule, only: RivType
    use DrnModule, only: DrnType
    use LakModule, only: LakType
    use SfrModule, only: SfrType
    use MawModule, only: MawType
    class(GwfBuyType), target :: this
    class(BndType), pointer :: packobj
    integer(I4B), intent(in) :: ip !< package number
    integer(I4B), intent(in) :: nbnd !< number of boundary packages
    type(BuyBndCfArgsType) :: a
    ! -- local
    integer(I4B) :: locdense, locelev
    !
    a%kind = 0
    a%head = c_null_ptr
    a%rbot = c_null_ptr
    a%cond = c_null_ptr
    a%iauxmultcol = packobj%iauxmultcol
    a%hcof = c_null_ptr
    a%rhs = c_null_ptr
    a%denseterms = c_null_ptr
    if (this%iform == 0) return
    if (allocated(this%locconc_rs)) then
      if (size(this%locconc_rs, 2) /= nbnd) deallocate (this%locconc_rs)
    end if
    if (.not. allocated(this%locconc_rs)) &
      allocate (this%locconc_rs(max(this%nrhospecies, 1), nbnd))
    call this%bnd_locs(packobj, locdense, locelev, this%locconc_rs(:, ip))
    a%args = this%bnd_args(packobj, locdense, locelev, &
                           this%locconc_rs(:, ip))
    if (packobj%nbound > 0) then
      a%hcof = c_loc(packobj%hcof)
      a%rhs = c_loc(packobj%rhs)
    end if
    select case (packobj%filtyp)
    case ('GHB')
      select type (packobj)
      type is (GhbType)
        a%kind = 1
        if (packobj%nbound > 0) then
          a%head = c_loc(packobj%bhead)
          a%cond = c_loc(packobj%cond)
        end if
      end select
    case ('RIV')
      select type (packobj)
      type is (RivType)
        a%kind = 2
        if (packobj%nbound > 0) then
          a%head = c_loc(packobj%stage)
          a%rbot = c_loc(packobj%rbot)
          a%cond = c_loc(packobj%cond)
        end if
      end select
    case ('DRN')
      select type (packobj)
      type is (DrnType)
        a%kind = 3
      end select
    case ('LAK')
      select type (packobj)
      type is (LakType)
        a%kind = 4
        if (size(packobj%denseterms) > 0) a%denseterms = c_loc(packobj%denseterms)
      end select
    case ('SFR')
      select type (packobj)
      type is (SfrType)
        a%kind = 4
        if (size(packobj%denseterms) > 0) a%denseterms = c_loc(packobj%denseterms)
      end select
    case ('MAW')
      select type (packobj)
      type is (MawType)
        a%kind = 4
        if (size(packobj%denseterms) > 0) a%denseterms = c_loc(packobj%denseterms)
      end select
    case default
    end select
  end function buy_bnd_cf_args

  !> @brief Boundaries of a package and the equation of state for Rust
  !<
  function bnd_args(this, packobj, locdense, locelev, locconc) result(args)
    ! -- modules
    use BndModule, only: BndType
    ! -- dummy
    class(GwfBuyType) :: this
    class(BndType), pointer :: packobj
    integer(I4B), intent(in) :: locdense !< aux column of the density
    integer(I4B), intent(in) :: locelev !< aux column of the elevation
    integer(I4B), dimension(:), intent(in), target :: locconc !< aux column of each species
    ! -- result
    type(BuyBndArgsType) :: args
    !
    args%nodes = this%dis%nodes
    args%nbound = packobj%nbound
    args%naux = packobj%naux
    args%nrhospecies = this%nrhospecies
    args%locdense = locdense
    args%locelev = locelev
    args%denseref = this%denseref
    args%nodelist = c_null_ptr
    if (packobj%nbound > 0) args%nodelist = c_loc(packobj%nodelist)
    args%ibound = c_loc(packobj%ibound)
    args%auxvar = c_null_ptr
    if (size(packobj%auxvar) > 0) args%auxvar = c_loc(packobj%auxvar)
    args%locconc = c_loc(locconc)
    args%drhodc = c_null_ptr
    args%crhoref = c_null_ptr
    if (this%nrhospecies > 0) then
      args%drhodc = c_loc(this%drhodc)
      args%crhoref = c_loc(this%crhoref)
    end if
    args%dense = c_loc(this%dense)
    args%elev = c_loc(this%elev)
  end function bnd_args

  !> @brief Fill coefficients
  !<
  subroutine buy_fc(this, kiter, matrix_sln, idxglo, rhs, hnew)
    ! -- dummy
    class(GwfBuyType) :: this
    integer(I4B) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in), dimension(:) :: idxglo
    real(DP), dimension(:), intent(inout) :: rhs
    real(DP), intent(inout), dimension(:) :: hnew
    !
    call this%add_terms(0, matrix_sln, idxglo, rhs, hnew)
  end subroutine buy_fc

  !> @brief Arguments of the BUY stage for Rust
  !<
  function buy_stage_args(this) result(a)
    class(GwfBuyType) :: this
    type(BuyStageArgsType) :: a
    !
    a%npf = this%npf_args()
    a%iform = this%iform
    a%ireadelev = this%ireadelev
    a%denseref = this%denseref
    a%dense = c_loc(this%dense)
    a%elev = c_loc(this%elev)
    a%npf_inewton = this%npf%inewton
  end function buy_stage_args

  !> @brief Arguments of the BUY cf stage for Rust
  !<
  function buy_cf_args(this) result(a)
    class(GwfBuyType) :: this
    type(BuyCfArgsType) :: a
    !
    a%run = 0
    if (this%ireadelev == 0) then
      if (this%iform == 1 .or. this%iform == 2) a%run = 1
    end if
    a%nodes = this%dis%nodes
    a%top = c_loc(this%dis%top)
    a%bot = c_loc(this%dis%bot)
    a%sat = c_loc(this%npf%sat)
    a%elev = c_loc(this%elev)
  end function buy_cf_args

  !> @brief Fill Newton terms
  !!
  !! With the Newton formulation, the flow across a horizontal connection
  !! is scaled by the saturation of the upstream cell, selected here from
  !! the direction of the total (head plus buoyancy) flow. Add the
  !! derivative of the buoyancy flow with respect to the upstream head and,
  !! where npf selected a different upstream cell from the head difference,
  !! move the npf Newton term to the flow-based upstream cell.
  !<
  subroutine buy_fn(this, kiter, matrix_sln, idxglo, rhs, hnew)
    ! -- dummy
    class(GwfBuyType) :: this
    integer(I4B) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in), dimension(:) :: idxglo
    real(DP), dimension(:), intent(inout) :: rhs
    real(DP), intent(inout), dimension(:) :: hnew
    !
    if (this%npf%inewton == 0) return
    call this%add_terms(1, matrix_sln, idxglo, rhs, hnew)
  end subroutine buy_fn

  !> @brief Add the buoyancy terms, or their Newton-Raphson terms, computed
  !! in Rust to the right-hand side and the matrix
  !<
  subroutine add_terms(this, newton, matrix_sln, idxglo, rhs, hnew)
    ! -- dummy
    class(GwfBuyType) :: this
    integer(I4B), intent(in) :: newton !< 1 for the Newton-Raphson terms
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in), dimension(:) :: idxglo
    real(DP), dimension(:), intent(inout) :: rhs
    real(DP), intent(inout), dimension(:) :: hnew
    ! -- local
    integer(I4B) :: cap, nadd
    integer(I4B), dimension(:), allocatable :: pos
    real(DP), dimension(:), allocatable :: val
    real(DP), dimension(:), pointer, contiguous :: amat
    !
    ! -- at most four additions for each connection
    cap = 4 * this%dis%con%nja
    allocate (pos(cap))
    allocate (val(cap))
    nadd = buy_rs_fc(this%npf_args(), newton, this%iform, this%ireadelev, &
                     this%denseref, this%dense, this%elev, hnew, rhs, cap, &
                     pos, val)
    amat => matrix_sln%get_values()
    call matrix_rs_add_values(nadd, pos, val, size(idxglo), idxglo, &
                              size(amat), amat)
  end subroutine add_terms

  !> @brief Save density array to binary file
  !<
  subroutine buy_ot_dv(this, idvfl)
    ! -- dummy
    class(GwfBuyType) :: this
    integer(I4B), intent(in) :: idvfl
    ! -- local
    character(len=1) :: cdatafmp = ' ', editdesc = ' '
    integer(I4B) :: ibinun
    integer(I4B) :: iprint
    integer(I4B) :: nvaluesp
    integer(I4B) :: nwidthp
    real(DP) :: dinact
    !
    ! -- Set unit number for density output
    if (this%ioutdense /= 0) then
      ibinun = 1
    else
      ibinun = 0
    end if
    if (idvfl == 0) ibinun = 0
    !
    ! -- save density array
    if (ibinun /= 0) then
      iprint = 0
      dinact = DHNOFLO
      !
      ! -- write density to binary file
      if (this%ioutdense /= 0) then
        ibinun = this%ioutdense
        call this%dis%record_array(this%dense, this%iout, iprint, ibinun, &
                                   '         DENSITY', cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      end if
    end if
  end subroutine buy_ot_dv

  !> @brief Add buy term to flowja
  !<
  subroutine buy_cq(this, hnew, flowja)
    ! -- dummy
    class(GwfBuyType) :: this
    real(DP), intent(in), dimension(:) :: hnew
    real(DP), intent(inout), dimension(:) :: flowja
    !
    call buy_rs_cq(this%npf_args(), this%iform, this%ireadelev, &
                   this%denseref, this%dense, this%elev, hnew, flowja)
  end subroutine buy_cq

  !> @brief Deallocate
  !<
  subroutine buy_da(this)
    ! -- dummy
    class(GwfBuyType) :: this
    !
    ! -- Deallocate arrays if package was active
    if (this%inunit > 0) then
      call mem_deallocate(this%elev)
      call mem_deallocate(this%dense)
      call mem_deallocate(this%concbuy)
      call mem_deallocate(this%drhodc)
      call mem_deallocate(this%crhoref)
      call mem_deallocate(this%ctemp)
      deallocate (this%cmodelname)
      deallocate (this%cauxspeciesname)
      deallocate (this%modelconc)
      if (associated(this%normal_nm)) then
        deallocate (this%normal_nm)
        deallocate (this%normal_mn)
      end if
    end if
    !
    ! -- Scalars
    call mem_deallocate(this%ioutdense)
    call mem_deallocate(this%iform)
    call mem_deallocate(this%ireadelev)
    call mem_deallocate(this%ireadconcbuy)
    call mem_deallocate(this%iconcset)
    call mem_deallocate(this%denseref)
    !
    call mem_deallocate(this%nrhospecies)
    !
    ! -- deallocate parent
    call this%NumericalPackageType%da()
  end subroutine buy_da

  !> @brief Source dimensions for package
  !<
  subroutine source_dimensions(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use GwfBuyInputModule, only: GwfBuyParamFoundType
    ! -- dummy
    class(GwfBuyType), intent(inout) :: this
    ! -- local
    type(GwfBuyParamFoundType) :: found

    ! update defaults from input context
    call mem_set_value(this%nrhospecies, 'NRHOSPECIES', this%input_mempath, &
                       found%nrhospecies)

    write (this%iout, '(/1x,a)') 'Processing BUY DIMENSIONS block'
    write (this%iout, '(4x,a,i0)') 'NRHOSPECIES = ', this%nrhospecies
    write (this%iout, '(1x,a)') 'End of BUY DIMENSIONS block'

    ! check dimension
    if (this%nrhospecies < 1) then
      call store_error('NRHOSPECIES must be greater than zero.')
      call store_error_filename(this%input_fname)
    end if
  end subroutine source_dimensions

  !> @brief source packagedata for package
  !<
  subroutine source_packagedata(this)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr, mem_allocate
    use MemoryManagerExtModule, only: mem_set_value, memorystore_release
    use CharacterStringModule, only: CharacterStringType
    ! -- dummy
    class(GwfBuyType), intent(inout) :: this
    ! -- local
    integer(I4B), dimension(:), pointer, contiguous :: irhospec
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: modelnames, auxspeciesnames
    real(DP), dimension(:), pointer, contiguous :: drhodc, crhoref
    integer(I4B), dimension(:), allocatable :: itemp
    character(len=LINELENGTH) :: modelname, auxspeciesname, line, errmsg
    character(len=10) :: c10
    character(len=16) :: c16
    integer(I4B) :: n
    ! -- format
    character(len=*), parameter :: fmterr = &
      "('Invalid value for IRHOSPEC (',i0,') detected in BUY Package. &
      &IRHOSPEC must be > 0 and <= NRHOSPECIES, and duplicate values &
      &are not allowed.')"

    ! initialize
    allocate (itemp(this%nrhospecies))
    itemp(:) = 0

    ! set input context pointers
    call mem_setptr(irhospec, 'IRHOSPEC', this%input_mempath)
    call mem_setptr(drhodc, 'DRHODC', this%input_mempath)
    call mem_setptr(crhoref, 'CRHOREF', this%input_mempath)
    call mem_setptr(modelnames, 'MODELNAME', this%input_mempath)
    call mem_setptr(auxspeciesnames, 'AUXSPECIESNAME', this%input_mempath)

    ! process package data
    do n = 1, size(irhospec)
      modelname = modelnames(n)
      auxspeciesname = auxspeciesnames(n)

      if (irhospec(n) < 1 .or. irhospec(n) > this%nrhospecies) then
        write (errmsg, fmterr) irhospec(n)
        call store_error(errmsg)
      end if
      if (itemp(irhospec(n)) /= 0) then
        write (errmsg, fmterr) irhospec(n)
        call store_error(errmsg)
      end if
      itemp(irhospec(n)) = 1

      this%drhodc(irhospec(n)) = drhodc(n)
      this%crhoref(irhospec(n)) = crhoref(n)
      this%cmodelname(irhospec(n)) = trim(modelname)
      this%cauxspeciesname(irhospec(n)) = trim(auxspeciesname)
    end do

    ! Check for errors.
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

    ! log package data
    write (this%iout, '(/,1x,a)') 'Processing BUY PACKAGEDATA block'

    ! write packagedata information
    write (this%iout, '(1x,a)') 'Summary of species information in BUY Package'
    write (this%iout, '(1a11, 4a17)') &
      'SPECIES', 'DRHODC', 'CRHOREF', 'MODEL', &
      'AUXSPECIESNAME'
    do n = 1, this%nrhospecies
      write (c10, '(i0)') n
      line = ' '//adjustr(c10)
      write (c16, '(g15.6)') this%drhodc(n)
      line = trim(line)//' '//adjustr(c16)
      write (c16, '(g15.6)') this%crhoref(n)
      line = trim(line)//' '//adjustr(c16)
      write (c16, '(a)') this%cmodelname(n)
      line = trim(line)//' '//adjustr(c16)
      write (c16, '(a)') this%cauxspeciesname(n)
      line = trim(line)//' '//adjustr(c16)
      write (this%iout, '(a)') trim(line)
    end do

    write (this%iout, '(1x,a)') 'End of BUY PACKAGEDATA block'

    ! cleanup
    deallocate (itemp)
    call memorystore_release('IRHOSPEC', this%input_mempath)
    call memorystore_release('DRHODC', this%input_mempath)
    call memorystore_release('CRHOREF', this%input_mempath)
    call memorystore_release('MODELNAME', this%input_mempath)
    call memorystore_release('AUXSPECIESNAME', this%input_mempath)
  end subroutine source_packagedata

  !> @brief Sets package data instead of reading from file
  !<
  subroutine set_packagedata(this, input_data)
    ! -- dummy
    class(GwfBuyType) :: this !< this buyoancy pkg
    type(GwfBuyInputDataType), intent(in) :: input_data !< the input data to be set
    ! -- local
    integer(I4B) :: ispec

    do ispec = 1, this%nrhospecies
      this%drhodc(ispec) = input_data%drhodc(ispec)
      this%crhoref(ispec) = input_data%crhoref(ispec)
      this%cmodelname(ispec) = input_data%cmodelname(ispec)
      this%cauxspeciesname(ispec) = input_data%cauxspeciesname(ispec)
    end do
  end subroutine set_packagedata

  !> @brief calculate fluid density from concentration
  !<
  subroutine buy_calcdens(this)
    ! -- dummy
    class(GwfBuyType) :: this
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: i
    !
    ! -- start from the reference density and add each species
    do n = 1, this%dis%nodes
      this%dense(n) = this%denseref
    end do
    do i = 1, this%nrhospecies
      call buy_rs_add_species(this%dis%nodes, this%drhodc(i), &
                              this%crhoref(i), this%modelconc(i)%conc, &
                              this%modelconc(i)%icbund, this%dense)
    end do
  end subroutine buy_calcdens

  !> @brief Calculate cell elevations to use in density flow equations
  !<
  subroutine buy_calcelev(this)
    ! -- dummy
    class(GwfBuyType) :: this
    !
    call buy_rs_calcelev(this%dis%nodes, this%dis%top, this%dis%bot, &
                         this%npf%sat, this%elev)
  end subroutine buy_calcelev

  !> @brief NPF options and arrays for the Rust kernels, with the unit
  !! normal of each connection in both directions
  !!
  !! NPF keeps the normals of the upper connections only, and BUY uses the
  !! effective conductivity of every connection.
  !<
  function npf_args(this) result(args)
    ! -- dummy
    class(GwfBuyType) :: this
    ! -- result
    type(NpfArgsType) :: args
    ! -- local
    integer(I4B) :: n, m, ipos, ihc, nja, i
    real(DP) :: vg1, vg2, vg3
    !
    args = this%npf%rs_npf_args()
    if (this%npf%ik22 == 0 .and. this%npf%iangle2 == 0) return
    if (.not. associated(this%normal_nm)) then
      nja = this%dis%con%nja
      allocate (this%normal_nm(3, nja))
      allocate (this%normal_mn(3, nja))
      do ipos = 1, nja
        do i = 1, 3
          this%normal_nm(i, ipos) = DZERO
          this%normal_mn(i, ipos) = DZERO
        end do
      end do
      do n = 1, this%dis%nodes
        do ipos = this%dis%con%ia(n) + 1, this%dis%con%ia(n + 1) - 1
          m = this%dis%con%ja(ipos)
          ihc = this%dis%con%ihc(this%dis%con%jas(ipos))
          if (ihc == 0) then
            if (this%npf%iangle2 == 0) cycle
          else
            if (this%npf%ik22 == 0) cycle
          end if
          call this%dis%connection_normal(n, m, ihc, vg1, vg2, vg3, ipos)
          this%normal_nm(1, ipos) = vg1
          this%normal_nm(2, ipos) = vg2
          this%normal_nm(3, ipos) = vg3
          call this%dis%connection_normal(m, n, ihc, vg1, vg2, vg3, ipos)
          this%normal_mn(1, ipos) = vg1
          this%normal_mn(2, ipos) = vg2
          this%normal_mn(3, ipos) = vg3
        end do
      end do
    end if
    args%normal_nm = c_loc(this%normal_nm)
    args%normal_mn = c_loc(this%normal_mn)
  end function npf_args

  !> @brief Allocate scalars used by the package
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(GwfBuyType) :: this
    ! -- local
    !
    ! -- allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()
    !
    ! -- Allocate
    call mem_allocate(this%ioutdense, 'IOUTDENSE', this%memoryPath)
    call mem_allocate(this%iform, 'IFORM', this%memoryPath)
    call mem_allocate(this%ireadelev, 'IREADELEV', this%memoryPath)
    call mem_allocate(this%ireadconcbuy, 'IREADCONCBUY', this%memoryPath)
    call mem_allocate(this%iconcset, 'ICONCSET', this%memoryPath)
    call mem_allocate(this%denseref, 'DENSEREF', this%memoryPath)
    !
    call mem_allocate(this%nrhospecies, 'NRHOSPECIES', this%memoryPath)
    !
    ! -- Initialize
    this%ioutdense = 0
    this%ireadelev = 0
    this%iconcset = 0
    this%ireadconcbuy = 0
    this%denseref = 1000.d0
    !
    this%nrhospecies = 0
    !
    ! -- Initialize default to LHS implementation of hydraulic head formulation
    this%iform = 2
    this%iasym = 1
  end subroutine allocate_scalars

  !> @brief Allocate arrays used by the package
  !<
  subroutine allocate_arrays(this, nodes)
    ! -- dummy
    class(GwfBuyType) :: this
    integer(I4B), intent(in) :: nodes
    ! -- local
    integer(I4B) :: i
    !
    ! -- Allocate
    call mem_allocate(this%dense, nodes, 'DENSE', this%memoryPath)
    call mem_allocate(this%concbuy, 0, 'CONCBUY', this%memoryPath)
    call mem_allocate(this%elev, nodes, 'ELEV', this%memoryPath)
    call mem_allocate(this%drhodc, this%nrhospecies, 'DRHODC', this%memoryPath)
    call mem_allocate(this%crhoref, this%nrhospecies, 'CRHOREF', this%memoryPath)
    call mem_allocate(this%ctemp, this%nrhospecies, 'CTEMP', this%memoryPath)
    allocate (this%cmodelname(this%nrhospecies))
    allocate (this%cauxspeciesname(this%nrhospecies))
    allocate (this%modelconc(this%nrhospecies))
    !
    ! -- Initialize
    do i = 1, nodes
      this%dense(i) = this%denseref
      this%elev(i) = DZERO
    end do
    !
    ! -- Initialize nrhospecies arrays
    do i = 1, this%nrhospecies
      this%drhodc(i) = DZERO
      this%crhoref(i) = DZERO
      this%ctemp(i) = DZERO
      this%cmodelname(i) = ''
      this%cauxspeciesname(i) = ''
    end do
  end subroutine allocate_arrays

  !> @brief Source input options
  !<
  subroutine source_options(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use OpenSpecModule, only: access, form
    use InputOutputModule, only: getunit, openfile
    use GwfBuyInputModule, only: GwfBuyParamFoundType
    ! -- dummy
    class(GwfBuyType), intent(inout) :: this
    ! -- local
    character(len=LINELENGTH) :: densityfile
    type(GwfBuyParamFoundType) :: found

    ! initialize variables
    densityfile = ''

    ! update defaults from input context
    call mem_set_value(this%iform, 'HHFORM_RHS', this%input_mempath, &
                       found%hhform_rhs)
    call mem_set_value(this%denseref, 'DENSEREF', this%input_mempath, &
                       found%denseref)
    call mem_set_value(this%iform, 'DEV_EFH_FORM', this%input_mempath, &
                       found%dev_efh_form)
    call mem_set_value(densityfile, 'DENSITYFILE', this%input_mempath, &
                       found%densityfile)

    ! update input dependent internal state
    if (found%hhform_rhs) this%iasym = 0
    if (found%dev_efh_form) then
      this%iform = 0
      this%iasym = 0
    end if

    ! fileout options
    if (found%densityfile) then
      this%ioutdense = getunit()
      call openfile(this%ioutdense, this%iout, densityfile, 'DATA(BINARY)', &
                    form, access, 'REPLACE')
    end if

    ! log options
    call this%log_options(found, densityfile)
  end subroutine source_options

  !> @brief log input options
  !<
  subroutine log_options(this, found, densityfile)
    ! -- modules
    use GwfBuyInputModule, only: GwfBuyParamFoundType
    ! -- dummy variables
    class(GwfBuyType), intent(inout) :: this
    type(GwfBuyParamFoundType), intent(in) :: found
    character(len=*), intent(in) :: densityfile
    ! -- local variables
    ! -- formats
    character(len=*), parameter :: fmtfileout = &
      "(4x, 'BUY ', 1x, a, 1x, ' will be saved to file: ', &
      &a, ' opened on unit: ', I7)"
    !
    write (this%iout, '(1x,a)') 'Processing BUY OPTIONS block'

    if (found%hhform_rhs) then
      write (this%iout, '(4x,a)') &
        'Hydraulic head formulation set to right-hand side'
    end if
    if (found%denseref) then
      write (this%iout, '(4x,a,1pg15.6)') &
        'Reference density has been set to: ', this%denseref
    end if
    if (found%dev_efh_form) then
      write (this%iout, '(4x,a)') &
        'Formulation set to equivalent freshwater head'
    end if
    if (found%densityfile) then
      write (this%iout, fmtfileout) &
        'DENSITY', trim(densityfile), this%ioutdense
    end if

    write (this%iout, '(1x,a)') 'End of BUY OPTIONS block'
  end subroutine log_options

  !> @brief Sets options as opposed to reading them from a file
  !<
  subroutine set_options(this, input_data)
    ! -- dummy
    class(GwfBuyType) :: this
    type(GwfBuyInputDataType), intent(in) :: input_data !< the input data to be set
    !
    this%iform = input_data%iform
    this%denseref = input_data%denseref
    !
    ! derived option:
    ! if not iform==2, there is no asymmetry
    if (this%iform == 0 .or. this%iform == 1) then
      this%iasym = 0
    end if
  end subroutine set_options

  !> @brief Pass in a gwt model name, concentration array and ibound, and store
  !! a pointer to these in the BUY package so that density can be calculated
  !! from them
  !!
  !! This routine is called from the gwfgwt exchange in the exg_ar() method
  !<
  subroutine set_concentration_pointer(this, modelname, conc, icbund)
    ! -- dummy
    class(GwfBuyType) :: this
    character(len=LENMODELNAME), intent(in) :: modelname
    real(DP), dimension(:), pointer :: conc
    integer(I4B), dimension(:), pointer :: icbund
    ! -- local
    integer(I4B) :: i
    logical :: found
    !
    this%iconcset = 1
    found = .false.
    do i = 1, this%nrhospecies
      if (this%cmodelname(i) == modelname) then
        this%modelconc(i)%conc => conc
        this%modelconc(i)%icbund => icbund
        found = .true.
        exit
      end if
    end do
  end subroutine set_concentration_pointer

end module GwfBuyModule
