!> @brief Unsaturated zone flow by the method of characteristics
!!
!! Water moves through the unsaturated zone as a train of kinematic waves, after
!! Smith (1983) and the MODFLOW-2005 UZF1 Package (Niswonger and others, 2006).
!! A wave is a step change in water content moving down at speed dflux/dtheta,
!! with flux given by the Brooks-Corey relation
!! flux = vks * ((theta - theta_res) / (theta_sat - theta_res))**bc_eps.
!!
!! The waves of one cell are held in columns of wave_depth, wave_theta,
!! wave_flux and wave_speed, packed into positions 1 to nwaves(icell). The
!! train is ordered so that wave 1 is deepest, depth decreases with index, and
!! the wave at nwaves is the one at the land surface. Increasing infiltration
!! adds a lead wave at the surface; decreasing infiltration adds a set of
!! ntrailwaves trailing waves. Waves are routed until one reaches the bottom of
!! the unsaturated zone, where it becomes recharge, or overtakes the wave ahead
!! of it, where the two merge. Both events remove a wave and compact the train.
!<
module UzfCellGroupModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO
  use TdisModule, only: ITMUNI, delt

  implicit none
  private
  public :: UzfCellGroupType, UzfCellArgsType

  !> @brief Snapshot of one cell's wave train
  !!
  !! Holds the waves of a single cell so they can be restored after a trial
  !! solution. Two are kept: one for the outer-iteration reset in solve() and
  !! one for the aet-to-pet retry loop in uzet().
  !<
  type :: UzfWaveStoreType
    real(DP), pointer, dimension(:), contiguous :: depth => null()
    real(DP), pointer, dimension(:), contiguous :: theta => null()
    real(DP), pointer, dimension(:), contiguous :: flux => null()
    real(DP), pointer, dimension(:), contiguous :: speed => null()
    integer(I4B), pointer :: nwaves => null()
  end type UzfWaveStoreType

  !> @brief The arrays of a UzfCellGroupType passed to Rust
  !<
  type, bind(C) :: UzfCellArgsType
    integer(c_int) :: ncells, nwaves_max, itmuni
    type(c_ptr) :: ntrailwaves
    type(c_ptr) :: wave_depth, wave_theta, wave_flux, wave_speed, nwaves
    type(c_ptr) :: theta_res, theta_sat, theta_init, bc_eps, vks
    type(c_ptr) :: celtop, celbot, landtop, surfdep, cellarea, uzfarea
    type(c_ptr) :: landflag, cell_below
    type(c_ptr) :: water_table, water_table_old
    type(c_ptr) :: finf_spec, finf, finf_rej, surf_infil, surf_infil_below
    type(c_ptr) :: surf_seep, flux_to_wt
    type(c_ptr) :: pet, pet_max, gw_pet, gwet, et_uz, ext_depth, ext_depth_uz
    type(c_ptr) :: theta_ext, air_entry, root_pot, root_act
    type(c_ptr) :: wavsav_depth, wavsav_theta, wavsav_flux, wavsav_speed
    type(c_ptr) :: wavsav_nwaves
    type(c_ptr) :: etsav_depth, etsav_theta, etsav_flux, etsav_speed
    type(c_ptr) :: etsav_nwaves
    type(c_ptr) :: overtake_time, wave_merges
  end type UzfCellArgsType

  type :: UzfCellGroupType
    !
    ! -- wave train; dimensioned (nwaves_max, ncells), with the waves of cell
    !    icell occupying positions 1 to nwaves(icell)
    real(DP), dimension(:, :), pointer, contiguous :: wave_depth => null() !< depth of the wave front below celtop
    real(DP), dimension(:, :), pointer, contiguous :: wave_theta => null() !< water content behind the wave front
    real(DP), dimension(:, :), pointer, contiguous :: wave_flux => null() !< unsaturated flux behind the wave front
    real(DP), dimension(:, :), pointer, contiguous :: wave_speed => null() !< wave speed, dflux/dtheta
    integer(I4B), pointer, dimension(:), contiguous :: nwaves => null() !< number of active waves in each cell
    integer(I4B), pointer :: nwaves_max => null() !< wave capacity, NTRAILWAVES * NWAVESETS
    integer(I4B), pointer :: ntrailwaves => null() !< trailing waves created when infiltration drops
    !
    ! -- unsaturated zone properties
    real(DP), pointer, dimension(:), contiguous :: theta_res => null() !< residual water content
    real(DP), pointer, dimension(:), contiguous :: theta_sat => null() !< saturated water content
    real(DP), pointer, dimension(:), contiguous :: theta_init => null() !< initial water content
    real(DP), pointer, dimension(:), contiguous :: bc_eps => null() !< Brooks-Corey exponent
    real(DP), pointer, dimension(:), contiguous :: vks => null() !< vertical saturated hydraulic conductivity
    !
    ! -- geometry
    real(DP), pointer, dimension(:), contiguous :: celtop => null() !< top of the unsaturated zone in this cell
    real(DP), pointer, dimension(:), contiguous :: celbot => null() !< bottom of this cell
    real(DP), pointer, dimension(:), contiguous :: landtop => null() !< land surface above this cell
    real(DP), pointer, dimension(:), contiguous :: surfdep => null() !< undulation depth of the land surface
    real(DP), pointer, dimension(:), contiguous :: cellarea => null() !< area of the host gwf cell
    real(DP), pointer, dimension(:), contiguous :: uzfarea => null() !< area of this uzf cell
    integer(I4B), pointer, dimension(:), contiguous :: landflag => null() !< cell is at land surface (1) or not (0)
    integer(I4B), pointer, dimension(:), contiguous :: cell_below => null() !< uzf cell directly below, 0 if none
    !
    ! -- water table
    real(DP), pointer, dimension(:), contiguous :: water_table => null() !< water table elevation this iteration
    real(DP), pointer, dimension(:), contiguous :: water_table_old => null() !< water table elevation last time step
    !
    ! -- infiltration and discharge
    real(DP), pointer, dimension(:), contiguous :: finf_spec => null() !< specified infiltration rate
    real(DP), pointer, dimension(:), contiguous :: finf => null() !< infiltration rate applied to this cell
    real(DP), pointer, dimension(:), contiguous :: finf_rej => null() !< infiltration rejected at land surface
    real(DP), pointer, dimension(:), contiguous :: surf_infil => null() !< infiltration entering the unsaturated zone
    real(DP), pointer, dimension(:), contiguous :: surf_infil_below => null() !< infiltration passed to cell_below
    real(DP), pointer, dimension(:), contiguous :: surf_seep => null() !< groundwater discharge to land surface
    real(DP), pointer, dimension(:), contiguous :: flux_to_wt => null() !< water reaching the water table this time step
    !
    ! -- evapotranspiration
    real(DP), pointer, dimension(:), contiguous :: pet => null() !< potential et available to this cell
    real(DP), pointer, dimension(:), contiguous :: pet_max => null() !< potential et at land surface
    real(DP), pointer, dimension(:), contiguous :: gw_pet => null() !< potential et left for the saturated zone
    real(DP), pointer, dimension(:), contiguous :: gwet => null() !< et taken from the saturated zone
    real(DP), pointer, dimension(:), contiguous :: et_uz => null() !< et taken from the unsaturated zone
    real(DP), pointer, dimension(:), contiguous :: ext_depth => null() !< extinction depth below land surface
    real(DP), pointer, dimension(:), contiguous :: ext_depth_uz => null() !< part of the extinction depth in this cell
    real(DP), pointer, dimension(:), contiguous :: theta_ext => null() !< extinction water content
    real(DP), pointer, dimension(:), contiguous :: air_entry => null() !< air entry potential
    real(DP), pointer, dimension(:), contiguous :: root_pot => null() !< root potential
    real(DP), pointer, dimension(:), contiguous :: root_act => null() !< root activity function
    !
    ! -- wave snapshots, one cell each
    type(UzfWaveStoreType) :: wavsav !< waves saved across an outer iteration
    type(UzfWaveStoreType) :: etsav !< waves saved across the uzet retry loop
    !
    ! -- work arrays for leadwav, sized for the wave capacity of one cell
    real(DP), pointer, dimension(:), contiguous :: overtake_time => null() !< time until each wave overtakes the one ahead
    integer(I4B), pointer, dimension(:), contiguous :: wave_merges => null() !< wave merges with the one ahead this substep

  contains

    procedure :: init
    procedure :: setdata
    procedure :: sethead
    procedure :: setdatauzfarea
    procedure :: setdatafinf
    procedure :: setdataet
    procedure :: setdataetwc
    procedure :: setdataetha
    procedure :: setwaves
    procedure :: shift_waves
    procedure :: store_waves
    procedure :: load_waves
    procedure :: trailwav
    procedure :: unsat_stor
    procedure :: caph
    procedure :: advance
    procedure :: solve
    procedure :: simgwet
    procedure :: setbelowpet
    procedure :: setgwpet
    procedure :: checkin_deprecated_names
    procedure :: dealloc
    procedure :: get_water_content_at_depth
    procedure :: get_wcnew
    procedure :: rs_args
  end type UzfCellGroupType

  interface

    module subroutine setwaves(this, icell)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
    end subroutine setwaves

    module subroutine shift_waves(this, icell, shft, strt, stp, cntr)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      integer(I4B), intent(in) :: shft
      integer(I4B), intent(in) :: strt
      integer(I4B), intent(in) :: stp
      integer(I4B), intent(in) :: cntr
    end subroutine shift_waves

    module subroutine store_waves(this, icell, store)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      type(UzfWaveStoreType), intent(inout) :: store
    end subroutine store_waves

    module subroutine load_waves(this, icell, store)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      type(UzfWaveStoreType), intent(in) :: store
    end subroutine load_waves

    module subroutine trailwav(this, icell, ierr)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      integer(I4B), intent(inout) :: ierr
    end subroutine trailwav

    module function unsat_stor(this, icell, d1)
      real(DP) :: unsat_stor
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      real(DP), intent(inout) :: d1
    end function unsat_stor

    module function get_water_content_at_depth(this, icell, &
                                               depth) result(theta_at_depth)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell !< uzf cell containing depth
      real(DP), intent(in) :: depth !< depth within the cell
      real(DP) :: theta_at_depth
    end function get_water_content_at_depth

    module function get_wcnew(this, icell) result(watercontent)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell !< uzf cell containing depth
      real(DP) :: watercontent
    end function get_wcnew

    module subroutine setgwpet(this, icell)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
    end subroutine setgwpet

    module subroutine setbelowpet(this, icell, jbelow)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      integer(I4B), intent(in) :: jbelow
    end subroutine setbelowpet

    module function caph(this, icell, tho)
      real(DP) :: caph
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: icell
      real(DP), intent(in) :: tho
    end function caph

    module subroutine simgwet(this, igwetflag, icell, hgwf, trhs, thcof, det)
      class(UzfCellGroupType) :: this
      integer(I4B), intent(in) :: igwetflag
      integer(I4B), intent(in) :: icell
      real(DP), intent(in) :: hgwf
      real(DP), intent(inout) :: trhs
      real(DP), intent(inout) :: thcof
      real(DP), intent(inout) :: det
    end subroutine simgwet

  end interface

  interface
    subroutine uzf_cell_rs_setdata(a, icell, area, top, bot, surfdep, vks, &
                                   thtr, thts, thti, eps, ntrail, landflag, &
                                   ivertcon) bind(C, name='uzf_cell_rs_setdata')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, ntrail, landflag, ivertcon
      real(c_double), value :: area, top, bot, surfdep, vks, thtr, thts, &
                               thti, eps
    end subroutine uzf_cell_rs_setdata
    subroutine uzf_cell_rs_sethead(a, icell, hgwf) &
      bind(C, name='uzf_cell_rs_sethead')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), value :: hgwf
    end subroutine uzf_cell_rs_sethead
    subroutine uzf_cell_rs_setdatafinf(a, icell, finf) &
      bind(C, name='uzf_cell_rs_setdatafinf')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), value :: finf
    end subroutine uzf_cell_rs_setdatafinf
    subroutine uzf_cell_rs_setdatauzfarea(a, icell, areamult) &
      bind(C, name='uzf_cell_rs_setdatauzfarea')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), value :: areamult
    end subroutine uzf_cell_rs_setdatauzfarea
    subroutine uzf_cell_rs_setdataet(a, icell, jbelow, pet, extdp) &
      bind(C, name='uzf_cell_rs_setdataet')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, jbelow
      real(c_double), value :: pet, extdp
    end subroutine uzf_cell_rs_setdataet
    subroutine uzf_cell_rs_setdataetwc(a, icell, jbelow, extwc) &
      bind(C, name='uzf_cell_rs_setdataetwc')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, jbelow
      real(c_double), value :: extwc
    end subroutine uzf_cell_rs_setdataetwc
    subroutine uzf_cell_rs_setdataetha(a, icell, jbelow, ha, hroot, rootact) &
      bind(C, name='uzf_cell_rs_setdataetha')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, jbelow
      real(c_double), value :: ha, hroot, rootact
    end subroutine uzf_cell_rs_setdataetha
    subroutine uzf_cell_rs_advance(a, icell) bind(C, name='uzf_cell_rs_advance')
      import :: UzfCellArgsType, c_int
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
    end subroutine uzf_cell_rs_advance
    subroutine uzf_cell_rs_solve(a, icell, ietflag, issflag, iseepflag, hgwf, &
                                 qfrommvr, reset_state, delt, totfluxtot, &
                                 ierr, trhs, thcof, deriv, watercontent) &
      bind(C, name='uzf_cell_rs_solve')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, ietflag, issflag, iseepflag, reset_state
      real(c_double), value :: hgwf, qfrommvr, delt
      real(c_double), intent(inout) :: totfluxtot, trhs, thcof, deriv, &
                                       watercontent
      integer(c_int), intent(inout) :: ierr
    end subroutine uzf_cell_rs_solve
    subroutine uzf_cell_rs_setwaves(a, icell) &
      bind(C, name='uzf_cell_rs_setwaves')
      import :: UzfCellArgsType, c_int
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
    end subroutine uzf_cell_rs_setwaves
    subroutine uzf_cell_rs_shift_waves(a, icell, shft, strt, stp, cntr) &
      bind(C, name='uzf_cell_rs_shift_waves')
      import :: UzfCellArgsType, c_int
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, shft, strt, stp, cntr
    end subroutine uzf_cell_rs_shift_waves
    subroutine uzf_cell_rs_store_waves(a, icell) &
      bind(C, name='uzf_cell_rs_store_waves')
      import :: UzfCellArgsType, c_int
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
    end subroutine uzf_cell_rs_store_waves
    subroutine uzf_cell_rs_load_waves(a, icell) &
      bind(C, name='uzf_cell_rs_load_waves')
      import :: UzfCellArgsType, c_int
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
    end subroutine uzf_cell_rs_load_waves
    subroutine uzf_cell_rs_trailwav(a, icell, ierr) &
      bind(C, name='uzf_cell_rs_trailwav')
      import :: UzfCellArgsType, c_int
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      integer(c_int), intent(inout) :: ierr
    end subroutine uzf_cell_rs_trailwav
    function uzf_cell_rs_unsat_stor(a, icell, d1) result(fm) &
      bind(C, name='uzf_cell_rs_unsat_stor')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), intent(inout) :: d1
      real(c_double) :: fm
    end function uzf_cell_rs_unsat_stor
    function uzf_cell_rs_caph(a, icell, tho) result(h) &
      bind(C, name='uzf_cell_rs_caph')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), value :: tho
      real(c_double) :: h
    end function uzf_cell_rs_caph
    function uzf_cell_rs_water_content_at_depth(a, icell, depth) result(wc) &
      bind(C, name='uzf_cell_rs_water_content_at_depth')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), value :: depth
      real(c_double) :: wc
    end function uzf_cell_rs_water_content_at_depth
    function uzf_cell_rs_wcnew(a, icell) result(wc) &
      bind(C, name='uzf_cell_rs_wcnew')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double) :: wc
    end function uzf_cell_rs_wcnew
    subroutine uzf_cell_rs_setgwpet(a, icell, delt) &
      bind(C, name='uzf_cell_rs_setgwpet')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell
      real(c_double), value :: delt
    end subroutine uzf_cell_rs_setgwpet
    subroutine uzf_cell_rs_setbelowpet(a, icell, jbelow, delt) &
      bind(C, name='uzf_cell_rs_setbelowpet')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: icell, jbelow
      real(c_double), value :: delt
    end subroutine uzf_cell_rs_setbelowpet
    subroutine uzf_cell_rs_simgwet(a, igwetflag, icell, hgwf, trhs, thcof, &
                                   det) bind(C, name='uzf_cell_rs_simgwet')
      import :: UzfCellArgsType, c_int, c_double
      type(UzfCellArgsType), intent(in) :: a
      integer(c_int), value :: igwetflag, icell
      real(c_double), value :: hgwf
      real(c_double), intent(inout) :: trhs, thcof, det
    end subroutine uzf_cell_rs_simgwet
  end interface

contains

  !> @brief Allocate and set uzf object variables
  !<
  subroutine init(this, ncells, nwav, memory_path)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: ncells
    integer(I4B), intent(in) :: nwav
    character(len=*), intent(in) :: memory_path
    ! -- local
    integer(I4B) :: icell
    integer(I4B) :: j
    !
    ! -- wave state, one column per cell
    call mem_allocate(this%wave_depth, nwav, ncells, 'WAVE_DEPTH', memory_path)
    call mem_allocate(this%wave_theta, nwav, ncells, 'WAVE_THETA', memory_path)
    call mem_allocate(this%wave_flux, nwav, ncells, 'WAVE_FLUX', memory_path)
    call mem_allocate(this%wave_speed, nwav, ncells, 'WAVE_SPEED', memory_path)
    call mem_allocate(this%nwaves, ncells, 'NWAVES', memory_path)
    call mem_allocate(this%nwaves_max, 'NWAVES_MAX', memory_path)
    call mem_allocate(this%ntrailwaves, 'NTRAILWAVES', memory_path)
    !
    ! -- cell properties and state
    call mem_allocate(this%theta_res, ncells, 'THETA_RES', memory_path)
    call mem_allocate(this%theta_sat, ncells, 'THETA_SAT', memory_path)
    call mem_allocate(this%theta_init, ncells, 'THETA_INIT', memory_path)
    call mem_allocate(this%bc_eps, ncells, 'BC_EPS', memory_path)
    call mem_allocate(this%air_entry, ncells, 'AIR_ENTRY', memory_path)
    call mem_allocate(this%root_pot, ncells, 'ROOT_POT', memory_path)
    call mem_allocate(this%root_act, ncells, 'ROOT_ACT', memory_path)
    call mem_allocate(this%theta_ext, ncells, 'THETA_EXT', memory_path)
    call mem_allocate(this%et_uz, ncells, 'ET_UZ', memory_path)
    call mem_allocate(this%flux_to_wt, ncells, 'FLUX_TO_WT', memory_path)
    call mem_allocate(this%finf_spec, ncells, 'FINF_SPEC', memory_path)
    call mem_allocate(this%finf, ncells, 'FINF', memory_path)
    call mem_allocate(this%finf_rej, ncells, 'FINF_REJ', memory_path)
    call mem_allocate(this%gwet, ncells, 'GWET', memory_path)
    call mem_allocate(this%uzfarea, ncells, 'UZFAREA', memory_path)
    call mem_allocate(this%cellarea, ncells, 'CELLAREA', memory_path)
    call mem_allocate(this%celtop, ncells, 'CELTOP', memory_path)
    call mem_allocate(this%celbot, ncells, 'CELBOT', memory_path)
    call mem_allocate(this%landtop, ncells, 'LANDTOP', memory_path)
    call mem_allocate(this%water_table, ncells, 'WATER_TABLE', memory_path)
    call mem_allocate(this%water_table_old, ncells, 'WATER_TABLE_OLD', &
                      memory_path)
    call mem_allocate(this%surfdep, ncells, 'SURFDEP', memory_path)
    call mem_allocate(this%vks, ncells, 'VKS', memory_path)
    call mem_allocate(this%surf_infil, ncells, 'SURF_INFIL', memory_path)
    call mem_allocate(this%surf_infil_below, ncells, 'SURF_INFIL_BELOW', &
                      memory_path)
    call mem_allocate(this%surf_seep, ncells, 'SURF_SEEP', memory_path)
    call mem_allocate(this%gw_pet, ncells, 'GW_PET', memory_path)
    call mem_allocate(this%pet, ncells, 'PET', memory_path)
    call mem_allocate(this%pet_max, ncells, 'PET_MAX', memory_path)
    call mem_allocate(this%ext_depth, ncells, 'EXT_DEPTH', memory_path)
    call mem_allocate(this%ext_depth_uz, ncells, 'EXT_DEPTH_UZ', memory_path)
    call mem_allocate(this%landflag, ncells, 'LANDFLAG', memory_path)
    call mem_allocate(this%cell_below, ncells, 'CELL_BELOW', memory_path)
    !
    ! -- wave snapshots and leadwav work arrays, one cell wide
    call mem_allocate(this%wavsav%depth, nwav, 'WSAV_DEPTH', memory_path)
    call mem_allocate(this%wavsav%theta, nwav, 'WSAV_THETA', memory_path)
    call mem_allocate(this%wavsav%flux, nwav, 'WSAV_FLUX', memory_path)
    call mem_allocate(this%wavsav%speed, nwav, 'WSAV_SPEED', memory_path)
    call mem_allocate(this%wavsav%nwaves, 'WSAV_NWAVES', memory_path)
    call mem_allocate(this%etsav%depth, nwav, 'ETSAV_DEPTH', memory_path)
    call mem_allocate(this%etsav%theta, nwav, 'ETSAV_THETA', memory_path)
    call mem_allocate(this%etsav%flux, nwav, 'ETSAV_FLUX', memory_path)
    call mem_allocate(this%etsav%speed, nwav, 'ETSAV_SPEED', memory_path)
    call mem_allocate(this%etsav%nwaves, 'ETSAV_NWAVES', memory_path)
    call mem_allocate(this%overtake_time, nwav, 'OVERTAKE_TIME', memory_path)
    call mem_allocate(this%wave_merges, nwav, 'WAVE_MERGES', memory_path)
    !
    ! -- wave capacity and trailing wave count are the same for every cell
    this%nwaves_max = nwav
    this%ntrailwaves = 0
    this%wavsav%nwaves = 0
    this%etsav%nwaves = 0
    do j = 1, nwav
      this%wavsav%depth(j) = DZERO
      this%wavsav%theta(j) = DZERO
      this%wavsav%flux(j) = DZERO
      this%wavsav%speed(j) = DZERO
      this%etsav%depth(j) = DZERO
      this%etsav%theta(j) = DZERO
      this%etsav%flux(j) = DZERO
      this%etsav%speed(j) = DZERO
      this%overtake_time(j) = DZERO
      this%wave_merges(j) = 0
    end do
    do icell = 1, ncells
      do j = 1, nwav
        this%wave_depth(j, icell) = DZERO
        this%wave_theta(j, icell) = DZERO
        this%wave_flux(j, icell) = DZERO
        this%wave_speed(j, icell) = DZERO
      end do
      this%nwaves(icell) = 1
      this%theta_res(icell) = DZERO
      this%theta_sat(icell) = DZERO
      this%theta_init(icell) = DZERO
      this%bc_eps(icell) = DZERO
      this%air_entry(icell) = DZERO
      this%root_pot(icell) = DZERO
      this%root_act(icell) = DZERO
      this%theta_ext(icell) = DZERO
      this%et_uz(icell) = DZERO
      this%flux_to_wt(icell) = DZERO
      this%finf_spec(icell) = DZERO
      this%finf(icell) = DZERO
      this%finf_rej(icell) = DZERO
      this%gwet(icell) = DZERO
      this%uzfarea(icell) = DZERO
      this%cellarea(icell) = DZERO
      this%celtop(icell) = DZERO
      this%celbot(icell) = DZERO
      this%landtop(icell) = DZERO
      this%water_table(icell) = DZERO
      this%water_table_old(icell) = DZERO
      this%surfdep(icell) = DZERO
      this%vks(icell) = DZERO
      this%surf_infil(icell) = DZERO
      this%surf_infil_below(icell) = DZERO
      this%surf_seep(icell) = DZERO
      this%gw_pet(icell) = DZERO
      this%pet(icell) = DZERO
      this%pet_max(icell) = DZERO
      this%ext_depth(icell) = DZERO
      this%ext_depth_uz(icell) = DZERO
      this%landflag(icell) = 0
      this%cell_below(icell) = 0
    end do
    !
    ! -- check in the pre-refactor variable names
    call this%checkin_deprecated_names(memory_path)
  end subroutine init

  !> @brief Alias the previous names of the renamed uzf variables
  !!
  !! The aliases share memory with the renamed arrays so that programs using
  !! the previous names through the API still resolve them; each use is
  !! reported as deprecated.
  !<
  subroutine checkin_deprecated_names(this, memory_path)
    ! -- modules
    use MemoryAliasModule, only: mem_alias_deprecated
    ! -- dummy
    class(UzfCellGroupType) :: this
    character(len=*), intent(in) :: memory_path
    ! -- local
    character(len=*), parameter :: version = '6.9.0' !< deprecation version
    ! -- code
    !
    ! -- wave state
    call mem_alias_deprecated(this%wave_depth, 'UZDPST', memory_path, &
                              'WAVE_DEPTH', memory_path, version)
    call mem_alias_deprecated(this%wave_theta, 'UZTHST', memory_path, &
                              'WAVE_THETA', memory_path, version)
    call mem_alias_deprecated(this%wave_flux, 'UZFLST', memory_path, &
                              'WAVE_FLUX', memory_path, version)
    call mem_alias_deprecated(this%wave_speed, 'UZSPST', memory_path, &
                              'WAVE_SPEED', memory_path, version)
    call mem_alias_deprecated(this%nwaves, 'NWAVST', memory_path, 'NWAVES', &
                              memory_path, version)
    call mem_alias_deprecated(this%nwaves_max, 'NWAV_PVAR', memory_path, &
                              'NWAVES_MAX', memory_path, version)
    ! -- cell properties and state
    call mem_alias_deprecated(this%theta_res, 'THTR', memory_path, &
                              'THETA_RES', memory_path, version)
    call mem_alias_deprecated(this%theta_sat, 'THTS', memory_path, &
                              'THETA_SAT', memory_path, version)
    call mem_alias_deprecated(this%theta_init, 'THTI', memory_path, &
                              'THETA_INIT', memory_path, version)
    call mem_alias_deprecated(this%bc_eps, 'EPS', memory_path, 'BC_EPS', &
                              memory_path, version)
    call mem_alias_deprecated(this%air_entry, 'HA', memory_path, 'AIR_ENTRY', &
                              memory_path, version)
    call mem_alias_deprecated(this%root_pot, 'HROOT', memory_path, 'ROOT_POT', &
                              memory_path, version)
    call mem_alias_deprecated(this%root_act, 'ROOTACT', memory_path, &
                              'ROOT_ACT', memory_path, version)
    call mem_alias_deprecated(this%theta_ext, 'EXTWC', memory_path, &
                              'THETA_EXT', memory_path, version)
    call mem_alias_deprecated(this%et_uz, 'ETACT', memory_path, 'ET_UZ', &
                              memory_path, version)
    call mem_alias_deprecated(this%flux_to_wt, 'TOTFLUX', memory_path, &
                              'FLUX_TO_WT', memory_path, version)
    call mem_alias_deprecated(this%finf_spec, 'SINF', memory_path, &
                              'FINF_SPEC', memory_path, version)
    call mem_alias_deprecated(this%gwet, 'GWET_PVAR', memory_path, 'GWET', &
                              memory_path, version)
    call mem_alias_deprecated(this%pet_max, 'PETMAX', memory_path, 'PET_MAX', &
                              memory_path, version)
    call mem_alias_deprecated(this%gw_pet, 'GWPET', memory_path, 'GW_PET', &
                              memory_path, version)
    call mem_alias_deprecated(this%ext_depth, 'EXTDP', memory_path, &
                              'EXT_DEPTH', memory_path, version)
    call mem_alias_deprecated(this%ext_depth_uz, 'EXTDPUZ', memory_path, &
                              'EXT_DEPTH_UZ', memory_path, version)
    call mem_alias_deprecated(this%water_table, 'WATAB', memory_path, &
                              'WATER_TABLE', memory_path, version)
    call mem_alias_deprecated(this%water_table_old, 'WATABOLD', memory_path, &
                              'WATER_TABLE_OLD', memory_path, version)
    call mem_alias_deprecated(this%surf_infil, 'SURFLUX', memory_path, &
                              'SURF_INFIL', memory_path, version)
    call mem_alias_deprecated(this%surf_infil_below, 'SURFLUXBELOW', &
                              memory_path, 'SURF_INFIL_BELOW', memory_path, &
                              version)
    call mem_alias_deprecated(this%surf_seep, 'SURFSEEP', memory_path, &
                              'SURF_SEEP', memory_path, version)
    call mem_alias_deprecated(this%cell_below, 'IVERTCON', memory_path, &
                              'CELL_BELOW', memory_path, version)
  end subroutine checkin_deprecated_names

  !> @brief Deallocate uzf object variables
  !<
  subroutine dealloc(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(UzfCellGroupType) :: this
    !
    call mem_deallocate(this%wave_depth)
    call mem_deallocate(this%wave_theta)
    call mem_deallocate(this%wave_flux)
    call mem_deallocate(this%wave_speed)
    call mem_deallocate(this%nwaves)
    call mem_deallocate(this%nwaves_max)
    call mem_deallocate(this%ntrailwaves)
    call mem_deallocate(this%theta_res)
    call mem_deallocate(this%theta_sat)
    call mem_deallocate(this%theta_init)
    call mem_deallocate(this%bc_eps)
    call mem_deallocate(this%air_entry)
    call mem_deallocate(this%root_pot)
    call mem_deallocate(this%root_act)
    call mem_deallocate(this%theta_ext)
    call mem_deallocate(this%et_uz)
    call mem_deallocate(this%flux_to_wt)
    call mem_deallocate(this%finf_spec)
    call mem_deallocate(this%finf)
    call mem_deallocate(this%finf_rej)
    call mem_deallocate(this%gwet)
    call mem_deallocate(this%uzfarea)
    call mem_deallocate(this%cellarea)
    call mem_deallocate(this%celtop)
    call mem_deallocate(this%celbot)
    call mem_deallocate(this%landtop)
    call mem_deallocate(this%water_table)
    call mem_deallocate(this%water_table_old)
    call mem_deallocate(this%surfdep)
    call mem_deallocate(this%vks)
    call mem_deallocate(this%surf_infil)
    call mem_deallocate(this%surf_infil_below)
    call mem_deallocate(this%surf_seep)
    call mem_deallocate(this%gw_pet)
    call mem_deallocate(this%pet)
    call mem_deallocate(this%pet_max)
    call mem_deallocate(this%ext_depth)
    call mem_deallocate(this%ext_depth_uz)
    call mem_deallocate(this%landflag)
    call mem_deallocate(this%cell_below)
    call mem_deallocate(this%wavsav%depth)
    call mem_deallocate(this%wavsav%theta)
    call mem_deallocate(this%wavsav%flux)
    call mem_deallocate(this%wavsav%speed)
    call mem_deallocate(this%wavsav%nwaves)
    call mem_deallocate(this%etsav%depth)
    call mem_deallocate(this%etsav%theta)
    call mem_deallocate(this%etsav%flux)
    call mem_deallocate(this%etsav%speed)
    call mem_deallocate(this%etsav%nwaves)
    call mem_deallocate(this%overtake_time)
    call mem_deallocate(this%wave_merges)
  end subroutine dealloc

  !> @brief Set uzf object material properties
  !<
  subroutine setdata(this, icell, area, top, bot, surfdep, vks, thtr, thts, &
                     thti, eps, ntrail, landflag, ivertcon)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    real(DP), intent(in) :: area
    real(DP), intent(in) :: top
    real(DP), intent(in) :: bot
    real(DP), intent(in) :: surfdep
    real(DP), intent(in) :: vks
    real(DP), intent(in) :: thtr
    real(DP), intent(in) :: thts
    real(DP), intent(in) :: thti
    real(DP), intent(in) :: eps
    integer(I4B), intent(in) :: ntrail
    integer(I4B), intent(in) :: landflag
    integer(I4B), intent(in) :: ivertcon
    !
    call uzf_cell_rs_setdata(this%rs_args(), icell, area, top, bot, surfdep, &
                             vks, thtr, thts, thti, eps, ntrail, landflag, &
                             ivertcon)
  end subroutine setdata

  !> @brief Set initial head for uzf object
  !<
  subroutine sethead(this, icell, hgwf)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    real(DP), intent(in) :: hgwf
    !
    call uzf_cell_rs_sethead(this%rs_args(), icell, hgwf)
  end subroutine sethead

  !> @brief Set infiltration
  !<
  subroutine setdatafinf(this, icell, finf)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    real(DP), intent(in) :: finf
    !
    call uzf_cell_rs_setdatafinf(this%rs_args(), icell, finf)
  end subroutine setdatafinf

  !> @brief Set uzfarea using cellarea and areamult
  !<
  subroutine setdatauzfarea(this, icell, areamult)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    real(DP), intent(in) :: areamult
    !
    call uzf_cell_rs_setdatauzfarea(this%rs_args(), icell, areamult)
  end subroutine setdatauzfarea

  !> @brief Set unsaturated ET-related variables
  !<
  subroutine setdataet(this, icell, jbelow, pet, extdp)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    integer(I4B), intent(in) :: jbelow
    real(DP), intent(in) :: pet
    real(DP), intent(in) :: extdp
    !
    call uzf_cell_rs_setdataet(this%rs_args(), icell, jbelow, pet, extdp)
  end subroutine setdataet

  !> @brief Set extinction water content
  !<
  subroutine setdataetwc(this, icell, jbelow, extwc)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    integer(I4B), intent(in) :: jbelow
    real(DP), intent(in) :: extwc
    !
    call uzf_cell_rs_setdataetwc(this%rs_args(), icell, jbelow, extwc)
  end subroutine setdataetwc

  !> @brief Set variables for head-based unsaturated flow
  !<
  subroutine setdataetha(this, icell, jbelow, ha, hroot, rootact)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    integer(I4B), intent(in) :: jbelow
    real(DP), intent(in) :: ha
    real(DP), intent(in) :: hroot
    real(DP), intent(in) :: rootact
    !
    call uzf_cell_rs_setdataetha(this%rs_args(), icell, jbelow, ha, hroot, &
                                 rootact)
  end subroutine setdataetha

  !> @brief Set variables to advance to new time step. nothing yet.
  !<
  subroutine advance(this, icell)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: icell
    !
    call uzf_cell_rs_advance(this%rs_args(), icell)
  end subroutine advance

  !> @brief Route water through one uzf cell and form its gwf equation terms
  !!
  !! With reset_state, the wave train is saved on entry and restored on exit, so
  !! a trial solution leaves no trace; only the final call of the time step, with
  !! reset_state false, commits the new waves through update_wav.
  !<
  subroutine solve(this, jbelow, icell, totfluxtot, ietflag, &
                   issflag, iseepflag, hgwf, qfrommvr, ierr, &
                   reset_state, trhs, thcof, deriv, watercontent)
    ! -- dummy
    class(UzfCellGroupType) :: this
    integer(I4B), intent(in) :: jbelow !< number of underlying uzf object or 0 if none
    integer(I4B), intent(in) :: icell !< number of this uzf object
    real(DP), intent(inout) :: totfluxtot !<
    integer(I4B), intent(in) :: ietflag !< et is off (0) or based one water content (1) or pressure (2)
    integer(I4B), intent(in) :: issflag !< steady state flag
    integer(I4B), intent(in) :: iseepflag !< discharge to land is active (1) or not (0)
    real(DP), intent(in) :: hgwf !< head for cell icell
    real(DP), intent(in) :: qfrommvr !< water inflow from mover
    integer(I4B), intent(inout) :: ierr !< flag indicating not enough waves
    logical, intent(in) :: reset_state !< flag indicating that waves should be reset after solution
    real(DP), intent(inout), optional :: trhs !< total uzf rhs contribution to GWF model
    real(DP), intent(inout), optional :: thcof !< total uzf hcof contribution to GWF model
    real(DP), intent(inout), optional :: deriv !< derivate term for contribution to GWF model
    real(DP), intent(inout), optional :: watercontent !< calculated water content
    ! -- local
    integer(c_int) :: ireset
    real(DP) :: trhs1, thcof1, deriv1, wc
    !
    ireset = 0
    if (reset_state) ireset = 1
    trhs1 = DZERO
    thcof1 = DZERO
    deriv1 = DZERO
    wc = DZERO
    call uzf_cell_rs_solve(this%rs_args(), icell, ietflag, issflag, iseepflag, &
                           hgwf, qfrommvr, ireset, delt, totfluxtot, ierr, &
                           trhs1, thcof1, deriv1, wc)
    if (ierr > 0) return
    if (present(deriv)) deriv = deriv1
    if (present(trhs)) trhs = trhs1
    if (present(thcof)) thcof = thcof1
    if (present(watercontent)) watercontent = wc
  end subroutine solve

  !> @brief The arrays of the cell group for Rust
  !<
  function rs_args(this) result(a)
    ! -- dummy
    class(UzfCellGroupType) :: this
    ! -- return
    type(UzfCellArgsType) :: a
    !
    a%ncells = size(this%celtop)
    a%nwaves_max = this%nwaves_max
    a%itmuni = 0
    if (associated(ITMUNI)) a%itmuni = ITMUNI
    a%ntrailwaves = c_loc(this%ntrailwaves)
    a%wave_depth = c_loc(this%wave_depth)
    a%wave_theta = c_loc(this%wave_theta)
    a%wave_flux = c_loc(this%wave_flux)
    a%wave_speed = c_loc(this%wave_speed)
    a%nwaves = c_loc(this%nwaves)
    a%theta_res = c_loc(this%theta_res)
    a%theta_sat = c_loc(this%theta_sat)
    a%theta_init = c_loc(this%theta_init)
    a%bc_eps = c_loc(this%bc_eps)
    a%vks = c_loc(this%vks)
    a%celtop = c_loc(this%celtop)
    a%celbot = c_loc(this%celbot)
    a%landtop = c_loc(this%landtop)
    a%surfdep = c_loc(this%surfdep)
    a%cellarea = c_loc(this%cellarea)
    a%uzfarea = c_loc(this%uzfarea)
    a%landflag = c_loc(this%landflag)
    a%cell_below = c_loc(this%cell_below)
    a%water_table = c_loc(this%water_table)
    a%water_table_old = c_loc(this%water_table_old)
    a%finf_spec = c_loc(this%finf_spec)
    a%finf = c_loc(this%finf)
    a%finf_rej = c_loc(this%finf_rej)
    a%surf_infil = c_loc(this%surf_infil)
    a%surf_infil_below = c_loc(this%surf_infil_below)
    a%surf_seep = c_loc(this%surf_seep)
    a%flux_to_wt = c_loc(this%flux_to_wt)
    a%pet = c_loc(this%pet)
    a%pet_max = c_loc(this%pet_max)
    a%gw_pet = c_loc(this%gw_pet)
    a%gwet = c_loc(this%gwet)
    a%et_uz = c_loc(this%et_uz)
    a%ext_depth = c_loc(this%ext_depth)
    a%ext_depth_uz = c_loc(this%ext_depth_uz)
    a%theta_ext = c_loc(this%theta_ext)
    a%air_entry = c_loc(this%air_entry)
    a%root_pot = c_loc(this%root_pot)
    a%root_act = c_loc(this%root_act)
    a%wavsav_depth = c_loc(this%wavsav%depth)
    a%wavsav_theta = c_loc(this%wavsav%theta)
    a%wavsav_flux = c_loc(this%wavsav%flux)
    a%wavsav_speed = c_loc(this%wavsav%speed)
    a%wavsav_nwaves = c_loc(this%wavsav%nwaves)
    a%etsav_depth = c_loc(this%etsav%depth)
    a%etsav_theta = c_loc(this%etsav%theta)
    a%etsav_flux = c_loc(this%etsav%flux)
    a%etsav_speed = c_loc(this%etsav%speed)
    a%etsav_nwaves = c_loc(this%etsav%nwaves)
    a%overtake_time = c_loc(this%overtake_time)
    a%wave_merges = c_loc(this%wave_merges)
  end function rs_args

end module UzfCellGroupModule
