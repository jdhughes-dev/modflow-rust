!> @brief Kinematic wave routing through the unsaturated zone
!!
!! The routing is computed in Rust (uzf_waves.rs).
!<
submodule(UzfCellGroupModule) UzfCellGroupWaves
contains

  !> @brief Reset waves to default values at start of simulation
  !<
  module procedure setwaves
  call uzf_cell_rs_setwaves(this%rs_args(), icell)
  end procedure setwaves

  !> @brief Copy wave j + shft to wave j for j from strt to stp by cntr
  !<
  module procedure shift_waves
  call uzf_cell_rs_shift_waves(this%rs_args(), icell, shft, strt, stp, cntr)
  end procedure shift_waves

  !> @brief Save the waves of a cell in store
  !<
  module procedure store_waves
  call uzf_cell_rs_store_waves(store_args(this, store), icell)
  end procedure store_waves

  !> @brief Restore the waves of a cell from store
  !<
  module procedure load_waves
  call uzf_cell_rs_load_waves(store_args(this, store), icell)
  end procedure load_waves

  !> @brief Add trailing waves behind a drop in infiltration
  !<
  module procedure trailwav
  call uzf_cell_rs_trailwav(this%rs_args(), icell, ierr)
  end procedure trailwav

  !> @brief Water stored above the residual water content to depth d1
  !<
  module procedure unsat_stor
  unsat_stor = uzf_cell_rs_unsat_stor(this%rs_args(), icell, d1)
  end procedure unsat_stor

  !> @brief Water content at a depth below the top of a cell
  !<
  module procedure get_water_content_at_depth
  theta_at_depth = uzf_cell_rs_water_content_at_depth(this%rs_args(), icell, &
                                                      depth)
  end procedure get_water_content_at_depth

  !> @brief Average water content of the unsaturated part of a cell
  !<
  module procedure get_wcnew
  watercontent = uzf_cell_rs_wcnew(this%rs_args(), icell)
  end procedure get_wcnew

  !> @brief The arrays of the cell group, with store in place of wavsav
  !<
  function store_args(this, store) result(a)
    class(UzfCellGroupType) :: this
    type(UzfWaveStoreType), intent(in) :: store
    type(UzfCellArgsType) :: a
    a = this%rs_args()
    a%wavsav_depth = c_loc(store%depth)
    a%wavsav_theta = c_loc(store%theta)
    a%wavsav_flux = c_loc(store%flux)
    a%wavsav_speed = c_loc(store%speed)
    a%wavsav_nwaves = c_loc(store%nwaves)
  end function store_args

end submodule UzfCellGroupWaves
