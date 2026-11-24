!> @brief Evapotranspiration from the unsaturated zone and the water table
!!
!! The evapotranspiration is computed in Rust (uzf_et.rs).
!<
submodule(UzfCellGroupModule) UzfCellGroupEt
contains

  !> @brief Set potential evapotranspiration left for the water table
  !<
  module procedure setgwpet
  call uzf_cell_rs_setgwpet(this%rs_args(), icell, delt)
  end procedure setgwpet

  !> @brief Set potential evapotranspiration left for the cell below
  !<
  module procedure setbelowpet
  call uzf_cell_rs_setbelowpet(this%rs_args(), icell, jbelow, delt)
  end procedure setbelowpet

  !> @brief Capillary pressure head at water content tho
  !<
  module procedure caph
  caph = uzf_cell_rs_caph(this%rs_args(), icell, tho)
  end procedure caph

  !> @brief Evapotranspiration from the water table and its terms
  !<
  module procedure simgwet
  call uzf_cell_rs_simgwet(this%rs_args(), igwetflag, icell, hgwf, trhs, &
                           thcof, det)
  end procedure simgwet

end submodule UzfCellGroupEt
