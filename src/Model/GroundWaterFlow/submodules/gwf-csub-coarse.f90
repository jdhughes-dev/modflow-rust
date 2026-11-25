!> @brief CSUB package coarse-grained storage
!<
submodule(GwfCsubModule) GwfCsubModuleCoarse
contains

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_cg_fc(this, node, tled, area, hcell, hcellold, hcof, &
                               rhs)
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: tled !< recripicol of the time step length
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head
    real(DP), intent(in) :: hcellold !< previous head
    real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
    real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    !
    call csub_rs_cg_fc(this%csub_args(), this%dis%rs_args(), node, tled, area, &
                       hcell, hcellold, hcof, rhs)
  end subroutine csub_cg_fc

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_cg_fn(this, node, tled, area, hcell, hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: node !< node number
    real(DP), intent(in) :: tled !< reciprocal of the time step length
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
    real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    !
    call csub_rs_cg_fn(this%csub_args(), this%dis%rs_args(), node, tled, area, &
                       hcell, hcof, rhs)
  end subroutine csub_cg_fn

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_cg_calc_comp(this, node, hcell, hcellold, comp)
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: comp !< coarse-grained compaction
    !
    comp = csub_rs_cg_calc_comp(this%csub_args(), this%dis%rs_args(), node, &
                                hcell, hcellold)
  end subroutine csub_cg_calc_comp

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_cg_update(this, node)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: node !< cell node number
    !
    call csub_rs_cg_update(this%csub_args(), this%dis%rs_args(), node)
  end subroutine csub_cg_update

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_cg_wcomp_fc(this, node, tled, area, hcell, hcellold, &
                                     hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: tled !< reciprocal of the time step length
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
    real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    !
    call csub_rs_wcomp(this%csub_args(), this%dis%rs_args(), 1, 0, node, tled, &
                       area, hcell, hcellold, hcof, rhs)
  end subroutine csub_cg_wcomp_fc

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_cg_wcomp_fn(this, node, tled, area, hcell, hcellold, &
                                     hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: tled !< reciprocal of the time step length
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: hcof !< coarse-grained A matrix entry
    real(DP), intent(inout) :: rhs !< coarse-grained right-hand side entry
    !
    call csub_rs_wcomp(this%csub_args(), this%dis%rs_args(), 2, 0, node, tled, &
                       area, hcell, hcellold, hcof, rhs)
  end subroutine csub_cg_wcomp_fn

end submodule GwfCsubModuleCoarse
