!> @brief CSUB package no-delay interbed storage
!<
submodule(GwfCsubModule) GwfCsubModuleNodelay
contains

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_nodelay_update(this, i)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: i
    !
    call csub_rs_interbed_update(this%csub_args(), this%dis%rs_args(), i)
  end subroutine csub_nodelay_update

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_nodelay_calc_comp(this, ib, hcell, hcellold, comp, &
                                           rho1, rho2)
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    real(DP), intent(in) :: hcell !< current head for the cell
    real(DP), intent(in) :: hcellold !< previous head for the cell
    real(DP), intent(inout) :: comp !< no-delay interbed compaction
    real(DP), intent(inout) :: rho1 !< current storage coefficient based on Sske
    real(DP), intent(inout) :: rho2 !< current storage coefficient based on Ssk
    !
    call csub_rs_nodelay_calc_comp(this%csub_args(), this%dis%rs_args(), ib, &
                                   hcell, hcellold, comp, rho1, rho2)
  end subroutine csub_nodelay_calc_comp

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_interbed_fc(this, ib, node, area, hcell, hcellold, &
                                     hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: hcof !< interbed A matrix entry
    real(DP), intent(inout) :: rhs !< interbed right-hand side
    !
    call csub_rs_interbed(this%csub_args(), this%dis%rs_args(), 0, ib, node, &
                          area, hcell, hcellold, hcof, rhs)
  end subroutine csub_interbed_fc

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_interbed_fn(this, ib, node, area, hcell, hcellold, &
                                     hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in a cell
    real(DP), intent(in) :: hcellold !< previous head in a cell
    real(DP), intent(inout) :: hcof !< interbed A matrix entry
    real(DP), intent(inout) :: rhs !< interbed right-hand side entry
    !
    call csub_rs_interbed(this%csub_args(), this%dis%rs_args(), 1, ib, node, &
                          area, hcell, hcellold, hcof, rhs)
  end subroutine csub_interbed_fn

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_nodelay_wcomp_fc(this, ib, node, tled, area, hcell, &
                                          hcellold, hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: tled !< reciprocal of time step length
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: hcof !< no-delay A matrix entry
    real(DP), intent(inout) :: rhs !< no-delay right-hand side entry
    !
    call csub_rs_wcomp(this%csub_args(), this%dis%rs_args(), 3, ib, node, &
                       tled, area, hcell, hcellold, hcof, rhs)
  end subroutine csub_nodelay_wcomp_fc

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_nodelay_wcomp_fn(this, ib, node, tled, area, hcell, &
                                          hcellold, hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    integer(I4B), intent(in) :: node !< cell node number
    real(DP), intent(in) :: tled !< reciprocal of time step length
    real(DP), intent(in) :: area !< horizontal cell area
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: hcof !< no-delay A matrix entry
    real(DP), intent(inout) :: rhs !< no-delay right-hand side entry
    !
    call csub_rs_wcomp(this%csub_args(), this%dis%rs_args(), 4, ib, node, &
                       tled, area, hcell, hcellold, hcof, rhs)
  end subroutine csub_nodelay_wcomp_fn

end submodule GwfCsubModuleNodelay
