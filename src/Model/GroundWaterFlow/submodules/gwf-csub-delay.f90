!> @brief CSUB package delay interbeds
!<
submodule(GwfCsubModule) GwfCsubModuleDelay

contains

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_head_check(this, ib)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    !
    call csub_rs_delay(this%csub_args(), this%dis%rs_args(), 2, ib)
  end subroutine csub_delay_head_check

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_init_zcell(this, ib)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    !
    call csub_rs_delay(this%csub_args(), this%dis%rs_args(), 1, ib)
  end subroutine csub_delay_init_zcell

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_calc_dstor(this, ib, hcell, stoe, stoi)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(inout) :: stoe !< current elastic storage change in delay interbed
    real(DP), intent(inout) :: stoi !< current inelastic storage change in delay interbed
    !
    call csub_rs_delay_calc_dstor(this%csub_args(), this%dis%rs_args(), ib, &
                                  hcell, stoe, stoi)
  end subroutine csub_delay_calc_dstor

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_calc_wcomp(this, ib, dwc)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    real(DP), intent(inout) :: dwc !< current water compressibility change in delay interbed
    !
    dwc = csub_rs_delay_calc_wcomp(this%csub_args(), this%dis%rs_args(), ib)
  end subroutine csub_delay_calc_wcomp

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_calc_comp(this, ib, hcell, hcellold, comp, &
                                         compi, compe)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP), intent(in) :: hcellold !< previous head in cell
    real(DP), intent(inout) :: comp !< compaction in delay interbed
    real(DP), intent(inout) :: compi !< inelastic compaction in delay interbed
    real(DP), intent(inout) :: compe !< elastic compaction in delay interbed
    !
    call csub_rs_delay_calc_comp(this%csub_args(), this%dis%rs_args(), ib, &
                                 hcell, hcellold, comp, compi, compe)
  end subroutine csub_delay_calc_comp

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_update(this, ib)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    !
    call csub_rs_interbed_update(this%csub_args(), this%dis%rs_args(), ib)
  end subroutine csub_delay_update

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module subroutine csub_delay_fc(this, ib, hcof, rhs)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    real(DP), intent(inout) :: hcof !< head dependent coefficient
    real(DP), intent(inout) :: rhs !< right-hand side
    !
    call csub_rs_delay_fc(this%csub_args(), this%dis%rs_args(), ib, hcof, rhs)
  end subroutine csub_delay_fc

  ! -- documented on the GwfCsubType type-bound procedure in gwf-csub.f90
  module function csub_calc_delay_flow(this, ib, n, hcell) result(q)
    ! -- dummy variables
    class(GwfCsubType), intent(inout) :: this
    integer(I4B), intent(in) :: ib !< interbed number
    integer(I4B), intent(in) :: n !< delay interbed cell
    real(DP), intent(in) :: hcell !< current head in cell
    real(DP) :: q
    real(DP) :: q
    !
    q = csub_rs_calc_delay_flow(this%csub_args(), this%dis%rs_args(), ib, n, &
                                hcell)
  end function csub_calc_delay_flow

end submodule GwfCsubModuleDelay
