submodule(LakModule) LakModuleImplicit
contains

  ! -- documented on the LakType type-bound procedure in gwf-lak.f90
  module procedure lak_budget_nogwf
  !
  b = lak_rs_budget_nogwf(this%lak_args(), n, stage)
  end procedure lak_budget_nogwf

  ! -- documented on the LakType type-bound procedure in gwf-lak.f90
  module procedure lak_fc_implicit
  ! -- local
  integer(I4B) :: n, j, ipos, nconn
  integer(I4B), dimension(:), allocatable :: celldiag
  logical(LGP) :: llegacy
  real(DP) :: avail, sout
  real(DP), dimension(:), pointer, contiguous :: amat
  !
  ! -- update simoutrate at the current stages so the routed outlet inflow to
  !    downstream lakes (lak_calculate_outlet_inflow, read in lak_budget_nogwf)
  !    reflects the latest upstream stages (lagged one outer iteration). The
  !    outlet outflow sink itself is linearized per lake in lak_budget_nogwf.
  if (this%noutlets > 0) then
    do n = 1, this%nlakes
      if (this%iboundpak(n) < 1) cycle
      avail = DEP20
      call this%lak_calculate_outlet_outflow(n, this%xnewpak(n), avail, sout)
    end do
  end if
  !
  ! -- development option: force every active lake onto the legacy solver (used
  !    to test that assembly against the legacy formulation)
  if (this%iforceleg /= 0) then
    do n = 1, this%nlakes
      if (this%iboundpak(n) > 0) this%ilegacy(n) = 1
    end do
  end if
  n = this%iforceleglak
  if (n > 0) then
    if (this%iboundpak(n) > 0) this%ilegacy(n) = 1
  end if
  !
  ! -- solve the stage of any lake assigned to the legacy solver against the
  !    current groundwater heads. Such a lake is then
  !    assembled below like a constant-stage lake at its solved stage, so a
  !    weakly connected or disconnected lake -- which is poorly conditioned as
  !    a matrix unknown -- is handled by the robust 1D substitution instead.
  llegacy = .false.
  do n = 1, this%nlakes
    if (this%ilegacy(n) /= 0) then
      llegacy = .true.
      exit
    end if
  end do
  if (llegacy) then
    call this%lak_solve(only_legacy=.true.)
  end if
  !
  ! -- provide the outlet outflow to the mover, once, now that simoutrate is
  !    final for the implicit lakes and for any lake on the legacy solver
  !    (matches the mover-provider accumulation at the end of lak_solve)
  if (this%noutlets > 0 .and. this%imover == 1) then
    do n = 1, this%noutlets
      call this%pakmvrobj%accumulate_qformvr(n, -this%simoutrate(n))
    end do
  end if
  !
  ! -- diagonal position of the cell each connection is now on
  nconn = size(this%idxcellid)
  allocate (celldiag(nconn))
  ipos = 0
  do n = 1, this%nlakes
    do j = this%idxlakeconn(n), this%idxlakeconn(n + 1) - 1
      ipos = ipos + 1
      celldiag(ipos) = cell_diag_pos(ipos, this%gwfconn(j))
    end do
  end do
  !
  ! -- add the lake rows and the lake-aquifer coupling in Rust
  amat => matrix_sln%get_values()
  call lak_rs_fc_implicit(this%lak_args(), nconn, this%idxlocnode, &
                          this%idxdiag, this%idxcellid, this%idxoffdglo, &
                          this%idxsymdglo, this%idxsymoffdglo, celldiag, &
                          size(rhs), rhs, size(amat), amat)
  deallocate (celldiag)

contains

  !> @brief Matrix position of the diagonal of a connected cell
  !!
  !! A connection moved to a lower cell (lak_cf) has no stored position, so
  !! the diagonal of the cell is looked up.
  !<
  function cell_diag_pos(ipos, igwfnode) result(idiag)
    ! -- dummy
    integer(I4B), intent(in) :: ipos !< connection index in the idx* arrays
    integer(I4B), intent(in) :: igwfnode !< cell the connection is on
    ! -- return
    integer(I4B) :: idiag
    !
    if (igwfnode == this%idxcellid(ipos)) then
      idiag = this%idxsymdglo(ipos)
    else
      idiag = matrix_sln%get_position_diag(igwfnode + this%moffset)
    end if
  end function cell_diag_pos
  end procedure lak_fc_implicit

  ! -- documented on the LakType type-bound procedure in gwf-lak.f90
  module procedure lak_set_legacy
  !
  call lak_rs_set_legacy(this%lak_args(), kiter, icnvgmod)
  end procedure lak_set_legacy

  ! -- documented on the LakType type-bound procedure in gwf-lak.f90
  module procedure lak_check_disconnected
  ! -- local
  character(len=LINELENGTH) :: warnmsg
  integer(I4B) :: n
  logical(LGP) :: haslegacy
  !
  ! -- only the implicit formulation couples the stage to the solver
  if (this%iimplicit == 0) return
  !
  ! -- only warn if a lake was switched to the legacy solver (otherwise the lake is
  !    not the cause of the non-convergence)
  haslegacy = .false.
  do n = 1, this%nlakes
    if (this%ilegacy(n) /= 0) then
      haslegacy = .true.
      exit
    end if
  end do
  if (.not. haslegacy) return
  !
  ! -- warn with remedies; deduplicated so it is issued at most once
  write (warnmsg, '(a)') &
    "IMPLICIT lake option in package '"//trim(this%packName)//"' did not "// &
    "converge even after switching a stalled lake to the substitution "// &
    "solver. The default solver needs fewer outer iterations for such a "// &
    "lake; consider omitting IMPLICIT, adding an outlet, increasing the "// &
    "leakance, or running transient."
  call store_warning(warnmsg, substring=warnmsg(:40))
  end procedure lak_check_disconnected

end submodule LakModuleImplicit
