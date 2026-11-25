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
  integer(I4B) :: n, j, ipos, iloc, igwfnode
  logical(LGP) :: llegacy
  real(DP) :: hlak, head, flow, gwfhcof, gwfrhs
  real(DP) :: b0, b1, dbds, avail, sout, csum, deps, adiag
  real(DP) :: dqds, dqdh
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
  ipos = 0
  do n = 1, this%nlakes
    iloc = this%idxlocnode(n)
    hlak = this%xnewpak(n)
    if (this%ilegacy(n) /= 0 .and. this%iboundpak(n) > 0) then
      !
      ! -- legacy-solved lake: its stage was solved by substitution above. Hold the
      !    lake row at that stage (unit diagonal) and add the resulting
      !    lake-aquifer exchange (this%hcof/this%rhs, exactly as the legacy
      !    formulation does) to the connected gwf cells.
      call matrix_sln%add_value_pos(this%idxdiag(n), DONE)
      rhs(iloc) = hlak
      do j = this%idxlakeconn(n), this%idxlakeconn(n + 1) - 1
        ipos = ipos + 1
        igwfnode = this%gwfconn(j)
        if (this%ibound(igwfnode) < 1) cycle
        call matrix_sln%add_value_pos(cell_diag_pos(ipos, igwfnode), &
                                      this%hcof(j))
        rhs(igwfnode) = rhs(igwfnode) + this%rhs(j)
      end do
    else if (this%iboundpak(n) > 0) then
      !
      ! -- active lake: linearize the non-seepage budget B(stage) about the
      !    current stage with a finite difference. dB/dstage goes on the
      !    lake-row diagonal and (dB/dstage*stage - B) goes on the rhs.
      call this%lak_budget_nogwf(n, hlak, b0)
      call this%lak_budget_nogwf(n, hlak + this%delh, b1)
      dbds = (b1 - b0) / this%delh
      call matrix_sln%add_value_pos(this%idxdiag(n), dbds)
      rhs(iloc) = rhs(iloc) + dbds * hlak - b0
      adiag = dbds
      !
      do j = this%idxlakeconn(n), this%idxlakeconn(n + 1) - 1
        ipos = ipos + 1
        igwfnode = this%gwfconn(j)
        if (this%ibound(igwfnode) < 1) cycle
        head = this%xnew(igwfnode)
        !
        ! -- lakebed seepage and its derivatives. The lake stage and the
        !    connected-cell head are each kept at or above the lake bottom,
        !    the same wet/dry cutoff as the default formulation. A wet
        !    connection (dps = dph = 1) couples both stage and head; a perched
        !    connection (dph = 0) drops the head coupling but keeps the stage
        !    coupling (dqds), so the lake-stage diagonal stays non-zero and the
        !    perched leakage still responds to stage.
        call this%lak_calculate_conn_exchange_deriv(n, j, hlak, head, flow, &
                                                    dqds, dqdh)
        !
        ! -- a vertical connection moved to a lower cell when its cell went dry
        !    (lak_cf) has no matrix entries with the lake. Couple it as the
        !    default formulation does: the stage derivative on the lake row with
        !    the head lagged one outer iteration, and the head derivative on the
        !    cell's diagonal with the stage lagged. Both rows use the same flow
        !    that lak_cq reports.
        if (igwfnode /= this%idxcellid(ipos)) then
          call matrix_sln%add_value_pos(this%idxdiag(n), dqds)
          rhs(iloc) = rhs(iloc) + dqds * hlak - flow
          adiag = adiag + dqds
          call matrix_sln%add_value_pos(cell_diag_pos(ipos, igwfnode), -dqdh)
          rhs(igwfnode) = rhs(igwfnode) - dqdh * head + flow
          cycle
        end if
        call matrix_sln%add_value_pos(this%idxdiag(n), dqds)
        call matrix_sln%add_value_pos(this%idxoffdglo(ipos), dqdh)
        call matrix_sln%add_value_pos(this%idxsymdglo(ipos), -dqdh)
        call matrix_sln%add_value_pos(this%idxsymoffdglo(ipos), -dqds)
        rhs(iloc) = rhs(iloc) + dqds * hlak + dqdh * head - flow
        rhs(igwfnode) = rhs(igwfnode) - dqdh * head - dqds * hlak + flow
        adiag = adiag + dqds
      end do
      !
      ! -- keep the row solvable when its diagonal is still (near) zero -- a
      !    lake with no wet connections and no storage. Add a small diagonal
      !    term and a matching rhs term so the row holds the stage at its
      !    current value; the contribution is exactly zero at convergence.
      csum = DZERO
      do j = this%idxlakeconn(n), this%idxlakeconn(n + 1) - 1
        csum = csum + this%satcond(j)
      end do
      deps = DEM9 * csum + DPREC
      if (abs(adiag) < deps) then
        call matrix_sln%add_value_pos(this%idxdiag(n), -deps)
        rhs(iloc) = rhs(iloc) - deps * hlak
      end if
    else if (this%iboundpak(n) < 0) then
      !
      ! -- constant-stage lake: hold the lake row at the specified stage and
      !    add the seepage to the gwf cells as a constant exchange evaluated at
      !    the fixed stage
      call matrix_sln%add_value_pos(this%idxdiag(n), DONE)
      rhs(iloc) = hlak
      do j = this%idxlakeconn(n), this%idxlakeconn(n + 1) - 1
        ipos = ipos + 1
        igwfnode = this%gwfconn(j)
        if (this%ibound(igwfnode) < 1) cycle
        head = this%xnew(igwfnode)
        call this%lak_calculate_conn_exchange(n, j, hlak, head, flow, &
                                              gwfhcof, gwfrhs)
        call matrix_sln%add_value_pos(cell_diag_pos(ipos, igwfnode), gwfhcof)
        rhs(igwfnode) = rhs(igwfnode) + gwfrhs
      end do
    else
      !
      ! -- inactive lake (iboundpak == 0): the lake is absent and exchanges no
      !    water with the aquifer. Disconnect the lake row (its global ibound
      !    is 0, so the solver drops the equation) with a unit diagonal and add
      !    NO seepage to the gwf cells. Only advance ipos to keep the
      !    connection index aligned. rhs is left at zero so the large
      !    placeholder value used for an inactive stage is not added to the
      !    linear system.
      call matrix_sln%add_value_pos(this%idxdiag(n), DONE)
      rhs(iloc) = DZERO
      do j = this%idxlakeconn(n), this%idxlakeconn(n + 1) - 1
        ipos = ipos + 1
      end do
    end if
  end do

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
