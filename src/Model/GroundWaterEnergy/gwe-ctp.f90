module GweCtpModule
  !
  use iso_c_binding, only: c_int, c_double, c_loc, c_null_ptr
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DONE, NAMEDBOUNDFLAG, LENFTYPE, &
                             LENPACKAGENAME, LENVARNAME
  use SimVariablesModule, only: errmsg
  use SimModule, only: count_errors, store_error, store_error_filename
  use ObsModule, only: DefaultObsIdProcessor
  use BndModule, only: BndType, BndArgsType, BndFcArgsType, BndCfArgsType, &
                       BND_CF_NONE, BndFlowArgsType, BND_FLOW_CONSTANT
  use BndExtModule, only: BndExtType
  use ObserveModule, only: ObserveType
  use TimeSeriesLinkModule, only: TimeSeriesLinkType, &
                                  GetTimeSeriesLinkFromList
  use MatrixBaseModule
  !
  implicit none
  !
  interface
    subroutine gwf_chd_ad(args, head, xnew, xold) bind(C, name='gwf_chd_ad')
      import :: BndArgsType, c_double
      type(BndArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(in) :: head
      real(c_double), dimension(*), intent(inout) :: xnew, xold
    end subroutine gwf_chd_ad
    subroutine gwf_chd_rate(nbound, nodes, nja, nodelist, ibound, ia, ja, &
                            flowja, rhs, hcof, simvals, ratein, rateout) &
      bind(C, name='gwf_chd_rate')
      import :: c_int, c_double
      integer(c_int), value :: nbound, nodes, nja
      integer(c_int), dimension(*), intent(in) :: nodelist, ibound, ia, ja
      real(c_double), dimension(*), intent(inout) :: flowja, rhs, hcof, &
                                                     simvals, ratein, rateout
    end subroutine gwf_chd_rate
  end interface
  !
  private
  public :: ctp_create
  !
  character(len=LENFTYPE) :: ftype = 'CTP'
  character(len=LENPACKAGENAME) :: text = '             CTP'
  !
  type, extends(BndExtType) :: GweCtpType

    real(DP), dimension(:), pointer, contiguous :: tspvar => null() !< constant temperature array
    real(DP), dimension(:), pointer, contiguous :: ratectpin => null() !< simulated flows into constant temperature (excluding other CNTs)
    real(DP), dimension(:), pointer, contiguous :: ratectpout => null() !< simulated flows out of constant temperature (excluding to other CNTs)
    character(len=LENVARNAME) :: depvartype = '' !< stores string of dependent variable type, depending on model type
  contains
    procedure :: bnd_rp => ctp_rp
    procedure :: bnd_ad => ctp_ad
    procedure :: bnd_ck => ctp_ck
    procedure :: bnd_fc => ctp_fc
    procedure :: bnd_fc_args => ctp_fc_args
    procedure :: bnd_cf_args => ctp_cf_args
    procedure :: bnd_flow_args => ctp_flow_args
    procedure :: bnd_cq => ctp_cq
    procedure :: bnd_bd => ctp_bd
    procedure :: bnd_da => ctp_da
    procedure :: allocate_arrays => ctp_allocate_arrays
    procedure :: define_listlabel
    procedure :: bound_value => ctp_bound_value
    procedure :: temp_mult
    ! -- methods for observations
    procedure, public :: bnd_obs_supported => ctp_obs_supported
    procedure, public :: bnd_df_obs => ctp_df_obs
    ! -- method for time series
    procedure, public :: bnd_rp_ts => ctp_rp_ts
  end type GweCtpType

contains

  !> @brief Create a new constant temperature package
  !!
  !! Routine points packobj to the newly created package
  !<
  subroutine ctp_create(packobj, id, ibcnum, inunit, iout, namemodel, pakname, &
                        depvartype, mempath)
    ! -- dummy
    class(BndType), pointer :: packobj
    integer(I4B), intent(in) :: id
    integer(I4B), intent(in) :: ibcnum
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    character(len=*), intent(in) :: namemodel
    character(len=*), intent(in) :: pakname
    character(len=LENVARNAME), intent(in) :: depvartype
    character(len=*), intent(in) :: mempath
    ! -- local
    type(GweCtpType), pointer :: ctpobj
    !
    ! -- allocate the object and assign values to object variables
    allocate (ctpobj)
    packobj => ctpobj
    !
    ! -- create name and memory path
    call packobj%set_names(ibcnum, namemodel, pakname, ftype, mempath)
    packobj%text = text
    !
    ! -- allocate scalars
    call ctpobj%allocate_scalars()
    !
    ! -- initialize package
    call packobj%pack_initialize()
    !
    ! -- store values
    packobj%inunit = inunit
    packobj%iout = iout
    packobj%id = id
    packobj%ibcnum = ibcnum
    packobj%ncolbnd = 1
    packobj%iscloc = 1
    !
    ! -- Store the appropriate label based on the dependent variable
    ctpobj%depvartype = depvartype
  end subroutine ctp_create

  !> @brief Allocate arrays specific to the constant temperature package
  !<
  subroutine ctp_allocate_arrays(this, nodelist, auxvar)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr, mem_checkin
    ! -- dummy
    class(GweCtpType) :: this
    integer(I4B), dimension(:), pointer, contiguous, optional :: nodelist
    real(DP), dimension(:, :), pointer, contiguous, optional :: auxvar
    ! -- local
    integer(I4B) :: i
    !
    ! -- call standard BndType allocate scalars
    call this%BndExtType%allocate_arrays(nodelist, auxvar)
    !
    ! -- allocate ratectpex
    call mem_allocate(this%ratectpin, this%maxbound, 'RATECTPIN', this%memoryPath)
    call mem_allocate(this%ratectpout, this%maxbound, 'RATECTPOUT', &
                      this%memoryPath)
    do i = 1, this%maxbound
      this%ratectpin(i) = DZERO
      this%ratectpout(i) = DZERO
    end do
    ! -- set constant head array input context pointer
    call mem_setptr(this%tspvar, 'TSPVAR', this%input_mempath)
    !
    ! -- checkin constant head array input context pointer
    call mem_checkin(this%tspvar, 'TSPVAR', this%memoryPath, &
                     'TSPVAR', this%input_mempath)
    !
  end subroutine ctp_allocate_arrays

  !> @brief Constant temperature read and prepare (rp) routine
  !<
  subroutine ctp_rp(this)
    ! -- modules
    use SimModule, only: store_error
    use InputOutputModule, only: lowcase
    implicit none
    ! -- dummy
    class(GweCtpType), intent(inout) :: this
    ! -- local
    integer(I4B) :: i, node, ibd, ierr
    character(len=30) :: nodestr
    character(len=LENVARNAME) :: dvtype
    !
    ! -- Reset previous CTPs to active cell
    do i = 1, this%nbound
      node = this%nodelist(i)
      this%ibound(node) = this%ibcnum
    end do
    !
    ! -- Call the parent class read and prepare
    call this%BndExtType%bnd_rp()
    !
    ! -- Set ibound to -(ibcnum + 1) for constant temperature cells
    ierr = 0
    do i = 1, this%nbound
      node = this%nodelist(i)
      ibd = this%ibound(node)
      if (ibd < 0) then
        call this%dis%noder_to_string(node, nodestr)
        dvtype = trim(this%depvartype)
        call lowcase(dvtype)
        call store_error('Cell is already a constant ' &
                         //dvtype//': '//trim(adjustl(nodestr)))
        ierr = ierr + 1
      else
        this%ibound(node) = -this%ibcnum
      end if
    end do
    !
    ! -- Stop if errors detected
    if (ierr > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine ctp_rp

  !> @brief Constant temperature package advance routine
  !!
  !! Add package connections to matrix
  !<
  subroutine ctp_ad(this)
    ! -- dummy
    class(GweCtpType) :: this
    !
    ! -- Advance the time series
    call this%TsManager%ad()
    !
    ! -- Set the temperature of each constant temperature cell
    if (this%nbound > 0) then
      call gwf_chd_ad(this%rs_args(), this%tspvar, this%xnew, this%xold)
    end if
    !
    ! -- For each observation, push simulated value and corresponding
    !    simulation time from "current" to "preceding" and reset
    !    "current" value.
    call this%obs%obs_ad()
  end subroutine ctp_ad

  !> @brief Check constant temperature boundary condition data
  !<
  subroutine ctp_ck(this)
    ! -- dummy
    class(GweCtpType), intent(inout) :: this
    ! -- local
    character(len=30) :: nodestr
    integer(I4B) :: i
    integer(I4B) :: node
    ! -- formats
    character(len=*), parameter :: fmtctperr = &
      &"('Specified dependent variable boundary ',i0, &
      &' temperature (',g0,') is less than zero for cell', a)"
    !
    ! -- check stress period data
    do i = 1, this%nbound
      node = this%nodelist(i)
      ! -- accumulate errors
      if (this%temp_mult(i) < DZERO) then
        call this%dis%noder_to_string(node, nodestr)
        write (errmsg, fmt=fmtctperr) i, this%tspvar(i), trim(nodestr)
        call store_error(errmsg)
      end if
    end do
    !
    ! -- write summary of ctp package error messages
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine ctp_ck

  !> @brief Arguments of the cf stage for Rust: the package has none
  !<
  function ctp_cf_args(this) result(a)
    class(GweCtpType), target :: this
    type(BndCfArgsType) :: a
    !
    a = this%cf_args_rs(BND_CF_NONE)
  end function ctp_cf_args

  !> @brief Arguments of the flow and budget stages for Rust: the flows
  !! into and out of each constant cell, as ctp_cq and ctp_bd
  !<
  function ctp_flow_args(this) result(a)
    class(GweCtpType), target :: this
    type(BndFlowArgsType) :: a
    !
    a = this%BndType%bnd_flow_args()
    a%kind = BND_FLOW_CONSTANT
    a%ratein = c_null_ptr
    a%rateout = c_null_ptr
    if (size(this%ratectpin) > 0) then
      a%ratein = c_loc(this%ratectpin)
      a%rateout = c_loc(this%ratectpout)
    end if
  end function ctp_flow_args

  !> @brief Override bnd_fc and do nothing
  !!
  !! For constant temperature boundary type, the call to bnd_fc needs to be
  !! overwritten to prevent logic found in bnd from being executed
  !<
  !> @brief Arguments of the fc stage for Rust: ctp_fc adds no terms, so
  !! there are no boundaries to copy
  !<
  function ctp_fc_args(this) result(a)
    class(GweCtpType) :: this
    type(BndFcArgsType) :: a
    !
    a = this%fc_args_rs(0)
    a%nbound = 0
  end function ctp_fc_args

  subroutine ctp_fc(this, rhs, ia, idxglo, matrix_sln)
    ! -- dummy
    class(GweCtpType) :: this
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: ia
    integer(I4B), dimension(:), intent(in) :: idxglo
    class(MatrixBaseType), pointer :: matrix_sln
  end subroutine ctp_fc

  !> @brief Calculate flow associated with constant temperature boundary
  !!
  !! This method overrides bnd_cq()
  !<
  subroutine ctp_cq(this, x, flowja, iadv)
    ! -- dummy
    class(GweCtpType), intent(inout) :: this
    real(DP), dimension(:), intent(in) :: x
    real(DP), dimension(:), contiguous, intent(inout) :: flowja
    integer(I4B), optional, intent(in) :: iadv
    !
    ! -- the rate of each cell balances the flows of its connections
    if (this%nbound > 0) then
      call gwf_chd_rate(this%nbound, this%dis%nodes, size(flowja), &
                        this%nodelist, this%ibound, this%dis%con%ia, &
                        this%dis%con%ja, flowja, this%rhs, this%hcof, &
                        this%simvals, this%ratectpin, this%ratectpout)
    end if
  end subroutine ctp_cq

  !> @brief Add package ratin/ratout to model budget
  !<
  subroutine ctp_bd(this, model_budget)
    ! -- modules
    use TdisModule, only: delt
    use BudgetModule, only: BudgetType, rate_accumulator
    ! -- dummy
    class(GweCtpType) :: this
    ! -- local
    type(BudgetType), intent(inout) :: model_budget
    real(DP) :: ratin
    real(DP) :: ratout
    real(DP) :: dum
    integer(I4B) :: isuppress_output
    !
    isuppress_output = 0
    call rate_accumulator(this%ratectpin(1:this%nbound), ratin, dum)
    call rate_accumulator(this%ratectpout(1:this%nbound), ratout, dum)
    call model_budget%addentry(ratin, ratout, delt, this%text, &
                               isuppress_output, this%packName)
  end subroutine ctp_bd

  !> @brief Deallocate memory
  !!
  !!  Method to deallocate memory for the package.
  !<
  subroutine ctp_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(GweCtpType) :: this
    !
    ! -- Deallocate parent package
    call this%BndExtType%bnd_da()
    !
    ! -- arrays
    call mem_deallocate(this%ratectpin)
    call mem_deallocate(this%ratectpout)
    call mem_deallocate(this%tspvar, 'TSPVAR', this%memoryPath)
  end subroutine ctp_da

  !> @brief Define labels used in list file
  !!
  !! Define the list heading that is written to iout when PRINT_INPUT option
  !! is used.
  !<
  subroutine define_listlabel(this)
    ! -- dummy
    class(GweCtpType), intent(inout) :: this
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
    write (this%listlabel, '(a, a16)') trim(this%listlabel), &
      trim(this%depvartype)
    if (this%inamedbound == 1) then
      write (this%listlabel, '(a, a16)') trim(this%listlabel), 'BOUNDARY NAME'
    end if
  end subroutine define_listlabel

  !> @brief Procedure related to observation processing
  !!
  !! This routine:
  !!   - returns true because the SDV package supports observations,
  !!   - overrides packagetype%_obs_supported()
  logical function ctp_obs_supported(this)
    ! -- dummy
    class(GweCtpType) :: this
    !
    ctp_obs_supported = .true.
  end function ctp_obs_supported

  !> @brief Procedure related to observation processing
  !!
  !! This routine:
  !!   - defines observations
  !!   - stores observation types supported by either of the SDV packages
  !!     (CTP or CTP),
  !!   - overrides BndExtType%bnd_df_obs
  !<
  subroutine ctp_df_obs(this)
    ! -- dummy
    class(GweCtpType) :: this
    ! -- local
    integer(I4B) :: indx
    !
    call this%obs%StoreObsType(this%filtyp, .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => DefaultObsIdProcessor
  end subroutine ctp_df_obs

  ! -- Procedure related to time series

  !> @brief Procedure related to time series
  !!
  !! Assign tsLink%Text appropriately for all time series in use by package.
  !! For the constant temperature packages, the dependent variable can also be
  !! controlled by a time series.
  !<
  subroutine ctp_rp_ts(this)
    ! -- dummy
    class(GweCtpType), intent(inout) :: this
    ! -- local
    integer(I4B) :: i, nlinks
    type(TimeSeriesLinkType), pointer :: tslink => null()
    !
    nlinks = this%TsManager%boundtslinks%Count()
    do i = 1, nlinks
      tslink => GetTimeSeriesLinkFromList(this%TsManager%boundtslinks, i)
      if (associated(tslink)) then
        select case (tslink%JCol)
        case (1)
          tslink%Text = trim(this%depvartype)
        end select
      end if
    end do
  end subroutine ctp_rp_ts

  !> @brief Apply auxiliary multiplier to specified temperature if
  !< appropriate
  function temp_mult(this, row) result(temp)
    ! -- modules
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(GweCtpType), intent(inout) :: this
    integer(I4B), intent(in) :: row
    ! -- result
    real(DP) :: temp
    !
    if (this%iauxmultcol > 0) then
      temp = this%tspvar(row) * this%auxvar(this%iauxmultcol, row)
    else
      temp = this%tspvar(row)
    end if
  end function temp_mult

  !> @brief Return a bound value
  !!
  !!  Return a bound value associated with an ncolbnd index and row.
  !<
  function ctp_bound_value(this, col, row) result(bndval)
    ! -- modules
    use ConstantsModule, only: DZERO
    ! -- dummy variables
    class(GweCtpType), intent(inout) :: this
    integer(I4B), intent(in) :: col
    integer(I4B), intent(in) :: row
    ! -- result
    real(DP) :: bndval
    !
    select case (col)
    case (1)
      bndval = this%temp_mult(row)
    case default
      write (errmsg, '(3a)') 'Programming error. ', &
               & adjustl(trim(this%filtyp)), ' bound value requested column '&
               &'outside range of ncolbnd (1).'
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
    end select
  end function ctp_bound_value

end module GweCtpModule
