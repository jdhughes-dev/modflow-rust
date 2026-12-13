module rivmodule
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, LENFTYPE, LENPACKAGENAME
  use SimVariablesModule, only: errmsg
  use SimModule, only: count_errors, store_error, store_error_filename
  use MemoryHelperModule, only: create_mem_path
  use BndModule, only: BndType, BndArgsType, BndFcArgsType, BndCfArgsType, &
                       BND_CF_RIV
  use BndExtModule, only: BndExtType
  use ObsModule, only: DefaultObsIdProcessor
  use MatrixBaseModule
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr, &
                           c_char, c_null_char
  !
  implicit none
  !
  private
  public :: riv_create
  public :: RivType
  !
  character(len=LENFTYPE) :: ftype = 'RIV'
  character(len=LENPACKAGENAME) :: text = '             RIV'
  !
  interface
    subroutine gwf_riv_cf(args, cond, stage, rbot, hcof, rhs) &
      bind(C, name='gwf_riv_cf')
      import :: BndArgsType, c_double
      type(BndArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(in) :: cond, stage, rbot
      real(c_double), dimension(*), intent(inout) :: hcof, rhs
    end subroutine gwf_riv_cf
    subroutine riv_rs_ck(dis, ict, pkg, input, flags) &
      bind(C, name='riv_rs_ck')
      import :: c_char, c_int
      character(kind=c_char), dimension(*), intent(in) :: dis, ict, pkg, input
      integer(c_int), dimension(*), intent(inout) :: flags
    end subroutine riv_rs_ck
  end interface
  !
  integer(I4B), parameter :: CK_RBOT = 1 !< riverbed bottom below a convertible cell bottom
  integer(I4B), parameter :: CK_STAGE_RBOT = 2 !< stage below the riverbed bottom
  integer(I4B), parameter :: CK_STAGE = 4 !< stage below a convertible cell bottom
  integer(I4B), parameter :: CK_MULT = 8 !< negative conductance multiplier
  integer(I4B), parameter :: CK_COND = 16 !< negative conductance
  !
  type, extends(BndExtType) :: RivType
    real(DP), dimension(:), pointer, contiguous :: stage => null() !< RIV head
    real(DP), dimension(:), pointer, contiguous :: cond => null() !< RIV bed hydraulic conductance
    real(DP), dimension(:), pointer, contiguous :: rbot => null() !< RIV bed bottom elevation

  contains

    procedure :: allocate_arrays => riv_allocate_arrays
    procedure :: source_options => riv_options
    procedure :: log_riv_options
    procedure :: bnd_rp => riv_rp
    procedure :: bnd_ck => riv_ck
    procedure :: bnd_cf => riv_cf
    procedure :: bnd_fc => riv_fc
    procedure :: bnd_fc_args => riv_fc_args
    procedure :: bnd_cf_args => riv_cf_args
    procedure :: bnd_da => riv_da
    procedure :: define_listlabel
    procedure :: bound_value => riv_bound_value
    procedure :: cond_mult
    ! -- methods for observations
    procedure, public :: bnd_obs_supported => riv_obs_supported
    procedure, public :: bnd_df_obs => riv_df_obs
    procedure, public :: riv_store_user_cond
  end type RivType

contains

  !> @brief Create a New Riv Package and point packobj to the new package
  !<
  subroutine riv_create(packobj, id, ibcnum, inunit, iout, namemodel, pakname, &
                        mempath)
    ! -- dummy
    class(BndType), pointer :: packobj
    integer(I4B), intent(in) :: id
    integer(I4B), intent(in) :: ibcnum
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    character(len=*), intent(in) :: namemodel
    character(len=*), intent(in) :: pakname
    character(len=*), intent(in) :: mempath
    ! -- local
    type(RivType), pointer :: rivobj
    !
    ! -- allocate the object and assign values to object variables
    allocate (rivobj)
    packobj => rivobj
    !
    ! -- create name and memory path
    call packobj%set_names(ibcnum, namemodel, pakname, ftype, mempath)
    packobj%text = text
    !
    ! -- allocate scalars
    call rivobj%allocate_scalars()
    !
    ! -- initialize package
    call packobj%pack_initialize()
    !
    packobj%inunit = inunit
    packobj%iout = iout
    packobj%id = id
    packobj%ibcnum = ibcnum
    packobj%ncolbnd = 3
    packobj%ictMemPath = create_mem_path(namemodel, 'NPF')
  end subroutine riv_create

  !> @brief Deallocate memory
  !<
  subroutine riv_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(RivType) :: this
    !
    ! -- Deallocate parent package
    call this%BndExtType%bnd_da()
    !
    ! -- arrays
    call mem_deallocate(this%stage, 'STAGE', this%memoryPath)
    call mem_deallocate(this%cond, 'COND', this%memoryPath)
    call mem_deallocate(this%rbot, 'RBOT', this%memoryPath)
  end subroutine riv_da

  !> @brief Set options specific to RivType
  !<
  subroutine riv_options(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use CharacterStringModule, only: CharacterStringType
    use GwfRivInputModule, only: GwfRivParamFoundType
    ! -- dummy
    class(RivType), intent(inout) :: this
    ! -- local
    type(GwfRivParamFoundType) :: found
    !
    ! -- source base class options
    call this%BndExtType%source_options()
    !
    ! -- source options from input context
    call mem_set_value(this%imover, 'MOVER', this%input_mempath, found%mover)
    !
    ! -- log riv specific options
    call this%log_riv_options(found)
  end subroutine riv_options

  !> @brief Log options specific to RivType
  !<
  subroutine log_riv_options(this, found)
    ! -- modules
    use GwfRivInputModule, only: GwfRivParamFoundType
    ! -- dummy variables
    class(RivType), intent(inout) :: this
    type(GwfRivParamFoundType), intent(in) :: found
    !
    ! -- log found options
    write (this%iout, '(/1x,a)') 'PROCESSING '//trim(adjustl(this%text)) &
      //' OPTIONS'
    !
    if (found%mover) then
      write (this%iout, '(4x,A)') 'MOVER OPTION ENABLED'
    end if
    !
    ! -- close logging block
    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%text))//' OPTIONS'
  end subroutine log_riv_options

  !> @brief Allocate package arrays
  !<
  subroutine riv_allocate_arrays(this, nodelist, auxvar)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr, mem_checkin
    ! -- dummy
    class(RivType) :: this
    integer(I4B), dimension(:), pointer, contiguous, optional :: nodelist
    real(DP), dimension(:, :), pointer, contiguous, optional :: auxvar
    !
    ! -- call base type allocate arrays
    call this%BndExtType%allocate_arrays(nodelist, auxvar)
    !
    ! -- set riv input context pointers
    call mem_setptr(this%stage, 'STAGE', this%input_mempath)
    call mem_setptr(this%cond, 'COND', this%input_mempath)
    call mem_setptr(this%rbot, 'RBOT', this%input_mempath)
    !
    ! --checkin riv input context pointers
    call mem_checkin(this%stage, 'STAGE', this%memoryPath, &
                     'STAGE', this%input_mempath)
    call mem_checkin(this%cond, 'COND', this%memoryPath, &
                     'COND', this%input_mempath)
    call mem_checkin(this%rbot, 'RBOT', this%memoryPath, &
                     'RBOT', this%input_mempath)
  end subroutine riv_allocate_arrays

  !> @brief Read and prepare
  !<
  subroutine riv_rp(this)
    ! -- modules
    use TdisModule, only: kper
    ! -- dummy
    class(RivType), intent(inout) :: this
    !
    if (this%iper /= kper) return
    !
    ! -- Rust reads the number of boundaries and their node list
    call this%rp_rs()
    !
    ! -- store user cond
    if (this%ivsc == 1) then
      call this%riv_store_user_cond()
    end if
  end subroutine riv_rp

  !> @brief Check river boundary condition data
  !<
  subroutine riv_ck(this)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error, count_errors, store_error_unit
    ! -- dummy
    class(RivType), intent(inout) :: this
    ! -- local
    character(len=LINELENGTH) :: errmsg
    integer(I4B), dimension(:), allocatable :: flags
    integer(I4B) :: i
    integer(I4B) :: node
    real(DP) :: bt
    real(DP) :: stage
    real(DP) :: rbot
    ! -- formats
    character(len=*), parameter :: fmtriverr = &
      "('RIV BOUNDARY (',i0,') RIVER BOTTOM (',f10.4,') IS LESS &
      &THAN CELL BOTTOM (',f10.4,')')"
    character(len=*), parameter :: fmtriverr2 = &
      "('RIV BOUNDARY (',i0,') RIVER STAGE (',f10.4,') IS LESS &
      &THAN RIVER BOTTOM (',f10.4,')')"
    character(len=*), parameter :: fmtriverr3 = &
      "('RIV BOUNDARY (',i0,') RIVER STAGE (',f10.4,') IS LESS &
      &THAN CELL BOTTOM (',f10.4,')')"
    character(len=*), parameter :: fmtcondmulterr = &
      "('RIV BOUNDARY (',i0,') CONDUCTANCE MULTIPLIER (',g10.3,') IS &
      &LESS THAN ZERO')"
    character(len=*), parameter :: fmtconderr = &
      "('RIV BOUNDARY (',i0,') CONDUCTANCE (',g10.3,') IS LESS THAN &
      &ZERO')"
    !
    ! -- check stress period data
    allocate (flags(max(this%nbound, 1)))
    call riv_rs_ck(trim(this%dis%memoryPath)//c_null_char, &
                   trim(this%ictMemPath)//c_null_char, &
                   trim(this%memoryPath)//c_null_char, &
                   trim(this%input_mempath)//c_null_char, flags)
    do i = 1, this%nbound
      if (flags(i) == 0) cycle
      node = this%nodelist(i)
      bt = this%dis%bot(node)
      stage = this%stage(i)
      rbot = this%rbot(i)
      if (iand(flags(i), CK_RBOT) /= 0) then
        write (errmsg, fmt=fmtriverr) i, rbot, bt
        call store_error(errmsg)
      end if
      if (iand(flags(i), CK_STAGE_RBOT) /= 0) then
        write (errmsg, fmt=fmtriverr2) i, stage, rbot
        call store_error(errmsg)
      end if
      if (iand(flags(i), CK_STAGE) /= 0) then
        write (errmsg, fmt=fmtriverr3) i, stage, bt
        call store_error(errmsg)
      end if
      if (iand(flags(i), CK_MULT) /= 0) then
        write (errmsg, fmt=fmtcondmulterr) &
          i, this%auxvar(this%iauxmultcol, i)
        call store_error(errmsg)
      end if
      if (iand(flags(i), CK_COND) /= 0) then
        write (errmsg, fmt=fmtconderr) i, this%cond(i)
        call store_error(errmsg)
      end if
    end do
    !
    ! -- write summary of river package error messages
    if (count_errors() > 0) then
      call store_error_unit(this%inunit)
    end if
  end subroutine riv_ck

  !> @brief Formulate the HCOF and RHS terms
  !!
  !! Skip in no rivs, otherwise calculate hcof and rhs
  !<
  subroutine riv_cf(this)
    ! -- dummy
    class(RivType) :: this
    ! -- local
    type(BndArgsType) :: args
    !
    ! -- Return if no rivs
    if (this%nbound .eq. 0) return
    !
    ! -- Calculate hcof and rhs for each riv entry
    args = this%rs_args()
    call gwf_riv_cf(args, this%cond, this%stage, this%rbot, this%hcof, &
                    this%rhs)
  end subroutine riv_cf

  !> @brief Copy rhs and hcof into solution rhs and amat
  !<
  subroutine riv_fc(this, rhs, ia, idxglo, matrix_sln)
    ! -- dummy
    class(RivType) :: this
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: ia
    integer(I4B), dimension(:), intent(in) :: idxglo
    class(MatrixBaseType), pointer :: matrix_sln
    ! -- local
    integer(I4B) :: i, n, ipos
    real(DP) :: qriv
    !
    ! -- pakmvrobj fc
    if (this%imover == 1) then
      call this%pakmvrobj%fc()
    end if
    !
    ! -- Copy package rhs and hcof into solution rhs and amat
    if (this%imover == 0) then
      call this%bnd_fc_rs(rhs, ia, idxglo, matrix_sln, 0)
      return
    end if
    do i = 1, this%nbound
      n = this%nodelist(i)
      rhs(n) = rhs(n) + this%rhs(i)
      ipos = ia(n)
      call matrix_sln%add_value_pos(idxglo(ipos), this%hcof(i))
      !
      ! -- If mover is active and this river cell is discharging,
      !    store available water (as positive value). Use the assembled
      !    coefficients so terms added to hcof and rhs after riv_cf, such
      !    as the BUY density terms, are included.
      if (this%imover == 1) then
        qriv = this%rhs(i) - this%hcof(i) * this%xnew(n)
        if (qriv > DZERO) then
          call this%pakmvrobj%accumulate_qformvr(i, qriv)
        end if
      end if
    end do
  end subroutine riv_fc

  !> @brief Arguments of the fc stage for Rust: the terms are copied into the solution when the mover is off
  !<
  function riv_fc_args(this) result(a)
    class(RivType) :: this
    type(BndFcArgsType) :: a
    !
    if (this%imover == 0) then
      a = this%fc_args_rs(0)
    else
      a = this%fc_args_rs(-1)
    end if
  end function riv_fc_args

  !> @brief Arguments of the cf stage for Rust
  !!
  !! Rust reads the node list, boundary values, options, and terms from the
  !! memory store; only the package kind and the viscosity ratios are used.
  !<
  function riv_cf_args(this) result(a)
    class(RivType), target :: this
    type(BndCfArgsType) :: a
    !
    a = this%cf_args_rs(BND_CF_RIV)
  end function riv_cf_args

  !> @brief Define the list heading that is written to iout when PRINT_INPUT
  !! option is used.
  !<
  subroutine define_listlabel(this)
    ! -- modules
    class(RivType), intent(inout) :: this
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
    write (this%listlabel, '(a, a16)') trim(this%listlabel), 'STAGE'
    write (this%listlabel, '(a, a16)') trim(this%listlabel), 'CONDUCTANCE'
    write (this%listlabel, '(a, a16)') trim(this%listlabel), 'BOTTOM EL.'
    if (this%inamedbound == 1) then
      write (this%listlabel, '(a, a16)') trim(this%listlabel), 'BOUNDARY NAME'
    end if
  end subroutine define_listlabel

  ! -- Procedures related to observations

  !> @brief Return true because RIV package supports observations
  !!
  !! Return true because RIV package supports observations.
  !>
  logical function riv_obs_supported(this)
    implicit none
    ! -- dummy
    class(RivType) :: this
    !
    riv_obs_supported = .true.
  end function riv_obs_supported

  !> @brief Store observation type supported by RIV package
  !!
  !! Overrides BndType%bnd_df_obs
  !<
  subroutine riv_df_obs(this)
    implicit none
    ! -- dummy
    class(RivType) :: this
    ! -- local
    integer(I4B) :: indx
    !
    call this%obs%StoreObsType('riv', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => DefaultObsIdProcessor
    !
    ! -- Store obs type and assign procedure pointer
    !    for to-mvr observation type.
    call this%obs%StoreObsType('to-mvr', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => DefaultObsIdProcessor
  end subroutine riv_df_obs

  !> @brief Store user-specified conductance value
  !<
  subroutine riv_store_user_cond(this)
    ! -- dummy
    class(RivType), intent(inout) :: this
    ! -- local
    integer(I4B) :: n
    !
    ! -- store backup copy of conductance values
    do n = 1, this%nbound
      this%condinput(n) = this%cond(n)
    end do
  end subroutine riv_store_user_cond

  !> @brief Apply multiplier to conductance if auxmultcol option is in use
  !<
  function cond_mult(this, row) result(cond)
    ! -- modules
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(RivType), intent(inout) :: this
    integer(I4B), intent(in) :: row
    ! -- result
    real(DP) :: cond
    !
    if (this%iauxmultcol > 0) then
      cond = this%cond(row) * this%auxvar(this%iauxmultcol, row)
    else
      cond = this%cond(row)
    end if
    !
    ! -- apply the viscosity ratio
    if (this%ivsc == 1) cond = cond * this%viscratio(row)
  end function cond_mult

  !> @brief Return requested boundary value
  !<
  function riv_bound_value(this, col, row) result(bndval)
    ! -- modules
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(RivType), intent(inout) :: this
    integer(I4B), intent(in) :: col
    integer(I4B), intent(in) :: row
    ! -- result
    real(DP) :: bndval
    !
    select case (col)
    case (1)
      bndval = this%stage(row)
    case (2)
      ! input conductance with the AUXMULTCOL multiplier
      bndval = this%cond(row)
      if (this%iauxmultcol > 0) then
        bndval = bndval * this%auxvar(this%iauxmultcol, row)
      end if
    case (3)
      bndval = this%rbot(row)
    case default
      errmsg = 'Programming error. RIV bound value requested column '&
               &'outside range of ncolbnd (3).'
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
    end select
  end function riv_bound_value

end module rivmodule
