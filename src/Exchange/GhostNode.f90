module GhostNodeModule

  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_loc, &
                                                                        c_null_ptr
  use KindModule, only: DP, I4B
  use ConstantsModule, only: LINELENGTH
  use NumericalModelModule, only: NumericalModelType
  use NumericalPackageModule, only: NumericalPackageType
  use BlockParserModule, only: BlockParserType
  use MatrixBaseModule

  implicit none

  private
  public :: GhostNodeType
  public :: gnc_cr
  public :: GncStageArgsType

  !> @brief Ghost-node and model arrays passed to Rust
  type, bind(C) :: GncArgsType
    integer(c_int) :: nexg, numjs, implicit
    type(c_ptr) :: nodem1, nodem2, nodesj, alphasj, cond, idxglo, idxsymglo
    type(c_ptr) :: idiagn, idiagm, jposinrown, jposinrowm
    integer(c_int) :: nodes1
    type(c_ptr) :: ibound1, x1, top1, bot1, icelltype1, rhs1
    integer(c_int) :: nodes2
    type(c_ptr) :: ibound2, x2, top2, bot2, icelltype2, rhs2
    integer(c_int) :: nja, njas
    type(c_ptr) :: ia, ja, jas, isym, ihc
    type(c_ptr) :: addpos, addval
  end type GncArgsType

  !> @brief Arguments of the GNC stage of a GWF model run from Rust
  type, bind(C) :: GncStageArgsType
    type(GncArgsType) :: fc !< arguments of the standard terms
    type(GncArgsType) :: fn !< arguments of the Newton-Raphson terms
    integer(c_int) :: smgnc !< 1 for a GNC within one model
    integer(c_int) :: ncondsat
    type(c_ptr) :: condsat
    integer(c_int) :: ivarcv
  end type GncStageArgsType

  interface
    function ghost_node_rs_fc(a) result(nadd) bind(C, name='ghost_node_rs_fc')
      import :: c_int, GncArgsType
      type(GncArgsType), intent(in) :: a
      integer(c_int) :: nadd
    end function ghost_node_rs_fc
    function ghost_node_rs_fn(a, ncondsat, condsat, ihc, ivarcv) result(nadd) &
      bind(C, name='ghost_node_rs_fn')
      import :: c_int, c_double, c_ptr, GncArgsType
      type(GncArgsType), intent(in) :: a
      integer(c_int), value :: ncondsat
      real(c_double), dimension(*), intent(in) :: condsat
      type(c_ptr), value :: ihc
      integer(c_int), value :: ivarcv
      integer(c_int) :: nadd
    end function ghost_node_rs_fn
    function ghost_node_rs_delta_q(a, ignc) result(dq) &
      bind(C, name='ghost_node_rs_delta_q')
      import :: c_int, c_double, GncArgsType
      type(GncArgsType), intent(in) :: a
      integer(c_int), value :: ignc
      real(c_double) :: dq
    end function ghost_node_rs_delta_q
    subroutine ghost_node_rs_cq(a, flowja) bind(C, name='ghost_node_rs_cq')
      import :: c_double, GncArgsType
      type(GncArgsType), intent(in) :: a
      real(c_double), dimension(*), intent(inout) :: flowja
    end subroutine ghost_node_rs_cq
  end interface

  type, extends(NumericalPackageType) :: GhostNodeType
    logical, pointer :: smgnc => null() ! single model gnc
    logical, pointer :: implicit => null() ! lhs or rhs
    logical, pointer :: i2kn => null() ! not used
    integer(I4B), pointer :: nexg => null() ! number of gncs
    integer(I4B), pointer :: numjs => null() ! number of connecting nodes
    class(NumericalModelType), pointer :: m1 => null() ! pointer to model 1
    class(NumericalModelType), pointer :: m2 => null() ! pointer to model 2
    integer(I4B), dimension(:), pointer, contiguous :: nodem1 => null() ! array of nodes in model 1
    integer(I4B), dimension(:), pointer, contiguous :: nodem2 => null() ! array of nodes in model 2
    integer(I4B), dimension(:, :), pointer, contiguous :: nodesj => null() ! array of interpolation nodes
    real(DP), dimension(:), pointer, contiguous :: cond => null() ! array of conductance
    integer(I4B), dimension(:), pointer, contiguous :: idxglo => null() ! connection position in amat
    integer(I4B), dimension(:), pointer, contiguous :: idxsymglo => null() ! symmetric position in amat
    real(DP), dimension(:, :), pointer, contiguous :: alphasj => null() ! interpolation factors
    integer(I4B), dimension(:), pointer, contiguous :: idiagn => null() ! amat diagonal position of n
    integer(I4B), dimension(:), pointer, contiguous :: idiagm => null() ! amat diagonal position of m
    integer(I4B), dimension(:, :), pointer, contiguous :: jposinrown => null() ! amat j position in row n
    integer(I4B), dimension(:, :), pointer, contiguous :: jposinrowm => null() ! amat j position in row m
    integer(I4B), dimension(:), allocatable :: addpos ! matrix positions of the additions
    real(DP), dimension(:), allocatable :: addval ! values of the matrix additions

  contains

    procedure :: gnc_df
    procedure :: gnc_ac
    procedure :: gnc_mc
    procedure, private :: gnc_fmsav
    procedure :: gnc_fc
    procedure :: gnc_stage_args
    procedure :: gnc_fn
    procedure :: gnc_cq
    procedure :: gnc_ot
    procedure :: gnc_da
    procedure :: deltaQgnc
    procedure :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: read_options
    procedure, private :: read_dimensions
    procedure, private :: read_data
    procedure, private :: nodeu_to_noder
    procedure, private :: gnc_args
    procedure, private :: gnc_add
  end type GhostNodeType

contains

  !> @brief Create new GNC exchange object
  !<
  subroutine gnc_cr(gncobj, name_parent, inunit, iout)
    ! -- dummy
    type(GhostNodeType), pointer, intent(inout) :: gncobj
    character(len=*), intent(in) :: name_parent
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    !
    ! -- Allocate the gnc exchange object
    allocate (gncobj)
    !
    ! -- create name and memory path. name_parent will either be model name or the
    !    exchange name.
    call gncobj%set_names(1, name_parent, 'GNC', 'GNC')
    !
    ! -- allocate scalars
    call gncobj%allocate_scalars()
    !
    ! -- Set variables
    gncobj%inunit = inunit
    gncobj%iout = iout
  end subroutine gnc_cr

  !> @brief Initialize a gnc object
  !<
  subroutine gnc_df(this, m1, m2)
    ! -- modules
    use NumericalModelModule, only: NumericalModelType
    use SimModule, only: store_error, store_error_unit
    use SimVariablesModule, only: errmsg
    ! -- dummy
    class(GhostNodeType) :: this
    class(NumericalModelType), target :: m1
    class(NumericalModelType), target, optional :: m2
    !
    ! -- Point or set attributes
    this%m1 => m1
    this%m2 => m1
    !
    ! -- If m2 is present, then GNC spans two models
    if (present(m2)) then
      this%m2 => m2
      this%smgnc = .false.
    end if
    !
    ! -- Initialize block parser
    call this%parser%Initialize(this%inunit, this%iout)
    !
    ! -- read gnc options
    call this%read_options()
    !
    ! -- read gnc dimensions
    call this%read_dimensions()
    !
    ! -- allocate arrays
    call this%allocate_arrays()
    !
    ! -- Allocate and read the gnc entries
    call this%read_data()
    !
    ! -- Trap for implicit gnc but models are in different solutions
    if (this%m1%idsoln /= this%m2%idsoln) then
      if (this%implicit) then
        write (errmsg, '(a)') 'GNC is implicit but models are in '// &
          'different solutions.'
        call store_error(errmsg)
        call store_error_unit(this%inunit)
      end if
    end if
  end subroutine gnc_df

  !> @brief Single or Two-Model GNC Add Connections
  !!
  !! For implicit GNC, expand the sparse solution matrix
  !<
  subroutine gnc_ac(this, sparse)
    ! -- modules
    use SparseModule, only: sparsematrix
    ! -- dummy
    class(GhostNodeType) :: this
    type(sparsematrix), intent(inout) :: sparse
    ! -- local
    integer(I4B) :: ignc, jidx, noden, nodem, nodej
    !
    ! -- Expand the sparse matrix for ghost node connections.  No need to add
    !    connection between n and m as they must be connected some other way
    !    that will calculate the conductance.
    if (this%implicit) then
      do ignc = 1, this%nexg
        noden = this%nodem1(ignc) + this%m1%moffset
        nodem = this%nodem2(ignc) + this%m2%moffset
        jloop: do jidx = 1, this%numjs
          nodej = this%nodesj(jidx, ignc)
          if (nodej == 0) cycle
          nodej = nodej + this%m1%moffset
          call sparse%addconnection(nodem, nodej, 1)
          call sparse%addconnection(nodej, nodem, 1)
          call sparse%addconnection(noden, nodej, 1)
          call sparse%addconnection(nodej, noden, 1)
        end do jloop
      end do
    end if
  end subroutine gnc_ac

  !> @brief Single or Two-Model GNC Map Connections
  !!
  !! Fill the following mapping arrays:
  !!  this%idiagn, this%idiagm (diagonal positions in solution amat)
  !!  this%idxglo (nm connection in solution amat)
  !!  this%idxsymglo (mn connection in solution amat)
  !!  this%jposinrown (position of j in row n of solution amat)
  !!  this%jposinrowm (position of j in row m of solution amat)
  !<
  subroutine gnc_mc(this, matrix_sln)
    ! -- modules
    use SimModule, only: store_error, store_error_unit, count_errors
    use SimVariablesModule, only: errmsg
    ! -- dummy
    class(GhostNodeType) :: this
    class(MatrixBaseType), pointer :: matrix_sln
    ! -- local
    integer(I4B) :: noden, nodem, ipos, ignc, jidx, nodej
    ! -- formats
    character(len=*), parameter :: fmterr = &
      "('GHOST NODE ERROR.  Cell ', i0, ' in model ', a, &
        &' is not connected to cell ', i0, ' in model ', a)"
    !
    ! -- Find the location of Cnm in the global solution and store it in
    !    this%idxglo
    do ignc = 1, this%nexg
      noden = this%nodem1(ignc) + this%m1%moffset
      nodem = this%nodem2(ignc) + this%m2%moffset
      !
      ! -- store diagonal positions in idiagn and idiagm
      this%idiagn(ignc) = matrix_sln%get_position_diag(noden)
      this%idiagm(ignc) = matrix_sln%get_position_diag(nodem)
      !if(this%implicit) then
      !  this%idiagn(ignc) = iasln(noden)
      !  this%idiagm(ignc) = iasln(nodem)
      !endif
      !
      ! -- find location of m in row n of global solution, and v.v.
      this%idxglo(ignc) = matrix_sln%get_position(noden, nodem)
      this%idxsymglo(ignc) = matrix_sln%get_position(nodem, noden)
      !
      ! -- Check to make sure idxglo is set
      if (this%idxglo(ignc) == -1) then
        write (errmsg, fmterr) this%nodem1(ignc), trim(this%m1%name), &
          this%nodem2(ignc), trim(this%m2%name)
        call store_error(errmsg)
      end if
      !
    end do
    !
    ! -- Stop if errors
    if (count_errors() > 0) then
      call store_error_unit(this%inunit)
    end if
    !
    ! -- find locations of j in rows n and row m of global solution
    if (this%implicit) then
      do ignc = 1, this%nexg
        noden = this%nodem1(ignc) + this%m1%moffset
        nodem = this%nodem2(ignc) + this%m2%moffset
        !
        do jidx = 1, this%numjs
          nodej = this%nodesj(jidx, ignc)
          if (nodej > 0) nodej = nodej + this%m1%moffset
          !
          ! -- search for nodej in row n, unless it is 0
          if (nodej == 0) then
            ipos = 0
            this%jposinrown(jidx, ignc) = ipos
          else
            this%jposinrown(jidx, ignc) = matrix_sln%get_position(noden, nodej)
          end if
          !
          ! -- search for nodej in row m
          if (nodej == 0) then
            ipos = 0
            this%jposinrowm(jidx, ignc) = ipos
          else
            this%jposinrowm(jidx, ignc) = matrix_sln%get_position(nodem, nodej)
          end if
        end do
      end do
    end if
  end subroutine gnc_mc

  !> @brief Store the n-m Picard conductance in cond prior to the Newton terms
  !! terms being added
  !<
  subroutine gnc_fmsav(this, kiter, matrix)
    ! -- modules
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(GhostNodeType) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer :: matrix
    ! -- local
    integer(I4B) :: ignc, ipos
    real(DP) :: cond
    !
    ! -- An ipos value of zero indicates that noden is not connected to
    !    nodem, and therefore the conductance is zero.
    gncloop: do ignc = 1, this%nexg
      ipos = this%idxglo(ignc)
      if (ipos > 0) then
        cond = matrix%get_value_pos(ipos)
      else
        cond = DZERO
      end if
      this%cond(ignc) = cond
    end do gncloop
  end subroutine gnc_fmsav

  !> @brief Fill matrix terms
  !!
  !! Add the GNC terms to the solution matrix or model rhs depending on whether
  !! whether GNC is implicit or explicit
  !<
  subroutine gnc_fc(this, kiter, matrix)
    ! -- dummy
    class(GhostNodeType) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer :: matrix
    ! -- local
    type(GncArgsType) :: a
    ! -- If this is a single model gnc (not an exchange across models), then
    !    pull conductances out of the system matrix and store them in this%cond
    if (this%smgnc) call this%gnc_fmsav(kiter, matrix)
    ! -- Add gnc terms to rhs or to the matrix depending on whether gnc is implicit
    !    or explicit
    call this%gnc_args(a)
    call this%gnc_add(matrix, ghost_node_rs_fc(a))
  end subroutine gnc_fc

  !> @brief Arguments of the GNC stage of a GWF model for Rust
  !!
  !! The Newton-Raphson terms use the model's saturated conductances,
  !! vertical conductance option, and cell types.
  !<
  function gnc_stage_args(this, condsat, ivarcv, icelltype) result(a)
    class(GhostNodeType) :: this
    real(DP), dimension(:), intent(in), target :: condsat
    integer(I4B), intent(in) :: ivarcv
    integer(I4B), dimension(:), intent(in), target :: icelltype
    type(GncStageArgsType) :: a
    !
    a%smgnc = 0
    if (this%smgnc) a%smgnc = 1
    call this%gnc_args(a%fc)
    call this%gnc_args(a%fn)
    a%fn%icelltype1 = c_loc(icelltype)
    a%fn%icelltype2 = c_loc(icelltype)
    a%ncondsat = size(condsat)
    a%condsat = c_loc(condsat)
    a%ivarcv = ivarcv
  end function gnc_stage_args

  !> @brief Fill GNC Newton terms
  !!
  !! Required arguments:
  !!  kiter : outer iteration number
  !!  matrix_sln: the solution matrix
  !!  condsat is of size(njas) if single model, otherwise nexg
  !!
  !! Optional arguments:
  !!   ihc_opt : an optional vector of size(nexg), which contains a horizontal
  !!     connection code (0=vertical, 1=horizontal, 2=vertically staggered)
  !!   ivarcv_opt : variable vertical conductance flag (default is 0)
  !!   ictm1_opt : icelltype for model 1 integer vector (default is 1)
  !!   ictm2_opt : icelltype for model 2 integer vector (default is 1)
  !<
  subroutine gnc_fn(this, kiter, matrix_sln, condsat, ihc_opt, &
                    ivarcv_opt, ictm1_opt, ictm2_opt)
    ! -- dummy
    class(GhostNodeType) :: this
    integer(I4B) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    real(DP), dimension(:), intent(in) :: condsat
    integer(I4B), dimension(:), optional, contiguous, target :: ihc_opt
    integer(I4B), optional :: ivarcv_opt
    integer(I4B), dimension(:), optional, contiguous, target :: ictm1_opt
    integer(I4B), dimension(:), optional, contiguous, target :: ictm2_opt
    ! -- local
    type(GncArgsType) :: a
    type(c_ptr) :: ihc
    integer(I4B) :: ivarcv
    ! -- Set the ivarcv to indicate whether or not the vertical conductance
    !    is a function of water table
    ivarcv = 0
    if (present(ivarcv_opt)) ivarcv = ivarcv_opt
    call this%gnc_args(a)
    if (present(ictm1_opt)) a%icelltype1 = c_loc(ictm1_opt)
    if (present(ictm2_opt)) a%icelltype2 = c_loc(ictm2_opt)
    ! -- connection types come from the model for a single model gnc
    ihc = c_null_ptr
    if (.not. this%smgnc) ihc = c_loc(ihc_opt)
    call this%gnc_add(matrix_sln, &
                      ghost_node_rs_fn(a, size(condsat), condsat, ihc, ivarcv))
  end subroutine gnc_fn

  !> @brief Single Model GNC Output
  !!
  !! Output GNC deltaQgnc values
  !<
  subroutine gnc_ot(this, ibudfl)
    ! -- dummy
    class(GhostNodeType) :: this
    integer(I4B), intent(in) :: ibudfl
    ! -- local
    integer(I4B) :: ignc
    real(DP) :: deltaQgnc
    character(len=LINELENGTH) :: nodenstr, nodemstr
    ! -- format
    character(len=*), parameter :: fmtgnc = "(i10, 2a10, 2(1pg15.6))"
    !
    ! -- Process each gnc and output deltaQgnc
    if (ibudfl /= 0 .and. this%iprflow /= 0) then
      write (this%iout, '(//, a)') 'GHOST NODE CORRECTION RESULTS'
      write (this%iout, '(3a10, 2a15)') 'GNC NUM', 'NODEN', 'NODEM', &
        'DELTAQGNC', 'CONDNM'
      do ignc = 1, this%nexg
        deltaQgnc = this%deltaQgnc(ignc)
        call this%m1%dis%noder_to_string(this%nodem1(ignc), nodenstr)
        call this%m2%dis%noder_to_string(this%nodem2(ignc), nodemstr)
        write (this%iout, fmtgnc) ignc, trim(adjustl(nodenstr)), &
          trim(adjustl(nodemstr)), &
          deltaQgnc, this%cond(ignc)
      end do
    end if
  end subroutine gnc_ot

  !> @brief Add GNC to flowja
  !<
  subroutine gnc_cq(this, flowja)
    ! -- dummy
    class(GhostNodeType) :: this
    real(DP), dimension(:), intent(inout) :: flowja
    ! -- local
    type(GncArgsType) :: a
    !
    call this%gnc_args(a)
    call ghost_node_rs_cq(a, flowja)
  end subroutine gnc_cq

  !> @brief Single Model deltaQgnc (ghost node correction flux)
  !!
  !! Calculate the deltaQgnc value for any GNC in the GNC list
  !<
  function deltaQgnc(this, ignc)
    ! -- Return
    real(DP) :: deltaQgnc
    ! -- dummy
    class(GhostNodeType) :: this
    integer(I4B), intent(in) :: ignc
    ! -- local
    type(GncArgsType) :: a
    !
    call this%gnc_args(a)
    deltaQgnc = ghost_node_rs_delta_q(a, ignc)
  end function deltaQgnc

  !> @brief Set the ghost-node and model arrays passed to Rust
  !<
  subroutine gnc_args(this, a)
    ! -- dummy
    class(GhostNodeType), target :: this
    type(GncArgsType), intent(out) :: a
    !
    a%nexg = this%nexg
    a%numjs = this%numjs
    a%implicit = 0
    if (this%implicit) a%implicit = 1
    a%nodem1 = c_loc(this%nodem1)
    a%nodem2 = c_loc(this%nodem2)
    a%nodesj = c_loc(this%nodesj)
    a%alphasj = c_loc(this%alphasj)
    a%cond = c_loc(this%cond)
    a%idxglo = c_loc(this%idxglo)
    a%idxsymglo = c_loc(this%idxsymglo)
    a%idiagn = c_loc(this%idiagn)
    a%idiagm = c_loc(this%idiagm)
    a%jposinrown = c_null_ptr
    a%jposinrowm = c_null_ptr
    if (this%implicit) then
      a%jposinrown = c_loc(this%jposinrown)
      a%jposinrowm = c_loc(this%jposinrowm)
    end if
    a%nodes1 = this%m1%dis%nodes
    a%ibound1 = c_loc(this%m1%ibound)
    a%x1 = c_loc(this%m1%x)
    a%top1 = c_loc(this%m1%dis%top)
    a%bot1 = c_loc(this%m1%dis%bot)
    a%icelltype1 = c_null_ptr
    a%rhs1 = c_loc(this%m1%rhs)
    a%nodes2 = this%m2%dis%nodes
    a%ibound2 = c_loc(this%m2%ibound)
    a%x2 = c_loc(this%m2%x)
    a%top2 = c_loc(this%m2%dis%top)
    a%bot2 = c_loc(this%m2%dis%bot)
    a%icelltype2 = c_null_ptr
    ! -- one right-hand side for a single model gnc
    a%rhs2 = c_null_ptr
    if (.not. this%smgnc) a%rhs2 = c_loc(this%m2%rhs)
    a%nja = 0
    a%njas = 0
    a%ia = c_null_ptr
    a%ja = c_null_ptr
    a%jas = c_null_ptr
    a%isym = c_null_ptr
    a%ihc = c_null_ptr
    if (this%smgnc) then
      a%nja = this%m1%dis%con%nja
      a%njas = this%m1%dis%con%njas
      a%ia = c_loc(this%m1%dis%con%ia)
      a%ja = c_loc(this%m1%dis%con%ja)
      a%jas = c_loc(this%m1%dis%con%jas)
      a%isym = c_loc(this%m1%dis%con%isym)
      a%ihc = c_loc(this%m1%dis%con%ihc)
    end if
    a%addpos = c_loc(this%addpos)
    a%addval = c_loc(this%addval)
  end subroutine gnc_args

  !> @brief Add the matrix terms computed in Rust, in order
  !<
  subroutine gnc_add(this, matrix, nadd)
    ! -- dummy
    class(GhostNodeType) :: this
    class(MatrixBaseType), pointer :: matrix
    integer(I4B), intent(in) :: nadd
    ! -- local
    real(DP), dimension(:), pointer, contiguous :: amat
    !
    if (nadd < 1) return
    amat => matrix%get_values()
    call matrix_rs_add_at(nadd, this%addpos, this%addval, size(amat), amat)
  end subroutine gnc_add

  !> @brief Allocate gnc scalar variables
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(GhostNodeType) :: this
    !
    ! -- allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()
    !
    call mem_allocate(this%smgnc, 'SMGNC', this%memoryPath)
    call mem_allocate(this%implicit, 'IMPLICIT', this%memoryPath)
    call mem_allocate(this%i2kn, 'I2KN', this%memoryPath)
    call mem_allocate(this%nexg, 'NEXG', this%memoryPath)
    call mem_allocate(this%numjs, 'NUMJS', this%memoryPath)
    !
    ! -- Initialize values
    this%smgnc = .true.
    this%implicit = .true.
    this%i2kn = .false.
    this%nexg = 0
    this%numjs = 0
  end subroutine allocate_scalars

  !> @brief Allocate gnc scalar variables
  !<
  subroutine allocate_arrays(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(GhostNodeType) :: this
    !
    ! -- allocate memory for arrays
    call mem_allocate(this%nodem1, this%nexg, 'NODEM1', this%memoryPath)
    call mem_allocate(this%nodem2, this%nexg, 'NODEM2', this%memoryPath)
    call mem_allocate(this%nodesj, this%numjs, this%nexg, 'NODESJ', &
                      this%memoryPath)
    call mem_allocate(this%alphasj, this%numjs, this%nexg, 'ALPHASJ', &
                      this%memoryPath)
    call mem_allocate(this%cond, this%nexg, 'COND', this%memoryPath)
    call mem_allocate(this%idxglo, this%nexg, 'IDXGLO', this%memoryPath)
    call mem_allocate(this%idiagn, this%nexg, 'IDIAGN', this%memoryPath)
    call mem_allocate(this%idiagm, this%nexg, 'IDIAGM', this%memoryPath)
    call mem_allocate(this%idxsymglo, this%nexg, 'IDXSYMGLO', this%memoryPath)
    if (this%implicit) then
      call mem_allocate(this%jposinrown, this%numjs, this%nexg, 'JPOSINROWN', &
                        this%memoryPath)
      call mem_allocate(this%jposinrowm, this%numjs, this%nexg, 'JPOSINROWM', &
                        this%memoryPath)
    else
      call mem_allocate(this%jposinrown, 0, 0, 'JPOSINROWN', this%memoryPath)
      call mem_allocate(this%jposinrowm, 0, 0, 'JPOSINROWM', this%memoryPath)
    end if
    allocate (this%addpos(max(1, 4 * this%numjs * this%nexg)))
    allocate (this%addval(max(1, 4 * this%numjs * this%nexg)))
  end subroutine allocate_arrays

  !> @brief Deallocate memory
  !<
  subroutine gnc_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(GhostNodeType) :: this
    !
    call mem_deallocate(this%smgnc)
    call mem_deallocate(this%implicit)
    call mem_deallocate(this%i2kn)
    call mem_deallocate(this%nexg)
    call mem_deallocate(this%numjs)
    !
    ! -- Arrays
    if (this%inunit > 0) then
      call mem_deallocate(this%nodem1)
      call mem_deallocate(this%nodem2)
      call mem_deallocate(this%nodesj)
      call mem_deallocate(this%alphasj)
      call mem_deallocate(this%cond)
      call mem_deallocate(this%idxglo)
      call mem_deallocate(this%idiagn)
      call mem_deallocate(this%idiagm)
      call mem_deallocate(this%idxsymglo)
      call mem_deallocate(this%jposinrown)
      call mem_deallocate(this%jposinrowm)
      if (allocated(this%addpos)) deallocate (this%addpos)
      if (allocated(this%addval)) deallocate (this%addval)
    end if
    !
    ! -- deallocate NumericalPackageType
    call this%NumericalPackageType%da()
  end subroutine gnc_da

  !> @brief Read a gnc options block
  !!
  !! Read options from input file
  !<
  subroutine read_options(this)
    ! -- modules
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    ! -- dummy
    class(GhostNodeType) :: this
    ! -- local
    character(len=LINELENGTH) :: keyword
    integer(I4B) :: ierr
    logical :: isfound, endOfBlock
    !
    ! -- get options block
    call this%parser%GetBlock('OPTIONS', isfound, ierr, &
                              supportOpenClose=.true., blockRequired=.false.)
    !
    ! -- parse options block if detected
    if (isfound) then
      write (this%iout, '(1x,a)') 'PROCESSING GNC OPTIONS'
      do
        call this%parser%GetNextLine(endOfBlock)
        if (endOfBlock) exit
        call this%parser%GetStringCaps(keyword)
        select case (keyword)
        case ('PRINT_INPUT')
          this%iprpak = 1
          write (this%iout, '(4x,a)') &
            'THE LIST OF GHOST-NODE CORRECTIONS WILL BE PRINTED.'
        case ('PRINT_FLOWS')
          this%iprflow = 1
          write (this%iout, '(4x,a)') &
            'DELTAQGNC VALUES WILL BE PRINTED TO THE LIST FILE.'
        case ('I2KN')
          this%i2kn = .true.
          write (this%iout, '(4x,a)') &
            'SECOND ORDER CORRECTION WILL BE APPLIED.'
        case ('EXPLICIT')
          this%implicit = .false.
          write (this%iout, '(4x,a)') 'GHOST NODE CORRECTION IS EXPLICIT.'
        case default
          write (errmsg, '(a,a)') 'Unknown GNC option: ', &
            trim(keyword)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end select
      end do
      write (this%iout, '(1x,a)') 'END OF GNC OPTIONS'
    end if
    !
    ! -- Set the iasym flag if the correction is implicit
    if (this%implicit) this%iasym = 1
  end subroutine read_options

  !> @brief Single Model GNC Read Dimensions
  !!
  !! Read dimensions (size of gnc list) from input file
  !<
  subroutine read_dimensions(this)
    ! -- modules
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    ! -- dummy
    class(GhostNodeType) :: this
    ! -- local
    character(len=LINELENGTH) :: keyword
    integer(I4B) :: ierr
    logical :: isfound, endOfBlock
    !
    ! -- get options block
    call this%parser%GetBlock('DIMENSIONS', isfound, ierr, &
                              supportOpenClose=.true.)
    !
    ! -- parse options block if detected
    if (isfound) then
      write (this%iout, '(1x,a)') 'PROCESSING GNC DIMENSIONS'
      do
        call this%parser%GetNextLine(endOfBlock)
        if (endOfBlock) exit
        call this%parser%GetStringCaps(keyword)
        select case (keyword)
        case ('NUMGNC')
          this%nexg = this%parser%GetInteger()
          write (this%iout, '(4x,a,i7)') 'NUMGNC = ', this%nexg
        case ('NUMALPHAJ')
          this%numjs = this%parser%GetInteger()
          write (this%iout, '(4x,a,i7)') 'NUMAPHAJ = ', this%numjs
        case default
          write (errmsg, '(a,a)') 'Unknown GNC dimension: ', &
            trim(keyword)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end select
      end do
      write (this%iout, '(1x,a)') 'END OF GNC DIMENSIONS'
    else
      call store_error('Required DIMENSIONS block not found.', terminate=.TRUE.)
    end if
  end subroutine read_dimensions

  !> @brief Read a GNCDATA block
  !!
  !! Read list of GNCs from input file
  !<
  subroutine read_data(this)
    ! -- modules
    use SimModule, only: store_error, count_errors
    use SimVariablesModule, only: errmsg
    ! -- dummy
    class(GhostNodeType) :: this
    ! -- local
    character(len=LINELENGTH) :: line, nodestr, fmtgnc, cellid, &
                                 cellidm, cellidn
    integer(I4B) :: lloc, ierr, ival
    integer(I4B) :: ignc, jidx, nodeun, nodeum, nerr
    integer(I4B), dimension(:), allocatable :: nodesuj
    logical :: isfound, endOfBlock
    !
    ! -- Construct the fmtgnc format
    write (fmtgnc, '("(2i10,",i0,"i10,",i0, "(1pg15.6))")') this%numjs, &
      this%numjs
    !
    ! -- Allocate the temporary nodesuj, which stores the user-based nodej
    !    node numbers
    allocate (nodesuj(this%numjs))
    !
    ! -- get GNCDATA block
    call this%parser%GetBlock('GNCDATA', isfound, ierr, supportOpenClose=.true.)
    !
    ! -- process GNC data
    if (isfound) then
      write (this%iout, '(1x,a)') 'PROCESSING GNCDATA'
      endOfBlock = .false.
      do ignc = 1, this%nexg
        call this%parser%GetNextLine(endOfBlock)
        if (endOfBlock) then
          write (errmsg, '(a,i0,a,i0,a)') &
            'GNCDATA block has ', ignc - 1, &
            ' rows, but NUMGNC is ', this%nexg, '.'
          call store_error(errmsg)
          exit
        end if
        call this%parser%GetCurrentLine(line)
        lloc = 1
        !
        ! -- cellidn (read as cellid and convert to user node)
        call this%parser%GetCellid(this%m1%dis%ndim, cellidn)
        nodeun = this%m1%dis%nodeu_from_cellid(cellidn, this%parser%iuactive, &
                                               this%iout)
        !
        ! -- convert user node to reduced node number
        call this%nodeu_to_noder(nodeun, this%nodem1(ignc), this%m1)
        !
        ! -- cellidm (read as cellid and convert to user node)
        call this%parser%GetCellid(this%m2%dis%ndim, cellidm)
        nodeum = this%m2%dis%nodeu_from_cellid(cellidm, this%parser%iuactive, &
                                               this%iout)
        !
        ! -- convert user node to reduced node number
        call this%nodeu_to_noder(nodeum, this%nodem2(ignc), this%m2)
        !
        ! -- cellidsj (read as cellid)
        do jidx = 1, this%numjs
          ! read cellidj as cellid of model 1
          call this%parser%GetCellid(this%m1%dis%ndim, cellid)
          ival = this%m1%dis%nodeu_from_cellid(cellid, this%parser%iuactive, &
                                               this%iout, allow_zero=.true.)
          nodesuj(jidx) = ival
          if (ival > 0) then
            call this%nodeu_to_noder(ival, this%nodesj(jidx, ignc), this%m1)
          else
            this%nodesj(jidx, ignc) = 0
          end if
        end do
        !
        ! -- alphaj
        do jidx = 1, this%numjs
          this%alphasj(jidx, ignc) = this%parser%GetDouble()
        end do
        !
        ! -- Echo if requested
        if (this%iprpak /= 0) &
          write (this%iout, fmtgnc) nodeun, nodeum, &
          (nodesuj(jidx), jidx=1, this%numjs), &
          (this%alphasj(jidx, ignc), jidx=1, this%numjs)
        !
        ! -- Check to see if noden is outside of active domain
        if (this%nodem1(ignc) <= 0) then
          call this%m1%dis%nodeu_to_string(nodeun, nodestr)
          write (errmsg, *) &
            trim(adjustl(this%m1%name))// &
            ' Cell is outside active grid domain: '// &
            trim(adjustl(nodestr))
          call store_error(errmsg)
        end if
        !
        ! -- Check to see if nodem is outside of active domain
        if (this%nodem2(ignc) <= 0) then
          call this%m2%dis%nodeu_to_string(nodeum, nodestr)
          write (errmsg, *) &
            trim(adjustl(this%m2%name))// &
            ' Cell is outside active grid domain: '// &
            trim(adjustl(nodestr))
          call store_error(errmsg)
        end if
        !
        ! -- Check to see if any nodejs are outside of active domain
        do jidx = 1, this%numjs
          if (this%nodesj(jidx, ignc) < 0) then
            call this%m1%dis%nodeu_to_string(nodesuj(jidx), nodestr)
            write (errmsg, *) &
              trim(adjustl(this%m1%name))// &
              ' Cell is outside active grid domain: '// &
              trim(adjustl(nodestr))
            call store_error(errmsg)
          end if
        end do
        !
      end do
      !
      ! -- The block must end here, or rows past NUMGNC would be ignored
      if (.not. endOfBlock) then
        call this%parser%GetNextLine(endOfBlock)
        if (.not. endOfBlock) then
          write (errmsg, '(a,i0,a)') &
            'GNCDATA block has more rows than NUMGNC, which is ', this%nexg, '.'
          call store_error(errmsg)
        end if
      end if
      !
      ! -- Stop if errors
      nerr = count_errors()
      if (nerr > 0) then
        call store_error('Errors encountered in GNC input file.')
        call this%parser%StoreErrorUnit()
      end if
      !
      write (this%iout, '(1x,a)') 'END OF GNCDATA'
    else
      write (errmsg, '(a)') 'Required GNCDATA block not found.'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- deallocate nodesuj array
    deallocate (nodesuj)
  end subroutine read_data

  !> @brief Convert the user-based node number into a reduced number
  !<
  subroutine nodeu_to_noder(this, nodeu, noder, model)
    ! -- modules
    use NumericalModelModule, only: NumericalModelType
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    ! -- dummy
    class(GhostNodeType) :: this
    integer(I4B), intent(in) :: nodeu
    integer(I4B), intent(inout) :: noder
    class(NumericalModelType), intent(in) :: model
    !
    if (nodeu < 1 .or. nodeu > model%dis%nodesuser) then
      write (errmsg, *) &
        trim(adjustl(model%name))// &
        ' node number < 0 or > model nodes: ', nodeu
      call store_error(errmsg)
    else
      noder = model%dis%get_nodenumber(nodeu, 0)
    end if
  end subroutine nodeu_to_noder

end module GhostNodeModule
