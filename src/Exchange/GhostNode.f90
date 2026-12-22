module GhostNodeModule

  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_loc, &
                                                                        c_null_ptr
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LINELENGTH
  use NumericalModelModule, only: NumericalModelType
  use NumericalPackageModule, only: NumericalPackageType
  use BlockParserModule, only: BlockParserType
  use MatrixBaseModule

  implicit none

  private
  public :: GhostNodeType
  public :: gnc_cr
  public :: GncObjectArgsType
  public :: GncArgsType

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

  !> @brief What the GNC object of a GWF model holds for its stage run from
  !! Rust
  type, bind(C) :: GncObjectArgsType
    type(c_ptr) :: addpos, addval !< buffers of the matrix additions
  end type GncObjectArgsType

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
    procedure :: gnc_object_args
    procedure :: gnc_fn
    procedure :: gnc_cq
    procedure :: gnc_ot
    procedure :: gnc_da
    procedure :: deltaQgnc
    procedure :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: source_options
    procedure, private :: source_dimensions
    procedure, private :: source_data
    procedure :: gnc_args
    procedure, private :: gnc_add
  end type GhostNodeType

contains

  !> @brief Create new GNC exchange object
  !<
  subroutine gnc_cr(gncobj, name_parent, input_mempath, inunit, iout)
    ! -- dummy
    type(GhostNodeType), pointer, intent(inout) :: gncobj
    character(len=*), intent(in) :: name_parent
    character(len=*), intent(in) :: input_mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    !
    ! -- Allocate the gnc exchange object
    allocate (gncobj)
    !
    ! -- create name and memory path. name_parent will either be model name or the
    !    exchange name.
    call gncobj%set_names(1, name_parent, 'GNC', 'GNC', input_mempath)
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
    use SimModule, only: store_error, store_error_filename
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
    ! -- read gnc options
    call this%source_options()
    !
    ! -- read gnc dimensions
    call this%source_dimensions()
    !
    ! -- allocate arrays
    call this%allocate_arrays()
    !
    ! -- Allocate and read the gnc entries
    call this%source_data()
    !
    ! -- Trap for implicit gnc but models are in different solutions
    if (this%m1%idsoln /= this%m2%idsoln) then
      if (this%implicit) then
        write (errmsg, '(a)') 'GNC is implicit but models are in '// &
          'different solutions.'
        call store_error(errmsg)
        call store_error_filename(this%input_fname)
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
    use SimModule, only: store_error, store_error_filename, count_errors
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
      call store_error_filename(this%input_fname)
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

  !> @brief What the GNC object of a GWF model holds for its stage run from
  !! Rust
  !!
  !! Rust reads the rest of the stage arguments from the memory store.
  !<
  function gnc_object_args(this) result(a)
    class(GhostNodeType), target :: this
    type(GncObjectArgsType) :: a
    !
    a%addpos = c_loc(this%addpos)
    a%addval = c_loc(this%addval)
  end function gnc_object_args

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
    call mem_allocate(this%nexg, 'NEXG', this%memoryPath)
    call mem_allocate(this%numjs, 'NUMJS', this%memoryPath)
    !
    ! -- Initialize values
    this%smgnc = .true.
    this%implicit = .true.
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
    use MemoryManagerExtModule, only: memorystore_remove
    use MemoryHelperModule, only: split_mem_path
    use SimVariablesModule, only: idm_context
    use ConstantsModule, only: LENCOMPONENTNAME
    ! -- dummy
    class(GhostNodeType) :: this
    ! -- local
    character(len=LENCOMPONENTNAME) :: component, subcomponent
    !
    call mem_deallocate(this%smgnc)
    call mem_deallocate(this%implicit)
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
      !
      ! -- Deallocate input memory
      call split_mem_path(this%input_mempath, component, subcomponent)
      call memorystore_remove(component, subcomponent, idm_context)
    end if
    !
    ! -- deallocate NumericalPackageType
    call this%NumericalPackageType%da()
  end subroutine gnc_da

  !> @brief Source options for gnc package
  !<
  subroutine source_options(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use GwfGncInputModule, only: GwfGncParamFoundType
    ! -- dummy
    class(GhostNodeType) :: this
    ! -- local
    type(GwfGncParamFoundType) :: found

    ! -- update defaults from input context
    call mem_set_value(this%iprpak, 'PRINT_INPUT', this%input_mempath, &
                       found%print_input)
    call mem_set_value(this%iprflow, 'PRINT_FLOWS', this%input_mempath, &
                       found%print_flows)
    ! -- EXPLICIT sets implicit to true when found; it is reset below
    call mem_set_value(this%implicit, 'EXPLICIT', this%input_mempath, &
                       found%explicit)

    ! -- update internal state
    if (found%explicit) this%implicit = .false.

    ! -- Set the iasym flag if the correction is implicit
    if (this%implicit) this%iasym = 1

    ! -- log options
    write (this%iout, '(1x,a)') 'PROCESSING GNC OPTIONS'
    if (found%print_input) &
      write (this%iout, '(4x,a)') &
      'THE LIST OF GHOST-NODE CORRECTIONS WILL BE PRINTED.'
    if (found%print_flows) &
      write (this%iout, '(4x,a)') &
      'DELTAQGNC VALUES WILL BE PRINTED TO THE LIST FILE.'
    if (found%explicit) &
      write (this%iout, '(4x,a)') 'GHOST NODE CORRECTION IS EXPLICIT.'
    write (this%iout, '(1x,a)') 'END OF GNC OPTIONS'
  end subroutine source_options

  !> @brief Source dimensions for gnc package
  !<
  subroutine source_dimensions(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use GwfGncInputModule, only: GwfGncParamFoundType
    ! -- dummy
    class(GhostNodeType) :: this
    ! -- local
    type(GwfGncParamFoundType) :: found

    ! -- update defaults from input context
    call mem_set_value(this%nexg, 'NUMGNC', this%input_mempath, &
                       found%numgnc)
    call mem_set_value(this%numjs, 'NUMALPHAJ', this%input_mempath, &
                       found%numalphaj)

    ! -- log dimensions
    write (this%iout, '(/1x,a)') 'PROCESSING GNC DIMENSIONS'
    write (this%iout, '(4x,a,i7)') 'NUMGNC = ', this%nexg
    write (this%iout, '(4x,a,i7)') 'NUMAPHAJ = ', this%numjs
    write (this%iout, '(1x,a)') 'END OF GNC DIMENSIONS'
  end subroutine source_dimensions

  !> @brief Source GNCDATA block
  !<
  subroutine source_data(this)
    ! -- modules
    use SimModule, only: store_error, count_errors, store_error_filename
    use MemoryManagerModule, only: mem_setptr
    use MemoryManagerExtModule, only: memorystore_release
    use SimVariablesModule, only: errmsg
    ! -- dummy variables
    class(GhostNodeType), intent(inout) :: this
    ! -- locals
    integer(I4B), pointer :: nbound
    integer(I4B), dimension(:, :), pointer, &
      contiguous :: cellidsm, cellidsn, cellidsj
    real(DP), dimension(:, :), pointer, contiguous :: alphasj
    integer(I4B), dimension(:), pointer :: cellidm, cellidn, cellidj
    integer(I4B), dimension(:), allocatable :: nodesuj
    integer(I4B) :: n, m, nodeun, nodeum, nodeuj, istart, ndim
    character(len=LINELENGTH) :: fmtgnc, nodestr

    ! Construct the fmtgnc format
    write (fmtgnc, '("(2i10,",i0,"i10,",i0, "(1pg15.6))")') this%numjs, &
      this%numjs

    write (this%iout, '(/1x,a)') 'PROCESSING GNC DATA'

    ! allocate temporary nodeu array
    allocate (nodesuj(this%numjs))

    ! set input context pointers
    call mem_setptr(cellidsn, 'CELLIDN', this%input_mempath)
    call mem_setptr(cellidsm, 'CELLIDM', this%input_mempath)
    call mem_setptr(cellidsj, 'CELLIDSJ', this%input_mempath)
    call mem_setptr(alphasj, 'ALPHASJ', this%input_mempath)
    call mem_setptr(nbound, 'NBOUND', this%input_mempath)

    ! check row count
    if (nbound < this%nexg) then
      write (errmsg, '(a,i0,a,i0,a)') &
        'GNCDATA block has ', nbound, ' rows, but NUMGNC is ', this%nexg, '.'
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
    end if

    ! update state
    do n = 1, this%nexg

      ! set cellid
      cellidn => cellidsn(:, n)
      cellidm => cellidsm(:, n)

      ! set user nodes
      nodeun = cellid_to_nodeu(this%m1, cellidn, .false.)
      nodeum = cellid_to_nodeu(this%m2, cellidm, .false.)

      ! set reduced nodes
      this%nodem1(n) = 0
      this%nodem2(n) = 0
      if (nodeun > 0) this%nodem1(n) = this%m1%dis%get_nodenumber(nodeun, 0)
      if (nodeum > 0) this%nodem2(n) = this%m2%dis%get_nodenumber(nodeum, 0)

      ! set nodesj and alphajs; an all zero cellid is no contributing cell
      cellidj => cellidsj(:, n)
      ndim = this%m1%dis%ndim
      do m = 1, this%numjs
        istart = (m - 1) * ndim + 1
        nodeuj = cellid_to_nodeu(this%m1, cellidj(istart:istart + ndim - 1), &
                                 .true.)
        if (nodeuj > 0) then
          nodesuj(m) = nodeuj
          this%nodesj(m, n) = this%m1%dis%get_nodenumber(nodeuj, 0)
        else
          nodesuj(m) = 0
          this%nodesj(m, n) = 0
        end if

        ! alphaj
        this%alphasj(m, n) = alphasj(m, n)
      end do

      if (this%iprpak /= 0) then
        write (this%iout, fmtgnc) nodeun, nodeum, &
          (nodesuj(m), m=1, this%numjs), &
          (this%alphasj(m, n), m=1, this%numjs)
      end if

      ! check n and m are in the active domain
      if (nodeun > 0 .and. this%nodem1(n) <= 0) then
        call this%m1%dis%nodeu_to_string(nodeun, nodestr)
        write (errmsg, *) &
          trim(adjustl(this%m1%name))// &
          ' Cell is outside active grid domain: '// &
          trim(adjustl(nodestr))
        call store_error(errmsg)
      end if
      if (nodeum > 0 .and. this%nodem2(n) <= 0) then
        call this%m2%dis%nodeu_to_string(nodeum, nodestr)
        write (errmsg, *) &
          trim(adjustl(this%m2%name))// &
          ' Cell is outside active grid domain: '// &
          trim(adjustl(nodestr))
        call store_error(errmsg)
      end if

      ! check contributing cells are not outside the active domain
      do m = 1, this%numjs
        if (this%nodesj(m, n) < 0) then
          call this%m1%dis%nodeu_to_string(nodesuj(m), nodestr)
          write (errmsg, *) &
            trim(adjustl(this%m1%name))// &
            ' Cell is outside active grid domain: '// &
            trim(adjustl(nodestr))
          call store_error(errmsg)
        end if
      end do
    end do

    write (this%iout, '(1x,a)') 'END OF GNC DATA'

    ! check errors
    if (count_errors() > 0) then
      call store_error('Errors encountered in GNC input file.')
      call store_error_filename(this%input_fname)
    end if

    call memorystore_release('CELLIDN', this%input_mempath)
    call memorystore_release('CELLIDM', this%input_mempath)
    call memorystore_release('CELLIDSJ', this%input_mempath)
    call memorystore_release('ALPHASJ', this%input_mempath)

    ! cleanup
    deallocate (nodesuj)
  end subroutine source_data

  !> @brief Convert a cellid to a user node number
  !!
  !! Store an error and return -1 if the cellid is outside of the grid. If
  !! allow_zero is true, an all zero cellid returns 0.
  !<
  function cellid_to_nodeu(model, cellid, allow_zero) result(nodeu)
    ! -- modules
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    use GeomUtilModule, only: get_node
    ! -- dummy variables
    class(NumericalModelType), intent(in) :: model
    integer(I4B), dimension(:), intent(in) :: cellid
    logical(LGP), intent(in) :: allow_zero
    integer(I4B) :: nodeu
    ! -- locals
    integer(I4B) :: ndim, idim
    character(len=LINELENGTH) :: cellstr

    ndim = model%dis%ndim

    ! no cell
    if (allow_zero .and. all(cellid(1:ndim) == 0)) then
      nodeu = 0
      return
    end if

    ! check each index against the grid shape
    do idim = 1, ndim
      if (cellid(idim) < 1 .or. cellid(idim) > model%dis%mshape(idim)) then
        write (cellstr, '(*(i0,:,","))') cellid(1:ndim)
        write (errmsg, '(a)') trim(adjustl(model%name))// &
          ' cellid ('//trim(cellstr)//') is outside of the grid.'
        call store_error(errmsg)
        nodeu = -1
        return
      end if
    end do

    ! set user node
    select case (ndim)
    case (1)
      nodeu = cellid(1)
    case (2)
      nodeu = get_node(cellid(1), 1, cellid(2), &
                       model%dis%mshape(1), 1, model%dis%mshape(2))
    case default
      nodeu = get_node(cellid(1), cellid(2), cellid(3), &
                       model%dis%mshape(1), model%dis%mshape(2), &
                       model%dis%mshape(3))
    end select
  end function cellid_to_nodeu

end module GhostNodeModule
