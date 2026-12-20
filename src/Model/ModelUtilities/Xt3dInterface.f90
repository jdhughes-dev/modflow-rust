module Xt3dModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DHALF, DONE, LENMEMPATH
  use BaseDisModule, only: DisBaseType, GridArgsType
  use MemoryHelperModule, only: create_mem_path
  use MatrixBaseModule
  implicit none

  public Xt3dType
  public :: xt3d_cr
  public :: Xt3dStageArgsType

  type Xt3dType

    character(len=LENMEMPATH) :: memoryPath !< location in memory manager for storing package variables
    integer(I4B), pointer :: inunit => null() !< unit number from where xt3d was read
    integer(I4B), pointer :: iout => null() !< unit number for output
    integer(I4B), pointer :: inewton => null() !< Newton flag
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to model ibound
    integer(I4B), dimension(:), pointer, contiguous :: iax => null() !< ia array for extended neighbors used by xt3d
    integer(I4B), dimension(:), pointer, contiguous :: jax => null() !< ja array for extended neighbors used by xt3d
    integer(I4B), dimension(:), pointer, contiguous :: idxglox => null() !< mapping array for extended neighbors used by xt3d
    integer(I4B), dimension(:), pointer, contiguous :: ia_xt3d => null() !< ia array for local extended xt3d connections (no diagonal)
    integer(I4B), dimension(:), pointer, contiguous :: ja_xt3d => null() !< ja array for local extended xt3d connections (no diagonal)
    integer(I4B), pointer :: numextnbrs => null() !< dimension of jax array
    integer(I4B), pointer :: ixt3d => null() !< xt3d flag (0 is off, 1 is lhs, 2 is rhs)
    logical, pointer :: nozee => null() !< nozee flag
    real(DP), pointer :: vcthresh => null() !< attenuation function threshold
    real(DP), dimension(:, :), pointer, contiguous :: rmatck => null() !< rotation matrix for the conductivity tensor
    real(DP), dimension(:), pointer, contiguous :: qsat => null() !< saturated flow saved for Newton
    integer(I4B), pointer :: nbrmax => null() !< maximum number of neighbors for any cell
    real(DP), dimension(:), pointer, contiguous :: amatpc => null() !< saved contributions to amat from permanently confined connections, direct neighbors
    real(DP), dimension(:), pointer, contiguous :: amatpcx => null() !< saved contributions to amat from permanently confined connections, extended neighbors
    integer(I4B), dimension(:), pointer, contiguous :: iallpc => null() !< indicates for each node whether all connections processed by xt3d are permanently confined (0 no, 1 yes)
    logical, pointer :: lamatsaved => null() !< indicates whether amat has been saved for permanently confined connections
    class(DisBaseType), pointer :: dis => null() !< discretization object
    ! pointers to npf variables
    real(DP), dimension(:), pointer, contiguous :: k11 => null() !< horizontal hydraulic conductivity
    real(DP), dimension(:), pointer, contiguous :: k22 => null() !< minor axis of horizontal hydraulic conductivity ellipse
    real(DP), dimension(:), pointer, contiguous :: k33 => null() !< vertical hydraulic conductivity
    integer(I4B), pointer :: ik22 => null() !< flag indicates K22 was read
    integer(I4B), pointer :: ik33 => null() !< flag indicates K33 was read
    real(DP), dimension(:), pointer, contiguous :: sat => null() !< saturation (0. to 1.) for each cell
    integer(I4B), dimension(:), pointer, contiguous :: icelltype => null() !< cell type (confined or unconfined)
    integer(I4B), pointer :: iangle1 => null() !< flag to indicate angle1 was read
    integer(I4B), pointer :: iangle2 => null() !< flag to indicate angle2 was read
    integer(I4B), pointer :: iangle3 => null() !< flag to indicate angle3 was read
    real(DP), dimension(:), pointer, contiguous :: angle1 => null() !< k ellipse rotation in xy plane around z axis (yaw)
    real(DP), dimension(:), pointer, contiguous :: angle2 => null() !< k ellipse rotation up from xy plane around y axis (pitch)
    real(DP), dimension(:), pointer, contiguous :: angle3 => null() !< k tensor rotation around x axis (roll)
    logical, pointer :: ldispersion => null() !< flag to indicate dispersion
    real(DP), dimension(:, :), pointer, contiguous :: vc => null() !< unit vector to the neighbor at each position
    real(DP), dimension(:), pointer, contiguous :: dltot => null() !< distance to the neighbor at each position
    real(DP), dimension(:, :), pointer, contiguous :: vn => null() !< unit normal of the face at each position
    integer(I4B), dimension(:), pointer, contiguous :: ibuf => null() !< positions of matrix additions from Rust
    real(DP), dimension(:), pointer, contiguous :: vbuf => null() !< values of matrix additions from Rust

  contains

    procedure :: xt3d_df
    procedure :: xt3d_ac
    procedure :: xt3d_mc
    procedure :: xt3d_ar
    procedure :: xt3d_fc
    procedure :: xt3d_fcpc
    procedure :: xt3d_fhfb
    procedure :: xt3d_flowjahfb
    procedure :: xt3d_fn
    procedure :: xt3d_flowja
    procedure :: xt3d_da
    procedure :: xt3d_stage_args
    procedure, private :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: xt3d_iallpc
    procedure, private :: xt3d_vectors
    procedure, private :: rs_args
    procedure, private :: add_buffer

  end type Xt3dType

  !> @brief Arrays of an XT3D object, as the Rust kernels read them
  !<
  type, bind(C) :: Xt3dArgsType
    integer(c_int) :: nodes, nja, njas, numextnbrs, nbrmax, ixt3d, inewton, &
                      nozee, lamatsaved
    real(c_double) :: vcthresh
    type(c_ptr) :: ibound, icelltype, iallpc, k11, k22, k33, angle1, angle2, &
                   angle3, sat, top, bot, ia, ja, jas, isym, mask, vc, dltot, &
                   vn, ihc, cl1, cl2, hwva, iax, jax
  end type Xt3dArgsType

  !> @brief Arguments of the XT3D stages of a GWF model run from Rust
  !<
  type, bind(C) :: Xt3dStageArgsType
    type(Xt3dArgsType) :: args
    type(GridArgsType) :: grid
    integer(c_int) :: gridkind !< 1 DIS, 2 DISV, 3 DISU
    integer(c_int) :: njax !< number of extended neighbor positions
    type(c_ptr) :: idxglox, qsat, amatpc, amatpcx
  end type Xt3dStageArgsType

  interface
    function xt3d_rs_buffer_size(nbrmax) result(n) &
      bind(C, name='xt3d_rs_buffer_size')
      import :: c_int
      integer(c_int), value :: nbrmax
      integer(c_int) :: n
    end function xt3d_rs_buffer_size
    function xt3d_rs_fc(args, nstart, hnew, rhs, qsat, ipos, val, nbuf, &
                        count) result(nnext) bind(C, name='xt3d_rs_fc')
      import :: Xt3dArgsType, c_int, c_double
      type(Xt3dArgsType), intent(in) :: args
      integer(c_int), value :: nstart, nbuf
      real(c_double), dimension(*), intent(in) :: hnew
      real(c_double), dimension(*), intent(inout) :: rhs, qsat, val
      integer(c_int), dimension(*), intent(inout) :: ipos
      integer(c_int), intent(out) :: count
      integer(c_int) :: nnext
    end function xt3d_rs_fc
    function xt3d_rs_fn(args, nstart, hnew, rhs, qsat, ipos, val, nbuf, &
                        count) result(nnext) bind(C, name='xt3d_rs_fn')
      import :: Xt3dArgsType, c_int, c_double
      type(Xt3dArgsType), intent(in) :: args
      integer(c_int), value :: nstart, nbuf
      real(c_double), dimension(*), intent(in) :: hnew, qsat
      real(c_double), dimension(*), intent(inout) :: rhs, val
      integer(c_int), dimension(*), intent(inout) :: ipos
      integer(c_int), intent(out) :: count
      integer(c_int) :: nnext
    end function xt3d_rs_fn
    subroutine xt3d_rs_add_buffer(count, ibuf, vbuf, nja, idxglo, njax, &
                                  idxglox, namat, amat) &
      bind(C, name='xt3d_rs_add_buffer')
      import :: c_int, c_double
      integer(c_int), value :: count, nja, njax, namat
      integer(c_int), dimension(*), intent(in) :: ibuf, idxglo, idxglox
      real(c_double), dimension(*), intent(in) :: vbuf
      real(c_double), dimension(*), intent(inout) :: amat
    end subroutine xt3d_rs_add_buffer
    subroutine xt3d_rs_fcpc(args, lsat, amatpc, amatpcx) &
      bind(C, name='xt3d_rs_fcpc')
      import :: Xt3dArgsType, c_int, c_double
      type(Xt3dArgsType), intent(in) :: args
      integer(c_int), value :: lsat
      real(c_double), dimension(*), intent(inout) :: amatpc, amatpcx
    end subroutine xt3d_rs_fcpc
    subroutine xt3d_rs_fhfb(args, n, m, condhfb, hnew, rhs, qsat, ipos, val, &
                            nbuf, count) bind(C, name='xt3d_rs_fhfb')
      import :: Xt3dArgsType, c_int, c_double
      type(Xt3dArgsType), intent(in) :: args
      integer(c_int), value :: n, m, nbuf
      real(c_double), value :: condhfb
      real(c_double), dimension(*), intent(in) :: hnew
      real(c_double), dimension(*), intent(inout) :: rhs, qsat, val
      integer(c_int), dimension(*), intent(inout) :: ipos
      integer(c_int), intent(out) :: count
    end subroutine xt3d_rs_fhfb
    subroutine xt3d_rs_flowja(args, hnew, qsat, flowja) &
      bind(C, name='xt3d_rs_flowja')
      import :: Xt3dArgsType, c_double
      type(Xt3dArgsType), intent(in) :: args
      real(c_double), dimension(*), intent(in) :: hnew, qsat
      real(c_double), dimension(*), intent(inout) :: flowja
    end subroutine xt3d_rs_flowja
    subroutine xt3d_rs_flowjahfb(args, n, m, condhfb, hnew, qsat, flowja) &
      bind(C, name='xt3d_rs_flowjahfb')
      import :: Xt3dArgsType, c_int, c_double
      type(Xt3dArgsType), intent(in) :: args
      integer(c_int), value :: n, m
      real(c_double), value :: condhfb
      real(c_double), dimension(*), intent(in) :: hnew, qsat
      real(c_double), dimension(*), intent(inout) :: flowja
    end subroutine xt3d_rs_flowjahfb
    function xt3d_rs_iallpc(args, iallpc) result(lany) &
      bind(C, name='xt3d_rs_iallpc')
      import :: Xt3dArgsType, c_int
      type(Xt3dArgsType), intent(in) :: args
      integer(c_int), dimension(*), intent(inout) :: iallpc
      integer(c_int) :: lany
    end function xt3d_rs_iallpc
  end interface

contains

  !> @brief Create a new xt3d object
  !<
  subroutine xt3d_cr(xt3dobj, name_model, inunit, iout, ldispopt)
    ! -- dummy
    type(Xt3dType), pointer :: xt3dobj
    character(len=*), intent(in) :: name_model
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    logical, optional, intent(in) :: ldispopt
    !
    ! -- Create the object
    allocate (xt3dobj)
    !
    ! -- Assign the memory path
    xt3dobj%memoryPath = create_mem_path(name_model, 'XT3D')
    !
    ! -- Allocate scalars
    call xt3dobj%allocate_scalars()
    !
    ! -- Set variables
    xt3dobj%inunit = inunit
    xt3dobj%iout = iout
    if (present(ldispopt)) xt3dobj%ldispersion = ldispopt
  end subroutine xt3d_cr

  !> @brief Define the xt3d object
  !<
  subroutine xt3d_df(this, dis)
    ! -- dummy
    class(Xt3dType) :: this
    class(DisBaseType), pointer, intent(inout) :: dis
    !
    this%dis => dis
  end subroutine xt3d_df

  !> @brief Add connections for extended neighbors to the sparse matrix
  !<
  subroutine xt3d_ac(this, moffset, sparse)
    ! -- modules
    use SparseModule, only: sparsematrix
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B), intent(in) :: moffset
    type(sparsematrix), intent(inout) :: sparse
    ! -- local
    type(sparsematrix) :: sparse_xt3d
    integer(I4B) :: i, j, k, jj, kk, iglo, kglo, iadded
    integer(I4B) :: nnz
    integer(I4B) :: ierror
    !
    ! -- If not rhs, add connections
    if (this%ixt3d == 1) then
      ! -- Assume nnz is 19, which is an approximate value
      !    based on a 3d structured grid
      nnz = 19
      call sparse_xt3d%init(this%dis%nodes, this%dis%nodes, nnz)
      !
      ! -- Loop over nodes and store extended xt3d neighbors
      !    temporarily in sparse_xt3d; this will be converted to
      !    ia_xt3d and ja_xt3d next
      do i = 1, this%dis%nodes
        iglo = i + moffset
        ! -- loop over neighbors
        do jj = this%dis%con%ia(i) + 1, this%dis%con%ia(i + 1) - 1
          j = this%dis%con%ja(jj)
          ! -- loop over neighbors of neighbors
          do kk = this%dis%con%ia(j) + 1, this%dis%con%ia(j + 1) - 1
            k = this%dis%con%ja(kk)
            kglo = k + moffset
            call sparse_xt3d%addconnection(i, k, 1)
          end do
        end do
      end do
      !
      ! -- calculate ia_xt3d and ja_xt3d from sparse_xt3d and
      !    then destroy sparse
      call mem_allocate(this%ia_xt3d, this%dis%nodes + 1, 'IA_XT3D', &
                        trim(this%memoryPath))
      call mem_allocate(this%ja_xt3d, sparse_xt3d%nnz, 'JA_XT3D', &
                        trim(this%memoryPath))
      call sparse_xt3d%filliaja(this%ia_xt3d, this%ja_xt3d, ierror)
      call sparse_xt3d%destroy()
      !
      ! -- add extended neighbors to sparse and count number of
      !    extended neighbors
      do i = 1, this%dis%nodes
        iglo = i + moffset
        do kk = this%ia_xt3d(i), this%ia_xt3d(i + 1) - 1
          k = this%ja_xt3d(kk)
          kglo = k + moffset
          call sparse%addconnection(iglo, kglo, 1, iadded)
          this%numextnbrs = this%numextnbrs + 1
        end do
      end do
    else
      ! -- Arrays not needed; set to size zero
      call mem_allocate(this%ia_xt3d, 0, 'IA_XT3D', trim(this%memoryPath))
      call mem_allocate(this%ja_xt3d, 0, 'JA_XT3D', trim(this%memoryPath))
    end if
  end subroutine xt3d_ac

  !> @brief Map connections and construct iax, jax, and idxglox
  !<
  subroutine xt3d_mc(this, moffset, matrix_sln)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B), intent(in) :: moffset
    class(MatrixBaseType), pointer :: matrix_sln
    ! -- local
    integer(I4B) :: i, j, iglo, jglo, niax, njax, ipos
    integer(I4B) :: ipos_sln, icol_first, icol_last
    integer(I4B) :: jj_xt3d
    integer(I4B) :: igfirstnod, iglastnod
    logical :: isextnbr
    !
    ! -- If not rhs, map connections for extended neighbors and construct iax,
    ! -- jax, and idxglox
    if (this%ixt3d == 1) then
      !
      ! -- calculate the first node for the model and the last node in global
      !    numbers
      igfirstnod = moffset + 1
      iglastnod = moffset + this%dis%nodes
      !
      ! -- allocate iax, jax, and idxglox
      niax = this%dis%nodes + 1
      njax = this%numextnbrs ! + 1
      call mem_allocate(this%iax, niax, 'IAX', trim(this%memoryPath))
      call mem_allocate(this%jax, njax, 'JAX', trim(this%memoryPath))
      call mem_allocate(this%idxglox, njax, 'IDXGLOX', trim(this%memoryPath))
      !
      ! -- load first iax entry
      ipos = 1
      this%iax(1) = ipos
      !
      ! -- loop over nodes
      do i = 1, this%dis%nodes
        !
        ! -- calculate global node number
        iglo = i + moffset
        icol_first = matrix_sln%get_first_col_pos(iglo)
        icol_last = matrix_sln%get_last_col_pos(iglo)
        do ipos_sln = icol_first, icol_last
          !
          ! -- if jglo is in a different model, then it cannot be an extended
          !    neighbor, so skip over it
          jglo = matrix_sln%get_column(ipos_sln)
          if (jglo < igfirstnod .or. jglo > iglastnod) then
            cycle
          end if
          !
          ! -- Check to see if this local connection was added by
          !    xt3d.  If not, then this connection was added by
          !    something else, such as an interface model.
          j = jglo - moffset
          isextnbr = .false.
          do jj_xt3d = this%ia_xt3d(i), this%ia_xt3d(i + 1) - 1
            if (j == this%ja_xt3d(jj_xt3d)) then
              isextnbr = .true.
              exit
            end if
          end do
          !
          ! -- if an extended neighbor, add it to jax and idxglox
          if (isextnbr) then
            this%jax(ipos) = matrix_sln%get_column(ipos_sln) - moffset
            this%idxglox(ipos) = ipos_sln
            ipos = ipos + 1
          end if
        end do
        ! -- load next iax entry
        this%iax(i + 1) = ipos
      end do
      !
    else
      !
      call mem_allocate(this%iax, 0, 'IAX', trim(this%memoryPath))
      call mem_allocate(this%jax, 0, 'JAX', trim(this%memoryPath))
      call mem_allocate(this%idxglox, 0, 'IDXGLOX', trim(this%memoryPath))
      !
    end if
  end subroutine xt3d_mc

  !> @brief Allocate and Read
  !<
  subroutine xt3d_ar(this, ibound, k11, ik33, k33, sat, ik22, k22, iangle1, &
                     iangle2, iangle3, angle1, angle2, angle3, inewton, icelltype)
    ! -- modules
    use SimModule, only: store_error
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B), dimension(:), pointer, contiguous, intent(inout) :: ibound
    real(DP), dimension(:), intent(in), pointer, contiguous :: k11
    integer(I4B), intent(in), pointer :: ik33
    real(DP), dimension(:), intent(in), pointer, contiguous :: k33
    real(DP), dimension(:), intent(in), pointer, contiguous :: sat
    integer(I4B), intent(in), pointer :: ik22
    real(DP), dimension(:), intent(in), pointer, contiguous :: k22
    integer(I4B), intent(in), pointer :: iangle1
    integer(I4B), intent(in), pointer :: iangle2
    integer(I4B), intent(in), pointer :: iangle3
    real(DP), dimension(:), intent(in), pointer, contiguous :: angle1
    real(DP), dimension(:), intent(in), pointer, contiguous :: angle2
    real(DP), dimension(:), intent(in), pointer, contiguous :: angle3
    integer(I4B), intent(in), pointer, optional :: inewton
    integer(I4B), dimension(:), intent(in), pointer, &
      contiguous, optional :: icelltype
    ! -- local
    integer(I4B) :: n, nnbrs
    ! -- formats
    character(len=*), parameter :: fmtheader = &
                                   "(1x, /1x, 'XT3D is active.'//)"
    !
    ! -- Print a message identifying the xt3d module.
    if (this%iout > 0) then
      write (this%iout, fmtheader)
    end if
    !
    ! -- Store pointers to arguments that were passed in
    this%ibound => ibound
    this%k11 => k11
    this%ik33 => ik33
    this%k33 => k33
    this%sat => sat
    this%ik22 => ik22
    this%k22 => k22
    this%iangle1 => iangle1
    this%iangle2 => iangle2
    this%iangle3 => iangle3
    this%angle1 => angle1
    this%angle2 => angle2
    this%angle3 => angle3
    !
    if (present(inewton)) then
      ! -- inewton is not needed for transport so it's optional.
      this%inewton = inewton
    end if
    if (present(icelltype)) then
      ! -- icelltype is not needed for transport, so it's optional.
      !    It is only needed to determine if cell connections are permanently
      !    confined, which means that some matrix terms can be precalculated
      this%icelltype => icelltype
    end if
    !
    ! -- If angle1 and angle2 were not specified, then there is no z
    !    component in the xt3d formulation for horizontal connections.
    if (this%iangle2 == 0) this%nozee = .true.
    !
    ! -- Determine the maximum number of neighbors for any cell.
    this%nbrmax = 0
    do n = 1, this%dis%nodes
      nnbrs = this%dis%con%ia(n + 1) - this%dis%con%ia(n) - 1
      this%nbrmax = max(nnbrs, this%nbrmax)
    end do
    !
    ! -- Check to make sure dis package can calculate connection direction info
    if (this%dis%icondir == 0) then
      call store_error('Vertices not specified for discretization package, '// &
                       'but XT3D is active: '//trim(adjustl(this%memoryPath))// &
                       '. Vertices must be specified in discretization '// &
                       'package in order to use XT3D.', terminate=.TRUE.)
    end if
    !
    ! -- Check to make sure ANGLEDEGX is available for interface normals
    if (this%dis%con%ianglex == 0) then
      call store_error('ANGLDEGX is not specified in the DIS package, '// &
                       'but XT3D is active: '//trim(adjustl(this%memoryPath))// &
                       '. ANGLDEGX must be provided in discretization '// &
                       'package in order to use XT3D.', terminate=.TRUE.)
    end if
    !
    ! -- allocate arrays
    call this%allocate_arrays()
    call this%xt3d_vectors(.true.)
    !
    ! -- If not Newton and not rhs, precalculate amatpc and amatpcx for
    ! -- permanently confined connections
    if (this%lamatsaved .and. .not. this%ldispersion) &
      call this%xt3d_fcpc(this%dis%nodes, .true.)
  end subroutine xt3d_ar

  !> @brief Formulate
  !<
  subroutine xt3d_fc(this, kiter, matrix_sln, idxglo, rhs, hnew)
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B) :: kiter
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in), dimension(:) :: idxglo
    real(DP), intent(inout), dimension(:), contiguous :: rhs
    real(DP), intent(inout), dimension(:), contiguous :: hnew
    ! -- local
    type(Xt3dArgsType) :: args
    integer(I4B) :: nstart, count
    real(DP), dimension(:), pointer, contiguous :: amat
    !
    ! -- Add the saved terms of the permanently confined connections
    if (this%lamatsaved) then
      amat => matrix_sln%get_values()
      call matrix_rs_add_at(this%dis%con%nja, idxglo, this%amatpc, size(amat), &
                            amat)
      call matrix_rs_add_at(this%numextnbrs, this%idxglox, this%amatpcx, &
                            size(amat), amat)
    end if
    !
    call this%xt3d_vectors(.false.)
    call this%rs_args(args)
    nstart = 1
    do while (nstart <= this%dis%nodes)
      nstart = xt3d_rs_fc(args, nstart, hnew, rhs, this%qsat, this%ibuf, &
                          this%vbuf, size(this%ibuf), count)
      call this%add_buffer(matrix_sln, idxglo, count)
    end do
  end subroutine xt3d_fc

  !> @brief Formulate for permanently confined connections and save in amatpc
  !! and amatpcx
  !<
  subroutine xt3d_fcpc(this, nodes, lsat)
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B), intent(in) :: nodes
    logical, intent(in) :: lsat !< if true, then calculations made with saturated areas (should be false for solute dispersion; should be true for heat)
    ! -- local
    type(Xt3dArgsType) :: args
    integer(c_int) :: isat
    !
    isat = 0
    if (lsat) isat = 1
    call this%xt3d_vectors(.false.)
    call this%rs_args(args)
    call xt3d_rs_fcpc(args, isat, this%amatpc, this%amatpcx)
  end subroutine xt3d_fcpc

  !> @brief Formulate HFB correction
  !<
  subroutine xt3d_fhfb(this, kiter, nodes, nja, matrix_sln, idxglo, rhs, hnew, &
                       n, m, condhfb)
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B) :: kiter
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: nja
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B) :: n, m
    integer(I4B), intent(in), dimension(nja) :: idxglo
    real(DP), intent(inout), dimension(nodes) :: rhs
    real(DP), intent(inout), dimension(nodes) :: hnew
    real(DP) :: condhfb
    ! -- local
    type(Xt3dArgsType) :: args
    integer(I4B) :: count
    !
    call this%xt3d_vectors(.false., n, m)
    call this%rs_args(args)
    call xt3d_rs_fhfb(args, n, m, condhfb, hnew, rhs, this%qsat, this%ibuf, &
                      this%vbuf, size(this%ibuf), count)
    call this%add_buffer(matrix_sln, idxglo, count)
  end subroutine xt3d_fhfb

  !> @brief Fill Newton terms for xt3d
  !<
  subroutine xt3d_fn(this, kiter, nodes, nja, matrix_sln, idxglo, rhs, hnew)
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B) :: kiter
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: nja
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in), dimension(nja) :: idxglo
    real(DP), intent(inout), dimension(nodes) :: rhs
    real(DP), intent(inout), dimension(nodes) :: hnew
    ! -- local
    type(Xt3dArgsType) :: args
    integer(I4B) :: nstart, count
    !
    call this%rs_args(args)
    nstart = 1
    do while (nstart <= nodes)
      nstart = xt3d_rs_fn(args, nstart, hnew, rhs, this%qsat, this%ibuf, &
                          this%vbuf, size(this%ibuf), count)
      call this%add_buffer(matrix_sln, idxglo, count)
    end do
  end subroutine xt3d_fn

  !> @brief Budget
  !<
  subroutine xt3d_flowja(this, hnew, flowja)
    ! -- dummy
    class(Xt3dType) :: this
    real(DP), intent(inout), dimension(:), contiguous :: hnew
    real(DP), intent(inout), dimension(:), contiguous :: flowja
    ! -- local
    type(Xt3dArgsType) :: args
    !
    call this%xt3d_vectors(.false.)
    call this%rs_args(args)
    call xt3d_rs_flowja(args, hnew, this%qsat, flowja)
  end subroutine xt3d_flowja

  !> @brief hfb contribution to flowja when xt3d is used
  !<
  subroutine xt3d_flowjahfb(this, n, m, hnew, flowja, condhfb)
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B) :: n, m
    real(DP), intent(inout), dimension(:), contiguous :: hnew
    real(DP), intent(inout), dimension(:), contiguous :: flowja
    real(DP) :: condhfb
    ! -- local
    type(Xt3dArgsType) :: args
    !
    call this%xt3d_vectors(.false., n, m)
    call this%rs_args(args)
    call xt3d_rs_flowjahfb(args, n, m, condhfb, hnew, this%qsat, flowja)
  end subroutine xt3d_flowjahfb

  !> @brief Deallocate variables
  !<
  subroutine xt3d_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(Xt3dType) :: this
    !
    ! -- Deallocate arrays
    if (this%ixt3d /= 0) then
      call mem_deallocate(this%iax)
      call mem_deallocate(this%jax)
      call mem_deallocate(this%idxglox)
      call mem_deallocate(this%ia_xt3d)
      call mem_deallocate(this%ja_xt3d)
      call mem_deallocate(this%rmatck)
      call mem_deallocate(this%qsat)
      call mem_deallocate(this%amatpc)
      call mem_deallocate(this%amatpcx)
      call mem_deallocate(this%iallpc)
    end if
    if (associated(this%vc)) then
      deallocate (this%vc)
      deallocate (this%dltot)
      deallocate (this%vn)
      deallocate (this%ibuf)
      deallocate (this%vbuf)
    end if
    !
    ! -- Scalars
    call mem_deallocate(this%ixt3d)
    call mem_deallocate(this%inunit)
    call mem_deallocate(this%iout)
    call mem_deallocate(this%inewton)
    call mem_deallocate(this%numextnbrs)
    call mem_deallocate(this%nozee)
    call mem_deallocate(this%vcthresh)
    call mem_deallocate(this%lamatsaved)
    call mem_deallocate(this%nbrmax)
    call mem_deallocate(this%ldispersion)
  end subroutine xt3d_da

  !> @brief Allocate scalar pointer variables
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(Xt3dType) :: this
    !
    ! -- Allocate scalars
    call mem_allocate(this%ixt3d, 'IXT3D', this%memoryPath)
    call mem_allocate(this%nbrmax, 'NBRMAX', this%memoryPath)
    call mem_allocate(this%inunit, 'INUNIT', this%memoryPath)
    call mem_allocate(this%iout, 'IOUT', this%memoryPath)
    call mem_allocate(this%inewton, 'INEWTON', this%memoryPath)
    call mem_allocate(this%numextnbrs, 'NUMEXTNBRS', this%memoryPath)
    call mem_allocate(this%nozee, 'NOZEE', this%memoryPath)
    call mem_allocate(this%vcthresh, 'VCTHRESH', this%memoryPath)
    call mem_allocate(this%lamatsaved, 'LAMATSAVED', this%memoryPath)
    call mem_allocate(this%ldispersion, 'LDISPERSION', this%memoryPath)
    !
    ! -- Initialize value
    this%ixt3d = 0
    this%nbrmax = 0
    this%inunit = 0
    this%iout = 0
    this%inewton = 0
    this%numextnbrs = 0
    this%nozee = .false.
    this%vcthresh = 1.d-10
    this%lamatsaved = .false.
    this%ldispersion = .false.
  end subroutine allocate_scalars

  !> @brief Allocate xt3d arrays
  !<
  subroutine allocate_arrays(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(Xt3dType) :: this
    ! -- local
    integer(I4B) :: njax
    integer(I4B) :: n
    !
    ! -- Allocate Newton-dependent arrays
    if (this%inewton /= 0) then
      call mem_allocate(this%qsat, this%dis%nja, 'QSAT', this%memoryPath)
    else
      call mem_allocate(this%qsat, 0, 'QSAT', this%memoryPath)
    end if
    !
    ! -- If dispersion, set iallpc to 1 otherwise call xt3d_iallpc to go through
    !    each connection and mark cells that are permanenntly confined and can
    !    have their coefficients precalculated
    if (this%ldispersion) then
      !
      ! -- xt3d is being used for dispersion; all matrix terms are precalculated
      !    and used repeatedly until flows change
      this%lamatsaved = .true.
      call mem_allocate(this%iallpc, this%dis%nodes, 'IALLPC', this%memoryPath)
      do n = 1, this%dis%nodes
        this%iallpc(n) = 1
      end do
    else
      !
      ! -- xt3d is being used for flow so find where connections are
      !    permanently confined and precalculate matrix terms case where
      !    conductances do not depend on head
      call this%xt3d_iallpc()
    end if
    !
    ! -- Allocate space for precalculated matrix terms
    if (this%lamatsaved) then
      call mem_allocate(this%amatpc, this%dis%nja, 'AMATPC', this%memoryPath)
      njax = this%numextnbrs ! + 1
      call mem_allocate(this%amatpcx, njax, 'AMATPCX', this%memoryPath)
    else
      call mem_allocate(this%amatpc, 0, 'AMATPC', this%memoryPath)
      call mem_allocate(this%amatpcx, 0, 'AMATPCX', this%memoryPath)
    end if
    !
    ! -- Allocate work arrays
    call mem_allocate(this%rmatck, 3, 3, 'RMATCK', this%memoryPath)
    allocate (this%vc(3, this%dis%nja))
    allocate (this%dltot(this%dis%nja))
    allocate (this%vn(3, this%dis%nja))
    n = xt3d_rs_buffer_size(this%nbrmax)
    allocate (this%ibuf(n))
    allocate (this%vbuf(n))
    !
    ! -- Initialize arrays to zero
    this%rmatck = DZERO
    if (this%inewton /= 0) then
      this%qsat = DZERO
    else if (this%lamatsaved) then
      this%amatpc = DZERO
      this%amatpcx = DZERO
    end if
  end subroutine allocate_arrays

  !> @brief Allocate and populate iallpc array. Set lamatsaved.
  !<
  subroutine xt3d_iallpc(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_reallocate
    ! -- dummy
    class(Xt3dType) :: this
    ! -- local
    type(Xt3dArgsType) :: args
    !
    if (this%ixt3d == 2) then
      this%lamatsaved = .false.
      call mem_allocate(this%iallpc, 0, 'IALLPC', this%memoryPath)
    else
      call mem_allocate(this%iallpc, this%dis%nodes, 'IALLPC', this%memoryPath)
      call this%rs_args(args)
      this%lamatsaved = xt3d_rs_iallpc(args, this%iallpc) /= 0
    end if
    !
    if (.not. this%lamatsaved) then
      call mem_reallocate(this%iallpc, 0, 'IALLPC', this%memoryPath)
    end if
  end subroutine xt3d_iallpc

  !> @brief Fill the unit vectors to the neighbors and the face normals
  !!
  !! The vectors depend on the saturation unless nozee is set, so they are
  !! refilled before each use (only for cells n and m when given); the
  !! normals are filled once.
  !<
  subroutine xt3d_vectors(this, lfirst, n, m)
    ! -- dummy
    class(Xt3dType) :: this
    logical, intent(in) :: lfirst
    integer(I4B), intent(in), optional :: n, m
    ! -- local
    integer(I4B) :: i
    !
    if (this%nozee .and. .not. lfirst) return
    if (present(n)) then
      call cell_vectors(this, n, lfirst)
      call cell_vectors(this, m, lfirst)
    else
      do i = 1, this%dis%nodes
        call cell_vectors(this, i, lfirst)
      end do
    end if
  end subroutine xt3d_vectors

  !> @brief Fill the vectors (and with lnormal the normals) of the row of n
  !<
  subroutine cell_vectors(this, n, lnormal)
    ! -- dummy
    class(Xt3dType) :: this
    integer(I4B), intent(in) :: n
    logical, intent(in) :: lnormal
    ! -- local
    integer(I4B) :: ii, jj, ihc
    !
    do ii = this%dis%con%ia(n) + 1, this%dis%con%ia(n + 1) - 1
      jj = this%dis%con%ja(ii)
      ihc = this%dis%con%ihc(this%dis%con%jas(ii))
      if (lnormal) then
        call this%dis%connection_normal(n, jj, ihc, this%vn(1, ii), &
                                        this%vn(2, ii), this%vn(3, ii), ii)
      end if
      call this%dis%connection_vector(n, jj, this%nozee, this%sat(n), &
                                      this%sat(jj), ihc, this%vc(1, ii), &
                                      this%vc(2, ii), this%vc(3, ii), &
                                      this%dltot(ii))
    end do
  end subroutine cell_vectors

  !> @brief Arrays for the Rust kernels
  !<
  subroutine rs_args(this, args)
    ! -- dummy
    class(Xt3dType), target :: this
    type(Xt3dArgsType), intent(out) :: args
    !
    args%nodes = this%dis%nodes
    args%nja = this%dis%con%nja
    args%njas = this%dis%con%njas
    args%numextnbrs = this%numextnbrs
    args%nbrmax = this%nbrmax
    args%ixt3d = this%ixt3d
    args%inewton = this%inewton
    args%nozee = 0
    if (this%nozee) args%nozee = 1
    args%lamatsaved = 0
    if (this%lamatsaved) args%lamatsaved = 1
    args%vcthresh = this%vcthresh
    args%ibound = c_loc(this%ibound)
    args%icelltype = c_null_ptr
    if (associated(this%icelltype)) args%icelltype = c_loc(this%icelltype)
    args%iallpc = c_null_ptr
    if (associated(this%iallpc)) then
      if (size(this%iallpc) > 0) args%iallpc = c_loc(this%iallpc)
    end if
    args%k11 = c_loc(this%k11)
    args%k22 = c_loc(this%k22)
    args%k33 = c_loc(this%k33)
    args%angle1 = c_loc(this%angle1)
    args%angle2 = c_loc(this%angle2)
    args%angle3 = c_loc(this%angle3)
    args%sat = c_loc(this%sat)
    args%top = c_loc(this%dis%top)
    args%bot = c_loc(this%dis%bot)
    args%ia = c_loc(this%dis%con%ia)
    args%ja = c_loc(this%dis%con%ja)
    args%jas = c_loc(this%dis%con%jas)
    args%isym = c_loc(this%dis%con%isym)
    args%mask = c_loc(this%dis%con%mask)
    args%vc = c_null_ptr
    args%dltot = c_null_ptr
    args%vn = c_null_ptr
    if (associated(this%vc)) then
      args%vc = c_loc(this%vc)
      args%dltot = c_loc(this%dltot)
      args%vn = c_loc(this%vn)
    end if
    args%ihc = c_loc(this%dis%con%ihc)
    args%cl1 = c_loc(this%dis%con%cl1)
    args%cl2 = c_loc(this%dis%con%cl2)
    args%hwva = c_loc(this%dis%con%hwva)
    args%iax = c_null_ptr
    args%jax = c_null_ptr
    if (associated(this%iax)) then
      if (size(this%iax) > 0) then
        args%iax = c_loc(this%iax)
        args%jax = c_loc(this%jax)
      end if
    end if
  end subroutine rs_args

  !> @brief Arguments of the NPF stages with XT3D for Rust
  !!
  !! Rust refills the vectors to the neighbors from the grid and runs the
  !! fill-coefficients, Newton-Raphson, and flow stages (xt3d_fc, xt3d_fn,
  !! and xt3d_flowja).
  !<
  function xt3d_stage_args(this) result(a)
    ! -- dummy
    class(Xt3dType), target :: this
    ! -- return
    type(Xt3dStageArgsType) :: a
    !
    call this%rs_args(a%args)
    a%grid = this%dis%rs_args()
    a%gridkind = this%dis%get_dis_enum()
    a%njax = 0
    a%idxglox = c_null_ptr
    if (associated(this%idxglox)) then
      a%njax = size(this%idxglox)
      if (a%njax > 0) a%idxglox = c_loc(this%idxglox)
    end if
    a%qsat = c_null_ptr
    if (size(this%qsat) > 0) a%qsat = c_loc(this%qsat)
    a%amatpc = c_null_ptr
    a%amatpcx = c_null_ptr
    if (size(this%amatpc) > 0) a%amatpc = c_loc(this%amatpc)
    if (size(this%amatpcx) > 0) a%amatpcx = c_loc(this%amatpcx)
  end function xt3d_stage_args

  !> @brief Add the matrix terms the Rust kernel returned, in order
  !<
  subroutine add_buffer(this, matrix_sln, idxglo, count)
    ! -- dummy
    class(Xt3dType) :: this
    class(MatrixBaseType), pointer :: matrix_sln
    integer(I4B), intent(in), dimension(:) :: idxglo
    integer(I4B), intent(in) :: count
    ! -- local
    real(DP), dimension(:), pointer, contiguous :: amat
    !
    if (count < 1) return
    amat => matrix_sln%get_values()
    call xt3d_rs_add_buffer(count, this%ibuf, this%vbuf, size(idxglo), idxglo, &
                            size(this%idxglox), this%idxglox, size(amat), amat)
  end subroutine add_buffer

end module Xt3dModule
