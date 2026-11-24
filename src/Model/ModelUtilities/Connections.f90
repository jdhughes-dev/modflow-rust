module ConnectionsModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_loc
  use ArrayReadersModule, only: ReadArray
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LENMODELNAME, LENMEMPATH, DHALF, DONE
  use MessageModule, only: write_message
  use SimVariablesModule, only: errmsg
  use BlockParserModule, only: BlockParserType
  use GeomUtilModule, only: get_node

  implicit none
  private
  public :: ConnectionsType
  public :: iac_to_ia

  public :: fillisym
  public :: filljas

  interface
    function con_rs_dis(nodes, nlay, nrow, ncol, nodereduced, nja) &
      result(handle) bind(C, name='con_rs_dis')
      import :: c_int, c_ptr
      integer(c_int), value :: nodes, nlay, nrow, ncol
      type(c_ptr), value :: nodereduced
      integer(c_int), intent(out) :: nja
      type(c_ptr) :: handle
    end function con_rs_dis
    function con_rs_disv(nodes, nlay, ncpl, nvert, nodereduced, iavert, &
                         javert, vertices, cellxy, nja) result(handle) &
      bind(C, name='con_rs_disv')
      import :: c_int, c_double, c_ptr
      integer(c_int), value :: nodes, nlay, ncpl, nvert
      type(c_ptr), value :: nodereduced
      integer(c_int), dimension(*), intent(in) :: iavert, javert
      real(c_double), dimension(*), intent(in) :: vertices, cellxy
      integer(c_int), intent(out) :: nja
      type(c_ptr) :: handle
    end function con_rs_disv
    function con_rs_disu(nodes, nodesuser, nodereduced, iainp, jainp, nja) &
      result(handle) bind(C, name='con_rs_disu')
      import :: c_int, c_ptr
      integer(c_int), value :: nodes, nodesuser
      integer(c_int), dimension(*), intent(in) :: nodereduced, iainp, jainp
      integer(c_int), intent(out) :: nja
      type(c_ptr) :: handle
    end function con_rs_disu
    subroutine con_rs_fill(handle, sort, ia, ja) bind(C, name='con_rs_fill')
      import :: c_int, c_ptr
      type(c_ptr), value :: handle
      integer(c_int), value :: sort
      integer(c_int), dimension(*), intent(inout) :: ia, ja
    end subroutine con_rs_fill
    subroutine con_rs_dis_symmetric(nodes, njas, nlay, nrow, ncol, &
                                    nodereduced, delr, delc, top, bot, ihc, &
                                    cl1, cl2, hwva, anglex) &
      bind(C, name='con_rs_dis_symmetric')
      import :: c_int, c_double, c_ptr
      integer(c_int), value :: nodes, njas, nlay, nrow, ncol
      type(c_ptr), value :: nodereduced
      real(c_double), dimension(*), intent(in) :: delr, delc, top, bot
      integer(c_int), dimension(*), intent(inout) :: ihc
      real(c_double), dimension(*), intent(inout) :: cl1, cl2, hwva, anglex
    end subroutine con_rs_dis_symmetric
    subroutine con_rs_disv_symmetric(nodes, nja, njas, ncpl, nvert, &
                                     nodeuser, ia, ja, jas, top, bot, &
                                     iavert, javert, vertices, cellxy, ihc, &
                                     cl1, cl2, hwva, anglex) &
      bind(C, name='con_rs_disv_symmetric')
      import :: c_int, c_double, c_ptr
      integer(c_int), value :: nodes, nja, njas, ncpl, nvert
      type(c_ptr), value :: nodeuser
      integer(c_int), dimension(*), intent(in) :: ia, ja, jas, iavert, javert
      real(c_double), dimension(*), intent(in) :: top, bot, vertices, cellxy
      integer(c_int), dimension(*), intent(inout) :: ihc
      real(c_double), dimension(*), intent(inout) :: cl1, cl2, hwva, anglex
    end subroutine con_rs_disv_symmetric
    subroutine con_rs_disu_compress(nodesuser, nja, nodereduced, iainp, &
                                    jainp, ihcinp, cl12inp, hwvainp, &
                                    angldegxinp, ihc, cl12, hwva, angldegx) &
      bind(C, name='con_rs_disu_compress')
      import :: c_int, c_double
      integer(c_int), value :: nodesuser, nja
      integer(c_int), dimension(*), intent(in) :: nodereduced, iainp, jainp, &
                                                  ihcinp
      real(c_double), dimension(*), intent(in) :: cl12inp, hwvainp, &
                                                  angldegxinp
      integer(c_int), dimension(*), intent(inout) :: ihc
      real(c_double), dimension(*), intent(inout) :: cl12, hwva, angldegx
    end subroutine con_rs_disu_compress
    subroutine con_rs_fillisym(neq, nja, ia, ja, isym) &
      bind(C, name='con_rs_fillisym')
      import :: c_int
      integer(c_int), value :: neq, nja
      integer(c_int), dimension(*), intent(in) :: ia, ja
      integer(c_int), dimension(*), intent(inout) :: isym
    end subroutine con_rs_fillisym
    subroutine con_rs_filljas(neq, nja, ia, ja, isym, jas) &
      bind(C, name='con_rs_filljas')
      import :: c_int
      integer(c_int), value :: neq, nja
      integer(c_int), dimension(*), intent(in) :: ia, ja, isym
      integer(c_int), dimension(*), intent(inout) :: jas
    end subroutine con_rs_filljas
    subroutine con_rs_iausr(nodes, nodesuser, nodereduced, ia, iausr) &
      bind(C, name='con_rs_iausr')
      import :: c_int
      integer(c_int), value :: nodes, nodesuser
      integer(c_int), dimension(*), intent(in) :: nodereduced, ia
      integer(c_int), dimension(*), intent(inout) :: iausr
    end subroutine con_rs_iausr
    subroutine con_rs_jausr(nodes, nja, nodeuser, ja, jausr) &
      bind(C, name='con_rs_jausr')
      import :: c_int
      integer(c_int), value :: nodes, nja
      integer(c_int), dimension(*), intent(in) :: nodeuser, ja
      integer(c_int), dimension(*), intent(inout) :: jausr
    end subroutine con_rs_jausr
    function con_rs_getjaindex(nodes, nja, ia, ja, node1, node2) &
      result(ipos) bind(C, name='con_rs_getjaindex')
      import :: c_int
      integer(c_int), value :: nodes, nja, node1, node2
      integer(c_int), dimension(*), intent(in) :: ia, ja
      integer(c_int) :: ipos
    end function con_rs_getjaindex
    subroutine con_rs_cl1_cl2_from_fleng(nodes, nja, njas, ia, ja, jas, &
                                         fleng, cl1, cl2) &
      bind(C, name='con_rs_cl1_cl2_from_fleng')
      import :: c_int, c_double
      integer(c_int), value :: nodes, nja, njas
      integer(c_int), dimension(*), intent(in) :: ia, ja, jas
      real(c_double), dimension(*), intent(in) :: fleng
      real(c_double), dimension(*), intent(inout) :: cl1, cl2
    end subroutine con_rs_cl1_cl2_from_fleng
    subroutine con_rs_iac_to_ia(nodes, iac, ia) &
      bind(C, name='con_rs_iac_to_ia')
      import :: c_int
      integer(c_int), value :: nodes
      integer(c_int), dimension(*), intent(in) :: iac
      integer(c_int), dimension(*), intent(inout) :: ia
    end subroutine con_rs_iac_to_ia
  end interface

  type ConnectionsType
    character(len=LENMEMPATH) :: memoryPath !< memory path of the connections data
    character(len=LENMODELNAME), pointer :: name_model => null() !< name of the model
    integer(I4B), pointer :: nodes => null() !< number of nodes
    integer(I4B), pointer :: nja => null() !< number of connections
    integer(I4B), pointer :: njas => null() !< number of symmetric connections
    integer(I4B), pointer :: ianglex => null() !< indicates whether or not anglex is present
    integer(I4B), dimension(:), pointer, contiguous :: ia => null() !< (size:nodes+1) csr index array
    integer(I4B), dimension(:), pointer, contiguous :: ja => null() !< (size:nja) csr pointer array
    integer(I4B), dimension(:), pointer, contiguous :: mask => null() !< (size:nja) to mask certain connections: ==0 means masked. Do not set the mask directly, use set_mask instead!
    real(DP), dimension(:), pointer, contiguous :: cl1 => null() !< (size:njas) connection length between node n and shared face with node m
    real(DP), dimension(:), pointer, contiguous :: cl2 => null() !< (size:njas) connection length between node m and shared face with node n
    real(DP), dimension(:), pointer, contiguous :: hwva => null() !< (size:njas) horizontal perpendicular width (ihc>0) or vertical flow area (ihc=0)
    real(DP), dimension(:), pointer, contiguous :: anglex => null() !< (size:njas) connection angle of face normal with x axis (read in degrees, stored as radians)
    integer(I4B), dimension(:), pointer, contiguous :: isym => null() !< (size:nja) returns csr index of symmetric counterpart
    integer(I4B), dimension(:), pointer, contiguous :: jas => null() !< (size:nja) map any connection to upper triangle (for pulling out of symmetric array)
    integer(I4B), dimension(:), pointer, contiguous :: ihc => null() !< (size:njas) horizontal connection (0:vertical, 1:mean thickness, 2:staggered)
    integer(I4B), dimension(:), pointer, contiguous :: iausr => null() !< (size:nodesusr+1)
    integer(I4B), dimension(:), pointer, contiguous :: jausr => null() !< (size:nja)
    type(BlockParserType) :: parser !< block parser

  contains

    procedure :: con_da
    procedure :: allocate_scalars
    procedure :: allocate_arrays
    procedure :: con_finalize
    procedure :: read_connectivity_from_block
    procedure :: set_cl1_cl2_from_fleng
    procedure :: disconnections
    procedure :: disvconnections
    procedure :: disuconnections
    procedure :: disv1dconnections_verts
    procedure :: iajausr
    procedure :: getjaindex
    procedure :: set_mask
  end type ConnectionsType

contains

  !> @brief Deallocate connection variables
  !<
  subroutine con_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(ConnectionsType) :: this
    !
    ! -- Strings
    deallocate (this%name_model)
    !
    ! -- Scalars
    call mem_deallocate(this%nodes)
    call mem_deallocate(this%nja)
    call mem_deallocate(this%njas)
    call mem_deallocate(this%ianglex)
    !
    ! -- iausr and jausr
    if (associated(this%iausr, this%ia)) then
      nullify (this%iausr)
    else
      call mem_deallocate(this%iausr)
    end if
    if (associated(this%jausr, this%ja)) then
      nullify (this%jausr)
    else
      call mem_deallocate(this%jausr)
    end if
    ! -- mask
    if (associated(this%mask, this%ja)) then
      nullify (this%mask)
    else
      call mem_deallocate(this%mask)
    end if
    !
    ! -- Arrays
    call mem_deallocate(this%ia)
    if (size(this%ja) > 0) then
      call mem_deallocate(this%ja)
      call mem_deallocate(this%isym)
      call mem_deallocate(this%jas)
      call mem_deallocate(this%hwva)
      call mem_deallocate(this%anglex)
      call mem_deallocate(this%ihc)
      call mem_deallocate(this%cl1)
      call mem_deallocate(this%cl2)
    end if
  end subroutine con_da

  !> @brief Allocate scalars for ConnectionsType
  !<
  subroutine allocate_scalars(this, name_model)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    use MemoryHelperModule, only: create_mem_path
    ! -- dummy
    class(ConnectionsType) :: this
    character(len=*), intent(in) :: name_model
    !
    ! -- allocate
    allocate (this%name_model)
    !
    this%memoryPath = create_mem_path(name_model, 'CON')
    call mem_allocate(this%nodes, 'NODES', this%memoryPath)
    call mem_allocate(this%nja, 'NJA', this%memoryPath)
    call mem_allocate(this%njas, 'NJAS', this%memoryPath)
    call mem_allocate(this%ianglex, 'IANGLEX', this%memoryPath)
    this%name_model = name_model
    this%nodes = 0
    this%nja = 0
    this%njas = 0
    this%ianglex = 0
  end subroutine allocate_scalars

  !> @brief Allocate arrays for ConnectionsType
  !<
  subroutine allocate_arrays(this)
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(ConnectionsType) :: this
    !
    ! -- allocate space for connection arrays
    call mem_allocate(this%ia, this%nodes + 1, 'IA', this%memoryPath)
    call mem_allocate(this%ja, this%nja, 'JA', this%memoryPath)
    call mem_allocate(this%isym, this%nja, 'ISYM', this%memoryPath)
    call mem_allocate(this%jas, this%nja, 'JAS', this%memoryPath)
    call mem_allocate(this%hwva, this%njas, 'HWVA', this%memoryPath)
    call mem_allocate(this%anglex, this%njas, 'ANGLEX', this%memoryPath)
    call mem_allocate(this%ihc, this%njas, 'IHC', this%memoryPath)
    call mem_allocate(this%cl1, this%njas, 'CL1', this%memoryPath)
    call mem_allocate(this%cl2, this%njas, 'CL2', this%memoryPath)
    call mem_allocate(this%iausr, 1, 'IAUSR', this%memoryPath)
    call mem_allocate(this%jausr, 1, 'JAUSR', this%memoryPath)
    !
    ! -- let mask point to ja, which is always nonzero,
    !    until someone decides to do a 'set_mask'
    this%mask => this%ja
  end subroutine allocate_arrays

  !> @brief Finalize connection data
  !<
  subroutine con_finalize(this, ihctemp, cl12temp, hwvatemp, angldegx)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, DONE, DHALF, DPIO180, DNODATA
    use SimModule, only: store_error, count_errors, store_error_unit
    ! -- dummy
    class(ConnectionsType) :: this
    integer(I4B), dimension(:), intent(in) :: ihctemp
    real(DP), dimension(:), intent(in) :: cl12temp
    real(DP), dimension(:), intent(in) :: hwvatemp
    real(DP), dimension(:), intent(in) :: angldegx
    ! -- local
    integer(I4B) :: ii, n, m
    integer(I4B), parameter :: nname = 6
    character(len=24), dimension(nname) :: aname(nname)
    ! -- formats
    character(len=*), parameter :: fmtsymerr = &
      &"('Error in array: ',a,'.', &
        &' Array is not symmetric in positions: ',i0,' and ',i0,'.', &
        &' Values in these positions are: ',1pg15.6,' and ', 1pg15.6, &
        &' For node ',i0,' connected to node ',i0)"
    character(len=*), parameter :: fmtsymerrja = &
      &"('Error in array: ',a,'.', &
        &' Array does not have symmetric counterpart in position ',i0, &
        &' for cell ',i0,' connected to cell ',i0)"
    character(len=*), parameter :: fmtjanmerr = &
      &"('Error in array: ',a,'.', &
        &' First value for cell : ',i0,' must equal ',i0,'.', &
        &' Found ',i0,' instead.')"
    character(len=*), parameter :: fmtjasorterr = &
      &"('Error in array: ',a,'.', &
        &' Entries not sorted for row: ',i0,'.', &
        &' Offending entries are: ',i0,' and ',i0)"
    character(len=*), parameter :: fmtihcerr = &
                                   "('IHC must be 0, 1, or 2.  Found: ',i0)"
    ! -- data
    data aname(1)/'                     IAC'/
    data aname(2)/'                      JA'/
    data aname(3)/'                     IHC'/
    data aname(4)/'                    CL12'/
    data aname(5)/'                    HWVA'/
    data aname(6)/'                ANGLDEGX'/
    !
    ! -- Convert any negative ja numbers to positive
    do ii = 1, this%nja
      if (this%ja(ii) < 0) this%ja(ii) = -this%ja(ii)
    end do
    !
    ! -- Ensure ja is sorted with the row column listed first
    do n = 1, this%nodes
      m = this%ja(this%ia(n))
      if (n /= m) then
        write (errmsg, fmtjanmerr) trim(adjustl(aname(2))), n, n, m
        call store_error(errmsg)
      end if
      do ii = this%ia(n) + 1, this%ia(n + 1) - 2
        m = this%ja(ii)
        if (m > this%ja(ii + 1)) then
          write (errmsg, fmtjasorterr) trim(adjustl(aname(2))), n, &
            m, this%ja(ii + 1)
          call store_error(errmsg)
        end if
      end do
    end do
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- fill the isym arrays
    call fillisym(this%nodes, this%nja, this%ia, this%ja, this%isym)
    !
    ! -- check for symmetry in ja (isym value of zero indicates there is no
    !    symmetric connection
    do n = 1, this%nodes
      do ii = this%ia(n), this%ia(n + 1) - 1
        m = this%ja(ii)
        if (this%isym(ii) == 0) then
          write (errmsg, fmtsymerrja) trim(adjustl(aname(2))), ii, n, m
          call store_error(errmsg)
        end if
      end do
    end do
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- Fill the jas array, which maps any connection to upper triangle
    call filljas(this%nodes, this%nja, this%ia, this%ja, this%isym, this%jas)
    !
    ! -- Put into symmetric array
    do n = 1, this%nodes
      do ii = this%ia(n) + 1, this%ia(n + 1) - 1
        m = this%ja(ii)
        if (ihctemp(ii) /= ihctemp(this%isym(ii))) then
          write (errmsg, fmtsymerr) trim(adjustl(aname(3))), ii, this%isym(ii), &
            ihctemp(ii), ihctemp(this%isym(ii)), n, m
          call store_error(errmsg)
        else
          this%ihc(this%jas(ii)) = ihctemp(ii)
        end if
      end do
    end do
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- Put cl12 into symmetric arrays cl1 and cl2
    do n = 1, this%nodes
      do ii = this%ia(n) + 1, this%ia(n + 1) - 1
        m = this%ja(ii)
        if (m > n) then
          this%cl1(this%jas(ii)) = cl12temp(ii)
        elseif (n > m) then
          this%cl2(this%jas(ii)) = cl12temp(ii)
        end if
      end do
    end do
    !
    ! -- Put HWVA into symmetric array based on the value of IHC
    !    IHC = 0, vertical connection, HWVA is vertical flow area
    !    IHC = 1, horizontal connection, HWVA is the width perpendicular to
    !             flow
    !    IHC = 2, horizontal connection for a vertically staggered grid.
    !             HWVA is the width perpendicular to flow.
    do n = 1, this%nodes
      do ii = this%ia(n) + 1, this%ia(n + 1) - 1
        m = this%ja(ii)
        if (hwvatemp(ii) /= hwvatemp(this%isym(ii))) then
          write (errmsg, fmtsymerr) trim(adjustl(aname(5))), ii, this%isym(ii), &
            hwvatemp(ii), hwvatemp(this%isym(ii)), n, m
          call store_error(errmsg)
        end if
        if (ihctemp(ii) < 0 .or. ihctemp(ii) > 2) then
          write (errmsg, fmtihcerr) ihctemp(ii)
          call store_error(errmsg)
        end if
        this%hwva(this%jas(ii)) = hwvatemp(ii)
      end do
    end do
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- Put anglextemp into this%anglex; store only upper triangle
    if (this%ianglex /= 0) then
      do n = 1, this%nodes
        do ii = this%ia(n) + 1, this%ia(n + 1) - 1
          m = this%ja(ii)
          if (n > m) cycle
          this%anglex(this%jas(ii)) = angldegx(ii) * DPIO180
        end do
      end do
    else
      do n = 1, size(this%anglex)
        this%anglex(n) = DNODATA
      end do
    end if
  end subroutine con_finalize

  !> @brief Read and process IAC and JA from an an input block called
  !! CONNECTIONDATA
  !<
  subroutine read_connectivity_from_block(this, name_model, nodes, nja, iout)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error, count_errors
    ! -- dummy
    class(ConnectionsType) :: this
    character(len=*), intent(in) :: name_model
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: nja
    integer(I4B), intent(in) :: iout
    ! -- local
    character(len=LINELENGTH) :: line
    character(len=LINELENGTH) :: keyword
    integer(I4B) :: ii, n, m
    integer(I4B) :: ierr
    logical :: isfound, endOfBlock
    integer(I4B), parameter :: nname = 2
    logical, dimension(nname) :: lname
    character(len=24), dimension(nname) :: aname(nname)
    ! -- formats
    character(len=*), parameter :: fmtsymerr = &
      &"(/,'Error in array: ',(a),/, &
          &'Array is not symmetric in positions: ',2i9,/, &
          &'Values in these positions are: ', 2(1pg15.6))"
    character(len=*), parameter :: fmtihcerr = &
      &"(/,'IHC must be 0, 1, or 2.  Found: ',i0)"
    ! -- data
    data aname(1)/'                     IAC'/
    data aname(2)/'                      JA'/
    !
    ! -- Allocate and initialize dimensions
    call this%allocate_scalars(name_model)
    this%nodes = nodes
    this%nja = nja
    this%njas = (this%nja - this%nodes) / 2
    !
    ! -- Allocate space for connection arrays
    call this%allocate_arrays()
    !
    ! -- get connectiondata block
    call this%parser%GetBlock('CONNECTIONDATA', isfound, ierr)
    lname(:) = .false.
    if (isfound) then
      write (iout, '(1x,a)') 'PROCESSING CONNECTIONDATA'
      do
        call this%parser%GetNextLine(endOfBlock)
        if (endOfBlock) exit
        call this%parser%GetStringCaps(keyword)
        select case (keyword)
        case ('IAC')
          call ReadArray(this%parser%iuactive, this%ia, aname(1), 1, &
                         this%nodes, iout, 0)
          lname(1) = .true.
        case ('JA')
          call ReadArray(this%parser%iuactive, this%ja, aname(2), 1, &
                         this%nja, iout, 0)
          lname(2) = .true.
        case default
          write (errmsg, '(a,a)') &
            'Unknown CONNECTIONDATA tag: ', trim(keyword)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end select
      end do
      write (iout, '(1x,a)') 'END PROCESSING CONNECTIONDATA'
    else
      call store_error('Required CONNECTIONDATA block not found.')
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- verify all items were read
    do n = 1, nname
      if (.not. lname(n)) then
        write (errmsg, '(a,a)') &
          'Required input was not specified: ', aname(n)
        call store_error(errmsg)
      end if
    end do
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- Convert iac to ia
    do n = 2, this%nodes + 1
      this%ia(n) = this%ia(n) + this%ia(n - 1)
    end do
    do n = this%nodes + 1, 2, -1
      this%ia(n) = this%ia(n - 1) + 1
    end do
    this%ia(1) = 1
    !
    ! -- Convert any negative ja numbers to positive
    do ii = 1, this%nja
      if (this%ja(ii) < 0) this%ja(ii) = -this%ja(ii)
    end do
    !
    ! -- fill the isym and jas arrays
    call fillisym(this%nodes, this%nja, this%ia, this%ja, this%isym)
    call filljas(this%nodes, this%nja, this%ia, this%ja, this%isym, &
                 this%jas)
    !
    ! -- check for symmetry in ja
    do n = 1, this%nodes
      do ii = this%ia(n), this%ia(n + 1) - 1
        m = this%ja(ii)
        if (n /= this%ja(this%isym(ii))) then
          write (line, fmtsymerr) aname(2), ii, this%isym(ii)
          call write_message(line)
          call this%parser%StoreErrorUnit()
        end if
      end do
    end do
    !
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
  end subroutine read_connectivity_from_block

  !> @brief Using a vector of cell lengths, calculate the cl1 and cl2 arrays.
  !<
  subroutine set_cl1_cl2_from_fleng(this, fleng)
    ! -- dummy
    class(ConnectionsType) :: this
    real(DP), dimension(:), intent(in) :: fleng
    !
    call con_rs_cl1_cl2_from_fleng(this%nodes, this%nja, this%njas, this%ia, &
                                   this%ja, this%jas, fleng, this%cl1, &
                                   this%cl2)
  end subroutine set_cl1_cl2_from_fleng

  !> @brief Construct the connectivity arrays for a structured
  !! three-dimensional grid.
  !<
  subroutine disconnections(this, name_model, nodes, ncol, nrow, nlay, &
                            nrsize, delr, delc, top, bot, nodereduced, &
                            nodeuser)
    ! -- dummy
    class(ConnectionsType) :: this
    character(len=*), intent(in) :: name_model
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: ncol
    integer(I4B), intent(in) :: nrow
    integer(I4B), intent(in) :: nlay
    integer(I4B), intent(in) :: nrsize
    real(DP), dimension(ncol), intent(in) :: delr
    real(DP), dimension(nrow), intent(in) :: delc
    real(DP), dimension(nodes), intent(in) :: top
    real(DP), dimension(nodes), intent(in) :: bot
    integer(I4B), dimension(:), target, contiguous, intent(in) :: nodereduced
    integer(I4B), dimension(:), intent(in) :: nodeuser
    ! -- local
    type(c_ptr) :: handle, nrptr
    integer(I4B) :: nodesuser
    !
    ! -- Allocate scalars
    call this%allocate_scalars(name_model)
    !
    ! -- Set scalars
    this%nodes = nodes
    this%ianglex = 1
    !
    ! -- Build the connections
    nrptr = c_null_ptr
    if (nrsize /= 0) nrptr = c_loc(nodereduced)
    handle = con_rs_dis(nodes, nlay, nrow, ncol, nrptr, this%nja)
    this%njas = (this%nja - this%nodes) / 2
    !
    ! -- Allocate index arrays of size nja and symmetric arrays
    call this%allocate_arrays()
    !
    ! -- Fill the IA and JA arrays, then the isym and jas arrays
    call con_rs_fill(handle, 0, this%ia, this%ja)
    call fillisym(this%nodes, this%nja, this%ia, this%ja, this%isym)
    call filljas(this%nodes, this%nja, this%ia, this%ja, this%isym, this%jas)
    !
    ! -- Fill symmetric discretization arrays (ihc,cl1,cl2,hwva,anglex)
    call con_rs_dis_symmetric(nodes, this%njas, nlay, nrow, ncol, nrptr, &
                              delr, delc, top, bot, this%ihc, this%cl1, &
                              this%cl2, this%hwva, this%anglex)
    !
    ! -- If reduced system, then need to build iausr and jausr, otherwise point
    !    them to ia and ja.
    nodesuser = nlay * nrow * ncol
    call this%iajausr(nrsize, nodesuser, nodereduced, nodeuser)
  end subroutine disconnections

  !> @brief Construct the connectivity arrays using cell disv information
  !<
  subroutine disvconnections(this, name_model, nodes, ncpl, nlay, nrsize, &
                             nvert, vertex, iavert, javert, cellxy, &
                             top, bot, nodereduced, nodeuser)
    ! -- dummy
    class(ConnectionsType) :: this
    character(len=*), intent(in) :: name_model
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: ncpl
    integer(I4B), intent(in) :: nlay
    integer(I4B), intent(in) :: nrsize
    integer(I4B), intent(in) :: nvert
    real(DP), dimension(2, nvert), intent(in) :: vertex
    integer(I4B), dimension(:), intent(in) :: iavert
    integer(I4B), dimension(:), intent(in) :: javert
    real(DP), dimension(2, ncpl), intent(in) :: cellxy
    real(DP), dimension(nodes), intent(in) :: top
    real(DP), dimension(nodes), intent(in) :: bot
    integer(I4B), dimension(:), target, contiguous, intent(in) :: nodereduced
    integer(I4B), dimension(:), target, contiguous, intent(in) :: nodeuser
    ! -- local
    type(c_ptr) :: handle, nrptr, nuptr
    integer(I4B) :: nodesuser
    !
    ! -- Allocate scalars
    call this%allocate_scalars(name_model)
    !
    ! -- Set scalars
    this%nodes = nodes
    this%ianglex = 1
    !
    ! -- Build the connections of the cells that share an edge
    nrptr = c_null_ptr
    nuptr = c_null_ptr
    if (nrsize > 0) then
      nrptr = c_loc(nodereduced)
      nuptr = c_loc(nodeuser)
    end if
    handle = con_rs_disv(nodes, nlay, ncpl, nvert, nrptr, iavert, javert, &
                         vertex, cellxy, this%nja)
    this%njas = (this%nja - this%nodes) / 2
    !
    ! -- Allocate index arrays of size nja and symmetric arrays
    call this%allocate_arrays()
    !
    ! -- Fill the sorted IA and JA arrays, then the isym and jas arrays
    call con_rs_fill(handle, 1, this%ia, this%ja)
    call fillisym(this%nodes, this%nja, this%ia, this%ja, this%isym)
    call filljas(this%nodes, this%nja, this%ia, this%ja, this%isym, this%jas)
    !
    ! -- Fill symmetric discretization arrays (ihc,cl1,cl2,hwva,anglex)
    call con_rs_disv_symmetric(this%nodes, this%nja, this%njas, ncpl, nvert, &
                               nuptr, this%ia, this%ja, this%jas, top, bot, &
                               iavert, javert, vertex, cellxy, this%ihc, &
                               this%cl1, this%cl2, this%hwva, this%anglex)
    !
    ! -- If reduced system, then need to build iausr and jausr, otherwise point
    !    them to ia and ja.
    nodesuser = nlay * ncpl
    call this%iajausr(nrsize, nodesuser, nodereduced, nodeuser)
  end subroutine disvconnections

  !> @brief Construct the connectivity arrays using disu information.  Grid
  !! may be reduced
  !<
  subroutine disuconnections(this, name_model, nodes, nodesuser, nrsize, &
                             nodereduced, nodeuser, iainp, jainp, &
                             ihcinp, cl12inp, hwvainp, angldegxinp, &
                             iangledegx)
    ! -- dummy
    class(ConnectionsType) :: this
    character(len=*), intent(in) :: name_model
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: nodesuser
    integer(I4B), intent(in) :: nrsize
    integer(I4B), dimension(:), contiguous, intent(in) :: nodereduced
    integer(I4B), dimension(:), contiguous, intent(in) :: nodeuser
    integer(I4B), dimension(:), contiguous, intent(in) :: iainp
    integer(I4B), dimension(:), contiguous, intent(in) :: jainp
    integer(I4B), dimension(:), contiguous, intent(in) :: ihcinp
    real(DP), dimension(:), contiguous, intent(in) :: cl12inp
    real(DP), dimension(:), contiguous, intent(in) :: hwvainp
    real(DP), dimension(:), contiguous, intent(in) :: angldegxinp
    integer(I4B), intent(in) :: iangledegx
    ! -- local
    integer(I4B), dimension(:), allocatable :: ihctemp
    real(DP), dimension(:), allocatable :: cl12temp
    real(DP), dimension(:), allocatable :: hwvatemp
    real(DP), dimension(:), allocatable :: angldegxtemp
    integer(I4B) :: nu, ipos
    type(c_ptr) :: handle
    !
    ! -- Allocate scalars
    call this%allocate_scalars(name_model)
    !
    ! -- Set scalars
    this%nodes = nodes
    this%ianglex = iangledegx
    !
    ! -- If not a reduced grid, then copy and finalize, otherwise more
    !    processing is required
    if (nrsize == 0) then
      this%nodes = nodes
      this%nja = size(jainp)
      this%njas = (this%nja - this%nodes) / 2
      call this%allocate_arrays()
      do nu = 1, nodes + 1
        this%ia(nu) = iainp(nu)
      end do
      do ipos = 1, this%nja
        this%ja(ipos) = jainp(ipos)
      end do
      !
      ! -- Call con_finalize to check inp arrays and push larger arrays
      !    into compressed symmetric arrays
      call this%con_finalize(ihcinp, cl12inp, hwvainp, angldegxinp)
      !
    else
      ! -- reduced system requires more work
      !
      ! -- Build the connections of the active cells
      handle = con_rs_disu(this%nodes, nodesuser, nodereduced, iainp, jainp, &
                           this%nja)
      this%njas = (this%nja - this%nodes) / 2
      !
      ! -- Allocate index arrays of size nja and symmetric arrays
      call this%allocate_arrays()
      !
      ! -- Fill the sorted IA and JA arrays
      call con_rs_fill(handle, 1, this%ia, this%ja)
      !
      ! -- At this point, need to reduce ihc, cl12, hwva, and angldegx
      allocate (ihctemp(this%nja))
      allocate (cl12temp(this%nja))
      allocate (hwvatemp(this%nja))
      allocate (angldegxtemp(this%nja))
      !
      ! -- Compress user arrays into reduced arrays
      call con_rs_disu_compress(nodesuser, this%nja, nodereduced, iainp, &
                                jainp, ihcinp, cl12inp, hwvainp, &
                                angldegxinp, ihctemp, cl12temp, hwvatemp, &
                                angldegxtemp)
      !
      ! -- call finalize
      call this%con_finalize(ihctemp, cl12temp, hwvatemp, angldegxtemp)
      !
      ! -- deallocate temporary arrays
      deallocate (ihctemp)
      deallocate (cl12temp)
      deallocate (hwvatemp)
      deallocate (angldegxtemp)
    end if
    !
    ! -- If reduced system, then need to build iausr and jausr, otherwise point
    !    them to ia and ja.
    call this%iajausr(nrsize, nodesuser, nodereduced, nodeuser)
  end subroutine disuconnections

  !> @brief Fill the connections object for a disv1d package from vertices
  !!
  !! Note that nothing is done for hwva
  !!
  !<
  subroutine disv1dconnections_verts(this, name_model, nodes, nodesuser, &
                                     nrsize, nvert, &
                                     vertices, iavert, javert, &
                                     cellxy, cellfdc, nodereduced, nodeuser, &
                                     reach_length)
    ! modules
    use ConstantsModule, only: DHALF, DZERO, DTHREE, DTWO, DPI
    use SparseModule, only: sparsematrix
    use GeomUtilModule, only: get_node
    use MemoryManagerModule, only: mem_reallocate
    ! dummy
    class(ConnectionsType) :: this
    character(len=*), intent(in) :: name_model
    integer(I4B), intent(in) :: nodes
    integer(I4B), intent(in) :: nodesuser
    integer(I4B), intent(in) :: nrsize
    integer(I4B), intent(in) :: nvert
    real(DP), dimension(3, nvert), intent(in) :: vertices
    integer(I4B), dimension(:), intent(in) :: iavert
    integer(I4B), dimension(:), intent(in) :: javert
    real(DP), dimension(2, nodesuser), intent(in) :: cellxy
    real(DP), dimension(nodesuser), intent(in) :: cellfdc
    integer(I4B), dimension(:), intent(in) :: nodereduced
    integer(I4B), dimension(:), intent(in) :: nodeuser
    real(DP), dimension(:), intent(in) :: reach_length !< length of each reach
    ! local
    integer(I4B), dimension(:), allocatable :: itemp
    integer(I4B), dimension(:), allocatable :: iavertcells
    integer(I4B), dimension(:), allocatable :: javertcells
    type(sparsematrix) :: sparse, vertcellspm
    integer(I4B) :: i, j, ierror

    ! Allocate scalars
    call this%allocate_scalars(name_model)

    ! Set scalars
    this%nodes = nodes
    this%ianglex = 1

    ! Create a sparse matrix array with a row for each vertex.  The columns
    ! in the sparse matrix contains the cells that include that vertex.
    ! This array will be used to determine cell connectivity.
    allocate (itemp(nvert))
    do i = 1, nvert
      itemp(i) = 4
    end do
    call vertcellspm%init(nvert, nodesuser, itemp)
    deallocate (itemp)
    do j = 1, nodesuser
      do i = iavert(j), iavert(j + 1) - 1
        call vertcellspm%addconnection(javert(i), j, 1)
      end do
    end do
    call vertcellspm%sort()
    allocate (iavertcells(nvert + 1))
    allocate (javertcells(vertcellspm%nnz))
    call vertcellspm%filliaja(iavertcells, javertcells, ierror)
    call vertcellspm%destroy()

    ! Call routine to build a sparse matrix of the connections
    call vertexconnectl(this%nodes, nrsize, 6, nodesuser, sparse, &
                        iavertcells, javertcells, nodereduced)
    this%nja = sparse%nnz
    this%njas = (this%nja - this%nodes) / 2

    ! Allocate index arrays of size nja and symmetric arrays
    call this%allocate_arrays()

    ! Fill the IA and JA arrays from sparse, then destroy sparse
    call sparse%sort()
    call sparse%filliaja(this%ia, this%ja, ierror)
    call sparse%destroy()

    ! fill the isym and jas arrays
    call fillisym(this%nodes, this%nja, this%ia, this%ja, this%isym)
    call filljas(this%nodes, this%nja, this%ia, this%ja, this%isym, this%jas)

    ! fill the ihc, cl1, and cl2 arrays
    call fill_disv1d_symarrays(this%ia, this%ja, this%jas, reach_length, &
                               this%ihc, this%cl1, this%cl2, &
                               nrsize, nodereduced, nodeuser, cellfdc, &
                               iavert, javert, iavertcells, javertcells)

    ! cleanup memory
    deallocate (iavertcells)
    deallocate (javertcells)

    ! If reduced system, then need to build iausr and jausr, otherwise point
    ! them to ia and ja.
    call this%iajausr(nrsize, nodesuser, nodereduced, nodeuser)

  end subroutine disv1dconnections_verts

  !> @brief Fill symmetric connection arrays for disv1d
  !<
  subroutine fill_disv1d_symarrays(ia, ja, jas, cell_length, ihc, cl1, cl2, &
                                   nrsize, nodereduced, nodeuser, fdc, &
                                   iavert, javert, iavertcells, javertcells)
    ! dummy
    integer(I4B), dimension(:), intent(in) :: ia !< csr pointer array
    integer(I4B), dimension(:), intent(in) :: ja !< csr array
    integer(I4B), dimension(:), intent(in) :: jas !< csr symmetric array
    real(DP), dimension(:), intent(in) :: cell_length !< length of each cell (all cells)
    integer(I4B), dimension(:), intent(out) :: ihc !< horizontal connection flag
    real(DP), dimension(:), intent(out) :: cl1 !< distance from n to shared face with m
    real(DP), dimension(:), intent(out) :: cl2 !< distance from m to shared face with n
    integer(I4B), intent(in) :: nrsize !< great than zero indicated reduced nodes present
    integer(I4B), dimension(:), intent(in) :: nodereduced !< map user node to reduced node number
    integer(I4B), dimension(:), intent(in) :: nodeuser !< map user reduced node to user node number
    real(DP), dimension(:), intent(in) :: fdc !< fractional distance along cell to reach cell center
    integer(I4B), dimension(:), intent(in) :: iavert ! csr index array of size (nodeuser + 1) for javert
    integer(I4B), dimension(:), intent(in) :: javert ! csr array containing vertex numbers that define each cell
    integer(I4B), dimension(:), intent(in) :: iavertcells ! csr index array of size (nvert + 1) for javert
    integer(I4B), dimension(:), intent(in) :: javertcells ! csr array containing cells numbers that referenced for a vertex

    ! local
    integer(I4B) :: nr, nu
    integer(I4B) :: mr, mu
    integer(I4B) :: ipos
    integer(I4B) :: isympos
    real(DP) :: f

    ! loop through and set array values
    do nu = 1, size(cell_length)

      ! find reduced node number and cycle if cell does not exist
      nr = nu
      if (nrsize > 0) nr = nodereduced(nu)
      if (nr <= 0) cycle

      ! visit each cell connected to reduced cell nr
      do ipos = ia(nr) + 1, ia(nr + 1) - 1

        ! process upper triangle by skipping mr cells less than nr
        mr = ja(ipos)
        if (mr < nr) cycle

        mu = mr
        if (nrsize > 0) mu = nodeuser(mr)

        isympos = jas(ipos)
        ihc(isympos) = 1

        ! if cell m is connected to the downstream end of cell n, then use
        ! 1 - fdc times the cell length, otherwise use fdc * length
        if (fdc(nu) == DHALF) then
          f = DHALF
        else
          if (connected_down_n(nu, mu, iavert, javert, iavertcells, &
                               javertcells)) then
            f = (DONE - fdc(nu))
          else
            f = fdc(nu)
          end if
        end if
        cl1(isympos) = f * cell_length(nu)

        ! do the opposite for the cl2 distance as it is relative to m
        if (fdc(mu) == DHALF) then
          f = DHALF
        else
          if (connected_down_n(mu, nu, iavert, javert, iavertcells, &
                               javertcells)) then
            f = (DONE - fdc(mu))
          else
            f = fdc(mu)
          end if
        end if
        cl2(isympos) = f * cell_length(mu)

      end do
    end do
  end subroutine fill_disv1d_symarrays

  !> @brief Fill iausr and jausr if reduced grid, otherwise point them to ia
  !! and ja.
  !<
  subroutine iajausr(this, nrsize, nodesuser, nodereduced, nodeuser)
    ! -- modules
    use MemoryManagerModule, only: mem_reallocate, mem_deallocate, mem_setptr
    ! -- dummy
    class(ConnectionsType) :: this
    integer(I4B), intent(in) :: nrsize
    integer(I4B), intent(in) :: nodesuser
    integer(I4B), dimension(:), intent(in) :: nodereduced
    integer(I4B), dimension(:), intent(in) :: nodeuser
    !
    ! -- If reduced system, then need to build iausr and jausr, otherwise point
    !    them to ia and ja.
    if (nrsize > 0) then
      !
      ! -- Create the iausr array of size nodesuser + 1.  For excluded cells,
      !    iausr(n) and iausr(n + 1) should be equal to indicate no connections.
      call mem_reallocate(this%iausr, nodesuser + 1, 'IAUSR', this%memoryPath)
      call con_rs_iausr(this%nodes, nodesuser, nodereduced, this%ia, &
                        this%iausr)
      !
      ! -- Create the jausr array, which is the same size as ja, but it
      !    contains user node numbers instead of reduced node numbers
      call mem_reallocate(this%jausr, this%nja, 'JAUSR', this%memoryPath)
      call con_rs_jausr(this%nodes, this%nja, nodeuser, this%ja, this%jausr)
    else
      ! -- iausr and jausr will be pointers
      call mem_deallocate(this%iausr)
      call mem_deallocate(this%jausr)
      call mem_setptr(this%iausr, 'IA', this%memoryPath)
      call mem_setptr(this%jausr, 'JA', this%memoryPath)
    end if
  end subroutine iajausr

  !> @brief Get the index in the JA array corresponding to the connection
  !! between two nodes of interest.
  !!
  !! Node1 is used as the index in the IA array, and IA(Node1) is the row index
  !! in the (nodes x nodes) matrix represented by the compressed sparse row
  !! format.
  !!
  !! -1 is returned if either node number is invalid.
  !!  0 is returned if the two nodes are not connected.
  !<
  function getjaindex(this, node1, node2)
    ! -- return
    integer(I4B) :: getjaindex
    ! -- dummy
    class(ConnectionsType) :: this
    integer(I4B), intent(in) :: node1, node2 ! nodes of interest
    !
    getjaindex = con_rs_getjaindex(this%nodes, this%nja, this%ia, this%ja, &
                                   node1, node2)
  end function getjaindex

  !> @brief Function to fill the isym array
  !<
  subroutine fillisym(neq, nja, ia, ja, isym)
    ! -- dummy
    integer(I4B), intent(in) :: neq
    integer(I4B), intent(in) :: nja
    integer(I4B), intent(inout), dimension(nja) :: isym
    integer(I4B), intent(in), dimension(neq + 1) :: ia
    integer(I4B), intent(in), dimension(nja) :: ja
    !
    call con_rs_fillisym(neq, nja, ia, ja, isym)
  end subroutine fillisym

  !> @brief Function to fill the jas array
  !<
  subroutine filljas(neq, nja, ia, ja, isym, jas)
    ! -- dummy
    integer(I4B), intent(in) :: neq
    integer(I4B), intent(in) :: nja
    integer(I4B), intent(in), dimension(neq + 1) :: ia
    integer(I4B), intent(in), dimension(nja) :: ja
    integer(I4B), intent(in), dimension(nja) :: isym
    integer(I4B), intent(inout), dimension(nja) :: jas
    !
    call con_rs_filljas(neq, nja, ia, ja, isym, jas)
  end subroutine filljas

  !> @brief Routine to make cell connections from vertices
  !! for a linear network
  !<
  subroutine vertexconnectl(nodes, nrsize, maxnnz, nodeuser, sparse, &
                            iavertcells, javertcells, &
                            nodereduced)
    ! modules
    use SparseModule, only: sparsematrix
    use GeomUtilModule, only: get_node
    ! dummy
    integer(I4B), intent(in) :: nodes !< number of active nodes
    integer(I4B), intent(in) :: nrsize !< if > 0 then reduced grid
    integer(I4B), intent(in) :: maxnnz !< max number of non zeros
    integer(I4B), intent(in) :: nodeuser !< number of user nodes
    type(SparseMatrix), intent(inout) :: sparse !< sparse matrix object
    integer(I4B), dimension(:), intent(in) :: nodereduced !< map from user to reduced node
    integer(I4B), dimension(:), intent(in) :: iavertcells !< csr ia index array for vertices
    integer(I4B), dimension(:), intent(in) :: javertcells !< csr list of cells that use each vertex
    ! local
    integer(I4B), dimension(:), allocatable :: rowmaxnnz
    integer(I4B) :: i, k, nr, mr, nvert
    integer(I4B) :: con

    !  Setup a sparse object
    allocate (rowmaxnnz(nodes))
    do i = 1, nodes
      rowmaxnnz(i) = maxnnz
    end do
    call sparse%init(nodes, nodes, rowmaxnnz)
    deallocate (rowmaxnnz)

    ! Fill the sparse diagonal
    do nr = 1, nodeuser
      mr = nr
      if (nrsize > 0) mr = nodereduced(mr)
      if (mr <= 0) cycle
      call sparse%addconnection(mr, mr, 1)
    end do

    ! Go through each vertex and connect up all the cells that use
    ! this vertex in their definition.
    nvert = size(iavertcells) - 1
    do i = 1, nvert
      ! loop through cells that share the vertex
      do k = iavertcells(i), iavertcells(i + 1) - 2
        ! loop again through connected cells that share vertex
        do con = k + 1, iavertcells(i + 1) - 1
          nr = javertcells(k)
          if (nrsize > 0) nr = nodereduced(nr)
          if (nr <= 0) cycle
          mr = javertcells(con)
          if (nrsize > 0) mr = nodereduced(mr)
          if (mr <= 0) cycle
          call sparse%addconnection(nr, mr, 1)
          call sparse%addconnection(mr, nr, 1)
        end do
      end do
    end do

  end subroutine vertexconnectl

  !> @brief routine to set a value in the mask array (which has the same shape
  !! as this%ja)
  !<
  subroutine set_mask(this, ipos, maskval)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(ConnectionsType) :: this
    integer(I4B), intent(in) :: ipos
    integer(I4B), intent(in) :: maskval
    ! -- local
    integer(I4B) :: i
    !
    ! if we still point to this%ja, we first need to allocate space
    if (associated(this%mask, this%ja)) then
      call mem_allocate(this%mask, this%nja, 'MASK', this%memoryPath)
      ! and initialize with unmasked
      do i = 1, this%nja
        this%mask(i) = 1
      end do
    end if
    !
    ! -- set the mask value
    this%mask(ipos) = maskVal
  end subroutine set_mask

  !> @brief Convert an iac array into an ia array
  !<
  subroutine iac_to_ia(iac, ia)
    ! -- dummy
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: iac
    integer(I4B), dimension(:), contiguous, intent(inout) :: ia
    !
    call con_rs_iac_to_ia(size(iac), iac, ia)
  end subroutine iac_to_ia

  !> @brief Is cell m is connected to the downstream end of cell n
  !<
  function connected_down_n(nu, mu, iavert, javert, iavertcells, javertcells) &
    result(connected_down)
    ! dummy
    integer(I4B), intent(in) :: nu ! user nodenumber for cell n
    integer(I4B), intent(in) :: mu ! user nodenumber for connected cell m
    integer(I4B), dimension(:), intent(in) :: iavert ! csr index array of size (nodeuser + 1) for javert
    integer(I4B), dimension(:), intent(in) :: javert ! csr array containing vertex numbers that define each cell
    integer(I4B), dimension(:), intent(in) :: iavertcells ! csr index array of size (nvert + 1) for javert
    integer(I4B), dimension(:), intent(in) :: javertcells ! csr array containing cells numbers that referenced for a vertex
    ! return
    logical(LGP) :: connected_down
    ! - local
    integer(I4B) :: ipos
    integer(I4B) :: ivert_down

    ! ivert_down is the last vertex for node nu; the last vertex is considered
    ! to be the dowstream end of node nu
    ivert_down = javert(iavert(nu + 1) - 1)

    ! look through vertex ivert_down, and see if mu is in it; if so, then
    ! that means mu is connected to the downstream end of nu
    connected_down = .false.
    do ipos = iavertcells(ivert_down), iavertcells(ivert_down + 1) - 1
      if (javertcells(ipos) == mu) then
        connected_down = .true.
        exit
      end if
    end do

  end function connected_down_n

end module ConnectionsModule
