!> @brief This module contains the LoadMf6FileModule
!!
!! This module contains the input data model routines for
!! loading static data from a MODFLOW 6 input file. Blocks
!! that are not lists are read by the Rust loader when it
!! accepts the file; lists use the block parser.
!!
!<
module LoadMf6FileModule

  use, intrinsic :: iso_c_binding, only: c_char, c_int, c_double, c_null_char
  use KindModule, only: DP, I4B, LGP
  use SimVariablesModule, only: errmsg, warnmsg
  use SimModule, only: store_error, store_error_filename
  use ConstantsModule, only: LINELENGTH, LENVARNAME, LENMEMPATH, DZERO
  use BlockParserModule, only: BlockParserType
  use LayeredArrayReaderModule, only: read_dbl1d_layered, &
                                      read_dbl2d_layered, &
                                      read_dbl3d_layered, &
                                      read_int1d_layered, &
                                      read_int2d_layered, &
                                      read_int3d_layered
  use Double1dReaderModule, only: read_dbl1d
  use Double2dReaderModule, only: read_dbl2d
  use Integer1dReaderModule, only: read_int1d
  use Integer2dReaderModule, only: read_int2d
  use InputOutputModule, only: parseline, urword
  use InputDefinitionModule, only: InputParamDefinitionType
  use DefinitionSelectModule, only: get_param_definition_type, &
                                    get_aggregate_definition_type
  use ModflowInputModule, only: ModflowInputType, period_block_index
  use MemoryManagerModule, only: mem_allocate, mem_setptr, get_isize, get_mem_rank
  use StructArrayModule, only: StructArrayType
  use StructVectorModule, only: StructVectorType, MTYPE_UNDEF, MTYPE_INT, &
                                MTYPE_DBL, MTYPE_STR, MTYPE_INTVEC, &
                                MTYPE_INT2D, MTYPE_DBL2D
  use NCFileVarsModule, only: NCPackageVarsType
  use IdmLoggerModule, only: idm_log_var, idm_log_header, idm_log_close, &
                             idm_export

  implicit none
  private
  public :: LoadMf6FileType
  public :: read_control_record
  public :: RS_STRING, RS_INTEGER_ARRAY, RS_DOUBLE_ARRAY, RS_NETCDF_ARRAY

  ! item kinds returned by the Rust loader
  integer(I4B), parameter :: RS_KEYWORD = 1
  integer(I4B), parameter :: RS_INTEGER = 2
  integer(I4B), parameter :: RS_DOUBLE = 3
  integer(I4B), parameter :: RS_STRING = 4
  integer(I4B), parameter :: RS_STRINGS = 5
  integer(I4B), parameter :: RS_INTEGER_ARRAY = 6
  integer(I4B), parameter :: RS_DOUBLE_ARRAY = 7
  integer(I4B), parameter :: RS_NETCDF_ARRAY = 8 !< read from the NetCDF file
  integer(I4B), parameter :: RS_COL_INT = 11
  integer(I4B), parameter :: RS_COL_DOUBLE = 12
  integer(I4B), parameter :: RS_COL_STRING = 13
  integer(I4B), parameter :: RS_COL_CELLID = 14
  integer(I4B), parameter :: RS_COL_DOUBLE_N = 15
  integer(I4B), parameter :: RS_COL_INT_RAGGED = 16

  interface
    function idm_rs_open(component, subcomponent, fname, distype, mshape, &
                         nmshape, distype_b, mshape_b, nmshape_b, handle, &
                         errmsg, lenerr) result(status) &
      bind(C, name='idm_rs_open')
      import :: c_char, c_int
      character(kind=c_char), dimension(*), intent(in) :: component
      character(kind=c_char), dimension(*), intent(in) :: subcomponent
      character(kind=c_char), dimension(*), intent(in) :: fname
      integer(c_int), intent(in) :: distype
      integer(c_int), dimension(*), intent(in) :: mshape
      integer(c_int), intent(in) :: nmshape
      integer(c_int), intent(in) :: distype_b
      integer(c_int), dimension(*), intent(in) :: mshape_b
      integer(c_int), intent(in) :: nmshape_b
      integer(c_int), intent(out) :: handle
      character(kind=c_char), dimension(*), intent(out) :: errmsg
      integer(c_int), intent(in) :: lenerr
      integer(c_int) :: status
    end function idm_rs_open
    function idm_rs_period(handle, kper, iblock, nitems, errmsg, lenerr) &
      result(status) bind(C, name='idm_rs_period')
      import :: c_char, c_int
      integer(c_int), intent(in) :: handle, kper
      integer(c_int), intent(out) :: iblock, nitems
      character(kind=c_char), dimension(*), intent(out) :: errmsg
      integer(c_int), intent(in) :: lenerr
      integer(c_int) :: status
    end function idm_rs_period
    subroutine idm_rs_close(handle) bind(C, name='idm_rs_close')
      import :: c_int
      integer(c_int), intent(in) :: handle
    end subroutine idm_rs_close
    subroutine idm_rs_keystring(handle) bind(C, name='idm_rs_keystring')
      import :: c_int
      integer(c_int), intent(in) :: handle
    end subroutine idm_rs_keystring
    function idm_rs_block(handle, blockname, nitems) result(iblock) &
      bind(C, name='idm_rs_block')
      import :: c_char, c_int
      integer(c_int), intent(in) :: handle
      character(kind=c_char), dimension(*), intent(in) :: blockname
      integer(c_int), intent(out) :: nitems
      integer(c_int) :: iblock
    end function idm_rs_block
    subroutine idm_rs_item(handle, iblock, item, tag, lentag, kind, nvals) &
      bind(C, name='idm_rs_item')
      import :: c_char, c_int
      integer(c_int), intent(in) :: handle, iblock, item
      character(kind=c_char), dimension(*), intent(out) :: tag
      integer(c_int), intent(in) :: lentag
      integer(c_int), intent(out) :: kind, nvals
    end subroutine idm_rs_item
    subroutine idm_rs_item_mark(handle, iblock, item, line, nopened) &
      bind(C, name='idm_rs_item_mark')
      import :: c_int
      integer(c_int), intent(in) :: handle, iblock, item
      integer(c_int), intent(out) :: line, nopened
    end subroutine idm_rs_item_mark
    subroutine idm_rs_item_info(handle, iblock, item, nrow, nstrs) &
      bind(C, name='idm_rs_item_info')
      import :: c_int
      integer(c_int), intent(in) :: handle, iblock, item
      integer(c_int), intent(out) :: nrow, nstrs
    end subroutine idm_rs_item_info
    subroutine idm_rs_item_ints(handle, iblock, item, buf, nbuf) &
      bind(C, name='idm_rs_item_ints')
      import :: c_int
      integer(c_int), intent(in) :: handle, iblock, item
      integer(c_int), dimension(*), intent(inout) :: buf
      integer(c_int), intent(in) :: nbuf
    end subroutine idm_rs_item_ints
    subroutine idm_rs_item_dbls(handle, iblock, item, buf, nbuf) &
      bind(C, name='idm_rs_item_dbls')
      import :: c_int, c_double
      integer(c_int), intent(in) :: handle, iblock, item
      real(c_double), dimension(*), intent(inout) :: buf
      integer(c_int), intent(in) :: nbuf
    end subroutine idm_rs_item_dbls
    function idm_rs_item_str(handle, iblock, item, istr, buf, lenbuf) &
      result(nchar) bind(C, name='idm_rs_item_str')
      import :: c_char, c_int
      integer(c_int), intent(in) :: handle, iblock, item, istr
      character(kind=c_char), dimension(*), intent(out) :: buf
      integer(c_int), intent(in) :: lenbuf
      integer(c_int) :: nchar
    end function idm_rs_item_str
  end interface

  !> @brief Fortran workaround for allocatable arrays of pointers; wraps a StructArray pointer for deferred TS linking.
  !<
  type :: StaticSAType
    type(StructArrayType), pointer :: sa => null()
  end type StaticSAType

  !> @brief Static parser based input loader
  !!
  !! This type defines a static input context loader
  !! for traditional mf6 ascii input files.
  !!
  !<
  type :: LoadMf6FileType
    type(BlockParserType), pointer :: parser !< ascii block parser
    integer(I4B), dimension(:), pointer, contiguous :: mshape => null() !< model shape
    type(StructArrayType), pointer :: structarray => null() !< structarray for loading list input
    type(StaticSAType), allocatable :: ts_sas(:) !< saved structarrays for deferred TS linking
    type(ModflowInputType) :: mf6_input !< description of input
    type(NCPackageVarsType), pointer :: nc_vars => null()
    character(len=LINELENGTH) :: filename !< name of ascii input file
    character(len=LINELENGTH), dimension(:), allocatable :: block_tags !< read block tags
    integer(I4B) :: itag0 = 0 !< block_tags size when the current block was found
    character(len=LINELENGTH), dimension(:), allocatable :: skipped_blocks !< not read
    logical(LGP) :: ts_active !< is timeseries active
    logical(LGP) :: export !< is array export active
    logical(LGP) :: readasarrays
    logical(LGP) :: readarraygrid
    integer(I4B) :: inamedbound
    integer(I4B) :: iauxiliary
    integer(I4B) :: iout !< inunit for list log
    integer(I4B) :: rs_handle = 0 !< Rust loader handle, 0 when not in use
    logical(LGP) :: rs_strict = .false. !< a file the Rust loader rejects is an error
    logical(LGP) :: rs_keep = .false. !< keep the Rust loader for period blocks
    integer(I4B) :: iblock_inst = 0 !< number of instances read of a repeated block
  contains
    procedure :: load
    procedure :: init
    procedure :: load_block
    procedure, private :: check_unread_block
    procedure :: finalize
    procedure :: parse_block
    procedure :: block_post_process
    procedure :: parse_io_tag
    procedure :: parse_record_tag
    procedure :: untagged_record
    procedure :: record_requires_member
    procedure :: check_repeated_tag
    procedure :: parse_untagged_record
    procedure :: load_untagged_value
    procedure :: load_tag
    procedure :: parse_block_header
    procedure :: load_header_value
    procedure :: block_index_dfn
    procedure :: parse_structarray_block
    procedure :: save_ts_sa
    procedure :: ts_sa_count
    procedure :: get_ts_sa
    procedure :: alloc_tslink
    procedure :: cleanup
    procedure :: rs_open
    procedure :: load_rs_block
    procedure :: load_rs_items
    procedure :: load_rs_item
    procedure :: load_rs_array
    procedure :: load_rs_list
    procedure :: load_rs_columns
    procedure :: load_rs_keystring
    procedure :: rs_keystring
    procedure :: load_rs_column
    procedure :: rs_period
    procedure :: rs_next_item
    procedure :: rs_ints
    procedure :: rs_dbls
    procedure :: rs_str
    procedure :: rs_close
  end type LoadMf6FileType

contains

  !> @brief load all static input blocks
  !!
  !! Invoke this routine to load all static input blocks
  !! in single call.
  !!
  !<
  subroutine load(this, parser, mf6_input, nc_vars, filename, iout)
    class(LoadMf6FileType) :: this
    type(BlockParserType), target, intent(inout) :: parser
    type(ModflowInputType), intent(in) :: mf6_input
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: filename
    integer(I4B), intent(in) :: iout
    integer(I4B) :: iblk, iperblock

    ! initialize static load
    call this%init(parser, mf6_input, filename, iout)

    ! set netcdf vars
    this%nc_vars => nc_vars

    ! process blocks
    allocate (this%skipped_blocks(0))
    iperblock = period_block_index(this%mf6_input)
    do iblk = 1, size(this%mf6_input%block_dfns)
      ! don't load dynamic input data
      if (iblk == iperblock) exit
      ! load the block
      call this%load_block(iblk)
    end do

    ! check unread blocks; the period reader checks files with PERIOD blocks
    if (iperblock == 0) call this%check_unread_block()
    deallocate (this%skipped_blocks)

    ! finalize static load
    call this%finalize()
  end subroutine load

  !> @brief check the blocks after the last block read
  !!
  !! Reading stops at a block that is unknown, out of order or repeated. A
  !! defined block left unread is an error, since its input would be lost.
  !! Otherwise the first unknown block, such as an obsolete XMD block at
  !! the end of an IMS file, gives a warning. As in the parser, only BEGIN
  !! lines are read outside a block. A block without a name or a matching
  !! END is an error. Blocks skipped by design (DISU VERTICES without
  !! NVERT) are not counted, and definitions without named blocks are not
  !! checked.
  !<
  subroutine check_unread_block(this)
    use SimModule, only: store_warning
    class(LoadMf6FileType) :: this
    character(len=:), allocatable :: line
    character(len=LINELENGTH) :: key, name, blockname, first, blocks
    character(len=6) :: more
    logical(LGP) :: defined, lost
    integer(I4B) :: ierr, iblk, iu, lloc, istart, istop, ival, nextra
    real(DP) :: rval

    if (all(this%mf6_input%block_dfns(:)%blockname == '')) return

    ! read only the BEGIN and END lines of the remaining blocks
    iu = this%parser%GetUnit()
    blockname = ''
    first = ''
    lost = .false.
    nextra = 0
    do
      call this%parser%line_reader%rdcom(iu, this%iout, line, ierr)
      if (ierr < 0) exit
      lloc = 1
      call urword(line, lloc, istart, istop, 1, ival, rval, this%iout, iu)
      key = line(istart:istop)
      if (key /= 'BEGIN' .and. key /= 'END') cycle
      call urword(line, lloc, istart, istop, 1, ival, rval, this%iout, iu)
      name = line(istart:istop)
      if (key == 'BEGIN' .and. blockname == '') then
        if (name == '') then
          call store_error('Block name missing in file.')
          call this%parser%StoreErrorUnit()
        end if
        blockname = name
        if (any(this%skipped_blocks == name)) cycle
        if (first == '') first = name
        nextra = nextra + 1
        if (any(this%mf6_input%block_dfns(:)%blockname == name)) lost = .true.
      else if (key == 'END' .and. blockname == '') then
        cycle
      else if (key == 'END' .and. name == blockname) then
        blockname = ''
      else
        exit
      end if
    end do

    if (blockname /= '') then
      write (errmsg, '(5a)') 'Block "', trim(blockname), &
        '" is not closed by "END ', trim(blockname), '".'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    if (first == '') return

    ! list the blocks of this input file
    defined = .false.
    blocks = ''
    do iblk = 1, size(this%mf6_input%block_dfns)
      associate (dfn_name => this%mf6_input%block_dfns(iblk)%blockname)
        if (first == dfn_name) defined = .true.
        if (iblk > 1) blocks = trim(blocks)//','
        blocks = trim(blocks)//' '//trim(dfn_name)
      end associate
    end do

    if (lost) then
      if (defined) then
        write (errmsg, '(5a)') 'Block "', trim(first), &
          '" is out of order, repeated, or not expected here. Blocks are &
          &read in the order:', trim(blocks), '.'
      else
        write (errmsg, '(5a)') 'Unknown block "', trim(first), &
          '". Blocks for this input file, in order:', trim(blocks), '.'
      end if
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    else
      if (nextra == 1) then
        write (warnmsg, '(7a)') 'Unknown block "', trim(first), &
          '" in file "', trim(this%filename), '" is not read. Blocks for &
          &this input file, in order:', trim(blocks), '.'
      else
        more = 'blocks'
        if (nextra == 2) more = 'block'
        write (warnmsg, '(3a,i0,7a)') 'Unknown block "', trim(first), &
          '" and ', nextra - 1, ' more ', trim(more), ' after it in file "', &
          trim(this%filename), '" are not read. Blocks for this input &
          &file, in order:', trim(blocks), '.'
      end if
      call store_warning(warnmsg)
    end if
  end subroutine check_unread_block

  !> @brief init
  !!
  !! init / finalize are only used when load_block() will be called
  !!
  !<
  subroutine init(this, parser, mf6_input, filename, iout)
    class(LoadMf6FileType) :: this
    type(BlockParserType), target, intent(inout) :: parser
    type(ModflowInputType), intent(in) :: mf6_input
    character(len=*), intent(in) :: filename
    integer(I4B), intent(in) :: iout
    integer(I4B) :: isize

    this%parser => parser
    this%mf6_input = mf6_input
    this%filename = filename
    this%ts_active = .false.
    this%export = .false.
    this%readasarrays = .false.
    this%readarraygrid = .false.
    this%inamedbound = 0
    this%iauxiliary = 0
    this%iout = iout

    call get_isize('MODEL_SHAPE', mf6_input%component_mempath, isize)
    if (isize > 0) then
      call mem_setptr(this%mshape, 'MODEL_SHAPE', mf6_input%component_mempath)
    end if

    ! init ts stuctarray list
    allocate (this%ts_sas(0))

    ! read the file with the Rust loader
    call this%rs_open()

    ! log lst file header
    call idm_log_header(this%mf6_input%component_name, &
                        this%mf6_input%subcomponent_name, this%iout)
  end subroutine init

  !> @brief load a single block
  !!
  !! Assumed in order load of single (next) block. If a
  !! StructArray object is allocated to load this block
  !! it persists until this routine (or finalize) is
  !! called again.
  !!
  !<
  subroutine load_block(this, iblk)
    use StructArrayModule, only: destructStructArray
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk

    ! reset structarray if it was created for previous block
    if (associated(this%structarray)) then
      ! destroy the structured array reader
      call destructStructArray(this%structarray)
    end if

    allocate (this%block_tags(0))
    ! load the block
    call this%parse_block(iblk, .false.)
    ! post process block
    call this%block_post_process(iblk)
    ! cleanup
    deallocate (this%block_tags)
  end subroutine load_block

  !> @brief finalize
  !!
  !! init / finalize are only used when load_block() will be called
  !!
  !<
  subroutine finalize(this)
    use StructArrayModule, only: destructStructArray
    class(LoadMf6FileType) :: this
    ! cleanup
    if (associated(this%structarray)) then
      ! destroy the structured array reader
      call destructStructArray(this%structarray)
    end if
    ! release the Rust loader unless period blocks are read from it
    if (this%rs_handle > 0 .and. .not. this%rs_keep) then
      call idm_rs_close(this%rs_handle)
      this%rs_handle = 0
    end if
    ! close logging block
    call idm_log_close(this%mf6_input%component_name, &
                       this%mf6_input%subcomponent_name, this%iout)
  end subroutine finalize

  !> @brief Post parse block handling
  !!
  !<
  subroutine block_post_process(this, iblk)
    use SourceCommonModule, only: set_model_shape
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(InputParamDefinitionType), pointer :: idt
    integer(I4B) :: iparam
    integer(I4B), pointer :: intptr

    ! update state based on read tags
    do iparam = 1, size(this%block_tags)
      select case (this%mf6_input%block_dfns(iblk)%blockname)
      case ('OPTIONS')
        if (this%block_tags(iparam) == 'AUXILIARY') then
          this%iauxiliary = 1
        else if (this%block_tags(iparam) == 'BOUNDNAMES') then
          this%inamedbound = 1
        else if (this%block_tags(iparam) == 'READASARRAYS') then
          this%readasarrays = .true.
        else if (this%block_tags(iparam) == 'READARRAYGRID') then
          this%readarraygrid = .true.
        else if (this%block_tags(iparam) == 'TS6_FILENAME') then
          this%ts_active = .true.
        else if (this%block_tags(iparam) == 'EXPORT_ARRAY_ASCII') then
          this%export = .true.
        end if
      case default
      end select
    end do

    ! update input context allocations based on dfn set and input
    select case (this%mf6_input%block_dfns(iblk)%blockname)
    case ('OPTIONS')
      ! allocate naux and set to 0 if not allocated
      do iparam = 1, size(this%mf6_input%param_dfns)
        idt => this%mf6_input%param_dfns(iparam)
        if (idt%blockname == 'OPTIONS' .and. &
            idt%tagname == 'AUXILIARY') then
          if (this%iauxiliary == 0) then
            call mem_allocate(intptr, 'NAUX', this%mf6_input%mempath)
            intptr = 0
          end if
          exit
        end if
      end do
    case ('DIMENSIONS')
      ! set model shape if discretization dimensions have been read
      if (this%mf6_input%pkgtype(1:3) == 'DIS') then
        call set_model_shape(this%mf6_input%pkgtype, this%filename, &
                             this%mf6_input%component_mempath, &
                             this%mf6_input%mempath, this%mshape)
      end if
    case default
    end select
  end subroutine block_post_process

  !> @brief parse block
  !!
  !<
  recursive subroutine parse_block(this, iblk, recursive_call)
    use ArrayHandlersModule, only: expandarray
    use MemoryTypeModule, only: MemoryType
    use MemoryManagerModule, only: get_from_memorystore
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    logical(LGP), intent(in) :: recursive_call !< true if recursive call
    logical(LGP) :: isblockfound
    logical(LGP) :: endOfBlock
    logical(LGP) :: supportOpenClose
    integer(I4B) :: ierr
    logical(LGP) :: found, required
    type(MemoryType), pointer :: mt
    character(len=LINELENGTH) :: tag
    type(InputParamDefinitionType), pointer :: idt
    integer(I4B) :: irsblk, nitems

    ! disu vertices/cell2d blocks are contingent on NVERT dimension
    if (this%mf6_input%pkgtype == 'DISU6' .or. &
        this%mf6_input%pkgtype == 'DISV1D6' .or. &
        this%mf6_input%pkgtype == 'DISV2D6') then
      if (this%mf6_input%block_dfns(iblk)%blockname == 'VERTICES' .or. &
          this%mf6_input%block_dfns(iblk)%blockname == 'CELL2D') then
        call get_from_memorystore('NVERT', this%mf6_input%mempath, mt, found, &
                                  .false.)
        if (found) found = (mt%intsclr /= 0)
        if (.not. found) then
          call expandarray(this%skipped_blocks)
          this%skipped_blocks(size(this%skipped_blocks)) = &
            this%mf6_input%block_dfns(iblk)%blockname
          return
        end if
      end if
    end if

    ! block open/close support
    supportOpenClose = (this%mf6_input%block_dfns(iblk)%blockname /= 'GRIDDATA')

    ! count instances of a repeated block
    if (.not. recursive_call) this%iblock_inst = 0

    ! parser search for block
    required = this%mf6_input%block_dfns(iblk)%required .and. .not. recursive_call
    call this%parser%GetBlock(this%mf6_input%block_dfns(iblk)%blockname, &
                              isblockfound, ierr, &
                              supportOpenClose=supportOpenClose, &
                              blockRequired=required)
    ! process block
    if (isblockfound) then
      ! tags read before this block instance may be read again
      this%itag0 = size(this%block_tags)
      ! read the header of a repeated block
      if (this%mf6_input%block_dfns(iblk)%block_variable_tag /= '') then
        this%iblock_inst = this%iblock_inst + 1
        call this%parse_block_header(iblk)
      end if
      if (this%mf6_input%block_dfns(iblk)%aggregate) then
        ! process block recarray type, set of variable 1d/2d types
        call this%parse_structarray_block(iblk)
      else
        ! load the block from the Rust loader if it read it
        irsblk = 0
        if (this%rs_handle > 0) then
          irsblk = idm_rs_block(this%rs_handle, &
                                trim(this%mf6_input%block_dfns(iblk)%blockname) &
                                //c_null_char, nitems)
        end if
        if (irsblk > 0) then
          call this%load_rs_block(iblk, irsblk, nitems)
        else
          do
            ! process each line in block
            call this%parser%GetNextLine(endOfBlock)
            if (endOfBlock) exit
            ! process line as tag(s)
            call this%parser%GetStringCaps(tag)
            idt => get_param_definition_type( &
                   this%mf6_input%param_dfns, &
                   this%mf6_input%component_type, &
                   this%mf6_input%subcomponent_type, &
                   this%mf6_input%block_dfns(iblk)%blockname, &
                   tag, this%filename)
            if (idt%in_record) then
              call this%parse_record_tag(iblk, idt, .false.)
            else
              call this%load_tag(idt)
            end if
          end do
        end if
      end if
    end if

    ! recurse if block is reloadable and was just read
    if (this%mf6_input%block_dfns(iblk)%block_variable) then
      if (isblockfound) then
        call this%parse_block(iblk, .true.)
      end if
    end if
  end subroutine parse_block

  subroutine parse_io_tag(this, iblk, pkgtype, which, tag)
    use ArrayHandlersModule, only: expandarray
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    character(len=*), intent(in) :: pkgtype
    character(len=*), intent(in) :: which
    character(len=*), intent(in) :: tag
    type(InputParamDefinitionType), pointer :: idt !< input data type object describing this record
    ! matches, read and load file name
    idt => &
      get_param_definition_type(this%mf6_input%param_dfns, &
                                this%mf6_input%component_type, &
                                this%mf6_input%subcomponent_type, &
                                this%mf6_input%block_dfns(iblk)%blockname, &
                                tag, this%filename)
    ! a FILEIN tag may be repeated to read several files
    if (which /= 'FILEIN') call this%check_repeated_tag(idt)
    ! load io tag
    call load_io_tag(this%parser, idt, this%mf6_input%mempath, which, this%iout)
    call expandarray(this%block_tags)
    this%block_tags(size(this%block_tags)) = trim(idt%tagname)
  end subroutine parse_io_tag

  recursive subroutine parse_record_tag(this, iblk, inidt, recursive_call)
    use DefinitionSelectModule, only: split_record_dfn_tag1, &
                                      split_record_dfn_tag2, &
                                      idt_datatype
    use LoadContextModule, only: check_developmode_param
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(InputParamDefinitionType), pointer, intent(in) :: inidt
    logical(LGP), intent(in) :: recursive_call !< true if recursive call
    type(InputParamDefinitionType), pointer :: idt
    character(len=40), dimension(:), allocatable :: words
    integer(I4B) :: n, istart, nwords
    character(len=LINELENGTH) :: tag

    nullify (idt)
    istart = 1

    if (recursive_call) then
      call split_record_dfn_tag1(this%mf6_input%param_dfns, &
                                 this%mf6_input%component_type, &
                                 this%mf6_input%subcomponent_type, &
                                 inidt%tagname, nwords, words)
      call this%load_tag(inidt)
      istart = 3
    else if (this%untagged_record(inidt, nwords, words)) then
      ! a record with untagged members is read in member order
      call this%parse_untagged_record(iblk, inidt, nwords, words)
      deallocate (words)
      return
    else
      call this%parser%GetStringCaps(tag)
      if (tag /= '') then
        call split_record_dfn_tag2(this%mf6_input%param_dfns, &
                                   this%mf6_input%component_type, &
                                   this%mf6_input%subcomponent_type, &
                                   inidt%tagname, tag, nwords, words)
        if (nwords == 4 .and. &
            (tag == 'FILEIN' .or. &
             tag == 'FILEOUT')) then
          call check_developmode_param(inidt, this%filename)
          call this%parse_io_tag(iblk, words(2), words(3), words(4))
          nwords = 0
        else
          idt => get_param_definition_type( &
                 this%mf6_input%param_dfns, &
                 this%mf6_input%component_type, &
                 this%mf6_input%subcomponent_type, &
                 this%mf6_input%block_dfns(iblk)%blockname, &
                 tag, this%filename)
          ! avoid namespace collisions (CIM)
          if (tag /= 'PRINT_FORMAT') call this%load_tag(inidt)
          call this%load_tag(idt)
          istart = 4
        end if
      else
        if (this%record_requires_member(inidt)) then
          write (errmsg, '(5a)') &
            '"', trim(this%mf6_input%block_dfns(iblk)%blockname), &
            '" block input record that includes keyword "', &
            trim(inidt%tagname), '" is not properly formed.'
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        call this%load_tag(inidt)
        nwords = 0
      end if
    end if

    if (istart > 1 .and. nwords == 0) then
      write (errmsg, '(5a)') &
        '"', trim(this%mf6_input%block_dfns(iblk)%blockname), &
        '" block input record that includes keyword "', trim(inidt%tagname), &
        '" is not properly formed.'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if

    do n = istart, nwords
      idt => get_param_definition_type( &
             this%mf6_input%param_dfns, &
             this%mf6_input%component_type, &
             this%mf6_input%subcomponent_type, &
             this%mf6_input%block_dfns(iblk)%blockname, &
             words(n), this%filename)
      if (idt_datatype(idt) == 'RECORD') then
        call this%parser%GetStringCaps(tag)
        idt => get_param_definition_type( &
               this%mf6_input%param_dfns, &
               this%mf6_input%component_type, &
               this%mf6_input%subcomponent_type, &
               this%mf6_input%block_dfns(iblk)%blockname, &
               tag, this%filename)
        call this%parse_record_tag(iblk, idt, .true.)
        exit
      else
        if (idt%tagname /= 'FORMAT') then
          call this%parser%GetStringCaps(tag)
          if (tag == '') then
            exit
          else if (idt%tagname /= tag) then
            write (errmsg, '(5a)') 'Expecting record input tag "', &
              trim(idt%tagname), '" but instead found "', trim(tag), '".'
            call store_error(errmsg)
            call this%parser%StoreErrorUnit()
          end if
        end if
        call this%load_tag(idt)
      end if
    end do

    if (allocated(words)) deallocate (words)
  end subroutine parse_record_tag

  !> @brief Check for a record read in member order
  !!
  !! A record is read in member order when it is the only record that
  !! starts with the input tag, and either that tag carries a value or the
  !! next member is untagged (e.g. INNER_RCLOSE 0.1 STRICT, or NO_PTC ALL).
  !! The record members are returned in words.
  !<
  function untagged_record(this, inidt, nwords, words) result(untagged)
    use DefinitionSelectModule, only: idt_datatype
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: inidt !< first record member
    integer(I4B), intent(inout) :: nwords !< number of record words
    character(len=40), dimension(:), allocatable, intent(inout) :: words !< record words
    logical(LGP) :: untagged
    type(InputParamDefinitionType), pointer :: idt
    character(len=40), dimension(:), allocatable :: rwords
    character(len=:), allocatable :: parse_str
    integer(I4B) :: i, nrwords, nmatch

    untagged = .false.
    nmatch = 0
    nwords = 0

    ! find the records in this block that start with the input tag
    do i = 1, size(this%mf6_input%param_dfns)
      idt => this%mf6_input%param_dfns(i)
      if (idt_datatype(idt) /= 'RECORD') cycle
      if (idt%blockname /= inidt%blockname) cycle
      ! a record nested in another record is read by its parent
      if (idt%in_record) cycle
      parse_str = trim(idt%datatype)//' '
      call parseline(parse_str, nrwords, rwords)
      if (nrwords < 3) cycle
      if (rwords(2) /= inidt%tagname) cycle
      nmatch = nmatch + 1
      nwords = nrwords
      words = rwords
    end do

    if (nmatch == 1) then
      if (inidt%datatype /= 'KEYWORD') then
        untagged = .true.
      else
        idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                         this%mf6_input%component_type, &
                                         this%mf6_input%subcomponent_type, &
                                         inidt%blockname, words(3), &
                                         this%filename)
        untagged = .not. idt%tagged
      end if
    end if

    if (.not. untagged) then
      nwords = 0
      if (allocated(words)) deallocate (words)
    end if
    if (allocated(rwords)) deallocate (rwords)
  end function untagged_record

  !> @brief Check if a record keyword must be followed by more input
  !!
  !! True when every record that starts with the keyword has a required
  !! second member, e.g. CSV_OUTER_OUTPUT FILEOUT followed by a file name.
  !<
  function record_requires_member(this, inidt) result(requires)
    use DefinitionSelectModule, only: idt_datatype
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: inidt !< record keyword
    logical(LGP) :: requires
    type(InputParamDefinitionType), pointer :: idt
    character(len=40), dimension(:), allocatable :: rwords
    character(len=:), allocatable :: parse_str
    integer(I4B) :: i, nrwords, nmatch

    requires = .true.
    nmatch = 0
    do i = 1, size(this%mf6_input%param_dfns)
      idt => this%mf6_input%param_dfns(i)
      if (idt_datatype(idt) /= 'RECORD') cycle
      if (idt%blockname /= inidt%blockname) cycle
      parse_str = trim(idt%datatype)//' '
      call parseline(parse_str, nrwords, rwords)
      if (nrwords < 3) cycle
      if (rwords(2) /= inidt%tagname) cycle
      nmatch = nmatch + 1
      idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                       this%mf6_input%component_type, &
                                       this%mf6_input%subcomponent_type, &
                                       inidt%blockname, rwords(3), &
                                       this%filename)
      if (.not. idt%required) requires = .false.
    end do
    if (nmatch == 0) requires = .false.
    if (allocated(rwords)) deallocate (rwords)
  end function record_requires_member

  !> @brief Warn about an input tag read twice in a block
  !<
  subroutine check_repeated_tag(this, idt)
    use SimModule, only: store_warning
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: idt !< parameter definition
    integer(I4B) :: i

    do i = this%itag0 + 1, size(this%block_tags)
      if (this%block_tags(i) == idt%tagname) then
        write (warnmsg, '(7a)') &
          'Input tag "', trim(idt%tagname), '" is repeated in block "', &
          trim(idt%blockname), '" of file "', trim(this%filename), &
          '". Remove the repeated entry.'
        call store_warning(warnmsg)
        exit
      end if
    end do
  end subroutine check_repeated_tag

  !> @brief Read a record in member order
  !!
  !! The first member has already been matched. A tagged member must be
  !! preceded by its tag name. An optional member may end the record.
  !<
  subroutine parse_untagged_record(this, iblk, inidt, nwords, words)
    use DefinitionSelectModule, only: idt_datatype
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(InputParamDefinitionType), pointer, intent(in) :: inidt !< first record member
    integer(I4B), intent(in) :: nwords !< number of record words
    character(len=40), dimension(:), intent(in) :: words !< record words
    type(InputParamDefinitionType), pointer :: idt
    character(len=LINELENGTH) :: token
    integer(I4B) :: n

    ! load the first member, including its value
    call this%load_tag(inidt)

    do n = 3, nwords
      idt => get_param_definition_type( &
             this%mf6_input%param_dfns, &
             this%mf6_input%component_type, &
             this%mf6_input%subcomponent_type, &
             this%mf6_input%block_dfns(iblk)%blockname, &
             words(n), this%filename)
      if (idt_datatype(idt) == 'RECORD') then
        write (errmsg, '(3a)') &
          'Internal IDM error: nested record "', trim(idt%tagname), &
          '" in an untagged record is not supported.'
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      else if (idt%tagged) then
        call this%parser%GetStringCaps(token)
        if (token == '') then
          if (idt%required) then
            write (errmsg, '(5a)') &
              'Input record "', trim(inidt%tagname), &
              '" is missing tag "', trim(idt%tagname), '".'
            call store_error(errmsg)
            call this%parser%StoreErrorUnit()
          end if
          exit
        else if (token /= idt%tagname) then
          write (errmsg, '(5a)') 'Expecting record input tag "', &
            trim(idt%tagname), '" but instead found "', trim(token), '".'
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        call this%load_tag(idt)
      else if (idt%required) then
        call this%load_tag(idt)
      else
        ! an optional untagged value may be left out at the end
        call this%parser%GetString(token, (.not. idt%preserve_case))
        if (token == '') exit
        call this%load_untagged_value(idt, token)
      end if
    end do
  end subroutine parse_untagged_record

  !> @brief Load an untagged value already read from the input line
  !<
  subroutine load_untagged_value(this, idt, token)
    use ArrayHandlersModule, only: expandarray
    use LoadContextModule, only: check_developmode_param
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: idt !< parameter definition
    character(len=*), intent(in) :: token !< value read from the input line
    character(len=LINELENGTH), pointer :: cstr
    integer(I4B), pointer :: intvar
    real(DP), pointer :: dblvar
    character(len=LINELENGTH) :: line
    integer(I4B) :: icol, istart, istop, ival
    real(DP) :: rval

    call check_developmode_param(idt, this%filename)
    call this%check_repeated_tag(idt)

    ! convert numbers as the block parser does
    line = token
    icol = 1
    ival = 0
    rval = DZERO
    select case (idt%datatype)
    case ('STRING')
      call mem_allocate(cstr, LINELENGTH, idt%mf6varname, &
                        this%mf6_input%mempath)
      cstr = token
      call idm_log_var(cstr, idt%tagname, this%mf6_input%mempath, this%iout)
    case ('INTEGER')
      call mem_allocate(intvar, idt%mf6varname, this%mf6_input%mempath)
      call urword(line, icol, istart, istop, 2, ival, rval, this%iout, &
                  this%parser%GetUnit())
      intvar = ival
      call idm_log_var(intvar, idt%tagname, this%mf6_input%mempath, &
                       idt%datatype, this%iout)
    case ('DOUBLE')
      call mem_allocate(dblvar, idt%mf6varname, this%mf6_input%mempath)
      call urword(line, icol, istart, istop, 3, ival, rval, this%iout, &
                  this%parser%GetUnit())
      dblvar = rval
      call idm_log_var(dblvar, idt%tagname, this%mf6_input%mempath, this%iout)
    case default
      write (errmsg, '(3a)') &
        'Internal IDM error: untagged value type not supported for "', &
        trim(idt%tagname), '".'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end select

    call expandarray(this%block_tags)
    this%block_tags(size(this%block_tags)) = trim(idt%tagname)
  end subroutine load_untagged_value

  !> @brief load input keyword
  !! Load input associated with tag key into the memory manager.
  !<
  subroutine load_tag(this, idt)
    use ArrayHandlersModule, only: expandarray
    use LoadContextModule, only: check_developmode_param
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: idt !< input data type object describing this record

    call check_developmode_param(idt, this%filename)
    call this%check_repeated_tag(idt)

    ! allocate and load data type
    select case (idt%datatype)
    case ('KEYWORD')
      call load_keyword_type(this%parser, idt, this%mf6_input%mempath, this%iout)
    case ('STRING')
      if (idt%shape == 'NAUX') then
        call load_auxvar_names(this%parser, idt, this%mf6_input%mempath, &
                               this%iout)
      else
        call load_string_type(this%parser, idt, this%mf6_input%mempath, this%iout)
      end if
    case ('INTEGER')
      call load_integer_type(this%parser, idt, this%mf6_input%mempath, this%iout)
    case ('INTEGER1D')
      call load_integer1d_type(this%parser, idt, this%mf6_input, this%mshape, &
                               this%export, this%nc_vars, this%filename, &
                               this%iout)
    case ('INTEGER2D')
      call load_integer2d_type(this%parser, idt, this%mf6_input, this%mshape, &
                               this%export, this%nc_vars, this%filename, &
                               this%iout)
    case ('INTEGER3D')
      call load_integer3d_type(this%parser, idt, this%mf6_input, this%mshape, &
                               this%export, this%nc_vars, this%filename, &
                               this%iout)
    case ('DOUBLE')
      call load_double_type(this%parser, idt, this%mf6_input%mempath, this%iout)
    case ('DOUBLE1D')
      call load_double1d_type(this%parser, idt, this%mf6_input, this%mshape, &
                              this%export, this%nc_vars, this%filename, this%iout)
    case ('DOUBLE2D')
      call load_double2d_type(this%parser, idt, this%mf6_input, this%mshape, &
                              this%export, this%nc_vars, this%filename, this%iout)
    case ('DOUBLE3D')
      call load_double3d_type(this%parser, idt, this%mf6_input, this%mshape, &
                              this%export, this%nc_vars, this%filename, this%iout)
    case default
      write (errmsg, '(a,a)') 'Failure reading data for tag: ', trim(idt%tagname)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end select

    call expandarray(this%block_tags)
    this%block_tags(size(this%block_tags)) = trim(idt%tagname)
  end subroutine load_tag

  !> @brief parse the header of a repeated block
  !!
  !! The values after the block name on the BEGIN line are defined by the
  !! block variable param, a single value or a record. Each value is
  !! appended to a 1d array with one entry per block instance. As in the
  !! legacy readers, text after the values is ignored.
  !<
  subroutine parse_block_header(this, iblk)
    use DefinitionSelectModule, only: idt_parse_rectype
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(InputParamDefinitionType), pointer :: idt, member_idt
    character(len=LINELENGTH), dimension(:), allocatable :: members
    integer(I4B) :: nmember, n

    idt => &
      get_param_definition_type(this%mf6_input%param_dfns, &
                                this%mf6_input%component_type, &
                                this%mf6_input%subcomponent_type, &
                                this%mf6_input%block_dfns(iblk)%blockname, &
                                this%mf6_input%block_dfns(iblk)% &
                                block_variable_tag, this%filename)

    if (idt%datatype(1:6) == 'RECORD') then
      call idt_parse_rectype(idt, members, nmember)
      do n = 1, nmember
        member_idt => &
          get_param_definition_type(this%mf6_input%param_dfns, &
                                    this%mf6_input%component_type, &
                                    this%mf6_input%subcomponent_type, &
                                    this%mf6_input%block_dfns(iblk)%blockname, &
                                    members(n), this%filename)
        call this%load_header_value(member_idt)
      end do
    else
      call this%load_header_value(idt)
    end if
  end subroutine parse_block_header

  !> @brief read one block header value and append it to its array
  !!
  !! A required keyword must be present and is not stored; an optional
  !! keyword is stored as 1 if present and 0 otherwise.
  !<
  subroutine load_header_value(this, idt)
    use MemoryManagerModule, only: mem_reallocate
    use CharacterStringModule, only: CharacterStringType
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: idt
    integer(I4B), dimension(:), pointer, contiguous :: int1d
    real(DP), dimension(:), pointer, contiguous :: dbl1d
    type(CharacterStringType), dimension(:), pointer, contiguous :: charstr1d
    character(len=LINELENGTH) :: str
    integer(I4B) :: isize, ival
    real(DP) :: dval

    select case (idt%datatype)
    case ('KEYWORD')
      call this%parser%GetStringCaps(str)
      ival = 0
      if (str == idt%tagname) then
        ival = 1
      else if (idt%required) then
        write (errmsg, '(5a)') 'Expected "', trim(idt%tagname), &
          '" in block header, found "', trim(str), '".'
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      end if
      ! a required keyword carries no value
      if (idt%required) return
    case ('STRING')
      call this%parser%GetString(str, (.not. idt%preserve_case))
      if (str == '' .and. idt%required) then
        write (errmsg, '(3a)') 'Expected "', trim(idt%tagname), &
          '" in block header.'
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      end if
    case ('INTEGER')
      ival = this%parser%GetInteger()
    case ('DOUBLE')
      dval = this%parser%GetDouble()
    case default
      write (errmsg, '(3a)') 'IDM unsupported block header type "', &
        trim(idt%datatype), '".'
      call store_error(errmsg, terminate=.true.)
    end select

    ! append the value, one entry per block instance
    call get_isize(idt%mf6varname, this%mf6_input%mempath, isize)
    select case (idt%datatype)
    case ('KEYWORD', 'INTEGER')
      if (isize < 0) then
        call mem_allocate(int1d, 1, idt%mf6varname, this%mf6_input%mempath)
      else
        call mem_setptr(int1d, idt%mf6varname, this%mf6_input%mempath)
        call mem_reallocate(int1d, isize + 1, idt%mf6varname, &
                            this%mf6_input%mempath)
      end if
      int1d(size(int1d)) = ival
    case ('DOUBLE')
      if (isize < 0) then
        call mem_allocate(dbl1d, 1, idt%mf6varname, this%mf6_input%mempath)
      else
        call mem_setptr(dbl1d, idt%mf6varname, this%mf6_input%mempath)
        call mem_reallocate(dbl1d, isize + 1, idt%mf6varname, &
                            this%mf6_input%mempath)
      end if
      dbl1d(size(dbl1d)) = dval
    case ('STRING')
      if (isize < 0) then
        call mem_allocate(charstr1d, LINELENGTH, 1, idt%mf6varname, &
                          this%mf6_input%mempath)
      else
        call mem_setptr(charstr1d, idt%mf6varname, this%mf6_input%mempath)
        call mem_reallocate(charstr1d, LINELENGTH, isize + 1, &
                            idt%mf6varname, this%mf6_input%mempath)
      end if
      charstr1d(size(charstr1d)) = str
    end select
  end subroutine load_header_value

  function block_index_dfn(this, iblk) result(idt)
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(InputParamDefinitionType) :: idt !< input data type object describing this record
    character(len=LENVARNAME) :: varname
    integer(I4B) :: ilen
    character(len=3) :: block_suffix = 'NUM'

    ! assign first column as the block number
    ilen = len_trim(this%mf6_input%block_dfns(iblk)%blockname)

    if (ilen > (LENVARNAME - len(block_suffix))) then
      varname = &
        this%mf6_input%block_dfns(iblk)% &
        blockname(1:(LENVARNAME - len(block_suffix)))//block_suffix
    else
      varname = trim(this%mf6_input%block_dfns(iblk)%blockname)//block_suffix
    end if

    idt%component_type = trim(this%mf6_input%component_type)
    idt%subcomponent_type = trim(this%mf6_input%subcomponent_type)
    idt%blockname = trim(this%mf6_input%block_dfns(iblk)%blockname)
    idt%tagname = varname
    idt%mf6varname = varname
    idt%datatype = 'INTEGER'
  end function block_index_dfn

  !> @brief parse a structured array record into memory manager
  !!
  !! A structarray is similar to a numpy recarray.  It it used to
  !! load a list of data in which each column in the list may be a
  !! different type.  Each column in the list is stored as a 1d
  !! vector.
  !!
  !<
  subroutine parse_structarray_block(this, iblk)
    use StructArrayModule, only: StructArrayType, constructStructArray, &
                                 destructStructArray
    use LoadContextModule, only: LoadContextType, is_feature_keystring
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(LoadContextType) :: ctx
    character(len=LINELENGTH), dimension(:), allocatable :: param_names
    type(InputParamDefinitionType), pointer :: idt !< input data type object describing this record
    type(InputParamDefinitionType), pointer :: shape_idt
    type(InputParamDefinitionType), target :: blockvar_idt
    integer(I4B) :: blocknum
    integer(I4B), pointer :: nrow
    integer(I4B), dimension(:), pointer, contiguous :: int1d
    integer(I4B) :: nrows, nrowsread
    integer(I4B) :: mem_rank, isize
    integer(I4B) :: ibinary, oc_inunit
    integer(I4B) :: icol, iparam
    integer(I4B) :: ncol, nparam
    logical(LGP) :: shape_found
    logical(LGP) :: is_sum_shape
    character(len=LINELENGTH) :: shape_name
    integer(I4B), pointer :: pkgdata_maxbound
    integer(I4B) :: irsblk, nitems, nrsrow, nstrs
    character(len=LINELENGTH) :: rsname

    nrows = -1

    ! initialize load context
    call ctx%init(this%mf6_input, blockname= &
                  this%mf6_input%block_dfns(iblk)%blockname)
    ! set in-scope params directly from context
    param_names = ctx%params
    nparam = size(ctx%params)
    call ctx%check_developmode(this%filename)
    ! set input definition for this block
    idt => &
      get_aggregate_definition_type(this%mf6_input%aggregate_dfns, &
                                    this%mf6_input%component_type, &
                                    this%mf6_input%subcomponent_type, &
                                    this%mf6_input%block_dfns(iblk)%blockname)
    ! rows of a repeated block store the block's instance number
    if (this%mf6_input%block_dfns(iblk)%block_variable_tag /= '') then
      blocknum = this%iblock_inst
    else
      blocknum = 0
    end if

    ! set ncol
    ncol = nparam
    ! add col if block is reloadable
    if (blocknum > 0) ncol = ncol + 1
    ! use shape to set the max num of rows
    if (idt%shape /= '') then
      ! "SUM(name)" means total rows = sum of a per-feature array (e.g.
      ! LAK's CONNECTIONDATA: NLAKECONN summed across all lakes); this
      ! notation is declared explicitly in the dfn, not inferred
      is_sum_shape = .false.
      shape_name = idt%shape
      if (idt%shape(1:4) == 'SUM(') then
        is_sum_shape = .true.
        shape_name = idt%shape(5:len_trim(idt%shape) - 1)
      end if
      shape_idt => &
        get_param_definition_type(this%mf6_input%param_dfns, &
                                  this%mf6_input%component_type, &
                                  this%mf6_input%subcomponent_type, &
                                  'DIMENSIONS', shape_name, this%filename, &
                                  found=shape_found)
      if (.not. shape_found) then
        ! also allow a per-row PACKAGEDATA field (e.g. LAK's NLAKECONN)
        shape_idt => &
          get_param_definition_type(this%mf6_input%param_dfns, &
                                    this%mf6_input%component_type, &
                                    this%mf6_input%subcomponent_type, &
                                    'PACKAGEDATA', shape_name, this%filename, &
                                    found=shape_found)
      end if
      if (shape_found) then
        call get_isize(shape_idt%mf6varname, this%mf6_input%mempath, isize)
        if (isize < 0) then
          if (shape_idt%required) then
            write (errmsg, '(3a)') 'Required dimension "', &
              trim(shape_name), '" not found.'
            call store_error(errmsg)
            call this%parser%StoreErrorUnit()
          end if
        else
          ! cross-check the dfn's declared SUM(...)/plain shape against the
          ! variable's actual rank, so a mismatch errors instead of
          ! silently mis-using a scalar/array pointer
          call get_mem_rank(shape_idt%mf6varname, this%mf6_input%mempath, &
                            mem_rank)
          if (is_sum_shape .and. mem_rank == 1) then
            call mem_setptr(int1d, shape_idt%mf6varname, this%mf6_input%mempath)
            nrows = sum(int1d)
            nullify (int1d)
          else if (.not. is_sum_shape .and. mem_rank == 0) then
            ! scalar shape variable (e.g. NLAKES, MAXBOUND) — use value directly
            call mem_setptr(nrow, shape_idt%mf6varname, this%mf6_input%mempath)
            nrows = nrow
          else
            write (errmsg, '(5a)') 'Shape variable "', trim(shape_name), &
              '" rank does not match its declared shape "', &
              trim(idt%shape), '".'
            call store_error(errmsg)
            call this%parser%StoreErrorUnit()
          end if
          ! a negative row count from input is invalid; only a block without
          ! a given dimension uses deferred sizing. A negative sum comes from
          ! per-row counts (e.g. NLAKECONN), which the package checks itself.
          if (is_sum_shape .and. nrows < 0) then
            nrows = -1
          else if (nrows < 0) then
            write (errmsg, '(3a,i0,a)') 'Dimension "', trim(shape_name), &
              '" must not be negative (found ', nrows, ').'
            call store_error(errmsg)
            call this%parser%StoreErrorUnit()
          end if
        end if
      end if
      ! -- else: shape variable not found; nrows stays at its initial -1, so
      !    the block falls back to deferred sizing
    end if

    ! a repeated block replaces the reader of the previous instance
    if (associated(this%structarray)) then
      call destructStructArray(this%structarray)
    end if

    ! create a structured array; use a larger deferred init for blocks with no
    ! explicit shape, which include APT based advanced packages.
    if (nrows < 0) then
      this%structarray => constructStructArray(this%mf6_input, ncol, nrows, &
                                               blocknum, this%mf6_input%mempath, &
                                               this%mf6_input%component_mempath, &
                                               size_init=64)
    else
      this%structarray => constructStructArray(this%mf6_input, ncol, nrows, &
                                               blocknum, this%mf6_input%mempath, &
                                               this%mf6_input%component_mempath)
    end if
    ! create structarray vectors for each column
    do icol = 1, ncol
      ! if block is reloadable, block number is first column
      if (blocknum > 0) then
        if (icol == 1) then
          blockvar_idt = this%block_index_dfn(iblk)
          idt => blockvar_idt
          call this%structarray%mem_create_vector(icol, idt)
          ! continue as this column managed by internally SA object
          cycle
        end if
        ! set indexes (where first column is blocknum)
        iparam = icol - 1
      else
        ! set indexes (no blocknum column)
        iparam = icol
      end if
      ! set pointer to input definition for this 1d vector
      idt => &
        get_param_definition_type(this%mf6_input%param_dfns, &
                                  this%mf6_input%component_type, &
                                  this%mf6_input%subcomponent_type, &
                                  this%mf6_input%block_dfns(iblk)%blockname, &
                                  param_names(iparam), this%filename)
      ! allocate variable in memory manager
      call this%structarray%mem_create_vector(icol, idt)
    end do

    ! finish context setup after allocating vectors
    call ctx%allocate_arrays()

    ! read the block control record
    ibinary = read_control_record(this%parser, oc_inunit, this%iout)

    ! the block as read by the Rust loader; a repeating block is named with
    ! its number
    irsblk = 0
    if (this%rs_handle > 0) then
      rsname = this%mf6_input%block_dfns(iblk)%blockname
      if (blocknum > 0) then
        write (rsname, '(a,1x,i0)') trim(rsname), blocknum
      end if
      irsblk = idm_rs_block(this%rs_handle, trim(rsname)//c_null_char, nitems)
    end if

    if (ibinary == 1) then
      ! read from binary, taking the values from the Rust loader if it read
      ! no more rows than the list holds
      nrsrow = -1
      if (irsblk > 0 .and. nitems > 0 .and. &
          .not. this%structarray%deferred_shape) then
        call idm_rs_item_info(this%rs_handle, irsblk, 1, nrsrow, nstrs)
        if (nrsrow > this%structarray%nrow) nrsrow = -1
      end if
      if (nrsrow >= 0) then
        nrowsread = nrsrow
        call this%load_rs_columns(this%structarray, irsblk, nitems, nrowsread)
      else
        nrowsread = this%structarray%read_from_binary(oc_inunit, this%iout)
      end if
      call this%parser%terminateblock()
      close (oc_inunit)
    else if (irsblk > 0) then
      ! read from the Rust loader
      nrowsread = this%load_rs_list(this%structarray, irsblk, nitems)
    else
      ! read from ascii
      nrowsread = this%structarray%read_from_parser(this%parser, &
                                                    this%ts_active, &
                                                    this%iout, this%filename)
    end if

    ! set number of rows read
    if (associated(ctx%nbound)) ctx%nbound = nrowsread

    ! record which rows of time series capable columns are linked
    call this%alloc_tslink(iblk)

    ! save structarray for deferred TS linking in df() if any strlocs were stored
    if (ibinary == 0 .and. this%ts_active) call this%save_ts_sa()

    ! an advanced package's PACKAGEDATA row count is published as
    ! MAXBOUND, the feature count the PERIOD block's load context needs
    if (this%mf6_input%block_dfns(iblk)%blockname == 'PACKAGEDATA' .and. &
        is_feature_keystring(this%mf6_input) .and. ctx%is_advanced) then
      call get_isize('MAXBOUND', this%mf6_input%mempath, isize)
      if (isize < 0) then
        call mem_allocate(pkgdata_maxbound, 'MAXBOUND', this%mf6_input%mempath)
        pkgdata_maxbound = nrowsread
      end if
    end if

    ! clean up
    call ctx%destroy()
  end subroutine parse_structarray_block

  !> @brief Return number of saved static StructArrays with deferred TS strlocs
  !<
  function ts_sa_count(this) result(n)
    class(LoadMf6FileType), intent(in) :: this
    integer(I4B) :: n
    n = size(this%ts_sas)
  end function ts_sa_count

  !> @brief Return the n-th saved static StructArray pointer
  !<
  function get_ts_sa(this, n) result(sa)
    class(LoadMf6FileType), intent(in) :: this
    integer(I4B), intent(in) :: n
    type(StructArrayType), pointer :: sa
    sa => this%ts_sas(n)%sa
  end function get_ts_sa

  !> @brief load type keyword
  !<
  subroutine load_keyword_type(parser, idt, memoryPath, iout)
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    character(len=*), intent(in) :: memoryPath !< memorypath to put loaded information
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B), pointer :: intvar
    call mem_allocate(intvar, idt%mf6varname, memoryPath)
    intvar = 1
    call idm_log_var(intvar, idt%tagname, memoryPath, idt%datatype, iout)
  end subroutine load_keyword_type

  !> @brief load type string
  !<
  subroutine load_string_type(parser, idt, memoryPath, iout)
    use ConstantsModule, only: LENBIGLINE
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    character(len=*), intent(in) :: memoryPath !< memorypath to put loaded information
    integer(I4B), intent(in) :: iout !< unit number for output
    character(len=LINELENGTH), pointer :: cstr
    character(len=LENBIGLINE), pointer :: bigcstr
    integer(I4B) :: ilen
    select case (idt%shape)
    case ('LENBIGLINE')
      ilen = LENBIGLINE
      call mem_allocate(bigcstr, ilen, idt%mf6varname, memoryPath)
      call parser%GetString(bigcstr, (.not. idt%preserve_case))
      call idm_log_var(bigcstr, idt%tagname, memoryPath, iout)
    case default
      ilen = LINELENGTH
      call mem_allocate(cstr, ilen, idt%mf6varname, memoryPath)
      call parser%GetString(cstr, (.not. idt%preserve_case))
      call idm_log_var(cstr, idt%tagname, memoryPath, iout)
    end select
  end subroutine load_string_type

  !> @brief load io tag
  !<
  subroutine load_io_tag(parser, idt, memoryPath, which, iout)
    use MemoryManagerModule, only: mem_allocate, mem_reallocate
    use CharacterStringModule, only: CharacterStringType
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    character(len=*), intent(in) :: memoryPath !< memorypath to put loaded information
    character(len=*), intent(in) :: which
    integer(I4B), intent(in) :: iout !< unit number for output
    character(len=LINELENGTH) :: cstr
    type(CharacterStringType), dimension(:), pointer, contiguous :: charstr1d
    integer(I4B) :: ilen, isize, idx
    ilen = LINELENGTH
    if (which == 'FILEIN') then
      call get_isize(idt%mf6varname, memoryPath, isize)
      if (isize < 0) then
        call mem_allocate(charstr1d, ilen, 1, idt%mf6varname, memoryPath)
        idx = 1
      else
        call mem_setptr(charstr1d, idt%mf6varname, memoryPath)
        call mem_reallocate(charstr1d, ilen, isize + 1, idt%mf6varname, &
                            memoryPath)
        idx = isize + 1
      end if
      call parser%GetString(cstr, (.not. idt%preserve_case))
      charstr1d(idx) = cstr
    else if (which == 'FILEOUT') then
      call load_string_type(parser, idt, memoryPath, iout)
    end if
  end subroutine load_io_tag

  !> @brief load aux variable names
  !!
  !<
  subroutine load_auxvar_names(parser, idt, memoryPath, iout)
    use ConstantsModule, only: LENAUXNAME, LINELENGTH, LENPACKAGENAME
    use InputOutputModule, only: urdaux
    use CharacterStringModule, only: CharacterStringType
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    character(len=*), intent(in) :: memoryPath !< memorypath to put loaded information
    integer(I4B), intent(in) :: iout !< unit number for output
    character(len=:), allocatable :: line
    character(len=LENAUXNAME), dimension(:), allocatable :: caux
    integer(I4B) :: lloc
    integer(I4B) :: istart
    integer(I4B) :: istop
    integer(I4B) :: i
    character(len=LENPACKAGENAME) :: text = ''
    integer(I4B), pointer :: intvar
    type(CharacterStringType), dimension(:), &
      pointer, contiguous :: acharstr1d !< variable for allocation
    call mem_allocate(intvar, idt%shape, memoryPath)
    intvar = 0
    call parser%GetRemainingLine(line)
    lloc = 1
    call urdaux(intvar, parser%iuactive, iout, lloc, &
                istart, istop, caux, line, text)
    call mem_allocate(acharstr1d, LENAUXNAME, intvar, idt%mf6varname, memoryPath)
    do i = 1, intvar
      acharstr1d(i) = caux(i)
    end do
    deallocate (line)
    deallocate (caux)
  end subroutine load_auxvar_names

  !> @brief load type integer
  !<
  subroutine load_integer_type(parser, idt, memoryPath, iout)
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    character(len=*), intent(in) :: memoryPath !< memorypath to put loaded information
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B), pointer :: intvar
    call mem_allocate(intvar, idt%mf6varname, memoryPath)
    intvar = parser%GetInteger()
    call idm_log_var(intvar, idt%tagname, memoryPath, idt%datatype, iout)
  end subroutine load_integer_type

  !> @brief load type 1d integer
  !<
  subroutine load_integer1d_type(parser, idt, mf6_input, mshape, export, &
                                 nc_vars, input_fname, iout)
    use SourceCommonModule, only: get_shape_from_string, get_layered_shape
    use LoadNCInputModule, only: netcdf_read_array
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    type(ModflowInputType), intent(in) :: mf6_input !< description of input
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: mshape !< model shape
    logical(LGP), intent(in) :: export !< export to ascii layer files
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: input_fname !< ascii input file name
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B), dimension(:), pointer, contiguous :: int1d
    integer(I4B) :: nlay
    integer(I4B) :: nvals
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B), dimension(:), allocatable :: layer_shape
    character(len=LINELENGTH) :: keyword

    ! Check if it is a full grid sized array (NODES), otherwise use
    ! idt%shape to construct shape from variables in memoryPath
    if (idt%shape == 'NODES') then
      nvals = product(mshape)
    else
      call get_shape_from_string(idt%shape, array_shape, mf6_input%mempath)
      nvals = array_shape(1)
    end if

    ! allocate memory for the array
    call mem_allocate(int1d, nvals, idt%mf6varname, mf6_input%mempath)

    ! read keyword
    keyword = ''
    call parser%GetStringCaps(keyword)

    ! check for "NETCDF" and "LAYERED"
    if (keyword == 'NETCDF') then
      call netcdf_read_array(int1d, mshape, idt, mf6_input, nc_vars, &
                             input_fname, iout)
    else if (keyword == 'LAYERED' .and. idt%layered) then
      call get_layered_shape(mshape, nlay, layer_shape)
      call read_int1d_layered(parser, int1d, idt%mf6varname, nlay, layer_shape)
    else
      call read_int1d(parser, int1d, idt%mf6varname)
    end if

    ! log information on the loaded array to the list file
    call idm_log_var(int1d, idt%tagname, mf6_input%mempath, iout)

    ! create export file for griddata parameters if optioned
    if (export) then
      if (idt%blockname == 'GRIDDATA') then
        call idm_export(int1d, idt%tagname, mf6_input%mempath, idt%shape, iout)
      end if
    end if
  end subroutine load_integer1d_type

  !> @brief load type 2d integer
  !<
  subroutine load_integer2d_type(parser, idt, mf6_input, mshape, export, &
                                 nc_vars, input_fname, iout)
    use SourceCommonModule, only: get_shape_from_string, get_layered_shape
    use LoadNCInputModule, only: netcdf_read_array
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    type(ModflowInputType), intent(in) :: mf6_input !< description of input
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: mshape !< model shape
    logical(LGP), intent(in) :: export !< export to ascii layer files
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: input_fname !< ascii input file name
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B), dimension(:, :), pointer, contiguous :: int2d
    integer(I4B) :: nlay
    integer(I4B) :: nsize1, nsize2
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B), dimension(:), allocatable :: layer_shape
    character(len=LINELENGTH) :: keyword

    ! determine the array shape from the input data definition (idt%shape),
    ! which looks like "NCOL, NROW, NLAY"
    call get_shape_from_string(idt%shape, array_shape, mf6_input%mempath)
    nsize1 = array_shape(1)
    nsize2 = array_shape(2)

    ! create a new 3d memory managed variable
    call mem_allocate(int2d, nsize1, nsize2, idt%mf6varname, mf6_input%mempath)

    ! read keyword
    keyword = ''
    call parser%GetStringCaps(keyword)

    ! check for "NETCDF" and "LAYERED"
    if (keyword == 'NETCDF') then
      call netcdf_read_array(int2d, mshape, idt, mf6_input, nc_vars, &
                             input_fname, iout)
    else if (keyword == 'LAYERED' .and. idt%layered) then
      call get_layered_shape(mshape, nlay, layer_shape)
      call read_int2d_layered(parser, int2d, idt%mf6varname, nlay, layer_shape)
    else
      call read_int2d(parser, int2d, idt%mf6varname)
    end if

    ! log information on the loaded array to the list file
    call idm_log_var(int2d, idt%tagname, mf6_input%mempath, iout)

    ! create export file for griddata parameters if optioned
    if (export) then
      if (idt%blockname == 'GRIDDATA') then
        call idm_export(int2d, idt%tagname, mf6_input%mempath, idt%shape, iout)
      end if
    end if
  end subroutine load_integer2d_type

  !> @brief load type 3d integer
  !<
  subroutine load_integer3d_type(parser, idt, mf6_input, mshape, export, &
                                 nc_vars, input_fname, iout)
    use SourceCommonModule, only: get_shape_from_string, get_layered_shape
    use LoadNCInputModule, only: netcdf_read_array
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    type(ModflowInputType), intent(in) :: mf6_input !< description of input
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: mshape !< model shape
    logical(LGP), intent(in) :: export !< export to ascii layer files
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: input_fname !< ascii input file name
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B), dimension(:, :, :), pointer, contiguous :: int3d
    integer(I4B) :: nlay
    integer(I4B) :: nsize1, nsize2, nsize3
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B), dimension(:), allocatable :: layer_shape
    integer(I4B), dimension(:), pointer, contiguous :: int1d_ptr
    character(len=LINELENGTH) :: keyword

    ! determine the array shape from the input data definition (idt%shape),
    ! which looks like "NCOL, NROW, NLAY"
    call get_shape_from_string(idt%shape, array_shape, mf6_input%mempath)
    nsize1 = array_shape(1)
    nsize2 = array_shape(2)
    nsize3 = array_shape(3)

    ! create a new 3d memory managed variable
    call mem_allocate(int3d, nsize1, nsize2, nsize3, idt%mf6varname, &
                      mf6_input%mempath)

    ! read keyword
    keyword = ''
    call parser%GetStringCaps(keyword)

    ! check for "NETCDF" and "LAYERED"
    if (keyword == 'NETCDF') then
      call netcdf_read_array(int3d, mshape, idt, mf6_input, nc_vars, &
                             input_fname, iout)
    else if (keyword == 'LAYERED' .and. idt%layered) then
      call get_layered_shape(mshape, nlay, layer_shape)
      call read_int3d_layered(parser, int3d, idt%mf6varname, nlay, &
                              layer_shape)
    else
      int1d_ptr(1:nsize1 * nsize2 * nsize3) => int3d(:, :, :)
      call read_int1d(parser, int1d_ptr, idt%mf6varname)
    end if

    ! log information on the loaded array to the list file
    call idm_log_var(int3d, idt%tagname, mf6_input%mempath, iout)

    ! create export file for griddata parameters if optioned
    if (export) then
      if (idt%blockname == 'GRIDDATA') then
        call idm_export(int3d, idt%tagname, mf6_input%mempath, idt%shape, iout)
      end if
    end if
  end subroutine load_integer3d_type

  !> @brief load type double
  !<
  subroutine load_double_type(parser, idt, memoryPath, iout)
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    character(len=*), intent(in) :: memoryPath !< memorypath to put loaded information
    integer(I4B), intent(in) :: iout !< unit number for output
    real(DP), pointer :: dblvar
    call mem_allocate(dblvar, idt%mf6varname, memoryPath)
    dblvar = parser%GetDouble()
    call idm_log_var(dblvar, idt%tagname, memoryPath, iout)
  end subroutine load_double_type

  !> @brief load type 1d double
  !<
  subroutine load_double1d_type(parser, idt, mf6_input, mshape, export, &
                                nc_vars, input_fname, iout)
    use SourceCommonModule, only: get_shape_from_string, get_layered_shape
    use LoadNCInputModule, only: netcdf_read_array
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    type(ModflowInputType), intent(in) :: mf6_input !< description of input
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: mshape !< model shape
    logical(LGP), intent(in) :: export !< export to ascii layer files
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: input_fname !< ascii input file name
    integer(I4B), intent(in) :: iout !< unit number for output
    real(DP), dimension(:), pointer, contiguous :: dbl1d
    integer(I4B) :: nlay
    integer(I4B) :: nvals
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B), dimension(:), allocatable :: layer_shape
    character(len=LINELENGTH) :: keyword

    ! Check if it is a full grid sized array (NODES)
    if (idt%shape == 'NODES') then
      nvals = product(mshape)
    else
      call get_shape_from_string(idt%shape, array_shape, mf6_input%mempath)
      nvals = array_shape(1)
    end if

    ! allocate memory for the array
    call mem_allocate(dbl1d, nvals, idt%mf6varname, mf6_input%mempath)

    ! read keyword
    keyword = ''
    call parser%GetStringCaps(keyword)

    ! check for "NETCDF" and "LAYERED"
    if (keyword == 'NETCDF') then
      call netcdf_read_array(dbl1d, mshape, idt, mf6_input, nc_vars, &
                             input_fname, iout)
    else if (keyword == 'LAYERED' .and. idt%layered) then
      call get_layered_shape(mshape, nlay, layer_shape)
      call read_dbl1d_layered(parser, dbl1d, idt%mf6varname, nlay, layer_shape)
    else
      call read_dbl1d(parser, dbl1d, idt%mf6varname)
    end if

    ! log information on the loaded array to the list file
    call idm_log_var(dbl1d, idt%tagname, mf6_input%mempath, iout)

    ! create export file for griddata parameters if optioned
    if (export) then
      if (idt%blockname == 'GRIDDATA') then
        call idm_export(dbl1d, idt%tagname, mf6_input%mempath, idt%shape, iout)
      end if
    end if
  end subroutine load_double1d_type

  !> @brief load type 2d double
  !<
  subroutine load_double2d_type(parser, idt, mf6_input, mshape, export, &
                                nc_vars, input_fname, iout)
    use SourceCommonModule, only: get_shape_from_string, get_layered_shape
    use LoadNCInputModule, only: netcdf_read_array
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    type(ModflowInputType), intent(in) :: mf6_input !< description of input
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: mshape !< model shape
    logical(LGP), intent(in) :: export !< export to ascii layer files
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: input_fname !< ascii input file name
    integer(I4B), intent(in) :: iout !< unit number for output
    real(DP), dimension(:, :), pointer, contiguous :: dbl2d
    integer(I4B) :: nlay
    integer(I4B) :: nsize1, nsize2
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B), dimension(:), allocatable :: layer_shape
    character(len=LINELENGTH) :: keyword

    ! determine the array shape from the input data definition (idt%shape),
    ! which looks like "NCOL, NROW, NLAY"
    call get_shape_from_string(idt%shape, array_shape, mf6_input%mempath)
    nsize1 = array_shape(1)
    nsize2 = array_shape(2)

    ! create a new 3d memory managed variable
    call mem_allocate(dbl2d, nsize1, nsize2, idt%mf6varname, mf6_input%mempath)

    ! read keyword
    keyword = ''
    call parser%GetStringCaps(keyword)

    ! check for "NETCDF" and "LAYERED"
    if (keyword == 'NETCDF') then
      call netcdf_read_array(dbl2d, mshape, idt, mf6_input, nc_vars, &
                             input_fname, iout)
    else if (keyword == 'LAYERED' .and. idt%layered) then
      call get_layered_shape(mshape, nlay, layer_shape)
      call read_dbl2d_layered(parser, dbl2d, idt%mf6varname, nlay, layer_shape)
    else
      call read_dbl2d(parser, dbl2d, idt%mf6varname)
    end if

    ! log information on the loaded array to the list file
    call idm_log_var(dbl2d, idt%tagname, mf6_input%mempath, iout)

    ! create export file for griddata parameters if optioned
    if (export) then
      if (idt%blockname == 'GRIDDATA') then
        call idm_export(dbl2d, idt%tagname, mf6_input%mempath, idt%shape, iout)
      end if
    end if
  end subroutine load_double2d_type

  !> @brief load type 3d double
  !<
  subroutine load_double3d_type(parser, idt, mf6_input, mshape, export, &
                                nc_vars, input_fname, iout)
    use SourceCommonModule, only: get_shape_from_string, get_layered_shape
    use LoadNCInputModule, only: netcdf_read_array
    type(BlockParserType), intent(inout) :: parser !< block parser
    type(InputParamDefinitionType), intent(in) :: idt !< input data type object describing this record
    type(ModflowInputType), intent(in) :: mf6_input !< description of input
    integer(I4B), dimension(:), contiguous, pointer, intent(in) :: mshape !< model shape
    logical(LGP), intent(in) :: export !< export to ascii layer files
    type(NCPackageVarsType), pointer, intent(in) :: nc_vars
    character(len=*), intent(in) :: input_fname !< ascii input file name
    integer(I4B), intent(in) :: iout !< unit number for output
    real(DP), dimension(:, :, :), pointer, contiguous :: dbl3d
    integer(I4B) :: nlay
    integer(I4B) :: nsize1, nsize2, nsize3
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B), dimension(:), allocatable :: layer_shape
    real(DP), dimension(:), pointer, contiguous :: dbl1d_ptr
    character(len=LINELENGTH) :: keyword

    ! determine the array shape from the input data definition (idt%shape),
    ! which looks like "NCOL, NROW, NLAY"
    call get_shape_from_string(idt%shape, array_shape, mf6_input%mempath)
    nsize1 = array_shape(1)
    nsize2 = array_shape(2)
    nsize3 = array_shape(3)

    ! create a new 3d memory managed variable
    call mem_allocate(dbl3d, nsize1, nsize2, nsize3, idt%mf6varname, &
                      mf6_input%mempath)

    ! read keyword
    keyword = ''
    call parser%GetStringCaps(keyword)

    ! check for "NETCDF" and "LAYERED"
    if (keyword == 'NETCDF') then
      call netcdf_read_array(dbl3d, mshape, idt, mf6_input, nc_vars, &
                             input_fname, iout)
    else if (keyword == 'LAYERED' .and. idt%layered) then
      call get_layered_shape(mshape, nlay, layer_shape)
      call read_dbl3d_layered(parser, dbl3d, idt%mf6varname, nlay, &
                              layer_shape)
    else
      dbl1d_ptr(1:nsize1 * nsize2 * nsize3) => dbl3d(:, :, :)
      call read_dbl1d(parser, dbl1d_ptr, idt%mf6varname)
    end if

    ! log information on the loaded array to the list file
    call idm_log_var(dbl3d, idt%tagname, mf6_input%mempath, iout)

    ! create export file for griddata parameters if optioned
    if (export) then
      if (idt%blockname == 'GRIDDATA') then
        call idm_export(dbl3d, idt%tagname, mf6_input%mempath, idt%shape, iout)
      end if
    end if
  end subroutine load_double3d_type

  function read_control_record(parser, oc_inunit, iout) result(ibinary)
    use SimModule, only: store_error_unit
    use InputOutputModule, only: urword
    use InputOutputModule, only: openfile
    use OpenSpecModule, only: form, access
    use ConstantsModule, only: LINELENGTH
    use BlockParserModule, only: BlockParserType
    type(BlockParserType), intent(inout) :: parser
    integer(I4B), intent(inout) :: oc_inunit
    integer(I4B), intent(in) :: iout
    integer(I4B) :: ibinary
    integer(I4B) :: lloc, istart, istop, idum, inunit, itmp, ierr
    integer(I4B) :: nunopn = 99
    character(len=:), allocatable :: line
    character(len=LINELENGTH) :: fname
    logical(LGP) :: exists
    real(DP) :: r
    character(len=*), parameter :: fmtocne = &
      &"('Specified OPEN/CLOSE file ',(A),' does not exist')"
    character(len=*), parameter :: fmtobf = &
      &"(1X,/1X,'OPENING BINARY FILE ON UNIT ',I0,':',/1X,A)"

    ! initialize oc_inunit and ibinary
    oc_inunit = 0
    ibinary = 0
    inunit = parser%getunit()

    ! Read to the first non-commented line
    lloc = 1
    call parser%line_reader%rdcom(inunit, iout, line, ierr)
    call urword(line, lloc, istart, istop, 1, idum, r, iout, inunit)

    if (line(istart:istop) == 'OPEN/CLOSE') then
      ! get filename
      call urword(line, lloc, istart, istop, 0, idum, r, &
                  iout, inunit)
      fname = line(istart:istop)
      ! check to see if file OPEN/CLOSE file exists
      inquire (file=fname, exist=exists)
      if (.not. exists) then
        write (errmsg, fmtocne) line(istart:istop)
        call store_error(errmsg)
        call store_error('Specified OPEN/CLOSE file does not exist')
        call store_error_unit(inunit)
      end if

      ! Check for (BINARY) keyword
      call urword(line, lloc, istart, istop, 1, idum, r, &
                  iout, inunit)

      if (line(istart:istop) == '(BINARY)') ibinary = 1
      ! Open the file depending on ibinary flag
      if (ibinary == 1) then
        oc_inunit = nunopn
        itmp = iout
        if (iout > 0) then
          itmp = 0
          write (iout, fmtobf) oc_inunit, trim(adjustl(fname))
        end if
        call openfile(oc_inunit, itmp, fname, 'OPEN/CLOSE', &
                      fmtarg_opt=form, accarg_opt=access)
      end if
    end if

    if (ibinary == 0) then
      call parser%line_reader%bkspc(parser%getunit())
    end if
  end function read_control_record

  !> @brief Save structarray pointer for deferred TS linking
  !!
  !! Saves the current structarray pointer when it contains TS string locs,
  !! then nullifies the pointer so load_block does not destroy it.
  !<
  subroutine save_ts_sa(this)
    class(LoadMf6FileType), intent(inout) :: this
    type(StructVectorType), pointer :: svect
    type(StaticSAType), allocatable :: tmp(:)
    logical(LGP) :: has_ts
    integer(I4B) :: m, n

    ! check if any column has deferred TS strlocs
    has_ts = .false.
    do m = 1, this%structarray%count()
      svect => this%structarray%get(m)
      if (svect%idt%timeseries .and. svect%ts_strlocs%count() > 0) then
        has_ts = .true.
        exit
      end if
    end do

    if (has_ts) then
      n = size(this%ts_sas)
      allocate (tmp(n + 1))
      tmp(1:n) = this%ts_sas
      tmp(n + 1)%sa => this%structarray
      call move_alloc(tmp, this%ts_sas)
      ! nullify so load_block does not destroy the saved SA
      nullify (this%structarray)
    end if
  end subroutine save_ts_sa

  !> @brief Allocate time series link flags for a static block
  !!
  !! For a block with time series capable double columns, allocate
  !! TSLINK_<id>, an integer array (ncol, nrow) that is nonzero where a row's
  !! value is linked to a time series, and TSLINKVARS_<id>, the names of its
  !! columns, where \<id\> identifies the block (see tslink_id). Packages use
  !! these to apply time series updates to linked values only.
  !<
  subroutine alloc_tslink(this, iblk)
    use CharacterStringModule, only: CharacterStringType
    use LoadContextModule, only: tslink_id
    use StructVectorModule, only: MTYPE_DBL, TSStringLocType
    class(LoadMf6FileType), intent(inout) :: this
    integer(I4B), intent(in) :: iblk
    type(StructVectorType), pointer :: svect
    type(TSStringLocType), pointer :: ts_strloc
    integer(I4B), dimension(:, :), pointer, contiguous :: tslink
    type(CharacterStringType), dimension(:), pointer, contiguous :: tslinkvars
    integer(I4B), dimension(:), allocatable :: icols
    character(len=LINELENGTH) :: blockname
    character(len=2) :: id
    integer(I4B) :: m, n, ncol, nrow

    ! find time series capable double columns
    allocate (icols(0))
    do m = 1, this%structarray%count()
      svect => this%structarray%get(m)
      if (svect%idt%timeseries .and. svect%memtype == MTYPE_DBL) then
        icols = [icols, m]
      end if
    end do
    ncol = size(icols)
    if (ncol == 0) return

    ! block identifier
    blockname = this%mf6_input%block_dfns(iblk)%blockname
    id = tslink_id(blockname)
    if (id == '') then
      write (errmsg, '(a)') 'Time series link identifier not defined for &
        &block "'//trim(blockname)//'".'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
      return
    end if

    ! allocate
    svect => this%structarray%get(icols(1))
    nrow = size(svect%dbl1d)
    call mem_allocate(tslink, ncol, nrow, 'TSLINK_'//id, this%mf6_input%mempath)
    call mem_allocate(tslinkvars, LENVARNAME, ncol, 'TSLINKVARS_'//id, &
                      this%mf6_input%mempath)

    ! set column names and linked rows
    tslink = 0
    do m = 1, ncol
      svect => this%structarray%get(icols(m))
      tslinkvars(m) = svect%idt%mf6varname
      do n = 1, svect%ts_strlocs%count()
        ts_strloc => svect%get_ts_strloc(n)
        tslink(m, ts_strloc%row) = 1
      end do
    end do
  end subroutine alloc_tslink

  !> @brief Clean up saved static structarrays
  !!
  !! Called from destroy() of dynamic loaders.
  !<
  subroutine cleanup(this)
    use StructArrayModule, only: destructStructArray
    class(LoadMf6FileType), intent(inout) :: this
    integer(I4B) :: n
    do n = 1, size(this%ts_sas)
      if (associated(this%ts_sas(n)%sa)) then
        call destructStructArray(this%ts_sas(n)%sa)
        nullify (this%ts_sas(n)%sa)
      end if
    end do
    deallocate (this%ts_sas)
    if (this%rs_handle > 0) then
      call idm_rs_close(this%rs_handle)
      this%rs_handle = 0
    end if
  end subroutine cleanup

  !> @brief Read the file with the Rust loader
  !!
  !! MF6_IDM_LOADER=FORTRAN turns the Rust loader off; MF6_IDM_LOADER=RUST
  !! makes a file it cannot read an error instead of a fallback.
  !<
  subroutine rs_open(this)
    use InputOutputModule, only: upcase
    use SimModule, only: store_error_filename
    class(LoadMf6FileType) :: this
    character(len=LINELENGTH) :: mode
    character(len=LINELENGTH) :: msg
    integer(I4B), pointer :: distype
    integer(I4B), dimension(:), allocatable :: ishape, ishape_b
    integer(I4B) :: isize, nshape, idis, status, i
    integer(I4B) :: nshape_b, idis_b

    this%rs_handle = 0
    call get_environment_variable('MF6_IDM_LOADER', mode)
    call upcase(mode)
    if (mode == 'FORTRAN') return
    this%rs_strict = (mode == 'RUST')

    ! model grid, when the discretization has been read
    idis = 0
    call get_isize('DISENUM', this%mf6_input%component_mempath, isize)
    if (isize > 0) then
      call mem_setptr(distype, 'DISENUM', this%mf6_input%component_mempath)
      idis = distype
    end if
    nshape = 0
    if (associated(this%mshape)) nshape = size(this%mshape)
    allocate (ishape(max(nshape, 1)))
    ishape(1) = 0
    do i = 1, nshape
      ishape(i) = this%mshape(i)
    end do

    ! an exchange reads cell ids of both models
    idis_b = 0
    nshape_b = 0
    if (this%mf6_input%component_type == 'EXG') then
      call exg_model_grid('EXGMNAMEA', idis, ishape, nshape)
      call exg_model_grid('EXGMNAMEB', idis_b, ishape_b, nshape_b)
    end if
    if (.not. allocated(ishape_b)) then
      allocate (ishape_b(1))
      ishape_b(1) = 0
    end if

    msg = ''
    status = idm_rs_open(trim(this%mf6_input%component_type)//c_null_char, &
                         trim(this%mf6_input%subcomponent_type)//c_null_char, &
                         trim(adjustl(this%filename))//c_null_char, idis, &
                         ishape, nshape, idis_b, ishape_b, nshape_b, &
                         this%rs_handle, msg, len(msg))
    if (status /= 0) then
      this%rs_handle = 0
      if (mode == 'RUST') then
        call store_error('Rust input loader: '//trim(msg))
        call store_error_filename(this%filename)
      end if
    end if

  contains

    !> @brief Grid type and shape of one model of the exchange
    !<
    subroutine exg_model_grid(mnamevar, idis_m, ishape_m, nshape_m)
      use ConstantsModule, only: LENMODELNAME
      use MemoryHelperModule, only: create_mem_path
      use SimVariablesModule, only: idm_context
      use CharacterStringModule, only: CharacterStringType
      character(len=*), intent(in) :: mnamevar !< EXGMNAMEA or EXGMNAMEB
      integer(I4B), intent(out) :: idis_m
      integer(I4B), dimension(:), allocatable, intent(inout) :: ishape_m
      integer(I4B), intent(out) :: nshape_m
      type(CharacterStringType), dimension(:), contiguous, pointer :: mnames
      integer(I4B), pointer :: exgid, ival
      integer(I4B), dimension(:), contiguous, pointer :: mshape
      character(len=LENMEMPATH) :: sim_mempath, model_mempath
      character(len=LENMODELNAME) :: mname
      integer(I4B) :: j

      idis_m = 0
      nshape_m = 0
      if (allocated(ishape_m)) deallocate (ishape_m)
      allocate (ishape_m(1))
      ishape_m(1) = 0
      call get_isize('EXGID', this%mf6_input%mempath, isize)
      if (isize < 0) return
      call mem_setptr(exgid, 'EXGID', this%mf6_input%mempath)
      sim_mempath = create_mem_path('SIM', 'NAM', idm_context)
      call get_isize(mnamevar, sim_mempath, isize)
      if (isize < exgid .or. exgid < 1) return
      call mem_setptr(mnames, mnamevar, sim_mempath)
      mname = mnames(exgid)
      model_mempath = create_mem_path(component=mname, context=idm_context)
      call get_isize('DISENUM', model_mempath, isize)
      if (isize > 0) then
        call mem_setptr(ival, 'DISENUM', model_mempath)
        idis_m = ival
      end if
      call get_isize('MODEL_SHAPE', model_mempath, isize)
      if (isize > 0) then
        call mem_setptr(mshape, 'MODEL_SHAPE', model_mempath)
        nshape_m = isize
        deallocate (ishape_m)
        allocate (ishape_m(nshape_m))
        do j = 1, nshape_m
          ishape_m(j) = mshape(j)
        end do
      end if
    end subroutine exg_model_grid

  end subroutine rs_open

  !> @brief Load a block read by the Rust loader
  !<
  subroutine load_rs_block(this, iblk, irsblk, nitems)
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk !< block index in the definition
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: nitems !< number of values in the block
    logical(LGP) :: endOfBlock
    integer(I4B) :: item, iline

    ! move the parser past the block, storing each value after the line it
    ! ends on, as the parser loader does
    item = 1
    iline = 0
    do
      call this%load_rs_items(iblk, irsblk, nitems, iline, item)
      call this%parser%GetNextLine(endOfBlock)
      if (endOfBlock) exit
      iline = iline + 1
    end do
    call this%load_rs_items(iblk, irsblk, nitems, huge(iline), item)
  end subroutine load_rs_block

  !> @brief Store the values of a block read by the Rust loader up to a line
  !<
  subroutine load_rs_items(this, iblk, irsblk, nitems, iline, item)
    use InputOutputModule, only: getunit
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk !< block index in the definition
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: nitems !< number of values in the block
    integer(I4B), intent(in) :: iline !< block lines read
    integer(I4B), intent(inout) :: item !< next value to store
    type(InputParamDefinitionType), pointer :: idt
    character(len=LINELENGTH) :: tag
    integer(I4B) :: kind, nvals, line, nopened, n, iu

    do while (item <= nitems)
      call idm_rs_item_mark(this%rs_handle, irsblk, item, line, nopened)
      if (line > iline) exit
      ! use the unit numbers the parser loader opens array files on
      do n = 1, nopened
        iu = getunit()
      end do
      call idm_rs_item(this%rs_handle, irsblk, item, tag, len(tag), kind, nvals)
      idt => get_param_definition_type( &
             this%mf6_input%param_dfns, &
             this%mf6_input%component_type, &
             this%mf6_input%subcomponent_type, &
             this%mf6_input%block_dfns(iblk)%blockname, &
             tag, this%filename)
      call this%load_rs_item(iblk, idt, irsblk, item, kind, nvals)
      item = item + 1
    end do
  end subroutine load_rs_items

  !> @brief Fill the structarray of a list block from the Rust loader
  !!
  !! The block lines are skipped as the parser loader reads them, so the
  !! structarray is sized and checked the same way; the columns are then
  !! stored from the Rust values.
  !<
  function load_rs_list(this, sa, irsblk, nitems) result(irow)
    class(LoadMf6FileType) :: this
    type(StructArrayType), pointer, intent(in) :: sa !< list to fill
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: nitems !< number of columns read
    integer(I4B) :: irow
    logical(LGP) :: endOfBlock

    irow = 0
    if (sa%deferred_shape) sa%nrow = 0
    do
      call this%parser%GetNextLine(endOfBlock)
      if (endOfBlock) exit
      if (sa%deferred_shape) then
        sa%nrow = sa%nrow + 1
        call sa%check_reallocate()
      end if
      irow = irow + 1
      if (.not. sa%deferred_shape .and. irow > sa%nrow) then
        write (errmsg, '(a,i0,a)') &
          'Input error: line count exceeds input dimension. Expected rows=', &
          sa%nrow, '.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
      end if
    end do

    call this%load_rs_columns(sa, irsblk, nitems, irow)
  end function load_rs_list

  !> @brief Fill the irow rows of a structarray from the Rust list columns
  !<
  subroutine load_rs_columns(this, sa, irsblk, nitems, irow)
    class(LoadMf6FileType) :: this
    type(StructArrayType), pointer, intent(in) :: sa !< list to fill
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: nitems !< number of columns read
    integer(I4B), intent(in) :: irow !< number of rows
    character(len=LINELENGTH) :: tag
    integer(I4B) :: item, kind, nvals, nrow, nstrs, j, jfirst, icol

    ! store each column, after the block number of a repeating block
    jfirst = 1
    if (sa%blocknum > 0) then
      jfirst = 2
      do j = 1, irow
        sa%struct_vectors(1)%int1d(j) = sa%blocknum
      end do
    end if
    do item = 1, nitems
      call idm_rs_item(this%rs_handle, irsblk, item, tag, len(tag), kind, nvals)
      call idm_rs_item_info(this%rs_handle, irsblk, item, nrow, nstrs)
      icol = 0
      do j = jfirst, sa%ncol
        if (sa%struct_vectors(j)%idt%tagname == tag) then
          icol = j
          exit
        end if
      end do
      if (icol == 0 .or. nrow /= irow) then
        write (errmsg, '(3a)') 'Rust input loader: list column "', &
          trim(tag), '" does not match the block.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
      end if
      call this%load_rs_column(sa, icol, irsblk, item, kind, nvals, nrow, &
                               nstrs)
    end do

    ! as read_from_parser
    call sa%memload_vectors()
    if (this%iout > 0) then
      call sa%log_structarray_vars(this%iout)
    end if
  end subroutine load_rs_columns

  !> @brief Fill the structarray of a keystring list block from the Rust loader
  !!
  !! Each row is dispatched on its keyword as read_from_parser_keystring
  !! does; the member columns are then stored from the Rust columns.
  !<
  function load_rs_keystring(this, sa, nleading, timeseries, irsblk, &
                             nitems) result(irow)
    use ConstantsModule, only: DNODATA, IZERO
    class(LoadMf6FileType) :: this
    type(StructArrayType), pointer, intent(in) :: sa !< list to fill
    integer(I4B), intent(in) :: nleading !< number of leading columns
    logical(LGP), intent(in) :: timeseries !< .true. when TS files are loaded
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: nitems !< number of columns read
    integer(I4B) :: irow
    type(StructVectorType), pointer :: sv
    integer(I4B), dimension(:), allocatable :: rd_first, rd_last
    integer(I4B), dimension(:), allocatable :: ints
    real(DP), dimension(:), allocatable :: dbls
    character(len=LINELENGTH) :: tag, keyword, str
    logical(LGP) :: endOfBlock, ok
    integer(I4B) :: item, kind, nvals, nrow, nstrs, icol, jcol, i, n
    integer(I4B) :: setting_icol, isetting, found_col, last_set_col

    ! SETTING column is at nleading+1 when present
    setting_icol = 0
    if (nleading + 1 <= sa%ncol) then
      if (trim(sa%struct_vectors(nleading + 1)%idt%tagname) == 'SETTING') then
        setting_icol = nleading + 1
      end if
    end if

    ! skip the block lines, sizing the structarray as the parser loader does
    irow = 0
    if (sa%deferred_shape) sa%nrow = 0
    do
      call this%parser%GetNextLine(endOfBlock)
      if (endOfBlock) exit
      if (sa%deferred_shape) then
        sa%nrow = sa%nrow + 1
        call sa%check_reallocate()
      end if
      irow = irow + 1
      if (.not. sa%deferred_shape .and. irow > sa%nrow) then
        write (errmsg, '(a,i0,a)') &
          'Input error: keystring row count exceeds pre-allocated maxbound=', &
          sa%nrow, '.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
        exit
      end if
    end do

    ! leading columns, and the keyword of each row
    isetting = 0
    do item = 1, nitems
      call idm_rs_item(this%rs_handle, irsblk, item, tag, len(tag), kind, nvals)
      call idm_rs_item_info(this%rs_handle, irsblk, item, nrow, nstrs)
      if (nrow /= irow) then
        write (errmsg, '(3a)') 'Rust input loader: list column "', &
          trim(tag), '" does not match the block.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
      end if
      if (tag == 'SETTING') then
        isetting = item
        exit
      end if
      icol = 0
      do jcol = 1, nleading
        if (sa%struct_vectors(jcol)%idt%tagname == tag) then
          icol = jcol
          exit
        end if
      end do
      if (icol == 0) then
        write (errmsg, '(3a)') 'Rust input loader: list column "', &
          trim(tag), '" does not match the block.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
      end if
      call this%load_rs_column(sa, icol, irsblk, item, kind, nvals, nrow, &
                               nstrs)
    end do
    if (isetting == 0) then
      call store_error('Rust input loader: keystring column not found.')
      call store_error_filename(this%filename)
    end if

    ! dispatch each row on its keyword; rd_first:rd_last are the columns
    ! the row reads
    allocate (rd_first(max(irow, 1)))
    allocate (rd_last(max(irow, 1)))
    do i = 1, irow
      n = idm_rs_item_str(this%rs_handle, irsblk, isetting, i, keyword, &
                          len(keyword))
      rd_first(i) = 1
      rd_last(i) = 0

      ! match the keystring-member column, skipping SETTING and a KEYWORD
      ! header's own sub-members
      found_col = 0
      icol = nleading + 1
      do while (icol <= sa%ncol)
        if (icol == setting_icol) then
          icol = icol + 1
          cycle
        end if
        if (trim(sa%struct_vectors(icol)%idt%tagname) == trim(keyword)) then
          found_col = icol
          exit
        end if
        if (sa%struct_vectors(icol)%head_nbody > 0) then
          icol = icol + sa%struct_vectors(icol)%head_nbody + 1
        else
          icol = icol + 1
        end if
      end do
      if (found_col < 1) then
        write (errmsg, '(a,a,a)') &
          'Unrecognized keystring keyword "', trim(keyword), &
          '" in PERIOD block.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
        cycle
      end if
      if (setting_icol > 0) then
        sa%struct_vectors(setting_icol)%charstr1d(i) = &
          trim(sa%struct_vectors(found_col)%idt%mf6varname)
      end if

      ! columns read: the body of a KEYWORD header, or the matched column
      last_set_col = found_col
      if (sa%struct_vectors(found_col)%idt%datatype == 'KEYWORD') then
        if (sa%struct_vectors(found_col)%body_start > 0) then
          rd_first(i) = sa%struct_vectors(found_col)%body_start
          rd_last(i) = min(rd_first(i) + &
                           sa%struct_vectors(found_col)%head_nbody - 1, &
                           sa%ncol)
          if (rd_last(i) >= rd_first(i)) last_set_col = rd_last(i)
        end if
      else
        rd_first(i) = found_col
        rd_last(i) = found_col
      end if

      ! sentinels for the columns not set, and for the columns read until
      ! their values are stored
      do icol = nleading + 1, sa%ncol
        if (icol == setting_icol) cycle
        if (sa%struct_vectors(icol)%memtype == MTYPE_UNDEF) cycle
        if (icol >= found_col .and. icol <= last_set_col .and. &
            (icol < rd_first(i) .or. icol > rd_last(i))) cycle
        select case (sa%struct_vectors(icol)%memtype)
        case (MTYPE_INT)
          sa%struct_vectors(icol)%int1d(i) = IZERO
        case (MTYPE_DBL)
          sa%struct_vectors(icol)%dbl1d(i) = DNODATA
        case (MTYPE_STR)
          sa%struct_vectors(icol)%charstr1d(i) = ''
        end select
      end do
    end do

    ! store each member column in the rows that read it
    allocate (ints(max(irow, 1)))
    allocate (dbls(max(irow, 1)))
    do item = isetting + 1, nitems
      call idm_rs_item(this%rs_handle, irsblk, item, tag, len(tag), kind, nvals)
      call idm_rs_item_info(this%rs_handle, irsblk, item, nrow, nstrs)
      icol = 0
      do jcol = nleading + 1, sa%ncol
        if (jcol == setting_icol) cycle
        if (sa%struct_vectors(jcol)%idt%tagname == tag) then
          icol = jcol
          exit
        end if
      end do
      ok = (icol > 0 .and. nrow == irow)
      if (ok) then
        sv => sa%struct_vectors(icol)
        select case (sv%memtype)
        case (MTYPE_INT)
          ok = (kind == RS_COL_INT .and. nvals == nrow)
        case (MTYPE_DBL)
          ok = (kind == RS_COL_DOUBLE .and. nvals == nrow)
        case (MTYPE_STR)
          ok = (kind == RS_COL_STRING .and. nvals == nrow)
        case default
          ok = .false.
        end select
      end if
      if (.not. ok) then
        write (errmsg, '(3a)') 'Rust input loader: keystring member "', &
          trim(tag), '" does not match its definition.'
        call store_error(errmsg)
        call store_error_filename(this%filename)
        cycle
      end if
      select case (sv%memtype)
      case (MTYPE_INT)
        call idm_rs_item_ints(this%rs_handle, irsblk, item, ints, nvals)
        do i = 1, irow
          if (icol < rd_first(i) .or. icol > rd_last(i)) cycle
          sv%int1d(i) = ints(i)
        end do
      case (MTYPE_DBL)
        call idm_rs_item_dbls(this%rs_handle, irsblk, item, dbls, nvals)
        do i = 1, irow
          if (icol < rd_first(i) .or. icol > rd_last(i)) cycle
          sv%dbl1d(i) = dbls(i)
          if (nstrs > 0) then
            if (idm_rs_item_str(this%rs_handle, irsblk, item, i, str, &
                                len(str)) > 0) then
              if (sv%idt%timeseries .and. timeseries) then
                call sv%add_ts_strloc(str, sa%startidx(icol), 1, i)
              else
                write (errmsg, '(5a)') 'Expected a number for ', &
                  trim(tag), ', found "', trim(str), '".'
                call store_error(errmsg)
                call store_error_filename(this%filename)
              end if
            end if
          end if
        end do
      case (MTYPE_STR)
        do i = 1, irow
          if (icol < rd_first(i) .or. icol > rd_last(i)) cycle
          n = idm_rs_item_str(this%rs_handle, irsblk, item, i, str, len(str))
          sv%charstr1d(i) = str
        end do
      end select
    end do
    deallocate (ints)
    deallocate (dbls)
    deallocate (rd_first)
    deallocate (rd_last)

    ! as read_from_parser_keystring
    call sa%memload_vectors()
    if (this%iout > 0) then
      call sa%log_structarray_vars(this%iout)
    end if
  end function load_rs_keystring

  !> @brief Give the period keystring lists as a column per member
  !<
  subroutine rs_keystring(this)
    class(LoadMf6FileType) :: this
    if (this%rs_handle > 0) call idm_rs_keystring(this%rs_handle)
  end subroutine rs_keystring

  !> @brief Store one list column from the Rust loader
  !<
  subroutine load_rs_column(this, sa, icol, irsblk, item, kind, nvals, nrow, &
                            nstrs)
    class(LoadMf6FileType) :: this
    type(StructArrayType), pointer, intent(in) :: sa !< list to fill
    integer(I4B), intent(in) :: icol !< structarray column
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: item !< column in the Rust block
    integer(I4B), intent(in) :: kind !< column kind
    integer(I4B), intent(in) :: nvals !< number of values
    integer(I4B), intent(in) :: nrow !< number of rows
    integer(I4B), intent(in) :: nstrs !< number of strings
    type(StructVectorType), pointer :: sv
    integer(I4B), dimension(:), allocatable :: ints
    real(DP), dimension(:), allocatable :: dbls
    character(len=LINELENGTH) :: str
    integer(I4B) :: i, n, k, m, ncount, iv, irow, ia_last, expected
    logical(LGP) :: ok

    sv => sa%struct_vectors(icol)
    allocate (ints(max(nvals, 1)))
    allocate (dbls(max(nvals, 1)))

    ! kind and size must fit the column
    select case (sv%memtype)
    case (MTYPE_INT)
      ok = (kind == RS_COL_INT .and. nvals == nrow)
    case (MTYPE_DBL)
      ok = (kind == RS_COL_DOUBLE .and. nvals == nrow)
    case (MTYPE_STR)
      ok = (kind == RS_COL_STRING .and. nvals == nrow)
    case (MTYPE_INT2D)
      expected = nrow * sv%intshape
      ok = (kind == RS_COL_CELLID .and. (nvals == expected .or. nvals == 0))
    case (MTYPE_DBL2D)
      ok = (kind == RS_COL_DOUBLE_N .and. nvals == nrow * sv%intshape)
    case (MTYPE_INTVEC)
      ok = (kind == RS_COL_INT_RAGGED .and. nvals >= nrow)
    case default
      ok = .false.
    end select
    if (.not. ok) then
      write (errmsg, '(3a)') 'Rust input loader: list column "', &
        trim(sv%idt%tagname), '" does not match its definition.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if

    select case (sv%memtype)
    case (MTYPE_INT)
      call idm_rs_item_ints(this%rs_handle, irsblk, item, ints, nvals)
      do i = 1, nrow
        sv%int1d(i) = ints(i)
      end do
    case (MTYPE_DBL)
      call idm_rs_item_dbls(this%rs_handle, irsblk, item, dbls, nvals)
      do i = 1, nrow
        sv%dbl1d(i) = dbls(i)
        if (nstrs > 0) then
          if (idm_rs_item_str(this%rs_handle, irsblk, item, i, str, &
                              len(str)) > 0) then
            call sv%add_ts_strloc(str, sa%startidx(icol), 1, i)
          end if
        end if
      end do
    case (MTYPE_STR)
      do i = 1, nrow
        n = idm_rs_item_str(this%rs_handle, irsblk, item, i, str, len(str))
        sv%charstr1d(i) = str
      end do
    case (MTYPE_INT2D)
      if (nvals > 0) then
        call idm_rs_item_ints(this%rs_handle, irsblk, item, ints, nvals)
        k = 0
        do i = 1, nrow
          do n = 1, sv%intshape
            k = k + 1
            sv%int2d(n, i) = ints(k)
          end do
        end do
      end if
    case (MTYPE_DBL2D)
      call idm_rs_item_dbls(this%rs_handle, irsblk, item, dbls, nvals)
      k = 0
      do i = 1, nrow
        do n = 1, sv%intshape
          k = k + 1
          sv%dbl2d(n, i) = dbls(k)
          if (nstrs > 0) then
            if (idm_rs_item_str(this%rs_handle, irsblk, item, k, str, &
                                len(str)) > 0) then
              m = sa%startidx(icol) + n - 1
              call sv%add_ts_strloc(str, m, n, i)
            end if
          end if
        end do
      end do
    case (MTYPE_INTVEC)
      ! counts per row, then the values
      call idm_rs_item_ints(this%rs_handle, irsblk, item, ints, nvals)
      iv = nrow
      do irow = 1, nrow
        ncount = ints(irow)
        do n = 1, ncount
          iv = iv + 1
          call sv%intvector%push_back(ints(iv))
        end do
        ia_last = sv%intvector_ia%at(sv%intvector_ia%size)
        call sv%intvector_ia%push_back(ia_last + ncount)
      end do
    end select

    deallocate (ints)
    deallocate (dbls)
  end subroutine load_rs_column

  !> @brief Read period kper with the Rust loader
  !!
  !! Return whether its list columns were read; if not, the parser reads the
  !! block, and later periods too.
  !<
  function rs_period(this, kper, irsblk, nitems) result(found)
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: kper !< period number
    integer(I4B), intent(out) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(out) :: nitems !< number of columns read
    logical(LGP) :: found
    character(len=LINELENGTH) :: msg

    found = .false.
    irsblk = 0
    nitems = 0
    if (this%rs_handle <= 0) then
      if (this%rs_strict) then
        call store_error('Rust input loader: period blocks are not read.')
        call store_error_filename(this%filename)
      end if
      return
    end if
    msg = ''
    if (idm_rs_period(this%rs_handle, kper, irsblk, nitems, msg, &
                      len(msg)) == 0) then
      found = .true.
    else
      call idm_rs_close(this%rs_handle)
      this%rs_handle = 0
      if (this%rs_strict) then
        call store_error('Rust input loader: '//trim(msg))
        call store_error_filename(this%filename)
      end if
    end if
  end function rs_period

  !> @brief Return the next item of a period block stored by line iline
  !!
  !! Take the unit numbers of the array files it opened, as the parser
  !! loader does.
  !<
  function rs_next_item(this, irsblk, nitems, iline, item, tag, kind, &
                        nvals) result(ready)
    use InputOutputModule, only: getunit
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: nitems !< number of items in the block
    integer(I4B), intent(in) :: iline !< block lines read
    integer(I4B), intent(in) :: item !< item index
    character(len=*), intent(out) :: tag !< item tag
    integer(I4B), intent(out) :: kind !< item kind
    integer(I4B), intent(out) :: nvals !< number of values
    logical(LGP) :: ready
    integer(I4B) :: line, nopened, n, iu

    ready = .false.
    tag = ''
    kind = 0
    nvals = 0
    if (item > nitems) return
    call idm_rs_item_mark(this%rs_handle, irsblk, item, line, nopened)
    if (line > iline) return
    do n = 1, nopened
      iu = getunit()
    end do
    call idm_rs_item(this%rs_handle, irsblk, item, tag, len(tag), kind, nvals)
    ready = .true.
  end function rs_next_item

  !> @brief Copy the integers of an item
  !<
  subroutine rs_ints(this, irsblk, item, buf, nbuf)
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: item !< item index
    integer(I4B), intent(in) :: nbuf !< buffer size
    integer(I4B), dimension(nbuf), intent(inout) :: buf !< values
    call idm_rs_item_ints(this%rs_handle, irsblk, item, buf, nbuf)
  end subroutine rs_ints

  !> @brief Copy the doubles of an item
  !<
  subroutine rs_dbls(this, irsblk, item, buf, nbuf)
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: item !< item index
    integer(I4B), intent(in) :: nbuf !< buffer size
    real(DP), dimension(nbuf), intent(inout) :: buf !< values
    call idm_rs_item_dbls(this%rs_handle, irsblk, item, buf, nbuf)
  end subroutine rs_dbls

  !> @brief Return string istr of an item
  !<
  function rs_str(this, irsblk, item, istr) result(str)
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: irsblk !< block index in the Rust loader
    integer(I4B), intent(in) :: item !< item index
    integer(I4B), intent(in) :: istr !< string index
    character(len=LINELENGTH) :: str
    integer(I4B) :: nchar
    str = ''
    nchar = idm_rs_item_str(this%rs_handle, irsblk, item, istr, str, len(str))
  end function rs_str

  !> @brief Release the Rust loader
  !<
  subroutine rs_close(this)
    class(LoadMf6FileType) :: this
    if (this%rs_handle > 0) then
      call idm_rs_close(this%rs_handle)
      this%rs_handle = 0
    end if
  end subroutine rs_close

  !> @brief Store one value read by the Rust loader, as load_tag does
  !<
  subroutine load_rs_item(this, iblk, idt, irsblk, item, kind, nvals)
    use ConstantsModule, only: LENBIGLINE, LENAUXNAME, LENPACKAGENAME
    use LoadContextModule, only: check_developmode_param
    use ArrayHandlersModule, only: expandarray
    use InputOutputModule, only: upcase, urdaux
    use MemoryManagerModule, only: mem_reallocate
    use CharacterStringModule, only: CharacterStringType
    class(LoadMf6FileType) :: this
    integer(I4B), intent(in) :: iblk
    type(InputParamDefinitionType), pointer, intent(in) :: idt
    integer(I4B), intent(in) :: irsblk
    integer(I4B), intent(in) :: item
    integer(I4B), intent(in) :: kind
    integer(I4B), intent(in) :: nvals
    character(len=LENBIGLINE) :: str
    character(len=LINELENGTH), pointer :: cstr
    character(len=LENBIGLINE), pointer :: bigcstr
    character(len=:), allocatable :: line
    character(len=LENAUXNAME), dimension(:), allocatable :: caux
    character(len=LENPACKAGENAME) :: text = ''
    type(CharacterStringType), dimension(:), pointer, contiguous :: charstr1d
    integer(I4B), pointer :: intvar
    real(DP), pointer :: dblvar
    integer(I4B), dimension(1) :: ival
    real(DP), dimension(1) :: dval
    integer(I4B) :: i, nchar, isize, idx, lloc, istart, istop

    call check_developmode_param(idt, this%filename)
    ! a FILEIN tag may be repeated to read several files
    if (kind /= RS_STRINGS .or. idt%shape == 'NAUX') then
      call this%check_repeated_tag(idt)
    end if

    select case (kind)
    case (RS_KEYWORD)
      call mem_allocate(intvar, idt%mf6varname, this%mf6_input%mempath)
      intvar = 1
      call idm_log_var(intvar, idt%tagname, this%mf6_input%mempath, &
                       idt%datatype, this%iout)
    case (RS_INTEGER)
      call idm_rs_item_ints(this%rs_handle, irsblk, item, ival, 1)
      call mem_allocate(intvar, idt%mf6varname, this%mf6_input%mempath)
      intvar = ival(1)
      call idm_log_var(intvar, idt%tagname, this%mf6_input%mempath, &
                       idt%datatype, this%iout)
    case (RS_DOUBLE)
      call idm_rs_item_dbls(this%rs_handle, irsblk, item, dval, 1)
      call mem_allocate(dblvar, idt%mf6varname, this%mf6_input%mempath)
      dblvar = dval(1)
      call idm_log_var(dblvar, idt%tagname, this%mf6_input%mempath, this%iout)
    case (RS_STRING)
      str = ''
      nchar = idm_rs_item_str(this%rs_handle, irsblk, item, 1, str, len(str))
      if (.not. idt%preserve_case) call upcase(str)
      if (idt%shape == 'LENBIGLINE') then
        call mem_allocate(bigcstr, LENBIGLINE, idt%mf6varname, &
                          this%mf6_input%mempath)
        bigcstr = str
        call idm_log_var(bigcstr, idt%tagname, this%mf6_input%mempath, &
                         this%iout)
      else
        call mem_allocate(cstr, LINELENGTH, idt%mf6varname, &
                          this%mf6_input%mempath)
        cstr = str(1:LINELENGTH)
        call idm_log_var(cstr, idt%tagname, this%mf6_input%mempath, this%iout)
      end if
    case (RS_STRINGS)
      if (idt%shape == 'NAUX') then
        ! aux names are checked and logged as the parser does
        line = ''
        do i = 1, nvals
          str = ''
          nchar = idm_rs_item_str(this%rs_handle, irsblk, item, i, str, &
                                  len(str))
          line = line//' '//trim(str)
        end do
        line = line//' '
        call mem_allocate(intvar, idt%shape, this%mf6_input%mempath)
        intvar = 0
        lloc = 1
        call urdaux(intvar, this%parser%iuactive, this%iout, lloc, &
                    istart, istop, caux, line, text)
        call mem_allocate(charstr1d, LENAUXNAME, intvar, idt%mf6varname, &
                          this%mf6_input%mempath)
        do i = 1, intvar
          charstr1d(i) = caux(i)
        end do
      else
        ! FILEIN names, appended as load_io_tag does
        do i = 1, nvals
          str = ''
          nchar = idm_rs_item_str(this%rs_handle, irsblk, item, i, str, &
                                  len(str))
          if (.not. idt%preserve_case) call upcase(str)
          call get_isize(idt%mf6varname, this%mf6_input%mempath, isize)
          if (isize < 0) then
            call mem_allocate(charstr1d, LINELENGTH, 1, idt%mf6varname, &
                              this%mf6_input%mempath)
            idx = 1
          else
            call mem_setptr(charstr1d, idt%mf6varname, this%mf6_input%mempath)
            call mem_reallocate(charstr1d, LINELENGTH, isize + 1, &
                                idt%mf6varname, this%mf6_input%mempath)
            idx = isize + 1
          end if
          charstr1d(idx) = str(1:LINELENGTH)
        end do
      end if
    case (RS_INTEGER_ARRAY, RS_DOUBLE_ARRAY, RS_NETCDF_ARRAY)
      call this%load_rs_array(idt, irsblk, item, nvals, &
                              kind == RS_NETCDF_ARRAY)
    case default
      write (errmsg, '(a,a)') 'Failure reading data for tag: ', trim(idt%tagname)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end select

    call expandarray(this%block_tags)
    this%block_tags(size(this%block_tags)) = trim(idt%tagname)
  end subroutine load_rs_item

  !> @brief Store a grid array read by the Rust loader or from the NetCDF file
  !<
  subroutine load_rs_array(this, idt, irsblk, item, nvals, netcdf)
    use ConstantsModule, only: LENMEMPATH
    use SimModule, only: store_error_filename
    use SourceCommonModule, only: get_shape_from_string
    use LoadNCInputModule, only: netcdf_read_array
    class(LoadMf6FileType) :: this
    type(InputParamDefinitionType), pointer, intent(in) :: idt
    integer(I4B), intent(in) :: irsblk
    integer(I4B), intent(in) :: item
    integer(I4B), intent(in) :: nvals
    logical(LGP), intent(in) :: netcdf !< array is in the NetCDF file
    integer(I4B), dimension(:), pointer, contiguous :: int1d
    integer(I4B), dimension(:, :), pointer, contiguous :: int2d
    integer(I4B), dimension(:, :, :), pointer, contiguous :: int3d
    real(DP), dimension(:), pointer, contiguous :: dbl1d
    real(DP), dimension(:, :), pointer, contiguous :: dbl2d
    real(DP), dimension(:, :, :), pointer, contiguous :: dbl3d
    integer(I4B), dimension(:), allocatable :: array_shape
    integer(I4B) :: nsize, i
    character(len=LENMEMPATH) :: mempath

    mempath = this%mf6_input%mempath

    ! array shape, as the parser loader determines it
    select case (idt%datatype)
    case ('INTEGER1D', 'DOUBLE1D')
      allocate (array_shape(1))
      if (idt%shape == 'NODES') then
        array_shape(1) = 1
        do i = 1, size(this%mshape)
          array_shape(1) = array_shape(1) * this%mshape(i)
        end do
      else
        deallocate (array_shape)
        call get_shape_from_string(idt%shape, array_shape, mempath)
      end if
    case default
      call get_shape_from_string(idt%shape, array_shape, mempath)
    end select
    nsize = 1
    do i = 1, size(array_shape)
      nsize = nsize * array_shape(i)
    end do
    if (nsize /= nvals .and. .not. netcdf) then
      write (errmsg, '(a,a,a,i0,a,i0,a)') 'Rust input loader read ', &
        trim(idt%tagname), ' with ', nvals, ' values; expected ', nsize, '.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if

    select case (idt%datatype)
    case ('INTEGER1D')
      call mem_allocate(int1d, array_shape(1), idt%mf6varname, mempath)
      if (netcdf) then
        call netcdf_read_array(int1d, this%mshape, idt, this%mf6_input, &
                               this%nc_vars, this%filename, this%iout)
      else
        call idm_rs_item_ints(this%rs_handle, irsblk, item, int1d, nsize)
      end if
      call idm_log_var(int1d, idt%tagname, mempath, this%iout)
      if (this%export .and. idt%blockname == 'GRIDDATA') then
        call idm_export(int1d, idt%tagname, mempath, idt%shape, this%iout)
      end if
    case ('INTEGER2D')
      call mem_allocate(int2d, array_shape(1), array_shape(2), &
                        idt%mf6varname, mempath)
      if (netcdf) then
        call netcdf_read_array(int2d, this%mshape, idt, this%mf6_input, &
                               this%nc_vars, this%filename, this%iout)
      else
        call idm_rs_item_ints(this%rs_handle, irsblk, item, int2d, nsize)
      end if
      call idm_log_var(int2d, idt%tagname, mempath, this%iout)
      if (this%export .and. idt%blockname == 'GRIDDATA') then
        call idm_export(int2d, idt%tagname, mempath, idt%shape, this%iout)
      end if
    case ('INTEGER3D')
      call mem_allocate(int3d, array_shape(1), array_shape(2), &
                        array_shape(3), idt%mf6varname, mempath)
      if (netcdf) then
        call netcdf_read_array(int3d, this%mshape, idt, this%mf6_input, &
                               this%nc_vars, this%filename, this%iout)
      else
        call idm_rs_item_ints(this%rs_handle, irsblk, item, int3d, nsize)
      end if
      call idm_log_var(int3d, idt%tagname, mempath, this%iout)
      if (this%export .and. idt%blockname == 'GRIDDATA') then
        call idm_export(int3d, idt%tagname, mempath, idt%shape, this%iout)
      end if
    case ('DOUBLE1D')
      call mem_allocate(dbl1d, array_shape(1), idt%mf6varname, mempath)
      if (netcdf) then
        call netcdf_read_array(dbl1d, this%mshape, idt, this%mf6_input, &
                               this%nc_vars, this%filename, this%iout)
      else
        call idm_rs_item_dbls(this%rs_handle, irsblk, item, dbl1d, nsize)
      end if
      call idm_log_var(dbl1d, idt%tagname, mempath, this%iout)
      if (this%export .and. idt%blockname == 'GRIDDATA') then
        call idm_export(dbl1d, idt%tagname, mempath, idt%shape, this%iout)
      end if
    case ('DOUBLE2D')
      call mem_allocate(dbl2d, array_shape(1), array_shape(2), &
                        idt%mf6varname, mempath)
      if (netcdf) then
        call netcdf_read_array(dbl2d, this%mshape, idt, this%mf6_input, &
                               this%nc_vars, this%filename, this%iout)
      else
        call idm_rs_item_dbls(this%rs_handle, irsblk, item, dbl2d, nsize)
      end if
      call idm_log_var(dbl2d, idt%tagname, mempath, this%iout)
      if (this%export .and. idt%blockname == 'GRIDDATA') then
        call idm_export(dbl2d, idt%tagname, mempath, idt%shape, this%iout)
      end if
    case ('DOUBLE3D')
      call mem_allocate(dbl3d, array_shape(1), array_shape(2), &
                        array_shape(3), idt%mf6varname, mempath)
      if (netcdf) then
        call netcdf_read_array(dbl3d, this%mshape, idt, this%mf6_input, &
                               this%nc_vars, this%filename, this%iout)
      else
        call idm_rs_item_dbls(this%rs_handle, irsblk, item, dbl3d, nsize)
      end if
      call idm_log_var(dbl3d, idt%tagname, mempath, this%iout)
      if (this%export .and. idt%blockname == 'GRIDDATA') then
        call idm_export(dbl3d, idt%tagname, mempath, idt%shape, this%iout)
      end if
    case default
      write (errmsg, '(a,a)') 'Failure reading data for tag: ', trim(idt%tagname)
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end select
  end subroutine load_rs_array

end module LoadMf6FileModule
