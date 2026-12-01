!> @brief Time-array series module.
!!
!! The arrays of a series and the averages taken from them are kept in Rust
!! (rust/src/utilities/time_series/time_array_series.rs).
!<
module TimeArraySeriesModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_funptr, c_funloc, &
                           c_loc, c_null_ptr, c_associated, c_f_pointer
  use ArrayReadersModule, only: ReadArray
  use BlockParserModule, only: BlockParserType
  use ConstantsModule, only: LINELENGTH, UNDEFINED, STEPWISE, LINEAR, &
                             LENTIMESERIESNAME, LENMODELNAME, LENMEMPATH, DONE
  use InputOutputModule, only: GetUnit, openfile
  use KindModule, only: DP, I4B
  use ListModule, only: ListType
  use MemoryHelperModule, only: create_mem_path
  use MemoryManagerModule, only: mem_setptr
  use SimVariablesModule, only: errmsg, idm_context
  use SimModule, only: count_errors, store_error, store_error_unit

  implicit none
  private
  public :: TimeArraySeriesType, ConstructTimeArraySeries, &
            CastAsTimeArraySeriesType, GetTimeArraySeriesFromList

  type TimeArraySeriesType
    ! -- Public members
    character(len=LENTIMESERIESNAME), public :: Name = ''
    ! -- Private members
    integer(I4B), private :: inunit = 0
    integer(I4B), private :: iout = 0
    integer(I4B), private :: iMethod = UNDEFINED
    real(DP), private :: sfac = DONE
    character(len=LINELENGTH), private :: dataFile = ''
    logical, private :: autoDeallocate = .true.
    character(len=LENMODELNAME) :: modelname
    type(BlockParserType), private :: parser
    integer(I4B), private :: ndim = 0 !< model shape dimensions
    integer(I4B), private :: ncol = 0 !< columns per layer
    integer(I4B), private :: nrow = 0 !< rows per layer
    integer(I4B), private :: nodesperlayer = 0 !< values in each array
    type(c_ptr), private :: rs = c_null_ptr !< arrays in Rust

  contains

    ! -- Public procedures
    procedure, public :: tas_init
    procedure, public :: GetAverageValues
    procedure, public :: GetInunit
    procedure, public :: da => tas_da
  end type TimeArraySeriesType

  interface
    function tas_rs_new(method, sfac, iauto, nvals) result(h) &
      bind(C, name='tas_rs_new')
      import :: c_ptr, c_int, c_double
      integer(c_int), value :: method, iauto, nvals
      real(c_double), value :: sfac
      type(c_ptr) :: h
    end function tas_rs_new
    subroutine tas_rs_destroy(h) bind(C, name='tas_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine tas_rs_destroy
    function tas_rs_read_next_array(h, read, ctx) result(iok) &
      bind(C, name='tas_rs_read_next_array')
      import :: c_ptr, c_funptr, c_int
      type(c_ptr), value :: h, ctx
      type(c_funptr), value :: read
      integer(c_int) :: iok
    end function tas_rs_read_next_array
    function tas_rs_average_values(h, nvals, values, time0, time1, read, &
                                   ctx) result(istat) &
      bind(C, name='tas_rs_average_values')
      import :: c_ptr, c_funptr, c_int, c_double
      type(c_ptr), value :: h, ctx
      integer(c_int), value :: nvals
      real(c_double), dimension(*), intent(inout) :: values
      real(c_double), value :: time0, time1
      type(c_funptr), value :: read
      integer(c_int) :: istat
    end function tas_rs_average_values
  end interface

contains

  ! -- Constructor for TimeArraySeriesType

  !> @brief Allocate a new TimeArraySeriesType object.
  !<
  subroutine ConstructTimeArraySeries(newTas, filename)
    ! -- dummy
    type(TimeArraySeriesType), pointer, intent(out) :: newTas
    character(len=*), intent(in) :: filename
    ! -- local
    logical :: lex
    ! -- formats
10  format('Error: Time-array-series file "', a, '" does not exist.')
    !
    ! -- Allocate a new object of type TimeArraySeriesType
    allocate (newTas)
    !
    ! -- Ensure that input file exists
    inquire (file=filename, exist=lex)
    if (.not. lex) then
      write (errmsg, 10) trim(filename)
      call store_error(errmsg, terminate=.TRUE.)
    end if
    newTas%datafile = filename
  end subroutine ConstructTimeArraySeries

  ! -- Public procedures

  !> @brief Initialize the time array series
  !<
  subroutine tas_init(this, fname, modelname, iout, tasname, autoDeallocate)
    ! -- dummy
    class(TimeArraySeriesType), target, intent(inout) :: this
    character(len=*), intent(in) :: fname
    character(len=*), intent(in) :: modelname
    integer(I4B), intent(in) :: iout
    character(len=*), intent(inout) :: tasname
    logical, optional, intent(in) :: autoDeallocate
    ! -- local
    integer(I4B) :: istatus
    integer(I4B) :: ierr
    integer(I4B) :: inunit
    integer(I4B) :: iauto
    character(len=40) :: keyword, keyvalue
    character(len=LENMEMPATH) :: mempath
    integer(I4B), dimension(:), contiguous, pointer :: mshape
    logical :: found, continueread, endOfBlock
    !
    ! -- initialize some variables
    if (present(autoDeallocate)) this%autoDeallocate = autoDeallocate
    this%dataFile = fname
    !
    ! -- assign members
    this%modelname = modelname
    this%iout = iout
    !
    ! -- open time-array series input file
    inunit = GetUnit()
    this%inunit = inunit
    call openfile(inunit, 0, fname, 'TAS6')
    !
    ! -- initialize block parser
    call this%parser%Initialize(this%inunit, this%iout)
    !
    ! -- read ATTRIBUTES block
    continueread = .false.
    ierr = 0
    !
    ! -- get BEGIN line of ATTRIBUTES block
    call this%parser%GetBlock('ATTRIBUTES', found, ierr, &
                              supportOpenClose=.true.)
    if (.not. found) then
      errmsg = 'Error: Attributes block not found in file: '// &
               trim(fname)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- parse ATTRIBUTES entries
    do
      ! -- read line from input
      call this%parser%GetNextLine(endOfBlock)
      if (endOfBlock) exit
      !
      ! -- get the keyword
      call this%parser%GetStringCaps(keyword)
      !
      ! -- get the word following the keyword (the key value)
      call this%parser%GetStringCaps(keyvalue)
      select case (keyword)
      case ('NAME')
        this%Name = keyvalue
        tasname = keyvalue
      case ('METHOD')
        select case (keyvalue)
        case ('STEPWISE')
          this%iMethod = STEPWISE
        case ('LINEAR')
          this%iMethod = LINEAR
        case default
          errmsg = 'Unknown interpolation method: "'//trim(keyvalue)//'"'
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end select
      case ('AUTODEALLOCATE')
        this%autoDeallocate = (keyvalue == 'TRUE')
      case ('SFAC')
        read (keyvalue, *, iostat=istatus) this%sfac
        if (istatus /= 0) then
          errmsg = 'Error reading numeric SFAC value from "'//trim(keyvalue) &
                   //'"'
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
      case default
        errmsg = 'Unknown option found in ATTRIBUTES block: "'// &
                 trim(keyword)//'"'
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      end select
    end do
    !
    ! -- ensure that NAME and METHOD have been specified
    if (this%Name == '') then
      errmsg = 'Name not specified for time array series in file: '// &
               trim(this%dataFile)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    if (this%iMethod == UNDEFINED) then
      errmsg = 'Interpolation method not specified for time'// &
               ' array series in file: '//trim(this%dataFile)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- handle any errors encountered so far
    if (count_errors() > 0) then
      errmsg = 'Error(s) encountered initializing time array series from file: ' &
               //trim(this%dataFile)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- get array dimensions from the model shape
    mempath = create_mem_path(component=this%modelname, context=idm_context)
    call mem_setptr(mshape, 'MODEL_SHAPE', mempath)
    this%ndim = size(mshape)
    if (this%ndim == 2) then
      this%nodesperlayer = mshape(2)
      this%nrow = 1
      this%ncol = mshape(2)
    else if (this%ndim == 3) then
      this%nodesperlayer = mshape(2) * mshape(3)
      this%nrow = mshape(2)
      this%ncol = mshape(3)
    else
      errmsg = 'Time array series is not supported for selected &
               &discretization type.'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- create the series in Rust
    iauto = 0
    if (this%autoDeallocate) iauto = 1
    this%rs = tas_rs_new(this%iMethod, this%sfac, iauto, this%nodesperlayer)
    !
    ! -- try to read first time array
    if (tas_rs_read_next_array(this%rs, c_funloc(tas_read_array), &
                               tas_ctx(this)) == 0) then
      errmsg = 'Error encountered reading time-array data from file: '// &
               trim(this%dataFile)
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
  end subroutine tas_init

  !> @brief Populate an array time-weighted average value for a specified time
  !! span
  !<
  subroutine GetAverageValues(this, nvals, values, time0, time1)
    ! -- dummy
    class(TimeArraySeriesType), target, intent(inout) :: this
    integer(I4B), intent(in) :: nvals
    real(DP), dimension(nvals), intent(inout) :: values
    real(DP), intent(in) :: time0
    real(DP), intent(in) :: time1
    ! -- local
    integer(I4B) :: istat
    ! -- formats
10  format('Error getting array at time ', g10.3, &
           ' for time-array series "', a, '"')
20  format('Error encountered while performing integration', &
           ' for time-array series "', a, '" for time interval: ', &
           g12.5, ' to ', g12.5)
    !
    istat = tas_rs_average_values(this%rs, nvals, values, time0, time1, &
                                  c_funloc(tas_read_array), tas_ctx(this))
    select case (istat)
    case (1)
      write (errmsg, 10) time0, trim(this%Name)
      call store_error(errmsg)
      call store_error_unit(this%inunit)
    case (2)
      write (errmsg, 20) trim(this%Name), time0, time1
      call store_error(errmsg)
      call store_error_unit(this%inunit)
    case (3)
      write (errmsg, 20) trim(this%Name), time0, time1
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    case (4)
      call store_error('probable programming error in &
                       &get_latest_preceding_node', &
                       terminate=.TRUE.)
    end select
  end subroutine GetAverageValues

  !> @brief Return unit number
  !<
  function GetInunit(this)
    ! -- return
    integer(I4B) :: GetInunit
    ! -- dummy
    class(TimeArraySeriesType) :: this
    !
    GetInunit = this%inunit
  end function GetInunit

  ! -- Private procedures

  !> @brief Address of a time-array series for the array reader
  !<
  function tas_ctx(tas) result(ctx)
    type(TimeArraySeriesType), target, intent(inout) :: tas
    type(c_ptr) :: ctx

    ctx = c_loc(tas)
  end function tas_ctx

  !> @brief Read the next TIME block into time and vals; 0 if none
  !<
  function tas_read_array(ctx, n, time, vals) result(iok) bind(C)
    type(c_ptr), value :: ctx !< the time-array series
    integer(c_int), value :: n !< number of values
    real(c_double), intent(out) :: time !< array time
    type(c_ptr), value :: vals !< array values
    integer(c_int) :: iok
    ! -- local
    type(TimeArraySeriesType), pointer :: tas
    real(DP), dimension(:), pointer, contiguous :: arr
    integer(I4B) :: ierr
    logical :: lopen, isFound

    iok = 0
    call c_f_pointer(ctx, tas)
    call c_f_pointer(vals, arr, [n])
    inquire (unit=tas%inunit, opened=lopen)
    if (lopen) then
      call tas%parser%GetBlock('TIME', isFound, ierr, &
                               supportOpenClose=.false.)
      if (isFound) then
        time = tas%parser%GetDouble()
        call ReadArray(tas%parser%iuactive, arr, tas%Name, tas%ndim, &
                       tas%ncol, tas%nrow, 1, tas%nodesperlayer, tas%iout, &
                       0, 0)
        iok = 1
        !
        ! -- make sure block is closed
        call tas%parser%terminateblock()
      end if
    end if
  end function tas_read_array

  !> @brief Deallocate memory
  !<
  subroutine tas_da(this)
    ! -- dummy
    class(TimeArraySeriesType), intent(inout) :: this
    !
    if (c_associated(this%rs)) call tas_rs_destroy(this%rs)
    this%rs = c_null_ptr
  end subroutine tas_da

  ! -- Procedures not type-bound

  !> @brief Cast an unlimited polymorphic object as class(TimeArraySeriesType)
  !<
  function CastAsTimeArraySeriesType(obj) result(res)
    ! -- dummy
    class(*), pointer, intent(inout) :: obj
    ! -- return
    type(TimeArraySeriesType), pointer :: res
    !
    res => null()
    if (.not. associated(obj)) return
    !
    select type (obj)
    type is (TimeArraySeriesType)
      res => obj
    end select
  end function CastAsTimeArraySeriesType

  !> @brief Get time array from list
  !<
  function GetTimeArraySeriesFromList(list, indx) result(res)
    ! -- dummy
    type(ListType), intent(inout) :: list
    integer, intent(in) :: indx
    ! -- return
    type(TimeArraySeriesType), pointer :: res
    ! -- local
    class(*), pointer :: obj
    !
    obj => list%GetItem(indx)
    res => CastAsTimeArraySeriesType(obj)
  end function GetTimeArraySeriesFromList

end module TimeArraySeriesModule
