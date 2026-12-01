!> @brief Time series read from time-series files
!!
!! The records of each file and the values interpolated from them are kept
!! in Rust (rust/src/utilities/time_series/time_series.rs); the file is
!! read here, one line at a time as Rust needs it.
!<
module TimeSeriesModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_funptr, c_funloc, &
                           c_loc, c_null_ptr, c_associated, c_f_pointer
  use KindModule, only: DP, I4B
  use BlockParserModule, only: BlockParserType
  use ConstantsModule, only: LINELENGTH, UNDEFINED, STEPWISE, LINEAR, &
                             LINEAREND, LENTIMESERIESNAME, LENHUGELINE, &
                             DONE
  use InputOutputModule, only: GetUnit, openfile, ParseLine, upcase
  use ListModule, only: ListType
  use SimVariablesModule, only: errmsg
  use SimModule, only: count_errors, store_error, &
                       store_error_unit

  private
  public :: TimeSeriesType, TimeSeriesFileType, ConstructTimeSeriesFile, &
            TimeSeriesContainerType, AddTimeSeriesFileToList, &
            GetTimeSeriesFileFromList, CastAsTimeSeriesFileClass, &
            SameTimeSeries

  type TimeSeriesType
    ! -- Public members
    integer(I4B), public :: iMethod = UNDEFINED
    character(len=LENTIMESERIESNAME), public :: Name = ''
    ! -- Private members
    real(DP), private :: sfac = DONE
    logical, public :: autoDeallocate = .true.
    integer(I4B), private :: idx = 0 !< number of the series in its file
    class(TimeSeriesFileType), pointer, private :: tsfile => null()

  contains

    ! -- Public procedures
    procedure, public :: FindLatestTime
    procedure, public :: GetValue
    procedure, public :: InitializeTimeSeries => initialize_time_series
    ! -- Private procedures
    procedure, private :: initialize_time_series
  end type TimeSeriesType

  type TimeSeriesFileType
    ! -- Private members
    integer(I4B), public :: inunit = 0
    integer(I4B), public :: iout = 0
    integer(I4B), public :: nTimeSeries = 0
    character(len=LINELENGTH), public :: datafile = ''
    type(TimeSeriesType), dimension(:), &
      pointer, contiguous, public :: timeSeries => null()
    type(BlockParserType), pointer, public :: parser
    type(c_ptr), private :: rs = c_null_ptr !< records in Rust

  contains

    ! -- Public procedures
    procedure, public :: Count
    procedure, public :: Initializetsfile
    procedure, public :: GetTimeSeries
    procedure, public :: da => tsf_da
    ! -- Private procedures
    procedure, private :: read_tsfile_line
  end type TimeSeriesFileType

  type TimeSeriesContainerType
    ! -- Public members
    type(TimeSeriesType), pointer, public :: timeSeries => null()
  end type TimeSeriesContainerType

  interface
    function ts_rs_new(nseries) result(h) bind(C, name='ts_rs_new')
      import :: c_ptr, c_int
      integer(c_int), value :: nseries
      type(c_ptr) :: h
    end function ts_rs_new
    subroutine ts_rs_destroy(h) bind(C, name='ts_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine ts_rs_destroy
    subroutine ts_rs_set_series(h, k, method, sfac, iauto) &
      bind(C, name='ts_rs_set_series')
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h
      integer(c_int), value :: k, method, iauto
      real(c_double), value :: sfac
    end subroutine ts_rs_set_series
    function ts_rs_read_line(h, read, ctx) result(iok) &
      bind(C, name='ts_rs_read_line')
      import :: c_ptr, c_int, c_funptr
      type(c_ptr), value :: h
      type(c_funptr), value :: read
      type(c_ptr), value :: ctx
      integer(c_int) :: iok
    end function ts_rs_read_line
    function ts_rs_get_value(h, k, time0, time1, iextend, read, ctx, value, &
                             errtime) result(istat) &
      bind(C, name='ts_rs_get_value')
      import :: c_ptr, c_int, c_double, c_funptr
      type(c_ptr), value :: h
      integer(c_int), value :: k
      real(c_double), value :: time0, time1
      integer(c_int), value :: iextend
      type(c_funptr), value :: read
      type(c_ptr), value :: ctx
      real(c_double), intent(out) :: value, errtime
      integer(c_int) :: istat
    end function ts_rs_get_value
    function ts_rs_latest_time(h, k, iread, read, ctx) result(t) &
      bind(C, name='ts_rs_latest_time')
      import :: c_ptr, c_int, c_double, c_funptr
      type(c_ptr), value :: h
      integer(c_int), value :: k, iread
      type(c_funptr), value :: read
      type(c_ptr), value :: ctx
      real(c_double) :: t
    end function ts_rs_latest_time
    function ts_rs_same_series(h, k, h2, k2) result(isame) &
      bind(C, name='ts_rs_same_series')
      import :: c_ptr, c_int
      type(c_ptr), value :: h, h2
      integer(c_int), value :: k, k2
      integer(c_int) :: isame
    end function ts_rs_same_series
  end interface

contains

  ! -- non-type-bound procedures

  !> @brief Construct time series file
  !<
  subroutine ConstructTimeSeriesFile(newTimeSeriesFile)
    ! -- dummy
    type(TimeSeriesFileType), pointer, intent(inout) :: newTimeSeriesFile
    !
    allocate (newTimeSeriesFile)
    allocate (newTimeSeriesFile%parser)
  end subroutine ConstructTimeSeriesFile

  !> @brief Cast an unlimited polymorphic object as class(TimeSeriesFileType)
  !<
  function CastAsTimeSeriesFileType(obj) result(res)
    ! -- dummy
    class(*), pointer, intent(inout) :: obj
    ! -- return
    type(TimeSeriesFileType), pointer :: res
    !
    res => null()
    if (.not. associated(obj)) return
    !
    select type (obj)
    type is (TimeSeriesFileType)
      res => obj
    end select
  end function CastAsTimeSeriesFileType

  !> @brief Cast an unlimited polymorphic object as class(TimeSeriesFileType)
  !<
  function CastAsTimeSeriesFileClass(obj) result(res)
    ! -- dummy
    class(*), pointer, intent(inout) :: obj
    ! -- return
    type(TimeSeriesFileType), pointer :: res
    !
    res => null()
    if (.not. associated(obj)) return
    !
    select type (obj)
    class is (TimeSeriesFileType)
      res => obj
    end select
  end function CastAsTimeSeriesFileClass

  !> @brief Add time series file to list
  !<
  subroutine AddTimeSeriesFileToList(list, tsfile)
    ! -- dummy
    type(ListType), intent(inout) :: list
    class(TimeSeriesFileType), pointer, intent(inout) :: tsfile
    ! -- local
    class(*), pointer :: obj => null()
    !
    obj => tsfile
    call list%Add(obj)
  end subroutine AddTimeSeriesFileToList

  !> @brief Get time series from list
  !<
  function GetTimeSeriesFileFromList(list, idx) result(res)
    ! -- dummy
    type(ListType), intent(inout) :: list
    integer(I4B), intent(in) :: idx
    ! -- return
    type(TimeSeriesFileType), pointer :: res
    ! -- local
    class(*), pointer :: obj => null()
    !
    obj => list%GetItem(idx)
    res => CastAsTimeSeriesFileType(obj)
    !
    if (.not. associated(res)) then
      res => CastAsTimeSeriesFileClass(obj)
    end if
  end function GetTimeSeriesFileFromList

  !> @brief Compare two time series; if they are identical, return true
  !<
  function SameTimeSeries(ts1, ts2) result(same)
    ! -- dummy
    type(TimeSeriesType), intent(in) :: ts1
    type(TimeSeriesType), intent(in) :: ts2
    ! -- return
    logical :: same
    !
    same = ts_rs_same_series(ts1%tsfile%rs, ts1%idx, ts2%tsfile%rs, &
                             ts2%idx) /= 0
  end function SameTimeSeries

  ! Type-bound procedures of TimeSeriesType

  !> @brief Get time series value
  !!
  !! If iMethod is STEPWISE or LINEAR:
  !!     Return a time-weighted average value for a specified time span.
  !! If iMethod is LINEAREND:
  !!     Return value at time1. Time0 argument is ignored.
  !! Units: (ts-value-unit)
  !<
  function GetValue(this, time0, time1, extendToEndOfSimulation)
    ! -- return
    real(DP) :: GetValue
    ! -- dummy
    class(TimeSeriesType), intent(inout) :: this
    real(DP), intent(in) :: time0
    real(DP), intent(in) :: time1
    logical, intent(in), optional :: extendToEndOfSimulation
    ! -- local
    integer(I4B) :: iextend, istat
    real(DP) :: value, errtime
    ! -- formats
10  format('Error getting value at time ', g10.3, ' for time series "', a, '"')
20  format('Error encountered while performing integration', &
           ' for time series "', a, '" for time interval: ', g12.5, ' to ', g12.5)
    !
    iextend = 0
    if (present(extendToEndOfSimulation)) then
      if (extendToEndOfSimulation) iextend = 1
    end if
    !
    ! -- average for STEPWISE and LINEAR, value at time1 for LINEAREND
    value = 0.0_DP
    errtime = 0.0_DP
    istat = ts_rs_get_value(this%tsfile%rs, this%idx, time0, time1, iextend, &
                            c_funloc(tsf_read_line), &
                            c_loc(this%tsfile%parser), value, errtime)
    select case (istat)
    case (1)
      write (errmsg, 10) errtime, trim(this%Name)
      call store_error(errmsg, terminate=.TRUE.)
    case (2)
      write (errmsg, 20) trim(this%Name), time0, time1
      call store_error(errmsg, terminate=.TRUE.)
    case (3)
      call store_error('probable programming error in &
                       &get_latest_preceding_node', &
                       terminate=.TRUE.)
    end select
    GetValue = value
  end function GetValue

  !> @brief Initialize time series
  !!
  !! Open time-series file and read options and first time-series record.
  !<
  subroutine initialize_time_series(this, tsfile, name, autoDeallocate)
    ! -- dummy
    class(TimeSeriesType), intent(inout) :: this
    class(TimeSeriesFileType), target :: tsfile
    character(len=*), intent(in) :: name
    logical, intent(in), optional :: autoDeallocate
    ! -- local
    character(len=LENTIMESERIESNAME) :: tsNameTemp
    !
    ! -- Assign the time-series tsfile, name, and autoDeallocate
    this%tsfile => tsfile
    ! Store time-series name as all caps
    tsNameTemp = name
    call UPCASE(tsNameTemp)
    this%Name = tsNameTemp
    !
    this%iMethod = UNDEFINED
    !
    if (present(autoDeallocate)) this%autoDeallocate = autoDeallocate
    !
    ! -- ensure that NAME has been specified
    if (this%Name == '') then
      errmsg = 'Name not specified for time series.'
      call store_error(errmsg, terminate=.TRUE.)
    end if
  end subroutine initialize_time_series

  !> @brief Find latest time
  !<
  function FindLatestTime(this, readToEnd) result(endtime)
    ! -- dummy
    class(TimeSeriesType), intent(inout) :: this
    logical, intent(in), optional :: readToEnd
    ! -- return
    real(DP) :: endtime
    ! -- local
    integer(I4B) :: iread
    !
    iread = 0
    if (present(readToEnd)) then
      if (readToEnd) iread = 1
    end if
    endtime = ts_rs_latest_time(this%tsfile%rs, this%idx, iread, &
                                c_funloc(tsf_read_line), &
                                c_loc(this%tsfile%parser))
  end function FindLatestTime

! Type-bound procedures of TimeSeriesFileType

  !> @brief Count number of time series
  !<
  function Count(this)
    ! -- return
    integer(I4B) :: Count
    ! -- dummy
    class(TimeSeriesFileType) :: this
    !
    if (associated(this%timeSeries)) then
      Count = size(this%timeSeries)
    else
      Count = 0
    end if
  end function Count

  !> @brief Get time series
  !<
  function GetTimeSeries(this, indx) result(res)
    ! -- dummy
    class(TimeSeriesFileType) :: this
    integer(I4B), intent(in) :: indx
    ! -- return
    type(TimeSeriesType), pointer :: res
    !
    res => null()
    if (indx > 0 .and. indx <= this%nTimeSeries) then
      res => this%timeSeries(indx)
    end if
  end function GetTimeSeries

  !> @brief Open time-series tsfile file and read options and first record,
  !! which may contain data to define multiple time series.
  !<
  subroutine Initializetsfile(this, filename, iout, autoDeallocate)
    ! -- dummy
    class(TimeSeriesFileType), target, intent(inout) :: this
    character(len=*), intent(in) :: filename
    integer(I4B), intent(in) :: iout
    logical, optional, intent(in) :: autoDeallocate
    ! -- local
    integer(I4B) :: iMethod, istatus, j, nwords, iauto
    integer(I4B) :: ierr, inunit
    logical :: autoDeallocateLocal = .true.
    logical :: continueread, found, endOfBlock
    logical :: methodWasSet
    real(DP) :: sfaclocal
    character(len=40) :: keyword, keyvalue
    character(len=:), allocatable :: line
    character(len=LENTIMESERIESNAME), allocatable, dimension(:) :: words
    !
    ! -- Initialize some variables
    if (present(autoDeallocate)) autoDeallocateLocal = autoDeallocate
    iMethod = UNDEFINED
    methodWasSet = .false.
    !
    ! -- Assign members
    this%iout = iout
    this%datafile = filename
    !
    ! -- Open the time-series tsfile input file
    this%inunit = GetUnit()
    inunit = this%inunit
    call openfile(inunit, 0, filename, 'TS6')
    !
    ! -- Initialize block parser
    call this%parser%Initialize(this%inunit, this%iout)
    !
    ! -- Read the ATTRIBUTES block and count time series
    continueread = .false.
    ierr = 0
    !
    ! -- get BEGIN line of ATTRIBUTES block
    call this%parser%GetBlock('ATTRIBUTES', found, ierr, &
                              supportOpenClose=.true.)
    if (ierr /= 0) then
      ! end of file
      errmsg = 'End-of-file encountered while searching for'// &
               ' ATTRIBUTES in time-series '// &
               'input file "'//trim(this%datafile)//'"'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    elseif (.not. found) then
      errmsg = 'ATTRIBUTES block not found in time-series '// &
               'tsfile input file "'//trim(this%datafile)//'"'
      call store_error(errmsg)
      call this%parser%StoreErrorUnit()
    end if
    !
    ! -- parse ATTRIBUTES entries
    do
      ! -- read a line from input
      call this%parser%GetNextLine(endOfBlock)
      if (endOfBlock) exit
      !
      ! -- get the keyword
      call this%parser%GetStringCaps(keyword)
      !
      ! support either NAME or NAMES as equivalent keywords
      if (keyword == 'NAMES') keyword = 'NAME'
      !
      if (keyword /= 'NAME' .and. keyword /= 'METHODS' .and. &
          keyword /= 'SFACS') then
        ! -- get the word following the keyword (the key value)
        call this%parser%GetStringCaps(keyvalue)
      end if
      !
      select case (keyword)
      case ('NAME')
!        line = line(istart:linelen)
        call this%parser%GetRemainingLine(line)
        call ParseLine(line, nwords, words, this%parser%iuactive)
        this%nTimeSeries = nwords
        ! -- Allocate the timeSeries array and initialize each
        !    time series.
        allocate (this%timeSeries(this%nTimeSeries))
        do j = 1, this%nTimeSeries
          call this%timeSeries(j)%initialize_time_series(this, words(j), &
                                                         autoDeallocateLocal)
        end do
      case ('METHOD')
        methodWasSet = .true.
        if (this%nTimeSeries == 0) then
          errmsg = 'Error: NAME attribute not provided before METHOD in file: ' &
                   //trim(filename)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        select case (keyvalue)
        case ('STEPWISE')
          iMethod = STEPWISE
        case ('LINEAR')
          iMethod = LINEAR
        case ('LINEAREND')
          iMethod = LINEAREND
        case default
          errmsg = 'Unknown interpolation method: "'//trim(keyvalue)//'"'
          call store_error(errmsg)
        end select
        do j = 1, this%nTimeSeries
          this%timeSeries(j)%iMethod = iMethod
        end do
      case ('METHODS')
        methodWasSet = .true.
        if (this%nTimeSeries == 0) then
          errmsg = 'Error: NAME attribute not provided before METHODS in file: ' &
                   //trim(filename)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        call this%parser%GetRemainingLine(line)
        call ParseLine(line, nwords, words, this%parser%iuactive)
        if (nwords < this%nTimeSeries) then
          errmsg = 'METHODS attribute does not list a method for'// &
                   ' all time series.'
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        do j = 1, this%nTimeSeries
          call upcase(words(j))
          select case (words(j))
          case ('STEPWISE')
            iMethod = STEPWISE
          case ('LINEAR')
            iMethod = LINEAR
          case ('LINEAREND')
            iMethod = LINEAREND
          case default
            errmsg = 'Unknown interpolation method: "'//trim(words(j))//'"'
            call store_error(errmsg)
          end select
          this%timeSeries(j)%iMethod = iMethod
        end do
      case ('SFAC')
        if (this%nTimeSeries == 0) then
          errmsg = 'NAME attribute not provided before SFAC in file: ' &
                   //trim(filename)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        read (keyvalue, *, iostat=istatus) sfaclocal
        if (istatus /= 0) then
          errmsg = 'Error reading numeric value from: "'//trim(keyvalue)//'"'
          call store_error(errmsg)
        end if
        do j = 1, this%nTimeSeries
          this%timeSeries(j)%sfac = sfaclocal
        end do
      case ('SFACS')
        if (this%nTimeSeries == 0) then
          errmsg = 'NAME attribute not provided before SFACS in file: ' &
                   //trim(filename)
          call store_error(errmsg)
          call this%parser%StoreErrorUnit()
        end if
        do j = 1, this%nTimeSeries
          sfaclocal = this%parser%GetDouble()
          this%timeSeries(j)%sfac = sfaclocal
        end do
      case ('AUTODEALLOCATE')
        do j = 1, this%nTimeSeries
          this%timeSeries(j)%autoDeallocate = (keyvalue == 'TRUE')
        end do
      case default
        errmsg = 'Unknown option found in ATTRIBUTES block: "'// &
                 trim(keyword)//'"'
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      end select
    end do
    !
    ! -- Pass the series attributes to Rust, which keeps the records
    this%rs = ts_rs_new(this%nTimeSeries)
    do j = 1, this%nTimeSeries
      this%timeSeries(j)%idx = j
      iauto = 0
      if (this%timeSeries(j)%autoDeallocate) iauto = 1
      call ts_rs_set_series(this%rs, j, this%timeSeries(j)%iMethod, &
                            this%timeSeries(j)%sfac, iauto)
    end do
    !
    ! -- Get TIMESERIES block
    call this%parser%GetBlock('TIMESERIES', found, ierr, &
                              supportOpenClose=.true.)
    !
    ! -- Read the first line of time-series data
    if (.not. this%read_tsfile_line()) then
      errmsg = 'Error: No time-series data contained in file: '// &
               trim(this%datafile)
      call store_error(errmsg)
    end if
    !
    ! -- Ensure method was set
    if (.not. methodWasSet) then
      errmsg = 'Interpolation method was not set.  METHOD or METHODS &
      &must be specified in the ATTRIBUTES block for this time series file.'
      call store_error(errmsg)
    end if
    !
    ! -- Clean up and return
    if (allocated(words)) deallocate (words)
    !
    if (count_errors() > 0) then
      call this%parser%StoreErrorUnit()
    end if
  end subroutine Initializetsfile

  !> @brief Read time series file line
  logical function read_tsfile_line(this)
    ! -- dummy
    class(TimeSeriesFileType), target, intent(inout) :: this
    !
    read_tsfile_line = ts_rs_read_line(this%rs, c_funloc(tsf_read_line), &
                                       c_loc(this%parser)) /= 0
  end function read_tsfile_line

  !> @brief Read the time and the value of each series from the next line
  !!
  !! Returns 0 at the end of the TIMESERIES block.
  !<
  function tsf_read_line(ctx, n, time, vals) result(iok) bind(C)
    ! -- dummy
    type(c_ptr), value :: ctx !< parser of the file
    integer(c_int), value :: n !< number of series
    real(c_double), intent(out) :: time !< time of the line
    real(c_double), dimension(*), intent(inout) :: vals !< values
    ! -- return
    integer(c_int) :: iok
    ! -- local
    type(BlockParserType), pointer :: parser
    logical :: endOfBlock
    integer(I4B) :: i
    !
    iok = 0
    call c_f_pointer(ctx, parser)
    !
    ! -- Get an arbitrary length, non-comment, non-blank line
    !    from the input file.
    call parser%GetNextLine(endOfBlock)
    !
    ! -- Check if we've reached the end of the TIMESERIES block
    if (endOfBlock) then
      return
    end if
    !
    ! -- Get the time and the values
    time = parser%GetDouble()
    do i = 1, n
      vals(i) = parser%GetDouble()
    end do
    iok = 1
  end function tsf_read_line

  !> @brief Deallocate memory
  !<
  subroutine tsf_da(this)
    ! -- dummy
    class(TimeSeriesFileType), intent(inout) :: this
    !
    if (c_associated(this%rs)) call ts_rs_destroy(this%rs)
    this%rs = c_null_ptr
    deallocate (this%timeSeries)
    deallocate (this%parser)
  end subroutine tsf_da

end module TimeSeriesModule
