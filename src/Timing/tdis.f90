!stress periods and time stepping is handled by these routines
!convert this to a derived type?  May not be necessary since only
!one of them is needed.

module TdisModule

  use KindModule, only: DP, I4B, LGP
  use SimVariablesModule, only: iout, isim_level
  use ConstantsModule, only: LINELENGTH, LENDATETIME, LENMEMPATH, VALL
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use AdaptiveTimeStepModule, only: AtsType, AtsRecordType
  use AtsFactoryModule, only: create_ats
  !
  implicit none
  !
  private
  public :: tdis_cr
  public :: tdis_set_counters
  public :: tdis_set_timestep
  public :: tdis_delt_reset
  public :: tdis_ot
  public :: tdis_da
  public :: ats
  !
  integer(I4B), public, pointer :: nper => null() !< number of stress period
  integer(I4B), public, pointer :: itmuni => null() !< flag indicating time units
  integer(I4B), public, pointer :: kper => null() !< current stress period number
  integer(I4B), public, pointer :: kstp => null() !< current time step number
  integer(I4B), public, pointer :: inats => null() !< flag indicating ats active for simulation
  logical(LGP), public, pointer :: readnewdata => null() !< flag indicating time to read new data
  logical(LGP), public, pointer :: endofperiod => null() !< flag indicating end of stress period
  logical(LGP), public, pointer :: endofsimulation => null() !< flag indicating end of simulation
  real(DP), public, pointer :: delt => null() !< length of the current time step
  real(DP), public, pointer :: pertim => null() !< time relative to start of stress period
  real(DP), public, pointer :: topertim => null() !< simulation time at start of stress period
  real(DP), public, pointer :: totim => null() !< time relative to start of simulation
  real(DP), public, pointer :: totimc => null() !< simulation time at start of time step
  real(DP), public, pointer :: deltsav => null() !< saved value for delt, used for subtiming
  real(DP), public, pointer :: totimsav => null() !< saved value for totim, used for subtiming
  real(DP), public, pointer :: pertimsav => null() !< saved value for pertim, used for subtiming
  real(DP), public, pointer :: totalsimtime => null() !< time at end of simulation
  real(DP), public, dimension(:), pointer, contiguous :: perlen => null() !< length of each stress period
  integer(I4B), public, dimension(:), pointer, contiguous :: nstp => null() !< number of time steps in each stress period
  real(DP), public, dimension(:), pointer, contiguous :: tsmult => null() !< time step multiplier for each stress period
  character(len=LENDATETIME), public, pointer :: datetime0 => null() !< starting date and time for the simulation
  character(len=LENMEMPATH), pointer :: input_mempath => null() !< input context mempath for tdis
  character(len=LINELENGTH), pointer :: input_fname => null() !< input filename for tdis

  class(AtsType), pointer :: ats => null()

  !> @brief Time step counters, flags, and times, as passed to Rust
  !<
  type, bind(C) :: ClockType
    integer(c_int) :: kper
    integer(c_int) :: kstp
    integer(c_int) :: readnewdata
    integer(c_int) :: endofperiod
    integer(c_int) :: endofsimulation
    real(c_double) :: delt
    real(c_double) :: pertim
    real(c_double) :: topertim
    real(c_double) :: totim
    real(c_double) :: totimc
    real(c_double) :: totimsav
    real(c_double) :: pertimsav
    real(c_double) :: totalsimtime
  end type ClockType

  interface
    subroutine tdis_rs_set_counters(c) bind(C, name='tdis_rs_set_counters')
      import :: ClockType
      type(ClockType), intent(inout) :: c
    end subroutine tdis_rs_set_counters
    subroutine tdis_rs_start_step(c) bind(C, name='tdis_rs_start_step')
      import :: ClockType
      type(ClockType), intent(inout) :: c
    end subroutine tdis_rs_start_step
    subroutine tdis_rs_set_delt(c, nper, perlen, nstp, tsmult) &
      bind(C, name='tdis_rs_set_delt')
      import :: ClockType, c_int, c_double
      type(ClockType), intent(inout) :: c
      integer(c_int), value, intent(in) :: nper
      real(c_double), dimension(*), intent(in) :: perlen, tsmult
      integer(c_int), dimension(*), intent(in) :: nstp
    end subroutine tdis_rs_set_delt
    subroutine tdis_rs_advance(c, nper, perlen, nstp, tsmult, ats) &
      bind(C, name='tdis_rs_advance')
      import :: ClockType, c_int, c_double, c_ptr
      type(ClockType), intent(inout) :: c
      integer(c_int), value, intent(in) :: nper
      real(c_double), dimension(*), intent(in) :: perlen, tsmult
      integer(c_int), dimension(*), intent(in) :: nstp
      type(c_ptr), value, intent(in) :: ats
    end subroutine tdis_rs_advance
    subroutine tdis_rs_delt_reset(c, nper, perlen, nstp, tsmult, ats, &
                                  deltnew) bind(C, name='tdis_rs_delt_reset')
      import :: ClockType, c_int, c_double, c_ptr
      type(ClockType), intent(inout) :: c
      integer(c_int), value, intent(in) :: nper
      real(c_double), dimension(*), intent(in) :: perlen, tsmult
      integer(c_int), dimension(*), intent(in) :: nstp
      type(c_ptr), value, intent(in) :: ats
      real(c_double), value, intent(in) :: deltnew
    end subroutine tdis_rs_delt_reset
    function tdis_rs_total_time(nper, perlen) result(t) &
      bind(C, name='tdis_rs_total_time')
      import :: c_int, c_double
      integer(c_int), value, intent(in) :: nper
      real(c_double), dimension(*), intent(in) :: perlen
      real(c_double) :: t
    end function tdis_rs_total_time
    function tdis_rs_check_timing(nper, perlen, nstp, tsmult, code, kper, &
                                  kstp, dt) result(nfound) &
      bind(C, name='tdis_rs_check_timing')
      import :: c_int, c_double
      integer(c_int), value, intent(in) :: nper
      real(c_double), dimension(*), intent(in) :: perlen, tsmult
      integer(c_int), dimension(*), intent(in) :: nstp
      integer(c_int), dimension(*), intent(inout) :: code, kper, kstp
      real(c_double), dimension(*), intent(inout) :: dt
      integer(c_int) :: nfound
    end function tdis_rs_check_timing
    function tdis_rs_time_summary(itmuni, delt, pertim, totim, rows) &
      result(defined) bind(C, name='tdis_rs_time_summary')
      import :: c_int, c_double
      integer(c_int), value, intent(in) :: itmuni
      real(c_double), value, intent(in) :: delt, pertim, totim
      real(c_double), dimension(5, 3), intent(out) :: rows
      integer(c_int) :: defined
    end function tdis_rs_time_summary
  end interface
  !
contains

  !> @brief Create temporal discretization
  !<
  subroutine tdis_cr(fname, inmempath)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, LENMEMPATH, DZERO
    use MemoryManagerModule, only: mem_setptr
    use CharacterStringModule, only: CharacterStringType
    ! -- dummy
    character(len=*), intent(in) :: fname
    character(len=*), intent(in) :: inmempath
    ! -- local
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: ats6_mempaths
    character(len=LENMEMPATH) :: ats_mempath
    ! -- formats
    character(len=*), parameter :: fmtheader = &
     "(1X,/1X,'TDIS -- TEMPORAL DISCRETIZATION PACKAGE,',   /                  &
      &' VERSION 1 : 11/13/2014 - INPUT READ FROM MEMPATH: ', A)"
    !
    ! -- Allocate the scalar variables
    call tdis_allocate_scalars()
    !
    ! -- set input context and fname
    input_fname = fname
    input_mempath = inmempath
    !
    ! -- Identify package
    write (iout, fmtheader) input_mempath
    !
    ! -- Source options
    call tdis_source_options()
    !
    ! -- Source dimensions and then allocate arrays
    call tdis_source_dimensions()
    call tdis_allocate_arrays()
    !
    ! -- Source timing
    call tdis_source_timing()
    !
    ats => create_ats()
    if (inats > 0) then
      call mem_setptr(ats6_mempaths, 'ATS6_MEMPATH', input_mempath)
      ats_mempath = ats6_mempaths(1)
      call ats%ats_init(ats_mempath, nper)
    end if
  end subroutine tdis_cr

  !> @brief Set kstp and kper
  !<
  subroutine tdis_set_counters()
    ! -- modules
    use ConstantsModule, only: DONE, DZERO, MNORMAL, MVALIDATE, DNODATA
    use SimVariablesModule, only: isim_mode
    use MessageModule, only: write_message
    ! -- local
    character(len=LINELENGTH) :: line
    character(len=4) :: cpref
    character(len=10) :: cend
    type(ClockType) :: c
    ! -- formats
    character(len=*), parameter :: fmtspts = &
      &"(a, 'Solving:  Stress period: ',i5,4x, 'Time step: ',i5,4x, a)"
    character(len=*), parameter :: fmtvspts = &
      &"(' Validating:  Stress period: ',i5,4x,'Time step: ',i5,4x)"
    character(len=*), parameter :: fmtspi = &
      "('1',/1X,'STRESS PERIOD NO. ',I0,', LENGTH =',G15.7,/ &
      &1X,42('-'))"
    character(len=*), parameter :: fmtspits = &
      "(1X,'NUMBER OF TIME STEPS = ',I0,/ &
      &1X,'MULTIPLIER FOR DELT =',F10.3)"
    !
    ! -- Initialize variables for this step
    if (inats > 0) ats%dtstable = DNODATA
    readnewdata = .false.
    cpref = '    '
    cend = ''
    !
    ! -- Increment kstp and kper
    c = clock_get()
    call tdis_rs_set_counters(c)
    call clock_put(c)
    !
    ! -- Print stress period and time step to console
    select case (isim_mode)
    case (MVALIDATE)
      write (line, fmtvspts) kper, kstp
    case (MNORMAL)
      write (line, fmtspts) cpref, kper, kstp, trim(cend)
    end select
    if (isim_level >= VALL) &
      call write_message(line)
    call write_message(line, iunit=iout, skipbefore=1, skipafter=1)
    !
    ! -- Write message if first time step
    if (kstp == 1) then
      write (iout, fmtspi) kper, perlen(kper)
      if (ats%isAdaptivePeriod(kper)) then
        call ats%ats_period_message(kper)
      else
        write (iout, fmtspits) nstp(kper), tsmult(kper)
      end if
    end if
  end subroutine tdis_set_counters

  !> @brief Set time step length
  !<
  subroutine tdis_set_timestep()
    ! -- local
    logical(LGP) :: adaptivePeriod
    type(ClockType) :: c
    type(AtsRecordType), target :: rec
    type(c_ptr) :: prec
    ! -- format
    character(len=*), parameter :: fmttsi = &
                                   "(1X,'INITIAL TIME STEP SIZE =',G15.7)"
    !
    ! -- Initialize
    adaptivePeriod = ats%isAdaptivePeriod(kper)
    c = clock_get()
    call tdis_rs_start_step(c)
    call clock_put(c)
    !
    ! -- Set delt
    prec = c_null_ptr
    if (adaptivePeriod) then
      call ats%ats_set_delt(kstp, kper, pertim, perlen(kper), delt)
      rec = ats%period_record(kper)
      prec = c_loc(rec)
    else
      call tdis_set_delt()
      if (kstp == 1) then
        write (iout, fmttsi) delt
      end if
    end if
    !
    ! -- Advance the times and set the end of period and simulation flags
    c = clock_get()
    call tdis_rs_advance(c, nper, perlen, nstp, tsmult, prec)
    call clock_put(c)
  end subroutine tdis_set_timestep

  !> @brief Reset delt and update timing variables and indicators
  !!
  !! This routine is called when a timestep fails to converge, and so it is
  !! retried using a smaller time step (deltnew).
  !<
  subroutine tdis_delt_reset(deltnew)
    ! -- dummy
    real(DP), intent(in) :: deltnew
    ! -- local
    type(ClockType) :: c
    type(AtsRecordType), target :: rec
    type(c_ptr) :: prec
    !
    prec = c_null_ptr
    if (ats%isAdaptivePeriod(kper)) then
      rec = ats%period_record(kper)
      prec = c_loc(rec)
    end if
    c = clock_get()
    call tdis_rs_delt_reset(c, nper, perlen, nstp, tsmult, prec, deltnew)
    call clock_put(c)
  end subroutine tdis_delt_reset

  !> @brief Set time step length
  !<
  subroutine tdis_set_delt()
    ! -- local
    type(ClockType) :: c
    !
    c = clock_get()
    call tdis_rs_set_delt(c, nper, perlen, nstp, tsmult)
    call clock_put(c)
  end subroutine tdis_set_delt

  !> @brief Time step counters, flags, and times of the module variables
  !<
  function clock_get() result(c)
    type(ClockType) :: c
    !
    c%kper = kper
    c%kstp = kstp
    c%readnewdata = 0
    if (readnewdata) c%readnewdata = 1
    c%endofperiod = 0
    if (endofperiod) c%endofperiod = 1
    c%endofsimulation = 0
    if (endofsimulation) c%endofsimulation = 1
    c%delt = delt
    c%pertim = pertim
    c%topertim = topertim
    c%totim = totim
    c%totimc = totimc
    c%totimsav = totimsav
    c%pertimsav = pertimsav
    c%totalsimtime = totalsimtime
  end function clock_get

  !> @brief Store time step counters, flags, and times in the module variables
  !<
  subroutine clock_put(c)
    type(ClockType), intent(in) :: c
    !
    kper = c%kper
    kstp = c%kstp
    readnewdata = c%readnewdata /= 0
    endofperiod = c%endofperiod /= 0
    endofsimulation = c%endofsimulation /= 0
    delt = c%delt
    pertim = c%pertim
    topertim = c%topertim
    totim = c%totim
    totimc = c%totimc
    totimsav = c%totimsav
    pertimsav = c%pertimsav
    totalsimtime = c%totalsimtime
  end subroutine clock_put

  !> @brief Print simulation time
  !<
  subroutine tdis_ot(iout)
    ! -- dummy
    integer(I4B), intent(in) :: iout
    ! -- local
    real(DP), dimension(5, 3) :: rows
    ! -- format
    character(len=*), parameter :: fmttmsmry = "(1X, ///9X, &
      &'TIME SUMMARY AT END OF TIME STEP', I5,' IN STRESS PERIOD ', I4)"
    character(len=*), parameter :: fmttmstpmsg = &
      &"(21X, '     TIME STEP LENGTH =', G15.6 / &
      & 21X, '   STRESS PERIOD TIME =', G15.6 / &
      & 21X, 'TOTAL SIMULATION TIME =', G15.6)"
    character(len=*), parameter :: fmttottmmsg = &
      &"(19X, ' SECONDS     MINUTES      HOURS', 7X, &
      &'DAYS        YEARS'/20X, 59('-'))"
    character(len=*), parameter :: fmtdelttm = &
      &"(1X, '  TIME STEP LENGTH', 1P, 5G12.5)"
    character(len=*), parameter :: fmtpertm = &
      &"(1X, 'STRESS PERIOD TIME', 1P, 5G12.5)"
    character(len=*), parameter :: fmttottm = &
      &"(1X, '        TOTAL TIME', 1P, 5G12.5,/)"
    !
    ! -- Write header message for the information that follows
    write (iout, fmttmsmry) kstp, kper
    !
    ! -- Use time unit indicator to get factor to convert to seconds
    if (tdis_rs_time_summary(itmuni, delt, pertim, totim, rows) == 0) then
      ! -- Print times in non-standard time units
      write (iout, fmttmstpmsg) delt, pertim, totim
    else
      ! -- Print time step length and elapsed times in all time units
      write (iout, fmttottmmsg)
      write (iout, fmtdelttm) rows(1, 1), rows(2, 1), rows(3, 1), rows(4, 1), &
        rows(5, 1)
      write (iout, fmtpertm) rows(1, 2), rows(2, 2), rows(3, 2), rows(4, 2), &
        rows(5, 2)
      write (iout, fmttottm) rows(1, 3), rows(2, 3), rows(3, 3), rows(4, 3), &
        rows(5, 3)
    end if
  end subroutine tdis_ot

  !> @brief Deallocate memory
  !<
  subroutine tdis_da()
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    !
    ! -- ats
    if (inats > 0) then
      call ats%ats_da()
    end if
    deallocate (ats)
    !
    ! -- Scalars
    call mem_deallocate(nper)
    call mem_deallocate(itmuni)
    call mem_deallocate(kper)
    call mem_deallocate(kstp)
    call mem_deallocate(inats)
    call mem_deallocate(readnewdata)
    call mem_deallocate(endofperiod)
    call mem_deallocate(endofsimulation)
    call mem_deallocate(delt)
    call mem_deallocate(pertim)
    call mem_deallocate(topertim)
    call mem_deallocate(totim)
    call mem_deallocate(totimc)
    call mem_deallocate(deltsav)
    call mem_deallocate(totimsav)
    call mem_deallocate(pertimsav)
    call mem_deallocate(totalsimtime)
    !
    ! -- strings
    deallocate (datetime0)
    deallocate (input_mempath)
    deallocate (input_fname)
    !
    ! -- Arrays
    call mem_deallocate(perlen)
    call mem_deallocate(nstp)
    call mem_deallocate(tsmult)
  end subroutine tdis_da

  !> @brief Source the timing discretization options
  !<
  subroutine tdis_source_options()
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error, store_error_filename
    use MemoryManagerExtModule, only: mem_set_value
    use SourceCommonModule, only: filein_fname
    use SimTdisInputModule, only: SimTdisParamFoundType
    ! -- local
    type(SimTdisParamFoundType) :: found
    character(len=LINELENGTH), dimension(6) :: time_units = &
      &[character(len=LINELENGTH) :: 'UNKNOWN', 'SECONDS', 'MINUTES', 'HOURS', &
                                     'DAYS', 'YEARS']
    character(len=LINELENGTH) :: fname
    ! -- formats
    character(len=*), parameter :: fmtitmuni = &
      &"(4x,'SIMULATION TIME UNIT IS ',A)"
    character(len=*), parameter :: fmtdatetime0 = &
      &"(4x,'SIMULATION STARTING DATE AND TIME IS ',A)"
    !
    ! -- initialize time unit to undefined
    itmuni = 0
    !
    ! -- source options from input context
    call mem_set_value(itmuni, 'TIME_UNITS', input_mempath, time_units, &
                       found%time_units)
    call mem_set_value(datetime0, 'START_DATE_TIME', input_mempath, &
                       found%start_date_time)
    !
    if (found%time_units) then
      if (itmuni == 0) then
        call store_error('Unrecognized input value for TIME_UNITS option.')
        call store_error_filename(input_fname)
      else
        !
        ! -- adjust to 0-based indexing for itmuni
        itmuni = itmuni - 1
      end if
    end if
    !
    ! -- enforce 0 or 1 ATS6_FILENAME entries in option block; ATS input
    !    is loaded to its own input context
    if (filein_fname(fname, 'ATS6_FILENAME', input_mempath, &
                     input_fname)) then
      inats = 1
    end if
    !
    ! -- log values to list file
    write (iout, '(1x,a)') 'PROCESSING TDIS OPTIONS'
    !
    if (found%time_units) then
      select case (itmuni)
      case (0)
        write (iout, fmtitmuni) 'UNDEFINED'
      case (1)
        write (iout, fmtitmuni) 'SECONDS'
      case (2)
        write (iout, fmtitmuni) 'MINUTES'
      case (3)
        write (iout, fmtitmuni) 'HOURS'
      case (4)
        write (iout, fmtitmuni) 'DAYS'
      case (5)
        write (iout, fmtitmuni) 'YEARS'
      case default
      end select
    else
      write (iout, fmtitmuni) 'UNDEFINED'
    end if
    !
    if (found%start_date_time) then
      write (iout, fmtdatetime0) datetime0
    end if
    !
    write (iout, '(1x,a)') 'END OF TDIS OPTIONS'
  end subroutine tdis_source_options

  !> @brief Allocate tdis scalars
  !<
  subroutine tdis_allocate_scalars()
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    use ConstantsModule, only: DZERO
    !
    ! -- memory manager variables
    call mem_allocate(nper, 'NPER', 'TDIS')
    call mem_allocate(itmuni, 'ITMUNI', 'TDIS')
    call mem_allocate(kper, 'KPER', 'TDIS')
    call mem_allocate(kstp, 'KSTP', 'TDIS')
    call mem_allocate(inats, 'INATS', 'TDIS')
    call mem_allocate(readnewdata, 'READNEWDATA', 'TDIS')
    call mem_allocate(endofperiod, 'ENDOFPERIOD', 'TDIS')
    call mem_allocate(endofsimulation, 'ENDOFSIMULATION', 'TDIS')
    call mem_allocate(delt, 'DELT', 'TDIS')
    call mem_allocate(pertim, 'PERTIM', 'TDIS')
    call mem_allocate(topertim, 'TOPERTIM', 'TDIS')
    call mem_allocate(totim, 'TOTIM', 'TDIS')
    call mem_allocate(totimc, 'TOTIMC', 'TDIS')
    call mem_allocate(deltsav, 'DELTSAV', 'TDIS')
    call mem_allocate(totimsav, 'TOTIMSAV', 'TDIS')
    call mem_allocate(pertimsav, 'PERTIMSAV', 'TDIS')
    call mem_allocate(totalsimtime, 'TOTALSIMTIME', 'TDIS')
    !
    ! -- strings
    allocate (datetime0)
    allocate (input_mempath)
    allocate (input_fname)
    !
    ! -- Initialize variables
    nper = 0
    itmuni = 0
    kper = 0
    kstp = 0
    inats = 0
    readnewdata = .true.
    endofperiod = .true.
    endofsimulation = .false.
    delt = DZERO
    pertim = DZERO
    topertim = DZERO
    totim = DZERO
    totimc = DZERO
    deltsav = DZERO
    totimsav = DZERO
    pertimsav = DZERO
    totalsimtime = DZERO
    datetime0 = ''
  end subroutine tdis_allocate_scalars

  !> @brief Allocate tdis arrays
  !<
  subroutine tdis_allocate_arrays()
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    !
    call mem_allocate(perlen, nper, 'PERLEN', 'TDIS')
    call mem_allocate(nstp, nper, 'NSTP', 'TDIS')
    call mem_allocate(tsmult, nper, 'TSMULT', 'TDIS')
  end subroutine tdis_allocate_arrays

  !> @brief Source dimension NPER
  !<
  subroutine tdis_source_dimensions()
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use MemoryManagerExtModule, only: mem_set_value
    use SourceCommonModule, only: filein_fname
    use SimTdisInputModule, only: SimTdisParamFoundType
    ! -- local
    type(SimTdisParamFoundType) :: found
    ! -- formats
    character(len=*), parameter :: fmtnper = &
                                   "(1X,I4,' STRESS PERIOD(S) IN SIMULATION')"
    !
    ! -- source dimensions from input context
    call mem_set_value(nper, 'NPER', input_mempath, found%nper)
    !
    ! -- log values to list file
    write (iout, '(1x,a)') 'PROCESSING TDIS DIMENSIONS'
    !
    if (found%nper) then
      write (iout, fmtnper) nper
    end if
    !
    write (iout, '(1x,a)') 'END OF TDIS DIMENSIONS'
  end subroutine tdis_source_dimensions

  !> @brief Source timing information
  !<
  subroutine tdis_source_timing()
    ! -- modules
    use ConstantsModule, only: LINELENGTH, DZERO
    use SimModule, only: store_error_filename, count_errors
    use MemoryManagerExtModule, only: mem_set_value
    use SourceCommonModule, only: filein_fname
    use SimTdisInputModule, only: SimTdisParamFoundType
    ! -- local
    type(SimTdisParamFoundType) :: found
    integer(I4B) :: n
    ! -- formats
    character(len=*), parameter :: fmtheader = &
      "(1X,//1X,'STRESS PERIOD     LENGTH       TIME STEPS', &
       &'     MULTIPLIER FOR DELT',/1X,76('-'))"
    character(len=*), parameter :: fmtrow = &
                                   "(1X,I8,1PG21.7,I7,0PF25.3)"
    !
    ! -- source perioddata from input context
    call mem_set_value(perlen, 'PERLEN', input_mempath, found%perlen)
    call mem_set_value(nstp, 'NSTP', input_mempath, found%nstp)
    call mem_set_value(tsmult, 'TSMULT', input_mempath, found%tsmult)
    !
    ! -- Check timing information
    call check_tdis_timing(nper, perlen, nstp, tsmult)
    !
    ! -- Check for errors
    if (count_errors() > 0) then
      call store_error_filename(input_fname)
    end if
    !
    ! -- log timing
    write (iout, '(1x,a)') 'PROCESSING TDIS PERIODDATA'
    write (iout, fmtheader)
    !
    do n = 1, size(perlen)
      write (iout, fmtrow) n, perlen(n), nstp(n), tsmult(n)
    end do
    totalsimtime = totalsimtime + tdis_rs_total_time(nper, perlen)
    !
    write (iout, '(1x,a)') 'END OF TDIS PERIODDATA'
  end subroutine tdis_source_timing

  !> @brief Check the tdis timing information
  !!
  !! Check every stress period and store an error for each invalid one. The
  !! caller checks the error count afterward so the StoreErrorUnit routine can
  !! be called to assign the correct file name. Time step lengths are only
  !! checked for periods that pass the other checks and are not zero length.
  !<
  subroutine check_tdis_timing(nper, perlen, nstp, tsmult)
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error
    ! -- dummy
    integer(I4B), intent(in) :: nper
    real(DP), dimension(:), contiguous, intent(in) :: perlen
    integer(I4B), dimension(:), contiguous, intent(in) :: nstp
    real(DP), dimension(:), contiguous, intent(in) :: tsmult
    ! -- local
    integer(I4B), dimension(3*nper) :: code, kper, kstp
    real(DP), dimension(3*nper) :: dt
    integer(I4B) :: i, nfound
    character(len=LINELENGTH) :: errmsg
    ! -- formats
    character(len=*), parameter :: fmtpwarn = &
      "(1X,/1X,'PERLEN is zero for stress period ', I0, &
      &'. PERLEN must not be zero for transient periods.')"
    character(len=*), parameter :: fmtsperror = &
      &"(A,' for stress period ', I0)"
    character(len=*), parameter :: fmtdterror = &
      "('Time step length of ', G0, ' is too small in period ', I0, &
      &' and time step ', I0)"
    !
    nfound = tdis_rs_check_timing(nper, perlen, nstp, tsmult, code, kper, &
                                  kstp, dt)
    do i = 1, nfound
      select case (code(i))
      case (1)
        write (errmsg, fmtsperror) 'Number of time steps less than one ', &
          kper(i)
        call store_error(errmsg)
      case (2)
        write (iout, fmtpwarn) kper(i)
      case (3)
        write (errmsg, fmtsperror) 'TSMULT must be greater than 0.0 ', kper(i)
        call store_error(errmsg)
      case (4)
        write (errmsg, fmtsperror) 'PERLEN cannot be less than 0.0 ', kper(i)
        call store_error(errmsg)
      case (5)
        write (errmsg, fmtdterror) dt(i), kper(i), kstp(i)
        call store_error(errmsg)
      end select
    end do
  end subroutine check_tdis_timing

end module TdisModule

