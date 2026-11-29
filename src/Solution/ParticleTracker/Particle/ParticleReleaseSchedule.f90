!> @brief Particle release scheduling.
module ParticleReleaseScheduleModule

  use iso_c_binding, only: c_int, c_double
  use ArrayHandlersModule, only: ExpandArray
  use ConstantsModule, only: LINELENGTH
  use KindModule, only: I4B, DP
  use TimeSelectModule, only: TimeSelectType
  use TimeStepSelectModule, only: TimeStepSelectType

  implicit none
  private
  public :: ParticleReleaseScheduleType
  public :: create_release_schedule

  interface
    function prt_prs_rs_release_times(istep, tstep, times, ntimes, selected, &
                                      nselected, tolerance, out) result(n) &
      bind(C, name='prt_prs_rs_release_times')
      import :: c_int, c_double
      integer(c_int), value :: istep
      real(c_double), value :: tstep
      real(c_double), dimension(*), intent(in) :: times
      integer(c_int), value :: ntimes
      real(c_double), dimension(*), intent(in) :: selected
      integer(c_int), value :: nselected
      real(c_double), value :: tolerance
      real(c_double), dimension(*), intent(inout) :: out
      integer(c_int) :: n
    end function prt_prs_rs_release_times
  end interface

  !> @brief Particle release scheduling utility.
  !!
  !! The release schedule composes a time selection object for any
  !! explicitly specified release times, and a time step selection
  !! object for release times specified in period/time step terms.
  !!
  !! Release time coincidence is computed within a given (absolute)
  !! tolerance, with a relative floor of about 100 ulps; times
  !! closer than max(tolerance, DSAME * |t|) are merged
  !! into a single time.
  !!
  !! The release schedule must be refreshed each time step. This is
  !! achieved by calling `advance()`. After this, the `times` array
  !! is a debounced/consolidated schedule for the current time step.
  !<
  type :: ParticleReleaseScheduleType
    real(DP), allocatable :: times(:) !< release times
    real(DP) :: tolerance !< release time coincidence tolerance
    type(TimeSelectType), pointer :: time_select !< time selection
    type(TimeStepSelectType), pointer :: step_select !< time step selection
  contains
    procedure :: advance
    procedure :: any
    procedure :: count
    procedure :: destroy
    procedure :: log
    procedure :: schedule
  end type ParticleReleaseScheduleType

contains

  !> @brief Create a new release schedule.
  function create_release_schedule(tolerance) result(schedule_)
    real(DP), intent(in) :: tolerance !< coincident release time tolerance
    type(ParticleReleaseScheduleType), pointer :: schedule_ !< schedule pointer

    allocate (schedule_)
    allocate (schedule_%times(0))
    allocate (schedule_%time_select)
    allocate (schedule_%step_select)
    call schedule_%time_select%init()
    call schedule_%step_select%init()
    schedule_%tolerance = tolerance
  end function create_release_schedule

  !> @brief Deallocate the release schedule.
  subroutine destroy(this)
    class(ParticleReleaseScheduleType), intent(inout) :: this !< this instance

    deallocate (this%times)
    call this%time_select%deallocate()
    call this%step_select%deallocate()
    deallocate (this%time_select)
    deallocate (this%step_select)
  end subroutine destroy

  !> @brief Write the release schedule to the given output unit.
  subroutine log(this, iout)
    class(ParticleReleaseScheduleType), intent(inout) :: this !< this instance
    integer(I4B), intent(in) :: iout !< output unit
    character(len=*), parameter :: fmt = &
      &"(6x,A,': ',50(G0,' '))"

    if (this%any()) then
      write (iout, fmt) 'RELEASE SCHEDULE', this%times
    else
      write (iout, "(1x,a,1x,a)") 'NO RELEASES SCHEDULED'
    end if
  end subroutine log

  !> @brief Add a release time to the schedule.
  !!
  !! To schedule multiple release times at once, expand
  !! and populate the time selection object by hand. DO
  !! NOT attempt to manipulate the times array; this is
  !! a read-only property which the schedule maintains.
  !<
  subroutine schedule(this, trelease)
    class(ParticleReleaseScheduleType), intent(inout) :: this
    real(DP), intent(in) :: trelease
    call ExpandArray(this%times)
    this%times(size(this%times)) = trelease
  end subroutine schedule

  !> @brief Refresh the schedule for the current time step.
  !!
  !! This involves several tasks: first, advance the time
  !! selection. Then, if period-block release setting lines
  !! are provided, reinitialize the time step selection for
  !! the given period. Finally, refresh the schedule array,
  !! deduplicating any times closer than the set tolerance.
  !<
  subroutine advance(this, lines)
    use TdisModule, only: totimc, kstp, endofperiod
    class(ParticleReleaseScheduleType), intent(inout) :: this
    character(len=LINELENGTH), intent(in), optional :: lines(:)
    integer(I4B) :: it, i, i0, n, ntimes, nselected, istep
    real(DP), allocatable :: buf(:)

    ! Advance the time selection.
    call this%time_select%advance()

    ! Reinitialize the time step selection if new
    ! period-block release settings are provided.
    if (present(lines)) then
      call this%step_select%init()
      do i = 1, size(lines)
        call this%step_select%read(lines(i))
      end do
    end if

    ! Schedule the release configured by period-block settings, if one
    ! is scheduled this time step and doesn't coincide with any
    ! explicitly configured release time, and the explicitly specified
    ! release times, merging those within the tolerance of coincidence
    istep = 0
    if (this%step_select%is_selected(kstp, endofperiod=endofperiod)) istep = 1
    ntimes = 0
    if (allocated(this%time_select%times)) ntimes = size(this%time_select%times)
    i0 = 1
    nselected = 0
    if (this%time_select%any()) then
      i0 = this%time_select%selection(1)
      nselected = this%time_select%selection(2) - i0 + 1
    end if
    allocate (buf(nselected + 1))
    if (ntimes > 0) then
      n = prt_prs_rs_release_times(istep, totimc, this%time_select%times, &
                                   ntimes, this%time_select%times(i0:), &
                                   nselected, this%tolerance, buf)
    else
      n = prt_prs_rs_release_times(istep, totimc, buf, 0, buf, 0, &
                                   this%tolerance, buf)
    end if
    if (allocated(this%times)) deallocate (this%times)
    allocate (this%times(n))
    do it = 1, n
      this%times(it) = buf(it)
    end do
    deallocate (buf)
  end subroutine advance

  !> @brief Check if any releases are scheduled.
  !!
  !! Note: be sure to call advance() before calling this function,
  !! or the result may still be associated with a prior time step.
  !<
  logical function any(this) result(a)
    class(ParticleReleaseScheduleType) :: this
    a = this%count() > 0
  end function any

  !> @brief Return the number of releases scheduled.
  !!
  !! Note: be sure to call advance() before calling this function,
  !! or the result may still be associated with a prior time step.
  !<
  integer function count(this) result(n)
    class(ParticleReleaseScheduleType) :: this
    n = size(this%times)
  end function count

end module ParticleReleaseScheduleModule
