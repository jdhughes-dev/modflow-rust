!> @brief Particle track output module.
!!
!! Each particle's track consists of events reported as the particle is
!! advected through the model domain. Events are snapshots of particle
!! state, along with optional metadata, at a particular moment in time.
!!
!! Particles have no ID property. A particle can be uniquely identified
!! by the unique combination of its release attributes (model, package,
!! position, and time). This is possible because only one particle may
!! be released from a given point at a given time.
!!
!! This module consumes particle events and is responsible for writing
!! them to one or more track files, binary or CSV, and for logging the
!! events if requested. Each track file is associated with either a PRP
!! package or with the full PRT model (there may only be 1 such latter).
!!
!! Events are buffered by Rust, in memory or in a scratch file, and are
!! flushed to disk only when a time step successfully finishes.
!<
module ParticleTracksModule

  use iso_c_binding, only: c_int, c_double, c_char, c_ptr, c_null_ptr, &
                           c_associated, c_f_pointer, c_funloc, c_funptr
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use ParticleModule, only: ParticleType, ACTIVE
  use ParticleEventModule, only: ParticleEventType
  use ReleaseEventModule, only: ReleaseEventType
  use TimeStepEventModule, only: TimeStepEventType
  use TerminationEventModule, only: TerminationEventType
  use WeakSinkEventModule, only: WeakSinkEventType
  use UserTimeEventModule, only: UserTimeEventType
  use CellExitEventModule, only: CellExitEventType
  use SubcellExitEventModule, only: SubcellExitEventType
  use DroppedEventModule, only: DroppedEventType
  use ParticleEventsModule, only: ParticleEventDispatcherType
  use BaseDisModule, only: DisBaseType
  use GeomUtilModule, only: transform
  use ParticleTrackEventBufferModule, only: ParticleTrackFileType

  implicit none
  private
  public :: ParticleTracksType, ParticleTrackFileType, add_particle_event

  character(len=*), parameter, public :: TRACKHEADER = &
    'kper,kstp,imdl,iprp,irpt,ilay,icell,izone,&
    &istatus,ireason,trelease,t,x,y,z,name'

  character(len=*), parameter, public :: TRACKDTYPES = &
    '<i4,<i4,<i4,<i4,<i4,<i4,<i4,<i4,&
    &<i4,<i4,<f8,<f8,<f8,<f8,<f8,|S40'

  !> @brief Flat record of a particle track event, shared with Rust
  type, bind(C) :: TrackRecordType
    integer(c_int) :: kper, kstp, imdl, iprp, irpt, ilay, icu, izone
    integer(c_int) :: istatus, ireason
    real(c_double) :: trelease, ttrack, x, y, z
    character(kind=c_char) :: name(40)
  end type TrackRecordType

  interface
    function prt_trk_rs_new(scratch, istat) result(h) &
      bind(C, name='prt_trk_rs_new')
      import :: c_int, c_ptr
      integer(c_int), value :: scratch
      integer(c_int), intent(out) :: istat
      type(c_ptr) :: h
    end function prt_trk_rs_new

    subroutine prt_trk_rs_add_file(h, iun, csv, iprp) &
      bind(C, name='prt_trk_rs_add_file')
      import :: c_int, c_ptr
      type(c_ptr), value :: h
      integer(c_int), value :: iun, csv, iprp
    end subroutine prt_trk_rs_add_file

    subroutine prt_trk_rs_select(h, selected) &
      bind(C, name='prt_trk_rs_select')
      import :: c_int, c_ptr
      type(c_ptr), value :: h
      integer(c_int), dimension(*), intent(in) :: selected
    end subroutine prt_trk_rs_select

    function prt_trk_rs_is_selected(h, kind) result(selected) &
      bind(C, name='prt_trk_rs_is_selected')
      import :: c_int, c_ptr
      type(c_ptr), value :: h
      integer(c_int), value :: kind
      integer(c_int) :: selected
    end function prt_trk_rs_is_selected

    subroutine prt_trk_rs_add(h, kind, rec) bind(C, name='prt_trk_rs_add')
      import :: c_int, c_ptr, TrackRecordType
      type(c_ptr), value :: h
      integer(c_int), value :: kind
      type(TrackRecordType), intent(in) :: rec
    end subroutine prt_trk_rs_add

    subroutine prt_trk_rs_flush(h, save) bind(C, name='prt_trk_rs_flush')
      import :: c_ptr, c_funptr
      type(c_ptr), value :: h
      type(c_funptr), value :: save
    end subroutine prt_trk_rs_flush

    subroutine prt_trk_rs_discard(h) bind(C, name='prt_trk_rs_discard')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine prt_trk_rs_discard

    subroutine prt_trk_rs_destroy(h) bind(C, name='prt_trk_rs_destroy')
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine prt_trk_rs_destroy
  end interface

  !> @brief Particle track output manager. Handles printing as well as writing
  !! to files. One output unit can be configured for printing. Multiple files
  !! can be configured for writing, with each file optionally associated with
  !! a PRP package or with the full model. Events can be filtered by type, so
  !! that only certain event types are printed or written to files. Particle
  !! events are buffered in memory or in a scratch file, flushed to disk only
  !! when the time step is successfully solved for the last time (there may
  !! be multiple solves per time step, depending on ATS and Picard options).
  !<
  type :: ParticleTracksType
    private
    integer(I4B), public :: iout = -1 !< log file unit
    integer(I4B), public :: ntrackfiles = 0 !< number of track files
    type(c_ptr) :: handle = c_null_ptr !< Rust track manager
  contains
    procedure, public :: init_file
    procedure, public :: init_buffer
    procedure, public :: is_selected
    procedure, public :: select_events
    procedure, public :: buffer_event
    procedure, public :: flush_buffer
    procedure, public :: discard_buffer
    procedure, public :: destroy
  end type ParticleTracksType

contains

  !> @brief Initialize a binary or CSV output file.
  subroutine init_file(this, iun, csv, iprp)
    class(ParticleTracksType) :: this
    integer(I4B), intent(in) :: iun
    logical(LGP), intent(in), optional :: csv
    integer(I4B), intent(in), optional :: iprp
    integer(c_int) :: icsv, jprp

    icsv = 0
    if (present(csv)) then
      if (csv) icsv = 1
    end if
    jprp = -1
    if (present(iprp)) jprp = iprp
    call prt_trk_rs_add_file(this%handle, iun, icsv, jprp)
    this%ntrackfiles = this%ntrackfiles + 1
  end subroutine init_file

  !> @brief Initialize the event buffer strategy
  subroutine init_buffer(this, scratch)
    class(ParticleTracksType) :: this
    logical(LGP), intent(in) :: scratch
    integer(c_int) :: iscratch, istat

    iscratch = 0
    if (scratch) iscratch = 1
    this%handle = prt_trk_rs_new(iscratch, istat)
    if (istat /= 0) &
      call pstop(1, 'failed to open scratch track buffer file')
  end subroutine init_buffer

  !> @brief Destroy the particle track manager.
  subroutine destroy(this)
    class(ParticleTracksType) :: this
    if (c_associated(this%handle)) call prt_trk_rs_destroy(this%handle)
    this%handle = c_null_ptr
  end subroutine destroy

  !> @brief Pick events to track.
  subroutine select_events(this, &
                           release, &
                           featexit, &
                           timestep, &
                           terminate, &
                           weaksink, &
                           usertime, &
                           subfexit, &
                           dropped)
    class(ParticleTracksType) :: this
    logical(LGP), intent(in) :: release
    logical(LGP), intent(in) :: featexit
    logical(LGP), intent(in) :: timestep
    logical(LGP), intent(in) :: terminate
    logical(LGP), intent(in) :: weaksink
    logical(LGP), intent(in) :: usertime
    logical(LGP), intent(in) :: subfexit
    logical(LGP), intent(in) :: dropped
    logical(LGP) :: flags(8)
    integer(c_int) :: selected(8)
    integer(I4B) :: k

    flags(1) = release
    flags(2) = featexit
    flags(3) = timestep
    flags(4) = terminate
    flags(5) = weaksink
    flags(6) = usertime
    flags(7) = subfexit
    flags(8) = dropped
    do k = 1, 8
      selected(k) = 0
      if (flags(k)) selected(k) = 1
    end do
    call prt_trk_rs_select(this%handle, selected)
  end subroutine select_events

  !> @brief Kind of event, in the order of select_events.
  function event_kind(event) result(kind)
    class(ParticleEventType), intent(in) :: event
    integer(I4B) :: kind

    select type (event)
    type is (ReleaseEventType)
      kind = 1
    type is (CellExitEventType)
      kind = 2
    type is (TimeStepEventType)
      kind = 3
    type is (TerminationEventType)
      kind = 4
    type is (WeakSinkEventType)
      kind = 5
    type is (UserTimeEventType)
      kind = 6
    type is (SubcellExitEventType)
      kind = 7
    type is (DroppedEventType)
      kind = 8
    class default
      call pstop(1, "unknown event type")
      kind = 0
    end select
  end function event_kind

  !> @brief Check if a given event code is selected for tracking.
  logical function is_selected(this, event) result(selected)
    class(ParticleTracksType), intent(inout) :: this
    class(ParticleEventType), intent(in) :: event
    selected = prt_trk_rs_is_selected(this%handle, event_kind(event)) /= 0
  end function is_selected

  !> @brief Buffer an event for deferred write.
  subroutine buffer_event(this, particle, event)
    class(ParticleTracksType) :: this
    type(ParticleType), pointer, intent(in) :: particle
    class(ParticleEventType), pointer, intent(in) :: event
    type(TrackRecordType) :: rec
    character(len=40) :: name
    integer(I4B) :: i

    rec%kper = event%kper; rec%kstp = event%kstp
    rec%imdl = event%imdl; rec%iprp = event%iprp
    rec%irpt = event%irpt; rec%ilay = event%ilay
    rec%icu = event%icu; rec%izone = event%izone
    rec%istatus = event%istatus; rec%ireason = event%get_code()
    rec%trelease = event%trelease; rec%ttrack = event%ttrack
    rec%x = event%x; rec%y = event%y; rec%z = event%z
    name = trim(adjustl(particle%name))
    do i = 1, 40
      rec%name(i) = name(i:i)
    end do

    call prt_trk_rs_add(this%handle, event_kind(event), rec)
  end subroutine buffer_event

  !> @brief Save an event record to a binary or CSV file.
  subroutine save_record(iun, csv, rec, line, len) bind(C)
    integer(c_int), value :: iun
    integer(c_int), value :: csv
    type(TrackRecordType), intent(in) :: rec
    type(c_ptr), value :: line
    integer(c_int), value :: len
    character(kind=c_char), pointer :: chars(:)
    character(len=len) :: text
    integer(I4B) :: i

    if (csv /= 0) then
      call c_f_pointer(line, chars, [len])
      do i = 1, len
        text(i:i) = chars(i)
      end do
      write (iun, '(a)') text
    else
      write (iun) &
        rec%kper, rec%kstp, rec%imdl, rec%iprp, rec%irpt, &
        rec%ilay, rec%icu, rec%izone, rec%istatus, rec%ireason, &
        rec%trelease, rec%ttrack, rec%x, rec%y, rec%z, rec%name
    end if
  end subroutine save_record

  !> @brief Flush the event buffer to disk.
  subroutine flush_buffer(this)
    class(ParticleTracksType) :: this
    call prt_trk_rs_flush(this%handle, c_funloc(save_record))
  end subroutine flush_buffer

  !> @brief Discard buffered events without writing.
  subroutine discard_buffer(this)
    class(ParticleTracksType) :: this
    call prt_trk_rs_discard(this%handle)
  end subroutine discard_buffer

  !> @brief Add a particle event to be written to eligible
  !! files and printed to an output file unit if requested.
  !! This function should be subscribed as an event handler
  !! to particle event dispatchers. Events are buffered to
  !! be written to output files upon successful completion
  !! of a time step when the framework OT hook is executed.
  function add_particle_event(context, particle, event) result(handled)
    class(*), pointer :: context
    type(ParticleType), pointer, intent(inout) :: particle
    class(ParticleEventType), pointer, intent(in) :: event
    logical(LGP) :: handled

    select type (context)
    type is (ParticleTracksType)
      if (context%iout >= 0) &
        call event%log(context%iout)
      if (context%ntrackfiles > 0) then
        if (context%is_selected(event)) &
          call context%buffer_event(particle, event)
      end if
      handled = .true.
    end select
  end function add_particle_event

end module ParticleTracksModule
