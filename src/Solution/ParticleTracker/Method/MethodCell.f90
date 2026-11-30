module MethodCellModule

  use iso_c_binding, only: c_int, c_double
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use ConstantsModule, only: DONE, DZERO
  use MethodModule, only: MethodType, LEVEL_FEATURE
  use ParticleModule, only: ParticleType, ACTIVE, TERM_NO_EXITS, TERM_BOUNDARY
  use ParticleEventModule, only: ParticleEventType
  use CellExitEventModule, only: CellExitEventType
  use SubCellExitEventModule, only: SubCellExitEventType
  use CellDefnModule, only: CellDefnType
  use IteratorModule, only: IteratorType
  implicit none

  private
  public :: MethodCellType

  type, abstract, extends(MethodType) :: MethodCellType
  contains
    procedure, public :: assess
    procedure, public :: cellexit
    procedure, public :: forms_cycle
    procedure, public :: store_event
    procedure, public :: get_level
    procedure, public :: try_pass
    procedure :: iboundary_to_icellface
    procedure, private :: stay
  end type MethodCellType

  !> @brief Actions of a particle entering a cell, decided in Rust
  enum, bind(C)
    enumerator :: ASSESS_TRACK = 0 !< keep tracking
    enumerator :: ASSESS_DROP = 1 !< drop to the water table
    enumerator :: ASSESS_STAY = 2 !< stay until the end of the time step
    enumerator :: ASSESS_STAY_TERMINATE = 3 !< stay, ending with the simulation
  end enum

  interface
    function prt_mcell_rs_assess(isatstat, top, inoexitface, izone, &
                                 iweaksink, z, istopzone, istopweaksink, &
                                 idrymeth, passtobottom, weaksink, action) &
      result(status) bind(C, name='prt_mcell_rs_assess')
      import :: c_int, c_double
      integer(c_int), value :: isatstat, inoexitface, izone, iweaksink
      real(c_double), value :: top, z
      integer(c_int), value :: istopzone, istopweaksink, idrymeth
      integer(c_int), value :: passtobottom
      integer(c_int), intent(out) :: weaksink, action
      integer(c_int) :: status
    end function prt_mcell_rs_assess
    function prt_mcell_rs_icellface(iboundary, npolyverts, max_faces) &
      result(iface) bind(C, name='prt_mcell_rs_icellface')
      import :: c_int
      integer(c_int), value :: iboundary, npolyverts, max_faces
      integer(c_int) :: iface
    end function prt_mcell_rs_icellface
  end interface

contains
  !> @brief Try passing the particle to the next subdomain.
  !! or to a boundary of this method's tracking domain.
  !!
  !! If the particle is not advancing, or if it's not at
  !! a boundary, nothing happens. Otherwise, raise a cell
  !! exit event. Then, if at a net outflow boundary face,
  !! or top face of a partially saturated cell, terminate.
  !<
  subroutine try_pass(this, particle, nextlevel, advancing)
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    logical(LGP) :: advancing
    integer(I4B) :: nextlevel
    ! local
    integer(I4B) :: ic, iboundary, icellface

    if (.not. particle%advancing) then
      advancing = .false.
      particle%iboundary = 0
      return
    end if

    call this%pass(particle)

    iboundary = particle%iboundary(LEVEL_FEATURE)
    icellface = this%iboundary_to_icellface(iboundary)
    if (icellface <= 0) return

    ! on a cell face, done advancing. raise an exit event
    advancing = .false.
    call this%cellexit(particle)

    ! assigned boundary face with net outflow? terminate
    ic = particle%itrdomain(LEVEL_FEATURE)
    if (this%fmi%is_net_out_boundary_face(ic, icellface)) then
      call this%terminate(particle, status=TERM_BOUNDARY)
      return
    end if

  end subroutine try_pass

  !> @brief Check reporting/terminating conditions before tracking
  !! the particle across the cell.
  !!
  !! Check a number of conditions determining whether to continue
  !! tracking the particle or terminate it, as well as whether to
  !! record any output data as per selected reporting conditions.
  !<
  subroutine assess(this, particle, cell_defn, tmax)
    ! modules
    use TdisModule, only: endofsimulation
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: cell_defn
    real(DP), intent(in) :: tmax
    ! local
    integer(I4B) :: status, iweaksink, action, iptb
    real(DP) :: ttrackmax

    iptb = 0
    if (this%name == "passtobottom") iptb = 1
    status = prt_mcell_rs_assess(cell_defn%isatstat, cell_defn%top, &
                                 cell_defn%inoexitface, cell_defn%izone, &
                                 cell_defn%iweaksink, particle%z, &
                                 particle%istopzone, particle%istopweaksink, &
                                 particle%idrymeth, iptb, iweaksink, action)

    particle%izone = cell_defn%izone
    if (iweaksink /= 0) call this%weaksink(particle)

    select case (action)
    case (ASSESS_DROP)
      particle%z = cell_defn%top
      call this%dropped(particle)
    case (ASSESS_STAY)
      call this%stay(particle, tmax, ttrackmax)
    case (ASSESS_STAY_TERMINATE)
      call this%stay(particle, tmax, ttrackmax)
      ! terminate if last period/step
      if (endofsimulation) then
        particle%ttrack = ttrackmax
        call this%terminate(particle, status=TERM_NO_EXITS)
        return
      end if
    end select

    if (status /= 0) call this%terminate(particle, status=status)

  end subroutine assess

  !> @brief Keep the particle in place until the end of the time step
  !!
  !! Report the time step end and the user tracking times within it;
  !! ttrackmax is the latest time reported.
  !<
  subroutine stay(this, particle, tmax, ttrackmax)
    ! modules
    use TdisModule, only: totimc, totim
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    real(DP), intent(out) :: ttrackmax
    ! local
    integer(I4B) :: i
    real(DP) :: t

    particle%advancing = .false.

    ! we might report tracking times
    ! out of order here, but we want
    ! the particle termination event
    ! (if this is the last time step)
    ! to have the maximum tracking t,
    ! so we need to keep tabs on it.
    ttrackmax = totim

    ! update tracking time to time
    ! step end time and save record
    particle%ttrack = totim
    call this%timestep(particle)

    ! record user tracking times
    call this%tracktimes%advance()
    if (this%tracktimes%any()) then
      do i = this%tracktimes%selection(1), this%tracktimes%selection(2)
        t = this%tracktimes%times(i)
        if (t < totimc) cycle
        if (t <= particle%tusertime) cycle ! already reported
        if (t > tmax) exit
        particle%ttrack = t
        call this%usertime(particle)
        if (t > ttrackmax) ttrackmax = t
      end do
    end if
  end subroutine stay

  !> @brief Particle exits a cell.
  subroutine cellexit(this, particle)
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    class(ParticleEventType), pointer :: event
    ! local
    integer(I4B) :: i, nhist
    class(*), pointer :: prev

    allocate (CellExitEventType :: event)
    select type (event)
    type is (CellExitEventType)
      event%exit_face = particle%iboundary(LEVEL_FEATURE)
    end select
    call this%events%broadcast(particle, event)
    if (particle%icycwin == 0) then
      deallocate (event)
      return
    end if
    if (this%forms_cycle(particle, event)) then
      ! print event history
      print *, "Cyclic pathline detected"
      nhist = particle%history%Count()
      do i = 1, nhist
        prev => particle%history%GetItem(i)
        select type (prev)
        class is (ParticleEventType)
          print *, "Back ", nhist - i + 1, ": ", prev%get_text()
        end select
      end do
      print *, "Current :", event%get_text()
      call pstop(1, 'Cyclic pathline detected, aborting')
    else
      call this%store_event(particle, event)
    end if
  end subroutine cellexit

  !> @brief Check if the event forms a cycle in the particle path.
  function forms_cycle(this, particle, event) result(found_cycle)
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    class(ParticleEventType), pointer, intent(in) :: event
    ! local
    class(IteratorType), allocatable :: itr
    logical(LGP) :: found_cycle

    found_cycle = .false.
    select type (event)
    type is (CellExitEventType)
      itr = particle%history%Iterator()
      do while (itr%has_next())
        call itr%next()
        select type (prev => itr%value())
        class is (CellExitEventType)
          if (event%icu == prev%icu .and. &
              event%ilay == prev%ilay .and. &
              event%izone == prev%izone .and. &
              event%exit_face == prev%exit_face .and. &
              event%exit_face /= 0) then
            found_cycle = .true.
            exit
          end if
        end select
      end do
    type is (SubCellExitEventType)
      itr = particle%history%Iterator()
      do while (itr%has_next())
        call itr%next()
        select type (prev => itr%value())
        class is (SubCellExitEventType)
          if (event%icu == prev%icu .and. &
              event%ilay == prev%ilay .and. &
              event%isc == prev%isc .and. &
              event%exit_face == prev%exit_face .and. &
              event%exit_face /= 0) then
            found_cycle = .true.
            exit
          end if
        end select
      end do
    end select
  end function forms_cycle

  !> @brief Save the event in the particle's history.
  !! Acts like a queue, the oldest event is removed
  !! when the event count exceeds the maximum size.
  subroutine store_event(this, particle, event)
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    class(ParticleEventType), pointer, intent(in) :: event
    ! local
    class(*), pointer :: p

    select type (event)
    type is (CellExitEventType)
      p => event
      call particle%history%Add(p)
      if (particle%history%Count() > particle%icycwin) &
        call particle%history%RemoveNode(1, .true.)
    type is (SubCellExitEventType)
      p => event
      call particle%history%Add(p)
      if (particle%history%Count() > particle%icycwin) &
        call particle%history%RemoveNode(1, .true.)
    end select
  end subroutine store_event

  !> @brief Get the cell method's level.
  function get_level(this) result(level)
    class(MethodCellType), intent(in) :: this
    integer(I4B) :: level
    level = LEVEL_FEATURE
  end function get_level

  !> @brief Convert an iboundary number to an iface number
  function iboundary_to_icellface(this, iboundary) result(iface)
    class(MethodCellType), intent(inout) :: this
    integer(I4B), intent(in) :: iboundary
    integer(I4B) :: iface

    iface = prt_mcell_rs_icellface(iboundary, this%cell%defn%npolyverts, &
                                   this%fmi%max_faces)
  end function iboundary_to_icellface

end module MethodCellModule
