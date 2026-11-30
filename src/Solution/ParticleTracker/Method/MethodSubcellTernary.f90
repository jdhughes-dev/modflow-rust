module MethodSubcellTernaryModule
  use iso_c_binding, only: c_int, c_double
  use KindModule, only: DP, I4B
  use MethodModule, only: LEVEL_SUBFEATURE
  use MethodSubcellModule, only: MethodSubcellType
  use CellModule, only: CellType
  use SubcellModule, only: SubcellType
  use SubcellTriModule, only: SubcellTriType, create_subcell_tri
  use ParticleModule, only: ParticleType
  use PrtFmiModule, only: PrtFmiType
  use BaseDisModule, only: DisBaseType
  use ListModule, only: ListType
  implicit none

  private
  public :: MethodSubcellTernaryType
  public :: create_method_subcell_ternary

  !> @brief Events of a track across a subcell, returned by Rust
  enum, bind(C)
    enumerator :: EVENT_USERTIME = 1 !< the particle passed a user tracking time
    enumerator :: EVENT_TIMESTEP = 2 !< the time step ended first
    enumerator :: EVENT_EXIT = 3 !< the particle left the subcell
    enumerator :: EVENT_TERMINATE = 4 !< the subcell has no exit
  end enum

  !> @brief Subcell corners and velocities passed to Rust
  type, bind(C) :: SubcellTriArgsType
    real(c_double) :: x0, y0, x1, y1, x2, y2
    real(c_double) :: v0x, v0y, v1x, v1y, v2x, v2y
    real(c_double) :: ztop, zbot, dz, vztop, vzbot
  end type SubcellTriArgsType

  !> @brief Particle state at the start of a track
  type, bind(C) :: TriParticleArgsType
    real(c_double) :: x, y, z, ttrack, tusertime, extol
    integer(c_int) :: iboundary, iexmeth
  end type TriParticleArgsType

  !> @brief Particle position and time at an event
  type, bind(C) :: SubcellEventType
    integer(c_int) :: kind, face
    real(c_double) :: x, y, z, t
  end type SubcellEventType

  interface
    function prt_mst_rs_track(subcell, particle, tmax, times, ntimes, &
                              events, nevents) result(n) &
      bind(C, name='prt_mst_rs_track')
      import :: SubcellTriArgsType, TriParticleArgsType, SubcellEventType, &
        c_int, c_double
      type(SubcellTriArgsType), intent(in) :: subcell
      type(TriParticleArgsType), intent(in) :: particle
      real(c_double), value :: tmax
      real(c_double), dimension(*), intent(in) :: times
      integer(c_int), value :: ntimes
      type(SubcellEventType), dimension(*), intent(inout) :: events
      integer(c_int), value :: nevents
      integer(c_int) :: n
    end function prt_mst_rs_track
  end interface

  !> @brief Ternary triangular subcell tracking method.
  type, extends(MethodSubcellType) :: MethodSubcellTernaryType
    integer(I4B), public, pointer :: zeromethod
    type(SubcellEventType), allocatable, private :: steps(:) !< events of a track, from Rust
  contains
    procedure, public :: apply => apply_mst
    procedure, public :: deallocate
    procedure, private :: track_subcell
  end type MethodSubcellTernaryType

contains

  !> @brief Create a new ternary subcell tracking method.
  subroutine create_method_subcell_ternary(method)
    ! dummy
    type(MethodSubcellTernaryType), pointer :: method
    ! local
    type(SubcellTriType), pointer :: subcell

    allocate (method)
    call create_subcell_tri(subcell)
    method%subcell => subcell
    method%name => method%subcell%type
    method%delegates = .false.
  end subroutine create_method_subcell_ternary

  !> @brief Deallocate the ternary subcell tracking method.
  subroutine deallocate (this)
    class(MethodSubcellTernaryType), intent(inout) :: this
    deallocate (this%name)
    if (allocated(this%steps)) deallocate (this%steps)
  end subroutine deallocate

  !> @brief Apply the ternary subcell tracking method.
  subroutine apply_mst(this, particle, tmax)
    class(MethodSubcellTernaryType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax

    select type (subcell => this%subcell)
    type is (SubcellTriType)
      call this%track_subcell(subcell, particle, tmax)
    end select
  end subroutine apply_mst

  !> @brief Track a particle across a triangular subcell.
  subroutine track_subcell(this, subcell, particle, tmax)
    use ParticleModule, only: TERM_NO_EXITS_SUB
    ! dummy
    class(MethodSubcellTernaryType), intent(inout) :: this
    class(SubcellTriType), intent(in) :: subcell
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    type(SubcellTriArgsType) :: a
    type(TriParticleArgsType) :: p
    integer(I4B) :: i, i0, ntimes, nsteps

    a%x0 = subcell%x0
    a%y0 = subcell%y0
    a%x1 = subcell%x1
    a%y1 = subcell%y1
    a%x2 = subcell%x2
    a%y2 = subcell%y2
    a%v0x = subcell%v0x
    a%v0y = subcell%v0y
    a%v1x = subcell%v1x
    a%v1y = subcell%v1y
    a%v2x = subcell%v2x
    a%v2y = subcell%v2y
    a%ztop = subcell%ztop
    a%zbot = subcell%zbot
    a%dz = subcell%dz
    a%vztop = subcell%vztop
    a%vzbot = subcell%vzbot
    p%x = particle%x
    p%y = particle%y
    p%z = particle%z
    p%ttrack = particle%ttrack
    p%tusertime = particle%tusertime
    p%extol = particle%extol
    p%iboundary = particle%iboundary(LEVEL_SUBFEATURE)
    p%iexmeth = particle%iexmeth

    ! Select user tracking times to solve. If this is the last time step
    ! in the simulation, times falling after the simulation end time are
    ! only included if the 'extend' option is on, otherwise only times in
    ! the time step are included.
    call this%tracktimes%advance()
    i0 = 1
    ntimes = 0
    if (this%tracktimes%any()) then
      i0 = this%tracktimes%selection(1)
      ntimes = this%tracktimes%selection(2) - i0 + 1
    end if

    ! a user time event for each time, and one more
    if (.not. allocated(this%steps)) allocate (this%steps(ntimes + 1))
    if (size(this%steps) < ntimes + 1) then
      deallocate (this%steps)
      allocate (this%steps(ntimes + 1))
    end if

    ! Track the particle across the subcell and fire the events in order
    nsteps = prt_mst_rs_track(a, p, tmax, this%tracktimes%times(i0:), ntimes, &
                              this%steps, size(this%steps))
    do i = 1, nsteps
      if (this%steps(i)%kind == EVENT_TERMINATE) then
        call this%terminate(particle, status=TERM_NO_EXITS_SUB)
        return
      end if
      particle%x = this%steps(i)%x
      particle%y = this%steps(i)%y
      particle%z = this%steps(i)%z
      particle%ttrack = this%steps(i)%t
      select case (this%steps(i)%kind)
      case (EVENT_USERTIME)
        call this%usertime(particle)
      case (EVENT_TIMESTEP)
        particle%advancing = .false.
        particle%iboundary(LEVEL_SUBFEATURE) = 0
        call this%timestep(particle)
      case (EVENT_EXIT)
        particle%iboundary(LEVEL_SUBFEATURE) = this%steps(i)%face
        call this%subcellexit(particle, tmax)
      end select
    end do

  end subroutine track_subcell

end module MethodSubcellTernaryModule
