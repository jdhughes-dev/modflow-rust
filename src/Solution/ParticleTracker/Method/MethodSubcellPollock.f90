module MethodSubcellPollockModule
  use iso_c_binding, only: c_int, c_double
  use KindModule, only: DP, I4B
  use MethodModule, only: LEVEL_SUBFEATURE
  use MethodSubcellModule, only: MethodSubcellType
  use SubcellRectModule, only: SubcellRectType, create_subcell_rect
  use ParticleModule, only: ParticleType
  use PrtFmiModule, only: PrtFmiType
  use BaseDisModule, only: DisBaseType
  use CellModule, only: CellType
  use ConstantsModule, only: DZERO
  use SubcellModule, only: SubcellType
  use ListModule, only: ListType
  implicit none
  private
  public :: MethodSubcellPollockType
  public :: create_method_subcell_pollock

  !> @brief Events of a track across a subcell, returned by Rust
  enum, bind(C)
    enumerator :: EVENT_USERTIME = 1 !< the particle passed a user tracking time
    enumerator :: EVENT_TIMESTEP = 2 !< the time step ended first
    enumerator :: EVENT_EXIT = 3 !< the particle left the subcell
    enumerator :: EVENT_TERMINATE = 4 !< the subcell has no exit
  end enum

  !> @brief Subcell size and face velocities passed to Rust
  type, bind(C) :: SubcellRectArgsType
    real(c_double) :: dx, dy, dz, vx1, vx2, vy1, vy2, vz1, vz2
  end type SubcellRectArgsType

  !> @brief Particle position and time at an event
  type, bind(C) :: SubcellEventType
    integer(c_int) :: kind, face
    real(c_double) :: x, y, z, t
  end type SubcellEventType

  interface
    function prt_msp_rs_track(subcell, x, y, z, ttrack, tusertime, tmax, &
                              times, ntimes, events, nevents) result(n) &
      bind(C, name='prt_msp_rs_track')
      import :: SubcellRectArgsType, SubcellEventType, c_int, c_double
      type(SubcellRectArgsType), intent(in) :: subcell
      real(c_double), value :: x, y, z, ttrack, tusertime, tmax
      real(c_double), dimension(*), intent(in) :: times
      integer(c_int), value :: ntimes
      type(SubcellEventType), dimension(*), intent(inout) :: events
      integer(c_int), value :: nevents
      integer(c_int) :: n
    end function prt_msp_rs_track
  end interface

  !> @brief Rectangular subcell tracking method
  type, extends(MethodSubcellType) :: MethodSubcellPollockType
    private
    real(DP), allocatable, public :: qextl1(:), qextl2(:), qintl(:) !< external and internal subcell flows
    type(SubcellEventType), allocatable :: steps(:) !< events of a track, from Rust
  contains
    procedure, public :: apply => apply_msp
    procedure, public :: deallocate
    procedure, private :: track_subcell
  end type MethodSubcellPollockType

contains

  !> @brief Create a new Pollock's subcell method
  subroutine create_method_subcell_pollock(method)
    ! dummy
    type(MethodSubcellPollockType), pointer :: method
    ! local
    type(SubcellRectType), pointer :: subcell

    allocate (method)
    call create_subcell_rect(subcell)
    method%subcell => subcell
    method%name => method%subcell%type
    method%delegates = .false.
  end subroutine create_method_subcell_pollock

  !> @brief Deallocate the Pollock's subcell method
  subroutine deallocate (this)
    class(MethodSubcellPollockType), intent(inout) :: this
    deallocate (this%name)
    if (allocated(this%steps)) deallocate (this%steps)
  end subroutine deallocate

  !> @brief Apply Pollock's method to a rectangular subcell
  subroutine apply_msp(this, particle, tmax)
    ! dummy
    class(MethodSubcellPollockType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    real(DP) :: x_origin
    real(DP) :: y_origin
    real(DP) :: sinrot
    real(DP) :: cosrot

    select type (subcell => this%subcell)
    type is (SubcellRectType)
      ! Transform particle position into local subcell coordinates,
      ! track particle across subcell, convert back to model coords
      ! (sinrot and cosrot should be 0 and 1, respectively, i.e. no
      ! rotation, also no z translation; only x and y translations,
      ! since subcell%zOrigin is always 0 -- z is translated once,
      ! at the cell level, not again here)
      x_origin = subcell%xOrigin
      y_origin = subcell%yOrigin
      sinrot = subcell%sinrot
      cosrot = subcell%cosrot
      call particle%transform(x_origin, y_origin)

      ! Clamp the particle into the subcell in case roundoff in the
      ! model-to-local coordinate transform (e.g. under grid rotation)
      ! left it just outside, analogous to the nudge applied to the
      ! ternary method's barycentric coordinates.
      particle%x = min(max(particle%x, DZERO), subcell%dx)
      particle%y = min(max(particle%y, DZERO), subcell%dy)
      particle%z = min(max(particle%z, DZERO), subcell%dz)

      call this%track_subcell(subcell, particle, tmax)
      call particle%transform(x_origin, y_origin, invert=.true.)
    end select
  end subroutine apply_msp

  !> @brief Track a particle across a rectangular subcell using Pollock's method
  !!
  !! This subroutine consists partly of code written by
  !! David W. Pollock of the USGS for MODPATH 7. PRT's
  !! authors take responsibility for its application in
  !! this context and for any modifications or errors.
  !<
  subroutine track_subcell(this, subcell, particle, tmax)
    use ParticleModule, only: TERM_NO_EXITS_SUB
    ! dummy
    class(MethodSubcellPollockType), intent(inout) :: this
    class(SubcellRectType), intent(in) :: subcell
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    type(SubcellRectArgsType) :: a
    integer(I4B) :: i, i0, ntimes, nsteps

    a%dx = subcell%dx
    a%dy = subcell%dy
    a%dz = subcell%dz
    a%vx1 = subcell%vx1
    a%vx2 = subcell%vx2
    a%vy1 = subcell%vy1
    a%vy2 = subcell%vy2
    a%vz1 = subcell%vz1
    a%vz2 = subcell%vz2

    ! Select user tracking times to solve. If this is the first time step
    ! of the simulation, include all times before it begins; if it is the
    ! last time step include all times after it ends only if the 'extend'
    ! option is on, otherwise times in this period and time step only.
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
    nsteps = prt_msp_rs_track(a, particle%x, particle%y, particle%z, &
                              particle%ttrack, particle%tusertime, tmax, &
                              this%tracktimes%times(i0:), ntimes, &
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

end module MethodSubcellPollockModule
