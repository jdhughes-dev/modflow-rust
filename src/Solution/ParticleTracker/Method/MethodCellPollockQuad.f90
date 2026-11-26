module MethodCellPollockQuadModule

  use iso_c_binding, only: c_int, c_double
  use KindModule, only: DP, I4B
  use ErrorUtilModule, only: pstop
  use ConstantsModule, only: DONE, DZERO
  use MethodModule, only: MethodType, LEVEL_FEATURE, LEVEL_SUBFEATURE
  use MethodCellModule, only: MethodCellType
  use MethodSubcellPollockModule, only: MethodSubcellPollockType, &
                                        create_method_subcell_pollock
  use CellRectQuadModule, only: CellRectQuadType, create_cell_rect_quad
  use CellDefnModule, only: CellDefnType
  use SubcellRectModule, only: SubcellRectType, create_subcell_rect
  use ParticleModule, only: ParticleType
  implicit none

  private
  public :: MethodCellPollockQuadType
  public :: create_method_cell_quad

  !> @brief Quad-refined cell passed to Rust
  type, bind(C) :: QuadCellArgsType
    real(c_double) :: dx, dy, top, bot, porosity, retfactor
    real(c_double) :: qintl(5), qextl1(4), qextl2(4)
    real(c_double) :: qbot, qtop
  end type QuadCellArgsType

  !> @brief Subcell size, face velocities, and origin returned by Rust
  type, bind(C) :: QuadSubcellArgsType
    real(c_double) :: dx, dy, dz, vx1, vx2, vy1, vy2, vz1, vz2
    real(c_double) :: xorigin, yorigin
  end type QuadSubcellArgsType

  interface
    function prt_mcpq_rs_load_subcell(cell, isc, x, y, subcell) result(n) &
      bind(C, name='prt_mcpq_rs_load_subcell')
      import :: QuadCellArgsType, QuadSubcellArgsType, c_int, c_double
      type(QuadCellArgsType), intent(in) :: cell
      integer(c_int), value :: isc
      real(c_double), value :: x, y
      type(QuadSubcellArgsType), intent(inout) :: subcell
      integer(c_int) :: n
    end function prt_mcpq_rs_load_subcell
  end interface

  type, extends(MethodCellType) :: MethodCellPollockQuadType
    type(MethodSubcellPollockType), pointer :: method_subcell_plck => null()
  contains
    procedure, public :: apply => apply_mcpq
    procedure, public :: deallocate
    procedure, public :: load => load_mcpq
    procedure, public :: load_subcell
    procedure, public :: pass => pass_mcpq
  end type MethodCellPollockQuadType

contains

  !> @brief Create a new Pollock quad-refined cell method
  subroutine create_method_cell_quad(method)
    ! dummy
    type(MethodCellPollockQuadType), pointer :: method
    ! local
    type(CellRectQuadType), pointer :: cell
    type(SubcellRectType), pointer :: subcell

    allocate (method)
    call create_cell_rect_quad(cell)
    method%cell => cell
    method%name => method%cell%type
    method%delegates = .true.
    call create_subcell_rect(subcell)
    method%subcell => subcell

    ! Create subcell method this method can delegate to
    call create_method_subcell_pollock(method%method_subcell_plck)
  end subroutine create_method_cell_quad

  !> @brief Deallocate the Pollock quad-refined cell method
  subroutine deallocate (this)
    class(MethodCellPollockQuadType), intent(inout) :: this
    deallocate (this%name)

    ! Deallocate owned subcell method
    call this%method_subcell_plck%deallocate()
    deallocate (this%method_subcell_plck)
  end subroutine deallocate

  !> @brief Load subcell into tracking method
  subroutine load_mcpq(this, particle, next_level, submethod)
    class(MethodCellPollockQuadType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer, intent(in) :: next_level
    class(MethodType), pointer, intent(inout) :: submethod

    select type (subcell => this%subcell)
    type is (SubcellRectType)
      call this%load_subcell(particle, subcell)
    end select
    call this%method_subcell_plck%init( &
      fmi=this%fmi, &
      cell=this%cell, &
      subcell=this%subcell, &
      events=this%events, &
      tracktimes=this%tracktimes)
    submethod => this%method_subcell_plck
  end subroutine load_mcpq

  !> @brief Pass particle to next subcell if there is one, or to the cell face
  subroutine pass_mcpq(this, particle)
    ! dummy
    class(MethodCellPollockQuadType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: isc, exitFace, npolyverts, inface, infaceoff

    select type (cell => this%cell)
    type is (CellRectQuadType)
      exitFace = particle%iboundary(LEVEL_SUBFEATURE)
      isc = particle%itrdomain(LEVEL_SUBFEATURE)
      npolyverts = cell%defn%npolyverts

      ! exitFace uses MODPATH 7 iface convention here
      select case (exitFace)
      case (0)
        ! Subcell interior (cell interior)
        inface = -1
      case (1)
        select case (isc)
        case (1)
          ! W face, subcell 1 --> E face, subcell 4  (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 4
          particle%iboundary(LEVEL_SUBFEATURE) = 2
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        case (2)
          ! W face, subcell 2 --> E face, subcell 3 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 3
          particle%iboundary(LEVEL_SUBFEATURE) = 2
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        case (3)
          ! W face, subcell 3 (cell face)
          inface = 1 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = 0
        case (4)
          ! W face, subcell 4 (cell face)
          inface = 2 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = -1
        end select
      case (2)
        select case (isc)
        case (1)
          ! E face, subcell 1 (cell face)
          inface = 3 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = 0
        case (2)
          ! E face, subcell 2 (cell face)
          inface = 4 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = -1
        case (3)
          ! E face, subcell 3 --> W face, subcell 2 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 2
          particle%iboundary(LEVEL_SUBFEATURE) = 1
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        case (4)
          ! E face, subcell 4 --> W face subcell 1 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 1
          particle%iboundary(LEVEL_SUBFEATURE) = 1
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        end select
      case (3)
        select case (isc)
        case (1)
          ! S face, subcell 1 --> N face, subcell 2 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 2
          particle%iboundary(LEVEL_SUBFEATURE) = 4
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        case (2)
          ! S face, subcell 2 (cell face)
          inface = 4 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = 0
        case (3)
          ! S face, subcell 3 (cell face)
          inface = 1 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = -1
        case (4)
          ! S face, subcell 4 --> N face, subcell 3 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 3
          particle%iboundary(LEVEL_SUBFEATURE) = 4
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        end select
      case (4)
        select case (isc)
        case (1)
          ! N face, subcell 1 (cell face)
          inface = 3 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = -1
        case (2)
          ! N face, subcell 2 --> S face, subcell 1 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 1
          particle%iboundary(LEVEL_SUBFEATURE) = 3
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        case (3)
          ! N face, subcell 3 --> S face, subcell 4 (cell interior)
          particle%itrdomain(LEVEL_SUBFEATURE) = 4
          particle%iboundary(LEVEL_SUBFEATURE) = 3
          inface = 0 ! want Domain(2) unchanged; Boundary(2) = 0
        case (4)
          ! N face, subcell 4 (cell face)
          inface = 2 ! want Domain(2) = -Domain(2); Boundary(2) = inface
          infaceoff = 0
        end select
      case (5)
        ! Subcell bottom (cell bottom)
        inface = npolyverts + 2 ! want Domain(2) = -Domain(2); Boundary(2) = inface
      case (6)
        ! Subcell top (cell top)
        inface = npolyverts + 3 ! want Domain(2) = -Domain(2); Boundary(2) = inface
      end select

      if (inface .eq. -1) then
        particle%iboundary(LEVEL_FEATURE) = 0
      else if (inface .eq. 0) then
        particle%iboundary(LEVEL_FEATURE) = 0
      else
        if ((inface .ge. 1) .and. (inface .le. 4)) then
          ! Account for local cell rotation
          inface = inface + cell%irvOrigin - 1
          if (inface .gt. 4) inface = inface - 4
          inface = cell%irectvert(inface) + infaceoff
          if (inface .lt. 1) inface = inface + npolyverts
        end if
        particle%iboundary(LEVEL_FEATURE) = inface
      end if
    end select
  end subroutine pass_mcpq

  !> @brief Solve the quad-rectangular cell via Pollock's method
  subroutine apply_mcpq(this, particle, tmax)
    ! dummy
    class(MethodCellPollockQuadType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    double precision :: xOrigin, yOrigin, zOrigin, sinrot, cosrot

    select type (cell => this%cell)
    type is (CellRectQuadType)
      call this%assess(particle, this%cell%defn, tmax)
      if (.not. particle%advancing) return

      ! Transform model coordinates to local cell coordinates
      ! (translated/rotated but not scaled relative to model),
      ! track the particle over the cell, then transform back.
      xOrigin = cell%xOrigin
      yOrigin = cell%yOrigin
      zOrigin = cell%zOrigin
      sinrot = cell%sinrot
      cosrot = cell%cosrot
      call particle%transform(xOrigin, yOrigin, zOrigin, &
                              sinrot, cosrot)
      call this%track(particle, 2, tmax)
      call particle%transform(xOrigin, yOrigin, zOrigin, &
                              sinrot, cosrot, invert=.true.)
      call particle%reset_transform()
    end select
  end subroutine apply_mcpq

  !> @brief Load the rectangular subcell from the rectangular cell
  subroutine load_subcell(this, particle, subcell)
    ! dummy
    class(MethodCellPollockQuadType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    class(SubcellRectType), intent(inout) :: subcell
    ! local
    type(QuadCellArgsType) :: a
    type(QuadSubcellArgsType) :: s
    integer(I4B) :: i, isc, isc0, npolyverts

    select type (cell => this%cell)
    type is (CellRectQuadType)
      npolyverts = cell%defn%npolyverts
      a%dx = cell%dx
      a%dy = cell%dy
      a%top = cell%defn%top
      a%bot = cell%defn%bot
      a%porosity = cell%defn%porosity
      a%retfactor = cell%defn%retfactor
      do i = 1, 4
        a%qintl(i) = cell%qintl(i)
        a%qextl1(i) = cell%qextl1(i)
        a%qextl2(i) = cell%qextl2(i)
      end do
      a%qintl(5) = cell%qintl(5)
      a%qbot = cell%defn%faceflow(npolyverts + 2)
      a%qtop = cell%defn%faceflow(npolyverts + 3)

      ! Subcells 1, 2, 3, and 4 are Pollock's subcells A, B, C, and D,
      ! respectively; if not already known, Rust finds the subcell
      isc0 = particle%itrdomain(LEVEL_SUBFEATURE)
      isc = prt_mcpq_rs_load_subcell(a, isc0, particle%x, particle%y, s)
      if (isc0 <= 0) then
        subcell%isubcell = isc
        particle%itrdomain(LEVEL_SUBFEATURE) = isc
      end if

      subcell%dx = s%dx
      subcell%dy = s%dy
      subcell%dz = s%dz
      subcell%sinrot = DZERO
      subcell%cosrot = DONE
      subcell%xOrigin = s%xorigin
      subcell%yOrigin = s%yorigin
      subcell%zOrigin = DZERO
      subcell%vx1 = s%vx1
      subcell%vx2 = s%vx2
      subcell%vy1 = s%vy1
      subcell%vy2 = s%vy2
      subcell%vz1 = s%vz1
      subcell%vz2 = s%vz2
    end select
  end subroutine load_subcell

end module MethodCellPollockQuadModule
