module MethodCellPollockModule

  use iso_c_binding, only: c_int
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DONE, DZERO
  use MethodModule, only: MethodType, LEVEL_FEATURE, LEVEL_SUBFEATURE
  use MethodCellModule, only: MethodCellType
  use MethodSubcellPollockModule, only: MethodSubcellPollockType, &
                                        create_method_subcell_pollock
  use CellRectModule, only: CellRectType, create_cell_rect
  use SubcellRectModule, only: SubcellRectType, create_subcell_rect
  use ParticleModule, only: ParticleType
  implicit none

  private
  public :: MethodCellPollockType
  public :: create_method_cell_pollock

  type, extends(MethodCellType) :: MethodCellPollockType
    type(MethodSubcellPollockType), pointer :: method_subcell_plck => null()
  contains
    procedure, public :: apply => apply_mcp
    procedure, public :: deallocate => destroy_mcp
    procedure, public :: load => load_mcp
    procedure, public :: load_subcell
    procedure, public :: pass => pass_mcp
  end type MethodCellPollockType

  interface
    function prt_mcp_rs_cell_face(exitface, ipvorigin) result(iface) &
      bind(C, name='prt_mcp_rs_cell_face')
      import :: c_int
      integer(c_int), value :: exitface, ipvorigin
      integer(c_int) :: iface
    end function prt_mcp_rs_cell_face
  end interface

contains

  !> @brief Create a tracking method
  subroutine create_method_cell_pollock(method)
    ! dummy
    type(MethodCellPollockType), pointer :: method
    ! local
    type(CellRectType), pointer :: cell
    type(SubcellRectType), pointer :: subcell

    allocate (method)
    call create_cell_rect(cell)
    method%cell => cell
    method%name => method%cell%type
    method%delegates = .true.
    call create_subcell_rect(subcell)
    method%subcell => subcell

    ! Create subcell method this method can delegate to
    call create_method_subcell_pollock(method%method_subcell_plck)
    ! The lone subcell is the cell, so the cell exit check covers it.
    ! Skip the subcell check to halve cycle detection cost per crossing.
    method%method_subcell_plck%checks_exits = .false.
  end subroutine create_method_cell_pollock

  !> @brief Destroy the tracking method
  subroutine destroy_mcp(this)
    class(MethodCellPollockType), intent(inout) :: this
    deallocate (this%name)

    ! Deallocate owned subcell method
    call this%method_subcell_plck%deallocate()
    deallocate (this%method_subcell_plck)
  end subroutine destroy_mcp

  !> @brief Load subcell tracking method
  subroutine load_mcp(this, particle, next_level, submethod)
    ! modules
    use SubcellModule, only: SubcellType
    ! dummy
    class(MethodCellPollockType), intent(inout) :: this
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
    particle%itrdomain(next_level) = 1
  end subroutine load_mcp

  !> @brief Having exited the lone subcell, pass the particle to the cell face
  !! In this case the lone subcell is the cell.
  subroutine pass_mcp(this, particle)
    ! dummy
    class(MethodCellPollockType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: ipvorigin

    ipvorigin = 1
    select type (cell => this%cell)
    type is (CellRectType)
      ipvorigin = cell%ipvOrigin
    end select
    particle%iboundary(LEVEL_FEATURE) = &
      prt_mcp_rs_cell_face(particle%iboundary(LEVEL_SUBFEATURE), ipvorigin)
  end subroutine pass_mcp

  !> @brief Apply Pollock's method to a rectangular cell
  subroutine apply_mcp(this, particle, tmax)
    ! dummy
    class(MethodCellPollockType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    real(DP) :: xOrigin
    real(DP) :: yOrigin
    real(DP) :: zOrigin
    real(DP) :: sinrot
    real(DP) :: cosrot

    select type (cell => this%cell)
    type is (CellRectType)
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
  end subroutine apply_mcp

  !> @brief Loads the lone rectangular subcell from the rectangular cell
  subroutine load_subcell(this, particle, subcell) !
    ! dummy
    class(MethodCellPollockType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(SubcellRectType), intent(inout) :: subcell

    select type (cell => this%cell)
    type is (CellRectType)
      ! Set cell/subcell numbers
      subcell%icell = cell%defn%icell
      subcell%isubcell = 1

      ! Subcell calculations will be done in local subcell coordinates
      subcell%dx = cell%dx
      subcell%dy = cell%dy
      subcell%dz = cell%dz
      subcell%sinrot = DZERO
      subcell%cosrot = DONE
      subcell%xOrigin = DZERO
      subcell%yOrigin = DZERO
      subcell%zOrigin = DZERO

      ! Set subcell edge velocities
      subcell%vx1 = cell%vx1 ! cell velocities already account for retfactor and porosity
      subcell%vx2 = cell%vx2
      subcell%vy1 = cell%vy1
      subcell%vy2 = cell%vy2
      subcell%vz1 = cell%vz1
      subcell%vz2 = cell%vz2
    end select
  end subroutine load_subcell

end module MethodCellPollockModule
