module CellRectQuadModule

  use KindModule, only: DP, I4B
  use CellModule, only: CellType
  use CellDefnModule, only: CellDefnType, create_defn
  implicit none

  private
  public :: CellRectQuadType
  public :: create_cell_rect_quad

  type, extends(CellType) :: CellRectQuadType
    real(DP) :: dx !< dimension of cell in local x direction
    real(DP) :: dy !< dimension of cell in local y direction
    real(DP) :: dz !< dimension of cell in z direction

    real(DP) :: sinrot !< sine of rotation angle for local (x, y)
    real(DP) :: cosrot !< cosine of rotation angle for local (x, y)

    integer(I4B) :: irvOrigin !< origin rectangle vertex
    real(DP) :: xOrigin !< model x origin for local (x, y)
    real(DP) :: yOrigin !< model y origin for local (x, y)
    real(DP) :: zOrigin !< model z origin for local z

    real(DP) :: qextl1(4), qextl2(4), qintl(5) !< external and internal subcell flows for the cell
    integer(I4B), allocatable :: irectvert(:) !< list of indices of the rectangle vertices
    integer(I4B), allocatable :: ipv4irv(:, :) !< list of the polygon vertex indices that correspond to the rectangle vertex indices
    real(DP), allocatable :: rectflow(:, :) !< flow(s) for each rectangle face
  contains
    procedure :: destroy => destroy_cell_rect_quad !< destructor for the cell
    procedure :: init_from !< initializes the cell from an existing cell
  end type CellRectQuadType

contains

  !> @brief Create a new rectangular-quad cell
  subroutine create_cell_rect_quad(cell)
    type(CellRectQuadType), pointer :: cell
    allocate (cell)
    call create_defn(cell%defn)
    allocate (cell%irectvert(5))
    allocate (cell%ipv4irv(2, 4))
    allocate (cell%rectflow(2, 4))
    allocate (cell%type)
    cell%type = 'rectquad'
  end subroutine create_cell_rect_quad

  !> @brief Destroy the rectangular-quad cell
  subroutine destroy_cell_rect_quad(this)
    class(CellRectQuadType), intent(inout) :: this
    deallocate (this%defn)
    deallocate (this%irectvert)
    deallocate (this%type)
  end subroutine destroy_cell_rect_quad

  !> @brief Initialize a rectangular-quad cell from cell definition
  subroutine init_from(this, defn)
    class(CellRectQuadType), intent(inout) :: this
    type(CellDefnType), pointer :: defn
    this%defn => defn
  end subroutine init_from

end module CellRectQuadModule
