module CellUtilModule
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc, c_null_ptr
  use KindModule, only: I4B
  use CellDefnModule, only: CellDefnType
  use CellRectModule, only: CellRectType, create_cell_rect
  implicit none

  private
  public :: cell_poly_to_rect
  public :: cell_poly_to_quad
  public :: PolyCellArgsType, CellRectArgsType
  public :: poly_cell_args, set_cell_rect

  !> @brief Polygonal cell definition passed to Rust
  type, bind(C) :: PolyCellArgsType
    type(c_ptr) :: polyvert, faceflow, ispv180
    real(c_double) :: top, bot, porosity, retfactor, distflow
    integer(c_int) :: nverts
  end type PolyCellArgsType

  !> @brief Rectangular cell returned by Rust
  type, bind(C) :: CellRectArgsType
    real(c_double) :: dx, dy, dz, sinrot, cosrot
    real(c_double) :: vx1, vx2, vy1, vy2, vz1, vz2
    real(c_double) :: xorigin, yorigin, zorigin
    integer(c_int) :: ipvorigin
  end type CellRectArgsType

  !> @brief Quad-refined cell returned by Rust
  type, bind(C) :: CellRectQuadArgsType
    real(c_double) :: dx, dy, dz, sinrot, cosrot
    real(c_double) :: xorigin, yorigin, zorigin
    real(c_double) :: qextl1(4), qextl2(4), qintl(5), rectflow(2, 4)
    integer(c_int) :: irectvert(5), ipv4irv(2, 4), irvorigin
  end type CellRectQuadArgsType

  interface
    subroutine prt_cu_rs_poly_to_rect(a, rect) &
      bind(C, name='prt_cu_rs_poly_to_rect')
      import :: PolyCellArgsType, CellRectArgsType
      type(PolyCellArgsType), intent(in) :: a
      type(CellRectArgsType), intent(inout) :: rect
    end subroutine prt_cu_rs_poly_to_rect

    subroutine prt_cu_rs_poly_to_quad(a, quad) &
      bind(C, name='prt_cu_rs_poly_to_quad')
      import :: PolyCellArgsType, CellRectQuadArgsType
      type(PolyCellArgsType), intent(in) :: a
      type(CellRectQuadArgsType), intent(inout) :: quad
    end subroutine prt_cu_rs_poly_to_quad
  end interface

contains

  !> @brief Rust arguments for a cell definition
  function poly_cell_args(defn) result(a)
    type(CellDefnType), pointer, intent(in) :: defn
    type(PolyCellArgsType) :: a

    a%polyvert = c_loc(defn%polyvert)
    a%faceflow = c_loc(defn%faceflow)
    a%ispv180 = c_null_ptr
    a%top = defn%top
    a%bot = defn%bot
    a%porosity = defn%porosity
    a%retfactor = defn%retfactor
    a%distflow = defn%distflow
    a%nverts = defn%npolyverts
  end function poly_cell_args

  !> @brief Copy a rectangular cell returned by Rust
  subroutine set_cell_rect(rect, a)
    type(CellRectType), intent(inout) :: rect
    type(CellRectArgsType), intent(in) :: a

    rect%dx = a%dx
    rect%dy = a%dy
    rect%dz = a%dz
    rect%sinrot = a%sinrot
    rect%cosrot = a%cosrot
    rect%vx1 = a%vx1
    rect%vx2 = a%vx2
    rect%vy1 = a%vy1
    rect%vy2 = a%vy2
    rect%vz1 = a%vz1
    rect%vz2 = a%vz2
    rect%xOrigin = a%xorigin
    rect%yOrigin = a%yorigin
    rect%zOrigin = a%zorigin
    rect%ipvOrigin = a%ipvorigin
  end subroutine set_cell_rect

  !> @brief Convert CellPoly representation to CellRect.
  !! Assumes the conversion is possible.
  subroutine cell_poly_to_rect(poly, rect)
    use CellPolyModule, only: CellPolyType
    ! dummy
    type(CellPolyType), intent(in), pointer :: poly
    type(CellRectType), intent(inout), pointer :: rect
    ! local
    type(CellRectArgsType) :: r

    ! Translate and rotate the cell into local coordinates with the
    ! "southwest" vertex at the origin, and compute the face velocities
    call create_cell_rect(rect)
    call prt_cu_rs_poly_to_rect(poly_cell_args(poly%defn), r)
    rect%defn = poly%defn
    call set_cell_rect(rect, r)
  end subroutine cell_poly_to_rect

  !> @brief Convert CellPoly representation to CellRectQuad.
  !! Assumes the conversion is possible.
  subroutine cell_poly_to_quad(poly, quad)
    use CellRectQuadModule, only: CellRectQuadType, create_cell_rect_quad
    use CellPolyModule, only: CellPolyType
    ! dummy
    type(CellPolyType), intent(in), pointer :: poly
    type(CellRectQuadType), intent(inout), pointer :: quad
    ! local
    type(PolyCellArgsType) :: a
    type(CellRectQuadArgsType) :: q
    integer(c_int), target :: ispv180(poly%defn%npolyverts)
    integer(I4B) :: i, j

    call create_cell_rect_quad(quad)
    call quad%init_from(poly%defn)

    ! Translate and rotate the cell into local coordinates with the
    ! "southwest" rectangle vertex at the origin, and compute the external
    ! and internal subcell flows
    do i = 1, poly%defn%npolyverts
      ispv180(i) = 0
      if (poly%defn%ispv180(i)) ispv180(i) = 1
    end do
    a = poly_cell_args(poly%defn)
    a%ispv180 = c_loc(ispv180)
    call prt_cu_rs_poly_to_quad(a, q)

    quad%dx = q%dx
    quad%dy = q%dy
    quad%dz = q%dz
    quad%sinrot = q%sinrot
    quad%cosrot = q%cosrot
    quad%xOrigin = q%xorigin
    quad%yOrigin = q%yorigin
    quad%zOrigin = q%zorigin
    quad%irvOrigin = q%irvorigin
    do i = 1, 4
      quad%qextl1(i) = q%qextl1(i)
      quad%qextl2(i) = q%qextl2(i)
      do j = 1, 2
        quad%rectflow(j, i) = q%rectflow(j, i)
        quad%ipv4irv(j, i) = q%ipv4irv(j, i)
      end do
    end do
    do i = 1, 5
      quad%qintl(i) = q%qintl(i)
      quad%irectvert(i) = q%irectvert(i)
    end do
  end subroutine cell_poly_to_quad

end module CellUtilModule
