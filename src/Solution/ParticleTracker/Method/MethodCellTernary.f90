module MethodCellTernaryModule

  use iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr, c_loc
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use MethodModule, only: MethodType, LEVEL_FEATURE, LEVEL_SUBFEATURE
  use MethodCellModule, only: MethodCellType
  use MethodSubcellTernaryModule, only: MethodSubcellTernaryType, &
                                        create_method_subcell_ternary
  use CellPolyModule
  use CellDefnModule
  use SubcellTriModule, only: SubcellTriType, create_subcell_tri
  use ParticleModule
  use GeomUtilModule, only: point_in_polygon
  implicit none

  private
  public :: MethodCellTernaryType
  public :: create_method_cell_ternary

  !> @brief Polygonal cell, and its vertices and velocities, shared with Rust
  type, bind(C) :: TernaryCellArgsType
    type(c_ptr) :: polyvert = c_null_ptr, faceflow = c_null_ptr
    type(c_ptr) :: xvert = c_null_ptr, yvert = c_null_ptr
    type(c_ptr) :: xvertnext = c_null_ptr, yvertnext = c_null_ptr
    type(c_ptr) :: vv0x = c_null_ptr, vv0y = c_null_ptr
    type(c_ptr) :: vv1x = c_null_ptr, vv1y = c_null_ptr
    real(c_double) :: top, bot, porosity, retfactor
    real(c_double) :: xorigin, yorigin, xctr, yctr, vctrx, vctry
    real(c_double) :: ztop, zbot, dz, vztop, vzbot
    integer(c_int) :: nverts
  end type TernaryCellArgsType

  interface
    subroutine prt_mct_rs_load(a) bind(C, name='prt_mct_rs_load')
      import :: TernaryCellArgsType
      type(TernaryCellArgsType), intent(inout) :: a
    end subroutine prt_mct_rs_load

    function prt_mct_rs_find_subcell(a, xi, yi) result(isc) &
      bind(C, name='prt_mct_rs_find_subcell')
      import :: TernaryCellArgsType, c_int, c_double
      type(TernaryCellArgsType), intent(in) :: a
      real(c_double), value :: xi, yi
      integer(c_int) :: isc
    end function prt_mct_rs_find_subcell
  end interface

  type, extends(MethodCellType) :: MethodCellTernaryType
    private
    type(MethodSubcellTernaryType), pointer :: method_subcell_tern => null()
    integer(I4B) :: nverts !< number of vertices
    real(DP), pointer, contiguous, dimension(:) :: xvert => null()
    real(DP), pointer, contiguous, dimension(:) :: yvert => null() !< cell vertex coordinates
    real(DP), pointer, contiguous, dimension(:) :: vv0x => null()
    real(DP), pointer, contiguous, dimension(:) :: vv0y => null()
    real(DP), pointer, contiguous, dimension(:) :: vv1x => null()
    real(DP), pointer, contiguous, dimension(:) :: vv1y => null() !< cell vertex velocities
    real(DP) :: xctr
    real(DP) :: yctr !< cell center coordinates
    real(DP) :: vctrx
    real(DP) :: vctry !< cell center velocities
    real(DP) :: ztop
    real(DP) :: zbot !< cell top and bottom elevations
    real(DP) :: dz !< cell thickness
    real(DP) :: vztop
    real(DP) :: vzbot !< cell top and bottom velocities
    real(DP), pointer, contiguous, dimension(:) :: xvertnext => null()
    real(DP), pointer, contiguous, dimension(:) :: yvertnext => null() !< arrays of shifted cell vertex coordinates
    integer(I4B), public, pointer :: zeromethod
    type(TernaryCellArgsType) :: rs !< the cell as passed to Rust
  contains
    procedure, public :: apply => apply_mct
    procedure, public :: deallocate => destroy_mct
    procedure, public :: load => load_mct
    procedure, public :: load_subcell
    procedure, public :: pass => pass_mct
  end type MethodCellTernaryType

contains

  !> @brief Create a tracking method
  subroutine create_method_cell_ternary(method)
    ! dummy
    type(MethodCellTernaryType), pointer :: method
    ! local
    type(CellPolyType), pointer :: cell
    type(SubcellTriType), pointer :: subcell

    allocate (method)
    call create_cell_poly(cell)
    method%cell => cell
    method%name => method%cell%type
    method%delegates = .true.
    call create_subcell_tri(subcell)
    method%subcell => subcell

    ! Create subcell method this method can delegate to
    call create_method_subcell_ternary(method%method_subcell_tern)
  end subroutine create_method_cell_ternary

  !> @brief Destroy the tracking method
  subroutine destroy_mct(this)
    class(MethodCellTernaryType), intent(inout) :: this
    deallocate (this%name)

    ! Deallocate owned subcell method
    call this%method_subcell_tern%deallocate()
    deallocate (this%method_subcell_tern)

    ! Deallocate vertex arrays
    if (associated(this%xvert)) then
      deallocate (this%xvert)
      deallocate (this%yvert)
      deallocate (this%vv0x)
      deallocate (this%vv0y)
      deallocate (this%vv1x)
      deallocate (this%vv1y)
      deallocate (this%xvertnext)
      deallocate (this%yvertnext)
    end if
  end subroutine destroy_mct

  !> @brief Load subcell into tracking method
  subroutine load_mct(this, particle, next_level, submethod)
    ! dummy
    class(MethodCellTernaryType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer(I4B), intent(in) :: next_level
    class(MethodType), pointer, intent(inout) :: submethod

    select type (subcell => this%subcell)
    type is (SubcellTriType)
      call this%load_subcell(particle, subcell)
    end select

    call this%method_subcell_tern%init( &
      fmi=this%fmi, &
      cell=this%cell, &
      subcell=this%subcell, &
      events=this%events, &
      tracktimes=this%tracktimes)
    submethod => this%method_subcell_tern
  end subroutine load_mct

  !> @brief Pass particle to next subcell if there is one, or to the cell face
  subroutine pass_mct(this, particle)
    ! dummy
    class(MethodCellTernaryType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: isc
    integer(I4B) :: exitFace
    integer(I4B) :: inface

    exitFace = particle%iboundary(LEVEL_SUBFEATURE)
    isc = particle%itrdomain(LEVEL_SUBFEATURE)

    select case (exitFace)
    case (0)
      ! Subcell interior (cell interior)
      inface = -1
    case (1)
      ! Subcell face 1 (cell face)
      inface = isc
      if (inface .eq. 0) inface = this%nverts
    case (2)
      ! Subcell face --> next subcell in "cycle" (cell interior)
      isc = isc + 1
      if (isc .gt. this%nverts) isc = 1
      particle%itrdomain(LEVEL_SUBFEATURE) = isc
      particle%iboundary(LEVEL_SUBFEATURE) = 3
      inface = 0
    case (3)
      ! Subcell face --> preceding subcell in "cycle" (cell interior)
      isc = isc - 1
      if (isc .lt. 1) isc = this%nverts
      particle%itrdomain(LEVEL_SUBFEATURE) = isc
      particle%iboundary(LEVEL_SUBFEATURE) = 2
      inface = 0
    case (4)
      ! Subcell bottom (cell bottom)
      inface = this%nverts + 2
    case (5)
      ! Subcell top (cell top)
      inface = this%nverts + 3
    end select

    if (inface .eq. -1) then
      particle%iboundary(LEVEL_FEATURE) = 0
    else if (inface .eq. 0) then
      particle%iboundary(LEVEL_FEATURE) = 0
    else
      particle%iboundary(LEVEL_FEATURE) = inface
    end if
  end subroutine pass_mct

  !> @brief Apply the ternary method to a polygonal cell
  subroutine apply_mct(this, particle, tmax)
    ! dummy
    class(MethodCellTernaryType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    real(DP) :: xO, yO

    select type (cell => this%cell)
    type is (CellPolyType)
      call this%assess(particle, this%cell%defn, tmax)
      if (.not. particle%advancing) return

      ! Number of vertices
      this%nverts = cell%defn%npolyverts

      ! (Re)allocate type-bound arrays
      if (associated(this%xvert)) then
        deallocate (this%xvert)
        deallocate (this%yvert)
        deallocate (this%vv0x)
        deallocate (this%vv0y)
        deallocate (this%vv1x)
        deallocate (this%vv1y)
        deallocate (this%xvertnext)
        deallocate (this%yvertnext)
      end if

      allocate (this%xvert(this%nverts))
      allocate (this%yvert(this%nverts))
      allocate (this%vv0x(this%nverts))
      allocate (this%vv0y(this%nverts))
      allocate (this%vv1x(this%nverts))
      allocate (this%vv1y(this%nverts))
      allocate (this%xvertnext(this%nverts))
      allocate (this%yvertnext(this%nverts))

      ! Cell vertices relative to the corner of the cell's bounding box
      ! closest to the model origin, and the vertex velocities, from Rust
      this%rs%polyvert = c_loc(cell%defn%polyvert)
      this%rs%faceflow = c_loc(cell%defn%faceflow)
      this%rs%xvert = c_loc(this%xvert)
      this%rs%yvert = c_loc(this%yvert)
      this%rs%xvertnext = c_loc(this%xvertnext)
      this%rs%yvertnext = c_loc(this%yvertnext)
      this%rs%vv0x = c_loc(this%vv0x)
      this%rs%vv0y = c_loc(this%vv0y)
      this%rs%vv1x = c_loc(this%vv1x)
      this%rs%vv1y = c_loc(this%vv1y)
      this%rs%top = cell%defn%top
      this%rs%bot = cell%defn%bot
      this%rs%porosity = cell%defn%porosity
      this%rs%retfactor = cell%defn%retfactor
      this%rs%nverts = this%nverts
      call prt_mct_rs_load(this%rs)
      xO = this%rs%xorigin
      yO = this%rs%yorigin
      this%xctr = this%rs%xctr
      this%yctr = this%rs%yctr
      this%vctrx = this%rs%vctrx
      this%vctry = this%rs%vctry
      this%ztop = this%rs%ztop
      this%zbot = this%rs%zbot
      this%dz = this%rs%dz
      this%vztop = this%rs%vztop
      this%vzbot = this%rs%vzbot

      ! Transform model coordinates to local cell coordinates
      ! (translated/rotated but not scaled relative to model),
      ! track the particle over the cell, then transform back.
      call particle%transform(xO, yO)
      call this%track(particle, 2, tmax)
      call particle%transform(xO, yO, invert=.true.)
      call particle%reset_transform()
    end select
  end subroutine apply_mct

  !> @brief Loads a triangular subcell from the polygonal cell
  subroutine load_subcell(this, particle, subcell)
    ! dummy
    class(MethodCellTernaryType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    class(SubcellTriType), intent(inout) :: subcell
    ! local
    integer(I4B) :: ic, isc, iv0

    select type (cell => this%cell)
    type is (CellPolyType)
      ic = cell%defn%icell
      subcell%icell = ic
      isc = particle%itrdomain(LEVEL_SUBFEATURE)
      if (isc .le. 0) then
        isc = prt_mct_rs_find_subcell(this%rs, particle%x, particle%y)
        if (isc .le. 0) then
          print *, "error -- initial triangle not found in cell ", ic, &
            " for particle at ", particle%x, particle%y, particle%z

          call pstop(1)
        else
          particle%itrdomain(LEVEL_SUBFEATURE) = isc
        end if
      end if
      subcell%isubcell = isc

      ! Set coordinates and velocities at vertices of triangular subcell
      iv0 = isc
      subcell%x0 = this%xvert(iv0)
      subcell%y0 = this%yvert(iv0)
      subcell%x1 = this%xvertnext(iv0)
      subcell%y1 = this%yvertnext(iv0)
      subcell%x2 = this%xctr
      subcell%y2 = this%yctr
      subcell%v0x = this%vv0x(iv0)
      subcell%v0y = this%vv0y(iv0)
      subcell%v1x = this%vv1x(iv0) ! the indices here actually refer to subcells, not vertices
      subcell%v1y = this%vv1y(iv0)
      subcell%v2x = this%vctrx
      subcell%v2y = this%vctry
      subcell%ztop = this%ztop
      subcell%zbot = this%zbot
      subcell%dz = this%dz
      subcell%vzbot = this%vzbot
      subcell%vztop = this%vztop
    end select
  end subroutine load_subcell

end module MethodCellTernaryModule

