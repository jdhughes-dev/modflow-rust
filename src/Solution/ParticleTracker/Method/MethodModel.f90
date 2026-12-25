module MethodModelModule
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DONE
  use MethodModule, only: MethodType, LEVEL_MODEL, LEVEL_FEATURE, &
                          LEVEL_SUBFEATURE
  use ParticleModule, only: ParticleType, TERM_BOUNDARY
  use CellDefnModule, only: CellDefnType, SATURATION_DRY, &
                            SATURATION_WATERTABLE, &
                            SATURATION_SATURATED
  use CellModule, only: CellType
  use CellPolyModule, only: CellPolyType
  use CellRectModule, only: CellRectType
  use CellRectQuadModule, only: CellRectQuadType
  use CellUtilModule, only: cell_poly_to_rect, cell_poly_to_quad
  use MethodCellPollockModule, only: MethodCellPollockType
  use MethodCellPollockQuadModule, only: MethodCellPollockQuadType
  use MethodCellTernaryModule, only: MethodCellTernaryType
  use MethodCellPassToBotModule, only: MethodCellPassToBotType
  use ArrayHandlersModule, only: ExpandArray
  use ParticleEventModule, only: ParticleEventType
  use MathUtilModule, only: is_close
  use ErrorUtilModule, only: pstop

  private
  public :: MethodModelType
  public :: prt_mm_rs_map_z

  !> @brief Flows of a cell passed to Rust, and its flags and net
  !! distributed flow returned
  !<
  type, bind(C) :: CellFlowsArgsType
    type(c_ptr) :: boundaryflows, flowja, facenbr, faceflow
    real(c_double) :: source, sink, storage, distflow
    integer(c_int) :: nodes, maxfaces, icell, nrow, nverts, nslots
    integer(c_int) :: itopbnd, isinkabove, isatstat, iweaksink, inoexitface
  end type CellFlowsArgsType

  !> @brief Cell shapes returned by Rust
  enum, bind(C)
    enumerator :: SHAPE_POLYGON = 0 !< tracked by the ternary method
    enumerator :: SHAPE_RECT = 1 !< a rectangle
    enumerator :: SHAPE_QUAD = 2 !< a rectangle with refined faces
  end enum

  interface
    subroutine prt_mm_rs_load_cell_flows(a) &
      bind(C, name='prt_mm_rs_load_cell_flows')
      import :: CellFlowsArgsType
      type(CellFlowsArgsType), intent(inout) :: a
    end subroutine prt_mm_rs_load_cell_flows

    function prt_mm_rs_map_z(z, topfrom, botfrom, top, bot, sat) result(zn) &
      bind(C, name='prt_mm_rs_map_z')
      import :: c_double
      real(c_double), value :: z, topfrom, botfrom, top, bot, sat
      real(c_double) :: zn
    end function prt_mm_rs_map_z

    function prt_mdisv_rs_load_cell_flags(polyvert, nverts, ispv180) &
      result(ishape) bind(C, name='prt_mdisv_rs_load_cell_flags')
      import :: c_int, c_double
      real(c_double), dimension(*), intent(in) :: polyvert
      integer(c_int), value :: nverts
      integer(c_int), dimension(*), intent(inout) :: ispv180
      integer(c_int) :: ishape
    end function prt_mdisv_rs_load_cell_flags
  end interface

  type, abstract, extends(MethodType) :: MethodModelType
    ! cell methods, created by the grid types that use them
    type(MethodCellPollockType), pointer :: method_cell_plck => null()
    type(MethodCellPollockQuadType), pointer :: method_cell_quad => null()
    type(MethodCellTernaryType), pointer :: method_cell_tern => null()
    type(MethodCellPassToBotType), pointer :: method_cell_ptb => null()
  contains
    procedure, public :: assess
    procedure, public :: get_level
    procedure, public :: pass => pass_to_neighbor
    ! cell transfer utilities
    procedure :: update_flowja
    procedure :: load_particle
    ! cell load utilities
    procedure :: load_cell_properties
    procedure :: has_sink_above
    procedure :: load_cell_saturation_status
    procedure :: load_cell_flags
    procedure :: load_cell_flows
    procedure :: load_cell_method
  end type MethodModelType

contains

  !> @brief Check particle reporting/termination status
  subroutine assess(this, particle, cell_defn, tmax)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: cell_defn
    real(DP), intent(in) :: tmax
    ! noop
  end subroutine assess

  !> @brief Get the model method's level.
  function get_level(this) result(level)
    class(MethodModelType), intent(in) :: this
    integer(I4B) :: level
    level = LEVEL_MODEL
  end function get_level

  !> @brief Load cell properties from the grid, FMI and MIP.
  !! The cell top is the top of the saturated part of the cell.
  subroutine load_cell_properties(this, ic, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    integer(I4B), intent(in) :: ic
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    real(DP) :: top, bot

    top = this%fmi%dis%top(ic)
    bot = this%fmi%dis%bot(ic)
    defn%icell = ic
    defn%top = bot + this%fmi%gwfsat(ic) * (top - bot)
    defn%bot = bot
    defn%porosity = this%porosity(ic)
    defn%retfactor = this%retfactor(ic)
    defn%izone = this%izone(ic)
  end subroutine load_cell_properties

  !> @brief Pass a particle to the next cell, if there is one.
  subroutine pass_to_neighbor(this, particle)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: inbr
    integer(I4B) :: ipos

    associate (defn => this%cell%defn)
      inbr = defn%facenbr(particle%iboundary(LEVEL_FEATURE))

      ! todo AMP: reconsider when multiple models supported
      if (inbr == 0) then
        call this%terminate(particle, status=TERM_BOUNDARY)
        return
      end if

      ipos = this%fmi%dis%con%ia(defn%icell) + inbr
      call this%update_flowja(ipos)
      call this%load_particle(particle, this%fmi%dis%con%ja(ipos))
    end associate
  end subroutine pass_to_neighbor

  !> @brief Update cell-cell flows of particle mass.
  !! Every particle is currently assigned unit mass.
  subroutine update_flowja(this, ipos)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    integer(I4B), intent(in) :: ipos !< connection crossed
    ! local
    integer(I4B) :: isym

    ! leaving old cell
    this%flowja(ipos) = this%flowja(ipos) - DONE

    ! entering new cell
    isym = this%fmi%dis%con%isym(ipos)
    this%flowja(isym) = this%flowja(isym) + DONE
  end subroutine update_flowja

  !> @brief Load the particle into a neighbor of the current cell.
  !!
  !! Assumes the particle is on the current cell's exit face. If
  !! that is a lateral face, the particle keeps its relative height
  !! in the saturated thickness.
  !<
  subroutine load_particle(this, particle, ic)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer(I4B), intent(in) :: ic !< neighbor cell

    associate (defn => this%cell%defn, dis => this%fmi%dis)
      if (particle%iboundary(LEVEL_FEATURE) < defn%npolyverts + 2) then
        particle%z = prt_mm_rs_map_z(particle%z, defn%top, defn%bot, &
                                     dis%top(ic), dis%bot(ic), &
                                     this%fmi%gwfsat(ic))
      end if

      particle%icu = dis%get_nodeuser(ic)
      particle%ilay = (particle%icu - 1) / dis%get_ncpl() + 1
      particle%itrdomain(LEVEL_FEATURE) = ic
      particle%itrdomain(LEVEL_SUBFEATURE:) = 0
      particle%iboundary(LEVEL_FEATURE:) = 0
    end associate
  end subroutine load_particle

  !> @brief Whether a boundary package removes water from
  !! any of the dry cells directly above the given cell.
  function has_sink_above(this, ic) result(has_sink)
    ! dummy
    class(MethodModelType), intent(in) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    logical(LGP) :: has_sink
    ! local
    integer(I4B) :: n, nabove, ipos

    has_sink = .false.
    n = ic
    do while (.not. has_sink)
      nabove = 0
      associate (con => this%fmi%dis%con)
        do ipos = con%ia(n) + 1, con%ia(n + 1) - 1
          if (con%ihc(con%jas(ipos)) == 0 .and. con%ja(ipos) < n) &
            nabove = con%ja(ipos)
        end do
      end associate
      if (nabove == 0) return
      if (this%fmi%ibdgwfsat0(nabove) /= 0) return
      has_sink = this%fmi%SinkFlows(nabove) < DZERO .or. &
                 any(this%fmi%BoundaryFlows(nabove, :) < DZERO)
      n = nabove
    end do

  end function has_sink_above

  !> @brief Set the saturation status of a cell.
  !! See the status enumeration in CellDefnModule.
  subroutine load_cell_saturation_status(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: ic, ictopnbr, itopface, idiag, ipos

    ic = defn%icell
    defn%isatstat = SATURATION_SATURATED

    ! dry?
    if (this%fmi%ibdgwfsat0(ic) == 0) then
      defn%isatstat = SATURATION_DRY
      return
    end if

    ! partially saturated?
    if (this%fmi%gwfsat(ic) < DONE) then
      defn%isatstat = SATURATION_WATERTABLE
      return
    end if

    ! no top neighbor?
    itopface = defn%npolyverts + 3 ! cell defn's lateral face indices are closed
    if (defn%facenbr(itopface) == 0) then
      defn%isatstat = SATURATION_SATURATED
      return
    end if

    ! dry top neighbor?
    idiag = this%fmi%dis%con%ia(ic)
    ipos = idiag + defn%facenbr(itopface)
    ictopnbr = this%fmi%dis%con%ja(ipos)
    if (this%fmi%ibdgwfsat0(ictopnbr) == 0) then
      defn%isatstat = SATURATION_WATERTABLE
      return
    end if

  end subroutine load_cell_saturation_status

  !> @brief Load 180-degree vertex indicator array and set flags
  !! indicating how cell can be represented. Assumes cell index
  !! and number of vertices are already loaded.
  !<
  subroutine load_cell_flags(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: npolyverts
    integer(I4B) :: m
    integer(I4B) :: ishape
    integer(c_int) :: ispv180(defn%npolyverts + 1)

    npolyverts = defn%npolyverts

    if (size(defn%ispv180) < npolyverts + 3) &
      call ExpandArray(defn%ispv180, npolyverts + 1)

    ! assumes non-self-intersecting polygon
    ishape = prt_mdisv_rs_load_cell_flags(defn%polyvert, npolyverts, ispv180)

    ! List of 180-degree indicators wraps around for convenience
    do m = 1, npolyverts + 1
      defn%ispv180(m) = ispv180(m) /= 0
    end do

    ! Set rect/quad flags. A quad cell's sides are each whole
    ! or divided once at the midpoint.
    defn%can_be_rect = ishape == SHAPE_RECT
    defn%can_be_quad = ishape == SHAPE_QUAD
  end subroutine load_cell_flags

  !> @brief Load face, boundary, and net distributed flows into the cell
  !! definition, capping spurious upward flow through a water table and
  !! setting the weak sink and no-exit-face flags. Assumes cell properties,
  !! neighbors, and saturation status are already loaded.
  !!
  !! With Newton, a boundary package can remove water from a dry cell,
  !! drawing it up through the water table in a cell below. Without a sink
  !! above, upward flow through the water table is solver error, so it is
  !! set to zero unless the top face is an assigned boundary.
  !<
  subroutine load_cell_flows(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    type(CellFlowsArgsType) :: a
    integer(I4B) :: ic, nfaces, nslots

    ! expand faceflow array if needed
    nfaces = defn%npolyverts + 3
    nslots = size(defn%faceflow)
    if (nslots < nfaces) call ExpandArray(defn%faceflow, nfaces - nslots)

    ic = defn%icell
    a%boundaryflows = c_loc(this%fmi%BoundaryFlows)
    a%flowja = c_loc(this%fmi%gwfflowja(this%fmi%dis%con%ia(ic)))
    a%facenbr = c_loc(defn%facenbr)
    a%faceflow = c_loc(defn%faceflow)
    a%source = this%fmi%SourceFlows(ic)
    a%sink = this%fmi%SinkFlows(ic)
    a%storage = this%fmi%StorageFlows(ic)
    a%nodes = size(this%fmi%BoundaryFlows, dim=1)
    a%maxfaces = this%fmi%max_faces
    a%icell = ic
    a%nrow = this%fmi%dis%con%ia(ic + 1) - this%fmi%dis%con%ia(ic)
    a%nverts = defn%npolyverts
    a%nslots = size(defn%faceflow)
    ! fmi's lateral face indices are not closed
    a%itopbnd = 0
    if (this%fmi%is_boundary_face(ic, this%fmi%max_faces)) a%itopbnd = 1
    a%isinkabove = 0
    if (defn%isatstat == SATURATION_WATERTABLE .and. a%itopbnd == 0) then
      if (this%has_sink_above(ic)) a%isinkabove = 1
    end if
    a%isatstat = defn%isatstat
    call prt_mm_rs_load_cell_flows(a)
    defn%distflow = a%distflow
    defn%iweaksink = a%iweaksink
    defn%inoexitface = a%inoexitface
  end subroutine load_cell_flows

  !> @brief Choose and initialize the tracking method for a polygonal cell.
  !! Assumes the cell definition is already loaded.
  subroutine load_cell_method(this, cell, particle, submethod)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellPolyType), pointer, intent(in) :: cell
    type(ParticleType), pointer, intent(in) :: particle
    class(MethodType), pointer, intent(inout) :: submethod
    ! local
    class(CellType), pointer :: base
    type(CellRectType), pointer :: rect
    type(CellRectQuadType), pointer :: quad

    base => cell
    if (this%fmi%ibdgwfsat0(cell%defn%icell) == 0) then
      ! Cell is active but dry, so select and initialize pass-to-bottom
      ! cell method and set cell method pointer
      call this%method_cell_ptb%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_ptb
    else if (particle%frctrn) then
      ! Force the ternary method
      call this%method_cell_tern%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_tern
    else if (cell%defn%can_be_rect) then
      ! Cell is a rectangle, convert it to a rectangular cell type and
      ! initialize Pollock's method
      call cell_poly_to_rect(cell, rect)
      base => rect
      call this%method_cell_plck%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_plck
    else if (cell%defn%can_be_quad) then
      ! Cell is quad-refined, convert to a quad rect cell type and
      ! initialize the corresponding method
      call cell_poly_to_quad(cell, quad)
      base => quad
      call this%method_cell_quad%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_quad
    else
      ! Default to the ternary method
      call this%method_cell_tern%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_tern
    end if
  end subroutine load_cell_method

end module MethodModelModule
