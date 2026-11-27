module MethodModelModule
  use iso_c_binding, only: c_int, c_double, c_ptr, c_loc
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DONE
  use MethodModule, only: MethodType, LEVEL_MODEL
  use ParticleModule, only: ParticleType
  use CellDefnModule, only: CellDefnType, SATURATION_DRY, &
                            SATURATION_WATERTABLE, &
                            SATURATION_SATURATED
  use ParticleEventModule, only: ParticleEventType
  use MathUtilModule, only: is_close
  use ErrorUtilModule, only: pstop
  use ArrayHandlersModule, only: ExpandArray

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
    integer(c_int) :: itopbnd, isatstat, iweaksink, inoexitface
  end type CellFlowsArgsType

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
  end interface

  type, abstract, extends(MethodType) :: MethodModelType
  contains
    procedure, public :: assess
    procedure, public :: get_level
    ! cell load utilities
    procedure :: load_cell_flows
    procedure :: load_cell_saturation_status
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

  !> @brief Load face, boundary, and net distributed flows into the cell
  !! definition, capping upward flow at a water table and setting the weak
  !! sink and no-exit-face flags. Assumes cell properties, neighbors, and
  !! saturation status are already loaded.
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
    a%isatstat = defn%isatstat
    call prt_mm_rs_load_cell_flows(a)
    defn%distflow = a%distflow
    defn%iweaksink = a%iweaksink
    defn%inoexitface = a%inoexitface
  end subroutine load_cell_flows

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

end module MethodModelModule
