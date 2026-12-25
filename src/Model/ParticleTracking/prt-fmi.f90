!> @brief Particle tracking flow model interface.
!!
!! The flows of the cells, their boundary faces, and the cells that go dry
!! or rewet are computed in Rust
!! (rust/src/model/particle_tracking/prt_fmi.rs).
!<
module PrtFmiModule

  use iso_c_binding, only: c_int, c_double, c_char
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use ConstantsModule, only: DZERO, LENAUXNAME, LENPACKAGENAME, LENVARNAME
  use SimModule, only: store_error, count_errors, ustop
  use SimVariablesModule, only: errmsg, iFailedStepRetry
  use FlowModelInterfaceModule, only: FlowModelInterfaceType
  use BaseDisModule, only: DisBaseType
  use BudgetObjectModule, only: BudgetObjectType
  use MemoryManagerModule, only: mem_allocate, mem_deallocate

  implicit none
  private
  public :: PrtFmiType
  public :: fmi_cr
  public :: IFLOWFACE_TOP, IFLOWFACE_BOTTOM

  character(len=LENPACKAGENAME) :: text = '    PRTFMI'

  !> @brief IFLOWFACE numbers for top and bottom faces
  enum, bind(c)
    enumerator :: IFLOWFACE_TOP = -1
    enumerator :: IFLOWFACE_BOTTOM = -2
  end enum

  type, extends(FlowModelInterfaceType) :: PrtFmiType
    private
    integer(I4B), pointer, public :: max_faces => null() !< max number of 3d cell faces
    real(DP), dimension(:), pointer, contiguous, public :: &
      SourceFlows => null() !< cell source flows array
    real(DP), dimension(:), pointer, contiguous, public :: &
      SinkFlows => null() !< cell sink flows array
    real(DP), dimension(:), pointer, contiguous, public :: &
      StorageFlows => null() !< cell storage flows array
    real(DP), dimension(:, :), pointer, contiguous, public :: &
      BoundaryFlows => null() !< cell boundary flows array
    integer(I4B), dimension(:), pointer, contiguous, public :: &
      BoundaryFaces => null() !< bitmask of assigned boundary faces

  contains

    procedure :: fmi_ad
    procedure :: fmi_df => prtfmi_df
    procedure :: fmi_da => prtfmi_da
    procedure :: allocate_scalars => prtfmi_allocate_scalars
    procedure :: allocate_arrays => prtfmi_allocate_arrays
    procedure, private :: accumulate_flows
    procedure :: mark_boundary_face
    procedure :: is_boundary_face
    procedure :: is_net_out_boundary_face
    procedure, private :: face_error

  end type PrtFmiType

  integer(I4B), parameter :: CELL_DRY = 1 !< cell went dry
  integer(I4B), parameter :: CELL_REWET = 2 !< cell rewet

  interface
    subroutine prtfmi_rs_start_flows(nodes, maxfaces, iss, ss, isy, sy, &
                                     storage, source, sink, bflows, bfaces) &
      bind(C, name='prtfmi_rs_start_flows')
      import :: c_int, c_double
      integer(c_int), value :: nodes, maxfaces, iss, isy
      real(c_double), dimension(*), intent(in) :: ss, sy
      real(c_double), dimension(*), intent(inout) :: storage, source, sink, &
                                                     bflows
      integer(c_int), dimension(*), intent(inout) :: bfaces
    end subroutine prtfmi_rs_start_flows
    function prtfmi_rs_iflowface_aux(naux, len, auxname) result(iaux) &
      bind(C, name='prtfmi_rs_iflowface_aux')
      import :: c_int, c_char
      integer(c_int), value :: naux, len
      character(kind=c_char), dimension(*), intent(in) :: auxname
      integer(c_int) :: iaux
    end function prtfmi_rs_iflowface_aux
    function prtfmi_rs_accumulate(nodes, ibound, maxfaces, nbound, nodelist, &
                                  flow, naux, auxvar, iauxiflowface, source, &
                                  sink, bflows, bfaces, ival) result(icode) &
      bind(C, name='prtfmi_rs_accumulate')
      import :: c_int, c_double
      integer(c_int), value :: nodes, maxfaces, nbound, naux, iauxiflowface
      integer(c_int), dimension(*), intent(in) :: ibound, nodelist
      real(c_double), dimension(*), intent(in) :: flow, auxvar
      real(c_double), dimension(*), intent(inout) :: source, sink, bflows
      integer(c_int), dimension(*), intent(inout) :: bfaces
      integer(c_int), intent(out) :: ival
      integer(c_int) :: icode
    end function prtfmi_rs_accumulate
    function prtfmi_rs_mark_face(nodes, bfaces, ic, icellface, ival) &
      result(icode) bind(C, name='prtfmi_rs_mark_face')
      import :: c_int
      integer(c_int), value :: nodes, ic, icellface
      integer(c_int), dimension(*), intent(inout) :: bfaces
      integer(c_int), intent(out) :: ival
      integer(c_int) :: icode
    end function prtfmi_rs_mark_face
    function prtfmi_rs_is_boundary_face(nodes, bfaces, ic, icellface, ival) &
      result(icode) bind(C, name='prtfmi_rs_is_boundary_face')
      import :: c_int
      integer(c_int), value :: nodes, ic, icellface
      integer(c_int), dimension(*), intent(in) :: bfaces
      integer(c_int), intent(out) :: ival
      integer(c_int) :: icode
    end function prtfmi_rs_is_boundary_face
    subroutine prtfmi_rs_dry_rewet(nodes, gwfsat, gwfhead, ibdgwfsat0, &
                                   ibound, events) &
      bind(C, name='prtfmi_rs_dry_rewet')
      import :: c_int, c_double
      integer(c_int), value :: nodes
      real(c_double), dimension(*), intent(in) :: gwfsat, gwfhead
      integer(c_int), dimension(*), intent(inout) :: ibdgwfsat0, ibound
      integer(c_int), dimension(*), intent(out) :: events
    end subroutine prtfmi_rs_dry_rewet
  end interface

contains

  !> @brief Create a new PrtFmi object
  subroutine fmi_cr(fmiobj, name_model, input_mempath, inunit, iout)
    ! dummy
    type(PrtFmiType), pointer :: fmiobj
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: input_mempath
    integer(I4B), intent(inout) :: inunit
    integer(I4B), intent(in) :: iout

    ! Create the object
    allocate (fmiobj)

    ! create name and memory path
    call fmiobj%set_names(1, name_model, 'FMI', 'FMI', input_mempath)
    fmiobj%text = text

    ! Allocate scalars
    call fmiobj%allocate_scalars()

    ! Set variables
    fmiobj%inunit = inunit
    fmiobj%iout = iout

    ! Assign dependent variable label
    fmiobj%depvartype = 'TRACKS          '

  end subroutine fmi_cr

  !> @brief Time step advance
  subroutine fmi_ad(this)
    ! dummy
    class(PrtFmiType) :: this
    ! local
    integer(I4B) :: n
    integer(I4B), dimension(:), allocatable :: events
    character(len=15) :: nodestr
    character(len=*), parameter :: fmtdry = &
     &"(/1X,'WARNING: DRY CELL ENCOUNTERED AT ',a,';  RESET AS INACTIVE')"
    character(len=*), parameter :: fmtrewet = &
     &"(/1X,'DRY CELL REACTIVATED AT ', a)"

    ! Read flows and heads for this time step, unless this is a retry of
    ! a failed time step. A retry is for the same time step and stress
    ! period, so the records read on the first attempt still apply.
    if (iFailedStepRetry == 0) then
      ! Set flag to indicated that flows are being updated.  For the case where
      ! flows may be reused (only when flows are read from a file) then set
      ! the flag to zero to indicated that flows were not updated
      this%iflowsupdated = 1

      ! If reading flows from a budget file, read the next set of records
      if (this%iubud /= 0) call this%advance_bfr()

      ! If reading heads from a head file, read the next set of records
      if (this%iuhds /= 0) call this%advance_hfr()

      ! If mover flows are being read from file, read the next set of records
      if (this%iumvr /= 0) &
        call this%mvrbudobj%bfr_advance(this%dis, this%iout)
    end if

    ! Accumulate flows
    call this%accumulate_flows()

    ! Mark cells of zero saturation, make dry cells inactive, and make
    ! rewet cells active
    allocate (events(this%dis%nodes))
    call prtfmi_rs_dry_rewet(this%dis%nodes, this%gwfsat, this%gwfhead, &
                             this%ibdgwfsat0, this%ibound, events)
    do n = 1, this%dis%nodes
      if (events(n) == CELL_DRY) then
        call this%dis%noder_to_string(n, nodestr)
        write (this%iout, fmtdry) trim(nodestr)
      else if (events(n) == CELL_REWET) then
        call this%dis%noder_to_string(n, nodestr)
        write (this%iout, fmtrewet) trim(nodestr)
      end if
    end do
    deallocate (events)

  end subroutine fmi_ad

  !> @brief Define the flow model interface
  subroutine prtfmi_df(this, dis, idryinactive)
    class(PrtFmiType) :: this
    class(DisBaseType), pointer, intent(in) :: dis
    integer(I4B), intent(in) :: idryinactive

    call this%FlowModelInterfaceType%fmi_df(dis, idryinactive)

    this%max_faces = this%dis%get_max_npolyverts() + 2
    if (this%max_faces > 32) then
      write (errmsg, '(a,i0,a)') &
        'DISV grid contains a cell with ', this%max_faces - 2, &
        ' lateral faces. Cells may have at most 30 lateral faces.'
      call store_error(errmsg, terminate=.true.)
    end if

  end subroutine prtfmi_df

  !> @brief Allocate scalars
  subroutine prtfmi_allocate_scalars(this)
    class(PrtFmiType) :: this

    call this%FlowModelInterfaceType%allocate_scalars()

    call mem_allocate(this%max_faces, 'MAX_FACES', this%memoryPath)
    this%max_faces = 0

  end subroutine prtfmi_allocate_scalars

  !> @brief Allocate arrays
  subroutine prtfmi_allocate_arrays(this, nodes)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: nodes

    ! allocate parent arrays
    call this%FlowModelInterfaceType%allocate_arrays(nodes)

    call mem_allocate(this%StorageFlows, nodes, &
                      'STORAGEFLOWS', this%memoryPath)
    call mem_allocate(this%SourceFlows, nodes, &
                      'SOURCEFLOWS', this%memoryPath)
    call mem_allocate(this%SinkFlows, nodes, &
                      'SINKFLOWS', this%memoryPath)
    call mem_allocate(this%BoundaryFlows, nodes, this%max_faces, &
                      'BOUNDARYFLOWS', this%memoryPath)
    call mem_allocate(this%BoundaryFaces, nodes, &
                      'BOUNDARYFACES', this%memoryPath)

  end subroutine prtfmi_allocate_arrays

  !> @brief Deallocate memory
  subroutine prtfmi_da(this)
    class(PrtFmiType) :: this

    call mem_deallocate(this%max_faces)
    call mem_deallocate(this%StorageFlows)
    call mem_deallocate(this%SourceFlows)
    call mem_deallocate(this%SinkFlows)
    call mem_deallocate(this%BoundaryFlows)
    call mem_deallocate(this%BoundaryFaces)

    call this%FlowModelInterfaceType%fmi_da()

  end subroutine prtfmi_da

  !> @brief Accumulate the storage, source, sink, and boundary-face flows
  !<
  subroutine accumulate_flows(this)
    ! dummy
    class(PrtFmiType) :: this
    ! local
    integer(I4B) :: ip, ib, i, nodes, naux, iauxiflowface, icode, ival
    integer(I4B) :: iflowface, nlatfaces
    character(len=15) :: nodestr

    ! check the IFLOWFACE values before any flow is added
    do ip = 1, this%nflowpack
      naux = this%gwfpackages(ip)%naux
      if (naux == 0) cycle
      iauxiflowface = prtfmi_rs_iflowface_aux(naux, LENAUXNAME, &
                                              this%gwfpackages(ip)%auxname)
      if (iauxiflowface == 0) cycle
      do ib = 1, this%gwfpackages(ip)%nbound
        i = this%gwfpackages(ip)%nodelist(ib)
        if (i <= 0) cycle
        if (this%ibound(i) <= 0) cycle
        iflowface = NINT(this%gwfpackages(ip)%auxvar(iauxiflowface, ib))
        nlatfaces = this%dis%get_npolyverts(i)
        if (iflowface < IFLOWFACE_BOTTOM .or. iflowface > nlatfaces) then
          call this%dis%noder_to_string(i, nodestr)
          write (errmsg, '(a,i0,5a,i0,a)') &
            'Invalid IFLOWFACE value ', iflowface, ' for package ', &
            trim(this%gwfpackages(ip)%name), ' in cell ', trim(nodestr), &
            '. Valid values are -2 to ', nlatfaces, '.'
          call store_error(errmsg)
        end if
      end do
    end do
    if (count_errors() > 0) call ustop()

    nodes = size(this%BoundaryFlows, 1)
    call prtfmi_rs_start_flows(nodes, this%max_faces, this%igwfstrgss, &
                               this%gwfstrgss, this%igwfstrgsy, &
                               this%gwfstrgsy, this%StorageFlows, &
                               this%SourceFlows, this%SinkFlows, &
                               this%BoundaryFlows, this%BoundaryFaces)
    do ip = 1, this%nflowpack
      iauxiflowface = 0
      naux = this%gwfpackages(ip)%naux
      if (naux > 0) &
        iauxiflowface = prtfmi_rs_iflowface_aux(naux, LENAUXNAME, &
                                                this%gwfpackages(ip)%auxname)
      icode = prtfmi_rs_accumulate(nodes, this%ibound, this%max_faces, &
                                   this%gwfpackages(ip)%nbound, &
                                   this%gwfpackages(ip)%nodelist, &
                                   this%gwfpackages(ip)%flow, &
                                   size(this%gwfpackages(ip)%auxvar, 1), &
                                   this%gwfpackages(ip)%auxvar, &
                                   iauxiflowface, this%SourceFlows, &
                                   this%SinkFlows, this%BoundaryFlows, &
                                   this%BoundaryFaces, ival)
      if (icode < 0) call this%face_error(icode, ival)
    end do

  end subroutine accumulate_flows

  !> @brief Mark a face as a boundary face
  !<
  subroutine mark_boundary_face(this, ic, icellface)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(in) :: icellface !< cell face number
    ! local
    integer(I4B) :: icode, ival

    icode = prtfmi_rs_mark_face(size(this%BoundaryFaces), this%BoundaryFaces, &
                                ic, icellface, ival)
    if (icode < 0) call this%face_error(icode, ival)
  end subroutine mark_boundary_face

  !> @brief Check if a face is a boundary face
  !<
  function is_boundary_face(this, ic, icellface) result(is_boundary)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(in) :: icellface !< cell face number
    logical(LGP) :: is_boundary
    ! local
    integer(I4B) :: icode, ival

    icode = prtfmi_rs_is_boundary_face(size(this%BoundaryFaces), &
                                       this%BoundaryFaces, ic, icellface, &
                                       ival)
    if (icode < 0) call this%face_error(icode, ival)
    is_boundary = icode == 1
  end function is_boundary_face

  !> @brief Stop for a bad cell (-1), face (-2), or bitmask position (-3)
  !<
  subroutine face_error(this, icode, ival)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: icode !< error code
    integer(I4B), intent(in) :: ival !< the bad value

    select case (icode)
    case (-1)
      print *, 'Invalid cell number: ', ival
      print *, 'Expected a value in range [1, ', this%dis%nodes, ']'
    case (-2)
      print *, 'Invalid face number: ', ival
      print *, 'Expected a value in range [1, ', this%max_faces, ']'
    case default
      print *, 'Invalid bitmask position: ', ival
      print *, 'Expected a value in range [0, 31]'
    end select
    call pstop(1)
  end subroutine face_error

  !> @brief Check if a face is an assigned boundary with net outflow.
  function is_net_out_boundary_face(this, ic, icellface) &
    result(is_net_out_boundary)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(in) :: icellface !< cell face number
    logical(LGP) :: is_net_out_boundary

    is_net_out_boundary = .false.
    if (.not. this%is_boundary_face(ic, icellface)) return
    if (this%BoundaryFlows(ic, icellface) < DZERO) &
      is_net_out_boundary = .true.
  end function is_net_out_boundary_face

end module PrtFmiModule
