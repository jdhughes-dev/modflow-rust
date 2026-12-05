module MatrixBaseModule
  use ConstantsModule, only: LENMEMPATH
  use KindModule, only: I4B, DP
  use SparseModule, only: sparsematrix
  use VectorBaseModule
  implicit none
  private

  public :: matrix_rs_add_values
  public :: matrix_rs_apply_ops
  public :: matrix_rs_add_at

  interface
    !> Add n values at model positions pos to the matrix values amat
    subroutine matrix_rs_add_values(n, pos, val, nja, idxglo, namat, amat) &
      bind(C, name='matrix_rs_add_values')
      use, intrinsic :: iso_c_binding, only: c_int, c_double
      integer(c_int), value :: n, nja, namat
      integer(c_int), dimension(*), intent(in) :: pos, idxglo
      real(c_double), dimension(*), intent(in) :: val
      real(c_double), dimension(*), intent(inout) :: amat
    end subroutine matrix_rs_add_values
    !> Set (set = 1) or add n values at solution positions pos in amat
    subroutine matrix_rs_apply_ops(n, pos, val, set, namat, amat) &
      bind(C, name='matrix_rs_apply_ops')
      use, intrinsic :: iso_c_binding, only: c_int, c_double
      integer(c_int), value :: n, namat
      integer(c_int), dimension(*), intent(in) :: pos, set
      real(c_double), dimension(*), intent(in) :: val
      real(c_double), dimension(*), intent(inout) :: amat
    end subroutine matrix_rs_apply_ops
    !> Add n values at solution positions pos in amat
    subroutine matrix_rs_add_at(n, pos, val, namat, amat) &
      bind(C, name='matrix_rs_add_at')
      use, intrinsic :: iso_c_binding, only: c_int, c_double
      integer(c_int), value :: n, namat
      integer(c_int), dimension(*), intent(in) :: pos
      real(c_double), dimension(*), intent(in) :: val
      real(c_double), dimension(*), intent(inout) :: amat
    end subroutine matrix_rs_add_at
  end interface

  type, public, abstract :: MatrixBaseType
    character(len=LENMEMPATH) :: memory_path
  contains
    procedure(init_if), deferred :: init
    procedure(destroy_if), deferred :: destroy
    procedure(create_vec_mm_if), deferred :: create_vec_mm
    procedure(create_vec_if), deferred :: create_vec

    procedure(get_value_pos_if), deferred :: get_value_pos
    procedure(get_diag_value_if), deferred :: get_diag_value

    procedure(set_diag_value_if), deferred :: set_diag_value
    procedure(set_value_pos_if), deferred :: set_value_pos
    procedure(add_value_pos_if), deferred :: add_value_pos
    procedure(add_diag_value_if), deferred :: add_diag_value
    procedure(zero_entries_if), deferred :: zero_entries
    procedure(zero_row_offdiag_if), deferred :: zero_row_offdiag

    procedure(get_first_col_pos_if), deferred :: get_first_col_pos
    procedure(get_last_col_pos_if), deferred :: get_last_col_pos
    procedure(get_column_if), deferred :: get_column
    procedure(get_position_if), deferred :: get_position
    procedure(get_position_diag_if), deferred :: get_position_diag

    procedure(get_aij_if), deferred :: get_aij
    procedure(get_row_offset_if), deferred :: get_row_offset

    procedure(multiply_if), deferred :: multiply
    ! the CSR values, for kernels that add to the matrix from Rust
    procedure :: get_values

  end type MatrixBaseType

  abstract interface
    subroutine init_if(this, sparse, mem_path)
      import MatrixBaseType, sparsematrix
      class(MatrixBaseType) :: this
      type(sparsematrix) :: sparse
      character(len=*) :: mem_path
    end subroutine
    subroutine destroy_if(this)
      import MatrixBaseType
      class(MatrixBaseType) :: this
    end subroutine
    function create_vec_mm_if(this, n, name, mem_path) result(vec)
      import MatrixBaseType, VectorBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: n
      character(len=*) :: name
      character(len=*) :: mem_path
      class(VectorBaseType), pointer :: vec
    end function
    function create_vec_if(this, n) result(vec)
      import MatrixBaseType, VectorBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: n
      class(VectorBaseType), pointer :: vec
    end function

    function get_value_pos_if(this, ipos) result(value)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B) :: ipos
      real(DP) :: value
    end function
    function get_diag_value_if(this, irow) result(diag_value)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      real(DP) :: diag_value
    end function

    subroutine set_diag_value_if(this, irow, diag_value)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      real(DP) :: diag_value
    end subroutine
    subroutine set_value_pos_if(this, ipos, value)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B) :: ipos
      real(DP) :: value
    end subroutine
    subroutine add_value_pos_if(this, ipos, value)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B) :: ipos
      real(DP) :: value
    end subroutine
    subroutine add_diag_value_if(this, irow, value)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      real(DP) :: value
    end subroutine
    subroutine zero_entries_if(this)
      import MatrixBaseType
      class(MatrixBaseType) :: this
    end subroutine
    subroutine zero_row_offdiag_if(this, irow)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
    end subroutine
    function get_first_col_pos_if(this, irow) result(first_col_pos)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      integer(I4B) :: first_col_pos
    end function
    function get_last_col_pos_if(this, irow) result(last_col_pos)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      integer(I4B) :: last_col_pos
    end function
    function get_column_if(this, ipos) result(icol)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: ipos
      integer(I4B) :: icol
    end function
    function get_position_if(this, irow, icol) result(ipos)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      integer(I4B) :: icol
      integer(I4B) :: ipos
    end function
    function get_position_diag_if(this, irow) result(ipos_diag)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: irow
      integer(I4B) :: ipos_diag
    end function
    subroutine get_aij_if(this, ia, ja, amat)
      import MatrixBaseType, I4B, DP
      class(MatrixBaseType) :: this
      integer(I4B), dimension(:), pointer, contiguous :: ia
      integer(I4B), dimension(:), pointer, contiguous :: ja
      real(DP), dimension(:), pointer, contiguous :: amat
    end subroutine
    function get_row_offset_if(this) result(offset)
      import MatrixBaseType, I4B
      class(MatrixBaseType) :: this
      integer(I4B) :: offset
    end function
    subroutine multiply_if(this, vec_x, vec_y)
      import MatrixBaseType, VectorBaseType
      class(MatrixBaseType) :: this
      class(VectorBaseType), pointer :: vec_x
      class(VectorBaseType), pointer :: vec_y
    end subroutine
  end interface

contains

  !> @brief The matrix values in CSR order, which add_value_pos adds to,
  !! from the memory manager: AMAT of a sparse matrix, AMAT_PETSC of a
  !! PETSc matrix
  !<
  function get_values(this) result(amat)
    use MemoryManagerModule, only: mem_setptr, get_isize
    class(MatrixBaseType) :: this
    real(DP), dimension(:), pointer, contiguous :: amat
    ! local
    integer(I4B) :: isize

    call get_isize('AMAT', this%memory_path, isize)
    if (isize >= 0) then
      call mem_setptr(amat, 'AMAT', this%memory_path)
    else
      call mem_setptr(amat, 'AMAT_PETSC', this%memory_path)
    end if
  end function get_values

end module MatrixBaseModule
