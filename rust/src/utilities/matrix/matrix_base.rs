//! Adding terms to the values of a solution matrix (MatrixBase.f90).
//!
//! Both solution matrices keep their values in CSR order, which
//! `add_value_pos` adds to, so Rust adds to the same values directly.

pub mod ffi;

/// Add each value to the matrix values `amat` at the solution position
/// `idxglo` of its model position `pos`, in order. `pos` and `idxglo` are
/// 1-based.
pub fn add_values(pos: &[i32], val: &[f64], idxglo: &[i32], amat: &mut [f64]) {
    for i in 0..pos.len() {
        amat[(idxglo[pos[i] as usize - 1] - 1) as usize] += val[i];
    }
}

/// Add each value to the matrix values `amat` at the 1-based solution
/// position `pos`, in order.
pub fn add_at(pos: &[i32], val: &[f64], amat: &mut [f64]) {
    for i in 0..pos.len() {
        amat[(pos[i] - 1) as usize] += val[i];
    }
}

/// Set, where `set` is 1, or add each value to the matrix values `amat` at
/// the 1-based solution position `pos`, in order.
pub fn apply_ops(pos: &[i32], val: &[f64], set: &[i32], amat: &mut [f64]) {
    for i in 0..pos.len() {
        let k = (pos[i] - 1) as usize;
        if set[i] != 0 {
            amat[k] = val[i];
        } else {
            amat[k] += val[i];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_add_at_solution_positions() {
        let mut amat = [0.0; 2];
        add_at(&[2, 2, 1], &[1.0, 2.0, 4.0], &mut amat);
        assert_eq!(amat, [4.0, 3.0]);
    }

    #[test]
    fn operations_set_or_add_in_order() {
        let mut amat = [1.0, 1.0];
        apply_ops(&[1, 1, 2], &[2.0, 3.0, 4.0], &[1, 0, 0], &mut amat);
        assert_eq!(amat, [5.0, 5.0]);
    }

    #[test]
    fn values_add_in_order_at_their_solution_position() {
        let mut amat = [0.0; 3];
        add_values(&[2, 1, 2], &[1.0, 2.0, 4.0], &[3, 1], &mut amat);
        assert_eq!(amat, [5.0, 0.0, 2.0]);
    }
}
