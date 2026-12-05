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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_add_in_order_at_their_solution_position() {
        let mut amat = [0.0; 3];
        add_values(&[2, 1, 2], &[1.0, 2.0, 4.0], &[3, 1], &mut amat);
        assert_eq!(amat, [5.0, 0.0, 2.0]);
    }
}
