//! The interface system of a model connection
//! (SpatialModelConnection.f90): its interface model fills the
//! coefficients of the cells near the models' boundary, and the rows of
//! the model that owns the connection go to the solution.

pub mod ffi;

/// Add the owned rows of an interface system to the solution
/// (spatialcon_fc): for each interface row with a solution row in `rows`
/// (1-based, 0 for a row of another model), its rhs and its matrix values
/// at their solution positions `ipos_to_sln` (1-based), in that order.
/// `ia` holds the 1-based row pointers of the interface matrix.
pub fn add_to_solution(
    rows: &[i32],
    ia: &[i32],
    ipos_to_sln: &[i32],
    rhs: &[f64],
    amat: &[f64],
    rhs_sln: &mut [f64],
    amat_sln: &mut [f64],
) {
    for (n, &row) in rows.iter().enumerate() {
        if row == 0 {
            continue;
        }
        rhs_sln[row as usize - 1] += rhs[n];
        for ipos in (ia[n] - 1) as usize..(ia[n + 1] - 1) as usize {
            amat_sln[ipos_to_sln[ipos] as usize - 1] += amat[ipos];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adds_only_owned_rows() {
        // 2 interface rows, the second of another model
        let rows = [2, 0];
        let ia = [1, 3, 5];
        let ipos_to_sln = [4, 5, -1, -1];
        let rhs = [1.5, 9.0];
        let amat = [-2.0, 2.0, 7.0, 7.0];
        let mut rhs_sln = [0.0, 1.0, 0.0];
        let mut amat_sln = [0.0, 0.0, 0.0, 1.0, 0.5, 0.0];
        add_to_solution(
            &rows,
            &ia,
            &ipos_to_sln,
            &rhs,
            &amat,
            &mut rhs_sln,
            &mut amat_sln,
        );
        assert_eq!(rhs_sln, [0.0, 2.5, 0.0]);
        assert_eq!(amat_sln, [0.0, 0.0, 0.0, -1.0, 2.5, 0.0]);
    }
}
