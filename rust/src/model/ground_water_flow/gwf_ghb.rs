//! General-head boundary package (gwf-ghb.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;

/// Diagonal and right-hand side terms of each boundary (ghb_cf); a
/// boundary without a cell is left as it is.
pub fn cf(b: &Boundaries, cond: &[f64], bhead: &[f64], hcof: &mut [f64], rhs: &mut [f64]) {
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        if b.ibound[n] <= 0 {
            hcof[i] = DZERO;
            rhs[i] = DZERO;
            continue;
        }
        hcof[i] = -b.cond_mult(cond[i], i);
        rhs[i] = -b.cond_mult(cond[i], i) * bhead[i];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inactive_cells_get_no_terms() {
        let b = Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 0],
            xnew: &[0.0, 0.0],
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let mut hcof = [9.0; 2];
        let mut rhs = [9.0; 2];
        cf(&b, &[2.0, 2.0], &[5.0, 5.0], &mut hcof, &mut rhs);
        assert_eq!(hcof, [-2.0, 0.0]);
        assert_eq!(rhs, [-10.0, 0.0]);
    }
}
