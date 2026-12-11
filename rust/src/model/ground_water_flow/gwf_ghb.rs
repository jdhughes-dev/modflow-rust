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

/// The head of a boundary is below the bottom of a convertible cell.
pub const CK_HEAD: i32 = 1;
/// The conductance multiplier of a boundary is negative.
pub const CK_MULT: i32 = 2;
/// The conductance of a boundary is negative.
pub const CK_COND: i32 = 4;

/// The problems of each boundary (ghb_ck), as a sum of the `CK_` flags;
/// `auxmult` holds the conductance multiplier of each boundary, or is empty.
pub fn check(
    nodelist: &[i32],
    bhead: &[f64],
    cond: &[f64],
    auxmult: &[f64],
    bot: &[f64],
    icelltype: &[i32],
    flags: &mut [i32],
) {
    for i in 0..nodelist.len() {
        flags[i] = 0;
        let node = nodelist[i];
        if node == 0 {
            continue;
        }
        let n = node as usize - 1;
        if bhead[i] < bot[n] && icelltype[n] != 0 {
            flags[i] += CK_HEAD;
        }
        if !auxmult.is_empty() && auxmult[i] < DZERO {
            flags[i] += CK_MULT;
        }
        if cond[i] < DZERO {
            flags[i] += CK_COND;
        }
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

    #[test]
    fn check_flags_each_problem() {
        let mut flags = [9; 3];
        check(
            &[1, 2, 0],
            &[0.5, 0.5, 0.5],
            &[1.0, -1.0, -1.0],
            &[-2.0, 1.0, 1.0],
            &[1.0, 0.0],
            &[1, 1],
            &mut flags,
        );
        assert_eq!(flags, [CK_HEAD + CK_MULT, CK_COND, 0]);
    }
}
