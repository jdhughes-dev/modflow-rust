//! General-head boundary package (gwf-ghb.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;
use crate::utilities::fortran_format::{f, g};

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

/// The problems of each boundary (ghb_ck): its head below the bottom of a
/// convertible cell, or a negative conductance multiplier or conductance;
/// `bot` and `icelltype` are those of each cell.
pub fn check(
    b: &Boundaries,
    bhead: &[f64],
    cond: &[f64],
    bot: &[f64],
    icelltype: &[i32],
) -> Vec<String> {
    let mut errors = Vec::new();
    for (i, &h) in bhead.iter().enumerate().take(b.nbound()) {
        let Some(n) = b.node(i) else { continue };
        let k = i + 1;
        if h < bot[n] && icelltype[n] != 0 {
            errors.push(format!(
                "GHB BOUNDARY ({k}) HEAD ({}) IS LESS THAN CELL BOTTOM ({})",
                f(10, 3, h),
                f(10, 3, bot[n])
            ));
        }
        errors.extend(cond_errors(b, "GHB", cond, i));
    }
    errors
}

/// The errors of a negative conductance multiplier or conductance of
/// boundary `i` of a package of type `ftype` (ghb_ck, riv_ck, drn_ck).
pub fn cond_errors(b: &Boundaries, ftype: &str, cond: &[f64], i: usize) -> Vec<String> {
    let mut errors = Vec::new();
    let k = i + 1;
    if b.iauxmultcol > 0 && b.aux(b.iauxmultcol, i) < DZERO {
        errors.push(format!(
            "{ftype} BOUNDARY ({k}) CONDUCTANCE MULTIPLIER ({}) IS LESS THAN ZERO",
            g(10, 3, None, b.aux(b.iauxmultcol, i))
        ));
    }
    if cond[i] < DZERO {
        errors.push(format!(
            "{ftype} BOUNDARY ({k}) CONDUCTANCE ({}) IS LESS THAN ZERO",
            g(10, 3, None, cond[i])
        ));
    }
    errors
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
    fn check_reports_each_problem() {
        let b = Boundaries {
            nodelist: &[1, 2, 0],
            ibound: &[],
            xnew: &[],
            naux: 1,
            iauxmultcol: 1,
            auxvar: &[-2.0, 1.0, 1.0],
            viscratio: &[],
        };
        let errors = check(
            &b,
            &[0.5, 0.5, 0.5],
            &[1.0, -1.0, -1.0],
            &[1.0, 0.0],
            &[1, 1],
        );
        assert_eq!(
            errors,
            [
                "GHB BOUNDARY (1) HEAD (     0.500) IS LESS THAN CELL BOTTOM (     1.000)",
                "GHB BOUNDARY (1) CONDUCTANCE MULTIPLIER ( -2.00    ) IS LESS THAN ZERO",
                "GHB BOUNDARY (2) CONDUCTANCE ( -1.00    ) IS LESS THAN ZERO",
            ]
        );
    }
}
