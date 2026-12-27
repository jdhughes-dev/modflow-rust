//! River package (gwf-riv.f90).

pub mod ffi;

use crate::model::ground_water_flow::gwf_ghb::cond_errors;
use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;
use crate::utilities::fortran_format::f;

/// Diagonal and right-hand side terms of each river reach (riv_cf): a
/// head-dependent flow above the riverbed bottom, a fixed leakage below it.
pub fn cf(
    b: &Boundaries,
    cond: &[f64],
    stage: &[f64],
    rbot: &[f64],
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        if b.ibound[n] <= 0 {
            hcof[i] = DZERO;
            rhs[i] = DZERO;
            continue;
        }
        let hriv = stage[i];
        let criv = b.cond_mult(cond[i], i);
        if b.xnew[n] <= rbot[i] {
            rhs[i] = -criv * (hriv - rbot[i]);
            hcof[i] = DZERO;
        } else {
            rhs[i] = -criv * hriv;
            hcof[i] = -criv;
        }
    }
}

/// The problems of each river reach (riv_ck): its bottom or stage below
/// the bottom of a convertible cell, its stage below its bottom, or a
/// negative conductance multiplier or conductance; `bot` and `icelltype`
/// are those of each cell.
pub fn check(
    b: &Boundaries,
    stage: &[f64],
    rbot: &[f64],
    cond: &[f64],
    bot: &[f64],
    icelltype: &[i32],
) -> Vec<String> {
    let mut errors = Vec::new();
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        let k = i + 1;
        let bt = bot[n];
        if rbot[i] < bt && icelltype[n] != 0 {
            errors.push(format!(
                "RIV BOUNDARY ({k}) RIVER BOTTOM ({}) IS LESS THAN CELL BOTTOM ({})",
                f(10, 4, rbot[i]),
                f(10, 4, bt)
            ));
        }
        if stage[i] < rbot[i] {
            errors.push(format!(
                "RIV BOUNDARY ({k}) RIVER STAGE ({}) IS LESS THAN RIVER BOTTOM ({})",
                f(10, 4, stage[i]),
                f(10, 4, rbot[i])
            ));
        }
        if stage[i] < bt && icelltype[n] != 0 {
            errors.push(format!(
                "RIV BOUNDARY ({k}) RIVER STAGE ({}) IS LESS THAN CELL BOTTOM ({})",
                f(10, 4, stage[i]),
                f(10, 4, bt)
            ));
        }
        errors.extend(cond_errors(b, "RIV", cond, i));
    }
    errors
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leakage_is_fixed_below_the_riverbed() {
        let b = Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 1],
            xnew: &[4.0, 1.0],
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let mut hcof = [0.0; 2];
        let mut rhs = [0.0; 2];
        cf(
            &b,
            &[2.0, 2.0],
            &[5.0, 5.0],
            &[3.0, 3.0],
            &mut hcof,
            &mut rhs,
        );
        assert_eq!(hcof, [-2.0, 0.0]);
        assert_eq!(rhs, [-10.0, -4.0]);
    }

    #[test]
    fn check_reports_each_problem() {
        let b = Boundaries {
            nodelist: &[1],
            ibound: &[],
            xnew: &[],
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let errors = check(&b, &[0.5], &[0.75], &[1.0], &[1.0], &[1]);
        assert_eq!(
            errors,
            [
                "RIV BOUNDARY (1) RIVER BOTTOM (    0.7500) IS LESS THAN CELL BOTTOM (    1.0000)",
                "RIV BOUNDARY (1) RIVER STAGE (    0.5000) IS LESS THAN RIVER BOTTOM (    0.7500)",
                "RIV BOUNDARY (1) RIVER STAGE (    0.5000) IS LESS THAN CELL BOTTOM (    1.0000)",
            ]
        );
    }
}
