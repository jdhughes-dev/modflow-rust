//! River package (gwf-riv.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;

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

/// The riverbed bottom of a reach is below the bottom of a convertible cell.
pub const CK_RBOT: i32 = 1;
/// The stage of a reach is below its riverbed bottom.
pub const CK_STAGE_RBOT: i32 = 2;
/// The stage of a reach is below the bottom of a convertible cell.
pub const CK_STAGE: i32 = 4;
/// The conductance multiplier of a reach is negative.
pub const CK_MULT: i32 = 8;
/// The conductance of a reach is negative.
pub const CK_COND: i32 = 16;

/// The problems of each river reach (riv_ck), as a sum of the `CK_` flags.
pub fn check(
    b: &Boundaries,
    cond: &[f64],
    stage: &[f64],
    rbot: &[f64],
    bot: &[f64],
    icelltype: &[i32],
    flags: &mut [i32],
) {
    for i in 0..b.nbound() {
        flags[i] = 0;
        let Some(n) = b.node(i) else { continue };
        let convertible = icelltype[n] != 0;
        if rbot[i] < bot[n] && convertible {
            flags[i] += CK_RBOT;
        }
        if stage[i] < rbot[i] {
            flags[i] += CK_STAGE_RBOT;
        }
        if stage[i] < bot[n] && convertible {
            flags[i] += CK_STAGE;
        }
        if b.iauxmultcol > 0 && b.aux(b.iauxmultcol, i) < DZERO {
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
    fn check_flags_each_problem() {
        let b = Boundaries {
            nodelist: &[1, 1],
            ibound: &[],
            xnew: &[],
            naux: 1,
            iauxmultcol: 1,
            auxvar: &[-1.0, 1.0],
            viscratio: &[],
        };
        let mut flags = [9; 2];
        check(
            &b,
            &[1.0, -1.0],
            &[-0.5, 3.0],
            &[0.0, 2.0],
            &[1.0],
            &[1],
            &mut flags,
        );
        assert_eq!(flags[0], CK_RBOT + CK_STAGE_RBOT + CK_STAGE + CK_MULT);
        assert_eq!(flags[1], CK_COND);
    }
}
