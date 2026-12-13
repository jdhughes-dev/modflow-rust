//! Drain package (gwf-drn.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::{DONE, DTWO, DZERO};
use crate::utilities::smoothing_functions::{
    s_q_saturation, s_q_saturation_derivative, s_quadratic_saturation,
};

/// Drain elevations and the options that scale the conductance.
pub struct Drains<'a> {
    pub cond: &'a [f64],
    pub elev: &'a [f64],
    /// auxiliary column (1-based, 0 for none) of the drainage depth
    pub iauxddrncol: i32,
    pub icubic_scaling: i32,
}

/// Drainage depth and the top and bottom of the scaling interval of drain
/// i (get_drain_elevations).
fn elevations(b: &Boundaries, d: &Drains, i: usize) -> (f64, f64, f64) {
    let drnelev = d.elev[i];
    let drndepth = if d.iauxddrncol > 0 {
        b.aux(d.iauxddrncol, i)
    } else {
        DZERO
    };
    if drndepth != DZERO {
        let elev = drnelev + drndepth;
        (drndepth, elev.max(drnelev), elev.min(drnelev))
    } else {
        (drndepth, drnelev, drnelev)
    }
}

/// Fraction of the conductance that applies at the head in cell n, and
/// the drain bottom (get_drain_factor).
fn factor(b: &Boundaries, d: &Drains, i: usize, n: usize) -> (f64, f64) {
    let xnew = b.xnew[n];
    let (drndepth, drntop, drnbot) = elevations(b, d, i);
    let fact = if drndepth != DZERO {
        if d.icubic_scaling != 0 {
            s_q_saturation(drntop, drnbot, xnew, Some(-DONE), Some(DTWO))
        } else {
            s_quadratic_saturation(drntop, drnbot, xnew, Some(DZERO))
        }
    } else if xnew <= drnbot {
        DZERO
    } else {
        DONE
    };
    (fact, drnbot)
}

/// Diagonal and right-hand side terms of each drain (drn_cf).
pub fn cf(b: &Boundaries, d: &Drains, hcof: &mut [f64], rhs: &mut [f64]) {
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        if b.ibound[n] <= 0 {
            hcof[i] = DZERO;
            rhs[i] = DZERO;
            continue;
        }
        let cdrn = b.cond_mult(d.cond[i], i);
        let (fact, drnbot) = factor(b, d, i, n);
        rhs[i] = -fact * cdrn * drnbot;
        hcof[i] = -fact * cdrn;
    }
}

/// Newton-Raphson terms of each drain with a drainage depth (drn_fn):
/// `rhs` of the model is updated and the diagonal term of each drain is
/// returned in `amat` (zero for none).
pub fn fn_(b: &Boundaries, d: &Drains, rhs: &mut [f64], amat: &mut [f64]) {
    for i in 0..b.nbound() {
        amat[i] = DZERO;
        if d.iauxddrncol == 0 {
            continue;
        }
        let Some(n) = b.node(i) else { continue };
        if b.ibound[n] <= 0 {
            continue;
        }
        let cdrn = b.cond_mult(d.cond[i], i);
        let xnew = b.xnew[n];
        let (drndepth, drntop, drnbot) = elevations(b, d, i);
        if drndepth != DZERO {
            let mut drterm =
                s_q_saturation_derivative(drntop, drnbot, xnew, Some(-DONE), Some(DTWO));
            drterm = drterm * cdrn * (drnbot - xnew);
            amat[i] = drterm;
            rhs[n] += drterm * xnew;
        }
    }
}

/// The bottom of a drain with a drainage depth is below the bottom of a
/// convertible cell.
pub const CK_DDRN_BOT: i32 = 1;
/// The elevation of a drain is below the bottom of a convertible cell.
pub const CK_DRN_BOT: i32 = 2;
/// The conductance multiplier of a drain is negative.
pub const CK_MULT: i32 = 4;
/// The conductance of a drain is negative.
pub const CK_COND: i32 = 8;

/// The problems of each drain (drn_ck), as a sum of the `CK_` flags.
pub fn check(b: &Boundaries, d: &Drains, bot: &[f64], icelltype: &[i32], flags: &mut [i32]) {
    for i in 0..b.nbound() {
        flags[i] = 0;
        let Some(n) = b.node(i) else { continue };
        let (drndepth, _, drnbot) = elevations(b, d, i);
        if drnbot < bot[n] && icelltype[n] != 0 {
            flags[i] += if drndepth != DZERO {
                CK_DDRN_BOT
            } else {
                CK_DRN_BOT
            };
        }
        if b.iauxmultcol > 0 && b.aux(b.iauxmultcol, i) < DZERO {
            flags[i] += CK_MULT;
        }
        if d.cond[i] < DZERO {
            flags[i] += CK_COND;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn drains_flow_only_above_their_elevation() {
        let b = Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 1],
            xnew: &[4.0, 1.0],
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let d = Drains {
            cond: &[2.0, 2.0],
            elev: &[3.0, 3.0],
            iauxddrncol: 0,
            icubic_scaling: 0,
        };
        let mut hcof = [0.0; 2];
        let mut rhs = [0.0; 2];
        cf(&b, &d, &mut hcof, &mut rhs);
        assert_eq!(hcof, [-2.0, 0.0]);
        assert_eq!(rhs, [-6.0, 0.0]);
    }

    #[test]
    fn a_drainage_depth_scales_the_conductance() {
        // depth 2 below an elevation of 3: half way at a head of 2
        let b = Boundaries {
            nodelist: &[1],
            ibound: &[1],
            xnew: &[2.0],
            naux: 1,
            iauxmultcol: 0,
            auxvar: &[-2.0],
            viscratio: &[],
        };
        let d = Drains {
            cond: &[2.0],
            elev: &[3.0],
            iauxddrncol: 1,
            icubic_scaling: 1,
        };
        let mut hcof = [0.0];
        let mut rhs = [0.0];
        cf(&b, &d, &mut hcof, &mut rhs);
        let f = s_q_saturation(3.0, 1.0, 2.0, Some(-DONE), Some(DTWO));
        assert_eq!(hcof, [-f * 2.0]);
        assert_eq!(rhs, [-f * 2.0 * 1.0]);
        let mut mrhs = [0.0];
        let mut amat = [0.0];
        fn_(&b, &d, &mut mrhs, &mut amat);
        assert!(amat[0] < 0.0);
        assert_eq!(mrhs[0], amat[0] * 2.0);
    }

    #[test]
    fn check_flags_each_problem() {
        let b = Boundaries {
            nodelist: &[1, 1],
            ibound: &[],
            xnew: &[],
            naux: 1,
            iauxmultcol: 0,
            auxvar: &[-2.0, 0.0],
            viscratio: &[],
        };
        let d = Drains {
            cond: &[1.0, -1.0],
            elev: &[1.5, 0.5],
            iauxddrncol: 1,
            icubic_scaling: 0,
        };
        let mut flags = [9; 2];
        check(&b, &d, &[1.0], &[1], &mut flags);
        assert_eq!(flags, [CK_DDRN_BOT, CK_DRN_BOT + CK_COND]);
    }
}
