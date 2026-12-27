//! Drain package (gwf-drn.f90).

pub mod ffi;

use crate::model::ground_water_flow::gwf_ghb::cond_errors;
use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::{DONE, DTWO, DZERO};
use crate::utilities::fortran_format::f;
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
    let drndepth = if d.iauxddrncol > 0 {
        b.aux(d.iauxddrncol, i)
    } else {
        DZERO
    };
    let (drntop, drnbot) = scaling_interval(d.elev[i], drndepth);
    (drndepth, drntop, drnbot)
}

/// The top and bottom of the scaling interval of a drain at elevation
/// `drnelev` with drainage depth `drndepth`.
fn scaling_interval(drnelev: f64, drndepth: f64) -> (f64, f64) {
    if drndepth != DZERO {
        let elev = drnelev + drndepth;
        (elev.max(drnelev), elev.min(drnelev))
    } else {
        (drnelev, drnelev)
    }
}

/// The problems of each drain (drn_ck): its bottom below the bottom of a
/// convertible cell, or a negative conductance multiplier or conductance;
/// `bot` and `icelltype` are those of each cell.
pub fn check(b: &Boundaries, d: &Drains, bot: &[f64], icelltype: &[i32]) -> Vec<String> {
    let mut errors = Vec::new();
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        let k = i + 1;
        let (drndepth, _, drnbot) = elevations(b, d, i);
        if drnbot < bot[n] && icelltype[n] != 0 {
            let (a, x) = (f(10, 3, drnbot), f(10, 3, bot[n]));
            errors.push(if drndepth != DZERO {
                format!(
                    "SCALED-CONDUCTANCE DRN BOUNDARY ({k}) BOTTOM ELEVATION ({a}) IS LESS THAN CELL BOTTOM ({x})"
                )
            } else {
                format!("DRN BOUNDARY ({k}) ELEVATION ({a}) IS LESS THAN CELL BOTTOM ({x})")
            });
        }
        errors.extend(cond_errors(b, "DRN", d.cond, i));
    }
    errors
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

/// Add the discharge of each drain whose conductance applies at the head
/// of its cell, from its assembled terms, to the flows available for the
/// mover `qformvr` (drn_fc).
pub fn accumulate_qformvr(
    b: &Boundaries,
    d: &Drains,
    hcof: &[f64],
    rhs: &[f64],
    qformvr: &mut [f64],
) {
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else {
            continue;
        };
        let (fact, _) = factor(b, d, i, n);
        if fact > DZERO {
            qformvr[i] += rhs[i] - hcof[i] * b.xnew[n];
        }
    }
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
}
