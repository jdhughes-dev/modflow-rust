//! Well package (gwf-wel.f90), without a flow-reduction provider.

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::smoothing_functions::{s_q_saturation, s_q_saturation_derivative};

/// Well rates and the options that reduce a withdrawal as a cell dries.
pub struct Wells<'a> {
    pub q: &'a [f64],
    /// whether withdrawals are reduced, and the length or fraction of the
    /// cell thickness to taper over (a length when `iflowredlen` is set)
    pub iflowred: i32,
    pub flowred: f64,
    pub iflowredlen: i32,
    /// auxiliary column (1-based, 0 for none) of the taper per well
    pub iafrauxcol: i32,
    pub icelltype: &'a [i32],
    pub top: &'a [f64],
    pub bot: &'a [f64],
}

/// Factor of the requested rate of well i in cell n and its derivative
/// with respect to head (reduction_factor): it tapers up from the cell
/// bottom, in convertible cells only.
fn reduction_factor(b: &Boundaries, w: &Wells, i: usize, n: usize) -> (f64, f64) {
    let mut taper = if w.iafrauxcol > 0 {
        b.aux(w.iafrauxcol, i)
    } else {
        w.flowred
    };
    if w.iflowredlen == 0 {
        taper *= w.top[n] - w.bot[n];
    }
    if w.icelltype[n] == 0 {
        return (DONE, DZERO);
    }
    let bt = w.bot[n];
    let tp = bt + taper;
    if tp <= bt {
        return (DONE, DZERO);
    }
    let h = b.xnew[n];
    (
        s_q_saturation(tp, bt, h, None, None),
        s_q_saturation_derivative(tp, bt, h, None, None),
    )
}

/// Right-hand side term of each well (wel_cf).
pub fn cf(b: &Boundaries, w: &Wells, hcof: &mut [f64], rhs: &mut [f64]) {
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        hcof[i] = DZERO;
        if b.ibound[n] <= 0 {
            rhs[i] = DZERO;
            continue;
        }
        let mut q = b.mult(w.q[i], i);
        if w.iflowred != 0 && q < DZERO {
            let (f, _) = reduction_factor(b, w, i, n);
            q *= f;
        }
        rhs[i] = -q;
    }
}

/// Newton-Raphson terms of each reduced withdrawal (wel_fn): `rhs` of the
/// model is updated and the diagonal term of each well is returned in
/// `amat` (zero for none). `wrhs` is the right-hand side term of each well.
pub fn fn_(b: &Boundaries, w: &Wells, wrhs: &[f64], rhs: &mut [f64], amat: &mut [f64]) {
    for i in 0..b.nbound() {
        amat[i] = DZERO;
        let Some(n) = b.node(i) else { continue };
        if b.ibound[n] <= 0 || w.iflowred == 0 {
            continue;
        }
        let q = -wrhs[i];
        if q < DZERO {
            let (_, dfdh) = reduction_factor(b, w, i, n);
            let drterm = dfdh * b.mult(w.q[i], i);
            if drterm == DZERO {
                continue;
            }
            amat[i] = drterm;
            rhs[n] += drterm * b.xnew[n];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn boundaries<'a>(xnew: &'a [f64]) -> Boundaries<'a> {
        Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 1],
            xnew,
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        }
    }

    fn wells<'a>(icelltype: &'a [i32]) -> Wells<'a> {
        Wells {
            q: &[-4.0, 3.0],
            iflowred: 1,
            flowred: 0.5,
            iflowredlen: 0,
            iafrauxcol: 0,
            icelltype,
            top: &[10.0, 10.0],
            bot: &[0.0, 0.0],
        }
    }

    #[test]
    fn withdrawals_are_reduced_near_the_cell_bottom() {
        let xnew = [2.5, 2.5];
        let b = boundaries(&xnew);
        let w = wells(&[1, 1]);
        let mut hcof = [9.0; 2];
        let mut rhs = [0.0; 2];
        cf(&b, &w, &mut hcof, &mut rhs);
        let f = s_q_saturation(5.0, 0.0, 2.5, None, None);
        assert_eq!(hcof, [0.0, 0.0]);
        assert_eq!(rhs, [4.0 * f, -3.0]);
        let mut mrhs = [0.0; 2];
        let mut amat = [0.0; 2];
        fn_(&b, &w, &rhs, &mut mrhs, &mut amat);
        let dfdh = s_q_saturation_derivative(5.0, 0.0, 2.5, None, None);
        assert_eq!(amat, [-4.0 * dfdh, 0.0]);
        assert_eq!(mrhs, [-4.0 * dfdh * 2.5, 0.0]);
    }

    #[test]
    fn confined_cells_are_not_reduced() {
        let xnew = [2.5, 2.5];
        let b = boundaries(&xnew);
        let w = wells(&[0, 0]);
        let mut hcof = [0.0; 2];
        let mut rhs = [0.0; 2];
        cf(&b, &w, &mut hcof, &mut rhs);
        assert_eq!(rhs, [4.0, -3.0]);
    }
}
