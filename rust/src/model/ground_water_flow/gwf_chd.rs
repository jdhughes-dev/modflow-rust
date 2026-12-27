//! Constant-head package (gwf-chd.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;
use crate::utilities::fortran_format::g0;

/// Set the head of each constant-head cell, new and old (chd_ad).
pub fn ad(b: &Boundaries, head: &[f64], xnew: &mut [f64], xold: &mut [f64]) {
    for i in 0..b.nbound() {
        let n = b.nodelist[i] as usize - 1;
        xnew[n] = b.mult(head[i], i);
        xold[n] = xnew[n];
    }
}

/// The constant heads below the bottom of a convertible cell (chd_ck);
/// `bot` and `icelltype` are those of each cell, and `cell` names a cell
/// (0-based) as the listing file does.
pub fn check(
    b: &Boundaries,
    head: &[f64],
    bot: &[f64],
    icelltype: &[i32],
    cell: &dyn Fn(usize) -> String,
) -> Vec<String> {
    let mut errors = Vec::new();
    for (i, &value) in head.iter().enumerate().take(b.nbound()) {
        let Some(n) = b.node(i) else { continue };
        let h = b.mult(value, i);
        if h < bot[n] && icelltype[n] != 0 {
            errors.push(format!(
                "CHD BOUNDARY {} HEAD ({}) IS LESS THAN CELL BOTTOM ({}) FOR CELL {}",
                i + 1,
                g0(h),
                g0(bot[n]),
                cell(n)
            ));
        }
    }
    errors
}

/// Flows of each constant-head cell (calc_chd_rate).
pub struct ChdRates<'a> {
    /// right-hand side and diagonal terms (the total flow, and zero)
    pub rhs: &'a mut [f64],
    pub hcof: &'a mut [f64],
    pub simvals: &'a mut [f64],
    /// flow in from and out to active cells
    pub ratein: &'a mut [f64],
    pub rateout: &'a mut [f64],
}

/// Flow into each constant-head cell from the flows of its connections,
/// added to the cell's diagonal position of `flowja` (calc_chd_rate).
/// `ia` and `ja` are 1-based.
pub fn calc_rate(
    nodelist: &[i32],
    ibound: &[i32],
    ia: &[i32],
    ja: &[i32],
    flowja: &mut [f64],
    r: ChdRates,
) {
    for i in 0..nodelist.len() {
        let n = nodelist[i] as usize - 1;
        let idiag = ia[n] as usize - 1;
        let mut rate = DZERO;
        let mut ratein = DZERO;
        let mut rateout = DZERO;
        for ipos in ia[n] as usize..(ia[n + 1] - 1) as usize {
            let q = flowja[ipos];
            rate -= q;
            // only flows with active cells count in and out
            let m = ja[ipos] as usize - 1;
            if ibound[m] > 0 {
                if q < DZERO {
                    ratein -= q;
                } else {
                    rateout += q;
                }
            }
        }
        r.rhs[i] = -rate;
        r.hcof[i] = DZERO;
        r.simvals[i] = rate;
        r.ratein[i] = ratein;
        r.rateout[i] = rateout;
        flowja[idiag] += rate;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rate_balances_the_connection_flows() {
        // cell 1 is constant and connected to cells 2 (active) and 3
        // (another constant head)
        let ia = [1, 4, 6, 8];
        let ja = [1, 2, 3, 2, 1, 3, 1];
        let mut flowja = [0.0, -2.0, 1.0, 0.0, 2.0, 0.0, -1.0];
        let mut rhs = [0.0];
        let mut hcof = [9.0];
        let mut simvals = [0.0];
        let mut ratein = [0.0];
        let mut rateout = [0.0];
        calc_rate(
            &[1],
            &[-1, 1, -1],
            &ia,
            &ja,
            &mut flowja,
            ChdRates {
                rhs: &mut rhs,
                hcof: &mut hcof,
                simvals: &mut simvals,
                ratein: &mut ratein,
                rateout: &mut rateout,
            },
        );
        assert_eq!((simvals[0], rhs[0], hcof[0]), (1.0, -1.0, 0.0));
        assert_eq!((ratein[0], rateout[0]), (2.0, 0.0));
        assert_eq!(flowja[0], 1.0);
    }
}
