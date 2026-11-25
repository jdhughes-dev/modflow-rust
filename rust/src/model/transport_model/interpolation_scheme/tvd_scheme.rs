//! Total variation diminishing weighting (TVDScheme.f90).

use super::Coefficients;
use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::constants::{DHALF, DONE, DPREC, DTWO, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Upstream face value with a limited correction from the cell upstream of
/// the upstream cell.
pub fn compute(
    grid: &Grid,
    ibound: &[i32],
    flowja: &[f64],
    phi: &[f64],
    n: usize,
    m: usize,
    ipos: usize,
) -> Coefficients {
    let mut c = Coefficients::zero();
    let isympos = grid.jas[ipos] as usize - 1;
    let (iup, idn) = if flowja[ipos] > DZERO {
        c.c_m = DONE;
        (m, n)
    } else {
        c.c_n = DONE;
        (n, m)
    };
    let elupdn = grid.cl1[isympos] + grid.cl2[isympos];
    // the cell with the largest flow into the upstream cell
    let mut i2up = None;
    let mut elup2up = DZERO;
    let mut qmax = DZERO;
    let ia0 = grid.ia[iup] as usize;
    let ia1 = grid.ia[iup + 1] as usize - 1;
    for jpos in ia0..ia1 {
        let j = grid.ja[jpos] as usize - 1;
        if ibound[j] == 0 {
            continue;
        }
        let qupj = flowja[jpos];
        let jsym = grid.jas[jpos] as usize - 1;
        if qupj > qmax {
            qmax = qupj;
            i2up = Some(j);
            elup2up = grid.cl1[jsym] + grid.cl2[jsym];
        }
    }
    if let Some(i2up) = i2up {
        let mut smooth = DZERO;
        let cdiff = (phi[idn] - phi[iup]).abs();
        let ok = cdiff > DPREC;
        if ok {
            let grad2up = guarded_div(phi[iup] - phi[i2up], elup2up, ok);
            smooth = guarded_div(grad2up * elupdn, phi[idn] - phi[iup], ok);
        }
        if smooth > DZERO {
            let alimiter = DTWO * smooth / (DONE + smooth);
            c.rhs = -DHALF * alimiter * (phi[idn] - phi[iup]);
        }
    }
    c
}
