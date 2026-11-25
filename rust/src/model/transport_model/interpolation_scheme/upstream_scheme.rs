//! Upstream weighting (UpstreamScheme.f90).

use super::Coefficients;
use crate::utilities::constants::{DONE, DZERO};

/// Face value from the upstream cell of the flow at ipos.
pub fn compute(flowja: &[f64], ipos: usize) -> Coefficients {
    let mut c = Coefficients::zero();
    if flowja[ipos] < DZERO {
        c.c_n = DONE;
    } else {
        c.c_m = DONE;
    }
    c
}
