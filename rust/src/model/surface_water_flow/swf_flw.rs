//! Inflows (swf-flw.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;

/// Right-hand side of each inflow, zero at a dry or constant stage cell
/// (flw_cf).
pub fn cf(b: &Boundaries, q: &[f64], hcof: &mut [f64], rhs: &mut [f64]) {
    for i in 0..b.nbound() {
        let node = b.nodelist[i] as usize - 1;
        hcof[i] = DZERO;
        if b.ibound[node] <= 0 {
            rhs[i] = DZERO;
            continue;
        }
        rhs[i] = -b.mult(q[i], i);
    }
}
