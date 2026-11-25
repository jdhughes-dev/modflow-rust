//! Mass sources (gwt-src.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;

/// Right-hand side of each source from its mass rate; zero in an inactive
/// cell (src_cf).
pub fn cf(b: &Boundaries, smassrate: &[f64], hcof: &mut [f64], rhs: &mut [f64]) {
    for i in 0..b.nbound() {
        let node = b.nodelist[i] as usize - 1;
        hcof[i] = DZERO;
        if b.ibound[node] <= 0 {
            rhs[i] = DZERO;
            continue;
        }
        let q = b.mult(smassrate[i], i);
        rhs[i] = -q;
    }
}
