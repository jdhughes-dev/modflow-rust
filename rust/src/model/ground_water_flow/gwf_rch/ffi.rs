//! C entry points for RchModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values and `area` `nodes` values, as
//! described by BoundaryArgs. `nodesontop` is null when recharge goes to
//! fixed cells.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::cf;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// Right-hand side term of each recharge boundary.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rch_cf(
    args: *const BoundaryArgs,
    nodesontop: *const i32,
    recharge: *const f64,
    area: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        cf(
            &boundaries(a),
            values(nodesontop, nb),
            values(recharge, nb),
            values(area, n),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}
