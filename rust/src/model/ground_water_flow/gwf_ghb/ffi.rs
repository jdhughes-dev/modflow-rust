//! C entry points for GhbModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::cf;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// Diagonal and right-hand side terms of each boundary.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_ghb_cf(
    args: *const BoundaryArgs,
    cond: *const f64,
    bhead: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, _) = sizes(a);
        cf(
            &boundaries(a),
            values(cond, nb),
            values(bhead, nb),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}
