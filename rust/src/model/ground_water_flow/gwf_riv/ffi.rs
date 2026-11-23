//! C entry points for RivModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::cf;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// Diagonal and right-hand side terms of each river reach.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_riv_cf(
    args: *const BoundaryArgs,
    cond: *const f64,
    stage: *const f64,
    rbot: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, _) = sizes(a);
        cf(
            &boundaries(a),
            values(cond, nb),
            values(stage, nb),
            values(rbot, nb),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}
