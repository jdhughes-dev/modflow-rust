//! C entry points for GwtSrcModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values (see BoundaryArgs).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::cf;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// Diagonal and right-hand side terms of each source.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_src_cf(
    args: *const BoundaryArgs,
    smassrate: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, _) = sizes(a);
        cf(
            &boundaries(a),
            values(smassrate, nb),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}
