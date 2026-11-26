//! C entry points for SwfFlwModule.
//!
//! # Safety
//! `args` describes the boundaries (see BoundaryArgs); in FlwArgs `q`, and
//! `hcof` and `rhs`, hold a value for each boundary.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::cf;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

#[repr(C)]
pub struct FlwArgs {
    q: *const f64,
}

/// See `cf`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_flw_rs_cf(
    args: *const BoundaryArgs,
    fargs: *const FlwArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, _) = sizes(a);
        cf(
            &boundaries(a),
            values((*fargs).q, nb),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}
