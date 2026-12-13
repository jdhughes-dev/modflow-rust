//! C entry points for RivModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_char;

use super::{cf, check};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::model_utilities::boundary_package_ext::ffi::{input_values, package_view, text};
use crate::utilities::memory::memory_manager::ffi::with_store;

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

/// Check the reaches of the RIV package at memory path `pkg`, with its
/// input at memory path `input`, in the grid at memory path `dis` with the
/// cell types at memory path `ict` (riv_ck): write the problems of each
/// reach to `flags` (the `CK_` flags of gwf_riv).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn riv_rs_ck(
    dis: *const c_char,
    ict: *const c_char,
    pkg: *const c_char,
    input: *const c_char,
    flags: *mut i32,
) {
    let (dis, ict, pkg, input) = unsafe { (text(dis), text(ict), text(pkg), text(input)) };
    with_store(|store| unsafe {
        let v = package_view(store, &dis, &ict, &pkg, &input);
        let nb = v.b.nbound();
        check(
            &v.b,
            input_values(store, &input, "COND", nb),
            input_values(store, &input, "STAGE", nb),
            input_values(store, &input, "RBOT", nb),
            v.bot,
            v.icelltype,
            values_mut(flags, nb),
        );
    })
}
