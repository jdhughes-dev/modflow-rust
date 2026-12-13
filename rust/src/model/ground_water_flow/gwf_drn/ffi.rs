//! C entry points for DrnModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values and the model right-hand side
//! `nodes` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_char;

use super::{Drains, cf, check, fn_};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::model_utilities::boundary_package_ext::ffi::{input_values, package_view, text};
use crate::utilities::memory::memory_manager::ffi::with_store;

/// Drain arrays and options as slices.
unsafe fn drains<'a>(
    nb: usize,
    iauxddrncol: i32,
    icubic_scaling: i32,
    cond: *const f64,
    elev: *const f64,
) -> Drains<'a> {
    unsafe {
        Drains {
            cond: values(cond, nb),
            elev: values(elev, nb),
            iauxddrncol,
            icubic_scaling,
        }
    }
}

/// Diagonal and right-hand side terms of each drain.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_drn_cf(
    args: *const BoundaryArgs,
    iauxddrncol: i32,
    icubic_scaling: i32,
    cond: *const f64,
    elev: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, _) = sizes(a);
        let d = drains(nb, iauxddrncol, icubic_scaling, cond, elev);
        cf(
            &boundaries(a),
            &d,
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}

/// Newton-Raphson terms of each drain: update the model `rhs` and return
/// the diagonal term of each drain in `amat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_drn_fn(
    args: *const BoundaryArgs,
    iauxddrncol: i32,
    icubic_scaling: i32,
    cond: *const f64,
    elev: *const f64,
    rhs: *mut f64,
    amat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        let d = drains(nb, iauxddrncol, icubic_scaling, cond, elev);
        fn_(&boundaries(a), &d, values_mut(rhs, n), values_mut(amat, nb));
    }
}

/// Check the drains of the DRN package at memory path `pkg`, with its
/// input at memory path `input`, in the grid at memory path `dis` with the
/// cell types at memory path `ict` (drn_ck): write the problems of each
/// drain to `flags` (the `CK_` flags of gwf_drn).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn drn_rs_ck(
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
        let d = Drains {
            cond: input_values(store, &input, "COND", nb),
            elev: input_values(store, &input, "ELEV", nb),
            iauxddrncol: store.scalar(&pkg, "IAUXDDRNCOL"),
            icubic_scaling: store.scalar(&pkg, "ICUBIC_SCALING"),
        };
        check(&v.b, &d, v.bot, v.icelltype, values_mut(flags, nb));
    })
}
