//! C entry points for DrnModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values and the model right-hand side
//! `nodes` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Drains, accumulate_qformvr, cf, fn_};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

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

/// Add the discharge of each drain to the flows available for the mover
/// `qformvr`, from its terms `hcof` and `rhs`.
///
/// # Safety
/// The arrays hold the `nbound` values of `args`.
#[allow(clippy::too_many_arguments)]
pub unsafe fn drn_qformvr(
    args: &BoundaryArgs,
    iauxddrncol: i32,
    icubic_scaling: i32,
    cond: *const f64,
    elev: *const f64,
    hcof: *const f64,
    rhs: *const f64,
    qformvr: *mut f64,
) {
    unsafe {
        let (nb, _) = sizes(args);
        let d = drains(nb, iauxddrncol, icubic_scaling, cond, elev);
        accumulate_qformvr(
            &boundaries(args),
            &d,
            values(hcof, nb),
            values(rhs, nb),
            values_mut(qformvr, nb),
        );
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
