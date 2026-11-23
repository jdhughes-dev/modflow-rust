//! C entry points for ChdModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values, cell arrays `nodes` values (`ia`
//! one more), and connection arrays `nja` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{ChdRates, ad, calc_rate};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// Set the head of each constant-head cell, new and old.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_chd_ad(
    args: *const BoundaryArgs,
    head: *const f64,
    xnew: *mut f64,
    xold: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        ad(
            &boundaries(a),
            values(head, nb),
            values_mut(xnew, n),
            values_mut(xold, n),
        );
    }
}

/// Flow into each constant-head cell, added to `flowja`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_chd_rate(
    nbound: i32,
    nodes: i32,
    nja: i32,
    nodelist: *const i32,
    ibound: *const i32,
    ia: *const i32,
    ja: *const i32,
    flowja: *mut f64,
    rhs: *mut f64,
    hcof: *mut f64,
    simvals: *mut f64,
    ratein: *mut f64,
    rateout: *mut f64,
) {
    let nb = nbound.max(0) as usize;
    let n = nodes.max(0) as usize;
    let nja = nja.max(0) as usize;
    unsafe {
        calc_rate(
            values(nodelist, nb),
            values(ibound, n),
            values(ia, n + 1),
            values(ja, nja),
            values_mut(flowja, nja),
            ChdRates {
                rhs: values_mut(rhs, nb),
                hcof: values_mut(hcof, nb),
                simvals: values_mut(simvals, nb),
                ratein: values_mut(ratein, nb),
                rateout: values_mut(rateout, nb),
            },
        );
    }
}
