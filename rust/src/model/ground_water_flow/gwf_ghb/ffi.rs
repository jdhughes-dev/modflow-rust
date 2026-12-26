//! C entry points for GhbModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::{CStr, c_char};

use super::{cf, check};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::utilities::memory::memory_manager::ffi::with_store;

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

/// A string the Fortran passes, null-terminated.
unsafe fn text(p: *const c_char) -> String {
    unsafe { CStr::from_ptr(p) }
        .to_str()
        .unwrap_or("")
        .to_string()
}

/// Check the boundaries of the GHB package at memory path `pkg`, with its
/// input at memory path `input`, in the grid at memory path `dis` with the
/// cell types at memory path `ict` (ghb_ck): write the problems of each
/// boundary to `flags` (the `CK_` flags of gwf_ghb).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ghb_rs_ck(
    dis: *const c_char,
    ict: *const c_char,
    pkg: *const c_char,
    input: *const c_char,
    flags: *mut i32,
) {
    let (dis, ict, pkg, input) = unsafe { (text(dis), text(ict), text(pkg), text(input)) };
    with_store(|store| unsafe {
        let nb = store.scalar::<i32>(&pkg, "NBOUND").max(0) as usize;
        let naux = store.scalar::<i32>(&pkg, "NAUX").max(0) as usize;
        let iauxmultcol: i32 = store.scalar(&pkg, "IAUXMULTCOL");
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let mut auxmult = Vec::new();
        if iauxmultcol > 0 {
            let auxvar = values(store.data_of(&input, "AUXVAR") as *const f64, naux * nb);
            for i in 0..nb {
                auxmult.push(auxvar[i * naux + iauxmultcol as usize - 1]);
            }
        }
        check(
            values(store.data_of(&pkg, "NODELIST") as *const i32, nb),
            values(store.data_of(&input, "BHEAD") as *const f64, nb),
            values(store.data_of(&input, "COND") as *const f64, nb),
            &auxmult,
            values(store.data_of(&dis, "BOT") as *const f64, nodes),
            values(store.data_of(&ict, "ICELLTYPE") as *const i32, nodes),
            values_mut(flags, nb),
        );
    })
}
