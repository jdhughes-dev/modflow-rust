//! C entry points for the default storage of GwfStoModule.
//!
//! # Safety
//! Every array holds `nodes` values, except `ia` (`nodes`) indexing
//! `flowja` (`nja`), and `amat`, which holds two values per cell.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::Storage;

/// Options and per-cell input, as the Fortran passes them.
#[repr(C)]
pub struct StorageArgs {
    nodes: i32,
    delt: f64,
    satomega: f64,
    istor_coef: i32,
    iorig_ss: i32,
    iconf_ss: i32,
    integratechanges: i32,
    ibound: *const i32,
    iformulation: *const i32,
    iconvert: *const i32,
    top: *const f64,
    bot: *const f64,
    area: *const f64,
    ss: *const f64,
    sy: *const f64,
    oldss: *const f64,
    oldsy: *const f64,
}

/// `n` values at `p`, or none when `p` is null (an array not allocated).
unsafe fn values<'a>(p: *const f64, n: usize) -> &'a [f64] {
    if p.is_null() {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

/// Array arguments as slices of `nodes` values. The old ss and sy are
/// allocated only when changes are integrated, and the old sy only when a
/// cell is convertible.
unsafe fn storage(a: &StorageArgs) -> Storage<'_> {
    let n = a.nodes.max(0) as usize;
    unsafe {
        Storage {
            delt: a.delt,
            satomega: a.satomega,
            istor_coef: a.istor_coef,
            iorig_ss: a.iorig_ss,
            iconf_ss: a.iconf_ss,
            integratechanges: a.integratechanges,
            ibound: from_raw_parts(a.ibound, n),
            iformulation: from_raw_parts(a.iformulation, n),
            iconvert: from_raw_parts(a.iconvert, n),
            top: from_raw_parts(a.top, n),
            bot: from_raw_parts(a.bot, n),
            area: from_raw_parts(a.area, n),
            ss: from_raw_parts(a.ss, n),
            sy: from_raw_parts(a.sy, n),
            oldss: values(a.oldss, n),
            oldsy: values(a.oldsy, n),
        }
    }
}

/// Storage terms of each cell: update `rhs` and return the diagonal terms.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_sto_fc(
    args: *const StorageArgs,
    hold: *const f64,
    hnew: *const f64,
    rhs: *mut f64,
    amat: *mut [f64; 2],
    nterm: *mut i32,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        storage(a).fc(
            from_raw_parts(hold, n),
            from_raw_parts(hnew, n),
            from_raw_parts_mut(rhs, n),
            from_raw_parts_mut(amat, n),
            from_raw_parts_mut(nterm, n),
        );
    }
}

/// Newton-Raphson terms of each cell: update `rhs` and return the diagonal
/// terms.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_sto_fn(
    args: *const StorageArgs,
    hnew: *const f64,
    rhs: *mut f64,
    amat: *mut [f64; 2],
    nterm: *mut i32,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        storage(a).fn_(
            from_raw_parts(hnew, n),
            from_raw_parts_mut(rhs, n),
            from_raw_parts_mut(amat, n),
            from_raw_parts_mut(nterm, n),
        );
    }
}

/// Storage flows of each cell, added to `flowja`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_sto_cq(
    args: *const StorageArgs,
    hnew: *const f64,
    hold: *const f64,
    ia: *const i32,
    nja: i32,
    flowja: *mut f64,
    strgss: *mut f64,
    strgsy: *mut f64,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        storage(a).cq(
            from_raw_parts(hnew, n),
            from_raw_parts(hold, n),
            from_raw_parts(ia, n),
            from_raw_parts_mut(flowja, nja.max(0) as usize),
            from_raw_parts_mut(strgss, n),
            from_raw_parts_mut(strgsy, n),
        );
    }
}

/// Add the diagonal terms of each of `nodes` cells to the matrix values
/// `amat` of `namat` entries; `ia` holds `nodes + 1` values and `idxglo`
/// `nja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_sto_assemble(
    nodes: i32,
    nja: i32,
    namat: i32,
    terms: *const [f64; 2],
    nterm: *const i32,
    ia: *const i32,
    idxglo: *const i32,
    amat: *mut f64,
) {
    let n = nodes.max(0) as usize;
    if n == 0 {
        return;
    }
    unsafe {
        super::assemble(
            from_raw_parts(terms, n),
            from_raw_parts(nterm, n),
            from_raw_parts(ia, n + 1),
            from_raw_parts(idxglo, nja.max(0) as usize),
            from_raw_parts_mut(amat, namat.max(0) as usize),
        );
    }
}
