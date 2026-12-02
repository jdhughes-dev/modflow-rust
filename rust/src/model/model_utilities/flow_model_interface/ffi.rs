//! C entry points for FlowModelInterfaceModule.
//!
//! # Safety
//! Each array argument holds the number of values given with it.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    EndOfFile, TdisError, check_tdis, read_next, reduce_nodes, set_from_list, set_from_nodes,
    set_head_layer, term_kind,
};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// 1 to read the next record, 0 to reuse the last, -1 if the file ended.
#[unsafe(no_mangle)]
pub extern "C" fn fmi_rs_read_next(
    kstp: i32,
    kper: i32,
    hkstp: i32,
    iendoffile: i32,
    nextkper: i32,
) -> i32 {
    match read_next(kstp, kper, hkstp, iendoffile != 0, nextkper) {
        Ok(r) => r as i32,
        Err(EndOfFile) => -1,
    }
}

/// 0 if the record's time step matches, 1 if its period does not, 2 if its
/// time step does not.
#[unsafe(no_mangle)]
pub extern "C" fn fmi_rs_check_tdis(kstp: i32, kper: i32, hkstp: i32, hkper: i32) -> i32 {
    match check_tdis(kstp, kper, hkstp, hkper) {
        Ok(()) => 0,
        Err(TdisError::Period) => 1,
        Err(TdisError::TimeStep) => 2,
    }
}

/// The kinds of `n` budget terms of `len` characters each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fmi_rs_term_kinds(n: i32, len: i32, budtxt: *const u8, kinds: *mut i32) {
    let (n, len) = (size(n), size(len));
    let t = unsafe { values(budtxt, n * len) };
    let k = unsafe { values_mut(kinds, n) };
    for (i, kind) in k.iter_mut().enumerate() {
        *kind = term_kind(&t[i * len..(i + 1) * len]);
    }
}

/// Copy the first `ncomp` auxiliary values of `nlist` entries into the
/// reduced cells (`nodes` of them).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fmi_rs_set_from_list(
    nnr: i32,
    nodereduced: *const i32,
    nlist: i32,
    nodesrc: *const i32,
    naux: i32,
    auxvar: *const f64,
    ncomp: i32,
    nodes: i32,
    dst: *mut f64,
) {
    let (nlist, naux, ncomp) = (size(nlist), size(naux), size(ncomp));
    unsafe {
        set_from_list(
            values(nodereduced, size(nnr)),
            values(nodesrc, nlist),
            naux,
            values(auxvar, naux * nlist),
            ncomp,
            values_mut(dst, ncomp * size(nodes)),
        )
    }
}

/// Copy the flows of `nodesuser` user nodes into the reduced cells.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fmi_rs_set_from_nodes(
    nnr: i32,
    nodereduced: *const i32,
    nodesuser: i32,
    flow: *const f64,
    nodes: i32,
    dst: *mut f64,
) {
    unsafe {
        set_from_nodes(
            values(nodereduced, size(nnr)),
            values(flow, size(nodesuser)),
            values_mut(dst, size(nodes)),
        )
    }
}

/// Copy the `ncpl` heads of layer `ilay` into the reduced cells.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fmi_rs_set_head_layer(
    nnr: i32,
    nodereduced: *const i32,
    ilay: i32,
    ncpl: i32,
    head: *const f64,
    nodes: i32,
    dst: *mut f64,
) {
    unsafe {
        set_head_layer(
            values(nodereduced, size(nnr)),
            ilay,
            values(head, size(ncpl)),
            values_mut(dst, size(nodes)),
        )
    }
}

/// Replace `n` user node numbers by reduced ones.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fmi_rs_reduce_nodes(
    nnr: i32,
    nodereduced: *const i32,
    n: i32,
    nodelist: *mut i32,
) {
    unsafe {
        reduce_nodes(
            values(nodereduced, size(nnr)),
            values_mut(nodelist, size(n)),
        )
    }
}

/// 1 if `n` values of `a` equal those of `b`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn fmi_rs_same(n: i32, a: *const i32, m: i32, b: *const i32) -> i32 {
    unsafe { (values(a, size(n)) == values(b, size(m))) as i32 }
}
