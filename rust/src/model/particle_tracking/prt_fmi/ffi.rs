//! C entry points for PrtFmiModule.
//!
//! # Safety
//! Each array argument holds the number of values its arguments give: the
//! cell arrays `nodes`, the boundary flows `nodes * maxfaces`, and the
//! package arrays `nbound` (and `naux * nbound` auxiliary values).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    CellFlows, FaceError, Package, accumulate_package, dry_rewet, iflowface_aux, is_boundary_face,
    mark_boundary_face, start_flows,
};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// A face error as a negative code, with the value it is about.
fn code(e: FaceError, ival: &mut i32) -> i32 {
    match e {
        FaceError::Cell(v) => {
            *ival = v;
            -1
        }
        FaceError::Face(v) => {
            *ival = v;
            -2
        }
        FaceError::Bit(v) => {
            *ival = v;
            -3
        }
    }
}

/// Sum the storage flows (of the arrays whose flag is set) and clear the
/// source, sink, and boundary flows and faces.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prtfmi_rs_start_flows(
    nodes: i32,
    maxfaces: i32,
    iss: i32,
    ss: *const f64,
    isy: i32,
    sy: *const f64,
    storage: *mut f64,
    source: *mut f64,
    sink: *mut f64,
    bflows: *mut f64,
    bfaces: *mut i32,
) {
    let n = size(nodes);
    unsafe {
        start_flows(
            (iss != 0).then(|| values(ss, n)),
            (isy != 0).then(|| values(sy, n)),
            values_mut(storage, n),
            values_mut(source, n),
            values_mut(sink, n),
            values_mut(bflows, n * size(maxfaces)),
            values_mut(bfaces, n),
        )
    }
}

/// The 1-based index of IFLOWFACE among `naux` names of `len` characters,
/// or 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prtfmi_rs_iflowface_aux(naux: i32, len: i32, auxname: *const u8) -> i32 {
    let (naux, len) = (size(naux), size(len));
    unsafe { iflowface_aux(values(auxname, naux * len), len, naux) as i32 }
}

/// Add the flows of a package's boundaries: 0, or a negative code for a bad
/// cell (-1), face (-2), or bit (-3), with the value in `ival`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prtfmi_rs_accumulate(
    nodes: i32,
    ibound: *const i32,
    maxfaces: i32,
    nbound: i32,
    nodelist: *const i32,
    flow: *const f64,
    naux: i32,
    auxvar: *const f64,
    iauxiflowface: i32,
    source: *mut f64,
    sink: *mut f64,
    bflows: *mut f64,
    bfaces: *mut i32,
    ival: &mut i32,
) -> i32 {
    let (n, nb, na) = (size(nodes), size(nbound), size(naux));
    let p = unsafe {
        Package {
            nodelist: values(nodelist, nb),
            flow: values(flow, nb),
            auxvar: values(auxvar, na * nb),
            naux: na,
            iauxiflowface: size(iauxiflowface),
        }
    };
    let mut c = unsafe {
        CellFlows {
            ibound: values(ibound, n),
            max_faces: maxfaces,
            source: values_mut(source, n),
            sink: values_mut(sink, n),
            bflows: values_mut(bflows, n * size(maxfaces)),
            bfaces: values_mut(bfaces, n),
        }
    };
    match accumulate_package(&p, &mut c) {
        Ok(()) => 0,
        Err(e) => code(e, ival),
    }
}

/// Mark a boundary face: 0, or a negative code as for accumulate.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prtfmi_rs_mark_face(
    nodes: i32,
    bfaces: *mut i32,
    ic: i32,
    icellface: i32,
    ival: &mut i32,
) -> i32 {
    match mark_boundary_face(unsafe { values_mut(bfaces, size(nodes)) }, ic, icellface) {
        Ok(()) => 0,
        Err(e) => code(e, ival),
    }
}

/// 1 if a face is a boundary face, 0 if not, or a negative code as for
/// accumulate.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prtfmi_rs_is_boundary_face(
    nodes: i32,
    bfaces: *const i32,
    ic: i32,
    icellface: i32,
    ival: &mut i32,
) -> i32 {
    match is_boundary_face(unsafe { values(bfaces, size(nodes)) }, ic, icellface) {
        Ok(b) => b as i32,
        Err(e) => code(e, ival),
    }
}

/// Update saturation flags and dry or rewet cells, with the change of each
/// cell in `events`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prtfmi_rs_dry_rewet(
    nodes: i32,
    gwfsat: *const f64,
    gwfhead: *const f64,
    ibdgwfsat0: *mut i32,
    ibound: *mut i32,
    events: *mut i32,
) {
    let n = size(nodes);
    unsafe {
        dry_rewet(
            values(gwfsat, n),
            values(gwfhead, n),
            values_mut(ibdgwfsat0, n),
            values_mut(ibound, n),
            values_mut(events, n),
        )
    }
}
