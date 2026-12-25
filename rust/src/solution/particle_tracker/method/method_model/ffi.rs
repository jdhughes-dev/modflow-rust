//! C entry points for MethodModelModule.
//!
//! # Safety
//! `boundaryflows` holds nodes * maxfaces values by face (column-major),
//! `flowja` the nrow values of the cell's row from the diagonal,
//! `facenbr` nverts + 3 values, and `faceflow` nslots values, at least
//! nverts + 3.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{CellFlowsIn, load_cell_flows, map_z};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::utilities::constants::DZERO;

/// A cell's flows from the flow model, and the flags and net distributed
/// flow returned.
#[repr(C)]
pub struct CellFlowsArgs {
    boundaryflows: *const f64,
    flowja: *const f64,
    facenbr: *const i32,
    faceflow: *mut f64,
    source: f64,
    sink: f64,
    storage: f64,
    distflow: f64,
    nodes: i32,
    maxfaces: i32,
    icell: i32,
    nrow: i32,
    nverts: i32,
    nslots: i32,
    itopbnd: i32,
    isinkabove: i32,
    isatstat: i32,
    iweaksink: i32,
    inoexitface: i32,
}

/// Face flows, flags, and net distributed flow of a cell (see
/// `load_cell_flows`); `icell` is 1-based.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mm_rs_load_cell_flows(a: *mut CellFlowsArgs) {
    unsafe {
        let a = &mut *a;
        let nodes = size(a.nodes);
        let maxfaces = size(a.maxfaces);
        let nfaces = size(a.nverts) + 3;

        // the cell's boundary flows by face
        let all = values(a.boundaryflows, nodes * maxfaces);
        let ic = size(a.icell - 1);
        let mut bflow = vec![DZERO; maxfaces];
        for (f, q) in bflow.iter_mut().enumerate() {
            *q = all[f * nodes + ic];
        }

        // the slots past the faces are cleared, as in the Fortran
        let slots = values_mut(a.faceflow, size(a.nslots));
        for q in slots[nfaces..].iter_mut() {
            *q = DZERO;
        }
        let f = load_cell_flows(
            &CellFlowsIn {
                bflow: &bflow,
                flowja: values(a.flowja, size(a.nrow)),
                facenbr: values(a.facenbr, nfaces),
                top_is_boundary: a.itopbnd != 0,
                sink_above: a.isinkabove != 0,
                isatstat: a.isatstat,
                source: a.source,
                sink: a.sink,
                storage: a.storage,
            },
            &mut slots[..nfaces],
        );
        a.distflow = f.distflow;
        a.iweaksink = f.iweaksink;
        a.inoexitface = f.inoexitface;
    }
}

/// Elevation in a neighbor (see `map_z`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_mm_rs_map_z(
    z: f64,
    topfrom: f64,
    botfrom: f64,
    top: f64,
    bot: f64,
    sat: f64,
) -> f64 {
    map_z(z, topfrom, botfrom, top, bot, sat)
}
