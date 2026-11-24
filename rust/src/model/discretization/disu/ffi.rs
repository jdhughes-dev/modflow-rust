//! C entry points for DisuModule.
//!
//! # Safety
//! GridArgs is described in discretization_base::ffi. User cell arrays
//! hold `nodesuser` values and cell arrays `nodes`; `nodereduced` is null
//! when the grid is not reduced, and `cellxy`, `xc`, and `yc` when there
//! are no vertices. Cells passed in are 1-based.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::super::dis::ffi::cells;
use super::{connection_vector, finalize};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, cell, grid, put3, size};

/// Unit vector from the center of cell n to the center of its neighbor m,
/// and the distance between them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn disu_rs_connection_vector(
    args: *const GridArgs,
    n: i32,
    m: i32,
    nozee: i32,
    satn: f64,
    satm: f64,
    ihc: i32,
    vector: *mut f64,
    conlen: *mut f64,
) {
    unsafe {
        let g = grid(&*args);
        let (v, len) = connection_vector(&g, cell(n), cell(m), nozee != 0, satn, satm, ihc);
        put3(vector, v);
        *conlen = len;
    }
}

/// Top, bottom, area, and center of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn disu_rs_finalize(
    nodes: i32,
    nodesuser: i32,
    nodereduced: *const i32,
    top1d: *const f64,
    bot1d: *const f64,
    area1d: *const f64,
    cellxy: *const [f64; 2],
    top: *mut f64,
    bot: *mut f64,
    area: *mut f64,
    xc: *mut f64,
    yc: *mut f64,
) {
    let nodesuser = size(nodesuser);
    let nodes = size(nodes);
    unsafe {
        let cellxy = values(cellxy, nodesuser);
        let ncenter = if cellxy.is_empty() { 0 } else { nodes };
        let mut c = cells(
            nodes,
            top,
            bot,
            area,
            std::ptr::null_mut(),
            std::ptr::null_mut(),
        );
        c.xc = values_mut(xc, ncenter);
        c.yc = values_mut(yc, ncenter);
        finalize(
            values(nodereduced, nodesuser),
            values(top1d, nodesuser),
            values(bot1d, nodesuser),
            values(area1d, nodesuser),
            cellxy,
            c,
        );
    }
}
