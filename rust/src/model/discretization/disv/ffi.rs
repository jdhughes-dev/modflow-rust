//! C entry points for DisvModule.
//!
//! # Safety
//! GridArgs is described in discretization_base::ffi. Grid input arrays
//! hold their full size; cell arrays hold `nodes` values. `nodereduced`
//! is null when the grid is not reduced. Cells passed in are 1-based.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::super::dis::ffi::cells;
use super::{areas, connection_vector, finalize};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, cell, grid, put3, size};
use crate::model::model_utilities::disv_geom::Layout;

/// Unit vector from the center of cell n to the center of its neighbor m,
/// and the distance between them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn disv_rs_connection_vector(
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

/// Top, bottom, and center of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn disv_rs_finalize(
    nodes: i32,
    nlay: i32,
    ncpl: i32,
    nodereduced: *const i32,
    top1d: *const f64,
    bot2d: *const f64,
    cellxy: *const [f64; 2],
    top: *mut f64,
    bot: *mut f64,
    xc: *mut f64,
    yc: *mut f64,
) {
    let (nlay, ncpl) = (size(nlay), size(ncpl));
    unsafe {
        finalize(
            nlay,
            ncpl,
            values(nodereduced, nlay * ncpl),
            values(top1d, ncpl),
            values(bot2d, nlay * ncpl),
            values(cellxy, ncpl),
            cells(size(nodes), top, bot, std::ptr::null_mut(), xc, yc),
        );
    }
}

/// Signed area of each cell of a layer, and the area of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn disv_rs_areas(
    nodes: i32,
    nlay: i32,
    ncpl: i32,
    nvert: i32,
    nodereduced: *const i32,
    iavert: *const i32,
    javert: *const i32,
    vertices: *const [f64; 2],
    area2d: *mut f64,
    area: *mut f64,
) {
    let (nlay, ncpl) = (size(nlay), size(ncpl));
    unsafe {
        let iavert = values(iavert, ncpl + 1);
        let g = Layout {
            iavert,
            javert: values(javert, size(iavert[ncpl] - 1)),
            vertices: values(vertices, size(nvert)),
            cellxy: &[],
        };
        areas(
            nlay,
            values(nodereduced, nlay * ncpl),
            &g,
            values_mut(area2d, ncpl),
            values_mut(area, size(nodes)),
        );
    }
}
