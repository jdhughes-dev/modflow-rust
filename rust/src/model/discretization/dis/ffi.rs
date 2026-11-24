//! C entry points for DisModule.
//!
//! # Safety
//! GridArgs is described in discretization_base::ffi. Grid input arrays
//! hold their full size; cell arrays hold `nodes` values. `nodereduced`
//! is null when the grid is not reduced. Cells passed in are 1-based.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Cells, Input, connection_normal, connection_vector, finalize};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, cell, grid, put3, size};

/// Cell arrays to fill.
pub unsafe fn cells<'a>(
    nodes: usize,
    top: *mut f64,
    bot: *mut f64,
    area: *mut f64,
    xc: *mut f64,
    yc: *mut f64,
) -> Cells<'a> {
    unsafe {
        Cells {
            top: values_mut(top, nodes),
            bot: values_mut(bot, nodes),
            area: values_mut(area, nodes),
            xc: values_mut(xc, nodes),
            yc: values_mut(yc, nodes),
        }
    }
}

/// Unit normal of the face between cell n and its neighbor m.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_connection_normal(
    args: *const GridArgs,
    n: i32,
    m: i32,
    ihc: i32,
    normal: *mut f64,
) {
    unsafe {
        let g = grid(&*args);
        put3(normal, connection_normal(&g, cell(n), cell(m), ihc));
    }
}

/// Unit vector from the center of cell n to the center of its neighbor m,
/// and the distance between them.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_connection_vector(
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

/// Column and row centers, and the top, bottom, area, and center of each
/// cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_finalize(
    nodes: i32,
    nlay: i32,
    nrow: i32,
    ncol: i32,
    nodereduced: *const i32,
    delr: *const f64,
    delc: *const f64,
    top2d: *const f64,
    bot3d: *const f64,
    cellx: *mut f64,
    celly: *mut f64,
    top: *mut f64,
    bot: *mut f64,
    area: *mut f64,
    xc: *mut f64,
    yc: *mut f64,
) {
    let (nlay, nrow, ncol) = (size(nlay), size(nrow), size(ncol));
    unsafe {
        let inp = Input {
            nlay,
            nrow,
            ncol,
            delr: values(delr, ncol),
            delc: values(delc, nrow),
            top2d: values(top2d, nrow * ncol),
            bot3d: values(bot3d, nlay * nrow * ncol),
        };
        finalize(
            &inp,
            values(nodereduced, nlay * nrow * ncol),
            values_mut(cellx, ncol),
            values_mut(celly, nrow),
            cells(size(nodes), top, bot, area, xc, yc),
        );
    }
}
