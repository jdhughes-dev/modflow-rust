//! C entry points for MethodCellTernaryModule.
//!
//! # Safety
//! `polyvert` holds the 2 * (nverts + 1) vertex coordinates, `faceflow`
//! nverts + 3 values, and each vertex array nverts values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{PolyCell, TernaryCell, initial_subcell};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// A polygonal cell and its ternary vertices and velocities, which the
/// Fortran stores.
#[repr(C)]
pub struct TernaryCellArgs {
    polyvert: *const f64,
    faceflow: *const f64,
    xvert: *mut f64,
    yvert: *mut f64,
    xvertnext: *mut f64,
    yvertnext: *mut f64,
    vv0x: *mut f64,
    vv0y: *mut f64,
    vv1x: *mut f64,
    vv1y: *mut f64,
    top: f64,
    bot: f64,
    porosity: f64,
    retfactor: f64,
    xorigin: f64,
    yorigin: f64,
    xctr: f64,
    yctr: f64,
    vctrx: f64,
    vctry: f64,
    ztop: f64,
    zbot: f64,
    dz: f64,
    vztop: f64,
    vzbot: f64,
    nverts: i32,
}

/// Vertices in cell coordinates and the velocities of the cell (see
/// `TernaryCell::new`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mct_rs_load(a: *mut TernaryCellArgs) {
    unsafe {
        let a = &mut *a;
        let n = size(a.nverts);
        let polyvert = std::slice::from_raw_parts(a.polyvert as *const [f64; 2], n + 1);
        let c = TernaryCell::new(&PolyCell {
            polyvert,
            top: a.top,
            bot: a.bot,
            porosity: a.porosity,
            retfactor: a.retfactor,
            faceflow: values(a.faceflow, n + 3),
        });
        values_mut(a.xvert, n).copy_from_slice(&c.xvert);
        values_mut(a.yvert, n).copy_from_slice(&c.yvert);
        values_mut(a.xvertnext, n).copy_from_slice(&c.xvertnext);
        values_mut(a.yvertnext, n).copy_from_slice(&c.yvertnext);
        values_mut(a.vv0x, n).copy_from_slice(&c.vv0x);
        values_mut(a.vv0y, n).copy_from_slice(&c.vv0y);
        values_mut(a.vv1x, n).copy_from_slice(&c.vv1x);
        values_mut(a.vv1y, n).copy_from_slice(&c.vv1y);
        a.xorigin = c.xorigin;
        a.yorigin = c.yorigin;
        a.xctr = c.xctr;
        a.yctr = c.yctr;
        a.vctrx = c.vctrx;
        a.vctry = c.vctry;
        a.ztop = c.ztop;
        a.zbot = c.zbot;
        a.dz = c.dz;
        a.vztop = c.vztop;
        a.vzbot = c.vzbot;
    }
}

/// The subcell (1-based) a particle at (xi, yi) starts in, 0 if none (see
/// `initial_subcell`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mct_rs_find_subcell(
    a: *const TernaryCellArgs,
    xi: f64,
    yi: f64,
) -> i32 {
    unsafe {
        let a = &*a;
        let n = size(a.nverts);
        let verts = [
            values(a.xvert, n),
            values(a.yvert, n),
            values(a.xvertnext, n),
            values(a.yvertnext, n),
        ];
        initial_subcell(verts, [a.xctr, a.yctr], [a.vctrx, a.vctry], xi, yi)
    }
}
