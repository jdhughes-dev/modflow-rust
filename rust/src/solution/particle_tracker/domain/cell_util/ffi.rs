//! C entry points for CellUtilModule.
//!
//! # Safety
//! `polyvert` holds the 2 * (nverts + 1) vertex coordinates, `faceflow`
//! nverts + 3 values, and `ispv180`, when given, nverts values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{CellRect, cell_poly_to_quad, cell_poly_to_rect};
use crate::model::model_utilities::boundary_package::ffi::values;
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::solution::particle_tracker::domain::cell_rect_quad::CellRectQuad;
use crate::solution::particle_tracker::method::method_cell_ternary::PolyCell;

/// A polygonal cell definition (CellDefnType).
#[repr(C)]
pub struct PolyCellArgs {
    pub polyvert: *const f64,
    pub faceflow: *const f64,
    /// 1 at each 180-degree vertex, 0 elsewhere; may be null
    pub ispv180: *const i32,
    pub top: f64,
    pub bot: f64,
    pub porosity: f64,
    pub retfactor: f64,
    pub distflow: f64,
    pub nverts: i32,
}

/// The polygonal cell of the arguments.
pub unsafe fn poly(a: &PolyCellArgs) -> PolyCell<'_> {
    let n = size(a.nverts);
    unsafe {
        PolyCell {
            polyvert: values(a.polyvert as *const [f64; 2], n + 1),
            top: a.top,
            bot: a.bot,
            porosity: a.porosity,
            retfactor: a.retfactor,
            faceflow: values(a.faceflow, n + 3),
        }
    }
}

/// A rectangular polygon as a rectangular cell (see `cell_poly_to_rect`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_cu_rs_poly_to_rect(a: *const PolyCellArgs, rect: *mut CellRect) {
    unsafe {
        *rect = cell_poly_to_rect(&poly(&*a));
    }
}

/// A rectangular polygon with refined faces as a quad-refined cell (see
/// `cell_poly_to_quad`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_cu_rs_poly_to_quad(a: *const PolyCellArgs, quad: *mut CellRectQuad) {
    unsafe {
        let a = &*a;
        let n = size(a.nverts);
        let ispv180: Vec<bool> = values(a.ispv180, n).iter().map(|&f| f != 0).collect();
        *quad = cell_poly_to_quad(&poly(a), &ispv180, a.distflow);
    }
}
