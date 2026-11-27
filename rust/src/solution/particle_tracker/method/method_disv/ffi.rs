//! C entry points for MethodDisvModule.
//!
//! # Safety
//! `polyvert` holds the 2 * (nverts + 1) vertex coordinates and `ispv180`
//! room for nverts + 1 values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{CellShape, load_cell_flags};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// Mark the 180-degree vertices (1, else 0) and return 1 for a rectangle,
/// 2 for a rectangle with refined faces, and 0 otherwise (see
/// `load_cell_flags`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mdisv_rs_load_cell_flags(
    polyvert: *const f64,
    nverts: i32,
    ispv180: *mut i32,
) -> i32 {
    unsafe {
        let n = size(nverts);
        let pv = values(polyvert as *const [f64; 2], n + 1);
        let mut flags = vec![false; n + 1];
        let shape = load_cell_flags(pv, &mut flags);
        let out = values_mut(ispv180, n + 1);
        for (o, &f) in out.iter_mut().zip(&flags) {
            *o = if f { 1 } else { 0 };
        }
        match shape {
            CellShape::Polygon => 0,
            CellShape::Rect => 1,
            CellShape::Quad => 2,
        }
    }
}
