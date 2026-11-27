//! C entry points for MethodDisModule.
//!
//! # Safety
//! See `cell_util::ffi` for the cell arguments.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::load_cell;
use crate::solution::particle_tracker::domain::cell_util::CellRect;
use crate::solution::particle_tracker::domain::cell_util::ffi::{PolyCellArgs, poly};

/// A structured grid cell as a rectangular cell (see `load_cell`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mdis_rs_load_cell(
    a: *const PolyCellArgs,
    dx: f64,
    dy: f64,
    idry: i32,
    rect: *mut CellRect,
) {
    unsafe {
        *rect = load_cell(&poly(&*a), dx, dy, idry != 0);
    }
}
