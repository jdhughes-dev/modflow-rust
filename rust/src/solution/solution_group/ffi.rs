//! C entry points for the Picard iterations of a solution group.
//!
//! # Safety
//! `p` is a Fortran PicardLoopType and `c` the Fortran's SimControlType
//! instance.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::PicardLoop;
use crate::utilities::sim_variables::SimControl;

/// Start the iterations of a time step; 1 if output is suppressed while
/// iterating.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sgp_rs_begin(p: *mut PicardLoop, c: *mut SimControl, mxiter: i32) -> i32 {
    unsafe { (*p).begin(&mut *c, mxiter) as i32 }
}

/// 1 to start another iteration, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sgp_rs_next_iteration(p: *mut PicardLoop) -> i32 {
    unsafe { (*p).next_iteration() as i32 }
}

/// 1 if the converged group is solved once more with output, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sgp_rs_finish(p: *const PicardLoop, c: *mut SimControl) -> i32 {
    unsafe { (*p).finish(&mut *c) as i32 }
}
