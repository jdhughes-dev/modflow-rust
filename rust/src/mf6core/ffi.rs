//! C entry points for the control of a time step.
//!
//! # Safety
//! `c` is the Fortran's SimControlType instance.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{begin_timestep, retry_timestep};
use crate::utilities::sim_variables::SimControl;

/// Start the first try of a time step.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6core_rs_begin_timestep(c: *mut SimControl) {
    unsafe { begin_timestep(&mut *c) }
}

/// 1 to try the time step again, otherwise 0; `finished_trying` is 1 when
/// adaptive time stepping is finished trying.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6core_rs_retry_timestep(
    c: *mut SimControl,
    finished_trying: i32,
) -> i32 {
    unsafe { retry_timestep(&mut *c, finished_trying != 0) as i32 }
}
