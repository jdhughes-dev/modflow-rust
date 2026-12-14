//! C entry points for the control of the run loop.
//!
//! The stage cursors take the position of the next stage (0-based), move
//! it past the stage they return, and return 0 when there are no more.
//!
//! # Safety
//! `c` is the Fortran's SimControlType instance; `next` points to the
//! caller's cursor.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    begin_timestep, do_stages, finalize_stages, next_stage, prepare_stages, retry_timestep,
    run_continues,
};
use crate::utilities::sim_variables::SimControl;

/// Take a stage from the list `stages` at the cursor `next`.
unsafe fn take(stages: &[i32], next: *mut i32) -> i32 {
    let mut n = unsafe { *next }.max(0) as usize;
    let code = next_stage(stages, &mut n);
    unsafe { *next = n as i32 };
    code
}

/// The next stage that prepares a time step.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6core_rs_prepare_stage(next: *mut i32) -> i32 {
    unsafe { take(&prepare_stages(), next) }
}

/// The next stage of a try of a time step.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6core_rs_do_stage(c: *const SimControl, next: *mut i32) -> i32 {
    unsafe { take(&do_stages(&*c), next) }
}

/// The next stage that finalizes a time step in simulation mode
/// `isim_mode`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6core_rs_finalize_stage(isim_mode: i32, next: *mut i32) -> i32 {
    unsafe { take(&finalize_stages(isim_mode), next) }
}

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

/// 1 if the run goes on to another time step, otherwise 0.
#[unsafe(no_mangle)]
pub extern "C" fn mf6core_rs_run_continues(endofsimulation: i32, has_converged: i32) -> i32 {
    run_continues(endofsimulation != 0, has_converged != 0) as i32
}
