//! C entry points for the simulation convergence flags.
//!
//! # Safety
//! `c` is the Fortran's SimControlType instance.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{converge_check, converge_reset};
use crate::utilities::sim_variables::SimControl;

/// Start a time step, or a retry of it, as converged.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sim_rs_converge_reset(c: *mut SimControl) {
    unsafe { converge_reset(&mut *c) }
}

/// 1 if the simulation may go on after the time step, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sim_rs_converge_check(c: *mut SimControl) -> i32 {
    unsafe { converge_check(&mut *c) as i32 }
}
