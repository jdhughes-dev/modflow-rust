//! C entry points for the simulation convergence flags.
//!
//! # Safety
//! `c` is the Fortran's SimControlType instance.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::sync::Mutex;

use super::{converge_check, converge_reset};
use crate::utilities::sim_variables::SimControl;

/// The Fortran subroutine that stores a warning of `len` characters.
pub type StoreWarning = extern "C" fn(line: *const u8, len: i32);

/// The hybrid's warning store, in the Fortran (AGENTS.md: the FFI wrapper
/// of the single instance).
static STORE_WARNING: Mutex<Option<StoreWarning>> = Mutex::new(None);

/// Set the Fortran subroutine that stores warnings.
#[unsafe(no_mangle)]
pub extern "C" fn sim_rs_set_warning(f: StoreWarning) {
    *STORE_WARNING.lock().unwrap() = Some(f);
}

/// Store a warning, printed at the end of the simulation (store_warning).
/// Not to be called while the memory store is locked.
pub(crate) fn store_warning(msg: &str) {
    let f = *STORE_WARNING.lock().unwrap();
    if let Some(f) = f {
        f(msg.as_ptr(), msg.len() as i32);
    }
}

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
