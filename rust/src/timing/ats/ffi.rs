//! C entry points for adaptive time stepping.
//!
//! # Safety
//! `iperats` holds `maxats` values and `kperats` `nper`; the other pointers
//! are single values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::{AtsRecord, end_of_period, process_input, reset_delt, set_delt, submit_delt};

/// Record of each period into `kperats`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ats_rs_process_input(
    maxats: i32,
    iperats: *const i32,
    nper: i32,
    kperats: *mut i32,
) {
    let maxats = maxats.max(0) as usize;
    let nper = nper.max(0) as usize;
    if maxats == 0 || nper == 0 {
        return;
    }
    unsafe {
        process_input(
            from_raw_parts(iperats, maxats),
            from_raw_parts_mut(kperats, nper),
        );
    }
}

/// Submit a time step length; `has_idir` is 1 when `idir` is given.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ats_rs_submit_delt(
    dtadj: f64,
    dt: f64,
    has_idir: i32,
    idir: i32,
    dtstable: *mut f64,
) -> f64 {
    let idir = if has_idir != 0 { Some(idir) } else { None };
    unsafe { submit_delt(dtadj, dt, idir, &mut *dtstable) }
}

/// Time step length of an adaptive period into `delt`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ats_rs_set_delt(
    r: *const AtsRecord,
    kstp: i32,
    pertim: f64,
    perlen: f64,
    dtstable: *mut f64,
    delt: *mut f64,
) {
    unsafe { set_delt(&*r, kstp, pertim, perlen, &mut *dtstable, &mut *delt) }
}

/// Shorten `delt` after a failed solution; 1 when it is to be retried.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ats_rs_reset_delt(
    r: *const AtsRecord,
    last_step_failed: i32,
    delt: *mut f64,
) -> i32 {
    unsafe { reset_delt(&*r, last_step_failed, &mut *delt) as i32 }
}

/// 1 when the adaptive period ends at `pertim`, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ats_rs_end_of_period(
    r: *const AtsRecord,
    pertim: f64,
    perlen: f64,
) -> i32 {
    unsafe { end_of_period(&*r, pertim, perlen) as i32 }
}
