//! C entry points for the temporal discretization.
//!
//! # Safety
//! `perlen`, `nstp`, and `tsmult` hold `nper` values, the timing check
//! arrays `3 * nper`, `rows` 15, and `ats` is null or one record; the other
//! pointers are single values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::{
    Clock, Periods, TimingCheck, advance, check_timing, delt_reset, set_counters, set_delt,
    start_step, time_summary, total_time,
};
use crate::model::model_utilities::boundary_package::ffi::values_mut;
use crate::timing::ats::AtsRecord;

/// The period data, or none when `nper` is 0, since an empty Fortran array
/// may have any address.
unsafe fn periods<'a>(
    nper: i32,
    perlen: *const f64,
    nstp: *const i32,
    tsmult: *const f64,
) -> Periods<'a> {
    let n = nper.max(0) as usize;
    if n == 0 {
        return Periods {
            perlen: &[],
            nstp: &[],
            tsmult: &[],
        };
    }
    unsafe {
        Periods {
            perlen: from_raw_parts(perlen, n),
            nstp: from_raw_parts(nstp, n),
            tsmult: from_raw_parts(tsmult, n),
        }
    }
}

/// Advance the period and step counters.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_set_counters(c: *mut Clock) {
    unsafe { set_counters(&mut *c) }
}

/// Reset the period times at the first step of a period.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_start_step(c: *mut Clock) {
    unsafe { start_step(&mut *c) }
}

/// Time step length of a period without adaptive time stepping.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_set_delt(
    c: *mut Clock,
    nper: i32,
    perlen: *const f64,
    nstp: *const i32,
    tsmult: *const f64,
) {
    unsafe { set_delt(&mut *c, &periods(nper, perlen, nstp, tsmult)) }
}

/// Advance the times by the time step length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_advance(
    c: *mut Clock,
    nper: i32,
    perlen: *const f64,
    nstp: *const i32,
    tsmult: *const f64,
    ats: *const AtsRecord,
) {
    unsafe { advance(&mut *c, &periods(nper, perlen, nstp, tsmult), ats.as_ref()) }
}

/// Retry the time step with length `deltnew`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_delt_reset(
    c: *mut Clock,
    nper: i32,
    perlen: *const f64,
    nstp: *const i32,
    tsmult: *const f64,
    ats: *const AtsRecord,
    deltnew: f64,
) {
    unsafe {
        delt_reset(
            &mut *c,
            &periods(nper, perlen, nstp, tsmult),
            ats.as_ref(),
            deltnew,
        )
    }
}

/// Simulation length.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_total_time(nper: i32, perlen: *const f64) -> f64 {
    let n = nper.max(0) as usize;
    if n == 0 {
        return total_time(&[]);
    }
    unsafe { total_time(from_raw_parts(perlen, n)) }
}

/// Check the period data. Each problem found is returned in order in
/// `code` (1 for fewer than one time step, 2 for a zero period length, a
/// warning, 3 for a multiplier of zero or less, 4 for a negative period
/// length, and 5 for a step too short), with its period, step, and step
/// length in `kper`, `kstp`, and `dt`; the arrays hold `3 * nper` values.
/// Returns the number of problems.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_check_timing(
    nper: i32,
    perlen: *const f64,
    nstp: *const i32,
    tsmult: *const f64,
    code: *mut i32,
    kper: *mut i32,
    kstp: *mut i32,
    dt: *mut f64,
) -> i32 {
    unsafe {
        let found = check_timing(&periods(nper, perlen, nstp, tsmult));
        let n = 3 * nper.max(0) as usize;
        let code = values_mut(code, n);
        let kper = values_mut(kper, n);
        let kstp = values_mut(kstp, n);
        let dt = values_mut(dt, n);
        for (i, f) in found.iter().enumerate() {
            let (c, k, s, d) = match *f {
                TimingCheck::NoSteps(k) => (1, k, 0, 0.0),
                TimingCheck::ZeroLength(k) => (2, k, 0, 0.0),
                TimingCheck::BadMultiplier(k) => (3, k, 0, 0.0),
                TimingCheck::NegativeLength(k) => (4, k, 0, 0.0),
                TimingCheck::StepTooShort { kper, kstp, dt } => (5, kper, kstp, dt),
            };
            code[i] = c;
            kper[i] = k;
            kstp[i] = s;
            dt[i] = d;
        }
        found.len() as i32
    }
}

/// Time step length, period time, and total time in each time unit into
/// `rows` (three rows of five); 0 when the time unit is undefined.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tdis_rs_time_summary(
    itmuni: i32,
    delt: f64,
    pertim: f64,
    totim: f64,
    rows: *mut f64,
) -> i32 {
    match time_summary(itmuni, delt, pertim, totim) {
        Some(r) => {
            let out = unsafe { from_raw_parts_mut(rows, 15) };
            for (i, row) in r.iter().enumerate() {
                out[5 * i..5 * i + 5].copy_from_slice(row);
            }
            1
        }
        None => 0,
    }
}
