//! C entry points for TimeSeriesModule.
//!
//! # Safety
//! A handle comes from `ts_rs_new` and is freed by `ts_rs_destroy`; series
//! numbers are 1-based and within the file.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_void;

use super::{TsError, TsFile};

/// Fortran routine that reads the next line of a time-series file into
/// `time` and `values` (`n` of them) and returns 1, or returns 0 at the end
/// of the data.
pub type ReadLineFn =
    extern "C" fn(ctx: *mut c_void, n: i32, time: &mut f64, values: *mut f64) -> i32;

/// The line reader for a file, from the Fortran routine and its context.
pub fn reader(read: ReadLineFn, ctx: *mut c_void) -> impl FnMut(&mut [f64]) -> Option<f64> {
    move |vals: &mut [f64]| {
        let mut time = 0.0;
        let ok = read(ctx, vals.len() as i32, &mut time, vals.as_mut_ptr());
        (ok != 0).then_some(time)
    }
}

/// Status of a value: 0 if found, 1 if there is no value at `errtime`, 2 if
/// the records end within the interval, and 3 if the series has none.
fn status(r: Result<f64, TsError>, value: &mut f64, errtime: &mut f64) -> i32 {
    match r {
        Ok(v) => {
            *value = v;
            0
        }
        Err(TsError::ValueAtTime(t)) => {
            *errtime = t;
            1
        }
        Err(TsError::Integration) => 2,
        Err(TsError::NoRecords) => 3,
    }
}

/// The time series of a file, `nseries` of them, with no records.
#[unsafe(no_mangle)]
pub extern "C" fn ts_rs_new(nseries: i32) -> *mut TsFile {
    Box::into_raw(Box::new(TsFile::new(nseries.max(0) as usize)))
}

/// Free the time series of a file.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ts_rs_destroy(h: *mut TsFile) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Set the interpolation method, scale factor, and whether records no
/// longer needed are dropped, for series `k`.
#[unsafe(no_mangle)]
pub extern "C" fn ts_rs_set_series(
    h: &mut TsFile,
    k: i32,
    method: i32,
    sfac: f64,
    auto_deallocate: i32,
) {
    let s = &mut h.series[k as usize - 1];
    s.method = method;
    s.sfac = sfac;
    s.auto_deallocate = auto_deallocate != 0;
}

/// Read a line of records; 0 at the end of the data.
#[unsafe(no_mangle)]
pub extern "C" fn ts_rs_read_line(h: &mut TsFile, read: ReadLineFn, ctx: *mut c_void) -> i32 {
    let mut r = reader(read, ctx);
    h.read_line(&mut r) as i32
}

/// The value of series `k` for the interval from `time0` to `time1` (see
/// `TsFile::get_value`), and its status (see `status`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub extern "C" fn ts_rs_get_value(
    h: &mut TsFile,
    k: i32,
    time0: f64,
    time1: f64,
    extend: i32,
    read: ReadLineFn,
    ctx: *mut c_void,
    value: &mut f64,
    errtime: &mut f64,
) -> i32 {
    let mut r = reader(read, ctx);
    let v = h.get_value(k as usize - 1, time0, time1, extend != 0, &mut r);
    status(v, value, errtime)
}

/// The time of the last record of series `k`, after reading to the end of
/// the data if `read_to_end` is 1.
#[unsafe(no_mangle)]
pub extern "C" fn ts_rs_latest_time(
    h: &mut TsFile,
    k: i32,
    read_to_end: i32,
    read: ReadLineFn,
    ctx: *mut c_void,
) -> f64 {
    let mut r = reader(read, ctx);
    h.latest_time(k as usize - 1, read_to_end != 0, &mut r)
}

/// 1 if series `k` of `h` has the same records as series `k2` of `h2`.
#[unsafe(no_mangle)]
pub extern "C" fn ts_rs_same_series(h: &TsFile, k: i32, h2: &TsFile, k2: i32) -> i32 {
    h.same_series(k as usize - 1, h2, k2 as usize - 1) as i32
}
