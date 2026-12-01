//! C entry points for TimeArraySeriesModule.
//!
//! # Safety
//! A handle comes from `tas_rs_new` and is freed by `tas_rs_destroy`; a
//! values array holds `nvals` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_void;

use super::{TasError, TimeArraySeries};
use crate::model::model_utilities::boundary_package::ffi::values_mut;
use crate::utilities::time_series::time_series::ffi::{ReadLineFn, reader};

/// A time-array series with no arrays, each of `nvals` values.
#[unsafe(no_mangle)]
pub extern "C" fn tas_rs_new(
    method: i32,
    sfac: f64,
    auto_deallocate: i32,
    nvals: i32,
) -> *mut TimeArraySeries {
    let s = TimeArraySeries::new(method, sfac, auto_deallocate != 0, nvals.max(0) as usize);
    Box::into_raw(Box::new(s))
}

/// Free a time-array series.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tas_rs_destroy(h: *mut TimeArraySeries) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Read the next array; 0 if there are no more.
#[unsafe(no_mangle)]
pub extern "C" fn tas_rs_read_next_array(
    h: &mut TimeArraySeries,
    read: ReadLineFn,
    ctx: *mut c_void,
) -> i32 {
    let mut r = reader(read, ctx);
    h.read_next_array(&mut r) as i32
}

/// The averages from `time0` to `time1` (see
/// `TimeArraySeries::average_values`) in `values`, and a status: 0 if
/// found, 1 if there are no values at `time0`, 2 if the arrays end while
/// integrating, 3 if they end when advancing to the next interval, and 4 if
/// the series has none.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tas_rs_average_values(
    h: &mut TimeArraySeries,
    nvals: i32,
    values: *mut f64,
    time0: f64,
    time1: f64,
    read: ReadLineFn,
    ctx: *mut c_void,
) -> i32 {
    let v = unsafe { values_mut(values, nvals.max(0) as usize) };
    let mut r = reader(read, ctx);
    match h.average_values(v, time0, time1, &mut r) {
        Ok(()) => 0,
        Err(TasError::ValueAtTime) => 1,
        Err(TasError::Integration) => 2,
        Err(TasError::IntegrationAdvance) => 3,
        Err(TasError::NoRecords) => 4,
    }
}
