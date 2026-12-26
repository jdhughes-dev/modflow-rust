//! C entry points for ObsModule.
//!
//! # Safety
//! A handle comes from `obs_rs_new` and is freed by `obs_rs_destroy`; a
//! string is `len` bytes and `values` holds `n` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Obs, REC_LINE, Record, digits_option, save_simval};
use crate::model::model_utilities::boundary_package::ffi::values;
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::utilities::input_output::ffi::write_bytes;

/// Write each record to the file Rust holds for its unit: text, a line
/// (ended and flushed), or bytes. The unit of the first record that could
/// not be written, or 0.
fn write_all(out: Vec<Record>) -> i32 {
    for (iu, kind, b) in out {
        if write_bytes(iu, &b, kind == REC_LINE, kind == REC_LINE) != 0 {
            return iu;
        }
    }
    0
}

/// The observations of a package, with no output files.
#[unsafe(no_mangle)]
pub extern "C" fn obs_rs_new() -> *mut Obs {
    Box::into_raw(Box::default())
}

/// Free the observations of a package.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn obs_rs_destroy(h: *mut Obs) {
    unsafe { drop(Box::from_raw(h)) }
}

/// The digits written for a DIGITS option of `localdigits`, or -1 if it is
/// not valid (see `digits_option`).
#[unsafe(no_mangle)]
pub extern "C" fn obs_rs_digits_option(localdigits: i32) -> i32 {
    digits_option(localdigits).unwrap_or(-1)
}

/// Set the digits written to CSV files, 0 for G0, and the precision of
/// binary files, 1 for single and 2 for double.
#[unsafe(no_mangle)]
pub extern "C" fn obs_rs_set_format(h: &mut Obs, idigits: i32, iprecision: i32) {
    h.idigits = idigits;
    h.iprecision = iprecision;
}

/// 1 if `fname` is already an output file.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn obs_rs_contains_file(h: &Obs, fname: *const u8, len: i32) -> i32 {
    unsafe { h.contains_file(values(fname, size(len))) as i32 }
}

/// Add an output file and return its index (1-based).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn obs_rs_add_output(
    h: &mut Obs,
    fname: *const u8,
    len: i32,
    nunit: i32,
    formatted: i32,
) -> i32 {
    unsafe { h.add_output(values(fname, size(len)), nunit, formatted != 0) as i32 + 1 }
}

/// Add an observation written to output file `ioutput` (1-based).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn obs_rs_add_obs(h: &mut Obs, ioutput: i32, name: *const u8, len: i32) {
    unsafe { h.add_obs(ioutput as usize - 1, values(name, size(len))) }
}

/// Write the header of each output file; the unit of a file that could
/// not be written, or 0.
#[unsafe(no_mangle)]
pub extern "C" fn obs_rs_write_headers(h: &Obs) -> i32 {
    let mut out = Vec::new();
    h.headers(&mut out);
    write_all(out)
}

/// Start a new line in each output file.
#[unsafe(no_mangle)]
pub extern "C" fn obs_rs_bd_clear(h: &mut Obs) {
    h.bd_clear();
}

/// Write the values of the observations at time `totim`; the unit of a
/// file that could not be written, or 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn obs_rs_ot(h: &mut Obs, n: i32, vals: *const f64, totim: f64) -> i32 {
    let mut out = Vec::new();
    unsafe { h.ot(values(vals, size(n)), totim, &mut out) };
    write_all(out)
}

/// The value of an observation after `simval` is saved (see
/// `save_simval`).
#[unsafe(no_mangle)]
pub extern "C" fn obs_rs_save_simval(
    cumulative: i32,
    current: f64,
    simval: f64,
    dnodata: f64,
) -> f64 {
    save_simval(cumulative != 0, current, simval, dnodata)
}
