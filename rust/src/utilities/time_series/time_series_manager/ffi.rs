//! C entry points for TimeSeriesManagerModule.
//!
//! # Safety
//! A handle comes from `tsm_rs_new` and is freed by `tsm_rs_destroy`; a
//! string is `len` bytes and `line` holds `lline`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{TsManager, link_line, link_value};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// A manager with no files or series.
#[unsafe(no_mangle)]
pub extern "C" fn tsm_rs_new() -> *mut TsManager {
    Box::into_raw(Box::default())
}

/// Free a manager.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsm_rs_destroy(h: *mut TsManager) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Add a file name; 0 if it was already added.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsm_rs_add_file(h: &mut TsManager, fname: *const u8, len: i32) -> i32 {
    unsafe { h.add_file(values(fname, size(len))) as i32 }
}

/// Number of files added.
#[unsafe(no_mangle)]
pub extern "C" fn tsm_rs_num_files(h: &TsManager) -> i32 {
    h.files.len() as i32
}

/// Add series `k` (1-based) under `name`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsm_rs_add_series(h: &mut TsManager, name: *const u8, len: i32, k: i32) {
    unsafe { h.add_series(values(name, size(len)), k) }
}

/// The index (1-based) of the series `name`, or 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsm_rs_get_series(h: &TsManager, name: *const u8, len: i32) -> i32 {
    unsafe { h.get_series(values(name, size(len))) }
}

/// The value a boundary link stores, and in `listed` the value listed (see
/// `link_value`); a flag of 0 skips the multiplier or the area.
#[unsafe(no_mangle)]
pub extern "C" fn tsm_rs_link_value(
    value: f64,
    imult: i32,
    rmult: f64,
    iconvert: i32,
    area: f64,
    listed: &mut f64,
) -> f64 {
    let (l, v) = link_value(
        value,
        (imult != 0).then_some(rmult),
        (iconvert != 0).then_some(area),
    );
    *listed = l;
    v
}

/// Write the listing line of a link's value into `line` and return its
/// length (see `link_line`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tsm_rs_link_line(
    pkg: *const u8,
    lpkg: i32,
    irow: i32,
    jcol: i32,
    text: *const u8,
    ltext: i32,
    tsname: *const u8,
    ltsname: i32,
    value: f64,
    bndname: *const u8,
    lbndname: i32,
    line: *mut u8,
    lline: i32,
) -> i32 {
    let s = unsafe {
        link_line(
            values(pkg, size(lpkg)),
            irow,
            jcol,
            values(text, size(ltext)),
            values(tsname, size(ltsname)),
            value,
            values(bndname, size(lbndname)),
        )
    };
    let out = unsafe { values_mut(line, size(lline)) };
    let n = s.len().min(out.len());
    out[..n].copy_from_slice(&s[..n]);
    n as i32
}
