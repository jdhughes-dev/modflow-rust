//! C entry points for PrtPrpModule.
//!
//! # Safety
//! `polyvert` holds the 2 * nverts vertex coordinates and `out` room for
//! `nout` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{frequency_times, release_point_in_cell, release_z, stop_time};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// 1 if the release point is in the cell, else 0 (see
/// `release_point_in_cell`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_prp_rs_point_in_cell(
    x: f64,
    y: f64,
    polyvert: *const f64,
    nverts: i32,
) -> i32 {
    unsafe {
        let poly = values(polyvert as *const [f64; 2], size(nverts));
        if release_point_in_cell(x, y, poly) {
            1
        } else {
            0
        }
    }
}

/// Release elevation (see `release_z`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_prp_rs_release_z(
    z: f64,
    idraped: i32,
    ilocalz: i32,
    top: f64,
    bot: f64,
    sat: f64,
) -> f64 {
    release_z(z, idraped != 0, ilocalz != 0, top, bot, sat)
}

/// Stop time (see `stop_time`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_prp_rs_stop_time(trelease: f64, stoptime: f64, stoptraveltime: f64) -> f64 {
    stop_time(trelease, stoptime, stoptraveltime)
}

/// Release times at a frequency, the first `nout` into `out`; returns
/// their number (see `frequency_times`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_prp_rs_frequency_times(
    rtfreq: f64,
    totalsimtime: f64,
    out: *mut f64,
    nout: i32,
) -> i32 {
    let times = frequency_times(rtfreq, totalsimtime);
    let out = unsafe { values_mut(out, size(nout)) };
    for (o, t) in out.iter_mut().zip(&times) {
        *o = *t;
    }
    times.len() as i32
}
