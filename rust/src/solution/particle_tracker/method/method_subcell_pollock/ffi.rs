//! C entry points for MethodSubcellPollockModule.
//!
//! # Safety
//! `times` holds `ntimes` values and `events` `nevents`, at least one more
//! than `ntimes`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Event, SubcellRect};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// Track a particle across a subcell; returns the number of events (see
/// `SubcellRect::track`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn prt_msp_rs_track(
    subcell: *const SubcellRect,
    x: f64,
    y: f64,
    z: f64,
    ttrack: f64,
    tusertime: f64,
    tmax: f64,
    times: *const f64,
    ntimes: i32,
    events: *mut Event,
    nevents: i32,
) -> i32 {
    unsafe {
        let times = values(times, size(ntimes));
        let events = values_mut(events, size(nevents));
        (*subcell).track(x, y, z, ttrack, tusertime, tmax, times, events) as i32
    }
}
