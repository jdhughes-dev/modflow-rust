//! C entry points for ParticleReleaseScheduleModule.
//!
//! # Safety
//! `times` holds `ntimes` values, `selected` `nselected`, and `out` room
//! for `nselected` + 1.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::release_times;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// Release times in the time step, into `out`; returns their number (see
/// `release_times`). `istep` is nonzero if the period settings release at
/// `tstep`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn prt_prs_rs_release_times(
    istep: i32,
    tstep: f64,
    times: *const f64,
    ntimes: i32,
    selected: *const f64,
    nselected: i32,
    tolerance: f64,
    out: *mut f64,
) -> i32 {
    unsafe {
        let tstep = if istep != 0 { Some(tstep) } else { None };
        let nsel = size(nselected);
        let r = release_times(
            tstep,
            values(times, size(ntimes)),
            values(selected, nsel),
            tolerance,
        );
        values_mut(out, nsel + 1)[..r.len()].copy_from_slice(&r);
        r.len() as i32
    }
}
