//! C entry points for MethodSubcellTernaryModule.
//!
//! # Safety
//! `times` holds `ntimes` values and `events` `nevents`, at least one more
//! than `ntimes`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{SubcellTri, TriParticle};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::solution::particle_tracker::method::method_subcell_pollock::Event;

/// Track a particle across a triangular subcell; returns the number of
/// events (see `SubcellTri::track`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mst_rs_track(
    subcell: *const SubcellTri,
    particle: *const TriParticle,
    tmax: f64,
    times: *const f64,
    ntimes: i32,
    events: *mut Event,
    nevents: i32,
) -> i32 {
    unsafe {
        let times = values(times, size(ntimes));
        let events = values_mut(events, size(nevents));
        (*subcell).track(&*particle, tmax, times, events) as i32
    }
}
