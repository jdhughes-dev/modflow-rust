//! Particle release scheduling (ParticleReleaseSchedule.f90).
//!
//! The release times in a time step come from the release settings of the
//! period, which release at the start of the step, and from the times
//! given explicitly. Times closer than the release time tolerance, or than
//! the precision of the times themselves, are merged into one.

pub mod ffi;

use crate::utilities::constants::{DONE, DSAME, DZERO};
use crate::utilities::math_util::is_close;

/// Relative tolerance for release time coincidence: release times within
/// about 100 ulps of each other can't be told apart.
pub const RELEASE_TIME_RTOL: f64 = DSAME;

/// Release times in the time step (advance). `tstep` is the start of the
/// step if the period settings release in it, `times` all the explicit
/// release times, and `selected` those in the step.
pub fn release_times(
    tstep: Option<f64>,
    times: &[f64],
    selected: &[f64],
    tolerance: f64,
) -> Vec<f64> {
    let mut out = Vec::new();
    let mut tprevious = -DONE;

    // the period-settings release, unless it coincides with an explicit
    // release time
    if let Some(t) = tstep {
        let mut found = false;
        for &ti in times {
            if is_close(ti, t, RELEASE_TIME_RTOL, tolerance) {
                found = true;
                break;
            }
        }
        if !found {
            out.push(t);
            tprevious = t;
        }
    }

    // explicit release times, merging coincident ones
    for &t in selected {
        if tprevious >= DZERO && is_close(tprevious, t, RELEASE_TIME_RTOL, tolerance) {
            continue;
        }
        out.push(t);
        tprevious = t;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merged_times() {
        // the step release coincides with an explicit time
        let times = [0.0, 1.0, 1.05, 2.0];
        assert_eq!(release_times(Some(1.0), &times, &times[1..3], 0.1), [1.0]);
        // no step release; nearby times merge to the first
        assert_eq!(release_times(None, &times, &times[1..], 0.1), [1.0, 2.0]);
        // a step release apart from the explicit times
        assert_eq!(
            release_times(Some(0.5), &times, &times[..1], 0.1),
            [0.5, 0.0]
        );
    }
}
