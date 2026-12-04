//! Control of a time step of the simulation (mf6core.f90).
//!
//! The Fortran calls the models, exchanges, and solutions at each stage;
//! Rust decides when: here, whether a time step whose solution failed is
//! tried again with a shorter step. The length of the retried step comes
//! from adaptive time stepping (`timing::ats`).

pub mod ffi;

use crate::utilities::sim::converge_reset;
use crate::utilities::sim_variables::SimControl;

/// Start the first try of a time step (Mf6DoTimestep).
pub fn begin_timestep(c: &mut SimControl) {
    c.failed_step_retry = 0;
}

/// After a try of the time step: whether to try again, given whether
/// adaptive time stepping is finished trying. A retry starts converged and
/// is counted (Mf6DoTimestep and sim_step_retry).
pub fn retry_timestep(c: &mut SimControl, finished_trying: bool) -> bool {
    if finished_trying {
        return false;
    }
    converge_reset(c);
    c.failed_step_retry += 1;
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failed_tries_are_counted_until_finished() {
        let mut c = SimControl {
            failed_step_retry: 3,
            ..Default::default()
        };
        begin_timestep(&mut c);
        assert_eq!(c.failed_step_retry, 0);
        c.isimcnvg = 0;
        assert!(retry_timestep(&mut c, false));
        assert_eq!((c.failed_step_retry, c.isimcnvg), (1, 1));
        c.isimcnvg = 0;
        assert!(!retry_timestep(&mut c, true));
        assert_eq!((c.failed_step_retry, c.isimcnvg), (1, 0));
    }
}
