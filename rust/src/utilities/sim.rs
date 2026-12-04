//! Simulation convergence flags (converge_reset and converge_check of
//! Sim.f90). The messages are written by the Fortran.

pub mod ffi;

use crate::utilities::sim_variables::SimControl;

/// Start a time step, or a retry of it, as converged (converge_reset).
pub fn converge_reset(c: &mut SimControl) {
    c.isimcnvg = 1;
}

/// Count a time step that did not converge, and clear the failure if the
/// simulation continues after one; whether the simulation may go on
/// (converge_check). The caller writes the failure message when not.
pub fn converge_check(c: &mut SimControl) -> bool {
    if c.isimcnvg == 0 {
        c.numnoconverge += 1;
        if c.isimcontinue == 1 {
            c.isimcnvg = 1;
        }
    }
    c.isimcnvg != 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failure_stops_the_simulation_unless_it_continues() {
        let mut c = SimControl::default();
        converge_reset(&mut c);
        assert!(converge_check(&mut c));
        assert_eq!(c.numnoconverge, 0);
        c.isimcnvg = 0;
        assert!(!converge_check(&mut c));
        assert_eq!(c.numnoconverge, 1);
        c.isimcontinue = 1;
        assert!(converge_check(&mut c));
        assert_eq!((c.numnoconverge, c.isimcnvg), (2, 1));
    }
}
