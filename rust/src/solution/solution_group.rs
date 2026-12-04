//! Picard iterations of a solution group (sgp_ca of SolutionGroup.f90).
//!
//! The Fortran solves each solution of the group in turn; Rust decides
//! whether to start another Picard iteration, whether the converged
//! group is solved once more to write its output, and whether the time
//! step failed.

pub mod ffi;

use crate::utilities::sim_variables::SimControl;

/// Picard iterations of a solution group in one time step.
#[repr(C)]
#[derive(Debug, Default, Clone, PartialEq)]
pub struct PicardLoop {
    /// maximum number of Picard iterations
    pub mxiter: i32,
    /// current Picard iteration, starting at 1
    pub kpicard: i32,
    /// 1 if every solution converged in the last iteration
    pub isgcnvg: i32,
}

impl PicardLoop {
    /// Start the iterations of a time step; whether the output of the
    /// solutions is suppressed while iterating.
    pub fn begin(&mut self, c: &mut SimControl, mxiter: i32) -> bool {
        c.last_step_failed = 0;
        self.mxiter = mxiter;
        self.kpicard = 0;
        self.isgcnvg = 0;
        mxiter > 1
    }

    /// Whether to start another iteration; the solutions of an iteration
    /// clear `isgcnvg` when they do not converge.
    pub fn next_iteration(&mut self) -> bool {
        if self.kpicard > 0 && self.isgcnvg == 1 {
            return false;
        }
        if self.kpicard >= self.mxiter {
            return false;
        }
        self.kpicard += 1;
        self.isgcnvg = 1;
        true
    }

    /// End the iterations: whether a converged group is solved once more
    /// with output, as it is coupled by Picard iterations. A group that did
    /// not converge fails the time step.
    pub fn finish(&self, c: &mut SimControl) -> bool {
        if self.isgcnvg == 1 {
            return self.mxiter > 1;
        }
        c.isimcnvg = 0;
        c.last_step_failed = 1;
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iterates_until_converged() {
        let mut c = SimControl {
            last_step_failed: 1,
            isimcnvg: 1,
            ..Default::default()
        };
        let mut p = PicardLoop::default();
        assert!(p.begin(&mut c, 3));
        assert_eq!(c.last_step_failed, 0);
        assert!(p.next_iteration());
        p.isgcnvg = 0;
        assert!(p.next_iteration());
        assert_eq!(p.kpicard, 2);
        assert!(!p.next_iteration());
        assert!(p.finish(&mut c));
        assert_eq!((c.isimcnvg, c.last_step_failed), (1, 0));
    }

    #[test]
    fn fails_after_the_last_iteration() {
        let mut c = SimControl {
            isimcnvg: 1,
            ..Default::default()
        };
        let mut p = PicardLoop::default();
        assert!(!p.begin(&mut c, 1));
        assert!(p.next_iteration());
        p.isgcnvg = 0;
        assert!(!p.next_iteration());
        assert!(!p.finish(&mut c));
        assert_eq!((c.isimcnvg, c.last_step_failed), (0, 1));
    }

    #[test]
    fn single_iteration_is_not_repeated() {
        let mut c = SimControl::default();
        let mut p = PicardLoop::default();
        p.begin(&mut c, 1);
        assert!(p.next_iteration());
        assert!(!p.next_iteration());
        assert!(!p.finish(&mut c));
        assert_eq!(c.last_step_failed, 0);
    }
}
