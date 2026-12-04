//! Simulation variables shared with the Fortran (SimVariables.f90).
//!
//! Only the convergence and retry state is here: the Fortran module holds
//! one `SimControl`, whose fields its variables of the same names point to,
//! so the packages that read them are unchanged.

/// Convergence and retry state of the simulation (SimControlType).
#[repr(C)]
#[derive(Debug, Default, Clone, PartialEq)]
pub struct SimControl {
    /// 1 if all objects converged this time step, 0 otherwise
    pub isimcnvg: i32,
    /// 1 to continue the simulation after a convergence failure
    pub isimcontinue: i32,
    /// number of time steps that did not converge
    pub numnoconverge: i32,
    /// 1 if the last try of the time step failed
    pub last_step_failed: i32,
    /// number of the current retry of the time step, 0 for the first try
    pub failed_step_retry: i32,
}
