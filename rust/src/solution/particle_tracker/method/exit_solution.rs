//! Domain exit solutions (ExitSolution.f90).

/// exit found using velocity interpolation
pub const OK_EXIT: i32 = 0;
/// exit found, constant velocity
pub const OK_EXIT_CONSTANT: i32 = 1;
/// no exit, zero velocity
pub const NO_EXIT_STATIONARY: i32 = 2;
/// no exit, no outflow
pub const NO_EXIT_NO_OUTFLOW: i32 = 3;

/// Exit of a domain in one direction with a linear velocity
/// (LinearExitSolutionType).
#[derive(Clone, Copy)]
pub struct LinearExit {
    pub status: i32,
    /// face the particle exits through, 0 if none
    pub iboundary: i32,
    /// time to exit
    pub dt: f64,
    /// particle velocity and the velocity gradient
    pub v: f64,
    pub dvdx: f64,
}
