//! Constants from ConstantsModule.

pub const DZERO: f64 = 0.0;
pub const DHALF: f64 = 0.5;
pub const DONE: f64 = 1.0;
/// 1/3
pub const DONETHIRD: f64 = 1.0 / 3.0;
pub const DP6: f64 = 0.6;
/// 2/3
pub const DTWOTHIRDS: f64 = 2.0 / 3.0;
pub const DP9: f64 = 0.9;
pub const DP99: f64 = 0.99;
pub const D1P1: f64 = 1.1;
pub const DTWO: f64 = 2.0;
/// 5/3
pub const DFIVETHIRDS: f64 = 5.0 / 3.0;
pub const DTHREE: f64 = 3.0;
pub const DFOUR: f64 = 4.0;
pub const DSIX: f64 = 6.0;
pub const DTEN: f64 = 10.0;
pub const DSIXTY: f64 = 60.0;
pub const DHUNDRED: f64 = 100.0;
/// 4 atan(1)
pub const DPI: f64 = std::f64::consts::PI;
pub const DTWOPI: f64 = 2.0 * std::f64::consts::PI;
pub const DPIO180: f64 = std::f64::consts::FRAC_PI_4 / 45.0;
/// Euler's constant (std::f64::consts::EULER_GAMMA is not stable)
#[allow(clippy::approx_constant)]
pub const DEULER: f64 = 0.577_215_664_901_532_9;
pub const DQUARTER: f64 = 0.25;
pub const DP7: f64 = 0.7;
pub const DEIGHT: f64 = 8.0;
/// seconds per hour, hours per day, days per year, seconds per day, and
/// seconds per year (tdis)
pub const DSECPERHR: f64 = 3.6e3;
pub const DHRPERDAY: f64 = 2.4e1;
pub const DDYPERYR: f64 = 3.6525e2;
pub const DSECPERDY: f64 = 8.64e4;
pub const DSECPERYR: f64 = 3.1557600e7;
pub const DEM2: f64 = 1.0e-2;
pub const DEM3: f64 = 1.0e-3;
pub const DEM4: f64 = 1.0e-4;
pub const DEM5: f64 = 1.0e-5;
pub const DEM6: f64 = 1.0e-6;
pub const DEM7: f64 = 1.0e-7;
pub const DEM8: f64 = 1.0e-8;
pub const DEM9: f64 = 1.0e-9;
pub const DEM10: f64 = 1.0e-10;
pub const DEM12: f64 = 1.0e-12;
pub const DEM14: f64 = 1.0e-14;
pub const DEM15: f64 = 1.0e-15;
pub const DEM20: f64 = 1.0e-20;
pub const DEM30: f64 = 1.0e-30;
pub const DEP3: f64 = 1.0e3;
pub const DEP20: f64 = 1.0e20;
/// machine precision, EPSILON(1.0_DP)
pub const DPREC: f64 = f64::EPSILON;
/// values closer than this, relative to their size, are the same
pub const DSAME: f64 = 100.0 * DPREC;
/// value stored where input was not given
pub const DNODATA: f64 = 3.0e30;
/// value of a cell or reach with no flow
pub const DHNOFLO: f64 = 1.0e30;
/// value of a dry cell
pub const DHDRY: f64 = -1.0e30;
/// ratios of two conductivities between which their log mean is the
/// arithmetic mean
pub const DLNLOW: f64 = 0.995;
pub const DLNHIGH: f64 = 1.005;

/// cell status of a cell under a wet lake
pub const IWETLAKE: i32 = 10000;

/// connection types (ihc)
pub const C3D_VERTICAL: i32 = 0;
pub const C3D_HORIZONTAL: i32 = 1;
pub const C3D_STAGGERED: i32 = 2;
/// gravitational acceleration (m/s^2)
pub const DGRAVITY: f64 = 9.80665;
/// weir coefficient in SI units
pub const DCD: f64 = 0.61;

/// Discretization types.
pub const DIS: i32 = 1;
pub const DISV: i32 = 2;
pub const DISU: i32 = 3;
pub const DISV1D: i32 = 102;
pub const DIS2D: i32 = 201;
pub const DISV2D: i32 = 202;
