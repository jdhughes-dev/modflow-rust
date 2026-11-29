//! Particle release point package (prt-prp.f90): where and when particles
//! are released, and when they stop.

pub mod ffi;

use crate::utilities::constants::{DEM7, DZERO};
use crate::utilities::geom_util::point_in_polygon;
use crate::utilities::math_util::arange;

/// Whether a release point (x, y) is in the cell polygon `poly`, within a
/// tolerance scaled to the cell's extent so points on or very near an edge
/// are accepted despite inexact coordinates (validate_release_point).
pub fn release_point_in_cell(x: f64, y: f64, poly: &[[f64; 2]]) -> bool {
    let (mut xmin, mut xmax) = (poly[0][0], poly[0][0]);
    let (mut ymin, mut ymax) = (poly[0][1], poly[0][1]);
    for &[px, py] in poly {
        if px < xmin {
            xmin = px;
        }
        if px > xmax {
            xmax = px;
        }
        if py < ymin {
            ymin = py;
        }
        if py > ymax {
            ymax = py;
        }
    }
    let dx = xmax - xmin;
    let dy = ymax - ymin;
    let cellsize = if dy > dx { dy } else { dx };
    let tol = cellsize * cellsize * DEM7;
    point_in_polygon(x, y, poly, tol)
}

/// Release elevation in a cell with top `top`, bottom `bot`, and saturation
/// `sat`: the water table if the particle was draped down to the cell, the
/// fraction `z` of the saturated thickness above the bottom for a local z,
/// and `z` otherwise (initialize_particle).
pub fn release_z(z: f64, draped: bool, localz: bool, top: f64, bot: f64, sat: f64) -> f64 {
    if draped {
        bot + sat * (top - bot)
    } else if localz {
        bot + z * sat * (top - bot)
    } else {
        z
    }
}

/// Stop time of a particle released at `trelease`: the earlier of the stop
/// time and the end of the stop travel time, if one is set
/// (initialize_particle).
pub fn stop_time(trelease: f64, stoptime: f64, stoptraveltime: f64) -> f64 {
    if stoptraveltime == f64::MAX {
        return stoptime;
    }
    let mut tstop = trelease + stoptraveltime;
    if stoptime < tstop {
        tstop = stoptime;
    }
    tstop
}

/// Release times every `rtfreq` from 0 up to the end of the simulation
/// (prp_load_releasetimefrequency).
pub fn frequency_times(rtfreq: f64, totalsimtime: f64) -> Vec<f64> {
    arange(DZERO, totalsimtime, rtfreq)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn release_point() {
        let square = [[0.0, 0.0], [0.0, 10.0], [10.0, 10.0], [10.0, 0.0]];
        assert!(release_point_in_cell(5.0, 5.0, &square));
        // on an edge, and just outside it within the tolerance
        assert!(release_point_in_cell(10.0, 5.0, &square));
        assert!(release_point_in_cell(10.0 + 1.0e-7, 5.0, &square));
        assert!(!release_point_in_cell(10.1, 5.0, &square));
    }

    #[test]
    fn release_elevation_and_stop() {
        assert_eq!(release_z(0.5, false, true, 10.0, 0.0, 0.5), 2.5);
        assert_eq!(release_z(0.5, true, true, 10.0, 0.0, 0.5), 5.0);
        assert_eq!(release_z(3.0, false, false, 10.0, 0.0, 0.5), 3.0);
        assert_eq!(stop_time(1.0, 100.0, f64::MAX), 100.0);
        assert_eq!(stop_time(1.0, 100.0, 5.0), 6.0);
        assert_eq!(stop_time(1.0, 4.0, 5.0), 4.0);
        assert_eq!(frequency_times(2.5, 10.0), [0.0, 2.5, 5.0, 7.5]);
    }
}
