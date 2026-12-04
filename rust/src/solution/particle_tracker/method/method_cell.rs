//! Cell-level tracking method decisions (MethodCell.f90).

pub mod ffi;

use crate::utilities::constants::{DSAME, DZERO};
use crate::utilities::math_util::is_close;

/// Particle status: terminated in a weak sink cell.
pub const TERM_WEAKSINK: i32 = 3;
/// Particle status: terminated in a cell with no exit face.
pub const TERM_NO_EXITS: i32 = 5;
/// Particle status: terminated in a cell with a stop zone number.
pub const TERM_STOPZONE: i32 = 6;
/// Particle status: terminated in an inactive cell.
pub const TERM_INACTIVE: i32 = 7;

/// Cell saturation status of a dry cell.
pub const SATURATION_DRY: i32 = 0;

/// Keep tracking.
pub const ASSESS_TRACK: i32 = 0;
/// Drop the particle to the water table, then keep tracking.
pub const ASSESS_DROP: i32 = 1;
/// Keep the particle in place until the end of the time step.
pub const ASSESS_STAY: i32 = 2;
/// Keep the particle in place, and terminate it at the end of the
/// simulation.
pub const ASSESS_STAY_TERMINATE: i32 = 3;

/// The cell and particle properties the assessment reads.
pub struct CellState {
    pub isatstat: i32,
    pub top: f64,
    pub inoexitface: i32,
    pub izone: i32,
    pub iweaksink: i32,
    /// particle elevation
    pub z: f64,
    pub istopzone: i32,
    pub istopweaksink: i32,
    pub idrymeth: i32,
    /// the method passes the particle to the cell bottom
    pub passtobottom: bool,
}

/// What happens to a particle entering a cell, in order: a weak sink event
/// if `weaksink`, the action (`ASSESS_*`), then termination with `status`
/// if it is nonzero (assess).
#[derive(Debug, PartialEq)]
pub struct Assessment {
    pub weaksink: bool,
    pub action: i32,
    pub status: i32,
}

/// Decide whether a particle entering a cell is terminated, dropped to the
/// water table, or kept in place, and whether it leaves a weak sink
/// (assess).
pub fn assess(c: &CellState) -> Assessment {
    let dry_cell = c.isatstat == SATURATION_DRY;
    // a particle slightly above the saturated top due to numerical error
    // is wet
    let dry_particle = c.z > c.top && !is_close(c.z, c.top, DSAME, DZERO);
    let mut no_exit_face = c.inoexitface > 0;
    let stop_zone = c.izone > 0 && c.istopzone == c.izone;
    let weak_sink = c.iweaksink > 0;
    let mut a = Assessment {
        weaksink: false,
        action: ASSESS_TRACK,
        status: 0,
    };

    if stop_zone {
        a.status = TERM_STOPZONE;
        return a;
    }
    if no_exit_face && !dry_cell {
        a.status = TERM_NO_EXITS;
        return a;
    }
    if weak_sink {
        if c.istopweaksink > 0 {
            a.status = TERM_WEAKSINK;
            return a;
        }
        a.weaksink = true;
    }

    if dry_cell {
        match c.idrymeth {
            // drop to the cell bottom, done by the pass-to-bottom method
            0 => no_exit_face = false,
            1 => {
                a.status = TERM_INACTIVE;
                return a;
            }
            2 => {
                a.action = ASSESS_STAY_TERMINATE;
                no_exit_face = false;
            }
            _ => {}
        }
    } else if dry_particle && !c.passtobottom {
        match c.idrymeth {
            0 => a.action = ASSESS_DROP,
            1 => {
                a.status = TERM_INACTIVE;
                return a;
            }
            2 => {
                a.action = ASSESS_STAY;
                no_exit_face = false;
            }
            _ => {}
        }
    }

    if no_exit_face {
        a.status = TERM_NO_EXITS;
    }
    a
}

/// Cell face of a boundary number: the top and bottom faces, numbered after
/// the `npolyverts` lateral faces and their wraparound, are moved to the
/// end of the `max_faces` faces (iboundary_to_icellface).
pub fn iboundary_to_icellface(iboundary: i32, npolyverts: i32, max_faces: i32) -> i32 {
    let nfaces = npolyverts + 2;
    if iboundary >= nfaces {
        iboundary + (max_faces - nfaces) - 1
    } else {
        iboundary
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wet() -> CellState {
        CellState {
            isatstat: 2,
            top: 10.0,
            inoexitface: 0,
            izone: 0,
            iweaksink: 0,
            z: 5.0,
            istopzone: 0,
            istopweaksink: 0,
            idrymeth: 0,
            passtobottom: false,
        }
    }

    #[test]
    fn decisions() {
        let a = |weaksink, action, status| Assessment {
            weaksink,
            action,
            status,
        };
        assert_eq!(assess(&wet()), a(false, ASSESS_TRACK, 0));
        let c = CellState {
            izone: 2,
            istopzone: 2,
            inoexitface: 1,
            ..wet()
        };
        assert_eq!(assess(&c), a(false, ASSESS_TRACK, TERM_STOPZONE));
        let c = CellState {
            iweaksink: 1,
            z: 11.0,
            idrymeth: 2,
            ..wet()
        };
        assert_eq!(assess(&c), a(true, ASSESS_STAY, 0));
        let c = CellState {
            z: 11.0,
            passtobottom: true,
            ..wet()
        };
        assert_eq!(assess(&c), a(false, ASSESS_TRACK, 0));
        let c = CellState {
            isatstat: SATURATION_DRY,
            inoexitface: 1,
            idrymeth: 2,
            ..wet()
        };
        assert_eq!(assess(&c), a(false, ASSESS_STAY_TERMINATE, 0));
        let c = CellState {
            isatstat: SATURATION_DRY,
            inoexitface: 1,
            idrymeth: 3,
            ..wet()
        };
        assert_eq!(assess(&c), a(false, ASSESS_TRACK, TERM_NO_EXITS));
    }

    #[test]
    fn cell_faces() {
        // four lateral faces, wraparound 5, bottom 6, top 7, of 8 faces
        assert_eq!(iboundary_to_icellface(4, 4, 8), 4);
        assert_eq!(iboundary_to_icellface(6, 4, 8), 7);
        assert_eq!(iboundary_to_icellface(7, 4, 8), 8);
    }
}
