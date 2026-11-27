//! Structured grid (DIS) tracking method (MethodDis.f90).

pub mod ffi;

use crate::solution::particle_tracker::domain::cell_util::CellRect;
use crate::solution::particle_tracker::method::method_cell_ternary::PolyCell;
use crate::utilities::constants::{DONE, DZERO};

/// A structured grid cell of width `dx` (along a row) and `dy` (along a
/// column) as a rectangular cell, its origin at the first vertex; the
/// velocities of a dry cell are zero (load_cell).
pub fn load_cell(poly: &PolyCell, dx: f64, dy: f64, dry: bool) -> CellRect {
    let ff = poly.faceflow;
    let dz = poly.top - poly.bot;
    let mut c = CellRect {
        dx,
        dy,
        dz,
        sinrot: DZERO,
        cosrot: DONE,
        xorigin: poly.polyvert[0][0],
        yorigin: poly.polyvert[0][1],
        zorigin: poly.bot,
        ipvorigin: 1,
        ..Default::default()
    };

    let mut factor = DONE / poly.retfactor;
    factor /= poly.porosity;

    let areaz = dx * dy;
    let mut term = factor / areaz;
    c.vz1 = ff[5] * term;
    c.vz2 = -ff[6] * term;

    if dry {
        c.vz1 = DZERO;
        c.vz2 = DZERO;
        return c;
    }

    let areax = dy * dz;
    term = factor / areax;
    c.vx1 = ff[0] * term;
    c.vx2 = -ff[2] * term;

    let areay = dx * dz;
    term = factor / areay;
    c.vy1 = ff[3] * term;
    c.vy2 = -ff[1] * term;
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    // a 2 x 1 cell half saturated: flow in from the west and out the east
    // over the saturated thickness
    #[test]
    fn dis_cell() {
        let polyvert = [[0.0, 1.0], [2.0, 1.0], [2.0, 0.0], [0.0, 0.0], [0.0, 1.0]];
        let faceflow = [1.0, 0.0, -1.0, 0.0, 1.0, 0.0, 0.0];
        let poly = PolyCell {
            polyvert: &polyvert,
            top: 0.5,
            bot: 0.0,
            porosity: 0.25,
            retfactor: 1.0,
            faceflow: &faceflow,
        };
        let c = load_cell(&poly, 2.0, 1.0, false);
        assert_eq!((c.xorigin, c.yorigin, c.dz), (0.0, 1.0, 0.5));
        assert_eq!((c.vx1, c.vx2, c.vy1, c.vy2), (8.0, 8.0, 0.0, 0.0));
        let c = load_cell(&poly, 2.0, 1.0, true);
        assert_eq!((c.vx1, c.vx2, c.vz1, c.vz2), (0.0, 0.0, 0.0, 0.0));
    }
}
