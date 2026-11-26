//! Pollock's method in a quad-refined rectangular cell
//! (MethodCellPollockQuad.f90).
//!
//! A rectangular cell with a refined neighbor on a face is divided into
//! four subcells, numbered clockwise from the upper right, so the flow
//! across each half face can be given to the subcell on it. Each subcell
//! is tracked by Pollock's method.

pub mod ffi;

use super::method_subcell_pollock::SubcellRect;
use crate::utilities::constants::{DONE, DZERO};

/// A quad-refined cell in cell coordinates (CellRectQuadType).
#[repr(C)]
pub struct QuadCell {
    pub dx: f64,
    pub dy: f64,
    pub top: f64,
    pub bot: f64,
    pub porosity: f64,
    pub retfactor: f64,
    /// flows across the internal subcell faces; the fifth repeats the first
    pub qintl: [f64; 5],
    /// flows across the two external faces of each subcell
    pub qextl1: [f64; 4],
    pub qextl2: [f64; 4],
    /// flows into the cell across the bottom and top
    pub qbot: f64,
    pub qtop: f64,
}

/// A subcell and its origin in cell coordinates.
#[repr(C)]
pub struct QuadSubcell {
    pub rect: SubcellRect,
    pub xorigin: f64,
    pub yorigin: f64,
}

impl QuadCell {
    /// The subcell (1 to 4) holding (x, y), in cell coordinates
    /// (load_subcell).
    pub fn find_subcell(&self, x: f64, y: f64) -> i32 {
        let dxprel = x / self.dx;
        let dyprel = y / self.dy;
        if dyprel >= 5.0e-1 {
            if dxprel <= 5.0e-1 { 4 } else { 1 }
        } else if dxprel <= 5.0e-1 {
            3
        } else {
            2
        }
    }

    /// Size, origin, and face velocities of subcell `isc` (1 to 4)
    /// (load_subcell).
    pub fn subcell(&self, isc: i32) -> QuadSubcell {
        let mut factor = DONE / self.retfactor;
        factor /= self.porosity;
        let dx = 5.0e-1 * self.dx;
        let dy = 5.0e-1 * self.dy;
        let dz = self.top - self.bot;
        let areax = dy * dz;
        let areay = dx * dz;
        let areaz = dx * dy;
        let i = isc as usize - 1;
        let qintl1 = self.qintl[i];
        let qintl2 = self.qintl[i + 1];
        let qextl1 = self.qextl1[i];
        let qextl2 = self.qextl2[i];

        let tx = factor / areax;
        let ty = factor / areay;
        let (xorigin, yorigin, vx1, vx2, vy1, vy2) = match isc {
            1 => (
                dx,
                dy,
                qintl1 * tx,
                -qextl2 * tx,
                -qintl2 * ty,
                -qextl1 * ty,
            ),
            2 => (
                dx,
                DZERO,
                -qintl2 * tx,
                -qextl1 * tx,
                qextl2 * ty,
                -qintl1 * ty,
            ),
            3 => (
                DZERO,
                DZERO,
                qextl2 * tx,
                -qintl1 * tx,
                qextl1 * ty,
                qintl2 * ty,
            ),
            4 => (
                DZERO,
                dy,
                qextl1 * tx,
                qintl2 * tx,
                qintl1 * ty,
                -qextl2 * ty,
            ),
            _ => panic!("programmer error, invalid subcell {isc}"),
        };
        let tz = factor / areaz;
        QuadSubcell {
            rect: SubcellRect {
                dx,
                dy,
                dz,
                vx1,
                vx2,
                vy1,
                vy2,
                vz1: 2.5e-1 * self.qbot * tz,
                vz2: -2.5e-1 * self.qtop * tz,
            },
            xorigin,
            yorigin,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subcells_are_numbered_clockwise_from_the_upper_right() {
        let c = QuadCell {
            dx: 2.0,
            dy: 2.0,
            top: 1.0,
            bot: 0.0,
            porosity: 0.25,
            retfactor: 1.0,
            qintl: [1.0, 2.0, 3.0, 4.0, 1.0],
            qextl1: [0.0; 4],
            qextl2: [0.0; 4],
            qbot: 0.0,
            qtop: 0.0,
        };
        assert_eq!(c.find_subcell(1.5, 1.5), 1);
        assert_eq!(c.find_subcell(1.5, 0.5), 2);
        assert_eq!(c.find_subcell(0.5, 0.5), 3);
        assert_eq!(c.find_subcell(0.5, 1.5), 4);
        let s = c.subcell(1);
        assert_eq!((s.xorigin, s.yorigin, s.rect.dx), (1.0, 1.0, 1.0));
        // flow per unit area over porosity
        assert_eq!((s.rect.vx1, s.rect.vy1), (4.0, -8.0));
    }
}
