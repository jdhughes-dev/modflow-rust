//! Vertex grid (DISV) tracking method (MethodDisv.f90).

pub mod ffi;

use crate::utilities::constants::{DONE, DZERO};

/// How a polygonal cell can be tracked.
#[derive(Debug, PartialEq)]
pub enum CellShape {
    Polygon,
    Rect,
    Quad,
}

/// Mark the 180-degree vertices of a polygon, closed with the first vertex
/// repeated, in `ispv180` (the first repeated at the end), and find whether
/// it is a rectangle, possibly with refined faces (load_cell_flags).
pub fn load_cell_flags(polyvert: &[[f64; 2]], ispv180: &mut [bool]) -> CellShape {
    let npolyverts = polyvert.len() - 1;
    let epsang = 1.0e-5;
    let mut num90 = 0;
    let mut num180 = 0;
    let mut offmid = false;
    for f in ispv180.iter_mut() {
        *f = false;
    }

    // assumes a polygon that does not intersect itself
    for m in 1..=npolyverts {
        let (m0, m2) = if m == 1 {
            (npolyverts, 2)
        } else if m == npolyverts {
            (npolyverts - 1, 1)
        } else {
            (m - 1, m + 1)
        };
        let [x0, y0] = polyvert[m0 - 1];
        let [x1, y1] = polyvert[m - 1];
        let [x2, y2] = polyvert[m2 - 1];
        let s0x = x0 - x1;
        let s0y = y0 - y1;
        let s0mag = (s0x * s0x + s0y * s0y).sqrt();
        let s2x = x2 - x1;
        let s2y = y2 - y1;
        let s2mag = (s2x * s2x + s2y * s2y).sqrt();
        let sinang = (s0x * s2y - s0y * s2x) / (s0mag * s2mag);
        let cosang = (DONE - sinang * sinang).abs().sqrt();
        if sinang.abs() < epsang {
            let dotprod = s0x * s2x + s0y * s2y;
            if dotprod < DZERO {
                num180 += 1;
                ispv180[m - 1] = true;
                if (s0mag - s2mag).abs() > epsang * (s0mag + s2mag) {
                    offmid = true;
                }
            }
        } else if cosang.abs() < epsang {
            num90 += 1;
        }
    }
    ispv180[npolyverts] = ispv180[0];

    // a quad cell's sides are each whole or divided once at the midpoint
    let mut adjacent180 = false;
    for m in 0..npolyverts {
        if ispv180[m] && ispv180[m + 1] {
            adjacent180 = true;
        }
    }
    if num90 != 4 {
        CellShape::Polygon
    } else if num180 == 0 {
        CellShape::Rect
    } else if !offmid && !adjacent180 {
        CellShape::Quad
    } else {
        CellShape::Polygon
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cell_shapes() {
        let square = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]];
        let mut f = [true; 5];
        assert_eq!(load_cell_flags(&square, &mut f), CellShape::Rect);
        assert_eq!(f, [false; 5]);

        let refined = [
            [0.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [1.0, 0.5],
            [1.0, 0.0],
            [0.0, 0.0],
        ];
        let mut f = [false; 6];
        assert_eq!(load_cell_flags(&refined, &mut f), CellShape::Quad);
        assert_eq!(f, [false, false, false, true, false, false]);

        // a side divided off its midpoint, or twice, is not quad-refined
        let offmid = [
            [0.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [1.0, 0.25],
            [1.0, 0.0],
            [0.0, 0.0],
        ];
        let mut f = [false; 6];
        assert_eq!(load_cell_flags(&offmid, &mut f), CellShape::Polygon);
        let twice = [
            [0.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0 / 3.0],
            [1.0, 1.0 / 3.0],
            [1.0, 0.0],
            [0.0, 0.0],
        ];
        let mut f = [false; 7];
        assert_eq!(load_cell_flags(&twice, &mut f), CellShape::Polygon);

        let triangle = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [0.0, 0.0]];
        let mut f = [false; 4];
        assert_eq!(load_cell_flags(&triangle, &mut f), CellShape::Polygon);
    }
}
