//! Geometry of cells defined by vertices (DisvGeom.f90).
//!
//! Vertex lists are the 1-based vertex numbers of a cell in clockwise order,
//! closed by repeating the first; `vertices` holds the x and y of each.

use crate::utilities::constants::{DHALF, DONE, DPI, DTWO, DZERO};

/// The two vertices of an edge that two cells share, or none. Cell 1 is
/// searched forward and cell 2 backward, since a clockwise edge of one is
/// counterclockwise in the other.
pub fn shared_edge(ivlist1: &[i32], ivlist2: &[i32]) -> Option<(usize, usize)> {
    let nv2 = ivlist2.len();
    for il1 in 0..ivlist1.len().saturating_sub(1) {
        for il2 in (1..nv2).rev() {
            if ivlist1[il1] == ivlist2[il2] && ivlist1[il1 + 1] == ivlist2[il2 - 1] {
                return Some((ivlist1[il1] as usize - 1, ivlist1[il1 + 1] as usize - 1));
            }
        }
    }
    None
}

/// Twice the signed area of a cell from its vertex list, by the shoelace
/// formula relative to its first vertex, positive when counterclockwise.
fn shoelace(ivlist: &[i32], vertices: &[[f64; 2]]) -> f64 {
    let nvert = ivlist.len();
    let v = |i: usize| vertices[ivlist[i] as usize - 1];
    let [x1, y1] = v(0);
    let mut area = DZERO;
    for i in 0..nvert {
        let x = v(i)[0];
        let y = if i + 1 < nvert { v(i + 1)[1] } else { v(0)[1] };
        area += (x - x1) * (y - y1);
    }
    for i in 0..nvert {
        let y = v(i)[1];
        let x = if i + 1 < nvert { v(i + 1)[0] } else { v(0)[0] };
        area -= (x - x1) * (y - y1);
    }
    area
}

/// Area of a cell (get_area).
pub fn cell_area(ivlist: &[i32], vertices: &[[f64; 2]]) -> f64 {
    shoelace(ivlist, vertices).abs() * DHALF
}

/// Signed area of a cell, negative when its vertices are counterclockwise
/// (get_cell2d_area).
pub fn signed_cell_area(ivlist: &[i32], vertices: &[[f64; 2]]) -> f64 {
    -DONE * shoelace(ivlist, vertices) * DHALF
}

/// Angle of the outward normal of the edge from (x1, y1) to (x2, y2) with
/// the x axis, from 0 to 2 pi, for clockwise vertices.
pub fn anglex(x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    let dx = x2 - x1;
    let dy = y2 - y1;
    let ax = dx.atan2(-dy);
    if ax < DZERO { DTWO * DPI + ax } else { ax }
}

/// Distance between two points.
pub fn distance(x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    let dx = x1 - x2;
    let dy = y1 - y2;
    (dx * dx + dy * dy).sqrt()
}

/// Distance from (x0, y0) to the line through (x1, y1) and (x2, y2).
pub fn distance_normal(x0: f64, y0: f64, x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    let d = ((x2 - x1) * (y1 - y0) - (x1 - x0) * (y2 - y1)).abs();
    d / distance(x1, y1, x2, y2)
}

/// Unit vector from point 0 to point 1 and the distance between them.
pub fn line_unit_vector(p0: [f64; 3], p1: [f64; 3]) -> ([f64; 3], f64) {
    let dx = p1[0] - p0[0];
    let dy = p1[1] - p0[1];
    let dz = p1[2] - p0[2];
    let vmag = (dx * dx + dy * dy + dz * dz).sqrt();
    ([dx / vmag, dy / vmag, dz / vmag], vmag)
}

/// Properties of a connection between two cells of a vertex grid.
pub struct ConnectionProps {
    pub ihc: i32,
    pub hwva: f64,
    pub cl1: f64,
    pub cl2: f64,
    pub anglex: f64,
}

/// A cell of a vertex grid: its cell number in the layer (0-based), and
/// its top and bottom.
#[derive(Clone, Copy)]
pub struct Cell {
    pub j: usize,
    pub top: f64,
    pub bot: f64,
}

/// Vertices and cell centers of a vertex grid.
pub struct Layout<'a> {
    pub iavert: &'a [i32],
    pub javert: &'a [i32],
    pub vertices: &'a [[f64; 2]],
    pub cellxy: &'a [[f64; 2]],
}

impl Layout<'_> {
    /// Vertex list of cell j (0-based).
    pub fn verts(&self, j: usize) -> &[i32] {
        let start = self.iavert[j] as usize - 1;
        let stop = self.iavert[j + 1] as usize - 1;
        &self.javert[start..stop]
    }

    /// Whether two cells share an edge.
    pub fn shares_edge(&self, j1: usize, j2: usize) -> bool {
        shared_edge(self.verts(j1), self.verts(j2)).is_some()
    }

    /// Connection properties from cell 1 to cell 2 (cprops).
    pub fn cprops(&self, c1: Cell, c2: Cell) -> ConnectionProps {
        if c1.j == c2.j {
            return ConnectionProps {
                ihc: 0,
                hwva: cell_area(self.verts(c1.j), self.vertices),
                cl1: DHALF * (c1.top - c1.bot),
                cl2: DHALF * (c2.top - c2.bot),
                anglex: DZERO,
            };
        }
        let Some((iv1, iv2)) = shared_edge(self.verts(c1.j), self.verts(c2.j)) else {
            return ConnectionProps {
                ihc: 1,
                hwva: DZERO,
                cl1: DONE,
                cl2: DONE,
                anglex: DZERO,
            };
        };
        let [x1, y1] = self.vertices[iv1];
        let [x2, y2] = self.vertices[iv2];
        let [xa, ya] = self.cellxy[c1.j];
        let [xb, yb] = self.cellxy[c2.j];
        ConnectionProps {
            ihc: 1,
            hwva: distance(x1, y1, x2, y2),
            cl1: distance_normal(xa, ya, x1, y1, x2, y2),
            cl2: distance_normal(xb, yb, x1, y1, x2, y2),
            anglex: anglex(x1, y1, x2, y2),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // two unit squares side by side, clockwise from the lower left
    const VERTICES: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [0.0, 1.0],
        [1.0, 1.0],
        [1.0, 0.0],
        [2.0, 1.0],
        [2.0, 0.0],
    ];
    const IAVERT: [i32; 3] = [1, 6, 11];
    const JAVERT: [i32; 10] = [1, 2, 3, 4, 1, 4, 3, 5, 6, 4];
    const CELLXY: [[f64; 2]; 2] = [[0.5, 0.5], [1.5, 0.5]];

    #[test]
    fn neighbors_share_the_edge_between_them() {
        let g = Layout {
            iavert: &IAVERT,
            javert: &JAVERT,
            vertices: &VERTICES,
            cellxy: &CELLXY,
        };
        assert_eq!(cell_area(g.verts(0), &VERTICES), 1.0);
        assert_eq!(signed_cell_area(g.verts(0), &VERTICES), 1.0);
        let c1 = Cell {
            j: 0,
            top: 1.0,
            bot: 0.0,
        };
        let c2 = Cell { j: 1, ..c1 };
        let p = g.cprops(c1, c2);
        assert_eq!(
            (p.ihc, p.hwva, p.cl1, p.cl2, p.anglex),
            (1, 1.0, 0.5, 0.5, 0.0)
        );
        let p = g.cprops(c2, c1);
        assert_eq!(p.anglex, DPI);
    }
}
