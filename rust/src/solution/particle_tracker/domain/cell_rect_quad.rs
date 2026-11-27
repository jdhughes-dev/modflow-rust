//! A rectangular cell with refined faces (CellRectQuad.f90).
//!
//! The cell is a polygon with a vertex at the middle of each face shared
//! with refined neighbors, so it is a rectangle with 180-degree vertices.

use crate::utilities::constants::DZERO;

/// Next rectangle vertex, clockwise (1-based).
const IRVNXT: [usize; 4] = [2, 3, 4, 1];

/// A quad-refined cell in cell coordinates (CellRectQuadType).
#[repr(C)]
#[derive(Default)]
pub struct CellRectQuad {
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    /// sine and cosine of the rotation of the local x axis
    pub sinrot: f64,
    pub cosrot: f64,
    /// model coordinates of the local origin
    pub xorigin: f64,
    pub yorigin: f64,
    pub zorigin: f64,
    /// flows across the two external faces of each subcell
    pub qextl1: [f64; 4],
    pub qextl2: [f64; 4],
    /// flows across the internal subcell faces; the fifth repeats the first
    pub qintl: [f64; 5],
    /// flow across each rectangle face, or across its two halves
    pub rectflow: [[f64; 2]; 4],
    /// polygon vertex (1-based) of each rectangle vertex; the fifth
    /// repeats the first
    pub irectvert: [i32; 5],
    /// polygon vertices (1-based) starting each rectangle face and its
    /// second half, 0 if the face is not refined
    pub ipv4irv: [[i32; 2]; 4],
    /// rectangle vertex (1-based) at the local origin
    pub irvorigin: i32,
}

impl CellRectQuad {
    /// Load the rectangle vertices and face flows from the polygon
    /// (load_rect_verts_flows).
    pub fn load_rect_verts_flows(&mut self, ispv180: &[bool], faceflow: &[f64]) {
        let mut n = 0;
        let mut istart180 = false;
        for m in 1..=ispv180.len() {
            if !ispv180[m - 1] {
                n += 1;
                self.irectvert[n - 1] = m as i32;
                self.ipv4irv[n - 1] = [m as i32, 0];
                self.rectflow[n - 1] = [faceflow[m - 1], DZERO];
            } else if n != 0 {
                self.ipv4irv[n - 1][1] = m as i32;
                self.rectflow[n - 1][1] = faceflow[m - 1];
            } else {
                istart180 = true;
            }
        }
        if istart180 {
            self.ipv4irv[3][1] = 1;
            self.rectflow[3][1] = faceflow[0];
        }
        self.irectvert[4] = self.irectvert[0];
    }

    /// Model coordinates of rectangle vertex `irv` (1-based).
    fn vert(&self, polyvert: &[[f64; 2]], irv: usize) -> [f64; 2] {
        polyvert[self.irectvert[irv - 1] as usize - 1]
    }

    /// The southwest rectangle vertex (1 to 4) (get_rect_ivert_sw).
    pub fn rect_ivert_sw(&self, polyvert: &[[f64; 2]]) -> i32 {
        // the vertex after an edge over which x decreases (clockwise) and
        // before one over which x does not increase, or after an edge over
        // which y does not decrease and before one over which y increases
        let mut irv1 = 1;
        for irv4 in 1..=4 {
            irv1 = IRVNXT[irv4 - 1];
            let [x4, y4] = self.vert(polyvert, irv4);
            let [x1, y1] = self.vert(polyvert, irv1);
            let irv2 = IRVNXT[irv1 - 1];
            if x1 < x4 {
                if self.vert(polyvert, irv2)[0] <= x1 {
                    return irv1 as i32;
                }
            } else if y1 >= y4 && self.vert(polyvert, irv2)[1] > y1 {
                return irv1 as i32;
            }
        }
        irv1 as i32
    }

    /// Dimensions and rotation of the rectangle about the origin vertex
    /// (get_rect_dim_rot).
    pub fn rect_dim_rot(&mut self, polyvert: &[[f64; 2]], top: f64, bot: f64) {
        let irv1 = self.irvorigin as usize;
        let irv2 = IRVNXT[irv1 - 1];
        let irv4 = IRVNXT[IRVNXT[irv2 - 1] - 1];
        let [x1, y1] = self.vert(polyvert, irv1);
        let [x2, y2] = self.vert(polyvert, irv2);
        let [x4, y4] = self.vert(polyvert, irv4);
        self.xorigin = x1;
        self.yorigin = y1;
        self.zorigin = bot;
        let dx2 = x2 - self.xorigin;
        let dy2 = y2 - self.yorigin;
        let dx4 = x4 - self.xorigin;
        let dy4 = y4 - self.yorigin;
        self.dx = (dx4 * dx4 + dy4 * dy4).sqrt();
        self.dy = (dx2 * dx2 + dy2 * dy2).sqrt();
        self.dz = top - self.zorigin;

        // rotation of the "southern" side irv1-irv4 from the model x axis
        self.sinrot = dy4 / self.dx;
        self.cosrot = dx4 / self.dx;
    }

    /// Whether rectangle face `irv` (1-based) is refined (face_is_refined).
    pub fn face_is_refined(&self, irv: usize) -> bool {
        self.ipv4irv[irv - 1][1] != 0
    }
}
