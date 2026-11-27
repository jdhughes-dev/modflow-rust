//! Rectangular forms of a polygonal cell (CellUtil.f90).
//!
//! A cell found to be a rectangle, or a rectangle with refined faces, is
//! translated and rotated into local coordinates with its southwest vertex
//! at the origin, so the rotation is zero for a cell aligned with the
//! model axes.

pub mod ffi;

use super::cell_rect_quad::CellRectQuad;
use crate::solution::particle_tracker::method::method_cell_ternary::PolyCell;
use crate::utilities::constants::DONE;

/// Next polygon vertex, clockwise (1-based).
const IPVNXT: [usize; 4] = [2, 3, 4, 1];

/// A rectangular cell in cell coordinates (CellRectType).
#[repr(C)]
#[derive(Default)]
pub struct CellRect {
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    /// sine and cosine of the rotation of the local x axis
    pub sinrot: f64,
    pub cosrot: f64,
    /// velocities normal to the west, east, south, north, bottom, and top
    /// faces
    pub vx1: f64,
    pub vx2: f64,
    pub vy1: f64,
    pub vy2: f64,
    pub vz1: f64,
    pub vz2: f64,
    /// model coordinates of the local origin
    pub xorigin: f64,
    pub yorigin: f64,
    pub zorigin: f64,
    /// polygon vertex (1-based) at the local origin
    pub ipvorigin: i32,
}

/// A rectangular polygon as a rectangular cell (cell_poly_to_rect).
pub fn cell_poly_to_rect(poly: &PolyCell) -> CellRect {
    let pv = poly.polyvert;

    // The southwest vertex ipv1 follows an edge over which x decreases
    // (clockwise) and precedes one over which x does not increase, or
    // follows an edge over which y does not decrease and precedes one over
    // which y increases. ipv2, ipv3, and ipv4 follow it clockwise.
    let mut ipv1 = 0;
    let mut ipv2 = 0;
    let mut ipv4 = 0;
    for ipv in 1..=4 {
        ipv4 = ipv;
        ipv1 = IPVNXT[ipv4 - 1];
        let [x4, y4] = pv[ipv4 - 1];
        let [x1, y1] = pv[ipv1 - 1];
        if x1 < x4 {
            ipv2 = IPVNXT[ipv1 - 1];
            if pv[ipv2 - 1][0] <= x1 {
                break;
            }
        } else if y1 >= y4 {
            ipv2 = IPVNXT[ipv1 - 1];
            if pv[ipv2 - 1][1] > y1 {
                break;
            }
        }
    }
    let ipv3 = IPVNXT[ipv2 - 1];
    let [x1, y1] = pv[ipv1 - 1];
    let [x2, y2] = pv[ipv2 - 1];
    let [x4, y4] = pv[ipv4 - 1];

    // dimensions and rotation
    let mut r = CellRect {
        xorigin: x1,
        yorigin: y1,
        zorigin: poly.bot,
        ipvorigin: ipv1 as i32,
        ..Default::default()
    };
    let dx2 = x2 - r.xorigin;
    let dy2 = y2 - r.yorigin;
    let dx4 = x4 - r.xorigin;
    let dy4 = y4 - r.yorigin;
    r.dx = (dx4 * dx4 + dy4 * dy4).sqrt();
    r.dy = (dx2 * dx2 + dy2 * dy2).sqrt();
    r.dz = poly.top - r.zorigin;
    r.sinrot = dy4 / r.dx;
    r.cosrot = dx4 / r.dx;

    // face velocities from face flows
    let ff = poly.faceflow;
    let areax = r.dx * r.dz;
    let areay = r.dy * r.dz;
    let areaz = r.dx * r.dy;
    let factor = DONE / (poly.retfactor * poly.porosity);
    let mut term = factor / areax;
    r.vx1 = ff[ipv1 - 1] * term;
    r.vx2 = -ff[ipv3 - 1] * term;
    term = factor / areay;
    r.vy1 = ff[ipv4 - 1] * term;
    r.vy2 = -ff[ipv2 - 1] * term;
    term = factor / areaz;
    r.vz1 = ff[5] * term;
    r.vz2 = -ff[6] * term;
    r
}

/// `a` wrapped into 1 to 4 (mod_offset(a, 4, 1)).
fn wrap4(a: i32) -> i32 {
    (a - 1).rem_euclid(4) + 1
}

/// A rectangular polygon with refined faces as a quad-refined cell, with
/// the flows across the faces of its four subcells (cell_poly_to_quad).
/// `ispv180` marks the 180-degree vertices and `distflow` is the net
/// distributed flow into the cell.
pub fn cell_poly_to_quad(poly: &PolyCell, ispv180: &[bool], distflow: f64) -> CellRectQuad {
    let n = poly.polyvert.len() - 1;
    let mut quad = CellRectQuad::default();
    quad.load_rect_verts_flows(&ispv180[..n], poly.faceflow);
    quad.irvorigin = quad.rect_ivert_sw(poly.polyvert);
    quad.rect_dim_rot(poly.polyvert, poly.top, poly.bot);

    // external subcell flows, half the face flow on an unrefined face
    for i in 0..4 {
        let irv = wrap4(i + quad.irvorigin) as usize;
        let mut isc = wrap4(i + 3);
        if !quad.face_is_refined(irv) {
            let qhalf = 5.0e-1 * quad.rectflow[irv - 1][0];
            quad.qextl2[isc as usize - 1] = qhalf;
            isc = wrap4(isc + 1);
            quad.qextl1[isc as usize - 1] = qhalf;
        } else {
            quad.qextl2[isc as usize - 1] = quad.rectflow[irv - 1][0];
            isc = wrap4(isc + 1);
            quad.qextl1[isc as usize - 1] = quad.rectflow[irv - 1][1];
        }
    }

    // internal subcell flows, sharing the distributed, bottom, and top
    // flows equally among the subcells
    let qdisttopbot = 2.5e-1 * (distflow + poly.faceflow[n + 1] + poly.faceflow[n + 2]);
    let q1 = qdisttopbot + quad.qextl1[0] + quad.qextl2[0];
    let q2 = qdisttopbot + quad.qextl1[1] + quad.qextl2[1];
    let q4 = qdisttopbot + quad.qextl1[3] + quad.qextl2[3];
    quad.qintl[0] = -5.0e-1 * (q1 + 5.0e-1 * (q2 - q4));
    quad.qintl[1] = quad.qintl[0] + q1;
    quad.qintl[2] = quad.qintl[1] + q2;
    quad.qintl[3] = quad.qintl[0] - q4;
    quad.qintl[4] = quad.qintl[0];
    quad
}

#[cfg(test)]
mod tests {
    use super::*;

    // a 1 x 2 rectangle listed from its southeast vertex: the origin is the
    // second vertex; the x face flows are divided by dx * dz, as in the
    // Fortran
    #[test]
    fn rect_origin() {
        let polyvert = [[1.0, 0.0], [0.0, 0.0], [0.0, 2.0], [1.0, 2.0], [1.0, 0.0]];
        let faceflow = [0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0];
        let r = cell_poly_to_rect(&PolyCell {
            polyvert: &polyvert,
            top: 1.0,
            bot: 0.0,
            porosity: 0.5,
            retfactor: 1.0,
            faceflow: &faceflow,
        });
        assert_eq!(r.ipvorigin, 2);
        assert_eq!((r.xorigin, r.yorigin), (0.0, 0.0));
        assert_eq!((r.dx, r.dy, r.dz), (1.0, 2.0, 1.0));
        assert_eq!((r.sinrot, r.cosrot), (0.0, 1.0));
        assert_eq!((r.vx1, r.vx2, r.vy1, r.vy2), (2.0, 2.0, 0.0, 0.0));
    }

    // a unit square with the east face refined: the flow across each half
    // of the east face goes to the subcell on it
    #[test]
    fn quad_flows() {
        let polyvert = [
            [0.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [1.0, 0.5],
            [1.0, 0.0],
            [0.0, 0.0],
        ];
        let faceflow = [2.0, 0.0, -0.5, -1.5, 0.0, 2.0, 0.0, 0.0];
        let ispv180 = [false, false, false, true, false, false];
        let q = cell_poly_to_quad(
            &PolyCell {
                polyvert: &polyvert,
                top: 1.0,
                bot: 0.0,
                porosity: 1.0,
                retfactor: 1.0,
                faceflow: &faceflow,
            },
            &ispv180,
            0.0,
        );
        assert_eq!(q.irvorigin, 1);
        assert_eq!(q.irectvert, [1, 2, 3, 5, 1]);
        assert!(q.face_is_refined(3));
        assert_eq!(q.qextl1, [0.0, -1.5, 0.0, 1.0]);
        assert_eq!(q.qextl2, [-0.5, 0.0, 1.0, 0.0]);
        assert_eq!(q.qintl, [0.875, 0.375, -1.125, -0.125, 0.875]);
        let mut net = 0.0;
        for i in 0..4 {
            net += q.qextl1[i] + q.qextl2[i];
        }
        assert_eq!(net, 0.0);
    }
}
