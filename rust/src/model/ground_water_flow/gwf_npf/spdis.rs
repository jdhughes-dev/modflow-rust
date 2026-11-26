//! Specific discharge at cell centers (calc_spdis).
//!
//! The flow through each face is divided by its wetted area, and the face
//! velocities are weighted by the distance from the cell center to the
//! face (see vector_interpolation). The geometry of each connection (its length and horizontal unit
//! normal) depends on the grid type, so the Fortran computes it once and
//! passes it in.

use crate::model::model_utilities::gwf_conductance_utils::thksatnm;
use crate::model::model_utilities::vector_interpolation::Faces;
use crate::utilities::constants::{C3D_VERTICAL, DEM10, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Grid, cell state, and flows the specific discharge is computed from.
/// Index arrays are 1-based.
pub struct SpdisInput<'a> {
    pub inewton: i32,
    pub ibound: &'a [i32],
    pub icelltype: &'a [i32],
    pub hnew: &'a [f64],
    pub sat: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    /// per symmetric connection
    pub ihc: &'a [i32],
    pub hwva: &'a [f64],
    pub cl1: &'a [f64],
    pub cl2: &'a [f64],
    /// per position: connection length and the x and y components of the
    /// unit normal from the cell to its neighbor
    pub conlen: &'a [f64],
    pub xnormal: &'a [f64],
    pub ynormal: &'a [f64],
    pub flowja: &'a [f64],
    /// flows from exchanges: the edges of each cell (`iedge_ptr`, one more
    /// than the cells, into `edge_idxs`), and the type and properties (flow,
    /// area, x and y normal, distance) of each edge
    pub iedge_ptr: &'a [i32],
    pub edge_idxs: &'a [i32],
    pub ihcedge: &'a [i32],
    pub propsedge: &'a [[f64; 5]],
}

/// Vertical faces of one cell, and its horizontal faces.
#[derive(Default)]
struct Work {
    viz: Vec<f64>,
    diz: Vec<f64>,
    wiz: Vec<f64>,
    faces: Faces,
}

impl Work {
    fn clear(&mut self) {
        self.viz.clear();
        self.diz.clear();
        self.wiz.clear();
        self.faces.clear();
    }

    fn push_vertical(&mut self, v: f64, d: f64) {
        self.viz.push(v);
        self.diz.push(d);
        self.wiz.push(DZERO);
    }

    /// Weighted vertical velocity.
    fn vz(&mut self) -> f64 {
        let ncz = self.viz.len();
        if ncz == 1 {
            self.wiz[0] = DONE;
        } else {
            let mut dsumz = DZERO;
            for &d in &self.diz {
                dsumz += d;
            }
            let mut denom = ncz as f64 - DONE;
            if denom < DZERO {
                denom = DZERO;
            }
            dsumz += DEM10 * dsumz;
            for iz in 0..ncz {
                if dsumz > DZERO {
                    self.wiz[iz] = DONE - guarded_div(self.diz[iz], dsumz, dsumz > DZERO);
                }
                if denom > DZERO {
                    self.wiz[iz] = guarded_div(self.wiz[iz], denom, denom > DZERO);
                } else {
                    self.wiz[iz] = DZERO;
                }
            }
        }
        let mut vz = DZERO;
        for iz in 0..ncz {
            vz += self.wiz[iz] * self.viz[iz];
        }
        vz
    }
}

/// Specific discharge (x, y, z) of each cell.
pub fn calc_spdis(s: &SpdisInput, spdis: &mut [[f64; 3]]) {
    let mut w = Work::default();
    for n in 0..spdis.len() {
        w.clear();
        let n1 = n as i32 + 1;
        for ipos in s.ia[n] as usize..(s.ia[n + 1] - 1) as usize {
            let m = s.ja[ipos] as usize - 1;
            let isym = s.jas[ipos] as usize - 1;
            let ihc = s.ihc[isym];
            let mut area = s.hwva[isym];
            let dltot = s.conlen[ipos];
            let (cl1, cl2) = if s.ja[ipos] < n1 {
                (s.cl2[isym], s.cl1[isym])
            } else {
                (s.cl1[isym], s.cl2[isym])
            };
            let ooclsum = DONE / (cl1 + cl2);
            let d = dltot * cl1 * ooclsum;
            if ihc == C3D_VERTICAL {
                let mut qz = s.flowja[ipos];
                if n > m {
                    qz = -qz;
                }
                w.push_vertical(qz / area, d);
            } else {
                let dz = thksatnm(
                    s.ibound[n],
                    s.ibound[m],
                    s.icelltype[n],
                    s.icelltype[m],
                    s.inewton,
                    ihc,
                    s.hnew[n],
                    s.hnew[m],
                    s.sat[n],
                    s.sat[m],
                    s.top[n],
                    s.top[m],
                    s.bot[n],
                    s.bot[m],
                );
                area *= dz;
                let v = if area > DZERO {
                    guarded_div(s.flowja[ipos], area, area > DZERO)
                } else {
                    DZERO
                };
                w.faces.push(v, d, -s.xnormal[ipos], -s.ynormal[ipos]);
            }
        }
        // faces with flows from exchanges
        if !s.iedge_ptr.is_empty() {
            for ipos in s.iedge_ptr[n] as usize..s.iedge_ptr[n + 1] as usize {
                let iedge = s.edge_idxs[ipos - 1] as usize - 1;
                let p = &s.propsedge[iedge];
                let area = p[1];
                if s.ihcedge[iedge] == C3D_VERTICAL {
                    w.push_vertical(p[0] / area, p[4]);
                } else {
                    let v = if area > DZERO {
                        guarded_div(p[0], area, area > DZERO)
                    } else {
                        DZERO
                    };
                    w.faces.push(v, p[4], -p[2], -p[3]);
                }
            }
        }
        let vz = w.vz();
        let (vx, vy) = w.faces.vector();
        spdis[n] = [vx, vy, vz];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_flow_through_a_cell_is_recovered() {
        // cell 2 of a row of three, 1 wide, 1 thick, unit spacing, with a
        // flow of 1 from left to right
        let s = SpdisInput {
            inewton: 0,
            ibound: &[1, 1, 1],
            icelltype: &[0, 0, 0],
            hnew: &[0.0; 3],
            sat: &[1.0; 3],
            top: &[1.0; 3],
            bot: &[0.0; 3],
            ia: &[1, 3, 6, 8],
            ja: &[1, 2, 2, 1, 3, 3, 2],
            jas: &[1, 2, 1, 2, 3, 1, 3],
            ihc: &[1, 1, 1],
            hwva: &[1.0, 1.0, 1.0],
            cl1: &[0.0, 0.5, 0.5],
            cl2: &[0.0, 0.5, 0.5],
            conlen: &[0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0],
            xnormal: &[0.0, 1.0, 0.0, -1.0, 1.0, 0.0, -1.0],
            ynormal: &[0.0; 7],
            flowja: &[0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 1.0],
            iedge_ptr: &[],
            edge_idxs: &[],
            ihcedge: &[],
            propsedge: &[],
        };
        let mut spdis = [[9.0; 3]; 3];
        calc_spdis(&s, &mut spdis);
        assert!((spdis[1][0] - 1.0).abs() < 1.0e-9);
        assert_eq!((spdis[1][1], spdis[1][2]), (0.0, 0.0));
    }
}
