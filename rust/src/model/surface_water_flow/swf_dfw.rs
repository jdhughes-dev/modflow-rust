//! Diffusive wave flow between cells (swf-dfw.f90).
//!
//! The flow between two cells is a conductance, from Manning's equation
//! and the cross sections, times the stage difference. The matrix terms
//! are Newton-Raphson derivatives found by perturbing each stage.

pub mod ffi;

use crate::model::model_utilities::discretization_base::Grid;
use crate::model::model_utilities::vector_interpolation::{Faces, Normals, face_distance};
use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::utilities::constants::{DEM10, DHALF, DONE, DP9, DPREC, DTWOTHIRDS, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::math_util::get_perturbation;
use crate::utilities::smoothing_functions::s_quadratic;
use std::hint::black_box;

/// Depth over which a depth is smoothed to zero.
const DEPTH_RANGE: f64 = 1.0e-6;

/// Matrix additions in order, as connection positions (1-based) and values.
pub struct MatrixAdds<'a> {
    pub ipos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub count: usize,
}

impl MatrixAdds<'_> {
    pub(crate) fn add(&mut self, pos: usize, v: f64) {
        self.ipos[self.count] = pos as i32 + 1;
        self.value[self.count] = v;
        self.count += 1;
    }
}

/// The DFW package of a model.
pub struct Dfw<'a> {
    pub grid: Grid<'a>,
    /// symmetric partner of each connection (1-based)
    pub isym: &'a [i32],
    /// zero for a masked connection
    pub mask: &'a [i32],
    /// width of each cell of a DISV1D grid; empty for a 2D grid, whose
    /// flow width is the connection width
    pub width: &'a [f64],
    pub is2d: i32,
    pub icentral: i32,
    pub iswrcond: i32,
    pub unitconv: f64,
    pub manningsn: &'a [f64],
    pub idcxs: &'a [i32],
    /// gradient magnitude of each cell (2D only)
    pub grad_dhds_mag: &'a [f64],
    pub cxs: Cxs<'a>,
}

impl Dfw<'_> {
    /// Connection lengths from n and from m to the shared face.
    fn lengths(&self, n: usize, m: usize, ipos: usize) -> (f64, f64) {
        let isympos = self.grid.jas[ipos] as usize - 1;
        if n < m {
            (self.grid.cl1[isympos], self.grid.cl2[isympos])
        } else {
            (self.grid.cl2[isympos], self.grid.cl1[isympos])
        }
    }

    /// Flow widths of n and m (get_flow_width).
    fn flow_width(&self, n: usize, m: usize, ipos: usize) -> (f64, f64) {
        if self.width.is_empty() {
            let w = self.grid.hwva[self.grid.jas[ipos] as usize - 1];
            (w, w)
        } else {
            (self.width[n], self.width[m])
        }
    }

    /// Depths of n and m, upstream unless central weighting, each smoothed
    /// to zero over a small range.
    fn depths(&self, n: usize, m: usize, stage_n: f64, stage_m: f64) -> (f64, f64) {
        let mut depth_n = stage_n - self.grid.bot[n];
        let mut depth_m = stage_m - self.grid.bot[m];
        if self.icentral == 0 {
            if stage_n > stage_m {
                depth_m = depth_n;
            } else {
                depth_n = depth_m;
            }
        }
        (smooth_depth(depth_n), smooth_depth(depth_m))
    }

    /// Flow from n to m (qcalc).
    pub fn qcalc(&self, n: usize, m: usize, stage_n: f64, stage_m: f64, ipos: usize) -> f64 {
        let (cl1, cl2) = self.lengths(n, m, ipos);
        let cond = if self.iswrcond == 0 {
            self.cond(n, m, ipos, stage_n, stage_m, cl1, cl2)
        } else {
            self.cond_swr(n, m, ipos, stage_n, stage_m, cl1, cl2)
        };
        cond * (stage_m - stage_n)
    }

    /// Harmonic mean of the half-cell conductances of n and m (get_cond).
    #[allow(clippy::too_many_arguments)]
    fn cond(
        &self,
        n: usize,
        m: usize,
        ipos: usize,
        stage_n: f64,
        stage_m: f64,
        cln: f64,
        clm: f64,
    ) -> f64 {
        let length_nm = cln + clm;
        let mut cond = DZERO;
        if length_nm > DPREC {
            let (dhds_n, dhds_m) = if self.is2d == 0 {
                let d = guarded_div((stage_m - stage_n).abs(), cln + clm, length_nm > DPREC);
                (d, d)
            } else {
                (self.grad_dhds_mag[n], self.grad_dhds_mag[m])
            };
            let (depth_n, depth_m) = self.depths(n, m, stage_n, stage_m);
            let (width_n, width_m) = self.flow_width(n, m, ipos);
            let cn = self.cond_n(n, depth_n, cln, width_n, dhds_n);
            let cm = self.cond_n(m, depth_m, clm, width_m, dhds_m);
            let csum = cn + cm;
            if csum > DPREC {
                cond = guarded_div(cn * cm, csum, csum > DPREC);
            }
        }
        cond
    }

    /// Half-cell conductance of n from its conveyance (get_cond_n).
    fn cond_n(&self, n: usize, depth: f64, dx: f64, width: f64, dhds: f64) -> f64 {
        let rough = self.manningsn[n];
        let conveyance = self.cxs.conveyance(self.idcxs[n], width, depth, rough);
        let mut dhds_sqr = pow_half(dhds);
        if dhds_sqr < DEM10 {
            dhds_sqr = DEM10;
        }
        self.unitconv * conveyance / dx / dhds_sqr
    }

    /// Conductance from length-weighted mean areas, hydraulic radii, and
    /// gradients and the harmonic mean roughness, as in the SWR Process
    /// (get_cond_swr).
    #[allow(clippy::too_many_arguments)]
    fn cond_swr(
        &self,
        n: usize,
        m: usize,
        ipos: usize,
        stage_n: f64,
        stage_m: f64,
        cln: f64,
        clm: f64,
    ) -> f64 {
        let length_nm = cln + clm;
        let mut cond = DZERO;
        if length_nm > DPREC {
            let ok = length_nm > DPREC;
            let (depth_n, depth_m) = self.depths(n, m, stage_n, stage_m);
            let (width_n, width_m) = self.flow_width(n, m, ipos);

            // linear weight toward the cell closer to the shared face
            let mut weight_n = guarded_div(clm, length_nm, ok);
            let mut weight_m = DONE - weight_n;

            let (idn, idm) = (self.idcxs[n], self.idcxs[m]);
            let area_n = self.cxs.area(idn, width_n, depth_n);
            let area_m = self.cxs.area(idm, width_m, depth_m);
            let area_avg = weight_n * area_n + weight_m * area_m;

            let mut rhavg = if self.is2d == 0 {
                let rhn = self
                    .cxs
                    .hydraulic_radius(idn, width_n, depth_n, Some(area_n));
                let rhm = self
                    .cxs
                    .hydraulic_radius(idm, width_m, depth_m, Some(area_m));
                weight_n * rhn + weight_m * rhm
            } else {
                area_avg / width_n
            };
            rhavg = rhavg.powf(DTWOTHIRDS);

            let dhds_nm = if self.is2d == 0 {
                guarded_div((stage_m - stage_n).abs(), length_nm, ok)
            } else {
                weight_n * self.grad_dhds_mag[n] + weight_m * self.grad_dhds_mag[m]
            };
            let mut dhds_sqr = pow_half(dhds_nm);
            if dhds_sqr < DEM10 {
                dhds_sqr = DEM10;
            }

            // weighted harmonic mean of the roughness
            weight_n = guarded_div(cln, length_nm, ok);
            weight_m = DONE - weight_n;
            let rough_n = self.cxs.roughness(idn, width_n, depth_n, self.manningsn[n]);
            let rough_m = self.cxs.roughness(idm, width_m, depth_m, self.manningsn[m]);
            let ravg = (weight_n + weight_m) / (weight_n / rough_n + weight_m / rough_m);
            let rinv_avg = DONE / ravg;

            cond = self.unitconv * rinv_avg * area_avg * rhavg / dhds_sqr / length_nm;
        }
        cond
    }

    /// Length-weighted mean flow area of n and m (get_flow_area_nm).
    #[allow(clippy::too_many_arguments)]
    pub fn flow_area_nm(
        &self,
        n: usize,
        m: usize,
        stage_n: f64,
        stage_m: f64,
        cln: f64,
        clm: f64,
        ipos: usize,
    ) -> f64 {
        let (depth_n, depth_m) = self.depths(n, m, stage_n, stage_m);
        let (width_n, width_m) = self.flow_width(n, m, ipos);
        let length_nm = cln + clm;
        let weight_n = clm / length_nm;
        let weight_m = DONE - weight_n;
        let area_n = self.cxs.area(self.idcxs[n], width_n, depth_n);
        let area_m = self.cxs.area(self.idcxs[m], width_m, depth_m);
        weight_n * area_n + weight_m * area_m
    }

    /// Newton-Raphson terms of the flow between cells: the flows go to the
    /// right-hand side and the derivatives to the matrix (dfw_qnm_fc_nr).
    pub fn fill(&self, stage: &[f64], rhs: &mut [f64], adds: &mut MatrixAdds) {
        let ia = self.grid.ia;
        for n in 0..self.grid.nodes {
            let idiag = ia[n] as usize - 1;
            for ii in ia[n] as usize..ia[n + 1] as usize - 1 {
                if self.mask[ii] == 0 {
                    continue;
                }
                let m = self.grid.ja[ii] as usize - 1;

                let qnm = self.qcalc(n, m, stage[n], stage[m], ii);
                rhs[n] -= qnm;

                let eps = get_perturbation(stage[n]);
                let qeps = self.qcalc(n, m, stage[n] + eps, stage[m], ii);
                let derv = (qeps - qnm) / eps;
                adds.add(idiag, derv);
                rhs[n] += derv * stage[n];

                let eps = get_perturbation(stage[m]);
                let qeps = self.qcalc(n, m, stage[n], stage[m] + eps, ii);
                let derv = (qeps - qnm) / eps;
                adds.add(ii, derv);
                rhs[n] += derv * stage[m];
            }
        }
    }

    /// Flow of each connection (dfw_cq).
    pub fn cq(&self, stage: &[f64], flowja: &mut [f64]) {
        let ia = self.grid.ia;
        for n in 0..self.grid.nodes {
            for ipos in ia[n] as usize..ia[n + 1] as usize - 1 {
                let m = self.grid.ja[ipos] as usize - 1;
                if m < n {
                    continue;
                }
                let qnm = self.qcalc(n, m, stage[n], stage[m], ipos);
                flowja[ipos] = qnm;
                flowja[self.isym[ipos] as usize - 1] = -qnm;
            }
        }
    }
}

/// Stage gradient of each symmetric connection, from n to m for n < m
/// (calc_dhds before the interpolation to cell centers).
pub fn calc_dhdsja(grid: &Grid, hnew: &[f64], dhdsja: &mut [f64]) {
    let ia = grid.ia;
    for n in 0..grid.nodes {
        for ipos in ia[n] as usize..ia[n + 1] as usize - 1 {
            let m = grid.ja[ipos] as usize - 1;
            if n < m {
                let isympos = grid.jas[ipos] as usize - 1;
                let cl = grid.cl1[isympos] + grid.cl2[isympos];
                dhdsja[isympos] = if cl > DPREC {
                    guarded_div(hnew[m] - hnew[n], cl, cl > DPREC)
                } else {
                    DZERO
                };
            }
        }
    }
}

impl Dfw<'_> {
    /// Velocity components and magnitude at each cell center: the flow
    /// through each face divided by its flow area, interpolated with the
    /// flows of any exchange edges (calc_velocity).
    pub fn calc_velocity(
        &self,
        hnew: &[f64],
        flowja: &[f64],
        normals: &Normals,
        edges: &Edges,
        vcomp: &mut [[f64; 3]],
        vmag: &mut [f64],
    ) {
        let grid = &self.grid;
        let mut faces = Faces::default();
        for n in 0..grid.nodes {
            faces.clear();
            for ipos in grid.ia[n] as usize..grid.ia[n + 1] as usize - 1 {
                let m = grid.ja[ipos] as usize - 1;
                let isym = grid.jas[ipos] as usize - 1;
                let (cl1, cl2) = if m < n {
                    (grid.cl2[isym], grid.cl1[isym])
                } else {
                    (grid.cl1[isym], grid.cl2[isym])
                };
                let d = face_distance(grid, n, ipos, normals.conlen[ipos]);
                let area = self.flow_area_nm(n, m, hnew[n], hnew[m], cl1, cl2, ipos);
                let v = if area > DZERO {
                    guarded_div(flowja[ipos], area, area > DZERO)
                } else {
                    DZERO
                };
                faces.push(v, d, -normals.xnormal[ipos], -normals.ynormal[ipos]);
            }
            for (iedge, &node) in edges.nodedge.iter().enumerate() {
                if node as usize == n + 1 {
                    let p = &edges.propsedge[iedge];
                    let area = p[1];
                    let v = if area > DZERO {
                        guarded_div(p[0], area, area > DZERO)
                    } else {
                        DZERO
                    };
                    faces.push(v, p[4], -p[2], -p[3]);
                }
            }
            // there are no vertical connections
            let vz = DZERO;
            let (vx, vy) = faces.vector();
            vcomp[n] = [vx, vy, vz];
            vmag[n] = (vx * vx + vy * vy + vz * vz).sqrt();
        }
    }
}

/// Flows from exchanges: the cell (1-based) and the flow, area, x and y
/// normal, and distance of each edge.
pub struct Edges<'a> {
    pub nodedge: &'a [i32],
    pub propsedge: &'a [[f64; 5]],
}

/// Result of the Newton-Raphson under-relaxation.
pub struct NurResult {
    pub inewtonur: i32,
    pub dxmax: f64,
    pub locmax: i32,
}

/// Move a stage below the bottom of an active cell most of the way back
/// toward the bottom (dfw_nur).
#[allow(clippy::too_many_arguments)]
pub fn nur(
    ibound: &[i32],
    icelltype: &[i32],
    bot: &[f64],
    x: &mut [f64],
    xtemp: &[f64],
    dx: &mut [f64],
    r: &mut NurResult,
) {
    for n in 0..ibound.len() {
        if ibound[n] < 1 {
            continue;
        }
        if icelltype[n] > 0 {
            let botm = bot[n];
            if x[n] < botm {
                r.inewtonur = 1;
                let xx = xtemp[n] * (DONE - DP9) + botm * DP9;
                let dxx = x[n] - xx;
                if dxx.abs() > r.dxmax.abs() {
                    r.locmax = n as i32 + 1;
                    r.dxmax = dxx;
                }
                x[n] = xx;
                dx[n] = DZERO;
            }
        }
    }
}

/// x**0.5 as the libm pow the Fortran calls; the exponent is hidden from
/// the compiler, which would otherwise replace pow with sqrt.
pub fn pow_half(x: f64) -> f64 {
    x.powf(black_box(DHALF))
}

/// A depth smoothed to zero over DEPTH_RANGE; like sQuadratic, a depth
/// below DPREC is first raised to it.
pub fn smooth_depth(depth: f64) -> f64 {
    let x = if depth < DPREC { DPREC } else { depth };
    let (y, _) = s_quadratic(x, DEPTH_RANGE);
    x * y
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dry_depth_smooths_to_nearly_zero() {
        assert_eq!(smooth_depth(1.0), 1.0);
        assert_eq!(
            smooth_depth(-1.0),
            DPREC * (DPREC * DPREC / (DEPTH_RANGE * DEPTH_RANGE))
        );
    }
}
