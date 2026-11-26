//! Surface water to groundwater exchange (exg-swfgwf.f90).
//!
//! The flow between an SWF cell and the GWF cell below it is a conductance
//! times the head difference, positive into the surface water model. The
//! conductance is the bed leakance times an area, smoothed to zero as the
//! upstream depth goes to zero; for a channel the area is the factor times
//! the wetted perimeter at that depth. The matrix terms are perturbed
//! derivatives.

pub mod ffi;

use crate::exchange::exg_gwfgwf::MatrixOps;
use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::utilities::constants::{DPREC, DZERO};
use crate::utilities::math_util::get_perturbation;
use crate::utilities::smoothing_functions::s_quadratic;

/// depth over which the conductance goes to zero
const DEPTH_RANGE: f64 = 1.0e-6;

/// Arrays of the surface water model.
pub struct ExgSwf<'a> {
    pub moffset: i32,
    pub ibound: &'a [i32],
    pub x: &'a [f64],
    pub bot: &'a [f64],
    pub is2d: i32,
    pub idcxs: &'a [i32],
    /// reach width of each cell of a channel model; empty for a 2D model
    pub width: &'a [f64],
    pub cxs: Cxs<'a>,
}

/// Arrays of the groundwater model.
pub struct ExgGwf<'a> {
    pub moffset: i32,
    pub ibound: &'a [i32],
    pub x: &'a [f64],
}

/// Exchange connections.
pub struct SwfGwfExchange<'a> {
    pub ifixedcond: i32,
    /// cells (1-based) of each exchange
    pub nodeswf: &'a [i32],
    pub nodegwf: &'a [i32],
    pub bedleak: &'a [f64],
    pub cfact: &'a [f64],
    /// matrix positions (1-based) of the swf-gwf and gwf-swf terms
    pub idxglo: &'a [i32],
    pub idxsymglo: &'a [i32],
    pub swf: ExgSwf<'a>,
    pub gwf: ExgGwf<'a>,
}

impl SwfGwfExchange<'_> {
    fn cells(&self, iexg: usize) -> (usize, usize) {
        (
            self.nodeswf[iexg] as usize - 1,
            self.nodegwf[iexg] as usize - 1,
        )
    }

    /// Conductance between the two cells (get_cond).
    fn cond(&self, iexg: usize, hswf: f64, hgwf: f64) -> f64 {
        let mut area = self.cfact[iexg];
        if self.ifixedcond == 1 {
            return self.bedleak[iexg] * area;
        }
        // like sQuadratic, a depth below DPREC is first raised to it
        let n = self.cells(iexg).0;
        let mut depth_ups = hswf.max(hgwf) - self.swf.bot[n];
        if depth_ups < DPREC {
            depth_ups = DPREC;
        }
        let (smooth_factor, _) = s_quadratic(depth_ups, DEPTH_RANGE);
        if self.swf.is2d == 0 {
            let perimeter =
                self.swf
                    .cxs
                    .wetted_perimeter(self.swf.idcxs[n], self.swf.width[n], depth_ups);
            area *= perimeter;
        }
        smooth_factor * self.bedleak[iexg] * area
    }

    /// Flow into the surface water cell (qcalc).
    fn qcalc(&self, iexg: usize, hswf: f64, hgwf: f64) -> f64 {
        let cond = self.cond(iexg, hswf, hgwf);
        cond * (hgwf - hswf)
    }

    /// Newton-Raphson terms of both rows of each exchange, added to the
    /// solution `rhs` and listed in `ops` (swf_gwf_fc).
    pub fn fill(&self, rhs: &mut [f64], ops: &mut MatrixOps) {
        for iexg in 0..self.nodeswf.len() {
            let (n, m) = self.cells(iexg);
            let nodeswf_sln = self.nodeswf[iexg] + self.swf.moffset;
            let nodegwf_sln = self.nodegwf[iexg] + self.gwf.moffset;
            let (is, ig) = (nodeswf_sln as usize - 1, nodegwf_sln as usize - 1);
            let hswf = self.swf.x[n];
            let hgwf = self.gwf.x[m];

            // surface water row
            let qnm = self.qcalc(iexg, hswf, hgwf);
            rhs[is] -= qnm;
            let eps = get_perturbation(hswf);
            let qeps = self.qcalc(iexg, hswf + eps, hgwf);
            let derv = (qeps - qnm) / eps;
            ops.add(nodeswf_sln, derv, true);
            rhs[is] += derv * hswf;
            let eps = get_perturbation(hgwf);
            let qeps = self.qcalc(iexg, hswf, hgwf + eps);
            let derv = (qeps - qnm) / eps;
            ops.add(self.idxglo[iexg], derv, false);
            rhs[is] += derv * hgwf;

            // groundwater row
            let qnm = -self.qcalc(iexg, hswf, hgwf);
            rhs[ig] -= qnm;
            let eps = get_perturbation(hgwf);
            let qeps = -self.qcalc(iexg, hswf, hgwf + eps);
            let derv = (qeps - qnm) / eps;
            ops.add(nodegwf_sln, derv, true);
            rhs[ig] += derv * hgwf;
            let eps = get_perturbation(hswf);
            let qeps = -self.qcalc(iexg, hswf + eps, hgwf);
            let derv = (qeps - qnm) / eps;
            ops.add(self.idxsymglo[iexg], derv, false);
            rhs[ig] += derv * hswf;
        }
    }

    /// Flow of each exchange, zero if either cell is inactive
    /// (swf_gwf_calc_simvals).
    pub fn simvals(&self, simvals: &mut [f64]) {
        for (iexg, q) in simvals.iter_mut().enumerate() {
            let (n, m) = self.cells(iexg);
            let mut rrate = DZERO;
            if self.swf.ibound[n] != 0 && self.gwf.ibound[m] != 0 {
                rrate = self.qcalc(iexg, self.swf.x[n], self.gwf.x[m]);
            }
            *q = rrate;
        }
    }
}

/// Add each exchange flow to the flowja diagonal of an active cell, into
/// the surface water model with `sign` 1 and the groundwater model with -1
/// (swf_gwf_add_to_flowja).
pub fn add_to_flowja(
    nodes: &[i32],
    simvals: &[f64],
    sign: f64,
    ibound: &[i32],
    ia: &[i32],
    flowja: &mut [f64],
) {
    for (i, &node) in nodes.iter().enumerate() {
        let n = node as usize - 1;
        if ibound[n] > 0 {
            let flow = sign * simvals[i];
            let idiag = ia[n] as usize - 1;
            flowja[idiag] += flow;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_conductance_flow_is_into_the_surface_water() {
        let cxs = Cxs {
            inunit: 0,
            iacross: &[],
            xfraction: &[],
            height: &[],
            manfraction: &[],
        };
        let e = SwfGwfExchange {
            ifixedcond: 1,
            nodeswf: &[1],
            nodegwf: &[1],
            bedleak: &[0.5],
            cfact: &[4.0],
            idxglo: &[3],
            idxsymglo: &[4],
            swf: ExgSwf {
                moffset: 0,
                ibound: &[1],
                x: &[1.0],
                bot: &[0.0],
                is2d: 1,
                idcxs: &[0],
                width: &[],
                cxs,
            },
            gwf: ExgGwf {
                moffset: 1,
                ibound: &[1],
                x: &[2.0],
            },
        };
        let mut q = [0.0];
        e.simvals(&mut q);
        assert_eq!(q, [2.0]);
        let mut flowja = [0.0, 0.0];
        add_to_flowja(&[1], &q, -1.0, &[1], &[1, 3], &mut flowja);
        assert_eq!(flowja, [-2.0, 0.0]);
    }
}
