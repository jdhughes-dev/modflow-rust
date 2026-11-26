//! Evaporation (swf-evp.f90).
//!
//! The evaporating area is the cell area of an overland flow cell, or the
//! reach length times the mean water surface width of a channel reach. The
//! rate can be reduced as the depth goes to zero; the matrix term is its
//! derivative, found by perturbing the stage.

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::utilities::constants::{DONE, DPREC, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::math_util::get_perturbation;
use crate::utilities::smoothing_functions::s_q_saturation;

/// Evaporation rates and the cells they apply to.
pub struct Evp<'a> {
    pub evaporation: &'a [f64],
    pub iflowred: i32,
    pub reduction_depth: f64,
    /// stage of each cell at the end of the last time step
    pub xold: &'a [f64],
    pub bot: &'a [f64],
    /// cell area (2D)
    pub area: &'a [f64],
    /// reach length and width of each cell of a DISV1D grid; empty for a
    /// 2D grid
    pub length: &'a [f64],
    pub width: &'a [f64],
    pub idcxs: &'a [i32],
    pub cxs: Cxs<'a>,
}

impl Evp<'_> {
    /// Evaporation from a cell at stage `snew` (get_qevp).
    fn qevp(&self, node: usize, rlen: f64, snew: f64, sold: f64, evaporation: f64) -> f64 {
        let bt = self.bot[node];
        let area = if self.length.is_empty() {
            self.area[node]
        } else {
            let idcxs = self.idcxs[node];
            let width = self.width[node];
            let anew = self.cxs.area(idcxs, width, snew - bt);
            let depth = sold - bt;
            let aold = self.cxs.area(idcxs, width, depth);
            let mut wavg = self.cxs.wetted_top_width(idcxs, width, depth);
            let denom = snew - sold;
            if denom.abs() > DPREC {
                wavg = guarded_div(anew - aold, snew - sold, denom.abs() > DPREC);
            }
            rlen * wavg
        };
        let qmult = self.reduce_mult(snew, bt);
        evaporation * area * qmult
    }

    /// Multiplier that reduces evaporation as the depth goes to zero
    /// (get_evap_reduce_mult).
    fn reduce_mult(&self, stage: f64, bottom: f64) -> f64 {
        if self.iflowred == 1 {
            let tp = bottom + self.reduction_depth;
            s_q_saturation(tp, bottom, stage, None, None)
        } else {
            DONE
        }
    }

    /// Newton-Raphson hcof and rhs of each boundary (evp_cf).
    pub fn cf(&self, b: &Boundaries, hcof: &mut [f64], rhs: &mut [f64]) {
        for i in 0..b.nbound() {
            let Some(node) = b.node(i) else {
                hcof[i] = DZERO;
                rhs[i] = DZERO;
                continue;
            };
            if b.ibound[node] <= 0 {
                hcof[i] = DZERO;
                rhs[i] = DZERO;
                continue;
            }
            let evap = b.mult(self.evaporation[i], i);
            let rlen = if self.length.is_empty() {
                DZERO
            } else {
                self.length[node]
            };
            let (xnew, xold) = (b.xnew[node], self.xold[node]);
            let q = -self.qevp(node, rlen, xnew, xold, evap);
            rhs[i] = -q;
            let eps = get_perturbation(xnew);
            let qeps = -self.qevp(node, rlen, xnew + eps, xold, evap);
            let derv = (qeps - q) / eps;
            hcof[i] = derv;
            rhs[i] += derv * xnew;
        }
    }
}
