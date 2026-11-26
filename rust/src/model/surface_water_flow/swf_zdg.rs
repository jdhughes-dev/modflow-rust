//! Zero-depth-gradient boundaries (swf-zdg.f90).
//!
//! The outflow is Manning's flow for the boundary cross section, slope, and
//! roughness at the smoothed cell depth; the matrix term is its derivative,
//! found by perturbing the depth.

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::model::surface_water_flow::swf_dfw::{pow_half, smooth_depth};
use crate::utilities::constants::DZERO;
use crate::utilities::math_util::get_perturbation;

/// Cross section, slope, and roughness of each boundary.
pub struct Zdg<'a> {
    pub idcxs: &'a [i32],
    pub width: &'a [f64],
    pub slope: &'a [f64],
    pub rough: &'a [f64],
    pub unitconv: f64,
    /// cell bottoms
    pub bot: &'a [f64],
    pub cxs: Cxs<'a>,
}

impl Zdg<'_> {
    /// Manning's flow out of the model at boundary i, positive (qcalc).
    fn qcalc(&self, i: usize, depth: f64) -> f64 {
        let conveyance = self
            .cxs
            .conveyance(self.idcxs[i], self.width[i], depth, self.rough[i]);
        conveyance * pow_half(self.slope[i]) * self.unitconv
    }

    /// Newton-Raphson hcof and rhs of each boundary (zdg_cf).
    pub fn cf(&self, b: &Boundaries, hcof: &mut [f64], rhs: &mut [f64]) {
        for i in 0..b.nbound() {
            let node = b.nodelist[i] as usize - 1;
            if b.ibound[node] <= 0 {
                hcof[i] = DZERO;
                rhs[i] = DZERO;
                continue;
            }
            let depth = smooth_depth(b.xnew[node] - self.bot[node]);
            let q = -self.qcalc(i, depth);
            let eps = get_perturbation(depth);
            let qeps = -self.qcalc(i, depth + eps);
            let derv = (qeps - q) / eps;
            hcof[i] = derv;
            rhs[i] = -q + derv * b.xnew[node];
        }
    }
}
