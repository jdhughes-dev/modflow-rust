//! Critical depth boundaries (swf-cdb.f90).
//!
//! The outflow at critical depth is sqrt(g a^2 r) for the flow area a and
//! hydraulic radius r of the boundary cross section; the matrix term is its
//! derivative, found by perturbing the depth.

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::model::surface_water_flow::swf_dfw::pow_half;
use crate::utilities::constants::{DPREC, DTWO, DZERO};
use crate::utilities::math_util::get_perturbation;

/// Cross section of each boundary and the gravity conversion.
pub struct Cdb<'a> {
    pub idcxs: &'a [i32],
    pub width: &'a [f64],
    pub gravconv: f64,
    /// cell bottoms
    pub bot: &'a [f64],
    pub cxs: Cxs<'a>,
}

impl Cdb<'_> {
    /// Flow into the model at boundary i, negative (qcalc).
    fn qcalc(&self, i: usize, depth: f64) -> f64 {
        let (idcxs, width) = (self.idcxs[i], self.width[i]);
        let a = self.cxs.area(idcxs, width, depth);
        let r = self.cxs.hydraulic_radius(idcxs, width, depth, Some(a));
        let mut q = self.gravconv * a.powf(DTWO) * r;
        if q > DPREC {
            q = pow_half(q);
        } else {
            q = DZERO;
        }
        -q
    }

    /// Newton-Raphson hcof and rhs of each boundary (cdb_cf).
    pub fn cf(&self, b: &Boundaries, hcof: &mut [f64], rhs: &mut [f64]) {
        for i in 0..b.nbound() {
            let node = b.nodelist[i] as usize - 1;
            if b.ibound[node] <= 0 {
                hcof[i] = DZERO;
                rhs[i] = DZERO;
                continue;
            }
            let depth = b.xnew[node] - self.bot[node];
            let q = self.qcalc(i, depth);
            let eps = get_perturbation(depth);
            let qeps = self.qcalc(i, depth + eps);
            let derv = (qeps - q) / eps;
            hcof[i] = derv;
            rhs[i] = -q + derv * b.xnew[node];
        }
    }
}
