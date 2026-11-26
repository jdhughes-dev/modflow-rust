//! Storage (swf-sto.f90).
//!
//! The storage of a channel reach is the change in its cross-section area
//! times its length; of an overland flow cell, the change in depth times
//! its area. The derivative is found by perturbing the depth.

pub mod ffi;

use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::model::surface_water_flow::swf_dfw::MatrixAdds;
use crate::utilities::math_util::get_perturbation;

/// The STO package of a model in a transient stress period.
pub struct Sto<'a> {
    pub ibound: &'a [i32],
    /// diagonal position of each cell (1-based)
    pub ia: &'a [i32],
    pub bot: &'a [f64],
    /// cell area (2D)
    pub area: &'a [f64],
    /// reach length and width of each cell of a DISV1D grid; empty for a
    /// 2D grid
    pub length: &'a [f64],
    pub width: &'a [f64],
    pub idcxs: &'a [i32],
    pub delt: f64,
    pub cxs: Cxs<'a>,
}

impl Sto<'_> {
    /// Storage rate of cell n and its derivative with the stage
    /// (calc_storage_dis1d and calc_storage_dis2d).
    fn storage(&self, n: usize, stage_new: f64, stage_old: f64) -> (f64, f64) {
        let depth_new = stage_new - self.bot[n];
        let depth_old = stage_old - self.bot[n];
        let eps = get_perturbation(depth_new);
        if self.length.is_empty() {
            let area = self.area[n];
            let volume_new = area * depth_new;
            let volume_old = area * depth_old;
            let qsto = (volume_new - volume_old) / self.delt;
            let depth_eps = depth_new + eps;
            let derv = (depth_eps - depth_new) * area / self.delt / eps;
            (qsto, derv)
        } else {
            let dx = self.length[n];
            let width = self.width[n];
            let idcxs = self.idcxs[n];
            let area_new = self.cxs.area(idcxs, width, depth_new);
            let area_old = self.cxs.area(idcxs, width, depth_old);
            let qsto = (area_new - area_old) * dx / self.delt;
            let area_eps = self.cxs.area(idcxs, width, depth_new + eps);
            let derv = (area_eps - area_new) * dx / self.delt / eps;
            (qsto, derv)
        }
    }

    /// Storage terms of each cell that is not constant stage (sto_fc).
    pub fn fill(
        &self,
        stage_old: &[f64],
        stage_new: &[f64],
        rhs: &mut [f64],
        adds: &mut MatrixAdds,
    ) {
        for n in 0..self.ibound.len() {
            if self.ibound[n] < 0 {
                continue;
            }
            let (qsto, derv) = self.storage(n, stage_new[n], stage_old[n]);
            adds.add(self.ia[n] as usize - 1, -derv);
            rhs[n] = rhs[n] + qsto - derv * stage_new[n];
        }
    }

    /// Storage rate of each cell, added to its flowja diagonal (sto_cq).
    pub fn cq(&self, stage_new: &[f64], stage_old: &[f64], qsto: &mut [f64], flowja: &mut [f64]) {
        for n in 0..self.ibound.len() {
            if self.ibound[n] < 0 {
                continue;
            }
            let (q, _) = self.storage(n, stage_new[n], stage_old[n]);
            qsto[n] = -q;
            let idiag = self.ia[n] as usize - 1;
            flowja[idiag] += qsto[n];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overland_storage_is_the_depth_change_times_the_area() {
        let cxs = Cxs {
            inunit: 0,
            iacross: &[],
            xfraction: &[],
            height: &[],
            manfraction: &[],
        };
        let sto = Sto {
            ibound: &[1],
            ia: &[1, 2],
            bot: &[0.0],
            area: &[4.0],
            length: &[],
            width: &[],
            idcxs: &[0],
            delt: 2.0,
            cxs,
        };
        let (qsto, derv) = sto.storage(0, 1.5, 1.0);
        assert_eq!(qsto, 1.0);
        assert!((derv - 2.0).abs() < 1e-7);
    }
}
