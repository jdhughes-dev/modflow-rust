//! Precipitation (swf-pcp.f90).
//!
//! The receiving area is the cell area of an overland flow cell, or the
//! reach length times the full top width of a channel reach.

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::model::surface_water_flow::swf_cxs::Cxs;
use crate::utilities::constants::DZERO;

/// Precipitation rates and the cells they apply to.
pub struct Pcp<'a> {
    pub precipitation: &'a [f64],
    /// cell area (2D)
    pub area: &'a [f64],
    /// reach length and width of each cell of a DISV1D grid; empty for a
    /// 2D grid
    pub length: &'a [f64],
    pub width: &'a [f64],
    pub idcxs: &'a [i32],
    pub cxs: Cxs<'a>,
}

impl Pcp<'_> {
    /// Right-hand side of each boundary, zero at a dry or constant stage
    /// cell (pcp_cf).
    pub fn cf(&self, b: &Boundaries, hcof: &mut [f64], rhs: &mut [f64]) {
        for i in 0..b.nbound() {
            let Some(node) = b.node(i) else {
                hcof[i] = DZERO;
                rhs[i] = DZERO;
                continue;
            };
            hcof[i] = DZERO;
            let area = if self.length.is_empty() {
                self.area[node]
            } else {
                let top_width = self
                    .cxs
                    .maximum_top_width(self.idcxs[node], self.width[node]);
                self.length[node] * top_width
            };
            let qpcp = b.mult(self.precipitation[i] * area, i);
            rhs[i] = -qpcp;
            if b.ibound[node] <= 0 {
                rhs[i] = DZERO;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn channel_precipitation_falls_on_the_full_top_width() {
        // a V section 2 wide on a reach 10 long, a dry second cell
        let cxs = Cxs {
            inunit: 1,
            iacross: &[1, 4],
            xfraction: &[0.0, 0.5, 1.0],
            height: &[1.0, 0.0, 1.0],
            manfraction: &[1.0, 1.0, 1.0],
        };
        let pcp = Pcp {
            precipitation: &[0.1, 0.1],
            area: &[0.0, 0.0],
            length: &[10.0, 10.0],
            width: &[2.0, 2.0],
            idcxs: &[1, 1],
            cxs,
        };
        let b = Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 0],
            xnew: &[0.0, 0.0],
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let (mut hcof, mut rhs) = ([1.0; 2], [1.0; 2]);
        pcp.cf(&b, &mut hcof, &mut rhs);
        assert_eq!(hcof, [0.0, 0.0]);
        assert_eq!(rhs, [-2.0, 0.0]);
    }
}
