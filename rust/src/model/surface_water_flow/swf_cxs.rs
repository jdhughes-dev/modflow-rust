//! Cross sections (swf-cxs.f90).
//!
//! A reach with no cross section (`idcxs` 0, or no CXS input) is
//! hydraulically wide: a rectangle of the reach width.

pub mod ffi;

use crate::model::model_utilities::swf_cxs_utils::{
    composite_roughness, conveyance, cross_section_area, hydraulic_radius, saturated_topwidth,
    wetted_perimeter, wetted_topwidth,
};
use crate::utilities::constants::DTWOTHIRDS;

/// Cross-section points; the arrays are empty without CXS input.
pub struct Cxs<'a> {
    pub inunit: i32,
    /// first point of each cross section (1-based), and one past the last
    pub iacross: &'a [i32],
    pub xfraction: &'a [f64],
    pub height: &'a [f64],
    pub manfraction: &'a [f64],
}

impl Cxs<'_> {
    /// Range of the points of cross section `idcxs`, empty for a
    /// hydraulically wide reach (get_cross_section_info).
    fn points(&self, idcxs: i32) -> std::ops::Range<usize> {
        if self.inunit == 0 || idcxs == 0 {
            0..0
        } else if idcxs > 0 {
            let i = idcxs as usize;
            self.iacross[i - 1] as usize - 1..self.iacross[i] as usize - 1
        } else {
            0..1
        }
    }

    /// Flow area at a depth (get_area).
    pub fn area(&self, idcxs: i32, width: f64, depth: f64) -> f64 {
        let r = self.points(idcxs);
        if r.is_empty() {
            width * depth
        } else {
            cross_section_area(&self.xfraction[r.clone()], &self.height[r], width, depth)
        }
    }

    /// Wetted perimeter at a depth (cxs_wetted_perimeter).
    pub fn wetted_perimeter(&self, idcxs: i32, width: f64, depth: f64) -> f64 {
        let r = self.points(idcxs);
        if r.is_empty() {
            width
        } else {
            wetted_perimeter(&self.xfraction[r.clone()], &self.height[r], width, depth)
        }
    }

    /// Composite roughness at a depth (get_roughness).
    pub fn roughness(&self, idcxs: i32, width: f64, depth: f64, rough: f64) -> f64 {
        let r = self.points(idcxs);
        if r.is_empty() {
            rough
        } else {
            composite_roughness(
                depth,
                width,
                rough,
                &self.xfraction[r.clone()],
                &self.height[r.clone()],
                &self.manfraction[r],
                0,
            )
        }
    }

    /// Conveyance at a depth, a * rh^(2/3) / roughness (cxs_conveyance).
    pub fn conveyance(&self, idcxs: i32, width: f64, depth: f64, rough: f64) -> f64 {
        let r = self.points(idcxs);
        if r.is_empty() {
            let a = depth * width;
            let rh = depth;
            a * rh.powf(DTWOTHIRDS) / rough
        } else {
            conveyance(
                &self.xfraction[r.clone()],
                &self.height[r.clone()],
                &self.manfraction[r],
                width,
                rough,
                depth,
            )
        }
    }

    /// Hydraulic radius at a depth, given the flow area or not
    /// (get_hydraulic_radius).
    pub fn hydraulic_radius(&self, idcxs: i32, width: f64, depth: f64, area: Option<f64>) -> f64 {
        let r = self.points(idcxs);
        let a = match area {
            Some(a) => a,
            None => self.area(idcxs, width, depth),
        };
        if r.is_empty() {
            a / width
        } else {
            hydraulic_radius(&self.xfraction[r.clone()], &self.height[r], width, depth)
        }
    }

    /// Wetted top width at a depth (get_wetted_top_width).
    pub fn wetted_top_width(&self, idcxs: i32, width: f64, depth: f64) -> f64 {
        let r = self.points(idcxs);
        if r.is_empty() {
            width
        } else {
            wetted_topwidth(&self.xfraction[r.clone()], &self.height[r], width, depth)
        }
    }

    /// Top width of the full cross section (get_maximum_top_width).
    pub fn maximum_top_width(&self, idcxs: i32, width: f64) -> f64 {
        let r = self.points(idcxs);
        if r.is_empty() {
            width
        } else {
            saturated_topwidth(&self.xfraction[r], width)
        }
    }
}
