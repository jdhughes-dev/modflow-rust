//! Wetted geometry, roughness, and conveyance of an SWF cross section
//! (SwfCxsUtils.f90).
//!
//! A cross section is given as station fractions of the reach width
//! (`xf`), heights (`h`), and roughness fractions (`rf`). Segment i joins
//! points i and i + 1. The Fortran fills an array with a value for each
//! segment and then sums it; here each segment is computed as it is added,
//! in the same order. The depth-from-flow and Manning flow functions are
//! not used by SWF and are not ported.

use crate::model::model_utilities::sfr_cross_section_utils::wetted_station;
use crate::utilities::constants::{DHALF, DONE, DTHREE, DTWO, DTWOTHIRDS, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Width between the first and last stations (get_saturated_topwidth).
pub fn saturated_topwidth(xf: &[f64], width: f64) -> f64 {
    let npts = xf.len();
    if npts > 1 {
        xf[npts - 1] * width - xf[0] * width
    } else {
        xf[0] * width
    }
}

/// Wetted top width at depth d (get_wetted_topwidth).
pub fn wetted_topwidth(xf: &[f64], h: &[f64], width: f64, d: f64) -> f64 {
    let mut w = DZERO;
    for i in 0..xf.len() - 1 {
        let (x0, x1, _, _) = wetted_station(xf[i] * width, xf[i + 1] * width, h[i], h[i + 1], d);
        w += x1 - x0;
    }
    w
}

/// Wetted perimeter at depth d (get_wetted_perimeter).
pub fn wetted_perimeter(xf: &[f64], h: &[f64], width: f64, d: f64) -> f64 {
    let mut p = DZERO;
    for i in 0..xf.len() - 1 {
        p += segment_perimeter(i, xf, h, width, d);
    }
    p
}

/// Cross-sectional area at depth d (get_cross_section_area).
pub fn cross_section_area(xf: &[f64], h: &[f64], width: f64, d: f64) -> f64 {
    let mut a = DZERO;
    for i in 0..xf.len() - 1 {
        a += segment_area(i, xf, h, width, d);
    }
    a
}

/// Conveyance at depth d, a * rh^(2/3) / roughness (get_conveyance).
pub fn conveyance(xf: &[f64], h: &[f64], rf: &[f64], width: f64, rough: f64, d: f64) -> f64 {
    if is_rectangular(xf) {
        rectangular_conveyance(xf, h, rf, width, rough, d)
    } else {
        composite_conveyance(xf, h, rf, width, rough, d)
    }
}

/// Roughness of the wetted cross section, the perimeter-weighted mean of
/// the segment roughnesses, linear (`linmeth` 0) or nonlinear (1)
/// (calc_composite_roughness).
pub fn composite_roughness(
    depth: f64,
    width: f64,
    rough: f64,
    xf: &[f64],
    h: &[f64],
    rf: &[f64],
    linmeth: i32,
) -> f64 {
    let npts = xf.len();
    let (exp1, exp2) = if linmeth == 0 {
        (DONE, DONE)
    } else {
        (1.5, DTWO / DTHREE)
    };
    let mut rc = rough;
    if depth > DZERO && npts > 1 {
        let mut wp = DZERO;
        rc = DZERO;
        for (i, &f) in rf.iter().enumerate().take(npts - 1) {
            let p = segment_perimeter(i, xf, h, width, depth);
            rc += (rough * f).powf(exp1) * p;
            wp += p;
        }
        if wp > DZERO {
            rc = guarded_div(rc, wp, wp > DZERO).powf(exp2);
        } else {
            rc = rough;
        }
    }
    rc
}

/// Hydraulic radius at depth d (get_hydraulic_radius_xf).
pub fn hydraulic_radius(xf: &[f64], h: &[f64], width: f64, d: f64) -> f64 {
    let p = wetted_perimeter(xf, h, width, d);
    if p > DZERO {
        guarded_div(cross_section_area(xf, h, width, d), p, p > DZERO)
    } else {
        DZERO
    }
}

/// Conveyance of a rectangular section with one mean roughness
/// (get_rectangular_conveyance).
fn rectangular_conveyance(
    xf: &[f64],
    h: &[f64],
    rf: &[f64],
    width: f64,
    rough: f64,
    d: f64,
) -> f64 {
    let a = cross_section_area(xf, h, width, d);
    let p = wetted_perimeter(xf, h, width, d);
    let ravg = if has_uniform_resistance(rf) {
        rough * rf[0]
    } else {
        composite_roughness(d, width, rough, xf, h, rf, 0)
    };
    if p > DZERO {
        let rh = guarded_div(a, p, p > DZERO);
        a / ravg * rh.powf(DTWOTHIRDS)
    } else {
        DZERO
    }
}

/// Sum of the segment conveyances (get_composite_conveyance).
fn composite_conveyance(xf: &[f64], h: &[f64], rf: &[f64], width: f64, rough: f64, d: f64) -> f64 {
    let mut c = DZERO;
    for (i, &f) in rf.iter().enumerate().take(xf.len() - 1) {
        let a = segment_area(i, xf, h, width, d);
        let p = segment_perimeter(i, xf, h, width, d);
        let rc = f * rough;
        let mut cn = DZERO;
        if p > DZERO {
            let rh = guarded_div(a, p, p > DZERO);
            cn = a / rc * rh.powf(DTWOTHIRDS);
        }
        c += cn;
    }
    c
}

/// Four points with vertical sides (is_rectangular).
fn is_rectangular(xf: &[f64]) -> bool {
    xf.len() == 4 && xf[0] == xf[1] && xf[2] == xf[3]
}

/// The first three roughness fractions are equal (has_uniform_resistance).
fn has_uniform_resistance(rf: &[f64]) -> bool {
    let mut rmin = rf[0];
    let mut rmax = rf[0];
    for &r in &rf[1..3] {
        if r < rmin {
            rmin = r;
        }
        if r > rmax {
            rmax = r;
        }
    }
    rmin == rmax
}

/// Wetted perimeter of segment i (get_wetted_perimeters).
fn segment_perimeter(i: usize, xf: &[f64], h: &[f64], width: f64, d: f64) -> f64 {
    let (x0, x1, dmax, dmin) = wetted_station(xf[i] * width, xf[i + 1] * width, h[i], h[i + 1], d);
    let xlen = x1 - x0;
    let dlen = if xlen > DZERO {
        if d > dmax { dmax - dmin } else { d - dmin }
    } else if d > dmin {
        (if d < dmax { d } else { dmax }) - dmin
    } else {
        DZERO
    };
    (xlen.powf(DTWO) + dlen.powf(DTWO)).sqrt()
}

/// Wetted area of segment i (get_cross_section_areas).
fn segment_area(i: usize, xf: &[f64], h: &[f64], width: f64, d: f64) -> f64 {
    let (x0, x1, dmax, dmin) = wetted_station(xf[i] * width, xf[i + 1] * width, h[i], h[i + 1], d);
    let xlen = x1 - x0;
    let mut a = DZERO;
    if xlen > DZERO {
        if d > dmax {
            a = xlen * (d - dmax);
        }
        if dmax != dmin && d > dmin {
            if d < dmax {
                a += DHALF * (d - dmin) * xlen;
            } else {
                a += DHALF * (dmax - dmin) * xlen;
            }
        }
    }
    a
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rectangular_channel() {
        // 10 wide, banks 2 high, depth 1, roughness 0.1
        let xf = [0.0, 0.0, 1.0, 1.0];
        let h = [2.0, 0.0, 0.0, 2.0];
        let rf = [1.0, 1.0, 1.0, 1.0];
        assert_eq!(cross_section_area(&xf, &h, 10.0, 1.0), 10.0);
        assert_eq!(wetted_perimeter(&xf, &h, 10.0, 1.0), 12.0);
        assert_eq!(wetted_topwidth(&xf, &h, 10.0, 1.0), 10.0);
        assert_eq!(saturated_topwidth(&xf, 10.0), 10.0);
        let c = conveyance(&xf, &h, &rf, 10.0, 0.1, 1.0);
        assert_eq!(c, 10.0 / 0.1 * (10.0f64 / 12.0).powf(DTWOTHIRDS));
    }

    #[test]
    fn v_channel_roughness_is_the_wetted_mean() {
        // sides of roughness fractions 1 and 3 wetted equally
        let xf = [0.0, 0.5, 1.0];
        let h = [1.0, 0.0, 1.0];
        let rf = [1.0, 3.0, 1.0];
        let rc = composite_roughness(0.5, 2.0, 0.01, &xf, &h, &rf, 0);
        assert!((rc - 0.02).abs() < 1e-15);
    }
}
