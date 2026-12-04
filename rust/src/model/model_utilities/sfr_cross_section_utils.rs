//! Wetted geometry and Manning flow of an SFR cross section of station and
//! height points (SfrCrossSectionUtils.f90).
//!
//! Segment i joins points i and i + 1. The Fortran fills an array with a
//! value for each segment and then sums it; here each segment is computed
//! as it is added, in the same order.

use crate::utilities::constants::{DHALF, DONE, DTWO, DTWOTHIRDS, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Width of the cross section (get_saturated_topwidth).
pub fn saturated_topwidth(stations: &[f64]) -> f64 {
    let npts = stations.len();
    if npts > 1 {
        stations[npts - 1] - stations[0]
    } else {
        stations[0]
    }
}

/// Depth at which the cross section has area a: bisection on
/// cross_section_area; direct for a single-station (rectangular) reach
/// (get_depth_for_area).
pub fn depth_for_area(stations: &[f64], heights: &[f64], a: f64) -> f64 {
    const MAXITER: usize = 200;
    if a <= DZERO {
        return DZERO;
    }
    if stations.len() < 2 {
        return if stations[0] > DZERO {
            guarded_div(a, stations[0], stations[0] > DZERO)
        } else {
            DZERO
        };
    }
    // bracket the depth; the area grows without bound above the highest
    // station, so doubling the upper bound ends
    let mut dlo = DZERO;
    let mut dhi = DONE;
    for _ in 0..MAXITER {
        if cross_section_area(stations, heights, dhi) >= a {
            break;
        }
        dlo = dhi;
        dhi *= DTWO;
    }
    // bisect until the bracket cannot be narrowed
    for _ in 0..MAXITER {
        let d = DHALF * (dlo + dhi);
        if d <= dlo || d >= dhi {
            break;
        }
        if cross_section_area(stations, heights, d) < a {
            dlo = d;
        } else {
            dhi = d;
        }
    }
    DHALF * (dlo + dhi)
}

/// Wetted top width at depth d (get_wetted_topwidth).
pub fn wetted_topwidth(stations: &[f64], heights: &[f64], d: f64) -> f64 {
    let mut w = DZERO;
    for i in 0..stations.len().saturating_sub(1) {
        let (x0, x1, _, _) =
            wetted_station(stations[i], stations[i + 1], heights[i], heights[i + 1], d);
        w += x1 - x0;
    }
    w
}

/// Wetted perimeter at depth d (get_wetted_perimeter).
pub fn wetted_perimeter(stations: &[f64], heights: &[f64], d: f64) -> f64 {
    let mut p = DZERO;
    for i in 0..stations.len().saturating_sub(1) {
        p += segment_perimeter(i, stations, heights, d);
    }
    p
}

/// Cross-sectional area at depth d (get_cross_section_area).
pub fn cross_section_area(stations: &[f64], heights: &[f64], d: f64) -> f64 {
    let mut a = DZERO;
    for i in 0..stations.len().saturating_sub(1) {
        a += segment_area(i, stations, heights, d);
    }
    a
}

/// Hydraulic radius at depth d (get_hydraulic_radius).
pub fn hydraulic_radius(stations: &[f64], heights: &[f64], d: f64) -> f64 {
    let p = wetted_perimeter(stations, heights, d);
    if p > DZERO {
        guarded_div(cross_section_area(stations, heights, d), p, p > DZERO)
    } else {
        DZERO
    }
}

/// Manning flow at depth d, summing the conveyance of each segment with
/// its own roughness (get_mannings_section).
#[allow(clippy::too_many_arguments)]
pub fn mannings_section(
    stations: &[f64],
    heights: &[f64],
    roughfracs: &[f64],
    roughness: f64,
    conv_fact: f64,
    slope: f64,
    d: f64,
) -> f64 {
    let mut conveyance = DZERO;
    let mut q = DZERO;
    if wetted_perimeter(stations, heights, d) > DZERO {
        for (i, &roughfrac) in roughfracs.iter().enumerate().take(stations.len() - 1) {
            let p = segment_perimeter(i, stations, heights, d);
            let r = roughness * roughfrac;
            if p * r > DZERO {
                let a = segment_area(i, stations, heights, d);
                let rh = guarded_div(a, p, p * r > DZERO);
                conveyance += guarded_div(a * rh.powf(DTWOTHIRDS), r, p * r > DZERO);
            }
        }
        q = conv_fact * conveyance * slope.sqrt();
    }
    q
}

/// Wetted perimeter of segment i, with the wetted part of a vertical
/// face at either end (get_wetted_perimeters).
fn segment_perimeter(i: usize, stations: &[f64], heights: &[f64], d: f64) -> f64 {
    let npts = stations.len();
    let (x0, x1, dmax, dmin) =
        wetted_station(stations[i], stations[i + 1], heights[i], heights[i + 1], d);
    let xlen = x1 - x0;
    let dlen = if xlen > DZERO {
        if d > dmax { dmax - dmin } else { d - dmin }
    } else if d > dmin {
        (if d < dmax { d } else { dmax }) - dmin
    } else {
        DZERO
    };
    let mut p = (xlen.powf(DTWO) + dlen.powf(DTWO)).sqrt();
    // vertical faces (determine_vert_neighbors and get_wet_vert_face)
    if i > 0 && stations[i - 1] == stations[i] && heights[i - 1] > heights[i] {
        p += if heights[i - 1] > d {
            d - heights[i]
        } else {
            heights[i - 1] - heights[i]
        };
    }
    if i + 2 < npts && stations[i + 2] == stations[i + 1] && heights[i + 2] > heights[i + 1] {
        p += if heights[i + 2] > d {
            d - heights[i + 1]
        } else {
            heights[i + 2] - heights[i + 1]
        };
    }
    p
}

/// Wetted area of segment i (get_cross_section_areas).
fn segment_area(i: usize, stations: &[f64], heights: &[f64], d: f64) -> f64 {
    let (x0, x1, dmax, dmin) =
        wetted_station(stations[i], stations[i + 1], heights[i], heights[i + 1], d);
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

/// Wetted ends of a segment at depth d, and its highest and lowest
/// heights (get_wetted_station).
pub fn wetted_station(mut x0: f64, mut x1: f64, d0: f64, d1: f64, d: f64) -> (f64, f64, f64, f64) {
    let dmin = if d0 < d1 { d0 } else { d1 };
    let dmax = if d0 > d1 { d0 } else { d1 };
    if d <= dmin {
        x1 = x0;
    } else if d >= dmax {
    } else {
        let xlen = x1 - x0;
        let dlen = d1 - d0;
        let slope = guarded_div(xlen, dlen, dlen != DZERO);
        let xt = x0 + slope * (d - d0);
        if d0 > d1 {
            x0 = xt;
        } else {
            x1 = xt;
        }
    }
    (x0, x1, dmax, dmin)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn v_channel() {
        // a 4 m wide, 2 m deep V
        let (st, ht) = ([0.0, 2.0, 4.0], [2.0, 0.0, 2.0]);
        assert_eq!(cross_section_area(&st, &ht, 1.0), 1.0);
        assert_eq!(wetted_topwidth(&st, &ht, 1.0), 2.0);
        assert_eq!(wetted_perimeter(&st, &ht, 1.0), 2.0 * 2.0_f64.sqrt());
        assert_eq!(saturated_topwidth(&st), 4.0);
        // a rectangle with vertical walls, each counted as a segment and as
        // the wetted face next to the bottom, as in the Fortran
        let (st, ht) = ([0.0, 0.0, 2.0, 2.0], [1.0, 0.0, 0.0, 1.0]);
        assert_eq!(wetted_perimeter(&st, &ht, 0.5), 4.0);
        assert_eq!(hydraulic_radius(&st, &ht, 0.5), 0.25);
    }

    #[test]
    fn depth_inverts_area() {
        let (st, ht) = ([0.0, 2.0, 4.0], [2.0, 0.0, 2.0]);
        let d = depth_for_area(&st, &ht, 1.0);
        assert!((d - 1.0).abs() < 1.0e-12);
        // above the highest station
        let a = cross_section_area(&st, &ht, 3.5);
        assert!((depth_for_area(&st, &ht, a) - 3.5).abs() < 1.0e-12);
        assert_eq!(depth_for_area(&[4.0], &[0.0], 2.0), 0.5);
        assert_eq!(depth_for_area(&st, &ht, 0.0), 0.0);
    }
}
