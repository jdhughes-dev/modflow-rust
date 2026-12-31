//! Evapotranspiration package (gwf-evt.f90).

pub mod ffi;

use super::gwf_rch::has_cell;
use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::{DONE, DZERO, IWETLAKE};
use crate::utilities::guarded_div::guarded_div;

/// ET surface, maximum rate, and extinction depth of each boundary, and
/// the segments of the rate-depth curve.
pub struct Evapotranspiration<'a> {
    pub surface: &'a [f64],
    pub rate: &'a [f64],
    pub depth: &'a [f64],
    /// number of segments, and for each boundary the proportions of depth
    /// and rate at the bottom of each segment but the last (`nseg - 1`
    /// each, empty for one segment)
    pub nseg: i32,
    pub pxdp: &'a [f64],
    pub petm: &'a [f64],
    /// proportion of the rate with the head at or above the surface, empty
    /// when not specified
    pub petm0: &'a [f64],
    pub area: &'a [f64],
}

impl Evapotranspiration<'_> {
    /// Diagonal and right-hand side terms of a boundary with maximum flow
    /// `c` at head `h` below the surface `s`.
    fn segment_terms(&self, i: usize, c: f64, s: f64, h: f64, petm0: Option<f64>) -> (f64, f64) {
        let d = s - h;
        let x = self.depth[i];
        if self.nseg > 1 {
            let nm1 = (self.nseg - 1) as usize;
            // find the segment that holds the depth of the head below the
            // surface; proportions are at its upper (1) and lower (2) ends
            let mut pxdp1 = DZERO;
            let mut petm1 = petm0.unwrap_or(DONE);
            let mut pxdp2 = DZERO;
            let mut petm2 = DZERO;
            for iseg in 1..=self.nseg {
                if iseg < self.nseg {
                    let k = (iseg - 1) as usize + nm1 * i;
                    pxdp2 = self.pxdp[k];
                    petm2 = self.petm[k];
                } else {
                    pxdp2 = DONE;
                    petm2 = DZERO;
                }
                if d <= pxdp2 * x {
                    break;
                }
                pxdp1 = pxdp2;
                petm1 = petm2;
            }
            // called only when the depth below the surface is less than x,
            // so x is positive
            let ok = s - h < x;
            let thcof = guarded_div(-(petm1 - petm2) * c, (pxdp2 - pxdp1) * x, ok);
            let trhs = thcof * (s - pxdp1 * x) + petm1 * c;
            (thcof, trhs)
        } else {
            let ok = s - h < x;
            (guarded_div(-c, x, ok), c - guarded_div(c * s, x, ok))
        }
    }
}

/// Diagonal and right-hand side terms of each boundary (evt_cf); the
/// cells to use are found as for recharge.
pub fn cf(
    b: &Boundaries,
    nodesontop: &[i32],
    e: &Evapotranspiration,
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    for i in 0..b.nbound() {
        rhs[i] = DZERO;
        hcof[i] = DZERO;
        if !has_cell(b, nodesontop, i) {
            continue;
        }
        let n = b.nodelist[i] as usize - 1;
        if b.ibound[n] <= 0 || b.ibound[n] == IWETLAKE {
            continue;
        }
        let c = b.mult(e.rate[i] * e.area[n], i);
        let s = e.surface[i];
        let h = b.xnew[n];
        let petm0 = if e.petm0.is_empty() {
            None
        } else {
            Some(e.petm0[i])
        };
        if h >= s {
            // at or above the surface, the rate is constant
            rhs[i] += match petm0 {
                Some(p) => p * c,
                None => c,
            };
        } else if s - h < e.depth[i] {
            let (thcof, trhs) = e.segment_terms(i, c, s, h, petm0);
            rhs[i] += trhs;
            hcof[i] += thcof;
        }
    }
}

/// Whether the depth proportions `pxdp` (`nseg - 1` for each of `nbound`
/// boundaries) of a rate-depth curve of `nseg` segments lie between 0 and 1
/// and increase (check_pxdp); the Fortran reports any that do not.
pub fn pxdp_valid(pxdp: &[f64], nseg: usize, nbound: usize) -> bool {
    let nm1 = nseg.saturating_sub(1);
    for n in 0..nbound {
        let mut pxdp1 = DZERO;
        for i in 0..nseg {
            let pxdp2 = if i + 1 < nseg {
                let v = pxdp[n * nm1 + i];
                if v <= DZERO || v >= DONE {
                    return false;
                }
                v
            } else {
                DONE
            };
            if pxdp2 - pxdp1 < DZERO {
                return false;
            }
            pxdp1 = pxdp2;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pxdp_must_rise_from_zero_to_one() {
        assert!(pxdp_valid(&[0.2, 0.6, 0.1, 0.9], 3, 2));
        assert!(!pxdp_valid(&[0.6, 0.2], 3, 1));
        assert!(!pxdp_valid(&[0.0, 0.5], 3, 1));
        assert!(!pxdp_valid(&[0.5, 1.0], 3, 1));
        assert!(pxdp_valid(&[], 1, 4));
    }

    fn boundaries<'a>(xnew: &'a [f64]) -> Boundaries<'a> {
        Boundaries {
            nodelist: &[1, 2, 3],
            ibound: &[1, 1, 1],
            xnew,
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        }
    }

    #[test]
    fn rate_falls_linearly_to_the_extinction_depth() {
        // above the surface, half way down, and below the extinction depth
        let xnew = [11.0, 8.0, 5.0];
        let e = Evapotranspiration {
            surface: &[10.0; 3],
            rate: &[0.01; 3],
            depth: &[4.0; 3],
            nseg: 1,
            pxdp: &[],
            petm: &[],
            petm0: &[],
            area: &[100.0; 3],
        };
        let mut hcof = [9.0; 3];
        let mut rhs = [9.0; 3];
        cf(&boundaries(&xnew), &[], &e, &mut hcof, &mut rhs);
        assert_eq!(hcof, [0.0, -0.25, 0.0]);
        assert_eq!(rhs, [1.0, 1.0 - 1.0 * 10.0 / 4.0, 0.0]);
        // the flow, hcof h - rhs, is half the maximum
        assert_eq!(hcof[1] * 8.0 - rhs[1], -0.5);
    }

    #[test]
    fn segments_set_the_rate_between_their_ends() {
        // two segments meeting at half the depth and a quarter of the rate
        let xnew = [9.0, 7.0];
        let e = Evapotranspiration {
            surface: &[10.0; 2],
            rate: &[0.01; 2],
            depth: &[4.0; 2],
            nseg: 2,
            pxdp: &[0.5, 0.5],
            petm: &[0.25, 0.25],
            petm0: &[],
            area: &[100.0; 2],
        };
        let b = Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 1],
            xnew: &xnew,
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let mut hcof = [0.0; 2];
        let mut rhs = [0.0; 2];
        cf(&b, &[], &e, &mut hcof, &mut rhs);
        // depth 1: first segment, 1 - 0.75 * 1 / 2 of the maximum
        assert!((hcof[0] * 9.0 - rhs[0] + 0.625).abs() < 1.0e-14);
        // depth 3: second segment, 0.25 * (1 - 1 / 2) of the maximum
        assert!((hcof[1] * 7.0 - rhs[1] + 0.125).abs() < 1.0e-14);
    }
}
