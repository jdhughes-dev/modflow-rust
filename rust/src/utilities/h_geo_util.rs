//! Hydrogeologic utilities (HGeoUtil.f90).

use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::sin_cos::sin_cos;

/// Effective hydraulic conductivity in the direction of the unit vector
/// (vg1, vg2, vg3), for a conductivity ellipsoid with principal values k11,
/// k22, and k33 rotated by the angles ang1, ang2, and ang3 (radians).
/// `iavgmeth` 0 is the harmonic mean, 1 the arithmetic mean.
#[allow(clippy::too_many_arguments)]
pub fn hyeff(
    k11: f64,
    k22: f64,
    k33: f64,
    ang1: f64,
    ang2: f64,
    ang3: f64,
    vg1: f64,
    vg2: f64,
    vg3: f64,
    iavgmeth: i32,
) -> f64 {
    let (s1, c1) = sin_cos(ang1);
    let (s2, c2) = sin_cos(ang2);
    let (s3, c3) = sin_cos(ang3);
    // rotation matrix, r[i][j] is the Fortran r(i+1, j+1)
    let r = [
        [c1 * c2, c1 * s2 * s3 - s1 * c3, -c1 * s2 * c3 - s1 * s3],
        [s1 * c2, s1 * s2 * s3 + c1 * c3, -s1 * s2 * c3 + c1 * s3],
        [s2, -c2 * s3, c2 * c3],
    ];
    // the unit vector in the ellipsoid's coordinates
    let ve1 = r[0][0] * vg1 + r[1][0] * vg2 + r[2][0] * vg3;
    let ve2 = r[0][1] * vg1 + r[1][1] * vg2 + r[2][1] * vg3;
    let ve3 = r[0][2] * vg1 + r[1][2] * vg2 + r[2][2] * vg3;
    let mut k = DZERO;
    if iavgmeth == 0 {
        let mut dnum = DONE;
        let mut d1 = ve1 * ve1;
        let mut d2 = ve2 * ve2;
        let mut d3 = ve3 * ve3;
        if ve1 != DZERO {
            dnum *= k11;
            d2 *= k11;
            d3 *= k11;
        }
        if ve2 != DZERO {
            dnum *= k22;
            d1 *= k22;
            d3 *= k22;
        }
        if ve3 != DZERO {
            dnum *= k33;
            d1 *= k33;
            d2 *= k33;
        }
        let denom = d1 + d2 + d3;
        if denom > DZERO {
            k = guarded_div(dnum, denom, denom > DZERO);
        }
    } else if iavgmeth == 1 {
        k = ve1 * ve1 * k11 + ve2 * ve2 * k22 + ve3 * ve3 * k33;
    }
    k
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unrotated_conductivity_along_each_axis_is_its_principal_value() {
        assert_eq!(hyeff(1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0), 1.0);
        assert_eq!(hyeff(1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0), 2.0);
        assert_eq!(hyeff(1.0, 2.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1), 3.0);
    }
}
