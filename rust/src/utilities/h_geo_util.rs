//! Hydrogeologic utilities (HGeoUtil.f90).

use crate::utilities::constants::{DEIGHT, DEM6, DFOUR, DONE, DPI, DTWO, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::linear_algebra_utils::Matrix;
use crate::utilities::math_util::{bessel_k0e, bessel_k1e};
use crate::utilities::pseudo_inverse::pinv;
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

/// Pseudo-skin of a well open over part of a confined layer: the steady
/// solution of Yildiz and Cinar (1997, eqs. A-24 to A-26, A-34, and A-36 to
/// A-38) for one or more open intervals with one well head. `hwd` is
/// (h / rw) sqrt(kh / kz); `hbd` and `hpd` the bottom height and length
/// (greater than zero) of each interval over h; `sd` the skin of each
/// interval. Returns the pseudo-skin and the flow fraction of each
/// interval.
pub fn pseudo_skin(hwd: f64, hbd: &[f64], hpd: &[f64], sd: &[f64]) -> (f64, Vec<f64>) {
    // bound on the series truncation error and limit on the number of terms
    let tol = DEM6;
    let mmax = 1.0e8;
    let nint = hpd.len();
    let mut hpmin = hpd[0];
    let mut hpt = DZERO;
    for &h in hpd {
        hpmin = hpmin.min(h);
        hpt += h;
    }
    // t[j][i] is the Fortran t(j+1, i+1)
    let mut t = vec![vec![DZERO; nint]; nint];
    let mut rz = vec![DZERO; nint];
    // K0 / K1 tends to one, so a term is at most 4 hwd / (pi n**3) and the
    // terms after m add less than tol to any coefficient
    let rm = (DFOUR * hwd / (DPI * DPI * DPI * (hpmin * hpmin) * tol)).sqrt();
    let m = rm.min(mmax) as i32 + 1;
    // series terms of the coefficients (eqs. A-25, A-26, A-36)
    for n in 1..=m {
        let rn = n as f64;
        let lam = rn * DPI / hwd;
        let c = bessel_k_ratio(lam) / (rn * rn * lam);
        for i in 0..nint {
            rz[i] = (rn * DPI * (hbd[i] + hpd[i])).sin() - (rn * DPI * hbd[i]).sin();
        }
        for i in 0..nint {
            for j in 0..=i {
                t[j][i] += c * rz[j] * rz[i];
            }
        }
    }
    // scale the coefficients and fill the lower triangle
    for i in 0..nint {
        for j in 0..=i {
            t[j][i] *= DTWO / (DPI * DPI * hpd[j] * hpd[i]);
            t[i][j] = t[j][i];
        }
    }
    // one interval carries all of the flow
    if nint == 1 {
        return (t[0][0], vec![DONE]);
    }
    // well head and interval flows (eq. A-24, with D = 0 and the skin of
    // each interval on the diagonal); the right-hand side is one in the
    // first row and zero elsewhere, so the solution is the first column of
    // the inverse
    let mut a = Matrix::zeros(nint + 1, nint + 1);
    for i in 0..nint {
        a.set(0, i + 1, DONE);
        a.set(i + 1, 0, DONE);
        for (j, tj) in t.iter().enumerate() {
            a.set(j + 1, i + 1, -tj[i]);
        }
        a.set(i + 1, i + 1, a.get(i + 1, i + 1) - sd[i] / hpd[i]);
    }
    let ainv = pinv(&a);
    // the well head is the total skin; remove the interval skins (eqs.
    // A-33, A-35)
    let mut sp = ainv.get(0, 0);
    let mut qd = vec![DZERO; nint];
    for i in 0..nint {
        qd[i] = ainv.get(i + 1, 0);
        sp -= qd[i] * sd[i] / hpt;
    }
    (sp, qd)
}

/// Pseudo-skin of a slanted well that crosses a confined layer of
/// thickness `h` over the length `lw` (not less than `h`), with the well
/// radius `rw` and the horizontal and vertical conductivities `kh` and `kv`:
/// Besson (1990, eq. 39), which reduces to eq. 23 for kh = kv.
pub fn slant_skin(h: f64, lw: f64, rw: f64, kh: f64, kv: f64) -> f64 {
    let alpha = (kh / kv).sqrt();
    let cos_theta = h / lw;
    let alpha2 = alpha * alpha;
    let gamma = (DONE / alpha2 + cos_theta * cos_theta * (DONE - DONE / alpha2)).sqrt();
    (DFOUR * rw / (lw * alpha * gamma)).ln()
        + cos_theta / gamma
            * ((lw * h).sqrt() / (DFOUR * rw) * DTWO * alpha * gamma.sqrt() / (DONE + DONE / gamma))
                .ln()
}

/// Ratio K0(z) / K1(z) of the modified Bessel functions, for z greater
/// than zero; the asymptotic series of each function for z >= 15, where
/// its error is about 1e-14.
fn bessel_k_ratio(z: f64) -> f64 {
    let zasym = 15.0;
    let nterm = 30;
    if z < zasym {
        return bessel_k0e(z) / bessel_k1e(z);
    }
    let (mut a0, mut a1, mut s0, mut s1) = (DONE, DONE, DONE, DONE);
    for k in 1..=nterm {
        let f = ((2 * k - 1) as f64) * ((2 * k - 1) as f64);
        a0 = -a0 * f / (k as f64 * DEIGHT * z);
        a1 = a1 * (DFOUR - f) / (k as f64 * DEIGHT * z);
        s0 += a0;
        s1 += a1;
    }
    s0 / s1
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

    #[test]
    fn vertical_well_has_no_slant_skin() {
        for kv in [1.0, 0.1, 0.01] {
            assert!(slant_skin(100.0, 100.0, 1.0, 1.0, kv).abs() < 1e-12);
        }
    }

    /// Besson (1990, Table 3), eq. 23 as printed, at h / rw of 100 and 1000
    #[test]
    fn slant_skin_matches_besson_table_3() {
        let lh = [1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 10.0, 20.0];
        let s100 = [0.0, -1.34, -2.13, -3.06, -3.62, -4.02, -5.09, -5.98];
        let s1000 = [0.0, -2.11, -3.28, -4.60, -5.35, -5.87, -7.16, -8.16];
        for i in 0..lh.len() {
            let sg = slant_skin(100.0, 100.0 * lh[i], 1.0, 1.0, 1.0);
            assert!((sg - s100[i]).abs() <= 0.01, "L/H {} sg {sg}", lh[i]);
            let sg = slant_skin(1000.0, 1000.0 * lh[i], 1.0, 1.0, 1.0);
            assert!((sg - s1000[i]).abs() <= 0.01, "L/H {} sg {sg}", lh[i]);
        }
    }

    #[test]
    fn slant_skin_grows_with_anisotropy() {
        let lw = 50.0 / (60.0f64).to_radians().cos();
        let mut prev = f64::MIN;
        for kv in [1.0, 1.0 / 3.0, 0.1, 0.01] {
            let sg = slant_skin(50.0, lw, 0.1, 1.0, kv);
            assert!(sg > prev, "kv {kv} sg {sg}");
            prev = sg;
        }
    }

    #[test]
    fn bessel_k_ratio_series_meet() {
        let below = bessel_k0e(15.0) / bessel_k1e(15.0);
        assert!((bessel_k_ratio(15.0) - below).abs() < 1e-12);
    }

    #[test]
    fn a_fully_open_interval_has_no_pseudo_skin() {
        let (sp, qd) = pseudo_skin(100.0, &[0.0], &[1.0], &[0.0]);
        assert!(sp.abs() < 1e-12);
        assert_eq!(qd, [1.0]);
    }

    #[test]
    fn two_intervals_split_the_flow_of_one() {
        // a screen over the middle half has the pseudo-skin of the same
        // screen split in two intervals that meet
        let (sp1, _) = pseudo_skin(50.0, &[0.25], &[0.5], &[0.0]);
        let (sp2, qd) = pseudo_skin(50.0, &[0.25, 0.5], &[0.25, 0.25], &[0.0, 0.0]);
        assert!(sp1 > 0.0);
        assert!((sp1 - sp2).abs() < 1e-3 * sp1, "{sp1} {sp2}");
        assert!((qd[0] + qd[1] - 1.0).abs() < 1e-10);
        assert!((qd[0] - qd[1]).abs() < 1e-10);
    }
}
