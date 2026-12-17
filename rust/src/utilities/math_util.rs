//! Math utilities (MathUtil.f90): get_perturbation, is_close, arange, the
//! root finders, and the modified Bessel functions K0 and K1.

use crate::utilities::constants::{
    DEM10, DEULER, DHALF, DONE, DPREC, DQUARTER, DTHREE, DTWO, DZERO,
};
use crate::utilities::guarded_div::guarded_div;

/// Perturbation for a numerical derivative at x (get_perturbation).
pub fn get_perturbation(x: f64) -> f64 {
    let a = x.abs();
    DPREC.sqrt() * (if a > DONE { a } else { DONE }) * DONE.copysign(x)
}

/// Zero of `f` in the interval (x0, x1) by Chandrupatla's method, to
/// within `epsa` (zero_ch).
pub fn zero_ch(x0: f64, x1: f64, f: &dyn Fn(f64) -> f64, epsa: f64) -> f64 {
    let epsm = f64::EPSILON;
    let mut b = x0;
    let mut a = x1;
    let mut c;
    let mut aminusb = a - b;
    let mut fb = f(b);
    let mut fa = f(a);
    let mut fc;
    let mut t = 5.0e-1;

    // a or b is the solution
    if fa == DZERO {
        return a;
    } else if fb == DZERO {
        return b;
    }

    loop {
        let xt = a - t * aminusb;
        let ft = f(xt);
        if ft.abs().copysign(fa) == ft {
            c = a;
            fc = fa;
            a = xt;
            fa = ft;
        } else {
            c = b;
            b = a;
            a = xt;
            fc = fb;
            fb = fa;
            fa = ft;
        }
        aminusb = a - b;
        let cminusb = c - b;
        let faminusfb = fa - fb;
        let fcminusfb = fc - fb;
        let mut xm = a;
        let mut fm = fa;
        if fb.abs() < fa.abs() {
            xm = b;
            fm = fb;
        }
        let tol = DTWO * epsm * xm.abs() + epsa;
        let tl = tol / cminusb.abs();
        if tl > 5.0e-1 || fm == DZERO {
            return xm;
        }
        let xi = guarded_div(aminusb, cminusb, true);
        let phi = guarded_div(faminusfb, fcminusfb, true);
        let philo = DONE - (DONE - xi).sqrt();
        let phihi = xi.sqrt();
        if phi > philo && phi < phihi {
            let racb = guarded_div(fa, fcminusfb, true);
            let rcab = guarded_div(fc, faminusfb, true);
            let rbca = guarded_div(fb, fc - fa, true);
            t = racb * (rcab - guarded_div(rbca * (c - a), aminusb, true));
            if t < tl {
                t = tl;
            } else {
                let tlc = DONE - tl;
                if t > tlc {
                    t = tlc;
                }
            }
        } else {
            t = 5.0e-1;
        }
    }
}

/// Zero of `f` in the interval (ax, bx), where f(ax) and f(bx) differ in
/// sign, by Brent's method, to within 4 * macheps * |x| + `tol` (zero_br).
pub fn zero_br(ax: f64, bx: f64, f: &dyn Fn(f64) -> f64, tol: f64) -> f64 {
    let eps = f64::EPSILON;
    let mut a = ax;
    let mut b = bx;
    let mut fa = f(a);
    let mut fb = f(b);
    let (mut c, mut fc, mut d, mut e) = (DZERO, DZERO, DZERO, DZERO);

    // a or b is the solution
    if fa == DZERO {
        return a;
    } else if fb == DZERO {
        return b;
    }

    if fa * (fb / fb.abs()) >= DZERO {
        panic!("f(ax) and f(bx) do not have different signs,");
    }

    let mut rs = true;
    loop {
        if rs {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }

        // as in the Fortran, also when either is NaN
        #[allow(clippy::neg_cmp_op_on_partial_ord)]
        if !(fc.abs() >= fb.abs()) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }

        let tol1 = DTWO * eps * b.abs() + DHALF * tol;
        let xm = DHALF * (c - b);
        if xm.abs() <= tol1 || fb == DZERO {
            return b;
        }

        // bisection unless interpolation is good enough
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let mut s = guarded_div(fb, fa, true);
            let mut p;
            let mut q;
            if a != c {
                // inverse quadratic interpolation
                q = guarded_div(fa, fc, true);
                let r = guarded_div(fb, fc, true);
                p = s * (DTWO * xm * q * (q - r) - (b - a) * (r - DONE));
                q = (q - DONE) * (r - DONE) * (s - DONE);
            } else {
                // linear interpolation
                p = DTWO * xm * s;
                q = DONE - s;
            }

            if p <= DZERO {
                p = -p;
            } else {
                q = -q;
            }
            s = e;
            e = d;
            if (DTWO * p) >= (DTHREE * xm * q - (tol1 * q).abs()) || p >= (DHALF * s * q).abs() {
                d = xm;
                e = d;
            } else {
                d = guarded_div(p, q, true);
            }
        } else {
            d = xm;
            e = d;
        }

        a = b;
        fa = fb;

        if d.abs() <= tol1 {
            if xm <= DZERO {
                b -= tol1;
            } else {
                b += tol1;
            }
        } else {
            b += d;
        }

        fb = f(b);
        rs = (fb * (fc / fc.abs())) > DZERO;
    }
}

/// Whether `a` and `b` are within `rtol` relative to the larger magnitude
/// or `atol`, whichever is larger (is_close, symmetric).
pub fn is_close(a: f64, b: f64, rtol: f64, atol: f64) -> bool {
    if a == b {
        return true;
    }
    let m = if b.abs() > a.abs() { b.abs() } else { a.abs() };
    let rt = rtol * m;
    let tol = if atol > rt { atol } else { rt };
    (a - b).abs() <= tol
}

/// Values from `start` by `step` up to but not including `stop`; none if
/// `step` is not positive (arange).
pub fn arange(start: f64, stop: f64, step: f64) -> Vec<f64> {
    if step <= DZERO {
        return Vec::new();
    }
    let n = ((stop - start) / step).ceil() as i64;
    let mut array = Vec::new();
    for i in 0..n {
        array.push(start + step * i as f64);
    }
    array
}

/// Modified Bessel function of the second kind of order zero, K0(x); the
/// largest value for x not greater than zero (bessel_k0).
pub fn bessel_k0(x: f64) -> f64 {
    if x <= DZERO {
        f64::MAX
    } else {
        (-x).exp() * bessel_k_scaled(0, x)
    }
}

/// Modified Bessel function of the second kind of order one, K1(x); the
/// largest value for x not greater than zero (bessel_k1).
pub fn bessel_k1(x: f64) -> f64 {
    if x <= DZERO {
        f64::MAX
    } else {
        (-x).exp() * bessel_k_scaled(1, x)
    }
}

/// Exponentially scaled exp(x) K0(x); the largest value for x not greater
/// than zero (bessel_k0e).
pub fn bessel_k0e(x: f64) -> f64 {
    if x <= DZERO {
        f64::MAX
    } else {
        bessel_k_scaled(0, x)
    }
}

/// Exponentially scaled exp(x) K1(x); the largest value for x not greater
/// than zero (bessel_k1e).
pub fn bessel_k1e(x: f64) -> f64 {
    if x <= DZERO {
        f64::MAX
    } else {
        bessel_k_scaled(1, x)
    }
}

/// Scaled modified Bessel function exp(x) K_nu(x) for nu = 0 or 1 and x
/// greater than zero (bessel_k_scaled): the trapezoid rule on
/// exp(-x (cosh t - 1)) cosh(nu t) for t from 0 to infinity (DLMF 10.32.9;
/// Trefethen and Weideman, 2014).
fn bessel_k_scaled(nu: i32, x: f64) -> f64 {
    // below xsmall, the leading terms of the series
    const XSMALL: f64 = DEM10;
    // largest step, and the step hfac / sqrt(x) for large x
    const HMAX: f64 = DQUARTER;
    const HFAC: f64 = 0.4;
    // relative size of the last term, and a limit on the number of terms
    const RTOL: f64 = 1.0e-18;
    const KMAX: i32 = 100000;
    if x < XSMALL {
        let v = if nu == 0 {
            -((DHALF * x).ln() + DEULER)
        } else {
            DONE / x
        };
        return v * x.exp();
    }
    // the step shrinks as 1 / sqrt(x) because the integrand narrows,
    // cosh(t) - 1 is written as 2 sinh(t / 2)**2 to keep its precision for
    // small t, and the sum stops past the peak of the integrand once the
    // terms are negligible
    let h = HMAX.min(HFAC / x.sqrt());
    let mut s = DHALF;
    for k in 1..=KMAX {
        let t = k as f64 * h;
        let sh = (DHALF * t).sinh();
        let e = DTWO * x * (sh * sh);
        let term = if nu == 0 {
            (-e).exp()
        } else {
            DHALF * ((t - e).exp() + (-t - e).exp())
        };
        s += term;
        if term < RTOL * s && e > DONE {
            break;
        }
    }
    h * s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perturbation_scales_with_x() {
        assert_eq!(DPREC.sqrt(), 2.0f64.powi(-26));
        assert_eq!(get_perturbation(0.5), 2.0f64.powi(-26));
        assert_eq!(get_perturbation(-4.0), -4.0 * 2.0f64.powi(-26));
    }

    #[test]
    fn root_finders_find_the_square_root_of_two() {
        let f = |x: f64| x * x - 2.0;
        let r = 2.0f64.sqrt();
        assert!((zero_br(0.0, 2.0, &f, 1.0e-12) - r).abs() < 1.0e-11);
        assert!((zero_ch(0.0, 2.0, &f, 1.0e-12) - r).abs() < 1.0e-11);
        assert_eq!(zero_br(2.0f64.sqrt(), 3.0, &|x| x - r, 1.0e-12), r);
    }

    #[test]
    fn bessel_functions_match_tabulated_values() {
        // Abramowitz and Stegun, table 9.8
        assert!((bessel_k0(1.0) - 0.421_024_438_240_708_3).abs() < 1.0e-14);
        assert!((bessel_k1(1.0) - 0.601_907_230_197_234_6).abs() < 1.0e-14);
        assert!((bessel_k0e(2.0) - 2.0f64.exp() * bessel_k0(2.0)).abs() < 1.0e-14);
        assert!((bessel_k1e(2.0) - 2.0f64.exp() * bessel_k1(2.0)).abs() < 1.0e-14);
        assert_eq!(bessel_k0(0.0), f64::MAX);
    }
}
