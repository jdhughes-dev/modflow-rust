//! Smoothing and saturation functions (SmoothingModule).
//!
//! Each function keeps the operation order of the Fortran it replaces, so
//! results match bit for bit. Fortran `x**DTWO` is written `x.powf(DTWO)`.

use crate::utilities::constants::*;
use crate::utilities::guarded_div::guarded_div;

pub mod ffi;

/// S curve between x = 0 and x = range; returns (y, dydx).
pub fn s_scurve(x: f64, range: f64) -> (f64, f64) {
    let s = if range < DPREC { DPREC } else { range };
    let mut xs = x / s;
    if xs < DZERO {
        xs = DZERO;
    }
    if xs <= DZERO {
        (DZERO, DZERO)
    } else if xs < DONE {
        let y = -DTWO * xs.powf(DTHREE) + DTHREE * xs.powf(DTWO);
        let dydx = -DSIX * xs.powf(DTWO) + DSIX * xs;
        (y, dydx)
    } else {
        (DONE, DZERO)
    }
}

/// S curve with dy/dx = 0 at x = 0 and dy/dx = 1 at x = range; returns (y, dydx).
pub fn s_cubic_linear(x: f64, range: f64) -> (f64, f64) {
    let s = if range < DPREC { DPREC } else { range };
    let mut xs = x / s;
    if xs < DZERO {
        xs = DZERO;
    }
    if xs <= DZERO {
        (DZERO, DZERO)
    } else if xs < DONE {
        let y = -DONE * xs.powf(DTHREE) + DTWO * xs.powf(DTWO);
        let dydx = -DTHREE * xs.powf(DTWO) + DFOUR * xs;
        (y, dydx)
    } else {
        (DONE, DZERO)
    }
}

/// Smoothed ramp, a C1 approximation of max(x, 0); returns (y, dydx).
pub fn s_ramp(x: f64, range: f64) -> (f64, f64) {
    let s = if range < DPREC { DPREC } else { range };
    let xs = x / s;
    if xs <= DZERO {
        (DZERO, DZERO)
    } else if xs < DONE {
        (x * xs * (DTWO - xs), xs * (DFOUR - DTHREE * xs))
    } else {
        (x, DONE)
    }
}

/// Clamp x and range to DPREC, as the Fortran does in place.
pub fn clamp_prec(x: f64, range: f64) -> (f64, f64) {
    let range = if range < DPREC { DPREC } else { range };
    let x = if x < DPREC { DPREC } else { x };
    (x, range)
}

/// Cubic smoothing between 0 and 1; x and range must already be clamped.
pub fn s_cubic(x: f64, range: f64) -> (f64, f64) {
    let s = range;
    let aa = -DSIX / s.powf(DTHREE);
    let bb = -DSIX / s.powf(DTWO);
    let cof1 = x.powf(DTWO);
    let cof2 = -(DTWO * x) / s.powf(DTHREE);
    let cof3 = DTHREE / s.powf(DTWO);
    let mut y = cof1 * (cof2 + cof3);
    let mut dydx = aa * x.powf(DTWO) - bb * x;
    if x <= DZERO {
        y = DZERO;
        dydx = DZERO;
    } else if (x - s) > -DPREC {
        y = DONE;
        dydx = DZERO;
    }
    (y, dydx)
}

/// Linear smoothing between 0 and 1; x and range must already be clamped.
pub fn s_linear(x: f64, range: f64) -> (f64, f64) {
    let s = range;
    let y = DONE - (s - x) / s;
    let dydx = DONE / s;
    if y > DONE { (DONE, DZERO) } else { (y, dydx) }
}

/// Quadratic smoothing between 0 and 1; x and range must already be clamped.
pub fn s_quadratic(x: f64, range: f64) -> (f64, f64) {
    let s = range;
    let y = x.powf(DTWO) / s.powf(DTWO);
    let dydx = DTWO * x / s.powf(DTWO);
    if y > DONE { (DONE, DZERO) } else { (y, dydx) }
}

/// Smooth channel variables during drying; returns (smooth, dwdh).
pub fn s_ch_smooth(d: f64) -> (f64, f64) {
    let s = DEM5;
    let x = d;
    let diff = x - s;
    if diff > DZERO {
        (DONE, DZERO)
    } else {
        let aa = -DONE / s.powf(DTWO);
        let ad = -DTWO / s.powf(DTWO);
        let b = DTWO / s;
        let mut y = aa * x.powf(DTWO) + b * x;
        let mut dwdh = ad * x + b;
        if x <= DZERO {
            y = DZERO;
            dwdh = DZERO;
        } else if diff > -DEM14 {
            y = DONE;
            dwdh = DZERO;
        }
        (y, dwdh)
    }
}

/// Linear saturation between bot and top.
pub fn s_linear_saturation(top: f64, bot: f64, x: f64) -> f64 {
    let b = top - bot;
    if x < bot {
        DZERO
    } else if x > top {
        DONE
    } else {
        (x - bot) / b
    }
}

/// Cubic saturation between bot and top (default eps 1e-2).
pub fn s_cubic_saturation(top: f64, bot: f64, x: f64, eps: Option<f64>) -> f64 {
    let teps = eps.unwrap_or(DEM2);
    let w = x - bot;
    let b = top - bot;
    let s = teps * b;
    let cof1 = DONE / s.powf(DTWO);
    let cof2 = DTWO / s;
    if w < DZERO {
        DZERO
    } else if w < s {
        -cof1 * w.powf(DTHREE) + cof2 * w.powf(DTWO)
    } else if w < (b - s) {
        w / b
    } else if w < b {
        DONE + cof1 * (b - w).powf(DTHREE) - cof2 * (b - w).powf(DTWO)
    } else {
        DONE
    }
}

/// Quadratic saturation between bot and top (default eps 1e-6).
pub fn s_quadratic_saturation(top: f64, bot: f64, x: f64, eps: Option<f64>) -> f64 {
    let teps = eps.unwrap_or(DEM6);
    let b = top - bot;
    if b > DZERO {
        let br = if x < bot {
            DZERO
        } else if x > top {
            DONE
        } else {
            (x - bot) / b
        };
        let av = DONE / (DONE - teps);
        let bri = DONE - br;
        if br < teps {
            guarded_div(av * DHALF * (br * br), teps, br < teps)
        } else if br < (DONE - teps) {
            av * br + DHALF * (DONE - av)
        } else if br < DONE {
            DONE - guarded_div(
                av * DHALF * (bri * bri),
                teps,
                br >= DONE - teps && br < DONE,
            )
        } else {
            DONE
        }
    } else if x < bot {
        DZERO
    } else {
        DONE
    }
}

/// van Genuchten saturation between 0 and 1.
pub fn s_van_genuchten_saturation(
    top: f64,
    bot: f64,
    x: f64,
    alpha: f64,
    beta: f64,
    sr: f64,
) -> f64 {
    let b = top - bot;
    let pc = (DHALF * b) - x;
    if pc <= DZERO {
        DZERO
    } else {
        let gamma = DONE - (DONE / beta);
        let mut seff = (DONE + (alpha * pc).powf(beta)).powf(gamma);
        seff = DONE / seff;
        seff * (DONE - sr) + sr
    }
}

/// Derivative of the quadratic saturation function (default eps 1e-6).
pub fn s_quadratic_saturation_derivative(top: f64, bot: f64, x: f64, eps: Option<f64>) -> f64 {
    let teps = eps.unwrap_or(DEM6);
    let b = top - bot;
    let br = if x < bot {
        DZERO
    } else if x > top {
        DONE
    } else {
        (x - bot) / b
    };
    let av = DONE / (DONE - teps);
    let bri = DONE - br;
    let y = if br < teps {
        guarded_div(av * br, teps, br < teps)
    } else if br < (DONE - teps) {
        av
    } else if br < DONE {
        guarded_div(av * bri, teps, br >= DONE - teps && br < DONE)
    } else {
        DZERO
    };
    y / b
}

/// Cubic saturation with coefficients c1 and c2 (defaults -2 and 3).
pub fn s_q_saturation(top: f64, bot: f64, x: f64, c1: Option<f64>, c2: Option<f64>) -> f64 {
    let mut cof1 = c1.unwrap_or(-DTWO);
    let mut cof2 = c2.unwrap_or(DTHREE);
    let w = x - bot;
    let b = top - bot;
    let s = w / b;
    cof1 /= b.powf(DTHREE);
    cof2 /= b.powf(DTWO);
    if s < DZERO {
        DZERO
    } else if s < DONE {
        cof1 * w.powf(DTHREE) + cof2 * w.powf(DTWO)
    } else {
        DONE
    }
}

/// Derivative of s_q_saturation with respect to x.
pub fn s_q_saturation_derivative(
    top: f64,
    bot: f64,
    x: f64,
    c1: Option<f64>,
    c2: Option<f64>,
) -> f64 {
    let mut cof1 = c1.unwrap_or(-DTWO);
    let mut cof2 = c2.unwrap_or(DTHREE);
    let w = x - bot;
    let b = top - bot;
    let s = w / b;
    cof1 = cof1 * DTHREE / b.powf(DTHREE);
    cof2 = cof2 * DTWO / b.powf(DTWO);
    if s < DZERO {
        DZERO
    } else if s < DONE {
        cof1 * w.powf(DTWO) + cof2 * w
    } else {
        DZERO
    }
}

/// Hyperbolic smoothing of a slope change at xi (default ta 1e-8).
pub fn s_slope(x: f64, xi: f64, yi: f64, sm: f64, sp: f64, ta: Option<f64>) -> f64 {
    let a = ta.unwrap_or(DEM8);
    let b = a / (DTWO.sqrt() - DONE);
    let dx = x - xi;
    let xm = DHALF * (x + xi - (dx.powf(DTWO) + b.powf(DTWO) - a.powf(DTWO)).sqrt());
    let xp = DHALF * (x + xi + (dx.powf(DTWO) + b.powf(DTWO) - a.powf(DTWO)).sqrt());
    let ym = sm * (xm - xi);
    let yp = sp * (xp - xi);
    yi + ym + yp
}

/// Derivative of s_slope.
pub fn s_slope_derivative(x: f64, xi: f64, sm: f64, sp: f64, ta: Option<f64>) -> f64 {
    let a = ta.unwrap_or(DEM8);
    let b = a / (DTWO.sqrt() - DONE);
    let dx = x - xi;
    let mu = (dx.powf(DTWO) + b.powf(DTWO) - a.powf(DTWO)).sqrt();
    let rho = dx / mu;
    DHALF * (sm + sp) - DHALF * rho * (sm - sp)
}

/// Quadratic smoothing of max(x, xi) over xi +/- omega/2 (default omega 1e-6).
pub fn s_quadratic0sp(x: f64, xi: f64, tomega: Option<f64>) -> f64 {
    let omega = tomega.unwrap_or(DEM6);
    let epsilon = DHALF * omega;
    let dx = x - xi;
    if dx < -epsilon {
        xi
    } else if dx < epsilon {
        (dx.powf(DTWO) / (DFOUR * epsilon)) + DHALF * dx + (epsilon / DFOUR) + xi
    } else {
        x
    }
}

/// Derivative of s_quadratic0sp.
pub fn s_quadratic0sp_derivative(x: f64, xi: f64, tomega: Option<f64>) -> f64 {
    let omega = tomega.unwrap_or(DEM6);
    let epsilon = DHALF * omega;
    let dx = x - xi;
    if dx < -epsilon {
        DZERO
    } else if dx < epsilon {
        (dx / omega) + DHALF
    } else {
        DONE
    }
}

/// Quadratic smoothing of a slope change at xi (default omega 1e-6).
pub fn s_quadratic_slope(x: f64, xi: f64, yi: f64, sm: f64, sp: f64, tomega: Option<f64>) -> f64 {
    let omega = tomega.unwrap_or(DEM6);
    let epsilon = DHALF * omega;
    let dx = x - xi;
    let y = if dx < -epsilon {
        sm * dx
    } else if dx < epsilon {
        let c = dx / epsilon;
        DHALF * epsilon * (DHALF * (sp - sm) * (DONE + c.powf(DTWO)) + (sm + sp) * c)
    } else {
        sp * dx
    };
    y + yi
}

/// Derivative of s_quadratic_slope.
pub fn s_quadratic_slope_derivative(x: f64, xi: f64, sm: f64, sp: f64, tomega: Option<f64>) -> f64 {
    let omega = tomega.unwrap_or(DEM6);
    let epsilon = DHALF * omega;
    let dx = x - xi;
    if dx < -epsilon {
        sm
    } else if dx < epsilon {
        let c = dx / epsilon;
        DHALF * ((sp - sm) * c + (sm + sp))
    } else {
        sp
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ramp_is_exact_outside_transition() {
        assert_eq!(s_ramp(-1.0, 0.1), (0.0, 0.0));
        assert_eq!(s_ramp(2.0, 0.1), (2.0, 1.0));
    }

    #[test]
    fn quadratic_saturation_limits() {
        assert_eq!(s_quadratic_saturation(1.0, 0.0, -1.0, None), 0.0);
        assert_eq!(s_quadratic_saturation(1.0, 0.0, 2.0, None), 1.0);
        let y = s_quadratic_saturation(1.0, 0.0, 0.5, None);
        assert!((y - 0.5).abs() < 1.0e-12);
    }

    #[test]
    fn quadratic_saturation_derivative_matches_fd() {
        let h = 1.0e-7;
        for x in [0.1, 0.5, 0.9] {
            let fd = (s_quadratic_saturation(1.0, 0.0, x + h, None)
                - s_quadratic_saturation(1.0, 0.0, x - h, None))
                / (2.0 * h);
            let d = s_quadratic_saturation_derivative(1.0, 0.0, x, None);
            assert!((d - fd).abs() < 1.0e-6);
        }
    }

    #[test]
    fn q_saturation_derivative_matches_fd() {
        let h = 1.0e-7;
        for x in [0.2, 0.5, 0.8] {
            let fd = (s_q_saturation(1.0, 0.0, x + h, None, None)
                - s_q_saturation(1.0, 0.0, x - h, None, None))
                / (2.0 * h);
            let d = s_q_saturation_derivative(1.0, 0.0, x, None, None);
            assert!((d - fd).abs() < 1.0e-6);
        }
    }
}
