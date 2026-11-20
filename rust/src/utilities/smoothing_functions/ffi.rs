//! C entry points for SmoothingModule.
//!
//! # Safety
//! All pointers come from Fortran dummy arguments and are valid; optional
//! arguments may be null.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use crate::ffi::opt;
use crate::utilities::smoothing_functions as s;

macro_rules! curve {
    ($name:ident, $f:path) => {
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(
            x: *const f64,
            range: *const f64,
            dydx: *mut f64,
            y: *mut f64,
        ) {
            unsafe {
                let (yv, dv) = $f(*x, *range);
                *y = yv;
                *dydx = dv;
            }
        }
    };
}

// x and range are intent(inout) and clamped in place, as in the Fortran
macro_rules! clamped_curve {
    ($name:ident, $f:path) => {
        #[unsafe(no_mangle)]
        pub unsafe extern "C" fn $name(x: *mut f64, range: *mut f64, dydx: *mut f64, y: *mut f64) {
            unsafe {
                let (xc, rc) = s::clamp_prec(*x, *range);
                *x = xc;
                *range = rc;
                let (yv, dv) = $f(xc, rc);
                *y = yv;
                *dydx = dv;
            }
        }
    };
}

curve!(mf6rs_sscurve, s::s_scurve);
curve!(mf6rs_scubiclinear, s::s_cubic_linear);
curve!(mf6rs_sramp, s::s_ramp);
clamped_curve!(mf6rs_scubic, s::s_cubic);
clamped_curve!(mf6rs_slinear, s::s_linear);
clamped_curve!(mf6rs_squadratic, s::s_quadratic);

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_schsmooth(d: *const f64, smooth: *mut f64, dwdh: *mut f64) {
    unsafe {
        let (sv, dv) = s::s_ch_smooth(*d);
        *smooth = sv;
        *dwdh = dv;
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_slinearsaturation(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
) -> f64 {
    unsafe { s::s_linear_saturation(*top, *bot, *x) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_scubicsaturation(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
    eps: *const f64,
) -> f64 {
    unsafe { s::s_cubic_saturation(*top, *bot, *x, opt(eps)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_squadraticsaturation(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
    eps: *const f64,
) -> f64 {
    unsafe { s::s_quadratic_saturation(*top, *bot, *x, opt(eps)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_svangenuchtensaturation(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
    alpha: *const f64,
    beta: *const f64,
    sr: *const f64,
) -> f64 {
    unsafe { s::s_van_genuchten_saturation(*top, *bot, *x, *alpha, *beta, *sr) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_squadraticsaturationderivative(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
    eps: *const f64,
) -> f64 {
    unsafe { s::s_quadratic_saturation_derivative(*top, *bot, *x, opt(eps)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_sqsaturation(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
    c1: *const f64,
    c2: *const f64,
) -> f64 {
    unsafe { s::s_q_saturation(*top, *bot, *x, opt(c1), opt(c2)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_sqsaturationderivative(
    top: *const f64,
    bot: *const f64,
    x: *const f64,
    c1: *const f64,
    c2: *const f64,
) -> f64 {
    unsafe { s::s_q_saturation_derivative(*top, *bot, *x, opt(c1), opt(c2)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_sslope(
    x: *const f64,
    xi: *const f64,
    yi: *const f64,
    sm: *const f64,
    sp: *const f64,
    ta: *const f64,
) -> f64 {
    unsafe { s::s_slope(*x, *xi, *yi, *sm, *sp, opt(ta)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_sslopederivative(
    x: *const f64,
    xi: *const f64,
    sm: *const f64,
    sp: *const f64,
    ta: *const f64,
) -> f64 {
    unsafe { s::s_slope_derivative(*x, *xi, *sm, *sp, opt(ta)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_squadratic0sp(
    x: *const f64,
    xi: *const f64,
    tomega: *const f64,
) -> f64 {
    unsafe { s::s_quadratic0sp(*x, *xi, opt(tomega)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_squadratic0spderivative(
    x: *const f64,
    xi: *const f64,
    tomega: *const f64,
) -> f64 {
    unsafe { s::s_quadratic0sp_derivative(*x, *xi, opt(tomega)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_squadraticslope(
    x: *const f64,
    xi: *const f64,
    yi: *const f64,
    sm: *const f64,
    sp: *const f64,
    tomega: *const f64,
) -> f64 {
    unsafe { s::s_quadratic_slope(*x, *xi, *yi, *sm, *sp, opt(tomega)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn mf6rs_squadraticslopederivative(
    x: *const f64,
    xi: *const f64,
    sm: *const f64,
    sp: *const f64,
    tomega: *const f64,
) -> f64 {
    unsafe { s::s_quadratic_slope_derivative(*x, *xi, *sm, *sp, opt(tomega)) }
}
