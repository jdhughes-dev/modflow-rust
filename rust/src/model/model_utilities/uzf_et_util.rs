//! Groundwater evapotranspiration below the unsaturated zone
//! (UzfEtUtil.f90).

use crate::utilities::constants::{DEM3, DEM4, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::smoothing_functions::{clamp_prec, s_cubic};

/// Evapotranspiration from groundwater that decreases linearly with depth
/// below the effective land surface; sets the right-hand side, the head
/// coefficient, and the derivative (etfunc_lin).
#[allow(clippy::too_many_arguments)]
pub fn etfunc_lin(
    efflndsrf: f64,
    extdp: f64,
    resid_pet: f64,
    deriv_et: &mut f64,
    trhs: &mut f64,
    thcof: &mut f64,
    hgwf: f64,
    celtop: f64,
    celbot: f64,
) -> f64 {
    if hgwf > (efflndsrf - extdp) && hgwf < efflndsrf {
        let ok = hgwf > (efflndsrf - extdp) && hgwf < efflndsrf;
        *trhs = resid_pet - guarded_div(resid_pet * efflndsrf, extdp, ok);
        *thcof = guarded_div(-resid_pet, extdp, ok);
    } else if hgwf >= efflndsrf {
        *trhs = resid_pet;
    } else {
        return DZERO;
    }
    let mut depth = hgwf - (efflndsrf - extdp);
    let thick = celtop - celbot;
    if depth > thick {
        depth = thick;
    }
    if depth < DZERO {
        depth = DZERO;
    }
    let (depth, range) = clamp_prec(depth, DEM4 * extdp);
    let (scale, dydx) = s_cubic(depth, range);
    *trhs *= scale;
    *thcof *= scale;
    let etgw = *trhs - (*thcof * hgwf);
    *deriv_et = -dydx * etgw;
    etgw
}

/// Evapotranspiration from groundwater at the residual rate, smoothed to
/// zero at the extinction depth (etfunc_nlin).
pub fn etfunc_nlin(
    efflndsrf: f64,
    extdp: f64,
    resid_pet: f64,
    deriv_et: &mut f64,
    trhs: &mut f64,
    hgwf: f64,
) -> f64 {
    let mut depth = hgwf - (efflndsrf - extdp);
    if depth < DZERO {
        depth = DZERO;
    }
    let (depth, range) = clamp_prec(depth, DEM3 * extdp);
    let (scale, dydx) = s_cubic(depth, range);
    let etgw = resid_pet * scale;
    *trhs = etgw;
    *deriv_et = -dydx * etgw;
    etgw
}

/// Fraction of the extinction depth the head is above its bottom, at most
/// one (calc_lin_scaling_fac).
pub fn calc_lin_scaling_fac(hgwf: f64, lndsrf: f64, extdp: f64) -> f64 {
    let sclfac = (hgwf - (lndsrf - extdp)) / extdp;
    if sclfac > DONE { DONE } else { sclfac }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linear_et() {
        let (mut d, mut r, mut c) = (0.0, 0.0, 0.0);
        // head halfway through a 2 m extinction depth below land at 10 m
        let et = etfunc_lin(10.0, 2.0, 1.0, &mut d, &mut r, &mut c, 9.0, 10.0, 0.0);
        assert_eq!((et, r, c), (0.5, -4.0, -0.5));
        assert_eq!(calc_lin_scaling_fac(9.0, 10.0, 2.0), 0.5);
        let et = etfunc_lin(10.0, 2.0, 1.0, &mut d, &mut r, &mut c, 7.0, 10.0, 0.0);
        assert_eq!(et, 0.0);
        let et = etfunc_nlin(10.0, 2.0, 1.0, &mut d, &mut r, 9.0);
        assert_eq!((et, r), (1.0, 1.0));
    }
}
