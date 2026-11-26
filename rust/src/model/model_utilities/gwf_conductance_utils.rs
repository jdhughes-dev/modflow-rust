//! Conductance between two cells (GwfConductanceUtils.f90).

use crate::utilities::constants::{
    C3D_STAGGERED, C3D_VERTICAL, DHALF, DLNHIGH, DLNLOW, DONE, DZERO,
};
use crate::utilities::guarded_div::guarded_div;

/// Cell averaging methods (CCOND_*): harmonic mean, logarithmic mean,
/// arithmetic-mean thickness with logarithmic-mean conductivity, and
/// arithmetic-mean thickness with harmonic-mean conductivity.
pub const CCOND_HMEAN: i32 = 0;
pub const CCOND_LMEAN: i32 = 1;
pub const CCOND_AMTLMK: i32 = 2;
pub const CCOND_AMTHMK: i32 = 3;

/// Horizontal conductance between cells n and m. `iupstream` 1 weights the
/// saturated conductance by the saturation of the upstream cell.
#[allow(clippy::too_many_arguments)]
pub fn hcond(
    ibdn: i32,
    ibdm: i32,
    ictn: i32,
    ictm: i32,
    iupstream: i32,
    ihc: i32,
    icellavg: i32,
    condsat: f64,
    hn: f64,
    hm: f64,
    satn: f64,
    satm: f64,
    hkn: f64,
    hkm: f64,
    topn: f64,
    topm: f64,
    botn: f64,
    botm: f64,
    cln: f64,
    clm: f64,
    fawidth: f64,
) -> f64 {
    if ibdn == 0 || ibdm == 0 {
        DZERO
    } else if ictn == 0 && ictm == 0 {
        condsat
    } else if iupstream == 1 {
        // equal heads have no upstream cell; use the larger saturation so the
        // result does not depend on cell order
        let sat_up = if hn > hm {
            satn
        } else if hm > hn {
            satm
        } else {
            satn.max(satm)
        };
        sat_up * condsat
    } else {
        let (thksatn, thksatm) = if ihc == C3D_STAGGERED {
            (
                staggered_thkfrac(topn, botn, satn, topm, botm),
                staggered_thkfrac(topm, botm, satm, topn, botn),
            )
        } else {
            (satn * (topn - botn), satm * (topm - botm))
        };
        condmean(hkn, hkm, thksatn, thksatm, cln, clm, fawidth, icellavg)
    }
}

/// Vertical conductance between cells n and m. With `ivarcv` set it varies
/// with the saturation of convertible cells; `idewatcv` makes a partly
/// saturated lower cell count as dry.
#[allow(clippy::too_many_arguments)]
pub fn vcond(
    ibdn: i32,
    ibdm: i32,
    ictn: i32,
    ictm: i32,
    ivarcv: i32,
    idewatcv: i32,
    condsat: f64,
    hn: f64,
    hm: f64,
    vkn: f64,
    vkm: f64,
    satn: f64,
    satm: f64,
    topn: f64,
    topm: f64,
    botn: f64,
    botm: f64,
    flowarea: f64,
) -> f64 {
    if ibdn == 0 || ibdm == 0 {
        return DZERO;
    }
    if ivarcv == 0 || (ictn == 0 && ictm == 0) || (hn >= topn && hm >= topm) {
        return condsat;
    }
    let mut satntmp = satn;
    let mut satmtmp = satm;
    if idewatcv == 0 {
        if botn > botm {
            satmtmp = DONE;
        } else {
            satntmp = DONE;
        }
    } else if botn > botm {
        if satmtmp < DONE {
            satmtmp = DZERO;
        }
    } else if satntmp < DONE {
        satntmp = DZERO;
    }
    let bovk1 = satntmp * (topn - botn) * DHALF / vkn;
    let bovk2 = satmtmp * (topm - botm) * DHALF / vkm;
    let denom = bovk1 + bovk2;
    if denom != DZERO {
        guarded_div(flowarea, denom, denom != DZERO)
    } else {
        DZERO
    }
}

/// Mean conductance of two cells by the averaging method `iavgmeth`.
#[allow(clippy::too_many_arguments)]
pub fn condmean(
    k1: f64,
    k2: f64,
    thick1: f64,
    thick2: f64,
    cl1: f64,
    cl2: f64,
    width: f64,
    iavgmeth: i32,
) -> f64 {
    let t1 = k1 * thick1;
    let t2 = k2 * thick2;
    match iavgmeth {
        CCOND_HMEAN => {
            let ok = t1 * t2 > DZERO;
            if ok {
                guarded_div(width * t1 * t2, t1 * cl2 + t2 * cl1, ok)
            } else {
                DZERO
            }
        }
        CCOND_LMEAN => {
            let ok = t1 * t2 > DZERO;
            // a mean of ones, discarded, when the test fails
            let (a, b) = if ok { (t1, t2) } else { (DONE, DONE) };
            let tmean = if ok { logmean(a, b) } else { DZERO };
            tmean * width / (cl1 + cl2)
        }
        CCOND_AMTLMK => {
            let ok = k1 * k2 > DZERO;
            let (a, b) = if ok { (k1, k2) } else { (DONE, DONE) };
            let kmean = if ok { logmean(a, b) } else { DZERO };
            kmean * DHALF * (thick1 + thick2) * width / (cl1 + cl2)
        }
        CCOND_AMTHMK => {
            let denom = k1 * cl2 + k2 * cl1;
            let kmean = if denom > DZERO {
                guarded_div(k1 * k2, denom, denom > DZERO)
            } else {
                DZERO
            };
            kmean * DHALF * (thick1 + thick2) * width
        }
        // the Fortran leaves the result undefined
        _ => DZERO,
    }
}

/// Logarithmic mean of two numbers; their arithmetic mean when they are
/// close.
pub fn logmean(d1: f64, d2: f64) -> f64 {
    let drat = d2 / d1;
    if drat <= DLNLOW || drat >= DLNHIGH {
        (d2 - d1) / drat.ln()
    } else {
        DHALF * (d1 + d2)
    }
}

/// Saturated thickness of a cell within the sill it shares with a staggered
/// neighbor (top and bottom `topc`, `botc`).
pub fn staggered_thkfrac(top: f64, bot: f64, sat: f64, topc: f64, botc: f64) -> f64 {
    let sill_top = top.min(topc);
    let sill_bot = bot.max(botc);
    let tp = bot + sat * (top - bot);
    (tp.min(sill_top) - sill_bot).max(DZERO)
}

/// Saturated flow area of a cell for a connection: the connection area for a
/// vertical connection, otherwise the width times the saturated thickness
/// (limited to the sill for a staggered connection).
pub fn flow_area(ihc: i32, hwva: f64, top: f64, bot: f64, sat: f64, topc: f64, botc: f64) -> f64 {
    if ihc == C3D_VERTICAL {
        hwva
    } else {
        let thksat = if ihc == C3D_STAGGERED {
            staggered_thkfrac(top, bot, sat, topc, botc)
        } else {
            (top - bot) * sat
        };
        thksat * hwva
    }
}

/// Wetted thickness of the connection between cells n and m (thksatnm):
/// zero if either is inactive, the mean of the cell thicknesses if both
/// are confined, the upstream wetted thickness with `iupstream` 1, and
/// otherwise the mean of the wetted thicknesses.
#[allow(clippy::too_many_arguments)]
pub fn thksatnm(
    ibdn: i32,
    ibdm: i32,
    ictn: i32,
    ictm: i32,
    iupstream: i32,
    ihc: i32,
    hn: f64,
    hm: f64,
    satn: f64,
    satm: f64,
    topn: f64,
    topm: f64,
    botn: f64,
    botm: f64,
) -> f64 {
    if ibdn == 0 || ibdm == 0 {
        DZERO
    } else if ictn == 0 && ictm == 0 {
        let (thksatn, thksatm) = if ihc == C3D_STAGGERED {
            let sill_top = topn.min(topm);
            let sill_bot = botn.max(botm);
            let t = (sill_top - sill_bot).max(DZERO);
            (t, t)
        } else {
            (topn - botn, topm - botm)
        };
        DHALF * (thksatn + thksatm)
    } else if iupstream == 1 {
        if hn > hm {
            satn * (topn - botn)
        } else if hm > hn {
            satm * (topm - botm)
        } else {
            (satn * (topn - botn)).max(satm * (topm - botm))
        }
    } else {
        let (thksatn, thksatm) = if ihc == C3D_STAGGERED {
            (
                staggered_thkfrac(topn, botn, satn, topm, botm),
                staggered_thkfrac(topm, botm, satm, topn, botn),
            )
        } else {
            (satn * (topn - botn), satm * (topm - botm))
        };
        DHALF * (thksatn + thksatm)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Horizontal conductance of two cells 10 thick with heads and
    /// conductivities 1, a saturated conductance of 5, for activity and
    /// convertibility flags.
    fn hcond_of(ibdn: i32, ictn: i32, ictm: i32) -> f64 {
        hcond(
            ibdn,
            1,
            ictn,
            ictm,
            0,
            1,
            CCOND_HMEAN,
            5.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            1.0,
            10.0,
            10.0,
            0.0,
            0.0,
            1.0,
            1.0,
            1.0,
        )
    }

    #[test]
    fn inactive_or_confined_cells_use_simple_conductances() {
        assert_eq!(hcond_of(0, 1, 1), 0.0);
        assert_eq!(hcond_of(1, 0, 0), 5.0);
        // convertible and full: the harmonic mean of two transmissivities 10
        assert_eq!(hcond_of(1, 1, 1), 5.0);
    }

    #[test]
    fn means_of_equal_cells_are_the_cell_value() {
        // two equal cells: transmissivity 10, half distances 1, width 2
        let c = condmean(1.0, 1.0, 10.0, 10.0, 1.0, 1.0, 2.0, CCOND_HMEAN);
        assert_eq!(c, 10.0);
        assert_eq!(logmean(3.0, 3.0), 3.0);
        assert!((logmean(1.0, std::f64::consts::E) - (std::f64::consts::E - 1.0)).abs() < 1e-15);
    }

    #[test]
    fn half_saturated_vertical_connection_uses_the_upper_saturation() {
        // n above m; m full, n half full
        let c = vcond(
            1, 1, 1, 1, 1, 0, 9.0, 5.0, 2.0, 1.0, 1.0, 0.5, 1.0, 10.0, 0.0, 0.0, -10.0, 1.0,
        );
        assert_eq!(c, 1.0 / (0.5 * 10.0 * 0.5 + 10.0 * 0.5));
    }

    #[test]
    fn flow_area_by_connection_type() {
        // vertical: the connection area
        assert_eq!(
            flow_area(C3D_VERTICAL, 4.0, 10.0, 0.0, 0.5, 0.0, -10.0),
            4.0
        );
        // horizontal: width 2 times half of a 10 thick cell
        assert_eq!(flow_area(1, 2.0, 10.0, 0.0, 0.5, 20.0, -10.0), 10.0);
        // staggered: the water table at 5 within a sill from 2 to 10
        assert_eq!(
            flow_area(C3D_STAGGERED, 2.0, 10.0, 0.0, 0.5, 12.0, 2.0),
            6.0
        );
    }
}
