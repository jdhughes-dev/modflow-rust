//! Specific storage and specific yield terms of a cell (GwfStorageUtils.f90).

use crate::utilities::constants::{DHALF, DONE, DZERO};

/// Matrix and right-hand-side terms of a storage contribution, and its rate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StorageTerms {
    pub aterm: f64,
    pub rhsterm: f64,
    pub rate: f64,
}

/// Specific storage terms of a cell from its geometry, current and previous
/// specific storage capacity, saturation, and head.
#[allow(clippy::too_many_arguments)]
pub fn ss_terms(
    iconvert: i32,
    iorig_ss: i32,
    iconf_ss: i32,
    top: f64,
    bot: f64,
    rho1: f64,
    rho1old: f64,
    snnew: f64,
    snold: f64,
    hnew: f64,
    hold: f64,
) -> StorageTerms {
    let mut aterm = -rho1 * snnew;
    let mut rhsterm = DZERO;
    if iconvert != 0 {
        if iorig_ss == 0 {
            if iconf_ss == 0 {
                let tthk = top - bot;
                let zold = bot + DHALF * tthk * snold;
                let znew = bot + DHALF * tthk * snnew;
                rhsterm = -rho1old * snold * (hold - zold) - rho1 * snnew * znew;
            } else {
                if snold == DONE {
                    rhsterm -= rho1old * (hold - top);
                }
                if snnew == DONE {
                    rhsterm -= rho1 * top;
                } else {
                    aterm = DZERO;
                }
            }
        } else {
            rhsterm = -rho1old * snold * hold;
        }
    } else {
        // measure a change in specific storage from where a fully saturated
        // convertible cell measures it
        let zc = if iconf_ss == 0 {
            bot + DHALF * (top - bot)
        } else {
            top
        };
        rhsterm = -rho1old * hold + (rho1old - rho1) * zc;
    }
    let rate = aterm * hnew - rhsterm;
    StorageTerms {
        aterm,
        rhsterm,
        rate,
    }
}

/// Specific yield terms of a cell from its geometry, current and previous
/// specific yield capacity, and saturation.
pub fn sy_terms(
    top: f64,
    bot: f64,
    rho2: f64,
    rho2old: f64,
    snnew: f64,
    snold: f64,
) -> StorageTerms {
    let mut aterm = DZERO;
    let tthk = top - bot;
    let rhsterm = if snnew < DONE {
        if snnew > DZERO {
            aterm = -rho2;
            -rho2old * tthk * snold - rho2 * bot
        } else {
            tthk * (DZERO - rho2old * snold)
        }
    } else {
        // known flow from specific yield
        tthk * (rho2 * snnew - rho2old * snold)
    };
    let rate = rho2old * tthk * snold - rho2 * tthk * snnew;
    StorageTerms {
        aterm,
        rhsterm,
        rate,
    }
}

/// Specific storage capacity from the cell geometry and the specific storage,
/// or the storage coefficient when `istor_coef` is set.
pub fn ss_capacity(istor_coef: i32, top: f64, bot: f64, area: f64, ss: f64) -> f64 {
    let thick = if istor_coef == 0 { top - bot } else { DONE };
    ss * thick * area
}

/// Specific yield capacity from the cell area and the specific yield.
pub fn sy_capacity(area: f64, sy: f64) -> f64 {
    sy * area
}

/// Water released when the cell drains (StoredVolume): the volume the storage
/// budget reports for a fall in head from `h` to the cell bottom, or for a
/// confined cell to the elevation its confined storage change is measured
/// from (cell center, or top with `iconf_ss`). Negative for a confined cell
/// below that elevation.
#[allow(clippy::too_many_arguments)]
pub fn stored_volume(
    iconvert: i32,
    iorig_ss: i32,
    iconf_ss: i32,
    top: f64,
    bot: f64,
    sc1: f64,
    sc2: f64,
    sn: f64,
    h: f64,
) -> f64 {
    // saturation and head when the cell has drained
    let (snbot, href) = if iconvert != 0 {
        (DZERO, bot)
    } else if iconf_ss == 0 {
        (DONE, bot + DHALF * (top - bot))
    } else {
        (DONE, top)
    };
    // specific storage, with a time step of one so the rate is a volume
    let mut vol = ss_terms(
        iconvert, iorig_ss, iconf_ss, top, bot, sc1, sc1, snbot, sn, href, h,
    )
    .rate;
    // specific yield
    if iconvert != 0 {
        vol += sy_terms(top, bot, sc2, sc2, snbot, sn).rate;
    }
    vol
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn confined_cell_keeps_storage_on_the_diagonal() {
        let t = ss_terms(0, 0, 0, 10.0, 0.0, 2.0, 2.0, 1.0, 1.0, 5.0, 4.0);
        assert_eq!(t.aterm, -2.0);
        assert_eq!(t.rhsterm, -8.0);
        assert_eq!(t.rate, -2.0);
    }

    #[test]
    fn confined_storage_change_is_measured_from_the_cell_center() {
        let t = ss_terms(0, 0, 0, 10.0, 0.0, 3.0, 2.0, 1.0, 1.0, 5.0, 4.0);
        assert_eq!(t.rhsterm, -8.0 - 5.0);
        let t = ss_terms(0, 0, 1, 10.0, 0.0, 3.0, 2.0, 1.0, 1.0, 5.0, 4.0);
        assert_eq!(t.rhsterm, -8.0 - 10.0);
    }

    #[test]
    fn partly_saturated_cell_uses_specific_yield() {
        let t = sy_terms(10.0, 0.0, 3.0, 3.0, 0.5, 0.4);
        assert_eq!(t.aterm, -3.0);
        assert_eq!(t.rhsterm, -3.0 * 10.0 * 0.4);
        assert_eq!(ss_capacity(1, 10.0, 0.0, 4.0, 0.1), 0.4);
        assert_eq!(sy_capacity(4.0, 0.2), 0.8);
    }

    #[test]
    fn stored_volume_is_the_storage_budget_of_draining_the_cell() {
        // confined: specific storage only, from the cell center
        assert_eq!(stored_volume(0, 0, 0, 10.0, 0.0, 2.0, 3.0, 1.0, 8.0), 6.0);
        // confined with SS_CONFINED_ONLY: from the top
        assert_eq!(stored_volume(0, 0, 1, 10.0, 0.0, 2.0, 3.0, 1.0, 8.0), -4.0);
        // convertible and half saturated: specific yield of the saturated part
        let sy = 3.0 * 10.0 * 0.5;
        let ss = ss_terms(1, 0, 0, 10.0, 0.0, 2.0, 2.0, 0.0, 0.5, 0.0, 5.0).rate;
        assert_eq!(
            stored_volume(1, 0, 0, 10.0, 0.0, 2.0, 3.0, 0.5, 5.0),
            ss + sy
        );
    }
}
