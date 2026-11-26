//! Porosity, void ratio, compaction, and Newton-Raphson storage relations
//! (CompactionUtil.f90).

use super::constants::{DONE, DZERO};
use super::guarded_div::guarded_div;

/// Void ratio of a porosity.
pub fn porosity_to_void_ratio(theta: f64) -> f64 {
    theta / (DONE - theta)
}

/// Porosity of a void ratio.
pub fn void_ratio_to_porosity(void_ratio: f64) -> f64 {
    void_ratio / (DONE + void_ratio)
}

/// Compact a layer of thickness `thick` and porosity `theta` by `comp`.
pub fn compact_layer(comp: f64, thick: &mut f64, theta: &mut f64) {
    let mut strain = DZERO;
    let mut void_ratio = porosity_to_void_ratio(*theta);
    if *thick > DZERO {
        strain = guarded_div(-comp, *thick, *thick > DZERO);
    }
    void_ratio += strain * (DONE + void_ratio);
    *theta = void_ratio_to_porosity(void_ratio);
    *thick -= comp;
}

/// Effective stress at elevation `z` from the effective stress `es0` at `z0`.
pub fn adjust_eff_stress(es0: f64, z0: f64, z: f64, sgs: f64) -> f64 {
    es0 - (z - z0) * (sgs - DONE)
}

/// Skeletal storage factor 1 / (es (1 + void ratio)), or zero.
pub fn storage_factor(es: f64, theta: f64) -> f64 {
    let mut fact = DZERO;
    let denom = es * (DONE + porosity_to_void_ratio(theta));
    if denom != DZERO {
        fact = guarded_div(DONE, denom, denom != DZERO);
    }
    fact
}

/// Newton-Raphson term for skeletal storage, less the Picard term. The
/// storage flow is rho sn (es - pcs) + rho0 sn0 (pcs - es0); pcs is zero for
/// elastic storage.
#[allow(clippy::too_many_arguments)]
pub fn storage_newton_term(
    rho: f64,
    rho0: f64,
    sn: f64,
    satderv: f64,
    hbarderv: f64,
    es: f64,
    es0: f64,
    pcs: f64,
    lagged: bool,
) -> f64 {
    let mut hcof = rho * sn * (DONE - hbarderv) + rho * (es - pcs) * satderv;
    if lagged {
        hcof += rho0 * (pcs - es0) * satderv;
    }
    hcof
}

/// Newton-Raphson term for water compressibility, less the Picard term. The
/// storage flow is wc0 sn0 h0 - wc sn h.
pub fn wcomp_newton_term(wc: f64, wc0: f64, h: f64, h0: f64, satderv: f64, lagged: bool) -> f64 {
    let mut hcof = -wc * h * satderv;
    if lagged {
        hcof += wc0 * h0 * satderv;
    }
    hcof
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compaction_reduces_thickness_and_porosity() {
        let (mut thick, mut theta) = (10.0, 0.5);
        compact_layer(1.0, &mut thick, &mut theta);
        assert_eq!(thick, 9.0);
        // void ratio 1 less a strain of 0.1 times 2
        assert_eq!(theta, 0.8 / 1.8);
        assert_eq!(storage_factor(0.0, 0.3), 0.0);
        assert_eq!(porosity_to_void_ratio(void_ratio_to_porosity(0.25)), 0.25);
    }

    #[test]
    fn newton_terms_add_the_lagged_parts() {
        // rho sn (1 - hbarderv) + rho (es - pcs) satderv
        assert_eq!(
            storage_newton_term(2.0, 3.0, 0.5, 0.25, 0.0, 4.0, 1.0, 0.0, false),
            3.0
        );
        // plus rho0 (pcs - es0) satderv
        assert_eq!(
            storage_newton_term(2.0, 4.0, 0.5, 0.25, 0.0, 4.0, 1.0, 0.0, true),
            2.0
        );
        assert_eq!(wcomp_newton_term(2.0, 4.0, 1.0, 2.0, 0.5, false), -1.0);
        assert_eq!(wcomp_newton_term(2.0, 4.0, 1.0, 2.0, 0.5, true), 3.0);
    }
}
