//! Porosity, void ratio, and compaction relations (CompactionUtil.f90).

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
}
