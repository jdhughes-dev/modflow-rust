//! Math utilities (MathUtil.f90); only get_perturbation is ported.

use crate::utilities::constants::{DONE, DPREC};

/// Perturbation for a numerical derivative at x (get_perturbation).
pub fn get_perturbation(x: f64) -> f64 {
    let a = x.abs();
    DPREC.sqrt() * (if a > DONE { a } else { DONE }) * DONE.copysign(x)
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
}
