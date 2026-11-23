//! River package (gwf-riv.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::DZERO;

/// Diagonal and right-hand side terms of each river reach (riv_cf): a
/// head-dependent flow above the riverbed bottom, a fixed leakage below it.
pub fn cf(
    b: &Boundaries,
    cond: &[f64],
    stage: &[f64],
    rbot: &[f64],
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    for i in 0..b.nbound() {
        let Some(n) = b.node(i) else { continue };
        if b.ibound[n] <= 0 {
            hcof[i] = DZERO;
            rhs[i] = DZERO;
            continue;
        }
        let hriv = stage[i];
        let criv = b.cond_mult(cond[i], i);
        if b.xnew[n] <= rbot[i] {
            rhs[i] = -criv * (hriv - rbot[i]);
            hcof[i] = DZERO;
        } else {
            rhs[i] = -criv * hriv;
            hcof[i] = -criv;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leakage_is_fixed_below_the_riverbed() {
        let b = Boundaries {
            nodelist: &[1, 2],
            ibound: &[1, 1],
            xnew: &[4.0, 1.0],
            naux: 0,
            iauxmultcol: 0,
            auxvar: &[],
            viscratio: &[],
        };
        let mut hcof = [0.0; 2];
        let mut rhs = [0.0; 2];
        cf(
            &b,
            &[2.0, 2.0],
            &[5.0, 5.0],
            &[3.0, 3.0],
            &mut hcof,
            &mut rhs,
        );
        assert_eq!(hcof, [-2.0, 0.0]);
        assert_eq!(rhs, [-10.0, -4.0]);
    }
}
