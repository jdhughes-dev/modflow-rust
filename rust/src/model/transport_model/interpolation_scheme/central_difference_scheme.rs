//! Central-difference weighting (CentralDifferenceScheme.f90).

use super::Coefficients;
use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::constants::{DHALF, DONE};

/// Face value weighted by the distances of n and m from the face.
pub fn compute(grid: &Grid, n: usize, m: usize, ipos: usize) -> Coefficients {
    let isympos = grid.jas[ipos] as usize - 1;
    let (lnm, lmn) = if grid.ihc[isympos] == 0 {
        (
            DHALF * (grid.top[n] - grid.bot[n]),
            DHALF * (grid.top[m] - grid.bot[m]),
        )
    } else if n < m {
        (grid.cl1[isympos], grid.cl2[isympos])
    } else {
        (grid.cl2[isympos], grid.cl1[isympos])
    };
    let omega = lmn / (lnm + lmn);
    let mut c = Coefficients::zero();
    c.c_n = omega;
    c.c_m = DONE - omega;
    c
}
