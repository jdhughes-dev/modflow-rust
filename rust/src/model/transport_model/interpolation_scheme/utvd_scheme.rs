//! Unstructured total variation diminishing weighting (UTVDScheme.f90).
//!
//! The vector between the cells of each connection, which the Fortran
//! computes once from the grid, is passed in for each symmetric connection.

use super::Coefficients;
use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::constants::{DONE, DSAME, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::local_cell_extrema::local_extrema;

/// The field-dependent values of the scheme (set_field).
pub struct Utvd {
    pub grad: Vec<[f64; 3]>,
    pub min: Vec<f64>,
    pub max: Vec<f64>,
}

impl Utvd {
    pub fn new(grid: &Grid, grad: Vec<[f64; 3]>, phi: &[f64]) -> Self {
        let (min, max) = local_extrema(grid, phi);
        Utvd { grad, min, max }
    }

    /// Upstream face value with a limited correction from the gradient at
    /// the upstream cell.
    #[allow(clippy::too_many_arguments)]
    pub fn compute(
        &self,
        grid: &Grid,
        dnm_sym: &[[f64; 3]],
        flowja: &[f64],
        phi: &[f64],
        n: usize,
        m: usize,
        ipos: usize,
    ) -> Coefficients {
        let mut c = Coefficients::zero();
        let isympos = grid.jas[ipos] as usize - 1;
        let (cl1, cl2) = if n < m {
            (grid.cl1[isympos], grid.cl2[isympos])
        } else {
            (grid.cl2[isympos], grid.cl1[isympos])
        };
        let (iup, idn, cl_up, cl_dn) = if flowja[ipos] > DZERO {
            c.c_m = DONE;
            (m, n, cl2, cl1)
        } else {
            c.c_n = DONE;
            (n, m, cl1, cl2)
        };
        let d = dnm_sym[isympos];
        let dnm = if iup > idn { [-d[0], -d[1], -d[2]] } else { d };
        let ok = (phi[idn] - phi[iup]).abs() >= DSAME;
        if !ok {
            return c;
        }
        let grad_c = self.grad[iup];
        let mut dot = DZERO;
        for i in 0..3 {
            dot += grad_c[i] * dnm[i];
        }
        let mut c_virtual = phi[idn] - 2.0 * dot;
        let min_phi = self.min[iup];
        let max_phi = self.max[iup];
        if c_virtual > max_phi {
            c_virtual = max_phi;
        }
        if c_virtual < min_phi.max(DZERO) {
            c_virtual = min_phi.max(DZERO);
        }
        let smooth = guarded_div(phi[iup] - c_virtual, phi[idn] - phi[iup], ok);
        let alimiter = limiter(2, smooth);
        let relative_distance = cl_up / (cl_up + cl_dn);
        c.rhs = -relative_distance * alimiter * (phi[idn] - phi[iup]);
        c
    }
}

/// Limited slope for the ratio of successive gradients r.
fn limiter(limiter_id: i32, r: f64) -> f64 {
    match limiter_id {
        // van Leer
        2 => DZERO.max(((r + r.abs()) / (DONE + r.abs())).min(2.0)),
        // Koren
        3 => DZERO.max((2.0 * r).min(1.0 / 3.0 + 2.0 / 3.0 * r).min(2.0)),
        // Superbee
        4 => DZERO.max((2.0 * r).min(DONE)).max(r.min(2.0)),
        // van Albada
        5 => DZERO.max((r * r + r) / (r * r + DONE)),
        // Koren modified
        6 => DZERO.max((4.0 * r * r + r).min(1.0 / 3.0 + 2.0 / 3.0 * r).min(2.0)),
        _ => DZERO,
    }
}
