//! Least-squares cell gradients (LeastSquaresGradient.f90, with the cache of
//! CachedGradient.f90).
//!
//! The reconstruction matrix of each cell, the pseudoinverse the Fortran
//! builds once, is passed in as three values for each connection position.

use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::constants::DZERO;

/// Gradient of phi at each cell (CachedGradientType set_field).
pub fn cell_gradients(grid: &Grid, rgrad: &[[f64; 3]], phi: &[f64]) -> Vec<[f64; 3]> {
    let mut grad = vec![[DZERO; 3]; grid.nodes];
    for (n, g) in grad.iter_mut().enumerate() {
        *g = cell_gradient(grid, rgrad, phi, n);
    }
    grad
}

/// Gradient of phi at cell n (compute_cell_gradient).
fn cell_gradient(grid: &Grid, rgrad: &[[f64; 3]], phi: &[f64], n: usize) -> [f64; 3] {
    let mut grad_c = [DZERO; 3];
    let ia0 = grid.ia[n] as usize;
    let ia1 = grid.ia[n + 1] as usize - 1;
    for (i, g) in grad_c.iter_mut().enumerate() {
        let mut s = DZERO;
        for ipos in ia0..ia1 {
            let m = grid.ja[ipos] as usize - 1;
            let dc = phi[m] - phi[n];
            s += rgrad[ipos][i] * dc;
        }
        *g = s;
    }
    grad_c
}
