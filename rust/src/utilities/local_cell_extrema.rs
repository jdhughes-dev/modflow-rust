//! Smallest and largest value of a cell and its neighbors
//! (LocalCellExtrema.f90).

use crate::model::model_utilities::discretization_base::Grid;

/// Local minimum and maximum of phi at each cell.
pub fn local_extrema(grid: &Grid, phi: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut min = vec![0.0; grid.nodes];
    let mut max = vec![0.0; grid.nodes];
    for n in 0..grid.nodes {
        let mut min_phi = phi[n];
        let mut max_phi = phi[n];
        let ia0 = grid.ia[n] as usize;
        let ia1 = grid.ia[n + 1] as usize - 1;
        for &j in &grid.ja[ia0..ia1] {
            let m = j as usize - 1;
            min_phi = min_phi.min(phi[m]);
            max_phi = max_phi.max(phi[m]);
        }
        min[n] = min_phi;
        max[n] = max_phi;
    }
    (min, max)
}
