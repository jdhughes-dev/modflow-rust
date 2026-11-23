//! Recharge package (gwf-rch.f90).

pub mod ffi;

use crate::model::model_utilities::boundary_package::Boundaries;
use crate::utilities::constants::{DZERO, IWETLAKE};

/// Whether boundary i has a cell: its cell in `nodesontop` when recharge
/// goes to the highest active cell (the Fortran has already moved
/// `nodelist` there), otherwise its cell in `nodelist`.
pub fn has_cell(b: &Boundaries, nodesontop: &[i32], i: usize) -> bool {
    let node = if nodesontop.is_empty() {
        b.nodelist[i]
    } else {
        nodesontop[i]
    };
    node > 0
}

/// Right-hand side term of each recharge boundary (rch_cf); cells that
/// are inactive, constant, or under a wet lake get none.
pub fn cf(
    b: &Boundaries,
    nodesontop: &[i32],
    recharge: &[f64],
    area: &[f64],
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    for i in 0..b.nbound() {
        if !has_cell(b, nodesontop, i) {
            hcof[i] = DZERO;
            rhs[i] = DZERO;
            continue;
        }
        let n = b.nodelist[i] as usize - 1;
        hcof[i] = DZERO;
        rhs[i] = -b.mult(recharge[i] * area[n], i);
        if b.ibound[n] <= 0 || b.ibound[n] == IWETLAKE {
            rhs[i] = DZERO;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recharge_is_a_flux_times_the_cell_area() {
        let b = Boundaries {
            nodelist: &[1, 2, 3],
            ibound: &[1, IWETLAKE, 1],
            xnew: &[0.0; 3],
            naux: 1,
            iauxmultcol: 1,
            auxvar: &[0.5, 1.0, 1.0],
            viscratio: &[],
        };
        let mut hcof = [9.0; 3];
        let mut rhs = [9.0; 3];
        cf(
            &b,
            &[1, 2, 0],
            &[0.1, 0.1, 0.1],
            &[100.0, 100.0, 100.0],
            &mut hcof,
            &mut rhs,
        );
        assert_eq!(hcof, [0.0; 3]);
        assert_eq!(rhs, [-(0.1 * 100.0 * 0.5), 0.0, 0.0]);
    }
}
