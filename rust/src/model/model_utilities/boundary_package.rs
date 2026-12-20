//! Boundaries of a stress package and their flows (BoundaryPackage.f90).
//!
//! Node numbers in `nodelist` are 1-based reduced nodes, as the Fortran
//! stores them; zero or less is a boundary without a cell.

pub mod ffi;

use crate::utilities::constants::{DONE, DZERO};

/// Cells, model state, and auxiliary values of the boundaries of a package.
pub struct Boundaries<'a> {
    /// reduced node of each boundary
    pub nodelist: &'a [i32],
    /// cell status and head of each cell of the model
    pub ibound: &'a [i32],
    pub xnew: &'a [f64],
    /// auxiliary values, `naux` for each boundary, and the column (1-based,
    /// 0 for none) that multiplies the boundary value
    pub naux: usize,
    pub iauxmultcol: i32,
    pub auxvar: &'a [f64],
    /// viscosity ratio of each boundary, empty when viscosity is inactive
    pub viscratio: &'a [f64],
}

impl Boundaries<'_> {
    /// Number of boundaries.
    pub fn nbound(&self) -> usize {
        self.nodelist.len()
    }

    /// 0-based cell of boundary i, or none.
    pub fn node(&self, i: usize) -> Option<usize> {
        let n = self.nodelist[i];
        if n > 0 { Some(n as usize - 1) } else { None }
    }

    /// Auxiliary value in column `col` (1-based) of boundary i.
    pub fn aux(&self, col: i32, i: usize) -> f64 {
        self.auxvar[(col - 1) as usize + self.naux * i]
    }

    /// Boundary value times the multiplier column, if there is one.
    pub fn mult(&self, value: f64, i: usize) -> f64 {
        if self.iauxmultcol > 0 {
            value * self.aux(self.iauxmultcol, i)
        } else {
            value
        }
    }

    /// Conductance times the multiplier column and the viscosity ratio
    /// (cond_mult).
    pub fn cond_mult(&self, cond: f64, i: usize) -> f64 {
        let c = self.mult(cond, i);
        if self.viscratio.is_empty() {
            c
        } else {
            c * self.viscratio[i]
        }
    }
}

/// Cell status of a cell that is a wet lake (IWETLAKE)
pub const IWETLAKE: i32 = 10000;

/// Add the right-hand side of each boundary to the model `rhs` and its
/// diagonal term to the matrix values `amat`, at the solution position
/// `idxglo` of the cell's diagonal (bnd_fc). `ia` and `idxglo` are 1-based.
/// With `wetlake`, a boundary in a wet lake cell gets no terms, and its
/// own are zeroed (evt_fc, rch_fc). A boundary without a cell is skipped.
#[allow(clippy::too_many_arguments)]
pub fn assemble(
    nodelist: &[i32],
    ibound: &[i32],
    wetlake: bool,
    hcof: &mut [f64],
    bndrhs: &mut [f64],
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) {
    for i in 0..nodelist.len() {
        if nodelist[i] <= 0 {
            continue;
        }
        let n = nodelist[i] as usize - 1;
        if wetlake && ibound[n] == IWETLAKE {
            hcof[i] = DZERO;
            bndrhs[i] = DZERO;
            continue;
        }
        rhs[n] += bndrhs[i];
        let ipos = ia[n] as usize - 1;
        amat[(idxglo[ipos] - 1) as usize] += hcof[i];
    }
}

/// Add the diagonal term of each boundary, unless it is zero, to the
/// matrix values `amat` at the solution position `idxglo` of its cell's
/// diagonal (drn_fn, wel_fn). `ia` and `idxglo` are 1-based.
pub fn assemble_diagonal(
    nodelist: &[i32],
    terms: &[f64],
    ia: &[i32],
    idxglo: &[i32],
    amat: &mut [f64],
) {
    for i in 0..nodelist.len() {
        if terms[i] == DZERO {
            continue;
        }
        let n = nodelist[i] as usize - 1;
        amat[(idxglo[ia[n] as usize - 1] - 1) as usize] += terms[i];
    }
}

/// Flow from each boundary into its cell, added to the cell's diagonal
/// position of `flowja` (bnd_cq_simrate). `ia` is 1-based.
#[allow(clippy::too_many_arguments)]
pub fn cq_simrate(
    nodelist: &[i32],
    ibound: &[i32],
    ia: &[i32],
    hcof: &[f64],
    rhs: &[f64],
    hnew: &[f64],
    flowja: &mut [f64],
    simvals: &mut [f64],
) {
    for i in 0..nodelist.len() {
        let mut rrate = DZERO;
        if nodelist[i] > 0 {
            let n = nodelist[i] as usize - 1;
            let idiag = ia[n] as usize - 1;
            if ibound[n] > 0 {
                rrate = hcof[i] * hnew[n] - rhs[i];
            }
            flowja[idiag] += rrate;
        }
        simvals[i] = rrate;
    }
}

/// Add the discharge of each boundary, from its assembled terms and the
/// head of its cell, to the flows available for the mover `qformvr`
/// (ghb_fc, riv_fc).
pub fn accumulate_discharge(
    nodelist: &[i32],
    xnew: &[f64],
    hcof: &[f64],
    rhs: &[f64],
    qformvr: &mut [f64],
) {
    for i in 0..nodelist.len() {
        if nodelist[i] <= 0 {
            continue;
        }
        let n = nodelist[i] as usize - 1;
        let q = rhs[i] - hcof[i] * xnew[n];
        if q > DZERO {
            qformvr[i] += q;
        }
    }
}

/// Add the rate of each well whose right-hand side term is positive to the
/// flows available for the mover `qformvr` (wel_fc).
pub fn accumulate_positive_rhs(rhs: &[f64], qformvr: &mut [f64]) {
    for i in 0..rhs.len() {
        if rhs[i] > DZERO {
            qformvr[i] += rhs[i];
        }
    }
}

/// Flow from each boundary sent to the mover, taken from its outflow in
/// `simvals` (bnd_cq_simtomvr).
pub fn cq_simtomvr(
    nodelist: &[i32],
    ibound: &[i32],
    qtomvr: &[f64],
    simvals: &mut [f64],
    simtomvr: &mut [f64],
) {
    for i in 0..nodelist.len() {
        let mut rrate = DZERO;
        if nodelist[i] > 0 && ibound[nodelist[i] as usize - 1] > 0 {
            let mut q = simvals[i];
            if q < DZERO {
                rrate = qtomvr[i];
                // more to the mover than flows out is a budget error, and
                // all of the outflow is then the mover's
                let fact = -rrate / q;
                if fact > DONE {
                    q = DZERO;
                } else {
                    q += rrate;
                }
                simvals[i] = q;
                if rrate > DZERO {
                    rrate = -rrate;
                }
            }
        }
        simtomvr[i] = rrate;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_discharge_is_available_for_the_mover() {
        // boundary 1 discharges 2 = 4 - 1 * 2, boundary 2 takes in water,
        // and boundary 3 has no cell
        let mut qformvr = [1.0, 0.0, 0.0];
        accumulate_discharge(
            &[1, 2, 0],
            &[2.0, 5.0],
            &[1.0, 1.0, 1.0],
            &[4.0, 1.0, 9.0],
            &mut qformvr,
        );
        assert_eq!(qformvr, [3.0, 0.0, 0.0]);
        let mut qformvr = [0.0, 0.0];
        accumulate_positive_rhs(&[-2.0, 3.0], &mut qformvr);
        assert_eq!(qformvr, [0.0, 3.0]);
    }

    #[test]
    fn assemble_adds_terms_on_the_diagonal() {
        // two cells; cell 2 is a wet lake
        let ia = [1, 3, 5];
        let idxglo = [11, 12, 13, 14];
        let mut amat = [0.0; 14];
        let mut rhs = [0.0; 2];
        let mut hcof = [-1.0, -2.0, -3.0];
        let mut bndrhs = [1.0, 2.0, 3.0];
        let nodelist = [1, 2, 0];
        let ibound = [1, IWETLAKE];
        assemble(
            &nodelist,
            &ibound,
            true,
            &mut hcof,
            &mut bndrhs,
            &ia,
            &idxglo,
            &mut rhs,
            &mut amat,
        );
        assert_eq!(rhs, [1.0, 0.0]);
        assert_eq!(amat[10], -1.0);
        assert_eq!(amat[12], 0.0);
        assert_eq!((hcof[1], bndrhs[1]), (0.0, 0.0));
        assemble(
            &nodelist,
            &ibound,
            false,
            &mut hcof,
            &mut bndrhs,
            &ia,
            &idxglo,
            &mut rhs,
            &mut amat,
        );
        assert_eq!(rhs, [2.0, 0.0]);
        assert_eq!(amat[10], -2.0);
    }

    #[test]
    fn flows_go_to_the_diagonal_of_active_cells() {
        // boundary 2 is on an inactive cell, boundary 3 has none
        let nodelist = [1, 2, 0];
        let ibound = [1, 0];
        let ia = [1, 3, 5];
        let mut flowja = [0.0; 4];
        let mut simvals = [9.0; 3];
        cq_simrate(
            &nodelist,
            &ibound,
            &ia,
            &[-2.0, -2.0, -2.0],
            &[-10.0, -10.0, -10.0],
            &[4.0, 4.0],
            &mut flowja,
            &mut simvals,
        );
        assert_eq!(simvals, [2.0, 0.0, 0.0]);
        assert_eq!(flowja, [2.0, 0.0, 0.0, 0.0]);
    }

    #[test]
    fn mover_takes_from_the_outflow() {
        let mut simvals = [-3.0, -3.0, 2.0];
        let mut simtomvr = [9.0; 3];
        cq_simtomvr(
            &[1, 1, 1],
            &[1],
            &[1.0, 4.0, 1.0],
            &mut simvals,
            &mut simtomvr,
        );
        assert_eq!(simvals, [-2.0, 0.0, 2.0]);
        assert_eq!(simtomvr, [-1.0, -4.0, 0.0]);
    }

    #[test]
    fn conductance_takes_the_multiplier_and_viscosity() {
        let b = Boundaries {
            nodelist: &[1, 1],
            ibound: &[1],
            xnew: &[0.0],
            naux: 2,
            iauxmultcol: 2,
            auxvar: &[0.0, 0.5, 0.0, 2.0],
            viscratio: &[1.0, 3.0],
        };
        assert_eq!(b.cond_mult(10.0, 0), 5.0);
        assert_eq!(b.cond_mult(10.0, 1), 60.0);
        assert_eq!(b.mult(10.0, 1), 20.0);
    }
}
