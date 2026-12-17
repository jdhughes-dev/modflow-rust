//! Default storage formulation of the GWF STO package (gwf-sto.f90).
//!
//! Each kernel loops over the cells that use the default formulation. The
//! right-hand side and flows are updated here, in the order the Fortran adds
//! to them; the matrix diagonal terms are returned in `amat` (up to two per
//! cell, in order, with their count in `nterm`) for the Fortran to add to
//! the solution matrix.

pub mod ffi;

use crate::model::model_utilities::gwf_storage_utils::{
    ss_capacity, ss_terms, stored_volume, sy_capacity, sy_terms,
};
use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::smoothing_functions::{
    s_quadratic_saturation, s_quadratic_saturation_derivative,
};

/// Formulation code of the default storage (GwfStoExt.f90).
pub const DEFAULT_STORAGE: i32 = 0;

/// Options and per-cell input of the storage package. Index arrays are
/// 1-based, as the Fortran stores them.
pub struct Storage<'a> {
    pub delt: f64,
    pub satomega: f64,
    pub istor_coef: i32,
    pub iorig_ss: i32,
    pub iconf_ss: i32,
    pub integratechanges: i32,
    pub ibound: &'a [i32],
    pub iformulation: &'a [i32],
    pub iconvert: &'a [i32],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub area: &'a [f64],
    pub ss: &'a [f64],
    pub sy: &'a [f64],
    pub oldss: &'a [f64],
    pub oldsy: &'a [f64],
}

impl Storage<'_> {
    /// Whether cell n uses the default formulation and is active.
    fn uses_default(&self, n: usize) -> bool {
        self.ibound[n] > 0 && self.iformulation[n] == DEFAULT_STORAGE
    }

    /// Current and previous specific storage capacity of cell n per time.
    fn rho1(&self, n: usize, tled: f64) -> (f64, f64) {
        let (tp, bt, area) = (self.top[n], self.bot[n], self.area[n]);
        let rho1 = ss_capacity(self.istor_coef, tp, bt, area, self.ss[n]) * tled;
        let rho1old = if self.integratechanges != 0 {
            ss_capacity(self.istor_coef, tp, bt, area, self.oldss[n]) * tled
        } else {
            rho1
        };
        (rho1, rho1old)
    }

    /// Current and previous specific yield capacity of cell n per time.
    fn rho2(&self, n: usize, tled: f64) -> (f64, f64) {
        let rho2 = sy_capacity(self.area[n], self.sy[n]) * tled;
        let rho2old = if self.integratechanges != 0 {
            sy_capacity(self.area[n], self.oldsy[n]) * tled
        } else {
            rho2
        };
        (rho2, rho2old)
    }

    /// New and old saturation of cell n.
    fn saturations(&self, n: usize, hnew: f64, hold: f64) -> (f64, f64) {
        if self.iconvert[n] == 0 {
            (DONE, DONE)
        } else {
            let (tp, bt) = (self.top[n], self.bot[n]);
            let omega = Some(self.satomega);
            (
                s_quadratic_saturation(tp, bt, hnew, omega),
                s_quadratic_saturation(tp, bt, hold, omega),
            )
        }
    }

    /// Storage terms of each cell (fc_default_sto).
    pub fn fc(
        &self,
        hold: &[f64],
        hnew: &[f64],
        rhs: &mut [f64],
        amat: &mut [[f64; 2]],
        nterm: &mut [i32],
    ) {
        let tled = DONE / self.delt;
        for n in 0..self.ibound.len() {
            nterm[n] = 0;
            if !self.uses_default(n) {
                continue;
            }
            let (tp, bt) = (self.top[n], self.bot[n]);
            let (snnew, snold) = self.saturations(n, hnew[n], hold[n]);
            let (rho1, rho1old) = self.rho1(n, tled);
            let t = ss_terms(
                self.iconvert[n],
                self.iorig_ss,
                self.iconf_ss,
                tp,
                bt,
                rho1,
                rho1old,
                snnew,
                snold,
                hnew[n],
                hold[n],
            );
            amat[n][0] = t.aterm;
            nterm[n] = 1;
            rhs[n] += t.rhsterm;
            if self.iconvert[n] != 0 {
                let (rho2, rho2old) = self.rho2(n, tled);
                let t = sy_terms(tp, bt, rho2, rho2old, snnew, snold);
                amat[n][1] = t.aterm;
                nterm[n] = 2;
                rhs[n] += t.rhsterm;
            }
        }
    }

    /// Newton-Raphson terms of each cell (fn_default_sto).
    pub fn fn_(&self, hnew: &[f64], rhs: &mut [f64], amat: &mut [[f64; 2]], nterm: &mut [i32]) {
        let tled = DONE / self.delt;
        for n in 0..self.ibound.len() {
            nterm[n] = 0;
            if !self.uses_default(n) || self.iconvert[n] == 0 {
                continue;
            }
            let (tp, bt) = (self.top[n], self.bot[n]);
            let tthk = tp - bt;
            let h = hnew[n];
            // the default smoothing, not satomega, as in the Fortran
            let snnew = s_quadratic_saturation(tp, bt, h, None);
            let rho1 = ss_capacity(self.istor_coef, tp, bt, self.area[n], self.ss[n]) * tled;
            let rho2 = sy_capacity(self.area[n], self.sy[n]) * tled;
            let derv = s_quadratic_saturation_derivative(tp, bt, h, None);
            if self.iconf_ss == 0 {
                let drterm = if self.iorig_ss == 0 {
                    -rho1 * derv * (h - bt) + rho1 * tthk * snnew * derv
                } else {
                    -(rho1 * derv * h)
                };
                amat[n][nterm[n] as usize] = drterm;
                nterm[n] += 1;
                rhs[n] += drterm * h;
            }
            if snnew < DONE && snnew > DZERO {
                let rterm = -rho2 * tthk * snnew;
                let drterm = -rho2 * tthk * derv;
                amat[n][nterm[n] as usize] = drterm + rho2;
                nterm[n] += 1;
                rhs[n] = rhs[n] - rterm + drterm * h + rho2 * bt;
            }
        }
    }

    /// Storage flows of each cell (cq_default_sto), added to the diagonal
    /// position of `flowja`, given by the 1-based `ia`.
    pub fn cq(
        &self,
        hnew: &[f64],
        hold: &[f64],
        ia: &[i32],
        flowja: &mut [f64],
        strgss: &mut [f64],
        strgsy: &mut [f64],
    ) {
        let tled = DONE / self.delt;
        for n in 0..self.ibound.len() {
            if !self.uses_default(n) {
                continue;
            }
            let (tp, bt) = (self.top[n], self.bot[n]);
            let (snnew, snold) = self.saturations(n, hnew[n], hold[n]);
            let (rho1, rho1old) = self.rho1(n, tled);
            let t = ss_terms(
                self.iconvert[n],
                self.iorig_ss,
                self.iconf_ss,
                tp,
                bt,
                rho1,
                rho1old,
                snnew,
                snold,
                hnew[n],
                hold[n],
            );
            let idiag = (ia[n] - 1) as usize;
            strgss[n] = t.rate;
            flowja[idiag] += t.rate;
            let mut rate = DZERO;
            if self.iconvert[n] != 0 {
                let (rho2, rho2old) = self.rho2(n, tled);
                rate = sy_terms(tp, bt, rho2, rho2old, snnew, snold).rate;
            }
            strgsy[n] = rate;
            flowja[idiag] += rate;
        }
    }
}

/// Releasable stored volume of a cell at head `h` from its specific storage
/// and specific yield (stored_volume_default_sto), relative to the cell
/// bottom for a convertible cell and to the confined reference otherwise.
#[allow(clippy::too_many_arguments)]
pub fn cell_stored_volume(
    iconvert: i32,
    istor_coef: i32,
    iorig_ss: i32,
    iconf_ss: i32,
    satomega: f64,
    top: f64,
    bot: f64,
    area: f64,
    ss: f64,
    sy: f64,
    h: f64,
) -> f64 {
    let sn = if iconvert == 0 {
        DONE
    } else {
        s_quadratic_saturation(top, bot, h, Some(satomega))
    };
    let sc1 = ss_capacity(istor_coef, top, bot, area, ss);
    let sc2 = sy_capacity(area, sy);
    stored_volume(iconvert, iorig_ss, iconf_ss, top, bot, sc1, sc2, sn, h)
}

/// Add the diagonal terms of each cell, the first `nterm` of its pair, to
/// the matrix values `amat` at the solution position `idxglo` of the cell's
/// diagonal, in order (default_storage_fc and default_storage_fn). `ia`
/// and `idxglo` are 1-based.
pub fn assemble(terms: &[[f64; 2]], nterm: &[i32], ia: &[i32], idxglo: &[i32], amat: &mut [f64]) {
    for n in 0..nterm.len() {
        let idiag = (idxglo[ia[n] as usize - 1] - 1) as usize;
        for term in &terms[n][..nterm[n] as usize] {
            amat[idiag] += term;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn assemble_adds_each_term_on_the_diagonal() {
        let ia = [1, 2, 3];
        let idxglo = [3, 1];
        let mut amat = [0.0; 3];
        assemble(&[[1.0, 2.0], [4.0, 8.0]], &[2, 1], &ia, &idxglo, &mut amat);
        assert_eq!(amat, [4.0, 0.0, 3.0]);
    }

    /// Three cells: confined, convertible and half full, and inactive.
    fn storage<'a>(ibound: &'a [i32], iconvert: &'a [i32]) -> Storage<'a> {
        Storage {
            delt: 2.0,
            satomega: 1.0e-6,
            istor_coef: 0,
            iorig_ss: 0,
            iconf_ss: 0,
            integratechanges: 0,
            ibound,
            iformulation: &[DEFAULT_STORAGE; 3],
            iconvert,
            top: &[10.0; 3],
            bot: &[0.0; 3],
            area: &[1.0; 3],
            ss: &[1.0e-3; 3],
            sy: &[0.2; 3],
            oldss: &[],
            oldsy: &[],
        }
    }

    #[test]
    fn each_cell_gets_its_storage_terms_in_order() {
        let sto = storage(&[1, 1, 0], &[0, 1, 1]);
        let hnew = [5.0, 5.0, 5.0];
        let hold = [4.0, 5.0, 5.0];
        let mut rhs = [0.0; 3];
        let mut amat = [[0.0; 2]; 3];
        let mut nterm = [0; 3];
        sto.fc(&hold, &hnew, &mut rhs, &mut amat, &mut nterm);
        assert_eq!(nterm, [1, 2, 0]);
        // confined: rho1 = ss * thickness * area / delt
        assert_eq!(amat[0][0], -1.0e-3 * 10.0 / 2.0);
        assert_eq!(rhs[0], -1.0e-3 * 10.0 / 2.0 * 4.0);
        // convertible and partly saturated: specific yield on the diagonal
        assert_eq!(amat[1][1], -0.2 / 2.0);
        assert_eq!(rhs[2], 0.0);
    }

    #[test]
    fn storage_flows_go_to_the_diagonal_of_each_cell() {
        let sto = storage(&[1, 1, 0], &[0, 0, 0]);
        let hnew = [5.0, 6.0, 5.0];
        let hold = [4.0, 6.0, 5.0];
        let ia = [1, 3, 5, 7];
        let mut flowja = [0.0; 6];
        let (mut strgss, mut strgsy) = ([0.0; 3], [0.0; 3]);
        sto.cq(&hnew, &hold, &ia, &mut flowja, &mut strgss, &mut strgsy);
        // the head rose in cell 1, so water went into storage:
        // rate = aterm * hnew - rhsterm = -0.005 * 5 + 0.005 * 4
        assert!((strgss[0] - -0.005).abs() < 1.0e-15);
        assert_eq!(flowja[0], strgss[0]);
        assert_eq!(flowja[2], 0.0);
        assert_eq!(strgsy, [0.0; 3]);
    }
}
