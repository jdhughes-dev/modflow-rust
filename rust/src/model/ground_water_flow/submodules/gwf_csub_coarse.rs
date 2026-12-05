//! CSUB coarse-grained storage (gwf-csub-coarse.f90).

use crate::model::ground_water_flow::gwf_csub::{Csub, ERR_CG_THETA, ERR_CG_THICK, calc_znode};
use crate::utilities::compaction_util::{compact_layer, storage_newton_term, wcomp_newton_term};
use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::smoothing_functions::{s_quadratic0sp, s_quadratic0sp_derivative};

impl Csub<'_> {
    /// Coarse-grained storage terms for a cell (csub_cg_fc).
    pub fn cg_fc(
        &mut self,
        node: usize,
        tled: f64,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let mut rhs = DZERO;
        let mut hcof = DZERO;
        let bot = self.grid.bot[node];
        let tthk = self.cg_thickini[node];
        if tthk > DZERO {
            let (snnew, snold) = self.calc_sat(node, hcell, hcellold);
            let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
            let sske = self.cg_calc_sske(node, hcell);
            let rho1 = sske * area * tthk * tled;
            self.cg_ske[node] = sske * tthk * snold;
            self.cg_sk[node] = sske * tthk * snnew;
            hcof = -rho1 * snnew;
            rhs = rho1 * snold * self.cg_es0[node] - rho1 * snnew * (self.cg_gs[node] + bot);
            rhs -= rho1 * snnew * (hcell - hbar);
        }
        (hcof, rhs)
    }

    /// Coarse-grained Newton-Raphson terms for a cell (csub_cg_fn).
    pub fn cg_fn(&self, node: usize, tled: f64, area: f64, hcell: f64) -> (f64, f64) {
        let mut rhs = DZERO;
        let mut hcof = DZERO;
        let top = self.grid.top[node];
        let bot = self.grid.bot[node];
        let tthk = self.cg_thickini[node];
        if tthk > DZERO {
            let (snnew, _) = self.calc_sat(node, hcell, top);
            let satderv = self.calc_sat_derivative(node, hcell);
            let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
            let hbarderv = s_quadratic0sp_derivative(hcell, bot, Some(self.satomega));
            let sske = self.cg_calc_sske(node, hcell);
            let rho1 = sske * area * tthk * tled;
            hcof = storage_newton_term(
                rho1,
                rho1,
                snnew,
                satderv,
                hbarderv,
                self.cg_gs[node] + bot - hbar,
                self.cg_es0[node],
                DZERO,
                self.ieslag != 0,
            );
            rhs = hcof * hcell;
        }
        (hcof, rhs)
    }

    /// Coarse-grained elastic skeletal specific storage (csub_cg_calc_sske).
    pub fn cg_calc_sske(&self, n: usize, hcell: f64) -> f64 {
        let f = if self.lhead_based {
            DONE
        } else {
            let top = self.grid.top[n];
            let bot = self.grid.bot[n];
            let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
            let znode = calc_znode(top, bot, hbar);
            let es = self.cg_es[n];
            let es0 = self.cg_es0[n];
            let theta = self.cg_thetaini[n];
            self.calc_sfacts(n, bot, znode, theta, es, es0, self.cg_gs[n])
        };
        f * self.cg_ske_cr[n]
    }

    /// Coarse-grained compaction in a cell (csub_cg_calc_comp).
    pub fn cg_calc_comp(&mut self, node: usize, hcell: f64, hcellold: f64) -> f64 {
        let (hcof, rhs) = self.cg_fc(node, DONE, DONE, hcell, hcellold);
        hcof * hcell - rhs
    }

    /// Coarse-grained thickness and porosity after compaction
    /// (csub_cg_update).
    pub fn cg_update(&mut self, node: usize) {
        let comp = self.cg_tcomp[node] + self.cg_comp[node];
        if comp.abs() > DZERO {
            let mut thick = self.cg_thickini[node];
            let mut theta = self.cg_thetaini[node];
            compact_layer(comp, &mut thick, &mut theta);
            if thick <= DZERO {
                self.error(ERR_CG_THICK, node as i32 + 1, 0, thick);
            }
            if theta <= DZERO {
                self.error(ERR_CG_THETA, node as i32 + 1, 0, theta);
            }
            self.cg_thick[node] = thick;
            self.cg_theta[node] = theta;
        }
    }

    /// Coarse-grained water compressibility terms (csub_cg_wcomp_fc).
    pub fn cg_wcomp_fc(
        &self,
        node: usize,
        tled: f64,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let tthk = self.cg_thick(node);
        let tthk0 = self.cg_thick0(node);
        let (snnew, snold) = self.calc_sat(node, hcell, hcellold);
        let wc0 = self.brg * area * tthk0 * self.cg_theta0(node) * tled;
        let wc = self.brg * area * tthk * self.cg_theta(node) * tled;
        (-wc * snnew, -wc0 * snold * hcellold)
    }

    /// Coarse-grained water compressibility Newton-Raphson terms
    /// (csub_cg_wcomp_fn).
    pub fn cg_wcomp_fn(
        &self,
        node: usize,
        tled: f64,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let tthk = self.cg_thick(node);
        let satderv = self.calc_sat_derivative(node, hcell);
        let f = self.brg * area * tled;
        let wc = f * tthk * self.cg_theta(node);
        let wc0 = f * self.cg_thick0(node) * self.cg_theta0(node);
        let hcof = wcomp_newton_term(wc, wc0, hcell, hcellold, satderv, self.ieslag != 0);
        (hcof, hcof * hcell)
    }

    /// Add the coarse-grained storage terms of each active cell, and its
    /// water compressibility terms, to the model `rhs` and the matrix
    /// values `amat` at the solution position `idxglo` (1-based) of the
    /// cell's diagonal (the coarse-grained loops of csub_fc and csub_fn).
    /// The standard terms first update the compaction, thickness, and void
    /// ratio of a cell when material properties are updated without lag.
    #[allow(clippy::too_many_arguments)]
    pub fn cg_assemble(
        &mut self,
        newton: bool,
        tled: f64,
        hnew: &[f64],
        hold: &[f64],
        idxglo: &[i32],
        rhs: &mut [f64],
        amat: &mut [f64],
    ) {
        for node in 0..self.ibound.len() {
            if self.ibound[node] < 1 {
                continue;
            }
            let idiag = (idxglo[self.grid.ia[node] as usize - 1] - 1) as usize;
            let area = self.grid.area[node];
            let (hcof, r) = if newton {
                self.cg_fn(node, tled, area, hnew[node])
            } else {
                if self.iupdatematprop != 0 && self.ieslag == 0 {
                    let comp = self.cg_calc_comp(node, hnew[node], hold[node]);
                    self.cg_comp[node] = comp;
                    self.cg_update(node);
                }
                self.cg_fc(node, tled, area, hnew[node], hold[node])
            };
            amat[idiag] += hcof;
            rhs[node] += r;
            if self.brg != DZERO {
                let (hcof, r) = if newton {
                    self.cg_wcomp_fn(node, tled, area, hnew[node], hold[node])
                } else {
                    self.cg_wcomp_fc(node, tled, area, hnew[node], hold[node])
                };
                amat[idiag] += hcof;
                rhs[node] += r;
            }
        }
    }
}
