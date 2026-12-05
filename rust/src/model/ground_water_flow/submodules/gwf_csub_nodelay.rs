//! CSUB no-delay interbeds and the interbed terms (gwf-csub-nodelay.f90).

use crate::model::ground_water_flow::gwf_csub::{
    Csub, ERR_NODELAY_THETA, ERR_NODELAY_THICK, calc_znode,
};
use crate::utilities::compaction_util::{compact_layer, storage_newton_term, wcomp_newton_term};
use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::smoothing_functions::{s_quadratic0sp, s_quadratic0sp_derivative};

impl Csub<'_> {
    /// No-delay interbed thickness and porosity after compaction
    /// (csub_nodelay_update).
    pub fn nodelay_update(&mut self, i: usize) {
        let comp = self.tcomp[i] + self.comp[i];
        if comp.abs() > DZERO {
            let mut thick = self.thickini[i];
            let mut theta = self.thetaini[i];
            compact_layer(comp, &mut thick, &mut theta);
            if thick <= DZERO {
                self.error(ERR_NODELAY_THICK, i as i32 + 1, 0, thick);
            }
            if theta <= DZERO {
                self.error(ERR_NODELAY_THETA, i as i32 + 1, 0, theta);
            }
            self.thick[i] = thick;
            self.theta[i] = theta;
        }
    }

    /// No-delay interbed storage coefficients and right-hand side
    /// (csub_nodelay_fc); `tled` defaults to 1/delt. Returns rho1, rho2,
    /// and the right-hand side.
    pub fn nodelay_fc(
        &mut self,
        ib: usize,
        hcell: f64,
        hcellold: f64,
        tled: Option<f64>,
    ) -> (f64, f64, f64) {
        let tled = match tled {
            Some(t) => t,
            None => DONE / self.delt,
        };
        let node = self.node(ib);
        let bot = self.grid.bot[node];
        let top = self.grid.top[node];
        let thick = self.thickini[ib];
        let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
        self.iconvert[ib] = 0;
        let (snnew, snold) = self.calc_sat(node, hcell, hcellold);
        let f = if self.lhead_based {
            DONE
        } else {
            let znode = calc_znode(top, bot, hbar);
            let es = self.cg_es[node];
            let es0 = self.cg_es0[node];
            let theta = self.thetaini[ib];
            self.calc_sfacts(node, bot, znode, theta, es, es0, self.cg_gs[node])
        };
        let sto_fac = tled * snnew * thick * f;
        let sto_fac0 = tled * snold * thick * f;
        let rho1 = self.rci[ib] * sto_fac0;
        let mut rho2 = self.rci[ib] * sto_fac;
        if self.cg_es[node] > self.pcs[ib] {
            self.iconvert[ib] = 1;
            rho2 = self.ci[ib] * sto_fac;
        }
        let rcorr = rho2 * (hcell - hbar);
        let rhs = if self.ielastic[ib] != 0 {
            rho1 * self.cg_es0[node] - rho2 * (self.cg_gs[node] + bot) - rcorr
        } else {
            -rho2 * (self.cg_gs[node] + bot)
                + (self.pcs[ib] * (rho2 - rho1))
                + (rho1 * self.cg_es0[node])
                - rcorr
        };
        self.ske[ib] = rho1;
        self.sk[ib] = rho2;
        (rho1, rho2, rhs)
    }

    /// No-delay interbed compaction (csub_nodelay_calc_comp). Returns the
    /// compaction, rho1, and rho2.
    pub fn nodelay_calc_comp(&mut self, ib: usize, hcell: f64, hcellold: f64) -> (f64, f64, f64) {
        let node = self.node(ib);
        let es = self.cg_es[node];
        let es0 = self.cg_es0[node];
        let pcs = self.pcs[ib];
        let (rho1, rho2, _) = self.nodelay_fc(ib, hcell, hcellold, Some(DONE));
        let comp = if self.ielastic[ib] != 0 {
            rho2 * es - rho1 * es0
        } else {
            -pcs * (rho2 - rho1) - (rho1 * es0) + (rho2 * es)
        };
        (comp, rho1, rho2)
    }

    /// Interbed terms for a cell (csub_interbed_fc).
    pub fn interbed_fc(
        &mut self,
        ib: usize,
        node: usize,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let mut rhs = DZERO;
        let mut hcof = DZERO;
        if self.ibound[node] > 0 {
            let f;
            if self.idelay[ib] == 0 {
                if self.iupdatematprop != 0 && self.ieslag == 0 {
                    let (comp, _, _) = self.nodelay_calc_comp(ib, hcell, hcellold);
                    self.comp[ib] = comp;
                    self.nodelay_update(ib);
                }
                let (_, rho2, r) = self.nodelay_fc(ib, hcell, hcellold, None);
                hcof = rho2;
                rhs = r;
                f = area;
            } else {
                if self.iupdatematprop != 0 && self.ieslag == 0 {
                    let (comp, _, _) = self.delay_calc_comp(ib, hcell, hcellold);
                    self.comp[ib] = comp;
                    self.delay_update(ib);
                }
                self.delay_sln(ib, hcell, true);
                (hcof, rhs) = self.delay_fc(ib);
                f = area * self.rnb[ib];
            }
            rhs *= f;
            hcof = -hcof * f;
        }
        (hcof, rhs)
    }

    /// No-delay interbed Newton-Raphson terms for a cell
    /// (csub_interbed_fn).
    pub fn interbed_fn(
        &mut self,
        ib: usize,
        node: usize,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        if self.ibound[node] <= 0 || self.idelay[ib] != 0 {
            return (DZERO, DZERO);
        }
        let bot = self.grid.bot[node];
        let (snnew, snold) = self.calc_sat(node, hcell, hcellold);
        let satderv = self.calc_sat_derivative(node, hcell);
        let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
        let hbarderv = s_quadratic0sp_derivative(hcell, bot, Some(self.satomega));
        let es = self.cg_gs[node] + bot - hbar;
        let (rho1, rho2, _) = self.nodelay_fc(ib, hcell, hcellold, None);
        // storage coefficients without the saturation; satderv is zero where
        // the saturation is zero
        let mut rho1s = DZERO;
        let mut rho2s = DZERO;
        if snnew > DZERO {
            rho2s = guarded_div(rho2, snnew, snnew > DZERO);
        }
        if snold > DZERO {
            rho1s = guarded_div(rho1, snold, snold > DZERO);
        }
        let mut pcs = DZERO;
        if self.ielastic[ib] == 0 {
            pcs = self.pcs[ib];
        }
        let mut hcof = storage_newton_term(
            rho2s,
            rho1s,
            snnew,
            satderv,
            hbarderv,
            es,
            self.cg_es0[node],
            pcs,
            self.ieslag != 0,
        );
        // use the Picard term when the interbed switched between elastic and
        // inelastic storage since the last Newton-Raphson term
        if self.iconvert[ib] != self.iconvert_nr[ib] {
            hcof = DZERO;
        }
        self.iconvert_nr[ib] = self.iconvert[ib];
        hcof *= area;
        (hcof, hcof * hcell)
    }

    /// No-delay interbed water compressibility terms
    /// (csub_nodelay_wcomp_fc).
    #[allow(clippy::too_many_arguments)]
    pub fn nodelay_wcomp_fc(
        &self,
        ib: usize,
        node: usize,
        tled: f64,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let (snnew, snold) = self.calc_sat(node, hcell, hcellold);
        let f = self.brg * area * tled;
        let wc0 = f * self.theta0(ib) * self.thick0(ib);
        let wc = f * self.theta(ib) * self.thick(ib);
        (-wc * snnew, -wc0 * snold * hcellold)
    }

    /// No-delay interbed water compressibility Newton-Raphson terms
    /// (csub_nodelay_wcomp_fn).
    #[allow(clippy::too_many_arguments)]
    pub fn nodelay_wcomp_fn(
        &self,
        ib: usize,
        node: usize,
        tled: f64,
        area: f64,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let f = self.brg * area * tled;
        let satderv = self.calc_sat_derivative(node, hcell);
        let wc = f * self.theta(ib) * self.thick(ib);
        let wc0 = f * self.theta0(ib) * self.thick0(ib);
        let hcof = wcomp_newton_term(wc, wc0, hcell, hcellold, satderv, self.ieslag != 0);
        (hcof, hcof * hcell)
    }

    /// Add the terms of each interbed, and the water compressibility terms
    /// of a no-delay interbed, to the model `rhs` and the matrix values
    /// `amat` at the solution position `idxglo` (1-based) of its cell's
    /// diagonal (the interbed loops of csub_fc and csub_fn). The
    /// Newton-Raphson loop skips interbeds in inactive cells.
    #[allow(clippy::too_many_arguments)]
    pub fn interbed_assemble(
        &mut self,
        newton: bool,
        tled: f64,
        hnew: &[f64],
        hold: &[f64],
        idxglo: &[i32],
        rhs: &mut [f64],
        amat: &mut [f64],
    ) {
        for ib in 0..self.ninterbeds {
            let node = self.nodelist[ib] as usize - 1;
            if newton && self.ibound[node] < 1 {
                continue;
            }
            let idiag = (idxglo[self.grid.ia[node] as usize - 1] - 1) as usize;
            let area = self.grid.area[node];
            let (hcof, r) = if newton {
                self.interbed_fn(ib, node, area, hnew[node], hold[node])
            } else {
                self.interbed_fc(ib, node, area, hnew[node], hold[node])
            };
            amat[idiag] += hcof;
            rhs[node] += r;
            if self.brg != DZERO && self.idelay[ib] == 0 {
                let (hcof, r) = if newton {
                    self.nodelay_wcomp_fn(ib, node, tled, area, hnew[node], hold[node])
                } else {
                    self.nodelay_wcomp_fc(ib, node, tled, area, hnew[node], hold[node])
                };
                amat[idiag] += hcof;
                rhs[node] += r;
            }
        }
    }
}
