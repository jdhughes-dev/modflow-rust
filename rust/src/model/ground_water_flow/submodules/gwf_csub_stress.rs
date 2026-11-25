//! CSUB stresses and initial states (gwf-csub-stress.f90).

use crate::model::ground_water_flow::gwf_csub::{
    Csub, DLOG10ES, ERR_CG_INDEX, ERR_IB_INDEX, calc_znode,
};
use crate::utilities::compaction_util::{adjust_eff_stress, porosity_to_void_ratio};
use crate::utilities::constants::{DHALF, DONE, DZERO};
use crate::utilities::smoothing_functions::s_quadratic0sp;

impl Csub<'_> {
    /// Geostatic and effective stress at the bottom of each cell
    /// (csub_cg_calc_stress).
    pub fn cg_calc_stress(&mut self, hnew: &[f64]) {
        let nodes = self.grid.nodes;
        if self.iupdatestress != 0 {
            // geostatic stress of each cell
            for node in 0..nodes {
                let top = self.grid.top[node];
                let bot = self.grid.bot[node];
                let thick = top - bot;
                let hcell = if self.ibound[node] != 0 {
                    hnew[node]
                } else {
                    bot
                };
                let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
                let gs = if hcell < top {
                    (top - hbar) * self.sgm[node] + (hbar - bot) * self.sgs[node]
                } else {
                    thick * self.sgs[node]
                };
                self.cg_gs[node] = gs;
            }
            // overlying geostatic stress not represented in the model
            for nn in 0..self.nbound {
                let node = self.nodelistsig0[nn] as usize - 1;
                self.cg_gs[node] += self.sig0[nn];
            }
            // add the geostatic stress of the cells above
            for node in 0..nodes {
                let mut gs = self.cg_gs[node];
                let ia0 = self.grid.ia[node] as usize;
                let ia1 = self.grid.ia[node + 1] as usize - 1;
                for ii in ia0..ia1 {
                    let m = self.grid.ja[ii] as usize - 1;
                    let idx_conn = self.grid.jas[ii] as usize - 1;
                    if self.grid.ihc[idx_conn] == 0 && m < node {
                        if self.ndim != 1 {
                            gs += self.cg_gs[m];
                        } else {
                            let va_scale = self.grid.hwva[idx_conn] / self.grid.area[node];
                            let gs_conn = self.cg_gs[m];
                            gs += gs_conn * va_scale;
                        }
                    }
                }
                self.cg_gs[node] = gs;
            }
        }
        // effective stress
        for node in 0..nodes {
            let bot = self.grid.bot[node];
            let hcell = if self.ibound[node] != 0 {
                hnew[node]
            } else {
                bot
            };
            let hbar = s_quadratic0sp(hcell, bot, Some(self.satomega));
            let phead = hbar - bot;
            self.cg_es[node] = self.cg_gs[node] - phead;
        }
    }

    /// Initial stresses, preconsolidation stresses, and storage
    /// coefficients (the calculations of csub_set_initial_state).
    pub fn set_initial_state(&mut self, hnew: &[f64]) {
        let nodes = self.grid.nodes;
        self.cg_calc_stress(hnew);
        for node in 0..nodes {
            self.cg_es0[node] = self.cg_es[node];
        }
        for ib in 0..self.ninterbeds {
            let node = self.node(ib);
            let bot = self.grid.bot[node];
            let hcell = hnew[node];
            let pcs0 = self.pcs[ib];
            let mut pcs = pcs0;
            if self.ispecified_pcs == 0 {
                // relative preconsolidation stress
                if self.ipch != 0 {
                    pcs = self.cg_es[node] - pcs0;
                } else {
                    pcs = self.cg_es[node] + pcs0;
                }
            } else {
                // specified preconsolidation stress
                if self.ipch != 0 {
                    pcs = self.cg_gs[node] - (pcs0 - bot);
                }
                if pcs < self.cg_es[node] {
                    pcs = self.cg_es[node];
                }
            }
            self.pcs[ib] = pcs;
            if let Some(idelay) = self.delay(ib) {
                let dzhalf = DHALF * self.dbdzini[self.db(0, idelay)];
                // heads first, since they set the delay cell stresses
                for n in 0..self.ndelaycells {
                    let i = self.db(n, idelay);
                    if self.ispecified_dbh == 0 {
                        self.dbh[i] += hcell;
                    } else {
                        self.dbh[i] = hcell;
                    }
                    self.dbh0[i] = self.dbh[i];
                }
                self.delay_calc_stress(ib, hcell);
                let pcs = self.pcs[ib];
                for n in 0..self.ndelaycells {
                    let i = self.db(n, idelay);
                    let zbot = self.dbz[i] - dzhalf;
                    self.dbpcs[i] = pcs - (zbot - bot) * (self.sgs[node] - DONE);
                    self.dbes0[i] = self.dbes[i];
                }
            }
        }
        // coarse-grained storage coefficients
        for node in 0..nodes {
            let theta = self.cg_theta(node);
            let fact = self.index_factor(node, theta, hnew);
            self.cg_ske_cr[node] *= fact;
            if fact <= DZERO {
                self.error(ERR_CG_INDEX, node as i32 + 1, 0, fact);
            }
        }
        // interbed compression indices
        for ib in 0..self.ninterbeds {
            let node = self.node(ib);
            let theta = self.theta(ib);
            let fact = self.index_factor(node, theta, hnew);
            self.ci[ib] *= fact;
            self.rci[ib] *= fact;
            if fact <= DZERO {
                self.error(ERR_IB_INDEX, ib as i32 + 1, node as i32 + 1, fact);
            }
        }
    }

    /// Factor converting a compression index or specified storage to a
    /// storage coefficient.
    fn index_factor(&self, node: usize, theta: f64, hnew: &[f64]) -> f64 {
        if self.istoragec == 1 {
            if self.lhead_based {
                DONE
            } else {
                let top = self.grid.top[node];
                let bot = self.grid.bot[node];
                let void_ratio = porosity_to_void_ratio(theta);
                let es = self.cg_es[node];
                let hbar = s_quadratic0sp(hnew[node], bot, Some(self.satomega));
                let znode = calc_znode(top, bot, hbar);
                let fact = adjust_eff_stress(es, bot, znode, self.sgs[node]);
                fact * (DONE + void_ratio)
            }
        } else {
            DLOG10ES
        }
    }
}
