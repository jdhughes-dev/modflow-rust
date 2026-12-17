//! CSUB storage and compaction rates and the delay interbed convergence
//! check (gwf-csub-budget.f90).

use crate::model::ground_water_flow::gwf_csub::Csub;
use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Elastic storage only (interbed ielastic).
const INTERBED_ELASTIC: i32 = 1;
/// Effective stress not above the preconsolidation stress (iconvert).
const STORAGE_ELASTIC: i32 = 0;

/// Budget arrays the kernels do not use: by cell, the coarse-grained
/// storage rate, water compressibility storage rate, and thickness; by
/// interbed, the elastic and inelastic storage rates and total compaction;
/// by delay interbed, the flow across its top and bottom.
pub struct CsubBudget<'a> {
    pub cg_stor: &'a mut [f64],
    pub cell_wcstor: &'a mut [f64],
    pub cell_thick: &'a mut [f64],
    pub storagee: &'a mut [f64],
    pub storagei: &'a mut [f64],
    pub tcompe: &'a mut [f64],
    pub tcompi: &'a mut [f64],
    pub dbflowtop: &'a mut [f64],
    pub dbflowbot: &'a mut [f64],
}

impl Csub<'_> {
    /// Reciprocal of the time step length, or zero for a zero step.
    fn tled(&self) -> f64 {
        if self.delt > DZERO {
            guarded_div(DONE, self.delt, self.delt > DZERO)
        } else {
            DZERO
        }
    }

    /// Storage rates of the coarse-grained material and each interbed and
    /// their water compressibility, added to the diagonal of `flowja`, and
    /// the compaction of the step; unless `suppress`, the totals and the
    /// material properties are updated (csub_cq).
    pub fn csub_cq(
        &mut self,
        b: &mut CsubBudget,
        hnew: &[f64],
        hold: &[f64],
        gwfiss: i32,
        suppress: bool,
        flowja: &mut [f64],
    ) {
        // coarse-grained storage
        for node in 0..self.grid.nodes {
            let idiag = (self.grid.ia[node] - 1) as usize;
            let area = self.grid.area[node];
            let mut comp = DZERO;
            let mut rrate = DZERO;
            let mut rratewc = DZERO;
            if gwfiss == 0 {
                let tled = self.tled();
                if self.ibound[node] > 0 && self.cg_thickini[node] > DZERO {
                    let (hcof, rhs) = self.cg_fc(node, tled, area, hnew[node], hold[node]);
                    rrate = hcof * hnew[node] - rhs;
                    comp = self.cg_calc_comp(node, hnew[node], hold[node]);
                    let (hcof, rhs) = self.cg_wcomp_fc(node, tled, area, hnew[node], hold[node]);
                    rratewc = hcof * hnew[node] - rhs;
                }
            }
            b.cg_stor[node] = rrate;
            b.cell_wcstor[node] = rratewc;
            b.cell_thick[node] = self.cg_thick(node);
            self.cg_comp[node] = comp;
            if !suppress {
                if self.iupdatematprop != 0 {
                    self.cg_update(node);
                }
                self.cg_tcomp[node] += comp;
            }
            flowja[idiag] += rrate;
            flowja[idiag] += rratewc;
        }

        // reset the delay bed counter for the time step
        if !self.idb_nconv_count.is_empty() {
            self.idb_nconv_count[0] = 0;
        }

        // interbed storage
        for ib in 0..self.ninterbeds {
            let idelay = self.delay(ib);
            let thick = match idelay {
                None => self.thick(ib),
                Some(_) => self.thick(ib) * self.rnb[ib],
            };
            let node = (self.nodelist[ib] - 1) as usize;
            let idiag = (self.grid.ia[node] - 1) as usize;
            let area = self.grid.area[node];
            b.cell_thick[node] += thick;

            if gwfiss == 0 {
                let tledm = self.tled();

                // inactive and constant head cells have no interbed storage
                if self.ibound[node] < 1 {
                    b.storagee[ib] = DZERO;
                    b.storagei[ib] = DZERO;
                    if let Some(id) = idelay {
                        b.dbflowtop[id] = DZERO;
                        b.dbflowbot[id] = DZERO;
                    }
                    continue;
                }
                let h = hnew[node];
                let h0 = hold[node];
                let rratewc = match idelay {
                    None => {
                        let (comp, rho1, rho2) = self.nodelay_calc_comp(ib, h, h0);
                        let es = self.cg_es[node];
                        let pcs = self.pcs[ib];
                        let es0 = self.cg_es0[node];
                        let mut stoe;
                        let mut stoi = DZERO;
                        if self.ielastic[ib] == INTERBED_ELASTIC
                            || self.iconvert[ib] == STORAGE_ELASTIC
                        {
                            stoe = comp;
                        } else {
                            stoi = -pcs * rho2 + (rho2 * es);
                            stoe = pcs * rho1 - (rho1 * es0);
                        }
                        let compe = stoe;
                        let compi = stoi;
                        stoe *= area;
                        stoi *= area;
                        b.storagee[ib] = stoe * tledm;
                        b.storagei[ib] = stoi * tledm;
                        self.comp[ib] = comp;
                        if !suppress {
                            if self.iupdatematprop != 0 {
                                self.nodelay_update(ib);
                            }
                            self.tcomp[ib] += comp;
                            b.tcompe[ib] += compe;
                            b.tcompi[ib] += compi;
                        }
                        let (hcof, rhs) = self.nodelay_wcomp_fc(ib, node, tledm, area, h, h0);
                        hcof * h - rhs
                    }
                    Some(id) => {
                        let (stoe, stoi) = self.delay_calc_dstor(ib, h);
                        b.storagee[ib] = stoe * area * self.rnb[ib] * tledm;
                        b.storagei[ib] = stoi * area * self.rnb[ib] * tledm;

                        // flow across the top and bottom of the interbed
                        let nn = self.ndelaycells;
                        b.dbflowtop[id] = self.calc_delay_flow(ib, 0, h) * area * self.rnb[ib];
                        b.dbflowbot[id] = self.calc_delay_flow(ib, nn - 1, h) * area * self.rnb[ib];

                        if !suppress {
                            let (comp, compi, compe) = self.delay_calc_comp(ib, h, h0);
                            if self.iupdatematprop != 0 {
                                self.delay_update(ib);
                            }
                            self.tcomp[ib] += comp;
                            b.tcompi[ib] += compi;
                            b.tcompe[ib] += compe;
                            for n in 0..nn {
                                let i = self.db(n, id);
                                self.dbtcomp[i] += self.dbcomp[i];
                            }
                            self.delay_head_check(ib);
                        }
                        let q = self.delay_calc_wcomp(ib);
                        q * area * self.rnb[ib]
                    }
                };
                b.cell_wcstor[node] += rratewc;
                flowja[idiag] += rratewc;
            } else {
                b.storagee[ib] = DZERO;
                b.storagei[ib] = DZERO;
                if let Some(id) = idelay {
                    b.dbflowtop[id] = DZERO;
                    b.dbflowbot[id] = DZERO;
                }
            }
            flowja[idiag] += b.storagee[ib];
            flowja[idiag] += b.storagei[ib];
        }
    }

    /// Largest head change in a delay interbed, and largest difference,
    /// as a depth over the time step, between the change in storage in a
    /// delay interbed and its flow to the cell, each with its 1-based
    /// interbed (the final check of csub_cc).
    pub fn csub_cc_changes(&mut self, hnew: &[f64]) -> [(f64, i32); 2] {
        let tled = self.tled();
        let mut dmax = [(DZERO, 0); 2];
        let mut first = true;
        for ib in 0..self.ninterbeds {
            let Some(id) = self.delay(ib) else {
                continue;
            };
            let node = (self.nodelist[ib] - 1) as usize;
            if self.ibound[node] < 1 {
                continue;
            }
            let dh = self.dbdhmax[id];
            let area = self.grid.area[node];
            let hcell = hnew[node];

            // change in storage, with water compressibility
            let (stoe, stoi) = self.delay_calc_dstor(ib, hcell);
            let mut v1 = (stoe + stoi) * area * self.rnb[ib] * tled;
            let dwc = self.delay_calc_wcomp(ib);
            v1 += dwc * area * self.rnb[ib];

            // flow between the interbed and the cell
            let (hcof, rhs) = self.delay_fc(ib);
            let v2 = (-hcof * hcell - rhs) * area * self.rnb[ib];

            // difference as a depth
            let mut df = v2 - v1;
            df = df * self.delt / area;

            let loc = ib as i32 + 1;
            if first {
                first = false;
                dmax = [(dh, loc), (df, loc)];
            } else {
                if dh.abs() > dmax[0].0.abs() {
                    dmax[0] = (dh, loc);
                }
                if df.abs() > dmax[1].0.abs() {
                    dmax[1] = (df, loc);
                }
            }
        }
        dmax
    }
}
