//! Buoyancy (gwf-buy.f90).
//!
//! The density of each cell, the buoyancy terms of each connection, and the
//! density terms of the boundary packages. The matrix terms are returned
//! as a list of additions, in the order the Fortran made them, for the
//! Fortran to add to the solution matrix.

pub mod ffi;

use super::gwf_npf::{DEFAULT_FLOW, Npf};
use crate::utilities::constants::{DHALF, DONE, DZERO};
use crate::utilities::smoothing_functions::s_quadratic_saturation_derivative;

/// An addition to the matrix: the position in the model's connection
/// arrays (1-based) and the value.
pub type MatrixAdd = (i32, f64);

/// Density of the fluid from the concentrations of the species (calcdens).
pub fn calcdens(denseref: f64, drhodc: &[f64], crhoref: &[f64], conc: &[f64]) -> f64 {
    let mut dense = denseref;
    for i in 0..drhodc.len() {
        dense += drhodc[i] * (conc[i] - crhoref[i]);
    }
    dense
}

/// Add the change in density from one species to the density of each cell,
/// for a cell whose transport model is active (buy_calcdens, one species
/// at a time).
pub fn add_species(drhodc: f64, crhoref: f64, conc: &[f64], icbund: &[i32], dense: &mut [f64]) {
    for n in 0..dense.len() {
        let c = if icbund[n] == 0 { DZERO } else { conc[n] };
        dense[n] += drhodc * (c - crhoref);
    }
}

/// Elevation of the middle of the saturated part of each cell
/// (buy_calcelev).
pub fn calcelev(top: &[f64], bot: &[f64], sat: &[f64], elev: &mut [f64]) {
    for n in 0..elev.len() {
        let (tp, bt) = (top[n], bot[n]);
        elev[n] = bt + DHALF * sat[n] * (tp - bt);
    }
}

/// The buoyancy package and the NPF package it corrects.
pub struct Buy<'a> {
    /// 0 freshwater head, 1 hydraulic head on the right-hand side, 2
    /// hydraulic head in the matrix
    pub iform: i32,
    pub ireadelev: i32,
    pub denseref: f64,
    pub dense: &'a [f64],
    pub elev: &'a [f64],
    pub npf: &'a Npf<'a>,
}

impl Buy<'_> {
    fn isym(&self, ipos: usize) -> usize {
        self.npf.jas[ipos] as usize - 1
    }

    /// Weight of cell n in the average over the connection.
    fn weight(&self, n: usize, m: usize, js: usize) -> f64 {
        let p = self.npf;
        let (cl1, cl2) = if m > n {
            (p.cl1[js], p.cl2[js])
        } else {
            (p.cl2[js], p.cl1[js])
        };
        cl1 / (cl1 + cl2)
    }

    /// Elevations of n and m for the hydraulic head formulation, and the
    /// weight of n recalculated for a vertical connection so the change in
    /// density stays where CL1 and CL2 place it for full cells
    /// (hh_weight_elev).
    fn hh_weight_elev(&self, n: usize, m: usize, js: usize, wt: f64) -> (f64, f64, f64) {
        let p = self.npf;
        let elevn = self.elev[n];
        let elevm = self.elev[m];
        if p.ihc[js] != 0 {
            return (wt, elevn, elevm);
        }
        let zcn = DHALF * (p.top[n] + p.bot[n]);
        let zcm = DHALF * (p.top[m] + p.bot[m]);
        if elevn == zcn && elevm == zcm {
            return (wt, elevn, elevm);
        }
        if elevn == elevm {
            return (wt, elevn, elevm);
        }
        let zswitch = zcn - wt * (zcn - zcm);
        let wt = (elevn - zswitch) / (elevn - elevm);
        (wt.clamp(DZERO, DONE), elevn, elevm)
    }

    /// Elevation of the middle of the saturated part of cell n.
    fn sat_elev(&self, n: usize) -> f64 {
        let p = self.npf;
        let (tp, bt) = (p.top[n], p.bot[n]);
        bt + DHALF * p.sat[n] * (tp - bt)
    }

    /// Elevations of n and m for the freshwater head formulation.
    fn freshwater_elevs(&self, n: usize, m: usize) -> (f64, f64) {
        if self.ireadelev == 0 {
            (self.sat_elev(n), self.sat_elev(m))
        } else {
            (self.elev[n], self.elev[m])
        }
    }

    /// Saturations of n and m, from the cell with the higher bottom if
    /// NPF uses it (npf_sats).
    fn sats(&self, n: usize, m: usize, hn: f64, hm: f64) -> (f64, f64) {
        let p = self.npf;
        if p.ihighcellsat != 0 {
            p.highest_cell_saturation(n, m, hn, hm)
        } else {
            (p.sat[n], p.sat[m])
        }
    }

    /// Conductance of the connection at ipos, from the upstream cell of the
    /// total flow for a horizontal connection under Newton-Raphson
    /// (buy_hcond for horizontal connections).
    fn conductance(&self, n: usize, m: usize, ipos: usize, hn: f64, hm: f64) -> f64 {
        let p = self.npf;
        let cond = p.conductance(n, m, ipos, hn, hm);
        let js = self.isym(ipos);
        if p.ihc[js] == 0 || p.inewton == 0 {
            return cond;
        }
        if p.ibound[n] == 0 || p.ibound[m] == 0 {
            return cond;
        }
        if p.icelltype[n] == 0 && p.icelltype[m] == 0 {
            return cond;
        }
        let (satn, satm) = self.sats(n, m, hn, hm);
        let (_, iupf, _) = self.upstream_cells(n, m, ipos, hn, hm);
        if iupf == n {
            satn * p.condsat[js]
        } else {
            satm * p.condsat[js]
        }
    }

    /// Buoyancy flow into n for the freshwater head formulation (calcbuy).
    fn calcbuy(&self, n: usize, m: usize, ipos: usize, hn: f64, hm: f64) -> f64 {
        let js = self.isym(ipos);
        let wt = self.weight(n, m, js);
        let avgdense = wt * self.dense[n] + (DONE - wt) * self.dense[m];
        let (elevn, elevm) = self.freshwater_elevs(n, m);
        let cond = self.conductance(n, m, ipos, hn, hm);
        cond * (avgdense - self.denseref) / self.denseref * (elevm - elevn)
    }

    /// Right-hand side and matrix terms of the hydraulic head formulations
    /// (calchhterms).
    fn calchhterms(&self, n: usize, m: usize, ipos: usize, hn: f64, hm: f64) -> (f64, f64, f64) {
        let js = self.isym(ipos);
        let wt = self.weight(n, m, js);
        let (wt, elevn, elevm) = self.hh_weight_elev(n, m, js, wt);
        let elevnm = (DONE - wt) * elevn + wt * elevm;
        let cond = self.conductance(n, m, ipos, hn, hm);
        let rhonormn = self.dense[n] / self.denseref;
        let rhonormm = self.dense[m] / self.denseref;
        let rhoterm = wt * rhonormn + (DONE - wt) * rhonormm;
        let mut amatnn = cond * (rhoterm - DONE);
        let mut amatnm = amatnn;
        let mut rhsterm = -cond * (rhonormm - rhonormn) * elevnm;
        if self.iform == 1 {
            let hphi = (DONE - wt) * hn + wt * hm;
            rhsterm += cond * hphi * (rhonormm - rhonormn);
        } else {
            amatnn -= cond * (DONE - wt) * (rhonormm - rhonormn);
            amatnm += cond * wt * (rhonormm - rhonormn);
        }
        (rhsterm, amatnn, amatnm)
    }

    /// Buoyancy flow from the higher into the lower numbered cell per unit
    /// conductance (calc_gbuy).
    fn calc_gbuy(&self, n: usize, m: usize, ipos: usize, hn: f64, hm: f64) -> f64 {
        let js = self.isym(ipos);
        let wt = self.weight(n, m, js);
        let rhonormn = self.dense[n] / self.denseref;
        let rhonormm = self.dense[m] / self.denseref;
        if self.iform == 0 {
            let rhoterm = wt * rhonormn + (DONE - wt) * rhonormm;
            let (elevn, elevm) = self.freshwater_elevs(n, m);
            (rhoterm - DONE) * (elevm - elevn)
        } else {
            let (wt, elevn, elevm) = self.hh_weight_elev(n, m, js, wt);
            let rhoterm = wt * rhonormn + (DONE - wt) * rhonormm;
            let elevnm = (DONE - wt) * elevn + wt * elevm;
            (rhoterm - DONE) * (hm - hn)
                + (rhonormm - rhonormn) * ((DONE - wt) * hn + wt * hm - elevnm)
        }
    }

    /// Upstream cells of a connection from the head difference and from the
    /// total flow, and the buoyancy flow per unit conductance
    /// (upstream_cells).
    fn upstream_cells(
        &self,
        n: usize,
        m: usize,
        ipos: usize,
        hn: f64,
        hm: f64,
    ) -> (usize, usize, f64) {
        let (nlo, nhi, hlo, hhi) = if n < m {
            (n, m, hn, hm)
        } else {
            (m, n, hm, hn)
        };
        let iuph = if hlo > hhi { nlo } else { nhi };
        if self.iform != 0 && self.dense[nlo] == self.dense[nhi] {
            let gbuy = (self.dense[nlo] / self.denseref - DONE) * (hhi - hlo);
            return (iuph, iuph, gbuy);
        }
        let gbuy = self.calc_gbuy(nlo, nhi, ipos, hlo, hhi);
        let iupf = if hlo > hhi + gbuy { nlo } else { nhi };
        (iuph, iupf, gbuy)
    }

    /// Change in the NPF conductance when the upstream cell of the total
    /// flow is not that of the head difference (npf_cond_correction).
    fn cond_correction(&self, n: usize, m: usize, ipos: usize, hnew: &[f64]) -> f64 {
        let p = self.npf;
        if p.inewton == 0 {
            return DZERO;
        }
        let js = self.isym(ipos);
        if p.ihc[js] == 0 || p.ibound[n] == 0 || p.ibound[m] == 0 {
            return DZERO;
        }
        if p.icelltype[n] == 0 && p.icelltype[m] == 0 {
            return DZERO;
        }
        let iposu = if m < n {
            p.isym[ipos] as usize - 1
        } else {
            ipos
        };
        if p.mask[iposu] == 0 || p.iformulation[iposu] != DEFAULT_FLOW {
            return DZERO;
        }
        let (iuph, iupf, _) = self.upstream_cells(n, m, ipos, hnew[n], hnew[m]);
        if iupf == iuph {
            return DZERO;
        }
        let (satn, satm) = self.sats(n, m, hnew[n], hnew[m]);
        if iupf == n {
            p.condsat[js] * (satn - satm)
        } else {
            p.condsat[js] * (satm - satn)
        }
    }

    /// Buoyancy terms of each connection between active cells (buy_fc).
    pub fn fc(&self, hnew: &[f64], rhs: &mut [f64], adds: &mut Vec<MatrixAdd>) {
        let p = self.npf;
        let mut amatnn = DZERO;
        let mut amatnm = DZERO;
        for n in 0..p.ibound.len() {
            if p.ibound[n] == 0 {
                continue;
            }
            let idiag = p.ia[n];
            for ipos in p.ia[n] as usize..p.ia[n + 1] as usize - 1 {
                let m = p.ja[ipos] as usize - 1;
                if p.ibound[m] == 0 {
                    continue;
                }
                let rhsterm = if self.iform == 0 {
                    self.calcbuy(n, m, ipos, hnew[n], hnew[m])
                } else {
                    let (r, nn, nm) = self.calchhterms(n, m, ipos, hnew[n], hnew[m]);
                    amatnn = nn;
                    amatnm = nm;
                    r
                };
                rhs[n] -= rhsterm;
                adds.push((idiag, -amatnn));
                adds.push((ipos as i32 + 1, amatnm));
                let dcond = self.cond_correction(n, m, ipos, hnew);
                if dcond != DZERO {
                    adds.push((idiag, -dcond));
                    adds.push((ipos as i32 + 1, dcond));
                }
            }
        }
    }

    /// Newton-Raphson term of the saturation of the upstream cell iu for
    /// the flow `drive` into n per unit conductance (add_newton_term).
    #[allow(clippy::too_many_arguments)]
    fn newton_term(
        &self,
        n: usize,
        m: usize,
        ipos: usize,
        iu: usize,
        drive: f64,
        hnew: &[f64],
        rhs: &mut [f64],
        adds: &mut Vec<MatrixAdd>,
    ) {
        let p = self.npf;
        if drive == DZERO || p.icelltype[iu] == 0 {
            return;
        }
        let js = self.isym(ipos);
        let (mut topup, mut botup) = (p.top[iu], p.bot[iu]);
        if p.ihc[js] == 2 {
            topup = p.top[n].min(p.top[m]);
            botup = p.bot[n].max(p.bot[m]);
        }
        let derv = s_quadratic_saturation_derivative(topup, botup, hnew[iu], Some(p.satomega));
        let term = p.condsat[js] * derv * drive;
        rhs[n] += term * hnew[iu];
        rhs[m] -= term * hnew[iu];
        if iu == n {
            adds.push((p.ia[n], term));
            if p.ibound[m] > 0 {
                adds.push((p.isym[ipos], -term));
            }
        } else {
            if p.ibound[n] > 0 {
                adds.push((ipos as i32 + 1, term));
            }
            adds.push((p.ia[m], -term));
        }
    }

    /// Newton-Raphson terms of the buoyancy flow of each horizontal
    /// connection next to a convertible cell (buy_fn).
    pub fn fn_(&self, hnew: &[f64], rhs: &mut [f64], adds: &mut Vec<MatrixAdd>) {
        let p = self.npf;
        if p.inewton == 0 {
            return;
        }
        for n in 0..p.ibound.len() {
            if p.ibound[n] == 0 {
                continue;
            }
            for ipos in p.ia[n] as usize..p.ia[n + 1] as usize - 1 {
                let m = p.ja[ipos] as usize - 1;
                if m < n || p.ibound[m] == 0 {
                    continue;
                }
                if p.ihc[self.isym(ipos)] == 0 {
                    continue;
                }
                if p.icelltype[n] == 0 && p.icelltype[m] == 0 {
                    continue;
                }
                let (iuph, iupf, gbuy) = self.upstream_cells(n, m, ipos, hnew[n], hnew[m]);
                self.newton_term(n, m, ipos, iupf, gbuy, hnew, rhs, adds);
                if iupf != iuph && p.mask[ipos] != 0 && p.iformulation[ipos] == DEFAULT_FLOW {
                    let dh = hnew[m] - hnew[n];
                    self.newton_term(n, m, ipos, iuph, -dh, hnew, rhs, adds);
                    self.newton_term(n, m, ipos, iupf, dh, hnew, rhs, adds);
                }
            }
        }
    }

    /// Add the buoyancy flow of each connection to the flows (buy_cq).
    pub fn cq(&self, hnew: &[f64], flowja: &mut [f64]) {
        let p = self.npf;
        for n in 0..p.ibound.len() {
            for ipos in p.ia[n] as usize..p.ia[n + 1] as usize - 1 {
                let m = p.ja[ipos] as usize - 1;
                if m < n {
                    continue;
                }
                let mut dq = if self.iform == 0 {
                    self.calcbuy(n, m, ipos, hnew[n], hnew[m])
                } else {
                    let (rhsterm, amatnn, amatnm) = self.calchhterms(n, m, ipos, hnew[n], hnew[m]);
                    amatnm * hnew[m] - amatnn * hnew[n] + rhsterm
                };
                dq += self.cond_correction(n, m, ipos, hnew) * (hnew[m] - hnew[n]);
                flowja[ipos] += dq;
                let isym = p.isym[ipos] as usize - 1;
                flowja[isym] -= dq;
            }
        }
    }
}

/// Equation of state and the cell arrays the boundary terms need.
pub struct Eos<'a> {
    pub denseref: f64,
    pub drhodc: &'a [f64],
    pub crhoref: &'a [f64],
    pub dense: &'a [f64],
    pub elev: &'a [f64],
}

/// Boundaries of a package and their auxiliary variables.
pub struct Bounds<'a> {
    pub nodelist: &'a [i32],
    pub ibound: &'a [i32],
    /// `naux` values for each boundary
    pub auxvar: &'a [f64],
    pub naux: usize,
    /// auxiliary columns (1-based, 0 if absent) of the density and of the
    /// concentration of each species (all 0 unless every species has one)
    pub locdense: usize,
    pub locconc: &'a [i32],
}

impl Bounds<'_> {
    fn aux(&self, loc: usize, i: usize) -> f64 {
        self.auxvar[loc - 1 + self.naux * i]
    }

    /// Cell (0-based) of boundary i if it is active.
    fn active(&self, i: usize) -> Option<usize> {
        let node = self.nodelist[i] as usize - 1;
        (self.ibound[node] > 0).then_some(node)
    }

    /// Density of boundary i (get_bnd_density).
    fn density(&self, eos: &Eos, i: usize) -> f64 {
        if self.locdense > 0 {
            self.aux(self.locdense, i)
        } else if self.locconc.first().is_some_and(|&l| l > 0) {
            let conc: Vec<f64> = self
                .locconc
                .iter()
                .map(|&l| {
                    if l > 0 {
                        self.aux(l as usize, i)
                    } else {
                        DZERO
                    }
                })
                .collect();
            calcdens(eos.denseref, eos.drhodc, eos.crhoref, &conc)
        } else {
            eos.denseref
        }
    }
}

/// Correction terms of a general-head boundary (calc_ghb_hcof_rhs_terms):
/// the right-hand side and coefficient terms.
#[allow(clippy::too_many_arguments)]
fn ghb_terms(
    denseref: f64,
    denseghb: f64,
    densenode: f64,
    elevghb: f64,
    elevnode: f64,
    hghb: f64,
    cond: f64,
) -> (f64, f64) {
    let avgdense = DHALF * denseghb + DHALF * densenode;
    let avgelev = DHALF * elevghb + DHALF * elevnode;
    let t1 = avgdense / denseref - DONE;
    let t2 = (denseghb - densenode) / denseref;
    let mut hcofterm = -cond * t1;
    hcofterm += DHALF * cond * t2;
    let mut rhsterm = cond * t1 * hghb;
    rhsterm -= cond * t2 * avgelev;
    rhsterm += DHALF * cond * t2 * hghb;
    (rhsterm, hcofterm)
}

/// Correct the terms of each general-head boundary for density
/// (buy_cf_ghb); the elevation is from `locelev` if given.
pub fn cf_ghb(
    eos: &Eos,
    b: &Bounds,
    locelev: usize,
    bhead: &[f64],
    cond: &[f64],
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    for i in 0..b.nodelist.len() {
        let Some(node) = b.active(i) else { continue };
        let denseghb = b.density(eos, i);
        let elevghb = if locelev > 0 {
            b.aux(locelev, i)
        } else {
            eos.elev[node]
        };
        let (rhsterm, hcofterm) = ghb_terms(
            eos.denseref,
            denseghb,
            eos.dense[node],
            elevghb,
            eos.elev[node],
            bhead[i],
            cond[i],
        );
        hcof[i] += hcofterm;
        rhs[i] -= rhsterm;
    }
}

/// Correct the terms of each river reach for density (buy_cf_riv).
#[allow(clippy::too_many_arguments)]
pub fn cf_riv(
    eos: &Eos,
    b: &Bounds,
    locelev: usize,
    hnew: &[f64],
    stage: &[f64],
    rbot: &[f64],
    cond: &[f64],
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    for i in 0..b.nodelist.len() {
        let Some(node) = b.active(i) else { continue };
        let denseriv = b.density(eos, i);
        let elevriv = if locelev > 0 {
            b.aux(locelev, i)
        } else {
            eos.elev[node]
        };
        let (hriv, c) = (stage[i], cond[i]);
        let (rhsterm, hcofterm) = if hnew[node] > rbot[i] {
            ghb_terms(
                eos.denseref,
                denseriv,
                eos.dense[node],
                elevriv,
                eos.elev[node],
                hriv,
                c,
            )
        } else {
            (
                c * (denseriv / eos.denseref - DONE) * (hriv - rbot[i]),
                DZERO,
            )
        };
        hcof[i] += hcofterm;
        rhs[i] -= rhsterm;
    }
}

/// Scale the terms of each drain by the relative density of its cell
/// (buy_cf_drn).
pub fn cf_drn(eos: &Eos, b: &Bounds, hcof: &mut [f64], rhs: &mut [f64]) {
    for i in 0..b.nodelist.len() {
        let Some(node) = b.active(i) else { continue };
        let rho = eos.dense[node] / eos.denseref;
        hcof[i] *= rho;
        rhs[i] *= rho;
    }
}

/// Relative density of each boundary and of its cell, and the elevation of
/// the cell, for LAK, SFR, and MAW (buy_cf_lak, buy_cf_sfr, buy_cf_maw).
pub fn cf_adv(eos: &Eos, b: &Bounds, denseterms: &mut [[f64; 3]]) {
    for (i, t) in denseterms.iter_mut().enumerate().take(b.nodelist.len()) {
        let Some(node) = b.active(i) else { continue };
        let dense = b.density(eos, i);
        *t = [
            dense / eos.denseref,
            eos.dense[node] / eos.denseref,
            eos.elev[node],
        ];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn density_of_cells_and_boundaries() {
        let mut dense = [1000.0; 2];
        add_species(0.7, 0.0, &[35.0, 10.0], &[1, 0], &mut dense);
        assert_eq!(dense, [1000.0 + 0.7 * 35.0, 1000.0]);
        assert_eq!(calcdens(1000.0, &[0.7], &[0.0], &[35.0]), dense[0]);
        let eos = Eos {
            denseref: 1000.0,
            drhodc: &[0.7],
            crhoref: &[0.0],
            dense: &dense,
            elev: &[0.0, 0.0],
        };
        let b = Bounds {
            nodelist: &[1],
            ibound: &[1, 1],
            auxvar: &[35.0],
            naux: 1,
            locdense: 0,
            locconc: &[1],
        };
        // a boundary as dense as its cell adds no buoyancy term
        let (mut hcof, mut rhs) = ([-1.0], [-5.0]);
        cf_ghb(&eos, &b, 0, &[5.0], &[1.0], &mut hcof, &mut rhs);
        let t1 = dense[0] / 1000.0 - 1.0;
        assert_eq!(hcof[0], -1.0 + -t1 + 0.0);
    }
}
