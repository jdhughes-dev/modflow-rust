//! Advanced package transport terms (tsp-apt.f90 and the term routines of
//! gwt-lkt.f90, gwt-sft.f90, gwt-mwt.f90, gwt-uzt.f90, gwe-lke.f90,
//! gwe-sfe.f90, gwe-mwe.f90, and gwe-uze.f90).

pub mod ffi;

use crate::utilities::constants::{DONE, DZERO};

/// Inflow at a specified concentration, on the right-hand side.
pub const TERM_SPEC: i32 = 1;
/// Flow at the feature concentration, on the diagonal.
pub const TERM_FEATURE: i32 = 2;
/// Flow at a specified concentration, on the diagonal (UZT rejected
/// infiltration).
pub const TERM_SPEC_HCOF: i32 = 3;
/// Specified concentration for inflow, feature concentration for outflow.
pub const TERM_RATE: i32 = 4;
/// Evaporation that leaves solute behind unless the feature concentration
/// is below the specified one.
pub const TERM_EVAP: i32 = 5;
/// Latent heat of evaporation.
pub const TERM_LATENT: i32 = 6;
/// Upstream-weighted flow between features.
pub const TERM_FJF: i32 = 7;
/// Thermal conduction between a feature and its cell.
pub const TERM_COND: i32 = 8;

/// Matrix layouts: feature rows, feature rows with conduction to the
/// cells, and UZE, whose features share the rows of their cells.
pub const LAYOUT_FEATURE: i32 = 0;
pub const LAYOUT_COND: i32 = 1;
pub const LAYOUT_UZE: i32 = 2;

/// Conduction terms that follow the package terms of the budget object:
/// none, LKE's (the cells of its LAKEBED-COND term, the flows of the
/// features' boundaries corrected by feature), MWE's (by entry), SFE's
/// (the GWF term's cells, written for active reaches only), and UZE's
/// thermal equilibrium term.
pub const COND_NONE: i32 = 0;
pub const COND_LKE: i32 = 1;
pub const COND_MWE: i32 = 2;
pub const COND_SFE: i32 = 3;
pub const COND_UZE: i32 = 4;

/// A flow budget term; `id1` and `id2` are 1-based and `auxvar` is
/// (naux, maxlist).
pub struct BudTerm<'a> {
    pub nlist: usize,
    pub maxlist: usize,
    pub naux: usize,
    pub id1: &'a [i32],
    pub id2: &'a [i32],
    pub flow: &'a [f64],
    pub auxvar: &'a [f64],
}

/// A package term: its kind, flows, and specified concentrations.
pub struct Term<'a> {
    pub kind: i32,
    pub bud: BudTerm<'a>,
    pub conc: &'a [f64],
    pub heatlat: f64,
}

/// The values of one term entry; `n1` and `n2` are 0-based.
pub struct TermValue {
    pub n1: usize,
    pub n2: usize,
    pub rrate: f64,
    pub rhs: f64,
    pub hcof: f64,
}

/// An advanced transport package; the index arrays are 1-based.
pub struct Apt<'a> {
    pub ncv: usize,
    pub layout: i32,
    pub eqnsclfac: f64,
    pub delt: f64,
    pub xnew: &'a [f64],
    pub xnewpak: &'a [f64],
    pub xoldpak: &'a [f64],
    pub iboundpak: &'a [i32],
    pub qmfrommvr: &'a [f64],
    pub idxlocnode: &'a [i32],
    pub idxpakdiag: &'a [i32],
    pub idxdglo: &'a [i32],
    pub idxoffdglo: &'a [i32],
    pub idxsymdglo: &'a [i32],
    pub idxsymoffdglo: &'a [i32],
    pub idxfjfdglo: &'a [i32],
    pub idxfjfoffdglo: &'a [i32],
    pub gwf: BudTerm<'a>,
    pub sto: Option<BudTerm<'a>>,
    pub tmvr: Option<BudTerm<'a>>,
    pub fjf: Option<BudTerm<'a>>,
    pub ifmvr: bool,
    /// Reach volumes of SFT and SFE, empty for the other packages.
    pub vnew: &'a mut [f64],
    pub vold: &'a [f64],
    /// Conductivity and thickness of the feature bed (LKE, SFE, MWE).
    pub ktf: &'a [f64],
    pub rfeatthk: &'a [f64],
}

/// Matrix additions in the order the Fortran makes them.
struct Additions<'a> {
    ipos: &'a mut [i32],
    value: &'a mut [f64],
    n: usize,
}

impl Additions<'_> {
    fn add(&mut self, ipos: i32, value: f64) {
        self.ipos[self.n] = ipos;
        self.value[self.n] = value;
        self.n += 1;
    }
}

impl Apt<'_> {
    /// New and old volume of a feature (apt_get_volumes, sft_get_volumes,
    /// sfe_get_volumes).
    pub fn get_volumes(&mut self, icv: usize) -> (f64, f64) {
        let mut vold = DZERO;
        let mut vnew = vold;
        if let Some(sto) = &self.sto {
            let qss = sto.flow[icv];
            vnew = sto.auxvar[icv * sto.naux];
            if self.vnew.is_empty() {
                vold = vnew + qss * self.delt;
            } else {
                self.vnew[icv] = vnew;
                if qss != DZERO {
                    vold = vnew + qss * self.delt;
                } else if vnew == DZERO {
                    vold = DZERO;
                } else {
                    vold = self.vold[icv];
                }
            }
        }
        (vnew, vold)
    }

    /// Storage term of a feature (apt_stor_term).
    pub fn stor_term(&mut self, n: usize) -> TermValue {
        let (v1, v0) = self.get_volumes(n);
        let c0 = self.xoldpak[n];
        let c1 = self.xnewpak[n];
        let f = self.eqnsclfac;
        let delt = self.delt;
        TermValue {
            n1: n,
            n2: n,
            rrate: (-c1 * v1 / delt + c0 * v0 / delt) * f,
            rhs: -c0 * v0 * f / delt,
            hcof: -v1 * f / delt,
        }
    }

    /// One entry of a package term (the *_term routines).
    pub fn term(&self, t: &Term, j: usize) -> TermValue {
        let f = self.eqnsclfac;
        let n1 = t.bud.id1[j] as usize - 1;
        let n2 = t.bud.id2[j] as usize - 1;
        let qbnd = t.bud.flow[j];
        let (rrate, rhs, hcof) = match t.kind {
            TERM_SPEC => {
                let rrate = t.conc[n1] * qbnd * f;
                (rrate, -rrate, DZERO)
            }
            TERM_FEATURE => (self.xnewpak[n1] * qbnd * f, DZERO, qbnd * f),
            TERM_SPEC_HCOF => (t.conc[n1] * qbnd * f, DZERO, qbnd * f),
            TERM_RATE => {
                let (ctmp, h, r) = if qbnd < DZERO {
                    (self.xnewpak[n1], qbnd, DZERO)
                } else {
                    let c = t.conc[n1];
                    (c, DZERO, -qbnd * c)
                };
                (qbnd * ctmp * f, r * f, h * f)
            }
            TERM_EVAP => {
                let ctmp = t.conc[n1];
                let omega = if self.xnewpak[n1] < ctmp { DONE } else { DZERO };
                (
                    (omega * qbnd * self.xnewpak[n1] + (DONE - omega) * qbnd * ctmp) * f,
                    -(DONE - omega) * qbnd * ctmp * f,
                    omega * qbnd * f,
                )
            }
            TERM_LATENT => {
                let rrate = qbnd * t.heatlat;
                (rrate, -rrate, DZERO)
            }
            TERM_FJF => {
                let v = self.fjf_term(&t.bud, j);
                (v.rrate, v.rhs, v.hcof)
            }
            TERM_COND => {
                let ctherm = self.ctherm(&t.bud, j);
                (ctherm * (self.xnew[n2] - self.xnewpak[n1]), DZERO, ctherm)
            }
            _ => (DZERO, DZERO, DZERO),
        };
        TermValue {
            n1,
            n2,
            rrate,
            rhs,
            hcof,
        }
    }

    /// Thermal conductance between a feature and its cell; the wetted area
    /// is the last auxiliary variable of the connection.
    fn ctherm(&self, gwf: &BudTerm, j: usize) -> f64 {
        let n = gwf.id1[j] as usize - 1;
        let wa = gwf.auxvar[j * gwf.naux + gwf.naux - 1];
        self.ktf[n] * wa / self.rfeatthk[n]
    }

    /// Feature terms for the matrix (apt_fc_expanded with the package
    /// pak_fc_expanded, or uze_fc_expanded): adds to `rhs` and returns the
    /// number of matrix additions.
    pub fn fc_expanded(
        &mut self,
        terms: &[Term],
        rhs: &mut [f64],
        ipos: &mut [i32],
        value: &mut [f64],
    ) -> usize {
        let mut a = Additions { ipos, value, n: 0 };
        if self.layout == LAYOUT_UZE {
            self.fc_uze(terms, rhs, &mut a);
            return a.n;
        }
        // package terms
        for t in terms {
            for j in 0..t.bud.nlist {
                let v = self.term(t, j);
                let iloc = self.idxlocnode[v.n1] as usize - 1;
                a.add(self.idxpakdiag[v.n1], v.hcof);
                rhs[iloc] += v.rhs;
            }
        }
        // conduction through the feature bed
        if self.layout == LAYOUT_COND {
            for j in 0..self.gwf.nlist {
                let n = self.gwf.id1[j] as usize - 1;
                if self.iboundpak[n] != 0 {
                    let ctherm = self.ctherm(&self.gwf, j);
                    a.add(self.idxdglo[j], -ctherm);
                    a.add(self.idxoffdglo[j], ctherm);
                    a.add(self.idxsymdglo[j], -ctherm);
                    a.add(self.idxsymoffdglo[j], ctherm);
                }
            }
        }
        // storage
        for n in 0..self.ncv {
            let v = self.stor_term(n);
            let iloc = self.idxlocnode[n] as usize - 1;
            a.add(self.idxpakdiag[n], v.hcof);
            rhs[iloc] += v.rhs;
        }
        // to mover
        if let Some(tmvr) = &self.tmvr {
            for j in 0..tmvr.nlist {
                let v = self.tmvr_term(tmvr, j);
                let iloc = self.idxlocnode[v.n1] as usize - 1;
                a.add(self.idxpakdiag[v.n1], v.hcof);
                rhs[iloc] += v.rhs;
            }
        }
        // from mover
        if self.ifmvr {
            for n in 0..self.ncv {
                let iloc = self.idxlocnode[n] as usize - 1;
                rhs[iloc] -= self.qmfrommvr[n];
            }
        }
        // feature-cell connections, relative to the feature
        for j in 0..self.gwf.nlist {
            let n = self.gwf.id1[j] as usize - 1;
            if self.iboundpak[n] != 0 {
                let qbnd = self.gwf.flow[j];
                let omega = if qbnd < DZERO { DONE } else { DZERO };
                let qbnd_scaled = qbnd * self.eqnsclfac;
                a.add(self.idxdglo[j], omega * qbnd_scaled);
                a.add(self.idxoffdglo[j], (DONE - omega) * qbnd_scaled);
                a.add(self.idxsymdglo[j], -(DONE - omega) * qbnd_scaled);
                a.add(self.idxsymoffdglo[j], -omega * qbnd_scaled);
            }
        }
        // feature-feature connections
        if let Some(fjf) = &self.fjf {
            for j in 0..fjf.nlist {
                let qbnd = fjf.flow[j];
                let omega = if qbnd <= DZERO { DONE } else { DZERO };
                let qbnd_scaled = qbnd * self.eqnsclfac;
                a.add(self.idxfjfdglo[j], omega * qbnd_scaled);
                a.add(self.idxfjfoffdglo[j], (DONE - omega) * qbnd_scaled);
            }
        }
        a.n
    }

    /// UZE terms, which go to the rows of the host cells (uze_fc_expanded).
    fn fc_uze(&mut self, terms: &[Term], rhs: &mut [f64], a: &mut Additions) {
        for t in terms {
            for j in 0..t.bud.nlist {
                let v = self.term(t, j);
                let iloc = self.idxlocnode[v.n1] as usize - 1;
                a.add(self.idxsymoffdglo[j], v.hcof);
                rhs[iloc] += v.rhs;
            }
        }
        for n in 0..self.ncv {
            let v = self.stor_term(n);
            let iloc = self.idxlocnode[n] as usize - 1;
            a.add(self.idxsymoffdglo[n], v.hcof);
            rhs[iloc] += v.rhs;
        }
        if let Some(tmvr) = &self.tmvr {
            for j in 0..tmvr.nlist {
                let v = self.tmvr_term(tmvr, j);
                let iloc = self.idxlocnode[v.n1] as usize - 1;
                a.add(self.idxsymoffdglo[j], v.hcof);
                rhs[iloc] += v.rhs;
            }
        }
        if self.ifmvr {
            for n in 0..self.ncv {
                let iloc = self.idxlocnode[n] as usize - 1;
                rhs[iloc] -= self.qmfrommvr[n];
            }
        }
        // the feature temperature equals that of its cell
        for j in 0..self.gwf.nlist {
            let n = self.gwf.id1[j] as usize - 1;
            if self.iboundpak[n] != 0 {
                a.add(self.idxdglo[j], DONE);
                a.add(self.idxoffdglo[j], -DONE);
            }
        }
        if let Some(fjf) = &self.fjf {
            for j in 0..fjf.nlist {
                let qbnd = fjf.flow[j];
                let omega = if qbnd <= DZERO { DONE } else { DZERO };
                a.add(self.idxfjfdglo[j], omega * qbnd * self.eqnsclfac);
                a.add(
                    self.idxfjfoffdglo[j],
                    (DONE - omega) * qbnd * self.eqnsclfac,
                );
            }
        }
    }

    /// To-mover term (apt_tmvr_term).
    fn tmvr_term(&self, tmvr: &BudTerm, j: usize) -> TermValue {
        let n1 = tmvr.id1[j] as usize - 1;
        let n2 = tmvr.id2[j] as usize - 1;
        let qbnd = tmvr.flow[j];
        let f = self.eqnsclfac;
        TermValue {
            n1,
            n2,
            rrate: self.xnewpak[n1] * qbnd * f,
            rhs: DZERO,
            hcof: qbnd * f,
        }
    }

    /// Upstream-weighted flow between features (apt_fjf_term).
    fn fjf_term(&self, fjf: &BudTerm, j: usize) -> TermValue {
        let n1 = fjf.id1[j] as usize - 1;
        let n2 = fjf.id2[j] as usize - 1;
        let qbnd = fjf.flow[j];
        let ctmp = if qbnd <= DZERO {
            self.xnewpak[n1]
        } else {
            self.xnewpak[n2]
        };
        let rrate = ctmp * qbnd * self.eqnsclfac;
        TermValue {
            n1,
            n2,
            rrate,
            rhs: -rrate * self.eqnsclfac,
            hcof: DZERO,
        }
    }

    /// Feature-cell coefficients for the budget (apt_cfupdate).
    pub fn cfupdate(&self, hcof: &mut [f64], rhs: &mut [f64]) {
        for j in 0..self.gwf.nlist {
            let n = self.gwf.id1[j] as usize - 1;
            hcof[j] = DZERO;
            rhs[j] = DZERO;
            if self.iboundpak[n] != 0 {
                let qbnd = self.gwf.flow[j];
                let omega = if qbnd < DZERO { DONE } else { DZERO };
                hcof[j] = -((DONE - omega) * qbnd * self.eqnsclfac);
                rhs[j] = omega * qbnd * self.xnewpak[n] * self.eqnsclfac;
            }
        }
    }

    /// Storage rate of each active feature (apt_cq).
    pub fn storage_rates(&mut self, qsto: &mut [f64]) {
        for n in 0..self.ncv {
            let mut rrate = DZERO;
            if self.iboundpak[n] > 0 {
                rrate = self.stor_term(n).rrate;
            }
            qsto[n] = rrate;
        }
    }

    /// Fill the terms of the package budget object (apt_fill_budobj, with
    /// the package's pak_fill_budobj given by its `terms` in order), and
    /// the flows into each constant feature `ccterm`. `hcof` and `rhs` are
    /// the feature-cell coefficients, `x` the model values, `qsto` the
    /// storage rates, and `featureauxvar` (naux, ncv).
    #[allow(clippy::too_many_arguments)]
    pub fn fill_budobj(
        &mut self,
        terms: &[Term],
        hcof: &[f64],
        rhs: &[f64],
        x: &[f64],
        qsto: &[f64],
        maxbound: usize,
        naux: usize,
        featureauxvar: &[f64],
        ccterm: &mut [f64],
        p: &BudObjPositions,
        bud: &mut [BudObjTerm],
    ) -> usize {
        ccterm.fill(DZERO);
        let mut idx = 0;
        // flow between features, a term even with no connections
        if p.has_fjf {
            let b = &mut bud[idx];
            idx += 1;
            b.reset(self.fjf.as_ref().map_or(0, |fjf| fjf.maxlist));
            if let Some(fjf) = &self.fjf {
                for j in 0..fjf.maxlist {
                    let v = self.fjf_term(fjf, j);
                    b.update(v.n1, v.n2, v.rrate, None);
                    add_cc(ccterm, self.iboundpak, v.n1, v.rrate);
                }
            }
        }
        // feature-cell connections, relative to the feature
        let b = &mut bud[idx];
        b.reset(maxbound);
        for j in 0..self.gwf.nlist {
            let n1 = self.gwf.id1[j] as usize - 1;
            let igwfnode = self.gwf.id2[j] as usize - 1;
            let mut q = DZERO;
            if self.iboundpak[n1] != 0 {
                q = -(hcof[j] * x[igwfnode] - rhs[j]);
            }
            b.update(n1, igwfnode, q, None);
            add_cc(ccterm, self.iboundpak, n1, q);
        }
        // the package terms come last, after the terms below
        idx = p.idxlastpak;
        // storage, with the mass or energy of each feature
        let b = &mut bud[idx];
        idx += 1;
        b.reset(self.ncv);
        for n in 0..self.ncv {
            let (v1, _) = self.get_volumes(n);
            let aux = [v1 * self.xnewpak[n]];
            b.update(n, n, qsto[n], Some(&aux));
            add_cc(ccterm, self.iboundpak, n, qsto[n]);
        }
        // to mover, a term even with no entries
        if p.has_tmvr {
            let b = &mut bud[idx];
            idx += 1;
            b.reset(self.tmvr.as_ref().map_or(0, |tmvr| tmvr.nlist));
            if let Some(tmvr) = &self.tmvr {
                for j in 0..tmvr.nlist {
                    let v = self.tmvr_term(tmvr, j);
                    b.update(v.n1, v.n2, v.rrate, None);
                    add_cc(ccterm, self.iboundpak, v.n1, v.rrate);
                }
            }
        }
        // from mover
        if self.ifmvr {
            let b = &mut bud[idx];
            idx += 1;
            b.reset(self.ncv);
            for n in 0..self.ncv {
                let q = self.qmfrommvr[n];
                b.update(n, n, q, None);
                add_cc(ccterm, self.iboundpak, n, q);
            }
        }
        // constant concentration or temperature, before the package terms
        let b = &mut bud[idx];
        idx += 1;
        b.reset(self.ncv);
        for (n, &q) in ccterm.iter().enumerate() {
            b.update(n, n, q, None);
        }
        // auxiliary variables of the features
        if naux > 0 {
            let b = &mut bud[idx];
            b.reset(self.ncv);
            for n in 0..self.ncv {
                b.update(n, n, DZERO, Some(&featureauxvar[n * naux..(n + 1) * naux]));
            }
        }
        // package terms
        idx = p.idxprepak;
        for t in terms {
            let b = &mut bud[idx];
            idx += 1;
            b.reset(t.bud.nlist);
            for j in 0..t.bud.nlist {
                let v = self.term(t, j);
                b.update(v.n1, v.n2, v.rrate, None);
                add_cc(ccterm, self.iboundpak, v.n1, v.rrate);
            }
        }
        idx
    }

    /// Fill the conduction term `b` of the budget object after the package
    /// terms (lke_fill_budobj, mwe_fill_budobj, sfe_fill_budobj): the heat
    /// conducted from each cell into its feature, taken from the cell's
    /// boundary flow `simvals` and diagonal of `flowja` (`ia` 1-based).
    /// LKE and MWE take the cells from `cbud`, their conduction term of the
    /// flow budget.
    #[allow(clippy::too_many_arguments)]
    pub fn fill_conduction(
        &self,
        kind: i32,
        cbud: &BudTerm,
        x: &[f64],
        maxbound: usize,
        ia: &[i32],
        bud: &mut [BudObjTerm],
        idx: usize,
        ccterm: &mut [f64],
        simvals: &mut [f64],
        flowja: &mut [f64],
    ) {
        if kind == COND_UZE {
            self.fill_thermal_equilibrium(ia, bud, idx, ccterm, simvals, flowja);
            return;
        }
        let b = &mut bud[idx];
        match kind {
            COND_LKE | COND_MWE => {
                b.reset(maxbound);
                let gwf = &self.gwf;
                for j in 0..cbud.nlist {
                    let n1 = cbud.id1[j] as usize - 1;
                    let igwfnode = cbud.id2[j] as usize - 1;
                    let mut q = DZERO;
                    if self.iboundpak[n1] != 0 {
                        // the wetted area is the GWF term's last auxiliary
                        let wa = gwf.auxvar[j * gwf.naux + gwf.naux - 1];
                        let ctherm = self.ktf[n1] * wa / self.rfeatthk[n1];
                        q = ctherm * (x[igwfnode] - self.xnewpak[n1]);
                    }
                    b.update(n1, igwfnode, q, None);
                    add_cc(ccterm, self.iboundpak, n1, q);
                    if self.iboundpak[n1] != 0 {
                        let i = if kind == COND_LKE { n1 } else { j };
                        simvals[i] -= q;
                        flowja[ia[igwfnode] as usize - 1] -= q;
                    }
                }
            }
            COND_SFE => {
                let gwf = &self.gwf;
                b.reset(gwf.nlist);
                let t = Term {
                    kind: TERM_COND,
                    bud: BudTerm {
                        nlist: gwf.nlist,
                        maxlist: gwf.maxlist,
                        naux: gwf.naux,
                        id1: gwf.id1,
                        id2: gwf.id2,
                        flow: gwf.flow,
                        auxvar: gwf.auxvar,
                    },
                    conc: &[],
                    heatlat: DZERO,
                };
                for (j, &id1) in gwf.id1[..gwf.nlist].iter().enumerate() {
                    if self.iboundpak[id1 as usize - 1] != 0 {
                        let v = self.term(&t, j);
                        b.update(v.n1, v.n2, v.rrate, None);
                        add_cc(ccterm, self.iboundpak, v.n1, v.rrate);
                        simvals[v.n1] -= v.rrate;
                        flowja[ia[v.n2] as usize - 1] -= v.rrate;
                    }
                }
            }
            _ => {}
        }
    }

    /// Whether each term of the budget object but the thermal equilibrium
    /// term at `idx` holds an entry for each feature-cell connection, which
    /// fill_thermal_equilibrium reads.
    pub fn thermal_equilibrium_fits(&self, bud: &[BudObjTerm], idx: usize) -> bool {
        bud.iter()
            .enumerate()
            .all(|(i, b)| i == idx || b.flow.len() >= self.gwf.nlist)
    }

    /// Fill UZE's thermal equilibrium term at `idx` (uze_fill_budobj with
    /// uze_theq_term): for each feature-cell connection `j` of an active
    /// feature, minus the sum of entry `j` of every other term, taken from
    /// the cell's boundary flow `simvals` (by feature) and diagonal of
    /// `flowja` (`ia` 1-based).
    pub fn fill_thermal_equilibrium(
        &self,
        ia: &[i32],
        bud: &mut [BudObjTerm],
        idx: usize,
        ccterm: &mut [f64],
        simvals: &mut [f64],
        flowja: &mut [f64],
    ) {
        let gwf = &self.gwf;
        bud[idx].reset(gwf.nlist);
        for j in 0..gwf.nlist {
            let n1 = gwf.id1[j] as usize - 1;
            let igwfnode = gwf.id2[j] as usize - 1;
            let mut q = DZERO;
            if self.iboundpak[n1] != 0 {
                for (i, b) in bud.iter().enumerate() {
                    if i != idx {
                        q -= b.flow[j];
                    }
                }
            }
            bud[idx].update(n1, igwfnode, q, None);
            add_cc(ccterm, self.iboundpak, n1, q);
            if self.iboundpak[n1] != 0 {
                simvals[n1] -= q;
                flowja[ia[igwfnode] as usize - 1] -= q;
            }
        }
    }

    /// Copy the feature concentrations or temperatures to the auxiliary
    /// variable `iauxfpconc` (1-based) of each connection of the flow
    /// package, whose `fpauxvar` is (fpnaux, nlist) (apt_copy2flowp).
    pub fn copy_to_flow_package(&self, iauxfpconc: usize, fpnaux: usize, fpauxvar: &mut [f64]) {
        if iauxfpconc == 0 {
            return;
        }
        for j in 0..self.gwf.nlist {
            let n = self.gwf.id1[j] as usize - 1;
            fpauxvar[j * fpnaux + iauxfpconc - 1] = self.xnewpak[n];
        }
    }
}

/// Add a flow to a constant feature's flows (apt_accumulate_ccterm).
fn add_cc(ccterm: &mut [f64], iboundpak: &[i32], n: usize, rrate: f64) {
    if iboundpak[n] < 0 {
        ccterm[n] -= rrate;
    }
}

/// The layout of the budget object: whether it starts with a FLOW-JA-FACE
/// term and has a TO-MVR term, and where the package terms sit, after the term at `idxprepak`
/// and through `idxlastpak` (0-based counts of the terms before them).
pub struct BudObjPositions {
    pub has_fjf: bool,
    pub has_tmvr: bool,
    pub idxprepak: usize,
    pub idxlastpak: usize,
}

/// A term of the package budget object (BudgetTermType): its entries are
/// written in order after a reset; `id1` and `id2` are 1-based and
/// `auxvar` is (naux, maxlist).
pub struct BudObjTerm<'a> {
    pub nlist: usize,
    pub naux: usize,
    pub id1: &'a mut [i32],
    pub id2: &'a mut [i32],
    pub flow: &'a mut [f64],
    pub auxvar: &'a mut [f64],
    pub count: usize,
}

impl BudObjTerm<'_> {
    /// Start writing `nlist` entries (reset).
    pub fn reset(&mut self, nlist: usize) {
        self.nlist = nlist;
        self.count = 0;
    }

    /// Write the next entry; `n1` and `n2` are 0-based (update_term).
    pub fn update(&mut self, n1: usize, n2: usize, q: f64, aux: Option<&[f64]>) {
        let k = self.count;
        self.id1[k] = n1 as i32 + 1;
        self.id2[k] = n2 as i32 + 1;
        self.flow[k] = q;
        if let Some(aux) = aux {
            for i in 0..self.naux {
                self.auxvar[k * self.naux + i] = aux[i];
            }
        }
        self.count += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bud_term<'a>(
        id1: &'a [i32],
        id2: &'a [i32],
        flow: &'a [f64],
        auxvar: &'a [f64],
    ) -> BudTerm<'a> {
        BudTerm {
            nlist: id1.len(),
            maxlist: id1.len(),
            naux: if id1.is_empty() {
                0
            } else {
                auxvar.len() / id1.len()
            },
            id1,
            id2,
            flow,
            auxvar,
        }
    }

    /// Two features, the second at a constant concentration, each with one
    /// cell connection; one rain term.
    #[test]
    fn fill_budobj_orders_terms_and_sums_constant_flows() {
        let xnew = [1.0, 2.0];
        let xnewpak = [3.0, 4.0];
        let xoldpak = [3.0, 4.0];
        let iboundpak = [1, -1];
        let gid = [1, 2];
        let gcell = [1, 2];
        let gflow = [-1.0, 2.0];
        let sflow = [0.0, 0.0];
        let saux = [10.0, 20.0];
        let mut vnew: [f64; 0] = [];
        let mut m = Apt {
            ncv: 2,
            layout: LAYOUT_FEATURE,
            eqnsclfac: 1.0,
            delt: 1.0,
            xnew: &xnew,
            xnewpak: &xnewpak,
            xoldpak: &xoldpak,
            iboundpak: &iboundpak,
            qmfrommvr: &[0.0, 0.0],
            idxlocnode: &[],
            idxpakdiag: &[],
            idxdglo: &[],
            idxoffdglo: &[],
            idxsymdglo: &[],
            idxsymoffdglo: &[],
            idxfjfdglo: &[],
            idxfjfoffdglo: &[],
            gwf: bud_term(&gid, &gcell, &gflow, &[]),
            sto: Some(bud_term(&gid, &gid, &sflow, &saux)),
            tmvr: None,
            fjf: None,
            ifmvr: false,
            vnew: &mut vnew,
            vold: &[],
            ktf: &[],
            rfeatthk: &[],
        };
        let rflow = [0.5, 0.25];
        let rconc = [2.0, 8.0];
        let terms = [Term {
            kind: TERM_SPEC,
            bud: bud_term(&gid, &gid, &rflow, &[]),
            conc: &rconc,
            heatlat: 0.0,
        }];
        let mut hcof = [0.0; 2];
        let mut rhs = [0.0; 2];
        m.cfupdate(&mut hcof, &mut rhs);
        let qsto = [0.0, 0.0];
        let mut ccterm = [9.0; 2];
        // GWF, RAIN, STORAGE, CONSTANT
        let mut id1 = [[0; 2]; 4];
        let mut id2 = [[0; 2]; 4];
        let mut flow = [[0.0; 2]; 4];
        let mut aux = [[0.0; 2]; 4];
        let mut bud: Vec<BudObjTerm> = Vec::new();
        for (k, (((i1, i2), f), a)) in id1
            .iter_mut()
            .zip(id2.iter_mut())
            .zip(flow.iter_mut())
            .zip(aux.iter_mut())
            .enumerate()
        {
            let naux = if k == 2 { 1 } else { 0 };
            bud.push(BudObjTerm {
                nlist: 0,
                naux,
                id1: i1,
                id2: i2,
                flow: f,
                auxvar: &mut a[..naux * 2],
                count: 0,
            });
        }
        m.fill_budobj(
            &terms,
            &hcof,
            &rhs,
            &xnew,
            &qsto,
            2,
            0,
            &[],
            &mut ccterm,
            &BudObjPositions {
                has_fjf: false,
                has_tmvr: false,
                idxprepak: 1,
                idxlastpak: 2,
            },
            &mut bud,
        );
        // feature 1 loses 1 at its own value 3; feature 2 gains 2 at cell value 2
        assert_eq!(bud[0].flow[..2], [-3.0, 4.0]);
        assert_eq!(bud[1].flow[..2], [1.0, 2.0]);
        assert_eq!(bud[2].auxvar[..2], [30.0, 80.0]);
        // the constant feature balances its cell inflow only: the package
        // terms are added after the CONSTANT term is written
        assert_eq!(bud[3].flow[..2], [0.0, -4.0]);
        assert_eq!(ccterm, [0.0, -6.0]);
        assert_eq!(bud[3].id1[..2], [1, 2]);
    }

    /// The thermal equilibrium term balances the other terms of each
    /// active feature and moves that heat out of the cell's flows.
    #[test]
    fn thermal_equilibrium_balances_the_other_terms() {
        let gid = [1, 2];
        let gcell = [1, 2];
        let gflow = [0.0, 0.0];
        let mut vnew: [f64; 0] = [];
        let m = Apt {
            ncv: 2,
            layout: LAYOUT_UZE,
            eqnsclfac: 1.0,
            delt: 1.0,
            xnew: &[0.0, 0.0],
            xnewpak: &[0.0, 0.0],
            xoldpak: &[0.0, 0.0],
            iboundpak: &[1, 0],
            qmfrommvr: &[0.0, 0.0],
            idxlocnode: &[],
            idxpakdiag: &[],
            idxdglo: &[],
            idxoffdglo: &[],
            idxsymdglo: &[],
            idxsymoffdglo: &[],
            idxfjfdglo: &[],
            idxfjfoffdglo: &[],
            gwf: bud_term(&gid, &gcell, &gflow, &[]),
            sto: None,
            tmvr: None,
            fjf: None,
            ifmvr: false,
            vnew: &mut vnew,
            vold: &[],
            ktf: &[],
            rfeatthk: &[],
        };
        let mut id1 = [[0; 2]; 3];
        let mut id2 = [[0; 2]; 3];
        let mut flows = [[1.0, 5.0], [2.0, 6.0], [0.0; 2]];
        let mut bud: Vec<BudObjTerm> = Vec::new();
        for ((i1, i2), f) in id1.iter_mut().zip(id2.iter_mut()).zip(flows.iter_mut()) {
            bud.push(BudObjTerm {
                nlist: 2,
                naux: 0,
                id1: i1,
                id2: i2,
                flow: f,
                auxvar: &mut [],
                count: 0,
            });
        }
        assert!(m.thermal_equilibrium_fits(&bud, 2));
        let mut ccterm = [0.0; 2];
        let mut simvals = [10.0, 20.0];
        let mut flowja = [0.0, 0.0];
        m.fill_thermal_equilibrium(&[1, 2], &mut bud, 2, &mut ccterm, &mut simvals, &mut flowja);
        assert_eq!(bud[2].flow[..2], [-3.0, 0.0]);
        assert_eq!(simvals, [13.0, 20.0]);
        assert_eq!(flowja, [3.0, 0.0]);
    }
}
