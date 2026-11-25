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

/// A flow budget term; `id1` and `id2` are 1-based and `auxvar` is
/// (naux, maxlist).
pub struct BudTerm<'a> {
    pub nlist: usize,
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
                let ctmp = if qbnd <= DZERO {
                    self.xnewpak[n1]
                } else {
                    self.xnewpak[n2]
                };
                let rrate = ctmp * qbnd * f;
                (rrate, -rrate * f, DZERO)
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
}
