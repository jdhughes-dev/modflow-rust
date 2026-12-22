//! Flow between two groundwater flow models (exg-gwfgwf.f90).

pub mod ffi;

use crate::model::model_utilities::gwf_conductance_utils::{hcond, thksatnm, vcond};
use crate::utilities::constants::{C3D_VERTICAL, DONE, DPIO180, DZERO};
use crate::utilities::h_geo_util::hyeff;
use crate::utilities::sin_cos::sin_cos;
use crate::utilities::smoothing_functions::s_quadratic_saturation_derivative;

/// Errors in the specific discharge edges: no ANGLDEGX or CDIST auxiliary
/// variable.
pub const ERR_NO_ANGLEX: i32 = 1;
pub const ERR_NO_CDIST: i32 = 2;

/// The edges a model's NPF package collects for its specific discharge;
/// `propsedge` is (5, nedges): flow, area, nx, ny, and distance.
pub struct Edges<'a> {
    pub nedges: i32,
    pub lastedge: &'a mut i32,
    pub nodedge: &'a mut [i32],
    pub ihcedge: &'a mut [i32],
    pub propsedge: &'a mut [f64],
}

impl Edges<'_> {
    /// Add an edge (set_edge_properties).
    #[allow(clippy::too_many_arguments)]
    fn add(&mut self, node: i32, ihc: i32, q: f64, area: f64, nx: f64, ny: f64, distance: f64) {
        *self.lastedge += 1;
        let i = *self.lastedge as usize - 1;
        self.nodedge[i] = node;
        self.ihcedge[i] = ihc;
        self.propsedge[5 * i] = q;
        self.propsedge[5 * i + 1] = area;
        self.propsedge[5 * i + 2] = nx;
        self.propsedge[5 * i + 3] = ny;
        self.propsedge[5 * i + 4] = distance;
        if *self.lastedge == self.nedges {
            *self.lastedge = 0;
        }
    }
}

/// A model on one side of the exchange, indexed by reduced node. The
/// anisotropy arrays are empty when NPF does not use them, and `edges` is
/// None when the model does not calculate specific discharge.
pub struct ExgModel<'a> {
    pub moffset: i32,
    pub ibound: &'a [i32],
    pub x: &'a [f64],
    pub rhs: &'a mut [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub ia: &'a [i32],
    pub flowja: &'a mut [f64],
    pub icelltype: &'a [i32],
    pub sat: &'a [f64],
    pub k11: &'a [f64],
    pub k22: &'a [f64],
    pub k33: &'a [f64],
    pub angle1: &'a [f64],
    pub angle2: &'a [f64],
    pub angle3: &'a [f64],
    pub ik22: i32,
    pub iangle1: i32,
    pub iangle2: i32,
    pub iangle3: i32,
    pub iavgkeff: i32,
    pub edges: Option<Edges<'a>>,
}

impl ExgModel<'_> {
    /// Effective conductivity of cell n in the direction vg (hy_eff).
    fn hy_eff(&self, n: usize, ihc: i32, vg: &[f64; 3]) -> f64 {
        let (hy11, hy22, hy33) = (self.k11[n], self.k22[n], self.k33[n]);
        if ihc == C3D_VERTICAL {
            let mut hy = hy33;
            if self.iangle2 > 0 {
                let mut ang3 = DZERO;
                if self.iangle3 > 0 {
                    ang3 = self.angle3[n];
                }
                hy = hyeff(
                    hy11,
                    hy22,
                    hy33,
                    self.angle1[n],
                    self.angle2[n],
                    ang3,
                    vg[0],
                    vg[1],
                    vg[2],
                    self.iavgkeff,
                );
            }
            hy
        } else {
            let mut hy = hy11;
            if self.ik22 > 0 {
                let (mut ang1, mut ang2, mut ang3) = (DZERO, DZERO, DZERO);
                if self.iangle1 > 0 {
                    ang1 = self.angle1[n];
                    if self.iangle2 > 0 {
                        ang2 = self.angle2[n];
                        if self.iangle3 > 0 {
                            ang3 = self.angle3[n];
                        }
                    }
                }
                hy = hyeff(
                    hy11,
                    hy22,
                    hy33,
                    ang1,
                    ang2,
                    ang3,
                    vg[0],
                    vg[1],
                    vg[2],
                    self.iavgkeff,
                );
            }
            hy
        }
    }
}

/// The exchange; node numbers and matrix positions are 1-based, and
/// `auxvar` is (naux, nexg).
pub struct GwfExchange<'a> {
    pub nexg: usize,
    pub inewton: i32,
    pub icellavg: i32,
    pub ivarcv: i32,
    pub idewatcv: i32,
    pub ianglex: usize,
    pub icdist: usize,
    pub naux: usize,
    pub nodem1: &'a [i32],
    pub nodem2: &'a [i32],
    pub ihc: &'a [i32],
    pub cl1: &'a [f64],
    pub cl2: &'a [f64],
    pub hwva: &'a [f64],
    pub auxvar: &'a [f64],
    pub idxglo: &'a [i32],
    pub idxsymglo: &'a [i32],
    pub condsat: &'a mut [f64],
    pub cond: &'a mut [f64],
    pub simvals: &'a mut [f64],
    pub m1: ExgModel<'a>,
    pub m2: ExgModel<'a>,
}

/// Matrix additions in order: to the diagonal of solution row `pos` when
/// `diag` is 1, otherwise to matrix position `pos`.
pub struct MatrixOps<'a> {
    pub pos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub diag: &'a mut [i32],
    pub n: usize,
}

impl MatrixOps<'_> {
    pub(crate) fn add(&mut self, pos: i32, value: f64, diag: bool) {
        self.pos[self.n] = pos;
        self.value[self.n] = value;
        self.diag[self.n] = diag as i32;
        self.n += 1;
    }
}

impl GwfExchange<'_> {
    fn cells(&self, iexg: usize) -> (usize, usize) {
        (
            self.nodem1[iexg] as usize - 1,
            self.nodem2[iexg] as usize - 1,
        )
    }

    fn aux(&self, iaux: usize, iexg: usize) -> f64 {
        self.auxvar[(iaux - 1) + self.naux * iexg]
    }

    /// Horizontal conductivities of the two cells: K11, or the effective K
    /// in the direction of ANGLDEGX for a model with K22
    /// (calc_hy_horizontal).
    fn hy_horizontal(&self, iexg: usize) -> (f64, f64) {
        let (n, m) = self.cells(iexg);
        let mut hyn = self.m1.k11[n];
        let mut hym = self.m2.k11[m];
        if self.ianglex == 0 {
            return (hyn, hym);
        }
        let angle = self.aux(self.ianglex, iexg) * DPIO180;
        let (s, c) = sin_cos(angle);
        let vg = [c.abs(), s.abs(), DZERO];
        if self.m1.ik22 != 0 {
            hyn = self.m1.hy_eff(n, 1, &vg);
        }
        if self.m2.ik22 != 0 {
            hym = self.m2.hy_eff(m, 1, &vg);
        }
        (hyn, hym)
    }

    /// Vertical conductivities of the two cells.
    fn hy_vertical(&self, iexg: usize) -> (f64, f64) {
        let (n, m) = self.cells(iexg);
        let vg = [DZERO, DZERO, DONE];
        (self.m1.hy_eff(n, 0, &vg), self.m2.hy_eff(m, 0, &vg))
    }

    /// Saturated conductance of each connection (calc_cond_sat).
    pub fn calc_cond_sat(&mut self) {
        for iexg in 0..self.nexg {
            let ihc = self.ihc[iexg];
            let (n, m) = self.cells(iexg);
            let topn = self.m1.top[n];
            let topm = self.m2.top[m];
            let botn = self.m1.bot[n];
            let botm = self.m2.bot[m];
            let satn = self.m1.sat[n];
            let satm = self.m2.sat[m];
            let csat = if ihc == 0 {
                let (hyn, hym) = self.hy_vertical(iexg);
                vcond(
                    1,
                    1,
                    1,
                    1,
                    1,
                    1,
                    DONE,
                    botn,
                    botm,
                    hyn,
                    hym,
                    satn,
                    satm,
                    topn,
                    topm,
                    botn,
                    botm,
                    self.hwva[iexg],
                )
            } else {
                let (hyn, hym) = self.hy_horizontal(iexg);
                hcond(
                    1,
                    1,
                    1,
                    1,
                    0,
                    ihc,
                    self.icellavg,
                    DONE,
                    topn,
                    topm,
                    satn,
                    satm,
                    hyn,
                    hym,
                    topn,
                    topm,
                    botn,
                    botm,
                    self.cl1[iexg],
                    self.cl2[iexg],
                    self.hwva[iexg],
                )
            };
            self.condsat[iexg] = csat;
        }
    }

    /// Conductance of each connection for the current heads (condcalc).
    pub fn condcalc(&mut self) {
        for iexg in 0..self.nexg {
            let ihc = self.ihc[iexg];
            let (n, m) = self.cells(iexg);
            let ibdn = self.m1.ibound[n];
            let ibdm = self.m2.ibound[m];
            let ictn = self.m1.icelltype[n];
            let ictm = self.m2.icelltype[m];
            let topn = self.m1.top[n];
            let topm = self.m2.top[m];
            let botn = self.m1.bot[n];
            let botm = self.m2.bot[m];
            let satn = self.m1.sat[n];
            let satm = self.m2.sat[m];
            let hn = self.m1.x[n];
            let hm = self.m2.x[m];
            let cond = if ihc == 0 {
                let (hyn, hym) = self.hy_vertical(iexg);
                vcond(
                    ibdn,
                    ibdm,
                    ictn,
                    ictm,
                    self.ivarcv,
                    self.idewatcv,
                    self.condsat[iexg],
                    hn,
                    hm,
                    hyn,
                    hym,
                    satn,
                    satm,
                    topn,
                    topm,
                    botn,
                    botm,
                    self.hwva[iexg],
                )
            } else {
                let (hyn, hym) = self.hy_horizontal(iexg);
                hcond(
                    ibdn,
                    ibdm,
                    ictn,
                    ictm,
                    self.inewton,
                    ihc,
                    self.icellavg,
                    self.condsat[iexg],
                    hn,
                    hm,
                    satn,
                    satm,
                    hyn,
                    hym,
                    topn,
                    topm,
                    botn,
                    botm,
                    self.cl1[iexg],
                    self.cl2[iexg],
                    self.hwva[iexg],
                )
            };
            self.cond[iexg] = cond;
        }
    }

    /// Fill the solution matrix values `amat` (with row pointers `ia`,
    /// diagonal first) with the conductance of each connection, calculated
    /// before (the first part of gwf_gwf_fc).
    pub fn fill_cond(&mut self, ia: &[i32], amat: &mut [f64]) {
        for i in 0..self.nexg {
            let cond = self.cond[i];
            amat[self.idxglo[i] as usize - 1] = cond;
            amat[self.idxsymglo[i] as usize - 1] = cond;
            let row1 = (self.nodem1[i] + self.m1.moffset) as usize;
            let row2 = (self.nodem2[i] + self.m2.moffset) as usize;
            amat[ia[row1 - 1] as usize - 1] -= cond;
            amat[ia[row2 - 1] as usize - 1] -= cond;
        }
    }

    /// Add the Newton-Raphson terms to the solution matrix values `amat`
    /// (gwf_gwf_fn); `ops` is the buffer of the terms.
    pub fn fill_newton(&mut self, ia: &[i32], amat: &mut [f64], ops: &mut MatrixOps) {
        ops.n = 0;
        self.newton(ops);
        for k in 0..ops.n {
            let pos = ops.pos[k] as usize;
            let at = if ops.diag[k] == 1 {
                ia[pos - 1] as usize - 1
            } else {
                pos - 1
            };
            amat[at] += ops.value[k];
        }
    }

    /// Newton-Raphson terms of the horizontal connections (gwf_gwf_fn).
    pub fn newton(&mut self, ops: &mut MatrixOps) {
        for iexg in 0..self.nexg {
            let (n, m) = self.cells(iexg);
            // vertical connection, Newton-Raphson not supported
            if self.ihc[iexg] == 0 {
                continue;
            }
            let nodensln = self.nodem1[iexg] + self.m1.moffset;
            let nodemsln = self.nodem2[iexg] + self.m2.moffset;
            let ibdn = self.m1.ibound[n];
            let ibdm = self.m2.ibound[m];
            let topn = self.m1.top[n];
            let topm = self.m2.top[m];
            let botn = self.m1.bot[n];
            let botm = self.m2.bot[m];
            let hn = self.m1.x[n];
            let hm = self.m2.x[m];
            let nisup = hm < hn;
            let (mut topup, mut botup, hup, hdn) = if nisup {
                (topn, botn, hn, hm)
            } else {
                (topm, botm, hm, hn)
            };
            // no Newton terms if the upstream cell is confined
            if nisup {
                if self.m1.icelltype[n] == 0 {
                    continue;
                }
            } else if self.m2.icelltype[m] == 0 {
                continue;
            }
            if self.ihc[iexg] == 2 {
                topup = topn.min(topm);
                botup = botn.max(botm);
            }
            let consterm = -self.condsat[iexg] * (hup - hdn);
            let derv = s_quadratic_saturation_derivative(topup, botup, hup, None);
            if nisup {
                let term = consterm * derv;
                self.m1.rhs[n] += term * hn;
                self.m2.rhs[m] -= term * hn;
                ops.add(nodensln, term, true);
                if ibdm > 0 {
                    ops.add(self.idxsymglo[iexg], -term, false);
                }
            } else {
                let term = -consterm * derv;
                self.m1.rhs[n] += term * hm;
                self.m2.rhs[m] -= term * hm;
                ops.add(nodemsln, -term, true);
                if ibdn > 0 {
                    ops.add(self.idxglo[iexg], term, false);
                }
            }
        }
    }

    /// Flow from model 1 to model 2 of each connection, without the
    /// ghost-node correction (gwf_gwf_calc_simvals).
    pub fn calc_simvals(&mut self) {
        for iexg in 0..self.nexg {
            let (n1, n2) = self.cells(iexg);
            let mut rrate = DZERO;
            if self.m1.ibound[n1] != 0 && self.m2.ibound[n2] != 0 {
                rrate = self.cond[iexg] * (self.m2.x[n2] - self.m1.x[n1]);
            }
            self.simvals[iexg] = rrate;
        }
    }

    /// Specific discharge edges of each connection (gwf_gwf_set_flow_to_npf).
    /// Returns an ERR_* code, before any edge is added, when an auxiliary
    /// variable it needs is missing.
    pub fn set_flow_to_npf(&mut self) -> i32 {
        if self.m1.edges.is_none() && self.m2.edges.is_none() {
            return 0;
        }
        for iexg in 0..self.nexg {
            if self.ihc[iexg] != 0 && self.ianglex == 0 {
                return ERR_NO_ANGLEX;
            }
            if self.icdist == 0 {
                return ERR_NO_CDIST;
            }
        }
        for iexg in 0..self.nexg {
            let mut rrate = self.simvals[iexg];
            let (n1, n2) = self.cells(iexg);
            let ihc = self.ihc[iexg];
            let hwva = self.hwva[iexg];
            let botn1 = self.m1.bot[n1];
            let botn2 = self.m2.bot[n2];
            let (nx, ny, area);
            if ihc == 0 {
                nx = DZERO;
                ny = DZERO;
                area = hwva;
                // n1 is beneath n2, so flip the rate to point in the
                // positive z direction
                if botn1 < botn2 {
                    rrate = -rrate;
                }
            } else {
                let angle = self.aux(self.ianglex, iexg) * DPIO180;
                let (s, c) = sin_cos(angle);
                nx = c;
                ny = s;
                let thksat = thksatnm(
                    self.m1.ibound[n1],
                    self.m2.ibound[n2],
                    self.m1.icelltype[n1],
                    self.m2.icelltype[n2],
                    self.inewton,
                    ihc,
                    self.m1.x[n1],
                    self.m2.x[n2],
                    self.m1.sat[n1],
                    self.m2.sat[n2],
                    self.m1.top[n1],
                    self.m2.top[n2],
                    botn1,
                    botn2,
                );
                area = hwva * thksat;
            }
            let dltot = self.aux(self.icdist, iexg);
            let cl1 = self.cl1[iexg];
            let cl2 = self.cl2[iexg];
            if let Some(e) = self.m1.edges.as_mut() {
                let distance = dltot * cl1 / (cl1 + cl2);
                e.add(self.nodem1[iexg], ihc, rrate, area, nx, ny, distance);
            }
            if let Some(e) = self.m2.edges.as_mut() {
                let distance = dltot * cl2 / (cl1 + cl2);
                if ihc != 0 {
                    rrate = -rrate;
                }
                e.add(self.nodem2[iexg], ihc, rrate, area, -nx, -ny, distance);
            }
        }
        0
    }

    /// Add the exchange flows to the diagonal of each model's flowja
    /// (gwf_gwf_add_to_flowja); a model with no ibound is not local.
    pub fn add_to_flowja(&mut self) {
        for iexg in 0..self.nexg {
            let (n1, n2) = self.cells(iexg);
            if !self.m1.ibound.is_empty() && self.m1.ibound[n1] > 0 {
                let idiag = self.m1.ia[n1] as usize - 1;
                self.m1.flowja[idiag] += self.simvals[iexg];
            }
            if !self.m2.ibound.is_empty() && self.m2.ibound[n2] > 0 {
                let idiag = self.m2.ia[n2] as usize - 1;
                self.m2.flowja[idiag] += -self.simvals[iexg];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model<'a>(ibound: &'a [i32], ia: &'a [i32], flowja: &'a mut [f64]) -> ExgModel<'a> {
        ExgModel {
            moffset: 0,
            ibound,
            x: &[],
            rhs: &mut [],
            top: &[],
            bot: &[],
            ia,
            flowja,
            icelltype: &[],
            sat: &[],
            k11: &[],
            k22: &[],
            k33: &[],
            angle1: &[],
            angle2: &[],
            angle3: &[],
            ik22: 0,
            iangle1: 0,
            iangle2: 0,
            iangle3: 0,
            iavgkeff: 0,
            edges: None,
        }
    }

    #[test]
    fn flows_reach_only_local_active_cells() {
        let mut flowja1 = [0.0, 0.0, 0.0];
        let mut flowja2: [f64; 0] = [];
        let mut simvals = [2.5, -1.0];
        let mut exg = GwfExchange {
            nexg: 2,
            inewton: 0,
            icellavg: 0,
            ivarcv: 0,
            idewatcv: 0,
            ianglex: 0,
            icdist: 0,
            naux: 0,
            nodem1: &[1, 2],
            nodem2: &[1, 1],
            ihc: &[1, 1],
            cl1: &[],
            cl2: &[],
            hwva: &[],
            auxvar: &[],
            idxglo: &[],
            idxsymglo: &[],
            condsat: &mut [],
            cond: &mut [],
            simvals: &mut simvals,
            // model 1 cell 2 is constant head; model 2 is not local
            m1: model(&[1, -1], &[1, 3, 4], &mut flowja1),
            m2: model(&[], &[], &mut flowja2),
        };
        exg.add_to_flowja();
        assert_eq!(flowja1, [2.5, 0.0, 0.0]);
    }
}
