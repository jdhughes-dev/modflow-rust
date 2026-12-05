//! Default flow formulation of the GWF NPF package (gwf-npf.f90).
//!
//! The formulate kernel loops over the upper half of the connections, in the
//! order of the Fortran, and returns the conductance of each connection for
//! the Fortran to add to the solution matrix. A perched connection updates
//! the right-hand side here, as the Fortran did.

pub mod ffi;
pub mod saturation;
pub mod spdis;
pub mod wetdry;

use crate::model::model_utilities::gwf_conductance_utils::{hcond, vcond};
use crate::utilities::constants::{C3D_STAGGERED, C3D_VERTICAL, DEM2, DONE, DZERO};
use crate::utilities::h_geo_util::hyeff;
use crate::utilities::smoothing_functions::{
    s_quadratic_saturation, s_quadratic_saturation_derivative,
};
use saturation::Cells;

/// Upstream cell of a Newton-Raphson term: none (not formulated), n, or m.
pub const UPSTREAM_NONE: i32 = 0;
pub const UPSTREAM_N: i32 = 1;
pub const UPSTREAM_M: i32 = 2;

/// Formulation code of the default flow (GwfNpfExt.f90).
pub const DEFAULT_FLOW: i32 = 0;

/// Options, cell and connection arrays of the NPF package. Index arrays are
/// 1-based, as the Fortran stores them. Angle arrays are read only when
/// their flags are set and may be empty otherwise.
pub struct Npf<'a> {
    pub inewton: i32,
    pub ivarcv: i32,
    pub idewatcv: i32,
    pub iperched: i32,
    pub ihighcellsat: i32,
    pub icellavg: i32,
    pub iavgkeff: i32,
    pub ik22: i32,
    pub iangle1: i32,
    pub iangle2: i32,
    pub iangle3: i32,
    pub satomega: f64,
    // cells
    pub ibound: &'a [i32],
    pub icelltype: &'a [i32],
    pub k11: &'a [f64],
    pub k22: &'a [f64],
    pub k33: &'a [f64],
    pub angle1: &'a [f64],
    pub angle2: &'a [f64],
    pub angle3: &'a [f64],
    pub sat: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    // connections: ia, ja, jas, isym, mask, and iformulation per position;
    // ihc, condsat, cl1, cl2, and hwva per symmetric connection
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub isym: &'a [i32],
    pub mask: &'a [i32],
    pub iformulation: &'a [i32],
    pub ihc: &'a [i32],
    pub condsat: &'a [f64],
    pub cl1: &'a [f64],
    pub cl2: &'a [f64],
    pub hwva: &'a [f64],
    /// unit normal from n to m and from m to n of each position, where the
    /// effective conductivity needs it; empty otherwise
    pub normal_nm: &'a [[f64; 3]],
    pub normal_mn: &'a [[f64; 3]],
}

impl Npf<'_> {
    /// Effective conductivity of cell n toward m (hy_eff), with the unit
    /// normal of the connection when the anisotropy needs it.
    fn hy_eff(&self, n: usize, ihc: i32, normal: Option<&[f64; 3]>) -> f64 {
        let (hy11, hy22, hy33) = (self.k11[n], self.k22[n], self.k33[n]);
        if ihc == C3D_VERTICAL {
            if self.iangle2 > 0 {
                let vg = normal.expect("connection normal");
                let ang3 = if self.iangle3 > 0 {
                    self.angle3[n]
                } else {
                    DZERO
                };
                return hyeff(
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
            hy33
        } else {
            if self.ik22 > 0 {
                let vg = normal.expect("connection normal");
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
                return hyeff(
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
            hy11
        }
    }

    /// Saturations of n and m in the cell with the higher bottom, when the
    /// bottoms differ by at least 0.01 (highest_cell_saturation).
    pub fn highest_cell_saturation(&self, n: usize, m: usize, hn: f64, hm: f64) -> (f64, f64) {
        let (botn, botm) = (self.bot[n], self.bot[m]);
        let ihdbot = if botm > botn { m } else { n };
        if (botm - botn).abs() >= DEM2 {
            let (top, bot) = (self.top[ihdbot], self.bot[ihdbot]);
            let omega = Some(self.satomega);
            (
                s_quadratic_saturation(top, bot, hn, omega),
                s_quadratic_saturation(top, bot, hm, omega),
            )
        } else {
            (self.sat[n], self.sat[m])
        }
    }

    /// Conductance between n and m at position ipos for heads hn and hm.
    pub fn conductance(&self, n: usize, m: usize, ipos: usize, hn: f64, hm: f64) -> f64 {
        let ijas = (self.jas[ipos] - 1) as usize;
        let ihc = self.ihc[ijas];
        let hyn = self.hy_eff(n, ihc, self.normal_nm.get(ipos));
        let hym = self.hy_eff(m, ihc, self.normal_mn.get(ipos));
        if ihc == C3D_VERTICAL {
            vcond(
                self.ibound[n],
                self.ibound[m],
                self.icelltype[n],
                self.icelltype[m],
                self.ivarcv,
                self.idewatcv,
                self.condsat[ijas],
                hn,
                hm,
                hyn,
                hym,
                self.sat[n],
                self.sat[m],
                self.top[n],
                self.top[m],
                self.bot[n],
                self.bot[m],
                self.hwva[ijas],
            )
        } else {
            let (satn, satm) = if self.ihighcellsat != 0 {
                self.highest_cell_saturation(n, m, hn, hm)
            } else {
                (self.sat[n], self.sat[m])
            };
            hcond(
                self.ibound[n],
                self.ibound[m],
                self.icelltype[n],
                self.icelltype[m],
                self.inewton,
                ihc,
                self.icellavg,
                self.condsat[ijas],
                hn,
                hm,
                satn,
                satm,
                hyn,
                hym,
                self.top[n],
                self.top[m],
                self.bot[n],
                self.bot[m],
                self.cl1[ijas],
                self.cl2[ijas],
                self.hwva[ijas],
            )
        }
    }

    /// Whether flow from n down to a perched cell m does not depend on the
    /// head in m, which is below its top.
    fn is_perched(&self, m: usize, ipos: usize, hm: f64) -> bool {
        let ihc = self.ihc[(self.jas[ipos] - 1) as usize];
        self.iperched != 0 && ihc == C3D_VERTICAL && self.icelltype[m] != 0 && hm < self.top[m]
    }

    /// Conductance of each connection of the default formulation, at its
    /// position in `cond`, with `perched` set where the perched correction
    /// applies (default_flow_fc). Positions not formulated are left alone.
    pub fn fc(&self, hnew: &[f64], rhs: &mut [f64], cond: &mut [f64], perched: &mut [i32]) {
        let nodes = self.ibound.len();
        for n in 0..nodes {
            // positions after the diagonal
            let first = self.ia[n] as usize;
            let last = (self.ia[n + 1] - 1) as usize;
            for ipos in first..last {
                if self.mask[ipos] == 0 {
                    continue;
                }
                let m = (self.ja[ipos] - 1) as usize;
                if m < n || self.iformulation[ipos] != DEFAULT_FLOW {
                    continue;
                }
                let c = self.conductance(n, m, ipos, hnew[n], hnew[m]);
                cond[ipos] = c;
                perched[ipos] = 0;
                if self.is_perched(m, ipos, hnew[m]) {
                    rhs[n] -= c * self.bot[n];
                    rhs[m] += c * self.bot[n];
                    perched[ipos] = 1;
                }
            }
        }
    }

    /// Flow from m to n at each position of the default formulation, and its
    /// negative at the symmetric position (default_flow_cq). Unlike the
    /// formulate loop, masked positions are included, as in the Fortran.
    pub fn cq(&self, hnew: &[f64], flowja: &mut [f64]) {
        let nodes = self.ibound.len();
        for n in 0..nodes {
            let first = self.ia[n] as usize;
            let last = (self.ia[n + 1] - 1) as usize;
            for ipos in first..last {
                let m = (self.ja[ipos] - 1) as usize;
                if m < n || self.iformulation[ipos] != DEFAULT_FLOW {
                    continue;
                }
                let c = self.conductance(n, m, ipos, hnew[n], hnew[m]);
                let hm = if self.is_perched(m, ipos, hnew[m]) {
                    self.bot[n]
                } else {
                    hnew[m]
                };
                let qnm = c * (hm - hnew[n]);
                flowja[ipos] = qnm;
                flowja[(self.isym[ipos] - 1) as usize] = -qnm;
            }
        }
    }

    /// Newton-Raphson term of each connection of the default formulation
    /// (default_flow_fn), at its position in `term`, with its upstream cell
    /// in `upstream`. Updates `rhs`; the Fortran adds the matrix terms.
    pub fn fn_(&self, hnew: &[f64], rhs: &mut [f64], term: &mut [f64], upstream: &mut [i32]) {
        let nodes = self.ibound.len();
        for n in 0..nodes {
            let first = self.ia[n] as usize;
            let last = (self.ia[n + 1] - 1) as usize;
            for ipos in first..last {
                if self.mask[ipos] == 0 {
                    continue;
                }
                let m = (self.ja[ipos] - 1) as usize;
                if m < n || self.iformulation[ipos] != DEFAULT_FLOW {
                    continue;
                }
                upstream[ipos] = UPSTREAM_NONE;
                let ijas = (self.jas[ipos] - 1) as usize;
                let ihc = self.ihc[ijas];
                if ihc == C3D_VERTICAL && self.ivarcv == 0 {
                    continue;
                }
                let (iups, idn) = if hnew[m] < hnew[n] { (n, m) } else { (m, n) };
                if self.icelltype[iups] == 0 {
                    continue;
                }
                let (topup, botup) = if ihc == C3D_STAGGERED {
                    (self.top[n].min(self.top[m]), self.bot[n].max(self.bot[m]))
                } else {
                    (self.top[iups], self.bot[iups])
                };
                let consterm = -self.condsat[ijas] * (hnew[iups] - hnew[idn]);
                let derv = s_quadratic_saturation_derivative(
                    topup,
                    botup,
                    hnew[iups],
                    Some(self.satomega),
                );
                if iups == n {
                    let t = consterm * derv;
                    rhs[n] += t * hnew[n];
                    rhs[m] -= t * hnew[n];
                    term[ipos] = t;
                    upstream[ipos] = UPSTREAM_N;
                } else {
                    let t = -consterm * derv;
                    rhs[n] += t * hnew[m];
                    rhs[m] -= t * hnew[m];
                    term[ipos] = t;
                    upstream[ipos] = UPSTREAM_M;
                }
            }
        }
    }

    /// Add the conductance of each connection of the default formulation
    /// to the matrix values `amat`, at the solution positions `idxglo`
    /// (1-based), in the order the Fortran added them: the cell and its
    /// neighbor, or only the cell for a perched connection
    /// (default_flow_fc).
    pub fn assemble_fc(&self, cond: &[f64], perched: &[i32], idxglo: &[i32], amat: &mut [f64]) {
        let nodes = self.ibound.len();
        for n in 0..nodes {
            let idiag = (idxglo[self.ia[n] as usize - 1] - 1) as usize;
            let first = self.ia[n] as usize;
            let last = (self.ia[n + 1] - 1) as usize;
            for ipos in first..last {
                if self.mask[ipos] == 0 {
                    continue;
                }
                let m = (self.ja[ipos] - 1) as usize;
                if m < n || self.iformulation[ipos] != DEFAULT_FLOW {
                    continue;
                }
                let c = cond[ipos];
                let isymcon = (idxglo[self.isym[ipos] as usize - 1] - 1) as usize;
                if perched[ipos] != 0 {
                    amat[idiag] += -c;
                    amat[isymcon] += c;
                } else {
                    let idiagm = (idxglo[self.ia[m] as usize - 1] - 1) as usize;
                    amat[(idxglo[ipos] - 1) as usize] += c;
                    amat[idiag] += -c;
                    amat[isymcon] += c;
                    amat[idiagm] += -c;
                }
            }
        }
    }

    /// Add the Newton-Raphson term of each connection of the default
    /// formulation to the matrix values `amat`, at the solution positions
    /// `idxglo` (1-based), on the row of its upstream cell; the term of a
    /// neighbor that is not active is left out (default_flow_fn).
    pub fn assemble_fn(&self, term: &[f64], upstream: &[i32], idxglo: &[i32], amat: &mut [f64]) {
        let nodes = self.ibound.len();
        for n in 0..nodes {
            let idiag = (idxglo[self.ia[n] as usize - 1] - 1) as usize;
            let first = self.ia[n] as usize;
            let last = (self.ia[n + 1] - 1) as usize;
            for ipos in first..last {
                if self.mask[ipos] == 0 {
                    continue;
                }
                let m = (self.ja[ipos] - 1) as usize;
                if m < n || self.iformulation[ipos] != DEFAULT_FLOW {
                    continue;
                }
                let t = term[ipos];
                match upstream[ipos] {
                    UPSTREAM_N => {
                        amat[idiag] += t;
                        if self.ibound[m] > 0 {
                            let isymcon = (idxglo[self.isym[ipos] as usize - 1] - 1) as usize;
                            amat[isymcon] += -t;
                        }
                    }
                    UPSTREAM_M => {
                        if self.ibound[n] > 0 {
                            amat[(idxglo[ipos] - 1) as usize] += t;
                        }
                        let idiagm = (idxglo[self.ia[m] as usize - 1] - 1) as usize;
                        amat[idiagm] += -t;
                    }
                    _ => {}
                }
            }
        }
    }

    /// Saturated conductance of each connection of `node` (calc_condsat):
    /// full cells, or at the starting heads with THICKSTRT. With
    /// `upper_only`, only the connections to higher-numbered cells.
    pub fn calc_condsat(
        &self,
        node: usize,
        upper_only: bool,
        ithickstartflag: &[i32],
        strt: &[f64],
        condsat: &mut [f64],
    ) {
        let cells = Cells {
            inewton: self.inewton,
            satomega: self.satomega,
            ibound: self.ibound,
            icelltype: self.icelltype,
            top: self.top,
            bot: self.bot,
        };
        let satnode = cells.initial_sat(ithickstartflag, strt, node);
        for ii in self.ia[node] as usize..(self.ia[node + 1] - 1) as usize {
            let nbr = self.ja[ii] as usize - 1;
            let jj = self.jas[ii] as usize - 1;
            // n is the lower-numbered cell
            let (n, m, satn, satm) = if nbr < node {
                if upper_only {
                    continue;
                }
                (
                    nbr,
                    node,
                    cells.initial_sat(ithickstartflag, strt, nbr),
                    satnode,
                )
            } else {
                (
                    node,
                    nbr,
                    satnode,
                    cells.initial_sat(ithickstartflag, strt, nbr),
                )
            };
            // the normals are kept at the position in the row of n
            let ipos = if nbr < node {
                self.isym[ii] as usize - 1
            } else {
                ii
            };
            let ihc = self.ihc[jj];
            let hyn = self.hy_eff(n, ihc, self.normal_nm.get(ipos));
            let hym = self.hy_eff(m, ihc, self.normal_mn.get(ipos));
            let (topn, botn, topm, botm) = (self.top[n], self.bot[n], self.top[m], self.bot[m]);
            let hn = if ithickstartflag[n] == 0 {
                topn
            } else {
                strt[n]
            };
            let hm = if ithickstartflag[m] == 0 {
                topm
            } else {
                strt[m]
            };
            condsat[jj] = if ihc == C3D_VERTICAL {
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
                    self.hwva[jj],
                )
            } else {
                hcond(
                    1,
                    1,
                    1,
                    1,
                    0,
                    ihc,
                    self.icellavg,
                    DONE,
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
                    self.cl1[jj],
                    self.cl2[jj],
                    self.hwva[jj],
                )
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two cells, n above m, connected vertically; connections stored with
    /// the diagonal first: n -> [n, m], m -> [m, n].
    fn column() -> Npf<'static> {
        Npf {
            inewton: 0,
            ivarcv: 0,
            idewatcv: 0,
            iperched: 1,
            ihighcellsat: 0,
            icellavg: 0,
            iavgkeff: 0,
            ik22: 0,
            iangle1: 0,
            iangle2: 0,
            iangle3: 0,
            satomega: 1.0e-6,
            ibound: &[1, 1],
            icelltype: &[1, 1],
            k11: &[1.0, 1.0],
            k22: &[1.0, 1.0],
            k33: &[1.0, 1.0],
            angle1: &[],
            angle2: &[],
            angle3: &[],
            sat: &[1.0, 0.5],
            top: &[20.0, 10.0],
            bot: &[10.0, 0.0],
            ia: &[1, 3, 5],
            ja: &[1, 2, 2, 1],
            jas: &[1, 2, 1, 2],
            isym: &[1, 4, 3, 2],
            mask: &[1, 1, 1, 1],
            iformulation: &[DEFAULT_FLOW; 4],
            ihc: &[C3D_VERTICAL, C3D_VERTICAL],
            condsat: &[0.0, 4.0],
            cl1: &[0.0, 5.0],
            cl2: &[0.0, 5.0],
            hwva: &[0.0, 1.0],
            normal_nm: &[],
            normal_mn: &[],
        }
    }

    #[test]
    fn perched_vertical_connection_moves_the_bottom_term_to_the_rhs() {
        // two cells, n above m; connections stored as ia/ja with the
        // diagonal first: n -> [n, m], m -> [m, n]
        let npf = column();
        let hnew = [15.0, 5.0];
        let mut rhs = [0.0; 2];
        let mut cond = [0.0; 4];
        let mut perched = [0; 4];
        npf.fc(&hnew, &mut rhs, &mut cond, &mut perched);
        // only the upper-half position (n to m) is formulated
        assert_eq!(cond, [0.0, 4.0, 0.0, 0.0]);
        assert_eq!(perched, [0, 1, 0, 0]);
        assert_eq!(rhs, [-40.0, 40.0]);
    }

    #[test]
    fn newton_term_is_taken_from_the_upstream_cell() {
        let mut npf = column();
        npf.ivarcv = 1;
        // the head in m (5, mid-cell) is above the head in n (3), so m is
        // upstream; its saturation derivative at mid-cell is about
        // 1 / thickness = 0.1
        let hnew = [3.0, 5.0];
        let mut rhs = [0.0; 2];
        let mut term = [0.0; 4];
        let mut upstream = [0; 4];
        npf.fn_(&hnew, &mut rhs, &mut term, &mut upstream);
        assert_eq!(upstream, [0, UPSTREAM_M, 0, 0]);
        // term = condsat * (h_m - h_n) * derivative = 4 * 2 * 0.1
        assert!((term[1] - 0.8).abs() < 1.0e-5);
        assert_eq!(rhs, [term[1] * 5.0, -term[1] * 5.0]);
    }

    #[test]
    fn flows_are_equal_and_opposite_and_use_the_perched_head() {
        let npf = column();
        // m (5) is below its top (10), so the flow uses the bottom of n
        let hnew = [15.0, 5.0];
        let mut flowja = [0.0; 4];
        npf.cq(&hnew, &mut flowja);
        // q from m to n = condsat * (bot_n - h_n) = 4 * (10 - 15)
        assert_eq!(flowja, [0.0, -20.0, 0.0, 20.0]);
    }
}
