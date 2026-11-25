//! Ghost-node correction (GhostNode.f90).

pub mod ffi;

use crate::utilities::constants::DZERO;
use crate::utilities::smoothing_functions::s_quadratic_saturation_derivative;

/// A model the ghost nodes connect: its cell state and grid. Arrays are
/// indexed by reduced node.
pub struct GncModel<'a> {
    pub ibound: &'a [i32],
    pub x: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    /// Cell types for the Newton terms; empty means convertible.
    pub icelltype: &'a [i32],
}

impl GncModel<'_> {
    fn celltype(&self, n: usize) -> i32 {
        if self.icelltype.is_empty() {
            1
        } else {
            self.icelltype[n]
        }
    }
}

/// The ghost nodes; node numbers and matrix positions are 1-based, and the
/// contributing nodes and factors are (numjs, nexg).
pub struct Gnc<'a> {
    pub nexg: usize,
    pub numjs: usize,
    pub implicit: bool,
    pub nodem1: &'a [i32],
    pub nodem2: &'a [i32],
    pub nodesj: &'a [i32],
    pub alphasj: &'a [f64],
    pub cond: &'a [f64],
    pub idxglo: &'a [i32],
    pub idxsymglo: &'a [i32],
    pub idiagn: &'a [i32],
    pub idiagm: &'a [i32],
    pub jposinrown: &'a [i32],
    pub jposinrowm: &'a [i32],
    pub m1: GncModel<'a>,
    pub m2: GncModel<'a>,
}

/// The connections of a single model, 1-based.
pub struct GncConnections<'a> {
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub isym: &'a [i32],
    pub ihc: &'a [i32],
}

/// The right-hand sides of the two models, which are one array for a
/// single-model GNC.
pub struct GncRhs<'a> {
    pub rhs1: &'a mut [f64],
    pub rhs2: Option<&'a mut [f64]>,
}

impl GncRhs<'_> {
    fn add2(&mut self, m: usize, v: f64) {
        match &mut self.rhs2 {
            Some(r) => r[m] += v,
            None => self.rhs1[m] += v,
        }
    }
}

/// Matrix additions in the order the Fortran makes them.
pub struct Additions<'a> {
    pub ipos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub n: usize,
}

impl Additions<'_> {
    fn add(&mut self, ipos: i32, value: f64) {
        self.ipos[self.n] = ipos;
        self.value[self.n] = value;
        self.n += 1;
    }
}

/// Position of the connection n-m in the connection arrays, 0-based
/// (getjaindex); `n` and `m` are 1-based.
pub fn ja_index(c: &GncConnections, n: usize, m: usize) -> Option<usize> {
    if n == m {
        return Some(c.ia[n - 1] as usize - 1);
    }
    let i0 = c.ia[n - 1] as usize;
    let i1 = c.ia[n] as usize - 1;
    (i0..i1).find(|&i| c.ja[i] as usize == m)
}

impl Gnc<'_> {
    fn ij(&self, jidx: usize, ignc: usize) -> usize {
        ignc * self.numjs + jidx
    }

    /// Ghost-node terms in the matrix (implicit) or the right-hand sides
    /// (explicit) (gnc_fc).
    pub fn fc(&self, rhs: &mut GncRhs, a: &mut Additions) {
        for ignc in 0..self.nexg {
            let noden = self.nodem1[ignc] as usize - 1;
            let nodem = self.nodem2[ignc] as usize - 1;
            if self.m1.ibound[noden] == 0 || self.m2.ibound[nodem] == 0 {
                continue;
            }
            let cond = self.cond[ignc];
            for jidx in 0..self.numjs {
                let k = self.ij(jidx, ignc);
                let j = self.nodesj[k];
                if j == 0 {
                    continue;
                }
                let alpha = self.alphasj[k];
                if alpha == DZERO {
                    continue;
                }
                let aterm = alpha * cond;
                if self.implicit {
                    a.add(self.idiagn[ignc], aterm);
                    a.add(self.jposinrown[k], -aterm);
                    a.add(self.idxsymglo[ignc], -aterm);
                    a.add(self.jposinrowm[k], aterm);
                } else {
                    let rterm = aterm * (self.m1.x[noden] - self.m1.x[j as usize - 1]);
                    rhs.rhs1[noden] -= rterm;
                    rhs.add2(nodem, rterm);
                }
            }
        }
    }

    /// Newton-Raphson terms of the ghost nodes (gnc_fn). A single-model GNC
    /// takes the saturated conductance and connection type from the model
    /// connections, an exchange from `ihc_exg` and `condsat` by ghost node.
    pub fn newton(
        &self,
        condsat: &[f64],
        conn: Option<&GncConnections>,
        ihc_exg: &[i32],
        ivarcv: i32,
        rhs: &mut GncRhs,
        a: &mut Additions,
    ) {
        for ignc in 0..self.nexg {
            let n1 = self.nodem1[ignc] as usize;
            let m1 = self.nodem2[ignc] as usize;
            let noden = n1 - 1;
            let nodem = m1 - 1;
            if self.m1.ibound[noden] == 0 || self.m2.ibound[nodem] == 0 {
                continue;
            }
            let (ihc, csat) = match conn {
                Some(c) => {
                    let ipos = ja_index(c, n1, m1).expect("ghost node cells are connected");
                    let isympos = c.jas[ipos] as usize - 1;
                    (c.ihc[isympos], condsat[isympos])
                }
                None => (ihc_exg[ignc], condsat[ignc]),
            };
            if ihc == 0 && ivarcv == 0 {
                continue;
            }
            // upstream node: 0 is n, 1 is m
            let iups = if self.m2.x[nodem] > self.m1.x[noden] {
                1
            } else {
                0
            };
            let (mut topup, mut botup, ictup, xup) = if iups == 0 {
                (
                    self.m1.top[noden],
                    self.m1.bot[noden],
                    self.m1.celltype(noden),
                    self.m1.x[noden],
                )
            } else {
                (
                    self.m2.top[nodem],
                    self.m2.bot[nodem],
                    self.m2.celltype(nodem),
                    self.m2.x[nodem],
                )
            };
            // no Newton terms if the upstream cell is confined
            if ictup == 0 {
                continue;
            }
            // vertically staggered horizontal connection
            if ihc == 2 {
                topup = self.m1.top[noden].min(self.m2.top[nodem]);
                botup = self.m1.bot[noden].max(self.m2.bot[nodem]);
            }
            for jidx in 0..self.numjs {
                let k = self.ij(jidx, ignc);
                let nodej = self.nodesj[k];
                if nodej == 0 {
                    continue;
                }
                let j = nodej as usize - 1;
                if self.m1.ibound[j] == 0 {
                    continue;
                }
                let alpha = self.alphasj[k];
                if alpha == DZERO {
                    continue;
                }
                let consterm = csat * alpha * (self.m1.x[noden] - self.m1.x[j]);
                let derv = s_quadratic_saturation_derivative(topup, botup, xup, None);
                let term = consterm * derv;
                if iups == 0 {
                    a.add(self.idiagn[ignc], term);
                    if self.m2.ibound[nodem] > 0 {
                        a.add(self.idxsymglo[ignc], -term);
                    }
                    rhs.rhs1[noden] += term * self.m1.x[noden];
                    rhs.add2(nodem, -(term * self.m1.x[noden]));
                } else {
                    a.add(self.idiagm[ignc], -term);
                    if self.m1.ibound[noden] > 0 {
                        a.add(self.idxglo[ignc], term);
                    }
                    rhs.rhs1[noden] += term * self.m2.x[nodem];
                    rhs.add2(nodem, -(term * self.m2.x[nodem]));
                }
            }
        }
    }

    /// Ghost-node correction flow of one ghost node (deltaQgnc).
    pub fn delta_q(&self, ignc: usize) -> f64 {
        let noden = self.nodem1[ignc] as usize - 1;
        let nodem = self.nodem2[ignc] as usize - 1;
        let mut dq = DZERO;
        let mut sigalj = DZERO;
        let mut hd = DZERO;
        if self.m1.ibound[noden] != 0 && self.m2.ibound[nodem] != 0 {
            for jidx in 0..self.numjs {
                let k = self.ij(jidx, ignc);
                let nodej = self.nodesj[k];
                if nodej == 0 {
                    continue;
                }
                let j = nodej as usize - 1;
                if self.m1.ibound[j] == 0 {
                    continue;
                }
                let alpha = self.alphasj[k];
                sigalj += alpha;
                hd += alpha * self.m1.x[j];
            }
            let aterm = sigalj * self.m1.x[noden] - hd;
            dq = aterm * self.cond[ignc];
        }
        dq
    }

    /// Add the corrections of a single-model GNC to the flows (gnc_cq).
    pub fn cq(&self, conn: &GncConnections, flowja: &mut [f64]) {
        for ignc in 0..self.nexg {
            let n1 = self.nodem1[ignc] as usize;
            let n2 = self.nodem2[ignc] as usize;
            let dq = self.delta_q(ignc);
            let ipos = ja_index(conn, n1, n2).expect("ghost node cells are connected");
            let isympos = conn.isym[ipos] as usize - 1;
            flowja[ipos] += dq;
            flowja[isympos] -= dq;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Three cells in a row, with a ghost node between cells 1 and 2 that
    /// takes a quarter of its head from cell 3.
    #[test]
    fn explicit_correction_matches_delta_q() {
        let ibound = [1, 1, 1];
        let x = [10.0, 8.0, 6.0];
        let top = [20.0; 3];
        let bot = [0.0; 3];
        let m = || GncModel {
            ibound: &ibound,
            x: &x,
            top: &top,
            bot: &bot,
            icelltype: &[],
        };
        let g = Gnc {
            nexg: 1,
            numjs: 1,
            implicit: false,
            nodem1: &[1],
            nodem2: &[2],
            nodesj: &[3],
            alphasj: &[0.25],
            cond: &[2.0],
            idxglo: &[0],
            idxsymglo: &[0],
            idiagn: &[0],
            idiagm: &[0],
            jposinrown: &[],
            jposinrowm: &[],
            m1: m(),
            m2: m(),
        };
        let mut rhs = [0.0; 3];
        let mut ipos = [0; 4];
        let mut value = [0.0; 4];
        let mut a = Additions {
            ipos: &mut ipos,
            value: &mut value,
            n: 0,
        };
        g.fc(
            &mut GncRhs {
                rhs1: &mut rhs,
                rhs2: None,
            },
            &mut a,
        );
        // 0.25 * 2 * (10 - 6)
        assert_eq!(a.n, 0);
        assert_eq!(rhs, [-2.0, 2.0, 0.0]);
        assert_eq!(g.delta_q(0), 2.0);
    }
}
