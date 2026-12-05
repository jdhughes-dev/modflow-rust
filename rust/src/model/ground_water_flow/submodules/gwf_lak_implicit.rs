//! Implicit lake formulation (gwf-lak-implicit.f90).

use crate::model::ground_water_flow::gwf_lak::Lak;
use crate::utilities::constants::{DEM9, DONE, DPREC, DZERO};

/// Matrix and right-hand side positions of the implicit lake rows, all
/// 1-based: the model row of each lake (`idxlocnode`) and its solution
/// diagonal (`idxdiag`); for each connection, the cell it was defined on
/// (`idxcellid`), the solution positions of the lake-cell, cell-cell, and
/// cell-lake entries (`idxoffdglo`, `idxsymdglo`, `idxsymoffdglo`), and the
/// solution diagonal of the cell it is now on (`celldiag`), which differs
/// from `idxsymdglo` for a connection moved to a lower cell.
pub struct ImplicitPositions<'a> {
    pub idxlocnode: &'a [i32],
    pub idxdiag: &'a [i32],
    pub idxcellid: &'a [i32],
    pub idxoffdglo: &'a [i32],
    pub idxsymdglo: &'a [i32],
    pub idxsymoffdglo: &'a [i32],
    pub celldiag: &'a [i32],
}

fn add(amat: &mut [f64], pos: i32, v: f64) {
    amat[(pos - 1) as usize] += v;
}

impl Lak<'_> {
    /// Add the lake rows and the lake-aquifer coupling to the model
    /// right-hand side `rhs` and the matrix values `amat` (the assembly loop
    /// of lak_fc_implicit). A lake on the legacy solver is held at its
    /// solved stage and adds its exchange to the connected cells; an active
    /// lake linearizes its budget and lakebed seepage about the current
    /// stage; a constant-stage lake is held at its stage and adds the
    /// seepage at that stage; an inactive lake gets a unit diagonal.
    pub fn fc_implicit_assemble(&self, p: &ImplicitPositions, rhs: &mut [f64], amat: &mut [f64]) {
        let mut ipos = 0;
        for n in 0..self.nlakes {
            let iloc = p.idxlocnode[n] as usize - 1;
            let hlak = self.xnewpak[n];
            let j0 = self.idxlakeconn[n] as usize - 1;
            let j1 = self.idxlakeconn[n + 1] as usize - 1;
            if self.ilegacy[n] != 0 && self.iboundpak[n] > 0 {
                add(amat, p.idxdiag[n], DONE);
                rhs[iloc] = hlak;
                for j in j0..j1 {
                    let ip = ipos;
                    ipos += 1;
                    let g = self.gwfconn[j] as usize - 1;
                    if self.ibound[g] < 1 {
                        continue;
                    }
                    add(amat, p.celldiag[ip], self.hcof[j]);
                    rhs[g] += self.rhs[j];
                }
            } else if self.iboundpak[n] > 0 {
                let b0 = self.budget_nogwf(n, hlak);
                let b1 = self.budget_nogwf(n, hlak + self.delh);
                let dbds = (b1 - b0) / self.delh;
                add(amat, p.idxdiag[n], dbds);
                rhs[iloc] = rhs[iloc] + dbds * hlak - b0;
                let mut adiag = dbds;
                for j in j0..j1 {
                    let ip = ipos;
                    ipos += 1;
                    let g = self.gwfconn[j] as usize - 1;
                    if self.ibound[g] < 1 {
                        continue;
                    }
                    let head = self.xnew[g];
                    let (flow, dqds, dqdh) = self.calculate_conn_exchange_deriv(n, j, hlak, head);
                    if g as i32 + 1 != p.idxcellid[ip] {
                        // a connection moved to a lower cell: stage and head
                        // each lagged on the other's row
                        add(amat, p.idxdiag[n], dqds);
                        rhs[iloc] = rhs[iloc] + dqds * hlak - flow;
                        adiag += dqds;
                        add(amat, p.celldiag[ip], -dqdh);
                        rhs[g] = rhs[g] - dqdh * head + flow;
                        continue;
                    }
                    add(amat, p.idxdiag[n], dqds);
                    add(amat, p.idxoffdglo[ip], dqdh);
                    add(amat, p.idxsymdglo[ip], -dqdh);
                    add(amat, p.idxsymoffdglo[ip], -dqds);
                    rhs[iloc] = rhs[iloc] + dqds * hlak + dqdh * head - flow;
                    rhs[g] = rhs[g] - dqdh * head - dqds * hlak + flow;
                    adiag += dqds;
                }
                // keep the row solvable when its diagonal is (near) zero
                let mut csum = DZERO;
                for c in &self.satcond[j0..j1] {
                    csum += c;
                }
                let deps = DEM9 * csum + DPREC;
                if adiag.abs() < deps {
                    add(amat, p.idxdiag[n], -deps);
                    rhs[iloc] -= deps * hlak;
                }
            } else if self.iboundpak[n] < 0 {
                add(amat, p.idxdiag[n], DONE);
                rhs[iloc] = hlak;
                for j in j0..j1 {
                    let ip = ipos;
                    ipos += 1;
                    let g = self.gwfconn[j] as usize - 1;
                    if self.ibound[g] < 1 {
                        continue;
                    }
                    let head = self.xnew[g];
                    let (_, gwfhcof, gwfrhs) = self.calculate_conn_exchange(n, j, hlak, head);
                    add(amat, p.celldiag[ip], gwfhcof);
                    rhs[g] += gwfrhs;
                }
            } else {
                add(amat, p.idxdiag[n], DONE);
                rhs[iloc] = DZERO;
                ipos += j1 - j0;
            }
        }
    }
}
