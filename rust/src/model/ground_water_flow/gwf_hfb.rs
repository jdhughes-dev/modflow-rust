//! Horizontal flow barriers (gwf-hfb.f90).
//!
//! A barrier sits on the connection from cell `noden` to cell `nodem` at
//! position `idxloc` of the connection arrays; these and the connection
//! arrays hold 1-based values as in the Fortran.

pub mod ffi;

use crate::utilities::constants::{DHALF, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Connection and cell arrays of the model a barrier needs.
pub struct Grid<'a> {
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub ihc: &'a [i32],
    pub hwva: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub icelltype: &'a [i32],
}

/// The barriers of the package.
pub struct Barriers<'a> {
    pub noden: &'a [i32],
    pub nodem: &'a [i32],
    pub idxloc: &'a [i32],
    pub hydchr: &'a [f64],
}

impl Barriers<'_> {
    /// Cells (0-based) of barrier i.
    pub fn cells(&self, i: usize) -> (usize, usize) {
        (self.noden[i] as usize - 1, self.nodem[i] as usize - 1)
    }

    /// Symmetric connection (0-based) of barrier i.
    fn isym(&self, g: &Grid, i: usize) -> usize {
        g.jas[self.idxloc[i] as usize - 1] as usize - 1
    }
}

/// Area of the face between cells n and m (0-based) through which the
/// barrier passes flow, on symmetric connection `js`. The top of a
/// convertible cell is limited by its head when `hnew` is given.
fn face_area(g: &Grid, n: usize, m: usize, js: usize, hnew: Option<&[f64]>) -> f64 {
    let mut topn = g.top[n];
    let mut topm = g.top[m];
    let botn = g.bot[n];
    let botm = g.bot[m];
    if let Some(h) = hnew {
        if g.icelltype[n] == 1 && h[n] < topn {
            topn = h[n];
        }
        if g.icelltype[m] == 1 && h[m] < topm {
            topm = h[m];
        }
    }
    let faheight = if g.ihc[js] == 2 {
        topn.min(topm) - botn.max(botm)
    } else {
        DHALF * ((topn - botn) + (topm - botm))
    };
    if g.ihc[js] == 0 {
        g.hwva[js]
    } else {
        g.hwva[js] * faheight
    }
}

/// Combine the saturated conductance of each barrier's connection with the
/// barrier, for Newton-Raphson or two confined cells, saving the original
/// in `csatsav` (condsat_modify).
pub fn condsat_modify(
    g: &Grid,
    b: &Barriers,
    inewton: i32,
    condsat: &mut [f64],
    csatsav: &mut [f64],
) {
    for i in 0..b.hydchr.len() {
        let js = b.isym(g, i);
        let mut cond = condsat[js];
        csatsav[i] = cond;
        let (n, m) = b.cells(i);
        if inewton == 1 || (g.icelltype[n] == 0 && g.icelltype[m] == 0) {
            let faarea = face_area(g, n, m, js, None);
            if b.hydchr[i] > DZERO {
                let condhfb = b.hydchr[i] * faarea;
                cond = guarded_div(cond * condhfb, cond + condhfb, b.hydchr[i] > DZERO);
            } else {
                cond = -cond * b.hydchr[i];
            }
            condsat[js] = cond;
        }
    }
}

/// Restore the saturated conductances saved by condsat_modify, for the
/// barriers at positions `idxloc` (condsat_reset).
pub fn condsat_reset(jas: &[i32], idxloc: &[i32], condsat: &mut [f64], csatsav: &[f64]) {
    for (&ipos, &c) in idxloc.iter().zip(csatsav) {
        condsat[jas[ipos as usize - 1] as usize - 1] = c;
    }
}

/// Conductance of each barrier between active cells for the XT3D
/// correction, between the lower and higher numbered cell. `flows` is the
/// variant of hfb_cq, which leaves out the viscosity ratio under
/// Newton-Raphson.
#[allow(clippy::too_many_arguments)]
pub fn xt3d_conductance(
    g: &Grid,
    b: &Barriers,
    ibound: &[i32],
    inewton: i32,
    flows: bool,
    hnew: &[f64],
    viscratio: &[f64],
    condhfb: &mut [f64],
) {
    for i in 0..b.hydchr.len() {
        let (n0, m0) = b.cells(i);
        let (n, m) = (n0.min(m0), n0.max(m0));
        if ibound[n] == 0 || ibound[m] == 0 {
            continue;
        }
        let h = b.hydchr[i];
        condhfb[i] = if h > DZERO {
            if inewton == 0 {
                let faarea = face_area(g, n, m, b.isym(g, i), Some(hnew));
                h * viscratio[i] * faarea
            } else if flows {
                h
            } else {
                h * viscratio[i]
            }
        } else {
            h
        };
    }
}

/// Conductance of each barrier's connection combined with the barrier,
/// from the conductance `aterm` already in the matrix, for barriers next
/// to a convertible cell or with viscosity active (hfb_fc without XT3D or
/// Newton-Raphson). `apply` is set for each barrier whose matrix terms
/// change, and its conductance is saved in `condsav`.
#[allow(clippy::too_many_arguments)]
pub fn fc(
    g: &Grid,
    b: &Barriers,
    ibound: &[i32],
    ivsc: i32,
    hnew: &[f64],
    viscratio: &[f64],
    aterm: &[f64],
    condsav: &mut [f64],
    apply: &mut [i32],
) {
    for i in 0..b.hydchr.len() {
        apply[i] = 0;
        let (n, m) = b.cells(i);
        if ibound[n] == 0 || ibound[m] == 0 {
            continue;
        }
        if g.icelltype[n] == 1 || g.icelltype[m] == 1 || ivsc != 0 {
            let faarea = face_area(g, n, m, b.isym(g, i), Some(hnew));
            let a = aterm[i];
            let cond = if b.hydchr[i] > DZERO {
                let condhfb = b.hydchr[i] * viscratio[i] * faarea;
                guarded_div(a * condhfb, a + condhfb, b.hydchr[i] > DZERO)
            } else {
                -a * b.hydchr[i]
            };
            condsav[i] = cond;
            apply[i] = 1;
        }
    }
}

/// Replace the conductance of each barrier's connection in the matrix
/// values `amat` with the conductance combined with the barrier (hfb_fc
/// without XT3D or Newton-Raphson): the old values are read first, and the
/// diagonal of each cell gets the difference. `isym` and `idxglo` are
/// 1-based positions.
#[allow(clippy::too_many_arguments)]
pub fn assemble_fc(
    g: &Grid,
    b: &Barriers,
    ibound: &[i32],
    ivsc: i32,
    hnew: &[f64],
    viscratio: &[f64],
    isym: &[i32],
    idxglo: &[i32],
    amat: &mut [f64],
    condsav: &mut [f64],
) {
    let nhfb = b.hydchr.len();
    let glo = |ipos: usize| (idxglo[ipos] - 1) as usize;
    let mut aterm = vec![DZERO; nhfb];
    for i in 0..nhfb {
        aterm[i] = amat[glo(b.idxloc[i] as usize - 1)];
    }
    let mut apply = vec![0; nhfb];
    fc(
        g, b, ibound, ivsc, hnew, viscratio, &aterm, condsav, &mut apply,
    );
    for i in 0..nhfb {
        if apply[i] == 0 {
            continue;
        }
        let ipos = b.idxloc[i] as usize - 1;
        let (n, m) = b.cells(i);
        let cond = condsav[i];
        amat[glo(g.ia[n] as usize - 1)] += aterm[i] - cond;
        amat[glo(ipos)] = cond;
        let isymcon = isym[ipos] as usize - 1;
        amat[glo(g.ia[m] as usize - 1)] += aterm[i] - cond;
        amat[glo(isymcon)] = cond;
    }
}

/// Flow across each barrier from the conductance saved by fc (hfb_cq
/// without XT3D or Newton-Raphson).
pub fn cq(
    g: &Grid,
    b: &Barriers,
    ibound: &[i32],
    ivsc: i32,
    hnew: &[f64],
    condsav: &[f64],
    flowja: &mut [f64],
) {
    use crate::model::model_utilities::connections::getjaindex;
    for i in 0..b.hydchr.len() {
        let (n, m) = b.cells(i);
        if ibound[n] == 0 || ibound[m] == 0 {
            continue;
        }
        if g.icelltype[n] == 1 || g.icelltype[m] == 1 || ivsc != 0 {
            let qnm = condsav[i] * (hnew[m] - hnew[n]);
            let ipos = getjaindex(g.ia, g.ja, b.noden[i], b.nodem[i]);
            flowja[ipos as usize - 1] = qnm;
            let ipos = getjaindex(g.ia, g.ja, b.nodem[i], b.noden[i]);
            flowja[ipos as usize - 1] = -qnm;
        }
    }
}

/// Position of each barrier's connection (1-based, or 0 if the cells are
/// not connected) and, for a barrier on a connection that an earlier one
/// already has, that barrier's number (check_data).
pub fn locate(
    g: &Grid,
    noden: &[i32],
    nodem: &[i32],
    njas: usize,
    idxloc: &mut [i32],
    dup: &mut [i32],
) {
    let mut ihfbcon = vec![0; njas];
    for i in 0..noden.len() {
        let n = noden[i] as usize - 1;
        idxloc[i] = 0;
        dup[i] = 0;
        let row = g.ia[n] as usize..g.ia[n + 1] as usize - 1;
        let Some(ipos) = row.clone().find(|&ipos| g.ja[ipos] == nodem[i]) else {
            continue;
        };
        idxloc[i] = ipos as i32 + 1;
        let js = g.jas[ipos] as usize - 1;
        if ihfbcon[js] == 0 {
            ihfbcon[js] = i as i32 + 1;
        } else {
            dup[i] = ihfbcon[js];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn barrier_in_series_with_the_connection() {
        // two cells side by side, 10 wide and 2 thick
        let g = Grid {
            ia: &[1, 3, 5],
            ja: &[1, 2, 2, 1],
            jas: &[1, 2, 1, 2],
            ihc: &[0, 1],
            hwva: &[0.0, 10.0],
            top: &[2.0, 2.0],
            bot: &[0.0, 0.0],
            icelltype: &[0, 0],
        };
        let mut idxloc = [0];
        let mut dup = [0];
        locate(&g, &[1], &[2], 2, &mut idxloc, &mut dup);
        assert_eq!((idxloc, dup), ([2], [0]));
        let b = Barriers {
            noden: &[1],
            nodem: &[2],
            idxloc: &idxloc,
            hydchr: &[0.05],
        };
        let mut condsat = [0.0, 1.0];
        let mut csatsav = [0.0];
        condsat_modify(&g, &b, 0, &mut condsat, &mut csatsav);
        assert_eq!(condsat[1], 1.0 * 1.0 / (1.0 + 1.0));
        condsat_reset(g.jas, b.idxloc, &mut condsat, &csatsav);
        assert_eq!(condsat[1], 1.0);
    }
}
