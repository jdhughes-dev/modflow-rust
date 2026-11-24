//! Coefficients of the XT3D flow between two cells (Xt3dAlgorithm.f90).
//!
//! The flow from cell 0 to cell 1 is the conductance `chat01` times the
//! head difference plus terms in the head differences between each cell and
//! its other neighbors (`chati0`, `chat1j`). Each cell's estimate is formed
//! in a frame aligned with the connection and the weights of the two
//! estimates make them agree.
//!
//! gfortran calls the library `matmul` in `tranvc`, whose path for a
//! transposed matrix times a vector fuses its multiply-adds; the other
//! products are not fused. The sums here do the same, as checked against
//! the Fortran on random cells.

use crate::utilities::constants::{DONE, DPREC, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// A cell and its neighbors (xt3d_load): neighbor cell (1-based, 0 when
/// inactive), unit vector to the neighbor and unit normal of the face,
/// distances from the cell and from the neighbor to the face, and the
/// rotated conductivity tensor of the cell.
pub struct Nbrs {
    pub nnbr: usize,
    pub inbr: Vec<i32>,
    pub vc: Vec<[f64; 3]>,
    pub vn: Vec<[f64; 3]>,
    pub dl: Vec<f64>,
    pub dln: Vec<f64>,
    pub ck: [[f64; 3]; 3],
    /// all connections of the cell are horizontal
    pub allhc: bool,
}

impl Nbrs {
    pub fn new(nbrmax: usize) -> Self {
        Nbrs {
            nnbr: 0,
            inbr: vec![0; nbrmax],
            vc: vec![[DZERO; 3]; nbrmax],
            vn: vec![[DZERO; 3]; nbrmax],
            dl: vec![DZERO; nbrmax],
            dln: vec![DZERO; nbrmax],
            ck: [[DZERO; 3]; 3],
            allhc: true,
        }
    }

    /// Neighbor `il` is the connection itself or inactive.
    fn skip(&self, il: usize, il01: usize) -> bool {
        il == il01 || self.inbr[il] == 0
    }
}

/// Coefficients of one connection and the arrays used to compute them,
/// sized for the most neighbors of any cell.
pub struct Coefs {
    pub chat01: f64,
    pub chati0: Vec<f64>,
    pub chat1j: Vec<f64>,
    bhat0: Vec<f64>,
    bhat1: Vec<f64>,
    vccde: Vec<[f64; 3]>,
    omwt: Vec<f64>,
    bd: Vec<f64>,
    be: Vec<f64>,
    betad: Vec<f64>,
    betae: Vec<f64>,
}

impl Coefs {
    pub fn new(nbrmax: usize) -> Self {
        let z = vec![DZERO; nbrmax];
        Coefs {
            chat01: DZERO,
            chati0: z.clone(),
            chat1j: z.clone(),
            bhat0: z.clone(),
            bhat1: z.clone(),
            vccde: vec![[DZERO; 3]; nbrmax],
            omwt: z.clone(),
            bd: z.clone(),
            be: z.clone(),
            betad: z.clone(),
            betae: z,
        }
    }

    /// Multiply every coefficient by `f`.
    pub fn scale(&mut self, f: f64) {
        self.chat01 *= f;
        for v in &mut self.chati0 {
            *v *= f;
        }
        for v in &mut self.chat1j {
            *v *= f;
        }
    }
}

/// Sum of products in index order from zero, as gfortran inlines it.
pub fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let mut s = DZERO;
    for k in 0..3 {
        s += a[k] * b[k];
    }
    s
}

/// Sum of products in index order from zero with fused multiply-adds, as
/// the gfortran library `matmul` forms a transposed matrix times a vector.
fn fused_dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let mut s = DZERO;
    for k in 0..3 {
        s = a[k].mul_add(b[k], s);
    }
    s
}

/// Coefficients of the connection from neighbor `il01` of cell 0 to
/// neighbor `il10` of cell 1 with face areas `ar01` and `ar10` (qconds).
#[allow(clippy::too_many_arguments)]
pub fn qconds(
    n0: &Nbrs,
    il01: usize,
    n1: &Nbrs,
    il10: usize,
    ar01: f64,
    ar10: f64,
    vcthresh: f64,
    c: &mut Coefs,
) {
    if ar01 == DZERO {
        c.chat01 = DZERO;
        c.chati0.fill(DZERO);
        c.chat1j.fill(DZERO);
        return;
    }
    let mut bhat0 = std::mem::take(&mut c.bhat0);
    let mut bhat1 = std::mem::take(&mut c.bhat1);
    let ahat0 = abhats(n0, il01, vcthresh, ar01, c, &mut bhat0);
    let ahat1 = abhats(n1, il10, vcthresh, ar10, c, &mut bhat1);
    let denom = ahat0 + ahat1;
    let ok = denom.abs() > DPREC;
    let wght1 = if ok {
        guarded_div(ahat0, ahat0 + ahat1, ok)
    } else {
        DONE
    };
    let wght0 = DONE - wght1;
    c.chat01 = wght1 * ahat1;
    for i in 0..c.chati0.len() {
        c.chati0[i] = wght0 * bhat0[i];
        c.chat1j[i] = wght1 * bhat1[i];
    }
    c.bhat0 = bhat0;
    c.bhat1 = bhat1;
}

/// The cell's conductance `ahat` (returned) and neighbor coefficients
/// `bhat` of the connection `il01`, times the face area (abhats).
#[allow(clippy::needless_range_loop)]
fn abhats(
    nb: &Nbrs,
    il01: usize,
    vcthresh: f64,
    ar01: f64,
    c: &mut Coefs,
    bhat: &mut [f64],
) -> f64 {
    let (rmat, iml0) = getrot(nb, il01);
    let ck = &nb.ck;
    let mut ahat;
    if iml0.is_none() {
        // conductivity along the connection
        let mut t = [DZERO; 3];
        for (i, ti) in t.iter_mut().enumerate() {
            *ti = dot(&ck[i], &rmat[0]);
        }
        let sigma1 = dot(&nb.vn[il01], &t);
        ahat = sigma1 / nb.dl[il01];
        bhat.fill(DZERO);
    } else {
        tranvc(nb, &rmat, &mut c.vccde);
        let (acd, add, aed) = abwts(nb, il01, 1, &c.vccde, vcthresh, &mut c.omwt, &mut c.bd);
        let (ace, aee, ade);
        let mut iscomp = false;
        if !nb.allhc {
            for il in 0..nb.nnbr {
                if nb.skip(il, il01) {
                    continue;
                }
                if c.vccde[il][2].abs() > 1.0e-10 {
                    iscomp = true;
                    break;
                }
            }
        }
        if iscomp {
            (ace, aee, ade) = abwts(nb, il01, 2, &c.vccde, vcthresh, &mut c.omwt, &mut c.be);
        } else {
            (ace, aee, ade) = (DZERO, DONE, DZERO);
            c.be.fill(DZERO);
        }
        let determ = add * aee - ade * aed;
        let oodet = DONE / determ;
        let alphad = (acd * aee - ace * aed) * oodet;
        let alphae = (ace * add - acd * ade) * oodet;
        c.betad.fill(DZERO);
        c.betae.fill(DZERO);
        for il in 0..nb.nnbr {
            if nb.skip(il, il01) {
                continue;
            }
            c.betad[il] = (c.bd[il] * aee - c.be[il] * aed) * oodet;
            c.betae[il] = (c.be[il] * add - c.bd[il] * ade) * oodet;
        }
        // components of the conductivity along the connection and the two
        // directions normal to it
        let mut m = [[DZERO; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] = dot(&ck[i], &rmat[j]);
            }
        }
        let mut sigma = [DZERO; 3];
        for (j, s) in sigma.iter_mut().enumerate() {
            *s = dot(&nb.vn[il01], &[m[0][j], m[1][j], m[2][j]]);
        }
        ahat = (sigma[0] - sigma[1] * alphad - sigma[2] * alphae) / nb.dl[il01];
        bhat.fill(DZERO);
        for il in 0..nb.nnbr {
            let ok = !nb.skip(il, il01);
            if !ok {
                continue;
            }
            let dl0il = nb.dl[il] + nb.dln[il];
            bhat[il] = guarded_div(sigma[1] * c.betad[il] + sigma[2] * c.betae[il], dl0il, ok);
        }
        bhat[il01] = DZERO;
    }
    ahat *= ar01;
    for v in bhat.iter_mut() {
        *v *= ar01;
    }
    ahat
}

/// Columns of the rotation to the connection frame (c, d, e) and the
/// neighbor that sets the d direction (getrot): the neighbor least aligned
/// with the connection, none when all are aligned with it.
fn getrot(nb: &Nbrs, il01: usize) -> ([[f64; 3]; 3], Option<usize>) {
    let vcc = nb.vc[il01];
    let mut rmat = [[DZERO; 3]; 3];
    let mut acmpmn = DONE - 1.0e-10;
    let mut cmpmn = DZERO;
    let mut iml0 = None;
    for il in 0..nb.nnbr {
        if nb.skip(il, il01) {
            continue;
        }
        let cmp = dot(&nb.vc[il], &vcc);
        let acmp = cmp.abs();
        if acmp < acmpmn {
            cmpmn = cmp;
            acmpmn = acmp;
            iml0 = Some(il);
        }
    }
    rmat[0] = vcc;
    let Some(iml) = iml0 else {
        return (rmat, None);
    };
    let vcmax = nb.vc[iml];
    let mut vcd = [DZERO; 3];
    for k in 0..3 {
        vcd[k] = vcmax[k] - cmpmn * vcc[k];
    }
    let d = (DONE - cmpmn * cmpmn).sqrt();
    for v in &mut vcd {
        *v /= d;
    }
    let vce = [
        vcc[1] * vcd[2] - vcc[2] * vcd[1],
        vcc[2] * vcd[0] - vcc[0] * vcd[2],
        vcc[0] * vcd[1] - vcc[1] * vcd[0],
    ];
    rmat[1] = vcd;
    rmat[2] = vce;
    (rmat, iml0)
}

/// Unit vectors to the neighbors in the connection frame (tranvc).
fn tranvc(nb: &Nbrs, rmat: &[[f64; 3]; 3], vccde: &mut [[f64; 3]]) {
    for il in 0..nb.nnbr {
        for i in 0..3 {
            vccde[il][i] = fused_dot(&rmat[i], &nb.vc[il]);
        }
    }
}

/// Weights of the neighbors in the frame direction `nde1` (1 for d, 2 for
/// e): the coefficients `acd`, `add`, `aed` (returned) and `bd` (abwts).
#[allow(clippy::needless_range_loop)]
fn abwts(
    nb: &Nbrs,
    il01: usize,
    nde1: usize,
    vccde: &[[f64; 3]],
    vcthresh: f64,
    omwt: &mut [f64],
    bd: &mut [f64],
) -> (f64, f64, f64) {
    let nde2 = 3 - nde1;
    let dl01 = nb.dl[il01];
    omwt.fill(DZERO);
    let mut dsum = DZERO;
    let mut vcmx = DZERO;
    for il in 0..nb.nnbr {
        if nb.skip(il, il01) {
            continue;
        }
        vcmx = vccde[il][nde1].abs().max(vcmx);
        let dlm = 0.5 * (nb.dl[il] + nb.dln[il]);
        let cosang = vccde[il][0];
        let dl4wt = (dlm * dlm + dl01 * dl01 - 2.0 * dlm * dl01 * cosang).sqrt();
        omwt[il] = vccde[il][nde1].abs() * dl4wt;
        dsum += omwt[il];
    }
    dsum += 1.0e-10 * dsum;
    for il in 0..nb.nnbr {
        if nb.skip(il, il01) {
            continue;
        }
        let fact = dsum - omwt[il];
        omwt[il] = fact * vccde[il][nde1].abs();
    }
    bd.fill(DZERO);
    dsum = DZERO;
    for il in 0..nb.nnbr {
        if nb.skip(il, il01) {
            continue;
        }
        bd[il] = omwt[il] * DONE.copysign(vccde[il][nde1]);
        dsum += omwt[il] * vccde[il][nde1].abs();
    }
    let oodsum = DONE / dsum;
    for il in 0..nb.nnbr {
        if nb.skip(il, il01) {
            continue;
        }
        bd[il] *= oodsum;
    }
    let add = DONE;
    let mut acd = DZERO;
    let mut aed = DZERO;
    for il in 0..nb.nnbr {
        if nb.skip(il, il01) {
            continue;
        }
        acd += bd[il] * vccde[il][0];
        aed += bd[il] * vccde[il][nde2];
    }
    // attenuate the weights when the neighbors barely leave the connection
    // direction
    if vcmx < vcthresh {
        let fatten = guarded_div(vcmx, vcthresh, vcmx < vcthresh);
        acd *= fatten;
        aed *= fatten;
        for v in bd.iter_mut() {
            *v *= fatten;
        }
    }
    (acd, add, aed)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cell in a uniform square grid with isotropic conductivity 1 and
    /// four horizontal neighbors at unit distance (+x, -x, +y, -y).
    fn square() -> Nbrs {
        let mut nb = Nbrs::new(4);
        nb.nnbr = 4;
        nb.inbr = vec![2, 3, 4, 5];
        nb.vc = vec![
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
        ];
        nb.vn = nb.vc.clone();
        nb.dl = vec![0.5; 4];
        nb.dln = vec![0.5; 4];
        nb.ck = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        nb
    }

    #[test]
    fn isotropic_grid_gives_the_two_point_conductance() {
        // two half cells in series: conductance 1 / (0.5 + 0.5)
        let n0 = square();
        let n1 = square();
        let mut c = Coefs::new(4);
        qconds(&n0, 0, &n1, 1, 1.0, 1.0, 1.0e-10, &mut c);
        assert!((c.chat01 - 1.0).abs() < 1.0e-12);
        for i in 0..4 {
            assert!(c.chati0[i].abs() < 1.0e-12);
            assert!(c.chat1j[i].abs() < 1.0e-12);
        }
    }

    #[test]
    fn zero_area_gives_no_flow() {
        let n0 = square();
        let mut c = Coefs::new(4);
        c.chat01 = 9.0;
        qconds(&n0, 0, &n0, 1, 0.0, 1.0, 1.0e-10, &mut c);
        assert_eq!(c.chat01, 0.0);
    }

    #[test]
    fn fused_dot_rounds_once_per_term() {
        let a = [1.0 + f64::EPSILON, 0.0, 0.0];
        let b = [1.0 - f64::EPSILON, 1.0, 0.0];
        assert_eq!(fused_dot(&a, &b), dot(&a, &b));
        let a = [1.0, 1.0 + f64::EPSILON, 0.0];
        let b = [-1.0, 1.0 - f64::EPSILON, 0.0];
        // the product of the second terms is rounded to 1 when not fused
        assert_eq!(dot(&a, &b), 0.0);
        assert_eq!(fused_dot(&a, &b), -f64::EPSILON * f64::EPSILON);
    }
}
