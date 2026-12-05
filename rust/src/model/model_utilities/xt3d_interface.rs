//! XT3D flow terms (Xt3dInterface.f90).
//!
//! The kernels follow the Fortran loops and record each addition to the
//! solution matrix, in the Fortran order, for the Fortran to apply. The
//! right-hand side, saturated flows, and flows are updated here. The
//! connection vectors and face normals are computed by the discretization
//! in Fortran and passed for each position.

pub mod ffi;

use super::xt3d_algorithm::{Coefs, Nbrs, dot, qconds};
use crate::utilities::constants::{C3D_STAGGERED, C3D_VERTICAL, DHALF, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::sin_cos::sin_cos;
use crate::utilities::smoothing_functions::s_quadratic_saturation_derivative;

/// Options, cell and connection arrays of an XT3D object. Index arrays are
/// 1-based. `iallpc` is empty unless `lamatsaved`; `icelltype` is empty for
/// dispersion and conduction.
pub struct Xt3d<'a> {
    pub ixt3d: i32,
    pub inewton: i32,
    pub nozee: bool,
    pub lamatsaved: bool,
    pub nbrmax: usize,
    pub vcthresh: f64,
    // cells
    pub ibound: &'a [i32],
    pub icelltype: &'a [i32],
    pub iallpc: &'a [i32],
    pub k11: &'a [f64],
    pub k22: &'a [f64],
    pub k33: &'a [f64],
    pub angle1: &'a [f64],
    pub angle2: &'a [f64],
    pub angle3: &'a [f64],
    pub sat: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    // positions
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub isym: &'a [i32],
    pub mask: &'a [i32],
    /// unit vector to the neighbor, its length, and the unit normal of the
    /// face at each position
    pub vc: &'a [[f64; 3]],
    pub dltot: &'a [f64],
    pub vn: &'a [[f64; 3]],
    // symmetric connections
    pub ihc: &'a [i32],
    pub cl1: &'a [f64],
    pub cl2: &'a [f64],
    pub hwva: &'a [f64],
    // extended neighbors (neighbors of neighbors not connected to the cell)
    pub iax: &'a [i32],
    pub jax: &'a [i32],
}

/// Additions to the solution matrix, in order: a position (1-based) of the
/// model's connections, or the negative of an extended neighbor position.
pub struct MatrixAdds<'a> {
    pub ipos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub count: usize,
}

impl MatrixAdds<'_> {
    fn add(&mut self, pos: usize, v: f64) {
        self.ipos[self.count] = pos as i32 + 1;
        self.value[self.count] = v;
        self.count += 1;
    }

    fn add_ext(&mut self, posx: usize, v: f64) {
        self.ipos[self.count] = -(posx as i32 + 1);
        self.value[self.count] = v;
        self.count += 1;
    }

    fn room(&self) -> usize {
        self.ipos.len() - self.count
    }
}

/// Add buffered values to the matrix values `amat`, in order, at the
/// solution position `idxglo` of a model connection position (positive) or
/// `idxglox` of an extended neighbor position (negative), both 1-based
/// (add_buffer).
pub fn add_buffer(ipos: &[i32], value: &[f64], idxglo: &[i32], idxglox: &[i32], amat: &mut [f64]) {
    for i in 0..ipos.len() {
        let k = if ipos[i] > 0 {
            idxglo[ipos[i] as usize - 1]
        } else {
            idxglox[(-ipos[i]) as usize - 1]
        };
        amat[(k - 1) as usize] += value[i];
    }
}

/// Positions (0-based) of a connection from neighbor `il01` of n to
/// neighbor `il10` of m (xt3d_indices).
struct Pair {
    il01: usize,
    il10: usize,
    ii00: usize,
    ii01: usize,
    jjs01: usize,
    ii11: usize,
    ii10: usize,
}

/// Neighbor data of the two cells and the coefficients of a connection.
struct Work {
    nb0: Nbrs,
    nb1: Nbrs,
    c: Coefs,
}

impl Work {
    fn new(nbrmax: usize) -> Self {
        Work {
            nb0: Nbrs::new(nbrmax),
            nb1: Nbrs::new(nbrmax),
            c: Coefs::new(nbrmax),
        }
    }
}

impl Xt3d<'_> {
    pub fn nodes(&self) -> usize {
        self.ibound.len()
    }

    /// Diagonal position of cell n.
    fn diag(&self, n: usize) -> usize {
        self.ia[n] as usize - 1
    }

    fn nnbr(&self, n: usize) -> usize {
        (self.ia[n + 1] - self.ia[n] - 1) as usize
    }

    /// Most additions to the matrix one cell of `fc` makes.
    pub fn cell_adds(&self) -> usize {
        self.nbrmax * (4 + 8 * self.nbrmax)
    }

    /// Rotation of the conductivity tensor of cell n (xt3d_fillrmatck).
    fn rmatck(&self, n: usize) -> [[f64; 3]; 3] {
        let (ang1, ang2, ang3) = if self.nozee {
            (self.angle1[n], DZERO, DZERO)
        } else {
            (self.angle1[n], self.angle2[n], self.angle3[n])
        };
        let (s1, c1) = sin_cos(ang1);
        let (s2, c2) = sin_cos(ang2);
        let (s3, c3) = sin_cos(ang3);
        [
            [c1 * c2, c1 * s2 * s3 - s1 * c3, -(c1 * s2 * c3) - s1 * s3],
            [s1 * c2, s1 * s2 * s3 + c1 * c3, -(s1 * s2 * c3) + c1 * s3],
            [s2, -(c2 * s3), c2 * c3],
        ]
    }

    /// Conductivity tensor and neighbors of cell n (xt3d_load).
    fn load(&self, n: usize, nb: &mut Nbrs) {
        let r = self.rmatck(n);
        let d = [self.k11[n], self.k22[n], self.k33[n]];
        let mut ck = [[DZERO; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let mut col = [DZERO; 3];
                col[j] = d[j];
                ck[i][j] = dot(&r[i], &col);
            }
        }
        // ck r^T
        let mut ckr = [[DZERO; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                ckr[i][j] = dot(&ck[i], &r[j]);
            }
        }
        nb.ck = ckr;
        nb.allhc = true;
        nb.nnbr = self.nnbr(n);
        for il in 0..nb.nnbr {
            let ii = self.diag(n) + 1 + il;
            let jj = self.ja[ii] as usize - 1;
            let jjs = self.jas[ii] as usize - 1;
            if self.ibound[jj] == 0 {
                nb.inbr[il] = 0;
                continue;
            }
            nb.inbr[il] = jj as i32 + 1;
            nb.vn[il] = self.vn[ii];
            nb.vc[il] = self.vc[ii];
            let dltot = self.dltot[ii];
            let (cl1, cl2) = if jj > n {
                (self.cl1[jjs], self.cl2[jjs])
            } else {
                (self.cl2[jjs], self.cl1[jjs])
            };
            let ooclsum = DONE / (cl1 + cl2);
            nb.dl[il] = dltot * cl1 * ooclsum;
            nb.dln[il] = dltot * cl2 * ooclsum;
            if self.ihc[jjs] == C3D_VERTICAL {
                nb.allhc = false;
            }
        }
    }

    /// Active neighbors of cell n (xt3d_load_inbr).
    fn load_inbr(&self, n: usize, inbr: &mut [i32]) -> usize {
        let nnbr = self.nnbr(n);
        for (il, v) in inbr.iter_mut().enumerate().take(nnbr) {
            let jj = self.ja[self.diag(n) + 1 + il] as usize - 1;
            *v = if self.ibound[jj] != 0 {
                jj as i32 + 1
            } else {
                0
            };
        }
        nnbr
    }

    /// Position of the connection from n to m, the diagonal when m is n.
    fn get_iinm(&self, n: usize, m: usize) -> Option<usize> {
        let first = self.diag(n);
        let last = self.ia[n + 1] as usize - 1;
        (first..last).find(|&ii| self.ja[ii] as usize - 1 == m)
    }

    /// Extended neighbor position of m in the row of n.
    fn get_iinmx(&self, n: usize, m: usize) -> Option<usize> {
        if self.iax.is_empty() {
            return None;
        }
        let first = self.iax[n] as usize - 1;
        let last = self.iax[n + 1] as usize - 1;
        (first..last).find(|&ii| self.jax[ii] as usize - 1 == m)
    }

    fn indices(&self, n: usize, m: usize, il0: usize) -> Pair {
        let iinm = self.get_iinm(m, n).expect("connection without its reverse");
        let ii00 = self.diag(n);
        let ii01 = ii00 + 1 + il0;
        let ii11 = self.diag(m);
        let il10 = iinm - ii11 - 1;
        Pair {
            il01: il0,
            il10,
            ii00,
            ii01,
            jjs01: self.jas[ii01] as usize - 1,
            ii11,
            ii10: ii11 + 1 + il10,
        }
    }

    /// Face areas of the connection seen from n and from m (xt3d_areas).
    /// For Newton-Raphson, `lsat` gives the saturated area, and otherwise
    /// `ar01` (the saturated area) is scaled by the saturation of the
    /// upstream cell, set by the sign of the saturated flow `qsat`.
    fn areas(
        &self,
        n: usize,
        m: usize,
        jjs: usize,
        lsat: bool,
        ar01: f64,
        qsat: Option<f64>,
    ) -> (f64, f64) {
        let ihc = self.ihc[jjs];
        if ihc == C3D_VERTICAL {
            let ar = self.hwva[jjs];
            return (ar, ar);
        }
        let (topn, botn, topm, botm) = (self.top[n], self.bot[n], self.top[m], self.bot[m]);
        let mut thksatn = topn - botn;
        let mut thksatm = topm - botm;
        if self.inewton != 0 {
            let ar = if lsat {
                if ihc == C3D_STAGGERED {
                    (thksatn, thksatm) = sill(topn, botn, thksatn, topm, botm, thksatm);
                }
                self.hwva[jjs] * DHALF * (thksatn + thksatm)
            } else {
                let q = qsat.expect("Newton-Raphson area without the saturated flow");
                let satups = if q < DZERO { self.sat[n] } else { self.sat[m] };
                ar01 * satups
            };
            (ar, ar)
        } else {
            if !lsat {
                thksatn *= self.sat[n];
                thksatm *= self.sat[m];
            }
            if ihc == C3D_STAGGERED {
                (thksatn, thksatm) = sill(topn, botn, thksatn, topm, botm, thksatm);
            }
            (self.hwva[jjs] * thksatn, self.hwva[jjs] * thksatm)
        }
    }

    /// Coefficients of the connection p between n and m, loaded in `w`.
    fn coefs(&self, w: &mut Work, p: &Pair, ar01: f64, ar10: f64) {
        qconds(
            &w.nb0,
            p.il01,
            &w.nb1,
            p.il10,
            ar01,
            ar10,
            self.vcthresh,
            &mut w.c,
        );
    }

    /// Flow into n from m through the neighbor terms of n (xt3d_qnbrs).
    fn qnbrs(&self, n: usize, nb: &Nbrs, chat: &[f64], hnew: &[f64]) -> f64 {
        let mut q = DZERO;
        for iil in 0..nb.nnbr {
            if nb.inbr[iil] != 0 {
                let jjj = self.ja[self.diag(n) + 1 + iil] as usize - 1;
                q += chat[iil] * (hnew[jjj] - hnew[n]);
            }
        }
        q
    }

    /// Flow of a connection from its coefficients.
    fn qnm(&self, w: &Work, n: usize, m: usize, hnew: &[f64]) -> f64 {
        let mut q = w.c.chat01 * (hnew[m] - hnew[n]);
        q += self.qnbrs(n, &w.nb0, &w.c.chati0, hnew);
        q -= self.qnbrs(m, &w.nb1, &w.c.chat1j, hnew);
        q
    }

    /// Neighbor terms of n moved to the right-hand side (xt3d_rhs).
    fn rhs_terms(
        &self,
        n: usize,
        m: usize,
        nb: &Nbrs,
        chat: &[f64],
        hnew: &[f64],
        rhs: &mut [f64],
    ) {
        for iil in 0..nb.nnbr {
            if nb.inbr[iil] != 0 {
                let jjj = self.ja[self.diag(n) + 1 + iil] as usize - 1;
                let term = chat[iil] * (hnew[jjj] - hnew[n]);
                rhs[n] -= term;
                rhs[m] += term;
            }
        }
    }

    /// Neighbor terms of n in the row of n (xt3d_amat_nbrs).
    fn amat_nbrs(&self, n: usize, idiag: usize, nb: &Nbrs, chat: &[f64], a: &mut MatrixAdds) {
        for iil in 0..nb.nnbr {
            if nb.inbr[iil] != 0 {
                a.add(idiag, -chat[iil]);
                a.add(self.diag(n) + 1 + iil, chat[iil]);
            }
        }
    }

    /// Neighbor terms of m in the row of n (xt3d_amat_nbrnbrs).
    fn amat_nbrnbrs(
        &self,
        n: usize,
        m: usize,
        ii01: usize,
        nb: &Nbrs,
        chat: &[f64],
        a: &mut MatrixAdds,
    ) {
        for iil in 0..nb.nnbr {
            if nb.inbr[iil] != 0 {
                a.add(ii01, chat[iil]);
                let jjj = self.ja[self.diag(m) + 1 + iil] as usize - 1;
                match self.get_iinmx(n, jjj) {
                    Some(iix) => a.add_ext(iix, -chat[iil]),
                    None => {
                        let ii = self.get_iinm(n, jjj).expect("neighbor not in the matrix");
                        a.add(ii, -chat[iil]);
                    }
                }
            }
        }
    }

    /// Terms of a connection, to the matrix or, with XT3D on the right-hand
    /// side, the neighbor terms to `rhs`.
    #[allow(clippy::too_many_arguments)]
    fn add_terms(
        &self,
        w: &Work,
        n: usize,
        m: usize,
        p: &Pair,
        hnew: &[f64],
        rhs: &mut [f64],
        a: &mut MatrixAdds,
    ) {
        let chat01 = w.c.chat01;
        a.add(p.ii00, -chat01);
        a.add(p.ii01, chat01);
        a.add(p.ii11, -chat01);
        a.add(p.ii10, chat01);
        if self.ixt3d == 1 {
            self.amat_nbrs(n, p.ii00, &w.nb0, &w.c.chati0, a);
            self.amat_nbrnbrs(n, m, p.ii01, &w.nb1, &w.c.chat1j, a);
            self.amat_nbrs(m, p.ii11, &w.nb1, &w.c.chat1j, a);
            self.amat_nbrnbrs(m, n, p.ii10, &w.nb0, &w.c.chati0, a);
        } else {
            self.rhs_terms(n, m, &w.nb0, &w.c.chati0, hnew, rhs);
            self.rhs_terms(m, n, &w.nb1, &w.c.chat1j, hnew, rhs);
        }
    }

    /// Scale the coefficients of a Newton-Raphson connection by the upstream
    /// saturated area, after saving the saturated flow (added to the saved
    /// flow with `add`).
    #[allow(clippy::too_many_arguments)]
    fn newton_scale(
        &self,
        w: &mut Work,
        n: usize,
        m: usize,
        p: &Pair,
        hnew: &[f64],
        qsat: &mut [f64],
        add: bool,
    ) {
        let qnm = self.qnm(w, n, m, hnew);
        let (ar01, _) = self.areas(n, m, p.jjs01, true, DZERO, None);
        if add {
            qsat[p.ii01] += qnm * ar01;
        } else {
            qsat[p.ii01] = qnm * ar01;
        }
        let (ar01, _) = self.areas(n, m, p.jjs01, false, ar01, Some(qsat[p.ii01]));
        w.c.scale(ar01);
    }

    /// Formulate the cells from `nstart` (0-based) until `a` could not hold
    /// another cell; return the next cell, `nodes` when done (xt3d_fc).
    pub fn fc(
        &self,
        nstart: usize,
        hnew: &[f64],
        rhs: &mut [f64],
        qsat: &mut [f64],
        a: &mut MatrixAdds,
    ) -> usize {
        let mut w = Work::new(self.nbrmax);
        for n in nstart..self.nodes() {
            if a.room() < self.cell_adds() {
                assert!(a.count > 0, "XT3D matrix buffer too small");
                return n;
            }
            if self.ibound[n] == 0 || (self.lamatsaved && self.iallpc[n] == 1) {
                continue;
            }
            self.load(n, &mut w.nb0);
            for il0 in 0..w.nb0.nnbr {
                if self.mask[self.diag(n) + 1 + il0] == 0 {
                    continue;
                }
                let m1 = w.nb0.inbr[il0];
                if m1 == 0 || (m1 as usize) - 1 < n {
                    continue;
                }
                let m = m1 as usize - 1;
                self.load(m, &mut w.nb1);
                let p = self.indices(n, m, il0);
                let (ar01, ar10) = if self.inewton != 0 {
                    (DONE, DONE)
                } else {
                    self.areas(n, m, p.jjs01, false, DZERO, None)
                };
                self.coefs(&mut w, &p, ar01, ar10);
                if self.inewton != 0 {
                    self.newton_scale(&mut w, n, m, &p, hnew, qsat, false);
                }
                self.add_terms(&w, n, m, &p, hnew, rhs, a);
            }
        }
        self.nodes()
    }

    /// Matrix terms of the permanently confined cells, saved in `amatpc`
    /// (positions) and `amatpcx` (extended positions) (xt3d_fcpc).
    pub fn fcpc(&self, lsat: bool, amatpc: &mut [f64], amatpcx: &mut [f64]) {
        amatpc.fill(DZERO);
        amatpcx.fill(DZERO);
        let mut w = Work::new(self.nbrmax);
        for n in 0..self.nodes() {
            if self.iallpc[n] == 0 || self.ibound[n] == 0 {
                continue;
            }
            self.load(n, &mut w.nb0);
            for il0 in 0..w.nb0.nnbr {
                if self.mask[self.diag(n) + 1 + il0] == 0 {
                    continue;
                }
                let m1 = w.nb0.inbr[il0];
                if (m1 as i64) - 1 < n as i64 {
                    continue;
                }
                let m = m1 as usize - 1;
                self.load(m, &mut w.nb1);
                let p = self.indices(n, m, il0);
                let (ar01, ar10) = self.areas(n, m, p.jjs01, lsat, DZERO, None);
                self.coefs(&mut w, &p, ar01, ar10);
                let chat01 = w.c.chat01;
                amatpc[p.ii00] -= chat01;
                amatpc[p.ii01] += chat01;
                amatpc[p.ii11] -= chat01;
                amatpc[p.ii10] += chat01;
                self.amatpc_nbrs(n, p.ii00, &w.nb0, &w.c.chati0, amatpc);
                self.amatpcx_nbrnbrs(n, m, p.ii01, &w.nb1, &w.c.chat1j, amatpc, amatpcx);
                self.amatpc_nbrs(m, p.ii11, &w.nb1, &w.c.chat1j, amatpc);
                self.amatpcx_nbrnbrs(m, n, p.ii10, &w.nb0, &w.c.chati0, amatpc, amatpcx);
            }
        }
    }

    fn amatpc_nbrs(&self, n: usize, idiag: usize, nb: &Nbrs, chat: &[f64], amatpc: &mut [f64]) {
        for iil in 0..nb.nnbr {
            amatpc[idiag] -= chat[iil];
            amatpc[self.diag(n) + 1 + iil] += chat[iil];
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn amatpcx_nbrnbrs(
        &self,
        n: usize,
        m: usize,
        ii01: usize,
        nb: &Nbrs,
        chat: &[f64],
        amatpc: &mut [f64],
        amatpcx: &mut [f64],
    ) {
        for iil in 0..nb.nnbr {
            amatpc[ii01] += chat[iil];
            let jjj = self.ja[self.diag(m) + 1 + iil] as usize - 1;
            match self.get_iinmx(n, jjj) {
                Some(iix) => amatpcx[iix] -= chat[iil],
                None => {
                    let ii = self.get_iinm(n, jjj).expect("neighbor not in the matrix");
                    amatpc[ii] -= chat[iil];
                }
            }
        }
    }

    /// Coefficients of the connection between n and m (m > n) with a
    /// barrier of conductance `condhfb` (a negative value is the factor
    /// itself), loaded in `w`; the positions of the connection.
    fn hfb_coefs(&self, w: &mut Work, n: usize, m: usize, condhfb: f64) -> Pair {
        self.load(n, &mut w.nb0);
        let il0 = (0..w.nb0.nnbr)
            .find(|&il| w.nb0.inbr[il] as usize == m + 1)
            .expect("barrier between cells that are not connected");
        self.load(m, &mut w.nb1);
        let p = self.indices(n, m, il0);
        let (ar01, ar10) = if self.inewton != 0 {
            (DONE, DONE)
        } else {
            self.areas(n, m, p.jjs01, false, DZERO, None)
        };
        self.coefs(w, &p, ar01, ar10);
        let chat01 = w.c.chat01;
        let term = if condhfb > DZERO {
            guarded_div(chat01, chat01 + condhfb, condhfb > DZERO)
        } else {
            -condhfb
        };
        // the barrier removes this part of the flow
        w.c.chat01 = -(chat01 * term);
        for v in &mut w.c.chati0 {
            *v = -(*v * term);
        }
        for v in &mut w.c.chat1j {
            *v = -(*v * term);
        }
        p
    }

    /// Correct the terms of the connection between n and m (0-based, m > n)
    /// for a barrier (xt3d_fhfb).
    #[allow(clippy::too_many_arguments)]
    pub fn fhfb(
        &self,
        n: usize,
        m: usize,
        condhfb: f64,
        hnew: &[f64],
        rhs: &mut [f64],
        qsat: &mut [f64],
        a: &mut MatrixAdds,
    ) {
        assert!(a.room() >= self.cell_adds(), "XT3D matrix buffer too small");
        let mut w = Work::new(self.nbrmax);
        let p = self.hfb_coefs(&mut w, n, m, condhfb);
        if self.inewton != 0 {
            self.newton_scale(&mut w, n, m, &p, hnew, qsat, true);
        }
        self.add_terms(&w, n, m, &p, hnew, rhs, a);
    }

    /// Newton-Raphson terms of the upstream saturation from `nstart` until
    /// `a` could not hold another cell; return the next cell (xt3d_fn).
    pub fn fn_(
        &self,
        nstart: usize,
        hnew: &[f64],
        rhs: &mut [f64],
        qsat: &[f64],
        a: &mut MatrixAdds,
    ) -> usize {
        let mut inbr0 = vec![0; self.nbrmax];
        for n in nstart..self.nodes() {
            if a.room() < 2 * self.nbrmax {
                assert!(a.count > 0, "XT3D matrix buffer too small");
                return n;
            }
            if self.ibound[n] == 0 || (self.lamatsaved && self.iallpc[n] == 1) {
                continue;
            }
            let nnbr0 = self.load_inbr(n, &mut inbr0);
            for il0 in 0..nnbr0 {
                if self.mask[self.diag(n) + 1 + il0] == 0 {
                    continue;
                }
                let m1 = inbr0[il0];
                if m1 == 0 || (m1 as usize) - 1 < n {
                    continue;
                }
                let m = m1 as usize - 1;
                let p = self.indices(n, m, il0);
                let q = qsat[p.ii01];
                let iups = if q < DZERO { n } else { m };
                if self.icelltype[iups] == 0 && self.ixt3d == 1 {
                    continue;
                }
                let (mut topup, mut botup) = (self.top[iups], self.bot[iups]);
                if self.ihc[p.jjs01] == C3D_STAGGERED {
                    topup = self.top[n].min(self.top[m]);
                    botup = self.bot[n].max(self.bot[m]);
                }
                let derv = s_quadratic_saturation_derivative(topup, botup, hnew[iups], None);
                let term = q * derv;
                if iups == n {
                    a.add(p.ii00, term);
                    rhs[n] += term * hnew[n];
                    a.add(p.ii10, -term);
                    rhs[m] -= term * hnew[n];
                } else {
                    a.add(p.ii01, term);
                    rhs[n] += term * hnew[m];
                    a.add(p.ii11, -term);
                    rhs[m] -= term * hnew[m];
                }
            }
        }
        self.nodes()
    }

    /// Add the XT3D flow of each connection to `flowja` (xt3d_flowja).
    pub fn flowja(&self, hnew: &[f64], qsat: &[f64], flowja: &mut [f64]) {
        let mut w = Work::new(self.nbrmax);
        for n in 0..self.nodes() {
            if self.ibound[n] == 0 {
                continue;
            }
            self.load(n, &mut w.nb0);
            for il0 in 0..w.nb0.nnbr {
                let m1 = w.nb0.inbr[il0];
                if m1 == 0 || (m1 as usize) - 1 < n {
                    continue;
                }
                let m = m1 as usize - 1;
                self.load(m, &mut w.nb1);
                let p = self.indices(n, m, il0);
                let (ar01, ar10) = if self.inewton != 0 {
                    let (ar, _) = self.areas(n, m, p.jjs01, true, DZERO, None);
                    self.areas(n, m, p.jjs01, false, ar, Some(qsat[p.ii01]))
                } else {
                    self.areas(n, m, p.jjs01, false, DZERO, None)
                };
                self.coefs(&mut w, &p, ar01, ar10);
                let qnm = self.qnm(&w, n, m, hnew);
                flowja[p.ii01] += qnm;
                flowja[self.isym[p.ii01] as usize - 1] -= qnm;
            }
        }
    }

    /// Add the barrier correction of the connection between n and m to
    /// `flowja` (xt3d_flowjahfb).
    pub fn flowjahfb(
        &self,
        n: usize,
        m: usize,
        condhfb: f64,
        hnew: &[f64],
        qsat: &[f64],
        flowja: &mut [f64],
    ) {
        let mut w = Work::new(self.nbrmax);
        let p = self.hfb_coefs(&mut w, n, m, condhfb);
        let mut qnm = self.qnm(&w, n, m, hnew);
        if self.inewton != 0 {
            let (ar01, _) = self.areas(n, m, p.jjs01, true, DZERO, None);
            let (ar01, _) = self.areas(n, m, p.jjs01, false, ar01, Some(qsat[p.ii01]));
            qnm *= ar01;
        }
        flowja[p.ii01] += qnm;
        flowja[self.isym[p.ii01] as usize - 1] -= qnm;
    }

    /// Mark the cells whose connections, and their neighbors', are all
    /// confined, so their terms can be saved; return whether any is
    /// (xt3d_iallpc).
    pub fn iallpc(&self, iallpc: &mut [i32]) -> bool {
        iallpc.fill(1);
        let mut inbr0 = vec![0; self.nbrmax];
        let mut inbr1 = vec![0; self.nbrmax];
        for n in 0..self.nodes() {
            if self.icelltype[n] != 0 {
                iallpc[n] = 0;
                continue;
            }
            let nnbr0 = self.load_inbr(n, &mut inbr0);
            for &m1 in &inbr0[..nnbr0] {
                // an inactive neighbor (0) is below every cell
                if (m1 as i64) - 1 < n as i64 {
                    continue;
                }
                let m = m1 as usize - 1;
                if self.icelltype[m] != 0 {
                    iallpc[n] = 0;
                    iallpc[m] = 0;
                    continue;
                }
                let nnbr1 = self.load_inbr(m, &mut inbr1);
                for &mm1 in &inbr1[..nnbr1] {
                    let mm = mm1 as usize;
                    // the Fortran reads icelltype(0) for an inactive cell
                    if mm == 0 {
                        continue;
                    }
                    if self.icelltype[mm - 1] != 0 {
                        iallpc[n] = 0;
                        iallpc[m] = 0;
                        iallpc[mm - 1] = 0;
                    }
                }
            }
        }
        iallpc.contains(&1)
    }
}

/// Saturated thicknesses of two staggered cells within the sill they
/// share.
fn sill(topn: f64, botn: f64, thksatn: f64, topm: f64, botm: f64, thksatm: f64) -> (f64, f64) {
    let sill_top = topn.min(topm);
    let sill_bot = botn.max(botm);
    let tpn = botn + thksatn;
    let tpm = botm + thksatm;
    (
        (tpn.min(sill_top) - sill_bot).max(DZERO),
        (tpm.min(sill_top) - sill_bot).max(DZERO),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn buffer_adds_at_model_and_extended_positions() {
        let mut amat = [0.0; 4];
        add_buffer(
            &[1, -1, 2, 1],
            &[1.0, 2.0, 4.0, 8.0],
            &[3, 1],
            &[4],
            &mut amat,
        );
        assert_eq!(amat, [4.0, 0.0, 9.0, 2.0]);
    }
}
