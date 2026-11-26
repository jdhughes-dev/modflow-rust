//! Conjugate gradient and BiCGSTAB solvers of IMS, their preconditioners,
//! and the scaling and reordering of the system (ImsLinearBase.f90).
//!
//! Matrices are in compressed row storage with 1-based row pointers and
//! column indices, as the Fortran stores them. Sums are taken in the
//! Fortran order so results match bit for bit.

pub mod ffi;
pub mod ilut;
pub mod rcm;

use crate::utilities::constants::{DEM3, DEM6, DHALF, DONE, DPREC, DSAME, DZERO};
use crate::utilities::guarded_div::guarded_div;

use super::ims_reordering::odrv;
use ilut::{ilut, lusol};
use rcm::genrcm;

/// Preconditioners (IPC_*).
pub const IPC_ILU0: i32 = 1;
pub const IPC_MILU0: i32 = 2;
pub const IPC_ILUT: i32 = 3;
pub const IPC_MILUT: i32 = 4;

/// Coefficient matrix in compressed row storage, 1-based.
pub struct Csr<'a> {
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub a: &'a [f64],
}

/// y = A x (sparsekit amux).
pub fn amux(m: &Csr, x: &[f64], y: &mut [f64]) {
    for i in 0..y.len() {
        let mut t = 0.0;
        for k in (m.ia[i] - 1) as usize..(m.ia[i + 1] - 1) as usize {
            t += m.a[k] * x[(m.ja[k] - 1) as usize];
        }
        y[i] = t;
    }
}

/// Dot product, summed in order (BLAS ddot).
pub fn ddot(x: &[f64], y: &[f64]) -> f64 {
    let mut s = 0.0;
    for i in 0..x.len() {
        s += x[i] * y[i];
    }
    s
}

/// d = b - A x (ims_base_residual).
pub fn residual(m: &Csr, x: &[f64], b: &[f64], d: &mut [f64]) {
    amux(m, x, d);
    for n in 0..d.len() {
        d[n] = b[n] - d[n];
    }
}

/// Euclidean norm, scaled to avoid overflow (BLAS dnrm2).
pub fn dnrm2(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 1 {
        return DZERO;
    }
    if n == 1 {
        return x[0].abs();
    }
    let mut scale = DZERO;
    let mut ssq = DONE;
    for &xi in x {
        if xi != DZERO {
            let absxi = xi.abs();
            if scale < absxi {
                let r = guarded_div(scale, absxi, absxi != DZERO);
                ssq = DONE + ssq * (r * r);
                scale = absxi;
            } else {
                let r = guarded_div(absxi, scale, scale != DZERO);
                ssq += r * r;
            }
        }
    }
    scale * ssq.sqrt()
}

/// Residual d = b - A x and its L2 norm, in model units when the system is
/// scaled (`rscale` holds the factors), as at the start of a solve.
pub fn initial_residual(
    m: &Csr,
    x: &[f64],
    b: &[f64],
    d: &mut [f64],
    iscl: i32,
    rscale: &[f64],
) -> f64 {
    residual(m, x, b, d);
    if iscl != 0 {
        let mut l2norm = DZERO;
        for n in 0..d.len() {
            let r = d[n] * rscale[n];
            l2norm += r * r;
        }
        l2norm.sqrt()
    } else {
        dnrm2(d)
    }
}

/// Sizes of the preconditioner arrays (ims_calc_pcdims): niapc, njapc,
/// njlu, njw, and nwlu.
pub fn pcdims(ia: &[i32], level: i32, ipc: i32) -> (i32, i32, i32, i32, i32) {
    let neq = ia.len() as i32 - 1;
    let nja = ia[neq as usize] - 1;
    if ipc == IPC_ILUT || ipc == IPC_MILUT {
        let iwk = if level > 0 {
            neq * (level * 2 + 1)
        } else {
            // the longest row
            let mut iwk = 0;
            for row in ia.windows(2) {
                iwk = iwk.max(row[1] - row[0]);
            }
            neq * iwk
        };
        (neq, iwk, iwk, 2 * neq, neq + 1)
    } else {
        (neq, nja, 1, 1, 1)
    }
}

/// Structure of the ILU0 and MILU0 preconditioner in modified sparse row
/// format (ims_base_pccrs): `iapc` points to the off-diagonal columns of
/// each row, sorted, in `japc` after its first `neq` entries, which hold the
/// position of the first upper entry of each row.
pub fn pccrs(ia: &[i32], ja: &[i32], iapc: &mut [i32], japc: &mut [i32]) {
    let neq = ia.len() - 1;
    let mut ip = neq + 1;
    let mut cols = Vec::new();
    for n in 0..neq {
        cols.clear();
        for &jcol in &ja[(ia[n] - 1) as usize..(ia[n + 1] - 1) as usize] {
            if jcol != n as i32 + 1 {
                cols.push(jcol);
            }
        }
        cols.sort_unstable();
        iapc[n] = ip as i32;
        for &jcol in &cols {
            japc[ip - 1] = jcol;
            ip += 1;
        }
    }
    iapc[neq] = ja.len() as i32 + 1;
    for n in 0..neq {
        let i0 = (iapc[n] - 1) as usize;
        let i1 = (iapc[n + 1] - 1) as usize;
        japc[n] = iapc[n + 1];
        for j in i0..i1 {
            if japc[j] > n as i32 + 1 {
                japc[n] = j as i32 + 1;
                break;
            }
        }
    }
}

/// Apply the ILU0 or MILU0 preconditioner: d = M^-1 r (ims_base_ilu0a).
/// The diagonal of `apc` holds the inverse of the U diagonal, the upper
/// entries are scaled by it, and `japc` holds, for each row, the position of
/// its first upper entry.
pub fn ilu0a(pc: &Csr, r: &[f64], d: &mut [f64]) {
    let neq = r.len();
    for n in 0..neq {
        let mut tv = r[n];
        let ic0 = (pc.ia[n] - 1) as usize;
        let iu = (pc.ja[n] - 1) as usize;
        for j in ic0..iu {
            tv -= pc.a[j] * d[(pc.ja[j] - 1) as usize];
        }
        d[n] = tv;
    }
    // the nearest column is subtracted last to shorten the dependency chain
    for n in (0..neq).rev() {
        let ic1 = (pc.ia[n + 1] - 1) as usize;
        let iu = (pc.ja[n] - 1) as usize;
        let mut tv = d[n] * pc.a[n];
        for j in (iu..ic1).rev() {
            tv -= pc.a[j] * d[(pc.ja[j] - 1) as usize];
        }
        d[n] = tv;
    }
}

/// Factor the ILU0 or MILU0 preconditioner of `a` into `apc`
/// (ims_base_pcilu0). `iapc` and `japc` hold the preconditioner structure in
/// modified sparse row format. `ipcflag` is set to 1 when a pivot changes
/// sign or is zero, unless it is above 1, when the pivot is replaced by a
/// small value; otherwise the upper entries are scaled by the inverse of the
/// diagonal and it is reset to 0.
#[allow(clippy::too_many_arguments)]
pub fn pcilu0(
    a: &Csr,
    iapc: &[i32],
    japc: &[i32],
    apc: &mut [f64],
    iw: &mut [i32],
    w: &mut [f64],
    relax: f64,
    ipcflag: &mut i32,
    delta: f64,
) {
    let neq = a.ia.len() - 1;
    for n in 0..neq {
        iw[n] = 0;
        w[n] = DZERO;
    }
    // indices below are 1-based, as in the structure arrays
    for n in 1..=neq {
        for j in a.ia[n - 1] as usize..a.ia[n] as usize {
            let jcol = a.ja[j - 1] as usize;
            iw[jcol - 1] = 1;
            w[jcol - 1] += a.a[j - 1];
        }
        let ic0 = iapc[n - 1] as usize;
        let ic1 = iapc[n] as usize - 1;
        let iu = japc[n - 1] as usize;
        let mut rs = DZERO;
        for j in ic0..iu {
            let jcol = japc[j - 1] as usize;
            let iic1 = iapc[jcol] as usize - 1;
            let iiu = japc[jcol - 1] as usize;
            let tl = w[jcol - 1] * apc[jcol - 1];
            w[jcol - 1] = tl;
            for jj in iiu..=iic1 {
                let jjcol = japc[jj - 1] as usize;
                if iw[jjcol - 1] != 0 {
                    w[jjcol - 1] -= tl * apc[jj - 1];
                } else {
                    rs += tl * apc[jj - 1];
                }
            }
        }

        // inverse of the diagonal; a pivot that changes sign or is zero
        let d = w[n - 1];
        let mut tl = (DONE + delta) * d - (relax * rs);
        if d.copysign(tl) != d || tl.abs() == DZERO {
            if *ipcflag > 1 {
                tl = DEM6.copysign(d);
            } else {
                *ipcflag = 1;
                return;
            }
        }
        apc[n - 1] = DONE / tl;

        iw[n - 1] = 0;
        w[n - 1] = DZERO;
        for j in ic0..=ic1 {
            let jcol = japc[j - 1] as usize;
            apc[j - 1] = w[jcol - 1];
            iw[jcol - 1] = 0;
            w[jcol - 1] = DZERO;
        }
    }
    // scale the upper entries by the inverse of the diagonal
    for n in 1..=neq {
        for j in japc[n - 1] as usize..iapc[n] as usize {
            apc[j - 1] *= apc[n - 1];
        }
    }
    *ipcflag = 0;
}

/// Preconditioner arrays of IMS.
pub struct PcFactors<'a> {
    pub apc: &'a mut [f64],
    pub iapc: &'a [i32],
    pub japc: &'a [i32],
    pub iw: &'a mut [i32],
    pub w: &'a mut [f64],
    pub jlu: &'a mut [i32],
    pub jw: &'a mut [i32],
    pub wlu: &'a mut [f64],
}

/// Factor the preconditioner `ipc` of `a` (ims_base_pcu). A factorization
/// with a bad pivot is retried first without relaxation, then with a larger
/// diagonal, up to 10 times.
/// Return the number of retries and the first ILUT error code (0 if none).
pub fn pcu(ipc: i32, relax: f64, level: i32, droptol: f64, a: &Csr, f: PcFactors) -> (i32, i32) {
    let mut ipcflag = 0;
    let mut icount = 0;
    let mut delta = DZERO;
    let mut ierr = 0;
    let mut relax_used = relax;
    loop {
        match ipc {
            IPC_ILU0 | IPC_MILU0 => pcilu0(
                a,
                f.iapc,
                f.japc,
                f.apc,
                f.iw,
                f.w,
                relax_used,
                &mut ipcflag,
                delta,
            ),
            IPC_ILUT | IPC_MILUT => {
                let e = ilut(
                    a,
                    level,
                    droptol,
                    f.apc,
                    f.jlu,
                    f.iw,
                    f.wlu,
                    f.jw,
                    relax_used,
                    &mut ipcflag,
                    delta,
                );
                if ierr == 0 {
                    ierr = e;
                }
            }
            _ => ipcflag = 0,
        }
        if ipcflag < 1 {
            break;
        }
        // a modified factorization can break down where the unmodified one
        // does not: first retry without relaxation
        if relax_used > DZERO {
            relax_used = DZERO;
            ipcflag = 0;
            continue;
        }
        delta = 1.5 * delta + DEM3;
        ipcflag = 0;
        if delta > DHALF {
            delta = DHALF;
            ipcflag = 2;
        }
        icount += 1;
        // replace bad pivots on the last attempt so it completes
        if icount == 10 {
            ipcflag = 2;
        }
        if icount > 10 {
            break;
        }
    }
    (icount, ierr)
}

/// Scaling methods (ISCL).
pub const ISCL_SYMMETRIC: i32 = 1;
pub const ISCL_L2NORM: i32 = 2;

/// Reordering methods (IORD).
pub const IORD_RCM: i32 = 1;
pub const IORD_MD: i32 = 2;

/// Scale the coefficient matrix `a`, the solution `x`, and the right-hand
/// side `b` (ims_base_scale with IOPT 0): A = DSCALE(row) A DSCALE2(col).
/// The diagonal is the first entry of each row.
#[allow(clippy::too_many_arguments)]
pub fn scale(
    iscl: i32,
    ia: &[i32],
    ja: &[i32],
    a: &mut [f64],
    x: &mut [f64],
    b: &mut [f64],
    dscale: &mut [f64],
    dscale2: &mut [f64],
) {
    let neq = x.len();
    match iscl {
        ISCL_SYMMETRIC => {
            for n in 0..neq {
                let v = a[(ia[n] - 1) as usize];
                let c1 = DONE / v.abs().sqrt();
                dscale[n] = c1;
                dscale2[n] = c1;
            }
            for n in 0..neq {
                let c1 = dscale[n];
                for i in (ia[n] - 1) as usize..(ia[n + 1] - 1) as usize {
                    let c2 = dscale2[(ja[i] - 1) as usize];
                    a[i] = c1 * a[i] * c2;
                }
            }
        }
        ISCL_L2NORM => {
            // scale each row so that its L-2 norm is 1
            for n in 0..neq {
                let i0 = (ia[n] - 1) as usize;
                let i1 = (ia[n + 1] - 1) as usize;
                let mut c1 = DZERO;
                for &v in &a[i0..i1] {
                    c1 += v * v;
                }
                c1 = c1.sqrt();
                if c1 == DZERO {
                    c1 = DONE;
                } else {
                    c1 = guarded_div(DONE, c1, c1 != DZERO);
                }
                dscale[n] = c1;
                for v in &mut a[i0..i1] {
                    *v *= c1;
                }
            }
            // then each column
            dscale2[..neq].fill(DZERO);
            for n in 0..neq {
                for i in (ia[n] - 1) as usize..(ia[n + 1] - 1) as usize {
                    let jc = (ja[i] - 1) as usize;
                    let c2 = a[i];
                    dscale2[jc] += c2 * c2;
                }
            }
            for c2 in &mut dscale2[..neq] {
                *c2 = if *c2 == DZERO {
                    DONE
                } else {
                    guarded_div(DONE, c2.sqrt(), *c2 != DZERO)
                };
            }
            for n in 0..neq {
                for i in (ia[n] - 1) as usize..(ia[n + 1] - 1) as usize {
                    let c2 = dscale2[(ja[i] - 1) as usize];
                    a[i] *= c2;
                }
            }
        }
        _ => {}
    }
    for n in 0..neq {
        x[n] /= dscale2[n];
        b[n] *= dscale[n];
    }
}

/// Undo `scale` (ims_base_scale with IOPT 1).
#[allow(clippy::too_many_arguments)]
pub fn unscale(
    ia: &[i32],
    ja: &[i32],
    a: &mut [f64],
    x: &mut [f64],
    b: &mut [f64],
    dscale: &[f64],
    dscale2: &[f64],
) {
    for n in 0..x.len() {
        let c1 = dscale[n];
        for i in (ia[n] - 1) as usize..(ia[n + 1] - 1) as usize {
            let c2 = dscale2[(ja[i] - 1) as usize];
            a[i] = (DONE / c1) * a[i] * (DONE / c2);
        }
        x[n] *= dscale2[n];
        b[n] /= c1;
    }
}

/// Factors that return the residual and head change to model units, in the
/// order of the reordered system (ims_base_cnvg_scale).
pub fn cnvg_scale(
    iord: i32,
    dscale: &[f64],
    dscale2: &[f64],
    lorder: &[i32],
    rscale: &mut [f64],
    hscale: &mut [f64],
) {
    for n in 0..rscale.len() {
        rscale[n] = DONE / dscale[n];
        hscale[n] = dscale2[n];
    }
    if iord != 0 {
        dvperm(rscale, lorder);
        dvperm(hscale, lorder);
    }
}

/// Move x(j) to x(perm(j)) (sparsekit dvperm).
pub fn dvperm(x: &mut [f64], perm: &[i32]) {
    let x0 = x.to_vec();
    for j in 0..x.len() {
        x[(perm[j] - 1) as usize] = x0[j];
    }
}

/// Permute the rows and columns of `a` into `ao`, `jao`, and `iao`: row and
/// column j of `a` become row and column perm(j) (sparsekit dperm with
/// JOB 1). Entries keep their order within a row.
pub fn dperm(a: &Csr, perm: &[i32], ao: &mut [f64], jao: &mut [i32], iao: &mut [i32]) {
    let nrow = perm.len();
    // rows (rperm)
    for j in 0..nrow {
        iao[perm[j] as usize] = a.ia[j + 1] - a.ia[j];
    }
    iao[0] = 1;
    for j in 0..nrow {
        iao[j + 1] += iao[j];
    }
    for ii in 0..nrow {
        let k0 = (a.ia[ii] - 1) as usize;
        let k1 = (a.ia[ii + 1] - 1) as usize;
        let ko = (iao[(perm[ii] - 1) as usize] - 1) as usize;
        jao[ko..ko + k1 - k0].copy_from_slice(&a.ja[k0..k1]);
        ao[ko..ko + k1 - k0].copy_from_slice(&a.a[k0..k1]);
    }
    // columns (cperm)
    for k in 0..(iao[nrow] - 1) as usize {
        jao[k] = perm[(jao[k] - 1) as usize];
    }
}

/// Reordering of the equations (ims_base_calc_order): `lorder` is the
/// permutation and `iorder` its inverse. Returns the minimum degree error
/// flag, 0 on success.
pub fn calc_order(
    iord: i32,
    ia: &[i32],
    ja: &[i32],
    lorder: &mut [i32],
    iorder: &mut [i32],
) -> i32 {
    let neq = lorder.len();
    for n in 0..neq {
        lorder[n] = 0;
        iorder[n] = 0;
    }
    let mut iflag = 0;
    match iord {
        IORD_RCM => genrcm(ia, ja, lorder),
        IORD_MD => iflag = odrv(ia, ja, lorder),
        _ => {}
    }
    // a failed minimum degree order leaves zeros, which have no inverse
    if iflag == 0 {
        for n in 0..neq {
            iorder[(lorder[n] - 1) as usize] = n as i32 + 1;
        }
    }
    iflag
}

/// Whether a and b differ by no more than DSAME relative to the larger
/// (MathUtil is_close with its defaults).
pub fn is_close(a: f64, b: f64) -> bool {
    a == b || (a - b).abs() <= (DSAME * a.abs().max(b.abs())).max(DZERO)
}

/// Convergence test of an inner iteration (ims_base_testcnvg): `icnvg` is
/// set to 1 when converged, or -1 when converged for this outer iteration
/// only.
#[allow(clippy::too_many_arguments)]
pub fn testcnvg(
    icnvgopt: i32,
    icnvg: &mut i32,
    iiter: i32,
    dvmax: f64,
    rmax: f64,
    rmax0: f64,
    epfact: f64,
    dvclose: f64,
    rclose: f64,
) {
    match icnvgopt {
        0 => {
            if dvmax.abs() <= dvclose && rmax.abs() <= rclose {
                *icnvg = 1;
            }
        }
        1 => {
            if dvmax.abs() <= dvclose && rmax.abs() <= rclose {
                *icnvg = if iiter == 1 { 1 } else { -1 };
            }
        }
        2 => {
            if dvmax.abs() <= dvclose || rmax <= rclose {
                *icnvg = 1;
            } else if rmax <= rmax0 * epfact {
                *icnvg = -1;
            }
        }
        3 => {
            if dvmax.abs() <= dvclose {
                *icnvg = 1;
            } else if rmax <= rmax0 * rclose {
                *icnvg = -1;
            }
        }
        4 => {
            if dvmax.abs() <= dvclose && rmax <= rclose {
                *icnvg = 1;
            } else if rmax <= rmax0 * epfact {
                *icnvg = -1;
            }
        }
        _ => {}
    }
}

/// Preconditioner of a solve.
pub enum Preconditioner<'a> {
    /// ILU0 or MILU0 factors
    Ilu0(Csr<'a>),
    /// ILUT or MILUT factors in modified sparse row format
    Ilut {
        alu: &'a [f64],
        jlu: &'a [i32],
        ju: &'a [i32],
    },
    /// none: z is left as it is, as in the Fortran
    None,
}

/// Convergence options of a solve.
pub struct Closure<'a> {
    pub icnvgopt: i32,
    pub north: i32,
    pub iscl: i32,
    pub rscale: &'a [f64],
    pub hscale: &'a [f64],
    pub dvclose: f64,
    pub rclose: f64,
    pub l2norm0: f64,
    pub epfact: f64,
}

/// Convergence summary of the solution (ConvergenceSummaryType): the
/// largest change and residual in each model, and, when `nconv` > 1, their
/// history per inner iteration. History arrays are model by iteration,
/// column first, with `ldconv` rows.
pub struct Summary<'a> {
    pub iter_cnt: i32,
    pub nconv: i32,
    pub convmodstart: &'a [i32],
    pub locdv: &'a mut [i32],
    pub dvmax: &'a mut [f64],
    pub locr: &'a mut [i32],
    pub rmax: &'a mut [f64],
    pub itinner: &'a mut [i32],
    pub ldconv: usize,
    pub convlocdv: &'a mut [i32],
    pub convdvmax: &'a mut [f64],
    pub convlocr: &'a mut [i32],
    pub convrmax: &'a mut [f64],
    /// alpha and omega of each inner iteration, for the Fortran to write as
    /// text; omega only for BiCGSTAB
    pub alpha: &'a mut [f64],
    pub omega: &'a mut [f64],
}

/// Work vectors of the conjugate gradient solve.
pub struct CgWork<'a> {
    pub d: &'a mut [f64],
    pub p: &'a mut [f64],
    pub q: &'a mut [f64],
    pub z: &'a mut [f64],
}

/// Preconditioned conjugate gradient solve of A x = b (ims_base_cg).
/// `d` holds the residual on entry. Returns the number of inner iterations;
/// `icnvg` is 1 when converged.
#[allow(clippy::too_many_arguments)]
pub fn cg(
    icnvg: &mut i32,
    itmax: i32,
    a: &Csr,
    pc: &Preconditioner,
    cl: &Closure,
    x: &mut [f64],
    b: &[f64],
    w: CgWork,
    s: &mut Summary,
) -> i32 {
    let neq = x.len();
    let nmod = s.locdv.len();
    let mut rho0 = DZERO;
    let mut innerit = 0;
    for iiter in 1..=itmax {
        innerit += 1;
        s.iter_cnt += 1;
        precondition(pc, w.d, w.z);
        let rho = ddot(w.d, w.z);
        if iiter == 1 {
            w.p.copy_from_slice(w.z);
        } else {
            let beta = rho / rho0;
            for n in 0..neq {
                w.p[n] = w.z[n] + beta * w.p[n];
            }
        }
        amux(a, w.p, w.q);
        let mut denominator = ddot(w.p, w.q);
        denominator += DPREC.copysign(denominator);
        let alpha = rho / denominator;

        // update x and the residual; find the largest change and residual
        let mut deltax = DZERO;
        let mut rmax = DZERO;
        let mut l2norm = DZERO;
        for im in 0..nmod {
            s.locdv[im] = 0;
            s.dvmax[im] = DZERO;
            s.locr[im] = 0;
            s.rmax[im] = DZERO;
        }
        let mut im = 0;
        let mut im1 = s.convmodstart[1];
        for n in 0..neq {
            // convmodstart holds the 1-based first equation of each model
            if (n + 1) as i32 == im1 {
                im += 1;
                im1 = s.convmodstart[im + 1];
            }
            let mut tv = alpha * w.p[n];
            x[n] += tv;
            if cl.iscl != 0 {
                tv *= cl.hscale[n];
            }
            if tv.abs() > deltax.abs() {
                deltax = tv;
            }
            if tv.abs() > s.dvmax[im].abs() {
                s.dvmax[im] = tv;
                s.locdv[im] = (n + 1) as i32;
            }
            let mut tv = w.d[n];
            tv -= alpha * w.q[n];
            w.d[n] = tv;
            if cl.iscl != 0 {
                tv *= cl.rscale[n];
            }
            if tv.abs() > rmax.abs() {
                rmax = tv;
            }
            if tv.abs() > s.rmax[im].abs() {
                s.rmax[im] = tv;
                s.locr[im] = (n + 1) as i32;
            }
            l2norm += tv * tv;
        }
        l2norm = l2norm.sqrt();

        // history of this inner iteration
        if s.nconv > 1 {
            let k = (s.iter_cnt - 1) as usize;
            s.alpha[k] = alpha;
            s.itinner[k] = iiter;
            for im in 0..nmod {
                let at = im + k * s.ldconv;
                s.convlocdv[at] = s.locdv[im];
                s.convlocr[at] = s.locr[im];
                s.convdvmax[at] = s.dvmax[im];
                s.convrmax[at] = s.rmax[im];
            }
        }

        let rcnvg = if matches!(cl.icnvgopt, 2..=4) {
            l2norm
        } else {
            rmax
        };
        testcnvg(
            cl.icnvgopt,
            icnvg,
            innerit,
            deltax,
            rcnvg,
            cl.l2norm0,
            cl.epfact,
            cl.dvclose,
            cl.rclose,
        );
        if rcnvg == DZERO {
            *icnvg = 1;
        }
        if *icnvg != 0 || is_close(rho, rho0) {
            break;
        }
        // recompute the residual every north iterations
        if cl.north > 0 && (iiter + 1) % cl.north == 0 {
            residual(a, x, b, w.d);
        }
        if rho == DZERO {
            break;
        }
        rho0 = rho;
    }
    if *icnvg < 0 {
        *icnvg = 0;
    }
    innerit
}

/// Work vectors of the BiCGSTAB solve.
pub struct BcgsWork<'a> {
    pub d: &'a mut [f64],
    pub p: &'a mut [f64],
    pub q: &'a mut [f64],
    pub t: &'a mut [f64],
    pub v: &'a mut [f64],
    pub dhat: &'a mut [f64],
    pub phat: &'a mut [f64],
    pub qhat: &'a mut [f64],
}

/// Apply the preconditioner: z = M^-1 r.
fn precondition(pc: &Preconditioner, r: &[f64], z: &mut [f64]) {
    match pc {
        Preconditioner::Ilu0(m) => ilu0a(m, r, z),
        Preconditioner::Ilut { alu, jlu, ju } => lusol(r, z, alu, jlu, ju),
        Preconditioner::None => {}
    }
}

/// Preconditioned biconjugate gradient stabilized solve of A x = b
/// (ims_base_bcgs). `d` holds the residual on entry. Returns the number of
/// inner iterations; `icnvg` is 1 when converged.
#[allow(clippy::too_many_arguments)]
pub fn bcgs(
    icnvg: &mut i32,
    itmax: i32,
    a: &Csr,
    pc: &Preconditioner,
    cl: &Closure,
    x: &mut [f64],
    b: &[f64],
    w: BcgsWork,
    s: &mut Summary,
) -> i32 {
    let neq = x.len();
    let nmod = s.locdv.len();
    let mut alpha0 = DZERO;
    let mut rho0 = DZERO;
    let mut omega0 = DZERO;
    let mut innerit = 0;

    // keep the initial residual
    w.dhat.copy_from_slice(w.d);

    for iiter in 1..=itmax {
        innerit += 1;
        s.iter_cnt += 1;
        let rho = ddot(w.dhat, w.d);

        // search direction
        if iiter == 1 {
            w.p.copy_from_slice(w.d);
        } else {
            let beta = (rho / rho0) * (alpha0 / omega0);
            for n in 0..neq {
                w.p[n] = w.d[n] + beta * (w.p[n] - omega0 * w.v[n]);
            }
        }
        precondition(pc, w.p, w.phat);
        amux(a, w.phat, w.v);
        let mut denominator = ddot(w.dhat, w.v);
        denominator += DPREC.copysign(denominator);
        let alpha = rho / denominator;
        for n in 0..neq {
            w.q[n] = w.d[n] - alpha * w.v[n];
        }

        // stabilizing step
        precondition(pc, w.q, w.qhat);
        amux(a, w.qhat, w.t);
        let numerator = ddot(w.t, w.q);
        let mut denominator = ddot(w.t, w.t);
        denominator += DPREC.copysign(denominator);
        let omega = numerator / denominator;

        // update x and the residual; find the largest change and residual
        let mut deltax = DZERO;
        let mut rmax = DZERO;
        let mut l2norm = DZERO;
        for im in 0..nmod {
            s.dvmax[im] = DZERO;
            s.rmax[im] = DZERO;
        }
        let mut im = 0;
        let mut im1 = s.convmodstart[1];
        for n in 0..neq {
            // convmodstart holds the 1-based first equation of each model
            if (n + 1) as i32 == im1 {
                im += 1;
                im1 = s.convmodstart[im + 1];
            }
            let mut tv = alpha * w.phat[n] + omega * w.qhat[n];
            x[n] += tv;
            if cl.iscl != 0 {
                tv *= cl.hscale[n];
            }
            if tv.abs() > deltax.abs() {
                deltax = tv;
            }
            if tv.abs() > s.dvmax[im].abs() {
                s.dvmax[im] = tv;
                s.locdv[im] = (n + 1) as i32;
            }
            let mut tv = w.q[n] - omega * w.t[n];
            w.d[n] = tv;
            if cl.iscl != 0 {
                tv *= cl.rscale[n];
            }
            if tv.abs() > rmax.abs() {
                rmax = tv;
            }
            if tv.abs() > s.rmax[im].abs() {
                s.rmax[im] = tv;
                s.locr[im] = (n + 1) as i32;
            }
            l2norm += tv * tv;
        }
        l2norm = l2norm.sqrt();

        // history of this inner iteration
        if s.nconv > 1 {
            let k = (s.iter_cnt - 1) as usize;
            s.alpha[k] = alpha;
            s.omega[k] = omega;
            s.itinner[k] = iiter;
            for im in 0..nmod {
                let at = im + k * s.ldconv;
                s.convdvmax[at] = s.dvmax[im];
                s.convlocdv[at] = s.locdv[im];
                s.convrmax[at] = s.rmax[im];
                s.convlocr[at] = s.locr[im];
            }
        }

        let rcnvg = if matches!(cl.icnvgopt, 2..=4) {
            l2norm
        } else {
            rmax
        };
        testcnvg(
            cl.icnvgopt,
            icnvg,
            innerit,
            deltax,
            rcnvg,
            cl.l2norm0,
            cl.epfact,
            cl.dvclose,
            cl.rclose,
        );
        if rcnvg == DZERO {
            *icnvg = 1;
        }
        if *icnvg != 0 || is_close(rho, rho0) || is_close(alpha, alpha0) || is_close(omega, omega0)
        {
            break;
        }
        // recompute the residual every north iterations
        if cl.north > 0 && (iiter + 1) % cl.north == 0 {
            residual(a, x, b, w.d);
        }
        if rho * omega == DZERO {
            break;
        }
        rho0 = rho;
        alpha0 = alpha;
        omega0 = omega;
    }
    if *icnvg < 0 {
        *icnvg = 0;
    }
    innerit
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 2 x 2 system [[4, 1], [1, 3]].
    fn matrix() -> (Vec<i32>, Vec<i32>, Vec<f64>) {
        (vec![1, 3, 5], vec![1, 2, 2, 1], vec![4.0, 1.0, 3.0, 1.0])
    }

    #[test]
    fn matrix_vector_product_and_residual() {
        let (ia, ja, a) = matrix();
        let m = Csr {
            ia: &ia,
            ja: &ja,
            a: &a,
        };
        let mut y = [0.0; 2];
        amux(&m, &[1.0, 2.0], &mut y);
        assert_eq!(y, [6.0, 7.0]);
        let mut d = [0.0; 2];
        residual(&m, &[1.0, 2.0], &[6.0, 8.0], &mut d);
        assert_eq!(d, [0.0, 1.0]);
    }

    #[test]
    fn ilu0_structure_holds_sorted_off_diagonals() {
        let (ia, ja, _) = matrix();
        let (mut iapc, mut japc) = ([0; 3], [0; 4]);
        pccrs(&ia, &ja, &mut iapc, &mut japc);
        // row 1 has an upper entry at 3; row 2 none, so it points past its row
        assert_eq!(iapc, [3, 4, 5]);
        assert_eq!(japc, [3, 5, 2, 1]);
        assert_eq!(pcdims(&ia, 0, IPC_ILU0), (2, 4, 1, 1, 1));
        assert_eq!(pcdims(&ia, 0, IPC_ILUT), (2, 4, 4, 4, 3));
    }

    #[test]
    fn scaled_norm() {
        assert_eq!(dnrm2(&[3.0, 4.0]), 5.0);
        assert_eq!(dnrm2(&[-2.0]), 2.0);
        assert_eq!(dnrm2(&[]), 0.0);
    }

    #[test]
    fn cg_solves_a_one_cell_system_in_one_iteration() {
        // 2 x = 4; with no preconditioner z keeps the initial residual 4
        let m = Csr {
            ia: &[1, 2],
            ja: &[1],
            a: &[2.0],
        };
        let b = [4.0];
        let mut x = [0.0];
        let (mut d, mut p, mut q, mut z) = ([4.0], [0.0], [0.0], [4.0]);
        let cl = Closure {
            icnvgopt: 0,
            north: 0,
            iscl: 0,
            rscale: &[],
            hscale: &[],
            dvclose: 1.0e-12,
            rclose: 1.0e-12,
            l2norm0: 4.0,
            epfact: 1.0,
        };
        let (mut locdv, mut dvmax, mut locr, mut rmax) = ([0], [0.0], [0], [0.0]);
        let mut s = Summary {
            iter_cnt: 0,
            nconv: 1,
            convmodstart: &[1, 2],
            locdv: &mut locdv,
            dvmax: &mut dvmax,
            locr: &mut locr,
            rmax: &mut rmax,
            itinner: &mut [],
            ldconv: 1,
            convlocdv: &mut [],
            convdvmax: &mut [],
            convlocr: &mut [],
            convrmax: &mut [],
            alpha: &mut [],
            omega: &mut [],
        };
        let w = CgWork {
            d: &mut d,
            p: &mut p,
            q: &mut q,
            z: &mut z,
        };
        let mut icnvg = 0;
        let innerit = cg(
            &mut icnvg,
            10,
            &m,
            &Preconditioner::None,
            &cl,
            &mut x,
            &b,
            w,
            &mut s,
        );
        assert_eq!((innerit, icnvg), (1, 1));
        assert!((x[0] - 2.0).abs() < 1.0e-12);
        assert_eq!((s.locdv[0], s.iter_cnt), (1, 1));
    }

    #[test]
    fn bcgs_solves_a_one_cell_system_in_one_iteration() {
        // 2 x = 4 with an exact ILU0 preconditioner (inverse diagonal 1/2)
        let m = Csr {
            ia: &[1, 2],
            ja: &[1],
            a: &[2.0],
        };
        let pc = Preconditioner::Ilu0(Csr {
            ia: &[3, 3],
            ja: &[3, 0],
            a: &[0.5, 0.0],
        });
        let b = [4.0];
        let mut x = [0.0];
        let mut d = [4.0];
        let (mut p, mut q, mut t, mut v) = ([0.0], [0.0], [0.0], [0.0]);
        let (mut dhat, mut phat, mut qhat) = ([0.0], [0.0], [0.0]);
        let cl = Closure {
            icnvgopt: 0,
            north: 0,
            iscl: 0,
            rscale: &[],
            hscale: &[],
            dvclose: 1.0e-12,
            rclose: 1.0e-12,
            l2norm0: 4.0,
            epfact: 1.0,
        };
        let (mut locdv, mut dvmax, mut locr, mut rmax) = ([0], [0.0], [0], [0.0]);
        let mut s = Summary {
            iter_cnt: 0,
            nconv: 1,
            convmodstart: &[1, 2],
            locdv: &mut locdv,
            dvmax: &mut dvmax,
            locr: &mut locr,
            rmax: &mut rmax,
            itinner: &mut [],
            ldconv: 1,
            convlocdv: &mut [],
            convdvmax: &mut [],
            convlocr: &mut [],
            convrmax: &mut [],
            alpha: &mut [],
            omega: &mut [],
        };
        let w = BcgsWork {
            d: &mut d,
            p: &mut p,
            q: &mut q,
            t: &mut t,
            v: &mut v,
            dhat: &mut dhat,
            phat: &mut phat,
            qhat: &mut qhat,
        };
        let mut icnvg = 0;
        let innerit = bcgs(&mut icnvg, 10, &m, &pc, &cl, &mut x, &b, w, &mut s);
        assert_eq!((innerit, icnvg), (1, 1));
        assert!((x[0] - 2.0).abs() < 1.0e-12);
        assert_eq!((s.locdv[0], s.iter_cnt), (1, 1));
    }

    /// Newton matrix of a wetting front on a 3 x 3 grid, an M-matrix whose
    /// rows just ahead of the front have negative row sums (the upstream
    /// TestImsLinear setup_wetting_front).
    fn wetting_front() -> (Vec<i32>, Vec<i32>, Vec<f64>) {
        const NF: usize = 3;
        let h: [f64; 9] = [0.0, 0.0, -1.0, -1.0, -1.0, -2.0, -2.0, -2.0, -3.0];
        let kr = [
            1.0, 1.0, 1.0e-2, 1.0e-2, 1.0e-2, 1.0e-2, 1.0e-2, 1.0e-2, 1.0e-2,
        ];
        let dkr = [1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let (mut ia, mut ja, mut a) = (Vec::new(), Vec::new(), Vec::new());
        for n in 0..NF * NF {
            ia.push(ja.len() as i32 + 1);
            let idiag = a.len();
            ja.push(n as i32 + 1);
            a.push(1.0e-3);
            for m in 0..NF * NF {
                let adjacent = m.abs_diff(n) == NF || (m.abs_diff(n) == 1 && m / NF == n / NF);
                if m == n || !adjacent {
                    continue;
                }
                let nup = if h[n] > h[m] { n } else { m };
                ja.push(m as i32 + 1);
                a.push(-kr[nup]);
                a[idiag] += kr[nup];
                let k = a.len() - 1;
                if nup == n {
                    a[idiag] += dkr[n] * (h[n] - h[m]).abs();
                } else {
                    a[k] -= dkr[m] * (h[n] - h[m]).abs();
                }
            }
        }
        ia.push(ja.len() as i32 + 1);
        (ia, ja, a)
    }

    #[test]
    fn relaxed_factorization_that_breaks_down_is_redone_without_relaxation() {
        let (ia, ja, a) = wetting_front();
        let (neq, nja) = (ia.len() - 1, ja.len());
        let m = Csr {
            ia: &ia,
            ja: &ja,
            a: &a,
        };
        let (mut iapc, mut japc) = (vec![0; neq + 1], vec![0; nja]);
        pccrs(&ia, &ja, &mut iapc, &mut japc);
        let (mut iw, mut w) = (vec![0; neq], vec![0.0; neq]);
        let mut apc_ilu0 = vec![0.0; nja];
        let mut ipcflag = 0;
        pcilu0(
            &m,
            &iapc,
            &japc,
            &mut apc_ilu0,
            &mut iw,
            &mut w,
            0.97,
            &mut ipcflag,
            0.0,
        );
        assert_eq!(ipcflag, 1);
        ipcflag = 0;
        pcilu0(
            &m,
            &iapc,
            &japc,
            &mut apc_ilu0,
            &mut iw,
            &mut w,
            0.0,
            &mut ipcflag,
            0.0,
        );
        assert_eq!(ipcflag, 0);
        let mut apc = vec![0.0; nja];
        let f = PcFactors {
            apc: &mut apc,
            iapc: &iapc,
            japc: &japc,
            iw: &mut iw,
            w: &mut w,
            jlu: &mut [0],
            jw: &mut [0],
            wlu: &mut [0.0],
        };
        assert_eq!(pcu(IPC_MILU0, 0.97, 0, 0.0, &m, f), (0, 0));
        assert_eq!(apc, apc_ilu0);
    }
}
