//! C entry points for the IMS conjugate gradient and BiCGSTAB solvers and
//! the preconditioner factorization.
//!
//! # Safety
//! Vectors hold `neq` values; `ia` `neq + 1`, `ja` and `a` `nja`. The
//! preconditioner arrays are those of IMS for `ipc`. Scaling arrays are null
//! unless `iscl` is set, and the history arrays null unless `nconv` > 1;
//! `omega` is null for the conjugate gradient solve.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::{
    BcgsWork, CgWork, Closure, Csr, IPC_ILU0, IPC_ILUT, IPC_MILU0, IPC_MILUT, PcFactors,
    Preconditioner, Summary, bcgs, cg, pcu,
};

/// Sizes, options, matrices, and convergence summary, as the Fortran passes
/// them.
#[repr(C)]
pub struct LinearArgs {
    neq: i32,
    nja: i32,
    niapc: i32,
    njapc: i32,
    njlu: i32,
    ipc: i32,
    icnvgopt: i32,
    north: i32,
    iscl: i32,
    itmax: i32,
    nconv: i32,
    convnmod: i32,
    dvclose: f64,
    rclose: f64,
    l2norm0: f64,
    epfact: f64,
    rscale: *const f64,
    hscale: *const f64,
    ia: *const i32,
    ja: *const i32,
    a: *const f64,
    iapc: *const i32,
    japc: *const i32,
    apc: *const f64,
    jlu: *const i32,
    iw: *const i32,
    convmodstart: *const i32,
    locdv: *mut i32,
    dvmax: *mut f64,
    locr: *mut i32,
    rmax: *mut f64,
    itinner: *mut i32,
    convlocdv: *mut i32,
    convdvmax: *mut f64,
    convlocr: *mut i32,
    convrmax: *mut f64,
    alpha: *mut f64,
    omega: *mut f64,
}

/// `n` values at `p`, or none when `p` is null.
unsafe fn values<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if p.is_null() {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

/// `n` mutable values at `p`, or none when `p` is null.
unsafe fn values_mut<'a, T>(p: *mut T, n: usize) -> &'a mut [T] {
    if p.is_null() {
        &mut []
    } else {
        unsafe { from_raw_parts_mut(p, n) }
    }
}

/// Matrix, preconditioner, closure, and summary of a solve.
struct Problem<'a> {
    a: Csr<'a>,
    pc: Preconditioner<'a>,
    cl: Closure<'a>,
    s: Summary<'a>,
}

unsafe fn problem(g: &LinearArgs, iter_cnt: i32) -> Problem<'_> {
    let neq = g.neq.max(0) as usize;
    let nja = g.nja.max(0) as usize;
    let niapc = g.niapc.max(0) as usize;
    let njapc = g.njapc.max(0) as usize;
    let nconv = g.nconv.max(0) as usize;
    let nmod = g.convnmod.max(0) as usize;
    let nhist = nmod * nconv;
    unsafe {
        let pc = match g.ipc {
            IPC_ILU0 | IPC_MILU0 => Preconditioner::Ilu0(Csr {
                ia: from_raw_parts(g.iapc, niapc + 1),
                ja: from_raw_parts(g.japc, njapc),
                a: from_raw_parts(g.apc, njapc),
            }),
            IPC_ILUT | IPC_MILUT => Preconditioner::Ilut {
                alu: from_raw_parts(g.apc, njapc),
                jlu: from_raw_parts(g.jlu, g.njlu.max(0) as usize),
                ju: from_raw_parts(g.iw, niapc),
            },
            _ => Preconditioner::None,
        };
        Problem {
            a: Csr {
                ia: from_raw_parts(g.ia, neq + 1),
                ja: from_raw_parts(g.ja, nja),
                a: from_raw_parts(g.a, nja),
            },
            pc,
            cl: Closure {
                icnvgopt: g.icnvgopt,
                north: g.north,
                iscl: g.iscl,
                rscale: values(g.rscale, neq),
                hscale: values(g.hscale, neq),
                dvclose: g.dvclose,
                rclose: g.rclose,
                l2norm0: g.l2norm0,
                epfact: g.epfact,
            },
            s: Summary {
                iter_cnt,
                nconv: g.nconv,
                convmodstart: from_raw_parts(g.convmodstart, nmod + 1),
                locdv: from_raw_parts_mut(g.locdv, nmod),
                dvmax: from_raw_parts_mut(g.dvmax, nmod),
                locr: from_raw_parts_mut(g.locr, nmod),
                rmax: from_raw_parts_mut(g.rmax, nmod),
                itinner: values_mut(g.itinner, nconv),
                ldconv: nmod,
                convlocdv: values_mut(g.convlocdv, nhist),
                convdvmax: values_mut(g.convdvmax, nhist),
                convlocr: values_mut(g.convlocr, nhist),
                convrmax: values_mut(g.convrmax, nhist),
                alpha: values_mut(g.alpha, nconv),
                omega: values_mut(g.omega, nconv),
            },
        }
    }
}

/// Conjugate gradient solve; return the number of inner iterations.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn ims_rs_cg(
    args: *const LinearArgs,
    icnvg: *mut i32,
    iter_cnt: *mut i32,
    x: *mut f64,
    b: *const f64,
    d: *mut f64,
    p: *mut f64,
    q: *mut f64,
    z: *mut f64,
) -> i32 {
    unsafe {
        let g = &*args;
        let neq = g.neq.max(0) as usize;
        let mut pb = problem(g, *iter_cnt);
        let w = CgWork {
            d: from_raw_parts_mut(d, neq),
            p: from_raw_parts_mut(p, neq),
            q: from_raw_parts_mut(q, neq),
            z: from_raw_parts_mut(z, neq),
        };
        let innerit = cg(
            &mut *icnvg,
            g.itmax,
            &pb.a,
            &pb.pc,
            &pb.cl,
            from_raw_parts_mut(x, neq),
            from_raw_parts(b, neq),
            w,
            &mut pb.s,
        );
        *iter_cnt = pb.s.iter_cnt;
        innerit
    }
}

/// BiCGSTAB solve; return the number of inner iterations.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn ims_rs_bcgs(
    args: *const LinearArgs,
    icnvg: *mut i32,
    iter_cnt: *mut i32,
    x: *mut f64,
    b: *const f64,
    d: *mut f64,
    p: *mut f64,
    q: *mut f64,
    t: *mut f64,
    v: *mut f64,
    dhat: *mut f64,
    phat: *mut f64,
    qhat: *mut f64,
) -> i32 {
    unsafe {
        let g = &*args;
        let neq = g.neq.max(0) as usize;
        let mut pb = problem(g, *iter_cnt);
        let w = BcgsWork {
            d: from_raw_parts_mut(d, neq),
            p: from_raw_parts_mut(p, neq),
            q: from_raw_parts_mut(q, neq),
            t: from_raw_parts_mut(t, neq),
            v: from_raw_parts_mut(v, neq),
            dhat: from_raw_parts_mut(dhat, neq),
            phat: from_raw_parts_mut(phat, neq),
            qhat: from_raw_parts_mut(qhat, neq),
        };
        let innerit = bcgs(
            &mut *icnvg,
            g.itmax,
            &pb.a,
            &pb.pc,
            &pb.cl,
            from_raw_parts_mut(x, neq),
            from_raw_parts(b, neq),
            w,
            &mut pb.s,
        );
        *iter_cnt = pb.s.iter_cnt;
        innerit
    }
}

/// Preconditioner sizes, options, and arrays, as the Fortran passes them.
#[repr(C)]
pub struct PcuArgs {
    neq: i32,
    nja: i32,
    niapc: i32,
    njapc: i32,
    ipc: i32,
    level: i32,
    njlu: i32,
    njw: i32,
    nwlu: i32,
    relax: f64,
    droptol: f64,
    ia: *const i32,
    ja: *const i32,
    a: *const f64,
    apc: *mut f64,
    iapc: *const i32,
    japc: *const i32,
    iw: *mut i32,
    w: *mut f64,
    jlu: *mut i32,
    jw: *mut i32,
    wlu: *mut f64,
}

/// Factor the preconditioner; return the number of retries with a larger
/// diagonal, and the first ILUT error code in `ierr`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ims_rs_pcu(args: *const PcuArgs, ierr: *mut i32) -> i32 {
    unsafe {
        let g = &*args;
        let neq = g.neq.max(0) as usize;
        let nja = g.nja.max(0) as usize;
        let niapc = g.niapc.max(0) as usize;
        let njapc = g.njapc.max(0) as usize;
        let a = Csr {
            ia: from_raw_parts(g.ia, neq + 1),
            ja: from_raw_parts(g.ja, nja),
            a: from_raw_parts(g.a, nja),
        };
        let f = PcFactors {
            apc: from_raw_parts_mut(g.apc, njapc),
            iapc: from_raw_parts(g.iapc, niapc + 1),
            japc: from_raw_parts(g.japc, njapc),
            iw: from_raw_parts_mut(g.iw, niapc),
            w: from_raw_parts_mut(g.w, niapc),
            jlu: from_raw_parts_mut(g.jlu, g.njlu.max(0) as usize),
            jw: from_raw_parts_mut(g.jw, g.njw.max(0) as usize),
            wlu: from_raw_parts_mut(g.wlu, g.nwlu.max(0) as usize),
        };
        let (icount, e) = pcu(g.ipc, g.relax, g.level, g.droptol, &a, f);
        *ierr = e;
        icount
    }
}
