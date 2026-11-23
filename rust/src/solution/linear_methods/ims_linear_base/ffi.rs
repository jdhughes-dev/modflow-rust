//! C entry point for the IMS conjugate gradient solver.
//!
//! # Safety
//! Vectors hold `neq` values; `ia` `neq + 1`, `ja` and `a` `nja`. The
//! preconditioner arrays are those of IMS for `ipc`. Scaling arrays are null
//! unless `iscl` is set, and the history arrays null unless `nconv` > 1.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::{
    CgWork, Closure, Csr, IPC_ILU0, IPC_ILUT, IPC_MILU0, IPC_MILUT, Preconditioner, Summary, cg,
};

/// Sizes, options, matrices, and convergence summary, as the Fortran passes
/// them.
#[repr(C)]
pub struct CgArgs {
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

/// Conjugate gradient solve; return the number of inner iterations.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn ims_rs_cg(
    args: *const CgArgs,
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
        let nja = g.nja.max(0) as usize;
        let niapc = g.niapc.max(0) as usize;
        let njapc = g.njapc.max(0) as usize;
        let nmod = g.convnmod.max(0) as usize;
        let nhist = nmod * g.nconv.max(0) as usize;
        let a = Csr {
            ia: from_raw_parts(g.ia, neq + 1),
            ja: from_raw_parts(g.ja, nja),
            a: from_raw_parts(g.a, nja),
        };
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
        let cl = Closure {
            icnvgopt: g.icnvgopt,
            north: g.north,
            iscl: g.iscl,
            rscale: values(g.rscale, neq),
            hscale: values(g.hscale, neq),
            dvclose: g.dvclose,
            rclose: g.rclose,
            l2norm0: g.l2norm0,
            epfact: g.epfact,
        };
        let mut s = Summary {
            iter_cnt: *iter_cnt,
            nconv: g.nconv,
            convmodstart: from_raw_parts(g.convmodstart, nmod + 1),
            locdv: from_raw_parts_mut(g.locdv, nmod),
            dvmax: from_raw_parts_mut(g.dvmax, nmod),
            locr: from_raw_parts_mut(g.locr, nmod),
            rmax: from_raw_parts_mut(g.rmax, nmod),
            itinner: values_mut(g.itinner, g.nconv.max(0) as usize),
            ldconv: nmod,
            convlocdv: values_mut(g.convlocdv, nhist),
            convdvmax: values_mut(g.convdvmax, nhist),
            convlocr: values_mut(g.convlocr, nhist),
            convrmax: values_mut(g.convrmax, nhist),
            alpha: values_mut(g.alpha, g.nconv.max(0) as usize),
        };
        let w = CgWork {
            d: from_raw_parts_mut(d, neq),
            p: from_raw_parts_mut(p, neq),
            q: from_raw_parts_mut(q, neq),
            z: from_raw_parts_mut(z, neq),
        };
        let innerit = cg(
            &mut *icnvg,
            g.itmax,
            &a,
            &pc,
            &cl,
            from_raw_parts_mut(x, neq),
            from_raw_parts(b, neq),
            w,
            &mut s,
        );
        *iter_cnt = s.iter_cnt;
        innerit
    }
}
