//! C entry points for the IMS conjugate gradient and BiCGSTAB solvers, the
//! preconditioner structure and factorization, the scaling and reordering,
//! and the initial residual.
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
    Preconditioner, Summary, bcgs, calc_order, cg, cnvg_scale, dperm, dvperm, initial_residual,
    pccrs, pcdims, pcu, scale, unscale,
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

/// Reorder the equations; return the minimum degree error flag, 0 on
/// success. `lorder` and `iorder` hold `neq` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ims_rs_calc_order(
    iord: i32,
    neq: i32,
    nja: i32,
    ia: *const i32,
    ja: *const i32,
    lorder: *mut i32,
    iorder: *mut i32,
) -> i32 {
    let neq = neq.max(0) as usize;
    let nja = nja.max(0) as usize;
    unsafe {
        calc_order(
            iord,
            from_raw_parts(ia, neq + 1),
            from_raw_parts(ja, nja),
            from_raw_parts_mut(lorder, neq),
            from_raw_parts_mut(iorder, neq),
        )
    }
}

/// System, scaling, and reordering arrays, as the Fortran passes them. The
/// scaling arrays hold `neq` values when `iscl` is set, and the reordering
/// arrays `neq` (`neq + 1` for `iaro`) and `nja` when `iord` is set.
#[repr(C)]
pub struct ScaleArgs {
    neq: i32,
    nja: i32,
    iscl: i32,
    iord: i32,
    ia: *mut i32,
    ja: *mut i32,
    amat: *mut f64,
    x: *mut f64,
    rhs: *mut f64,
    dscale: *mut f64,
    dscale2: *mut f64,
    rscale: *mut f64,
    hscale: *mut f64,
    lorder: *const i32,
    iorder: *const i32,
    iaro: *mut i32,
    jaro: *mut i32,
    aro: *mut f64,
}

/// Scale the system, permute it into `aro`, `jaro`, and `iaro`, and set
/// the factors that return the residual and head change to model units.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ims_rs_scale_permute(args: *const ScaleArgs) {
    unsafe {
        let g = &*args;
        let neq = g.neq.max(0) as usize;
        let nja = g.nja.max(0) as usize;
        let ia = from_raw_parts(g.ia, neq + 1);
        let ja = from_raw_parts(g.ja, nja);
        let amat = from_raw_parts_mut(g.amat, nja);
        let x = from_raw_parts_mut(g.x, neq);
        let rhs = from_raw_parts_mut(g.rhs, neq);
        if g.iscl != 0 {
            scale(
                g.iscl,
                ia,
                ja,
                amat,
                x,
                rhs,
                from_raw_parts_mut(g.dscale, neq),
                from_raw_parts_mut(g.dscale2, neq),
            );
        }
        if g.iord != 0 {
            let lorder = from_raw_parts(g.lorder, neq);
            let a = Csr { ia, ja, a: &*amat };
            dperm(
                &a,
                lorder,
                from_raw_parts_mut(g.aro, nja),
                from_raw_parts_mut(g.jaro, nja),
                from_raw_parts_mut(g.iaro, neq + 1),
            );
            dvperm(x, lorder);
            dvperm(rhs, lorder);
        }
        if g.iscl != 0 {
            cnvg_scale(
                g.iord,
                from_raw_parts(g.dscale, neq),
                from_raw_parts(g.dscale2, neq),
                values(g.lorder, neq),
                from_raw_parts_mut(g.rscale, neq),
                from_raw_parts_mut(g.hscale, neq),
            );
        }
    }
}

/// Permute the system back from `aro`, `jaro`, and `iaro` into `amat`,
/// `ja`, and `ia`, and unscale it.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ims_rs_unpermute_unscale(args: *const ScaleArgs) {
    unsafe {
        let g = &*args;
        let neq = g.neq.max(0) as usize;
        let nja = g.nja.max(0) as usize;
        let x = from_raw_parts_mut(g.x, neq);
        let rhs = from_raw_parts_mut(g.rhs, neq);
        if g.iord != 0 {
            let iorder = from_raw_parts(g.iorder, neq);
            let a = Csr {
                ia: from_raw_parts(g.iaro, neq + 1),
                ja: from_raw_parts(g.jaro, nja),
                a: from_raw_parts(g.aro, nja),
            };
            dperm(
                &a,
                iorder,
                from_raw_parts_mut(g.amat, nja),
                from_raw_parts_mut(g.ja, nja),
                from_raw_parts_mut(g.ia, neq + 1),
            );
            dvperm(x, iorder);
            dvperm(rhs, iorder);
        }
        if g.iscl != 0 {
            unscale(
                from_raw_parts(g.ia, neq + 1),
                from_raw_parts(g.ja, nja),
                from_raw_parts_mut(g.amat, nja),
                x,
                rhs,
                from_raw_parts(g.dscale, neq),
                from_raw_parts(g.dscale2, neq),
            );
        }
    }
}

/// Sizes of the preconditioner arrays for `ipc`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn ims_rs_pcdims(
    neq: i32,
    ia: *const i32,
    level: i32,
    ipc: i32,
    niapc: *mut i32,
    njapc: *mut i32,
    njlu: *mut i32,
    njw: *mut i32,
    nwlu: *mut i32,
) {
    unsafe {
        let ia = from_raw_parts(ia, neq.max(0) as usize + 1);
        (*niapc, *njapc, *njlu, *njw, *nwlu) = pcdims(ia, level, ipc);
    }
}

/// Structure of the ILU0 and MILU0 preconditioner; `iapc` holds `neq + 1`
/// values and `japc` `nja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ims_rs_pccrs(
    neq: i32,
    nja: i32,
    ia: *const i32,
    ja: *const i32,
    iapc: *mut i32,
    japc: *mut i32,
) {
    let neq = neq.max(0) as usize;
    let nja = nja.max(0) as usize;
    unsafe {
        pccrs(
            from_raw_parts(ia, neq + 1),
            from_raw_parts(ja, nja),
            from_raw_parts_mut(iapc, neq + 1),
            from_raw_parts_mut(japc, nja),
        );
    }
}

/// Residual d = b - A x at the start of a solve; return its L2 norm, in
/// model units when `iscl` is set (`rscale` is then `neq` values).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn ims_rs_initial_residual(
    neq: i32,
    nja: i32,
    ia: *const i32,
    ja: *const i32,
    a: *const f64,
    x: *const f64,
    b: *const f64,
    d: *mut f64,
    iscl: i32,
    rscale: *const f64,
) -> f64 {
    let neq = neq.max(0) as usize;
    let nja = nja.max(0) as usize;
    unsafe {
        let m = Csr {
            ia: from_raw_parts(ia, neq + 1),
            ja: from_raw_parts(ja, nja),
            a: from_raw_parts(a, nja),
        };
        let rscale = if iscl != 0 {
            from_raw_parts(rscale, neq)
        } else {
            &[]
        };
        initial_residual(
            &m,
            from_raw_parts(x, neq),
            from_raw_parts(b, neq),
            from_raw_parts_mut(d, neq),
            iscl,
            rscale,
        )
    }
}
