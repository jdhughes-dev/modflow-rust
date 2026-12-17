//! C entry points for the nonlinear iteration kernels of a numerical
//! solution.
//!
//! # Safety
//! `active`, `x`, `xtemp`, `rhs`, `dx`, and `v` hold `neq` values. The
//! delta-bar-delta arrays hold `neq` values when `nonmeth` is 3, and may be
//! empty otherwise.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::stages;
use super::{
    Backtracking, UR_DBD, UnderRelax, apply_backtracking, backtracking_flag, calcdx, dvscale,
    dvunscale, dxmax, has_converged, maxval, nur_has_converged, outer_csv_source, underrelax,
};

/// `n` mutable values at `p`, or none when `n` is 0, since an empty
/// Fortran array may have any address.
unsafe fn values_mut<'a>(p: *mut f64, n: usize) -> &'a mut [f64] {
    if n == 0 {
        &mut []
    } else {
        unsafe { from_raw_parts_mut(p, n) }
    }
}

/// Under-relaxation settings and state, as the Fortran passes them.
#[repr(C)]
pub struct UnderRelaxArgs {
    nonmeth: i32,
    gamma: f64,
    theta: f64,
    akappa: f64,
    amomentum: f64,
    bigch: *mut f64,
    bigchold: *mut f64,
    relaxold: *mut f64,
    dxold: *mut f64,
    wsave: *mut f64,
    hchold: *mut f64,
    deold: *mut f64,
}

/// Under-relax the change from `xtemp` to `x`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn sln_rs_underrelax(
    args: *const UnderRelaxArgs,
    kiter: i32,
    bigch: f64,
    neq: i32,
    active: *const i32,
    x: *mut f64,
    xtemp: *const f64,
) {
    let neq = neq.max(0) as usize;
    unsafe {
        let g = &*args;
        let ndbd = if g.nonmeth == UR_DBD { neq } else { 0 };
        let mut ur = UnderRelax {
            nonmeth: g.nonmeth,
            gamma: g.gamma,
            theta: g.theta,
            akappa: g.akappa,
            amomentum: g.amomentum,
            bigch: &mut *g.bigch,
            bigchold: &mut *g.bigchold,
            relaxold: &mut *g.relaxold,
            dxold: from_raw_parts_mut(g.dxold, neq),
            wsave: values_mut(g.wsave, ndbd),
            hchold: values_mut(g.hchold, ndbd),
            deold: values_mut(g.deold, ndbd),
        };
        underrelax(
            &mut ur,
            kiter,
            bigch,
            from_raw_parts(active, neq),
            from_raw_parts_mut(x, neq),
            from_raw_parts(xtemp, neq),
        );
    }
}

/// Largest change from `xtemp` to `x` into `hncg`, and its node into
/// `lrch`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_get_dxmax(
    neq: i32,
    active: *const i32,
    x: *const f64,
    xtemp: *const f64,
    hncg: *mut f64,
    lrch: *mut i32,
) {
    let neq = neq.max(0) as usize;
    unsafe {
        (*hncg, *lrch) = dxmax(
            from_raw_parts(active, neq),
            from_raw_parts(x, neq),
            from_raw_parts(xtemp, neq),
        );
    }
}

/// Change from `xtemp` to `x` into `dx`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_calcdx(
    neq: i32,
    active: *const i32,
    x: *const f64,
    xtemp: *const f64,
    dx: *mut f64,
) {
    let neq = neq.max(0) as usize;
    unsafe {
        calcdx(
            from_raw_parts(active, neq),
            from_raw_parts(x, neq),
            from_raw_parts(xtemp, neq),
            from_raw_parts_mut(dx, neq),
        );
    }
}

/// Value of largest magnitude in `v`; `neq` is at least 1.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_maxval(neq: i32, v: *const f64) -> f64 {
    unsafe { maxval(from_raw_parts(v, neq.max(1) as usize)) }
}

/// Backtracking flag: 1 to backtrack, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_backtracking_flag(
    neq: i32,
    active: *const i32,
    x: *const f64,
    xtemp: *const f64,
    breduc: f64,
    dvclose: f64,
) -> i32 {
    let neq = neq.max(0) as usize;
    unsafe {
        backtracking_flag(
            from_raw_parts(active, neq),
            from_raw_parts(x, neq),
            from_raw_parts(xtemp, neq),
            breduc,
            dvclose,
        )
    }
}

/// Reduce the change from `xtemp` to `x` by `breduc`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_apply_backtracking(
    neq: i32,
    active: *const i32,
    x: *mut f64,
    xtemp: *const f64,
    breduc: f64,
) {
    let neq = neq.max(0) as usize;
    unsafe {
        apply_backtracking(
            from_raw_parts(active, neq),
            from_raw_parts_mut(x, neq),
            from_raw_parts(xtemp, neq),
            breduc,
        );
    }
}

/// Scale (`iopt` 0) or unscale `x` and `rhs` by `dscale`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_dvscale(
    iopt: i32,
    neq: i32,
    dscale: *mut f64,
    x: *mut f64,
    rhs: *mut f64,
) {
    let neq = neq.max(0) as usize;
    unsafe {
        let x = from_raw_parts_mut(x, neq);
        let rhs = from_raw_parts_mut(rhs, neq);
        if iopt == 0 {
            dvscale(&mut *dscale, x, rhs);
        } else {
            dvunscale(*dscale, x, rhs);
        }
    }
}

/// Record the residual before backtracking; 1 to backtrack, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_bt_begin(b: *mut Backtracking, kiter: i32, res: f64) -> i32 {
    unsafe { (*b).begin(kiter, res) as i32 }
}

/// 1 to compute the residual of the reduced change, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_bt_reduced(b: *mut Backtracking, btflag: i32) -> i32 {
    unsafe { (*b).reduced(btflag) as i32 }
}

/// The residual of the reduced change; 1 to backtrack again, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_bt_next(b: *mut Backtracking, res: f64) -> i32 {
    unsafe { (*b).next(res) as i32 }
}

/// End backtracking for iteration `kiter`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_bt_finish(b: *mut Backtracking, kiter: i32) {
    unsafe { (*b).finish(kiter) }
}

/// 1 if the largest change closes the iteration, otherwise 0.
#[unsafe(no_mangle)]
pub extern "C" fn sln_rs_has_converged(max_dvc: f64, dvclose: f64) -> i32 {
    has_converged(max_dvc, dvclose) as i32
}

/// 1 if an iteration with Newton under-relaxation closed, otherwise 0.
#[unsafe(no_mangle)]
pub extern "C" fn sln_rs_nur_has_converged(dxold_max: f64, hncg: f64, dvclose: f64) -> i32 {
    nur_has_converged(dxold_max, hncg, dvclose) as i32
}

/// What the outer iteration CSV record reports: 1 the solution change, 0
/// no change, 2 the package change.
#[unsafe(no_mangle)]
pub extern "C" fn sln_rs_outer_csv_source(hncg: f64, dpak: f64) -> i32 {
    outer_csv_source(hncg, dpak)
}

// The stages of the solution. The cursors take the position of the next
// stage (0-based), move it past the stage they return, and return 0 when
// there are no more; `next` points to the caller's cursor and `s` to its
// settings.

/// Take a stage from the list `stages` at the cursor `next`.
unsafe fn take(stages: &[i32], next: *mut i32) -> i32 {
    let mut n = unsafe { *next }.max(0) as usize;
    let code = stages::next_stage(stages, &mut n);
    unsafe { *next = n as i32 };
    code
}

/// The next stage that advances the solution.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_prepare_stage(next: *mut i32) -> i32 {
    unsafe { take(&stages::prepare_stages(), next) }
}

/// The next stage that solves the solution in a time step in simulation
/// mode `isim_mode`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_ca_stage(isim_mode: i32, next: *mut i32) -> i32 {
    unsafe { take(&stages::ca_stages(isim_mode), next) }
}

/// 1 to start another outer iteration, moving `kiter` to it, otherwise 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_next_outer(kiter: *mut i32, mxiter: i32, icnvg: i32) -> i32 {
    unsafe { stages::next_outer(&mut *kiter, mxiter, icnvg) as i32 }
}

/// The next stage of an outer iteration whose closure flag is `icnvg`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_solve_stage(
    s: *const stages::SolveSettings,
    icnvg: i32,
    next: *mut i32,
) -> i32 {
    unsafe {
        let mut n = (*next).max(0) as usize;
        let code = stages::solve_stage(&*s, icnvg, &mut n);
        *next = n as i32;
        code
    }
}

/// The next stage that finalizes a solution whose closure flag is `icnvg`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sln_rs_finalize_stage(
    s: *const stages::SolveSettings,
    icnvg: i32,
    next: *mut i32,
) -> i32 {
    unsafe { take(&stages::finalize_stages(&*s, icnvg), next) }
}
