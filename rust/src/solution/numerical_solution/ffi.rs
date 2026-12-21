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

/// The system of a solution and its pseudo-transient continuation
/// settings and state, as the Fortran passes them to prepare the linear
/// solve. `ia` holds `neq` + 1 values and `ja` and `amat` hold `nja`.
#[repr(C)]
pub struct SystemArgs {
    neq: i32,
    nja: i32,
    symmetric: i32,
    ia: *const i32,
    ja: *const i32,
    amat: *mut f64,
    rhs: *mut f64,
    x: *const f64,
    xtemp: *mut f64,
    active: *const i32,
    iallowptc: i32,
    iptcopt: i32,
    ptcdel0: f64,
    ptcexp: f64,
    ptcdel: *mut f64,
    l2norm0: *mut f64,
}

impl SystemArgs {
    /// The residual of the system in `r` (see `residual`).
    ///
    /// # Safety
    /// The arrays are those of the solution.
    pub unsafe fn residual(&self, r: &mut [f64]) {
        let neq = self.neq.max(0) as usize;
        let nja = self.nja.max(0) as usize;
        unsafe {
            super::residual(
                from_raw_parts(self.ia, neq + 1),
                from_raw_parts(self.ja, nja),
                from_raw_parts(self.amat, nja),
                from_raw_parts(self.x, neq),
                from_raw_parts(self.rhs, neq),
                from_raw_parts(self.active, neq),
                r,
            );
        }
    }
}

/// Prepare the system for the linear solve (see `prepare_system`). Returns
/// 0 when no PTC terms were added, 1 when they were, and 2 when the PTC
/// file also gets its header; `line` then holds the pseudo-time step, the
/// last and current residual norms, the right-hand side norm, and the
/// reciprocal of the pseudo-time step.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn sln_rs_prepare_system(
    a: &SystemArgs,
    iptc: &mut i32,
    ptcf: f64,
    kiter: i32,
    kstp: i32,
    kper: i32,
    line: *mut f64,
) -> i32 {
    let neq = a.neq.max(0) as usize;
    let nja = a.nja.max(0) as usize;
    if neq == 0 {
        return 0;
    }
    unsafe {
        let mut ptc = super::Ptc {
            iallowptc: a.iallowptc,
            iptcopt: a.iptcopt,
            ptcdel0: a.ptcdel0,
            ptcexp: a.ptcexp,
            ptcdel: &mut *a.ptcdel,
            l2norm0: &mut *a.l2norm0,
        };
        let found = super::prepare_system(
            from_raw_parts(a.ia, neq + 1),
            from_raw_parts(a.ja, nja),
            from_raw_parts_mut(a.amat, nja),
            from_raw_parts_mut(a.rhs, neq),
            from_raw_parts(a.x, neq),
            from_raw_parts_mut(a.xtemp, neq),
            from_raw_parts(a.active, neq),
            a.symmetric != 0,
            &mut ptc,
            iptc,
            ptcf,
            kiter,
            kstp,
            kper,
        );
        match found {
            None => 0,
            Some(l) => {
                let out = from_raw_parts_mut(line, 5);
                out.copy_from_slice(&[l.ptcdel, l.l2norm0, l.l2norm, l.bnorm, l.ptcval]);
                if l.header { 2 } else { 1 }
            }
        }
    }
}

/// The next stage of an outer iteration for the Fortran to run (see
/// `driver::next`); 0 when the iteration is done. `cursor` holds 4 values.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn sln_rs_iteration_next(
    a: &super::driver::SlnStageArgs,
    s: &stages::SolveSettings,
    icnvg: i32,
    kiter: i32,
    cursor: *mut i32,
    sub: &mut i32,
    ipak: &mut i32,
) -> i32 {
    unsafe {
        let cursor = &mut *(cursor as *mut [i32; 4]);
        super::driver::next(a, s, icnvg, kiter, cursor, sub, ipak)
    }
}
