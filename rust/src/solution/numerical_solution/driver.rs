//! One outer iteration of a numerical solution run from Rust (solve and
//! sln_buildsystem of NumericalSolution.f90), for a solution of one GWF
//! model with no exchanges whose stages the GWF model handle runs.
//!
//! The driver walks the stages of the outer iteration (`solve_stage`). It
//! runs the solution's own array stages, resets the system, and runs the
//! GWF model's cf and fc stages through its handle, and hands the Fortran
//! each stage it must run itself: the stages of other packages, the
//! resets and synchronization of the models, the linear solve, the
//! convergence checks, and the tables. Without a GWF handle it hands the
//! Fortran every stage, as `solve_stage` gives them.

use super::ffi::{SystemArgs, UnderRelaxArgs, sln_rs_prepare_system, sln_rs_underrelax};
use super::stages::{
    BUILD, CALCDX, CHECK_CONVERGENCE, DV_SCALE, DV_UNSCALE, EXG_CC, LINEAR_SOLVE, MODEL_NR,
    NEWTON_UR, PTC, SolveSettings, UNDERRELAX, solve_stage,
};
use super::{calcdx, dvscale, dvunscale, dxmax, has_converged, maxval, nur_has_converged};
use crate::model::ground_water_flow::gwf::ffi::{
    GwfMatrixArgs, GwfModel, gwf_rs_cf_next, gwf_rs_fc_next,
};
use crate::model::ground_water_flow::gwf_npf::ffi::gwf_npf_nur;
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, dis_rs_cell_volume};
use crate::model::model_utilities::package_mover::ffi::pakmvr_rs_reset;
use crate::utilities::constants::{DONE, DTEN, DZERO};
use std::slice::{from_raw_parts, from_raw_parts_mut};

// The stages of building the system the Fortran runs, shared with
// NumericalSolution.f90 (STAGE_ and the same name there)
pub const MODEL_RESET: i32 = 61;
pub const SYNC_BFR_EXG_CF: i32 = 62;
pub const SYNC_BFR_EXG_FC: i32 = 63;
pub const MODEL_CF: i32 = 64;
pub const MODEL_FC: i32 = 65;
// The outer iteration table row of the convergence check
pub const CONVERGENCE_REPORT: i32 = 66;
// The linear solve of a system Rust prepared, with the PTC file line
pub const LINEAR_APPLY: i32 = 67;
// The outer iteration table row of an iteration closed after Newton
// under-relaxation
pub const NUR_REPORT: i32 = 68;

/// The Newton under-relaxation of the GWF model (GwfNurArgsType of
/// gwf.f90): `kind` 0 for none, 1 for NPF's alone, 2 when packages with
/// their own equations take part, so the Fortran runs it.
#[repr(C)]
pub struct GwfNurArgs {
    kind: i32,
    nodes: i32,
    ibound: *const i32,
    icelltype: *const i32,
    ibotnode: *const i32,
    bot: *const f64,
}

/// The pseudo-transient continuation of the GWF model (GwfPtcArgsType of
/// gwf.f90): `iptct` above 0 when the model uses it in this time step.
#[repr(C)]
pub struct GwfPtcArgs {
    iptct: i32,
    nodes: i32,
    delt: f64,
    ibound: *const i32,
    grid: GridArgs,
}

/// The mover arrays of a package the model reset clears
/// (MvrResetArgsType of gwf.f90).
#[repr(C)]
pub struct MvrResetArgs {
    nproviders: i32,
    nreceivers: i32,
    qfrommvr0: *mut f64,
    qfrommvr: *mut f64,
    qtomvr: *mut f64,
    qtformvr: *mut f64,
    qformvr: *const f64,
}

/// The model reset of the GWF model: the movers of its packages
/// (GwfResetArgsType of gwf.f90).
#[repr(C)]
pub struct GwfResetArgs {
    n: i32,
    movers: *const MvrResetArgs,
}

// kinds of GwfNurArgs
const NUR_NONE: i32 = 0;
const NUR_NPF: i32 = 1;

/// The solution arrays of an outer iteration and the GWF model handle and
/// matrix arguments of its model, null when the Fortran runs the stages.
/// `x`, `xtemp`, `rhs`, `active`, and `dxold` hold `neq` values and
/// `amat` holds `namat`; `hncg` holds the largest change of each outer
/// iteration and `lrch` its location, 3 values for each, and `icnvg` is
/// the solution's closure flag. `system` holds the arguments that prepare
/// the system for the linear solve, null when the Fortran prepares it,
/// with the PTC flag and factor of the iteration (`iptc`, `ptcf`) and
/// the PTC file line it leaves for the Fortran (`ptccode`, 5 values in
/// `ptcline`).
#[repr(C)]
pub struct SlnStageArgs {
    neq: i32,
    namat: i32,
    x: *mut f64,
    xtemp: *const f64,
    rhs: *mut f64,
    amat: *mut f64,
    active: *const i32,
    dxold: *mut f64,
    dscale: *mut f64,
    gwf: *const GwfModel,
    gwf_matrix: *const GwfMatrixArgs,
    ur: *const UnderRelaxArgs,
    hncg: *mut f64,
    lrch: *mut i32,
    icnvg: *mut i32,
    dvclose: f64,
    system: *const SystemArgs,
    iptc: *mut i32,
    ptcf: *const f64,
    ptccode: *mut i32,
    ptcline: *mut f64,
    kstp: i32,
    kper: i32,
    gwf_nur: *const GwfNurArgs,
    gwf_ptc: *const GwfPtcArgs,
    gwf_reset: *const GwfResetArgs,
}

// Where the driver is in an outer iteration (the Fortran keeps it): the
// position in the order of its stages, the step of building the system
// (0 outside it), and the position in the GWF model's stages
const SOLVE: usize = 0;
const BUILD_STEP: usize = 1;
const MODEL_NEXT: usize = 2;

// The steps of building the system (sln_buildsystem)
const RESET_SYSTEM: i32 = 1;
const RESET_MODEL: i32 = 2;
const SYNC_CF: i32 = 3;
const RUN_CF: i32 = 4;
const SYNC_FC: i32 = 5;
const RUN_FC: i32 = 6;

/// The next stage of outer iteration `kiter` for the Fortran to run, after
/// running those Rust runs: the stage code, with, for a GWF cf or fc
/// stage, the GWF stage code in `sub` and its package in `ipak`; 0 when
/// the iteration is done. `icnvg` is the iteration's closure flag, as the
/// earlier stages left it; with a GWF handle the driver reads it, and
/// sets it in the convergence check, through `a.icnvg`.
///
/// # Safety
/// The arrays and handles of `a` are those of the solution and its model.
#[allow(clippy::too_many_arguments)]
pub unsafe fn next(
    a: &SlnStageArgs,
    s: &SolveSettings,
    icnvg: i32,
    kiter: i32,
    cursor: &mut [i32; 3],
    sub: &mut i32,
    ipak: &mut i32,
) -> i32 {
    let neq = a.neq.max(0) as usize;
    loop {
        if cursor[BUILD_STEP] > 0 {
            let step = cursor[BUILD_STEP];
            cursor[BUILD_STEP] += 1;
            match step {
                RESET_SYSTEM => unsafe {
                    from_raw_parts_mut(a.amat, a.namat.max(0) as usize).fill(0.0);
                    from_raw_parts_mut(a.rhs, neq).fill(0.0);
                },
                // bnd_reset of each package: its mover keeps the last
                // flows and clears the others
                RESET_MODEL if !a.gwf_reset.is_null() => unsafe {
                    let r = &*a.gwf_reset;
                    for m in from_raw_parts(r.movers, r.n.max(0) as usize) {
                        pakmvr_rs_reset(
                            m.nproviders,
                            m.nreceivers,
                            m.qfrommvr0,
                            m.qfrommvr,
                            m.qtomvr,
                            m.qtformvr,
                            m.qformvr,
                        );
                    }
                },
                RESET_MODEL => return MODEL_RESET,
                SYNC_CF => return SYNC_BFR_EXG_CF,
                SYNC_FC => return SYNC_BFR_EXG_FC,
                RUN_CF | RUN_FC => {
                    let (h, m) = unsafe { (&*a.gwf, &*a.gwf_matrix) };
                    let found = unsafe {
                        if step == RUN_CF {
                            gwf_rs_cf_next(h, kiter, m.x(), &mut cursor[MODEL_NEXT], sub, ipak)
                        } else {
                            // the solution builds with Newton-Raphson terms
                            gwf_rs_fc_next(h, 1, m, &mut cursor[MODEL_NEXT], sub, ipak)
                        }
                    };
                    if found != 0 {
                        // the step goes on after the Fortran stage
                        cursor[BUILD_STEP] = step;
                        return if step == RUN_CF { MODEL_CF } else { MODEL_FC };
                    }
                    cursor[MODEL_NEXT] = 0;
                    if step == RUN_FC {
                        cursor[BUILD_STEP] = 0;
                    }
                }
                _ => cursor[BUILD_STEP] = 0,
            }
            continue;
        }
        let icnvg = if a.gwf.is_null() {
            icnvg
        } else {
            unsafe { *a.icnvg }
        };
        let mut k = cursor[SOLVE].max(0) as usize;
        let stage = solve_stage(s, icnvg, &mut k);
        cursor[SOLVE] = k as i32;
        if stage == 0 || a.gwf.is_null() {
            return stage;
        }
        unsafe {
            match stage {
                BUILD => cursor[BUILD_STEP] = RESET_SYSTEM,
                // no exchanges, and the GWF model adds no terms here
                EXG_CC | MODEL_NR => {}
                DV_SCALE => {
                    let x = from_raw_parts_mut(a.x, neq);
                    let rhs = from_raw_parts_mut(a.rhs, neq);
                    *a.dscale = maxval(x);
                    dvscale(&mut *a.dscale, x, rhs);
                }
                DV_UNSCALE => {
                    dvunscale(
                        *a.dscale,
                        from_raw_parts_mut(a.x, neq),
                        from_raw_parts_mut(a.rhs, neq),
                    );
                }
                CALCDX => calcdx(
                    from_raw_parts(a.active, neq),
                    from_raw_parts(a.x, neq),
                    from_raw_parts(a.xtemp, neq),
                    from_raw_parts_mut(a.dxold, neq),
                ),
                CHECK_CONVERGENCE => {
                    // the largest change closes an iteration whose linear
                    // solve did not fail
                    let k = (kiter - 1).max(0) as usize;
                    let hncg = &mut *a.hncg.add(k);
                    (*hncg, *a.lrch.add(3 * k)) = dxmax(
                        from_raw_parts(a.active, neq),
                        from_raw_parts(a.x, neq),
                        from_raw_parts(a.xtemp, neq),
                    );
                    if *a.icnvg != 0 {
                        *a.icnvg = i32::from(has_converged(*hncg, a.dvclose));
                    }
                    return CONVERGENCE_REPORT;
                }
                LINEAR_SOLVE if !a.system.is_null() => {
                    *a.ptccode = sln_rs_prepare_system(
                        &*a.system,
                        &mut *a.iptc,
                        *a.ptcf,
                        kiter,
                        a.kstp,
                        a.kper,
                        a.ptcline,
                    );
                    return LINEAR_APPLY;
                }
                PTC if !a.system.is_null() => {
                    // sln_calc_ptc and gwf_ptc: the largest residual per
                    // unit volume of the active cells
                    let g = &*a.gwf_ptc;
                    let sys = &*a.system;
                    let mut ptcf = DZERO;
                    let mut r = vec![DZERO; neq];
                    sys.residual(&mut r);
                    if g.iptct > 0 {
                        let ibound = from_raw_parts(g.ibound, g.nodes.max(0) as usize);
                        for n in 0..g.nodes.max(0) as usize {
                            if ibound[n] < 1 {
                                continue;
                            }
                            let v = dis_rs_cell_volume(&g.grid, n as i32 + 1, DZERO, 0);
                            let ptcdelem1 = r[n].abs() / v;
                            if ptcdelem1 > ptcf {
                                ptcf = ptcdelem1;
                            }
                        }
                        if ptcf == DZERO {
                            ptcf = DONE / (g.delt * DTEN);
                        }
                    }
                    *a.iptc = i32::from(g.iptct > 0);
                    *(a.ptcf as *mut f64) = ptcf;
                }
                NEWTON_UR if (*a.gwf_nur).kind == NUR_NONE => {}
                NEWTON_UR if (*a.gwf_nur).kind == NUR_NPF => {
                    let g = &*a.gwf_nur;
                    let (mut inewtonur, mut dxmax_nur, mut locmax) = (0, 0.0, 0);
                    gwf_npf_nur(
                        g.nodes,
                        g.ibound,
                        g.icelltype,
                        g.ibotnode,
                        g.bot,
                        a.x,
                        a.xtemp,
                        a.dxold,
                        &mut inewtonur,
                        &mut dxmax_nur,
                        &mut locmax,
                    );
                    if inewtonur != 0 {
                        // the change in the cells not under-relaxed
                        let dxold_max = maxval(from_raw_parts(a.dxold, neq));
                        let k = (kiter - 1).max(0) as usize;
                        if nur_has_converged(dxold_max, *a.hncg.add(k), a.dvclose) {
                            *a.icnvg = 1;
                            (*a.hncg.add(k), *a.lrch.add(3 * k)) = dxmax(
                                from_raw_parts(a.active, neq),
                                from_raw_parts(a.x, neq),
                                from_raw_parts(a.xtemp, neq),
                            );
                            return NUR_REPORT;
                        }
                    }
                }
                UNDERRELAX => {
                    let k = (kiter - 1).max(0) as usize;
                    sln_rs_underrelax(a.ur, kiter, *a.hncg.add(k), a.neq, a.active, a.x, a.xtemp);
                }
                _ => return stage,
            }
        }
    }
}
