//! One outer iteration of a numerical solution run from Rust (solve and
//! sln_buildsystem of NumericalSolution.f90), for a solution of GWF
//! models whose stages their model handles run, or of GWT and GWE models
//! whose stages the Fortran runs, with any exchanges.
//!
//! The driver walks the stages of the outer iteration (`solve_stage`). It
//! runs the solution's own array stages, resets the system and the
//! models, and runs each GWF model's cf and fc stages through its handle,
//! and hands the Fortran each stage it must run itself: the stages of
//! other packages, the exchanges, the synchronization of the models, the
//! linear solver, the package convergence checks, and the tables. Without
//! model handles it hands the Fortran every stage, as `solve_stage` gives
//! them.

use super::ffi::{SystemArgs, UnderRelaxArgs, sln_rs_prepare_system, sln_rs_underrelax};
use super::stages::{
    BUILD, CALCDX, CHECK_CONVERGENCE, DV_SCALE, DV_UNSCALE, EXG_CC, LINEAR_SOLVE, MODEL_NR,
    NEWTON_UR, PTC, SolveSettings, UNDERRELAX, solve_stage,
};
use super::{calcdx, dvscale, dvunscale, dxmax, has_converged, maxval, nur_has_converged};
use crate::exchange::exg_gwfgwf::ffi::{GwfExgArgs, run_fc_stage as run_exg_fc};
use crate::exchange::ghost_node::ffi::GncArgs;
use crate::model::connection::spatial_model_connection::ffi::SmcArgs;
use crate::model::ground_water_flow::gwf::ffi::{
    GwfMatrixArgs, GwfModel, gwf_rs_cf_next, gwf_rs_fc_next,
};
use crate::model::ground_water_flow::gwf_mvr::GwfMvr;
use crate::model::ground_water_flow::gwf_npf::ffi::gwf_npf_nur;
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, dis_rs_cell_volume};
use crate::model::model_utilities::package_mover::ffi::pakmvr_rs_reset;
use crate::model::transport_model::tsp::ffi::{
    TspStageArgs, tsp_rs_cf_next, tsp_rs_fc_next, tsp_rs_reset,
};
use crate::model::transport_model::tsp_mvt::ffi::{
    MvtTermArgs, run_provider_stage, run_receiver_stage,
};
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
// The cf and fc stages of the exchanges of the solution
pub const EXG_CF: i32 = 69;
pub const EXG_FC: i32 = 70;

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

/// A model of the solution: the offset of its first equation in the
/// solution and, for a GWF model, its handle and the arguments of its
/// stages. A GWT or GWE model has no handle and no PTC or Newton
/// under-relaxation; it gives the arguments of its cf and fc stages and its
/// reset (`tsp`).
#[repr(C)]
pub struct SlnModelArgs {
    moffset: i32,
    gwf: *const GwfModel,
    matrix: *const GwfMatrixArgs,
    nur: *const GwfNurArgs,
    ptc: *const GwfPtcArgs,
    reset: *const GwfResetArgs,
    tsp: *const TspStageArgs,
}

// the kind of GwfNurArgs of NPF's under-relaxation alone
const NUR_NPF: i32 = 1;

/// The solution arrays of an outer iteration and its `nmodels` GWF models
/// (`models`, null when the Fortran runs the stages), with the number of
/// its exchanges.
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
    models: *const SlnModelArgs,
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
    nmodels: i32,
    nexchanges: i32,
    /// the exchanges whose stages Rust may run (`nexchanges`, null when
    /// the Fortran runs them) and the solution matrix row pointers
    /// (`neq + 1`)
    exchanges: *const SlnExchangeArgs,
    ia: *const i32,
}

/// An exchange of the solution (SlnExchangeArgsType of
/// NumericalSolution.f90): `icf` and `ifc` 1 when Rust runs its cf and fc
/// stages, with its GWF-GWF arguments at `gwf` and those of its ghost
/// nodes at `gnc` (null without). A cf stage Rust runs of a GWF-GWF
/// exchange only runs its movers' providers (no rewetting). A model connection
/// gives its interface system at `con` and the handle and matrix
/// arguments of its GWF interface model at `ifm` and `ifmatrix`, or the
/// stage arguments of its GWT or GWE interface model at `ifmtsp`. The
/// exchange's water movers are at `mvr`, or the `nmvt` terms of its
/// transport mover at `mvt` with their scale factor `mvtscale` (null
/// without); their providers run in the exchange's cf stage and their
/// receivers in its fc stage.
#[repr(C)]
pub struct SlnExchangeArgs {
    icf: i32,
    ifc: i32,
    gwf: *const GwfExgArgs,
    gnc: *const GncArgs,
    con: *const SmcArgs,
    ifm: *const GwfModel,
    ifmatrix: *const GwfMatrixArgs,
    ifmtsp: *const TspStageArgs,
    mvr: *mut GwfMvr,
    mvt: *const MvtTermArgs,
    nmvt: i32,
    mvtscale: f64,
}

impl SlnExchangeArgs {
    /// Run the providers (cf) or receivers (fc) of the exchange's movers.
    ///
    /// # Safety
    /// The movers are those of the exchange, with their arrays allocated.
    unsafe fn run_movers(&self, cf: bool) {
        unsafe {
            if !self.mvr.is_null() {
                if cf {
                    (*self.mvr).provide();
                } else {
                    (*self.mvr).receive();
                }
            }
            if !self.mvt.is_null() {
                let terms = from_raw_parts(self.mvt, self.nmvt.max(0) as usize);
                if cf {
                    run_provider_stage(terms);
                } else {
                    run_receiver_stage(terms, self.mvtscale);
                }
            }
        }
    }
}

impl SlnStageArgs {
    /// The models of the solution.
    ///
    /// # Safety
    /// `models` is null or holds `nmodels` values.
    unsafe fn models(&self) -> &[SlnModelArgs] {
        if self.models.is_null() {
            return &[];
        }
        unsafe { from_raw_parts(self.models, self.nmodels.max(0) as usize) }
    }

    /// The exchanges of the solution Rust may run.
    ///
    /// # Safety
    /// `exchanges` is null or holds `nexchanges` values.
    unsafe fn exchanges(&self) -> &[SlnExchangeArgs] {
        if self.exchanges.is_null() {
            return &[];
        }
        unsafe { from_raw_parts(self.exchanges, self.nexchanges.max(0) as usize) }
    }
}

// Where the driver is in an outer iteration (the Fortran keeps it): the
// position in the order of its stages, the step of building the system
// (0 outside it), the position in the stages of a GWF model, and that
// model's number (1-based, which the Fortran reads)
const SOLVE: usize = 0;
const BUILD_STEP: usize = 1;
const MODEL_NEXT: usize = 2;
const MODEL: usize = 3;

// The steps of building the system (sln_buildsystem)
const RESET_SYSTEM: i32 = 1;
const RESET_MODEL: i32 = 2;
const SYNC_CF: i32 = 3;
const RUN_EXG_CF: i32 = 4;
const RUN_CF: i32 = 5;
const SYNC_FC: i32 = 6;
const RUN_EXG_FC: i32 = 7;
const RUN_FC: i32 = 8;

/// The next stage of outer iteration `kiter` for the Fortran to run, after
/// running those Rust runs: the stage code, with, for a GWF cf or fc
/// stage, the GWF stage code in `sub`, its package in `ipak`, and the
/// model's number in the cursor; 0 when the iteration is done. `icnvg` is
/// the iteration's closure flag, as the earlier stages left it; with
/// model handles the driver reads it, and sets it in the convergence
/// check, through `a.icnvg`.
///
/// # Safety
/// The arrays and handles of `a` are those of the solution and its model.
#[allow(clippy::too_many_arguments)]
pub unsafe fn next(
    a: &SlnStageArgs,
    s: &SolveSettings,
    icnvg: i32,
    kiter: i32,
    cursor: &mut [i32; 4],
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
                // flows and clears the others; a transport model's reset
                // zeroes its advanced transport packages' mover inflows
                RESET_MODEL if !a.models.is_null() => unsafe {
                    let mut fortran = false;
                    for model in a.models() {
                        if model.reset.is_null() {
                            if model.tsp.is_null() || !tsp_rs_reset(&*model.tsp) {
                                fortran = true;
                            }
                            continue;
                        }
                        let r = &*model.reset;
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
                    }
                    // the Fortran resets the other models
                    if fortran {
                        return MODEL_RESET;
                    }
                },
                RESET_MODEL => return MODEL_RESET,
                SYNC_CF => return SYNC_BFR_EXG_CF,
                SYNC_FC => return SYNC_BFR_EXG_FC,
                // each exchange in turn, from the one the cursor holds;
                // the Fortran runs those Rust does not, one at a time, or
                // all of them (`ipak` 0) when Rust runs none
                RUN_EXG_CF | RUN_EXG_FC if a.nexchanges > 0 => {
                    let code = if step == RUN_EXG_CF { EXG_CF } else { EXG_FC };
                    let exchanges = unsafe { a.exchanges() };
                    if exchanges.is_empty() {
                        (*sub, *ipak) = (0, 0);
                        return code;
                    }
                    let mut ic = cursor[MODEL].max(1) as usize;
                    while ic <= exchanges.len() {
                        let e = &exchanges[ic - 1];
                        if !e.con.is_null() {
                            // a model connection (spatialcon_cf and
                            // spatialcon_fc): the stages of its interface
                            // model on its own system, the Fortran ones
                            // with the connection's number in the cursor;
                            // then its owned rows go to the solution
                            let c = unsafe { &*e.con };
                            let next = &mut cursor[MODEL_NEXT];
                            if step == RUN_EXG_CF && *next == 0 {
                                unsafe { c.reset() };
                            }
                            let found = unsafe {
                                if !e.ifmtsp.is_null() {
                                    let g = &*e.ifmtsp;
                                    if step == RUN_EXG_CF {
                                        tsp_rs_cf_next(g, next, sub, ipak)
                                    } else {
                                        tsp_rs_fc_next(g, kiter, next, sub, ipak)
                                    }
                                } else {
                                    let (h, m) = (&*e.ifm, &*e.ifmatrix);
                                    if step == RUN_EXG_CF {
                                        gwf_rs_cf_next(h, kiter, m.x(), next, sub, ipak)
                                    } else {
                                        gwf_rs_fc_next(h, 1, m, next, sub, ipak)
                                    }
                                }
                            };
                            if found != 0 {
                                cursor[MODEL] = ic as i32;
                                cursor[BUILD_STEP] = step;
                                return code;
                            }
                            cursor[MODEL_NEXT] = 0;
                            if step == RUN_EXG_FC {
                                unsafe {
                                    c.add_to_solution(
                                        from_raw_parts_mut(a.rhs, neq),
                                        from_raw_parts_mut(a.amat, a.namat.max(0) as usize),
                                    );
                                }
                            }
                            // then the movers of the exchange it owns
                            unsafe { e.run_movers(step == RUN_EXG_CF) };
                            ic += 1;
                            continue;
                        }
                        ic += 1;
                        // a GWF-GWF exchange: its movers' providers are its
                        // cf, and their receivers follow its ghost nodes
                        let rust = if step == RUN_EXG_CF {
                            if e.icf != 0 {
                                unsafe { e.run_movers(true) };
                            }
                            e.icf != 0
                        } else if e.ifc != 0 {
                            unsafe {
                                run_exg_fc(&*e.gwf, e.gnc, a.neq, a.ia, a.namat, a.amat);
                                e.run_movers(false);
                            }
                            true
                        } else {
                            false
                        };
                        if !rust {
                            cursor[MODEL] = ic as i32;
                            cursor[BUILD_STEP] = step;
                            (*sub, *ipak) = (0, ic as i32 - 1);
                            return code;
                        }
                    }
                    cursor[MODEL] = 0;
                }
                RUN_EXG_CF | RUN_EXG_FC => {}
                RUN_CF | RUN_FC => {
                    // each model in turn, from the one the cursor holds
                    let models = unsafe { a.models() };
                    let mut im = cursor[MODEL].max(1) as usize;
                    while im <= models.len() {
                        let model = &models[im - 1];
                        if model.gwf.is_null() && !model.tsp.is_null() {
                            let g = unsafe { &*model.tsp };
                            let next = &mut cursor[MODEL_NEXT];
                            let found = unsafe {
                                if step == RUN_CF {
                                    tsp_rs_cf_next(g, next, sub, ipak)
                                } else {
                                    tsp_rs_fc_next(g, kiter, next, sub, ipak)
                                }
                            };
                            if found != 0 {
                                cursor[MODEL] = im as i32;
                                cursor[BUILD_STEP] = step;
                                return if step == RUN_CF { MODEL_CF } else { MODEL_FC };
                            }
                            cursor[MODEL_NEXT] = 0;
                            im += 1;
                            continue;
                        }
                        if model.gwf.is_null() {
                            // the Fortran runs the model's whole stage
                            // (`sub` 0), once
                            if cursor[MODEL_NEXT] == 0 {
                                cursor[MODEL_NEXT] = 1;
                                cursor[MODEL] = im as i32;
                                cursor[BUILD_STEP] = step;
                                (*sub, *ipak) = (0, 0);
                                return if step == RUN_CF { MODEL_CF } else { MODEL_FC };
                            }
                            cursor[MODEL_NEXT] = 0;
                            im += 1;
                            continue;
                        }
                        let (h, m) = unsafe { (&*model.gwf, &*model.matrix) };
                        let next = &mut cursor[MODEL_NEXT];
                        let found = unsafe {
                            if step == RUN_CF {
                                gwf_rs_cf_next(h, kiter, m.x(), next, sub, ipak)
                            } else {
                                // the solution builds with Newton-Raphson terms
                                gwf_rs_fc_next(h, 1, m, next, sub, ipak)
                            }
                        };
                        if found != 0 {
                            // the step goes on after the Fortran stage
                            cursor[MODEL] = im as i32;
                            cursor[BUILD_STEP] = step;
                            return if step == RUN_CF { MODEL_CF } else { MODEL_FC };
                        }
                        cursor[MODEL_NEXT] = 0;
                        im += 1;
                    }
                    cursor[MODEL] = 0;
                    if step == RUN_FC {
                        cursor[BUILD_STEP] = 0;
                    }
                }
                _ => cursor[BUILD_STEP] = 0,
            }
            continue;
        }
        let icnvg = if a.models.is_null() {
            icnvg
        } else {
            unsafe { *a.icnvg }
        };
        let mut k = cursor[SOLVE].max(0) as usize;
        let stage = solve_stage(s, icnvg, &mut k);
        cursor[SOLVE] = k as i32;
        if stage == 0 || a.models.is_null() {
            return stage;
        }
        unsafe {
            match stage {
                BUILD => cursor[BUILD_STEP] = RESET_SYSTEM,
                EXG_CC if a.nexchanges == 0 => {}
                // GWF models add no terms here
                MODEL_NR => {}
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
                    // sln_calc_ptc and gwf_ptc of each model: the largest
                    // residual per unit volume of the active cells
                    let sys = &*a.system;
                    let (mut iptc, mut ptcf) = (0, DZERO);
                    let mut r = vec![DZERO; neq];
                    sys.residual(&mut r);
                    for model in a.models() {
                        if model.ptc.is_null() {
                            continue;
                        }
                        let g = &*model.ptc;
                        if g.iptct > 0 {
                            let ibound = from_raw_parts(g.ibound, g.nodes.max(0) as usize);
                            let r = &r[model.moffset.max(0) as usize..];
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
                            iptc = 1;
                        }
                    }
                    *a.iptc = iptc;
                    *(a.ptcf as *mut f64) = ptcf;
                }
                // a model whose packages add equations of their own keeps
                // the Fortran stage
                NEWTON_UR
                    if a.models()
                        .iter()
                        .any(|m| !m.nur.is_null() && (*m.nur).kind > NUR_NPF) =>
                {
                    return stage;
                }
                NEWTON_UR => {
                    let (mut inewtonur, mut dxmax_nur, mut locmax) = (0, 0.0, 0);
                    for model in a.models() {
                        if model.nur.is_null() {
                            continue;
                        }
                        let g = &*model.nur;
                        if g.kind != NUR_NPF {
                            continue;
                        }
                        let i0 = model.moffset.max(0) as usize;
                        gwf_npf_nur(
                            g.nodes,
                            g.ibound,
                            g.icelltype,
                            g.ibotnode,
                            g.bot,
                            a.x.add(i0),
                            a.xtemp.add(i0),
                            a.dxold.add(i0),
                            &mut inewtonur,
                            &mut dxmax_nur,
                            &mut locmax,
                        );
                    }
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
