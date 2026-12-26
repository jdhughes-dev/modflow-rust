//! C entry points for UzfModule.
//!
//! # Safety
//! The cell group arrays are as in [`cells`]. The package arrays hold
//! `nodes` values, except `ibound` and `xnew`, which hold `ngwf`; the
//! mover arrays are null when `imover` is 0.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{UzfFlags, UzfFlows, UzfPackage, uzf_cc_changes, uzf_cq_cells, uzf_solve};
use crate::model::model_utilities::boundary_package::ffi::{
    BndFcArgs, run_fc_stage as run_bnd_fc_stage, values, values_mut,
};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::model_utilities::package_mover::fc as fc_mover;
use crate::model::model_utilities::uzf_cell_group::ffi::{UzfCellArgs, cells};
use crate::utilities::budget::{Budget, rate_accumulator};

/// The arrays and flags of a UZF package.
#[repr(C)]
pub struct UzfArgs {
    nodelist: *const i32,
    ibound: *const i32,
    xnew: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
    deriv: *mut f64,
    rejinf: *mut f64,
    rejinf0: *const f64,
    rch: *mut f64,
    rch0: *const f64,
    gwd: *mut f64,
    gwd0: *const f64,
    wcnew: *mut f64,
    wcold: *const f64,
    qsto: *mut f64,
    appliedinf: *mut f64,
    infiltration: *mut f64,
    rejinftomvr: *mut f64,
    gwdtomvr: *mut f64,
    uzet: *mut f64,
    qfrommvr: *const f64,
    qfrommvr0: *const f64,
    qtomvr: *const f64,
    qformvr: *mut f64,
    nodes: i32,
    ngwf: i32,
    ietflag: i32,
    igwetflag: i32,
    issflag: i32,
    iseepflag: i32,
    imover: i32,
}

/// Number of mover values: the cells, or none without a mover.
fn nmvr(a: &UzfArgs) -> usize {
    if a.imover == 1 { size(a.nodes) } else { 0 }
}

unsafe fn package(a: &UzfArgs) -> UzfPackage<'_> {
    let n = size(a.nodes);
    let ngwf = size(a.ngwf);
    let nm = nmvr(a);
    unsafe {
        UzfPackage {
            nodelist: values(a.nodelist, n),
            ibound: values(a.ibound, ngwf),
            xnew: values(a.xnew, ngwf),
            hcof: values_mut(a.hcof, n),
            rhs: values_mut(a.rhs, n),
            deriv: values_mut(a.deriv, n),
            rejinf: values_mut(a.rejinf, n),
            rch: values_mut(a.rch, n),
            gwd: values_mut(a.gwd, n),
            wcnew: values_mut(a.wcnew, n),
            wcold: values(a.wcold, n),
            qsto: values_mut(a.qsto, n),
            qfrommvr: values(a.qfrommvr, nm),
            qformvr: values_mut(a.qformvr, nm),
        }
    }
}

/// Solve the UZF cells (see `uzf_solve`); returns 1 if a cell needs more
/// waves than allowed, else 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_rs_solve(
    c: &UzfCellArgs,
    a: &UzfArgs,
    reset_state: i32,
    delt: f64,
    totfluxtot: &mut f64,
) -> i32 {
    unsafe {
        let mut g = cells(c);
        let mut p = package(a);
        let f = UzfFlags {
            ietflag: a.ietflag,
            igwetflag: a.igwetflag,
            issflag: a.issflag,
            iseepflag: a.iseepflag,
            imover: a.imover == 1,
        };
        match uzf_solve(&mut g, &mut p, &f, reset_state != 0, delt, *totfluxtot) {
            Ok(t) => {
                *totfluxtot = t;
                0
            }
            Err(_) => {
                *totfluxtot = 0.0;
                1
            }
        }
    }
}

/// Budget flows of the UZF cells (see `uzf_cq_cells`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_rs_cq(c: &UzfCellArgs, a: &UzfArgs, delt: f64) {
    unsafe {
        let g = cells(c);
        let mut p = package(a);
        let n = size(a.nodes);
        let mut q = UzfFlows {
            appliedinf: values_mut(a.appliedinf, n),
            infiltration: values_mut(a.infiltration, n),
            rejinftomvr: values_mut(a.rejinftomvr, n),
            gwdtomvr: values_mut(a.gwdtomvr, n),
            uzet: values_mut(a.uzet, n),
        };
        uzf_cq_cells(
            &g,
            &mut p,
            values(a.qtomvr, nmvr(a)),
            &mut q,
            a.imover == 1,
            delt,
        );
    }
}

/// Largest changes for the convergence check (see `uzf_cc_changes`):
/// rejected infiltration, recharge, discharge, and inflow from the mover.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_rs_cc(
    c: &UzfCellArgs,
    a: &UzfArgs,
    delt: f64,
    dmax: *mut f64,
    loc: *mut i32,
) {
    unsafe {
        let g = cells(c);
        let n = size(a.nodes);
        let nm = nmvr(a);
        let d = uzf_cc_changes(
            &g.uzfarea[..n],
            values(a.rejinf0, n),
            values(a.rejinf, n),
            values(a.rch0, n),
            values(a.rch, n),
            values(a.gwd0, n),
            values(a.gwd, n),
            values(a.qfrommvr0, nm),
            values(a.qfrommvr, nm),
            a.iseepflag,
            a.imover == 1,
            delt,
        );
        let dmax = values_mut(dmax, 4);
        let loc = values_mut(loc, 4);
        for k in 0..4 {
            dmax[k] = d[k].0;
            loc[k] = d[k].1;
        }
    }
}

/// The arguments of a UZF package's stages run from Rust: its cell group
/// and package arguments, the groundwater evapotranspiration of its cells,
/// the total flux of the last solve, the time step length, and, with a
/// mover, the number of cells that provide water to it.
#[repr(C)]
pub struct UzfStageArgs {
    pub cells: UzfCellArgs,
    pub pkg: UzfArgs,
    pub gwet: *const f64,
    pub totfluxtot: *mut f64,
    pub delt: f64,
    pub nproviders: i32,
}

/// Run the UZF cf stage (uzf_cf): save the rejected infiltration,
/// recharge, and discharge for the convergence check.
pub unsafe fn run_cf_stage(s: &UzfStageArgs) {
    let a = &s.pkg;
    let n = size(a.nodes);
    unsafe {
        values_mut(a.rejinf0 as *mut f64, n).copy_from_slice(values(a.rejinf, n));
        values_mut(a.rch0 as *mut f64, n).copy_from_slice(values(a.rch, n));
        values_mut(a.gwd0 as *mut f64, n).copy_from_slice(values(a.gwd, n));
    }
}

/// Solve the unsaturated zone of the cells and reset their waves (as
/// uzf_solve); false when the solve fails, so the Fortran runs the stage
/// again and reports the error.
unsafe fn solve(s: &UzfStageArgs) -> bool {
    unsafe { uzf_rs_solve(&s.cells, &s.pkg, 1, s.delt, &mut *s.totfluxtot) == 0 }
}

/// Run the UZF fill-coefficients stage (uzf_fc): with a mover, clear the
/// water the cells offer it; solve the cells; and add their terms to the
/// model right-hand side and the matrix values. False when the solve
/// fails.
pub unsafe fn run_fc_stage(
    s: &UzfStageArgs,
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) -> bool {
    let a = &s.pkg;
    unsafe {
        if a.imover == 1 {
            fc_mover(values_mut(a.qformvr, size(s.nproviders)));
        }
        if !solve(s) {
            return false;
        }
        let fc = BndFcArgs {
            nbound: a.nodes,
            wetlake: 0,
            nodelist: a.nodelist,
            ibound: a.ibound,
            hcof: a.hcof,
            rhs: a.rhs,
            pak: std::ptr::null(),
        };
        run_bnd_fc_stage(&fc, ia, idxglo, rhs, amat)
    }
}

/// Run the UZF Newton-Raphson stage (uzf_fn): add the derivative of each
/// cell's flow to the diagonal and the right-hand side.
pub unsafe fn run_fn_stage(
    s: &UzfStageArgs,
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) {
    let a = &s.pkg;
    let n = size(a.nodes);
    unsafe {
        let nodelist = values(a.nodelist, n);
        let deriv = values(a.deriv, n);
        let xnew = values(a.xnew, size(a.ngwf));
        for i in 0..n {
            let node = nodelist[i] as usize - 1;
            let ipos = ia[node] as usize - 1;
            amat[idxglo[ipos] as usize - 1] += deriv[i];
            rhs[node] += deriv[i] * xnew[node];
        }
    }
}

/// Before the flows to the model of the UZF flow stage (uzf_cq): solve
/// the cells for the final heads. False when the solve fails.
pub unsafe fn run_cq_solve(s: &UzfStageArgs) -> bool {
    unsafe { solve(s) }
}

/// After the flows to the model of the UZF flow stage (uzf_cq): the
/// budget flows of the cells.
pub unsafe fn run_cq_terms(s: &UzfStageArgs) {
    unsafe { uzf_rs_cq(&s.cells, &s.pkg, s.delt) }
}

/// Run the UZF budget stage (uzf_bd): recharge, and the discharge, its
/// part sent to the mover, and the groundwater evapotranspiration when
/// they are simulated. False when the budget has other names at these
/// positions, so the Fortran adds them and reports the error.
pub unsafe fn run_bd_stage(s: &UzfStageArgs, name: &str, budget: &mut Budget) -> bool {
    let a = &s.pkg;
    let n = size(a.nodes);
    let mut names = vec!["UZF-GWRCH"];
    if a.iseepflag == 1 {
        names.push("UZF-GWD");
        if a.imover == 1 {
            names.push("UZF-GWD TO-MVR");
        }
    }
    if a.igwetflag != 0 {
        names.push("UZF-GWET");
    }
    if !budget.names_match(&names) {
        return false;
    }
    let negated = |p: *const f64, m: usize| -> Vec<f64> {
        unsafe { values(p, m) }.iter().map(|q| -q).collect()
    };
    unsafe {
        let (rin, rout) = rate_accumulator(values(a.rch, n));
        budget.add_entry(rin, rout, "       UZF-GWRCH", Some(name));
        if a.iseepflag == 1 {
            let (rin, rout) = rate_accumulator(&negated(a.gwd, n));
            budget.add_entry(rin, rout, "         UZF-GWD", Some(name));
            if a.imover == 1 {
                let (rin, rout) = rate_accumulator(&negated(a.gwdtomvr, n));
                budget.add_entry(rin, rout, "  UZF-GWD TO-MVR", Some(name));
            }
        }
        if a.igwetflag != 0 {
            let (rin, rout) = rate_accumulator(&negated(s.gwet, size(s.cells.ncells)));
            budget.add_entry(rin, rout, "        UZF-GWET", Some(name));
        }
    }
    true
}
