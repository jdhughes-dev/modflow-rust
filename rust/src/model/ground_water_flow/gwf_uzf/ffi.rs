//! C entry points for UzfModule.
//!
//! # Safety
//! The cell group arrays are as in [`cells`]. The package arrays hold
//! `nodes` values, except `ibound` and `xnew`, which hold `ngwf`; the
//! mover arrays are null when `imover` is 0.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{UzfFlags, UzfFlows, UzfPackage, uzf_cc_changes, uzf_cq_cells, uzf_solve};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::model_utilities::uzf_cell_group::ffi::{UzfCellArgs, cells};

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
