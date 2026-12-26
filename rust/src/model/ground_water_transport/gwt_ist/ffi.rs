//! C entry points for GwtIstModule.
//!
//! # Safety
//! IstArgs gives each array with its length: the grid and cell arrays hold
//! `nodes` values (`ia` one more), and the decay and sorption arrays the
//! lengths that follow them. `rhs`, `x`, and `strg` hold `nodes` values,
//! `flowja` `nja`, `budterm` ten, and the matrix additions `nodes`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Ist;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::transport_model::isotherm::Isotherm;

#[repr(C)]
pub struct IstArgs {
    nodes: i32,
    idcy: i32,
    isrb: i32,
    ndecay: i32,
    nsrb: i32,
    nsp2: i32,
    ndcys: i32,
    ndsorbed: i32,
    delt: f64,
    area: *const f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ibound: *const i32,
    gwfsat: *const f64,
    volfrac: *const f64,
    porosity: *const f64,
    zetaim: *const f64,
    bulk_density: *const f64,
    distcoef: *const f64,
    sp2: *const f64,
    decay: *const f64,
    decay_sorbed: *const f64,
    cimold: *const f64,
    cimnew: *mut f64,
    decaylast: *mut f64,
    decayslast: *mut f64,
    cimsrb: *mut f64,
}

unsafe fn ist(a: &IstArgs) -> Ist<'_> {
    let nodes = size(a.nodes);
    unsafe {
        Ist {
            nodes,
            area: values(a.area, nodes),
            top: values(a.top, nodes),
            bot: values(a.bot, nodes),
            ia: values(a.ia, nodes + 1),
            ibound: values(a.ibound, nodes),
            gwfsat: values(a.gwfsat, nodes),
            idcy: a.idcy,
            volfrac: values(a.volfrac, nodes),
            porosity: values(a.porosity, nodes),
            zetaim: values(a.zetaim, nodes),
            bulk_density: values(a.bulk_density, size(a.nsrb)),
            isotherm: Isotherm {
                isrb: a.isrb,
                distcoef: values(a.distcoef, size(a.nsrb)),
                sp2: values(a.sp2, size(a.nsp2)),
            },
            decay: values(a.decay, size(a.ndecay)),
            decay_sorbed: values(a.decay_sorbed, size(a.ndsorbed)),
            cimold: values(a.cimold, nodes),
            delt: a.delt,
        }
    }
}

/// Immobile domain terms: add to `rhs` and return the number of diagonal
/// additions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_ist_rs_fc(
    a: *const IstArgs,
    kiter: i32,
    rhs: *mut f64,
    ipos: *mut i32,
    value: *mut f64,
) -> i32 {
    unsafe {
        let a = &*a;
        let m = ist(a);
        let nodes = m.nodes;
        m.fc(
            values(a.cimnew, nodes),
            kiter,
            values_mut(a.decaylast, size(a.ndecay)),
            values_mut(a.decayslast, size(a.ndcys)),
            values_mut(rhs, nodes),
            values_mut(ipos, nodes),
            values_mut(value, nodes),
        ) as i32
    }
}

/// Immobile domain rates, concentrations, and budget items.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_ist_rs_cq(
    a: *const IstArgs,
    x: *const f64,
    flowja: *mut f64,
    nja: i32,
    strg: *mut f64,
    budterm: *mut [f64; 2],
) {
    unsafe {
        let a = &*a;
        let m = ist(a);
        let nodes = m.nodes;
        m.cq(
            values(x, nodes),
            values_mut(a.decaylast, size(a.ndecay)),
            values_mut(a.decayslast, size(a.ndcys)),
            values_mut(flowja, size(nja)),
            values_mut(strg, nodes),
            values_mut(a.cimnew, nodes),
            values_mut(budterm, 5),
            values_mut(a.cimsrb, size(a.nsrb)),
        );
    }
}

/// Arguments of the flow and budget stages of the package for a model run
/// from Rust (IstFlowArgsType): its kernel arguments, the immobile domain
/// rate of each cell (`strg`, `nodes`), and its budget items.
#[repr(C)]
pub struct IstFlowArgs {
    a: IstArgs,
    strg: *mut f64,
    budterm: *mut [f64; 2],
}

/// Run the flow stage of the package (ist_cq) with the model values `x`
/// and flows `flowja` (`nja`).
///
/// # Safety
/// `x` holds the model cells and `flowja` `nja` values.
pub unsafe fn run_cq_stage(f: &IstFlowArgs, x: *const f64, flowja: *mut f64, nja: i32) {
    unsafe { gwt_ist_rs_cq(&f.a, x, flowja, nja, f.strg, f.budterm) }
}

/// The immobile domain rate of each cell, which the budget stage adds to
/// the model budget (ist_bd).
///
/// # Safety
/// The arguments are those of the package.
pub unsafe fn rates(f: &IstFlowArgs) -> &[f64] {
    unsafe { values(f.strg, size(f.a.nodes)) }
}

/// The arguments of the fc stage run from Rust (IstFcArgsType): its kernel
/// arguments and the package's iteration counter, which Rust advances.
#[repr(C)]
pub struct IstFcArgs {
    a: IstArgs,
    kiter: *mut i32,
}

/// Run the fc stage of the package (ist_fc): count the iteration, add the
/// immobile domain terms to the model right-hand side `rhs`, and return the
/// diagonal additions at the model's connection positions.
///
/// # Safety
/// `rhs` holds the model cells and `kiter` points to the package's counter.
pub unsafe fn run_fc_stage(f: &IstFcArgs, rhs: *mut f64) -> (Vec<i32>, Vec<f64>) {
    unsafe {
        *f.kiter += 1;
        let n = size(f.a.nodes);
        let (mut pos, mut val) = (vec![0; n], vec![0.0; n]);
        let nadd = gwt_ist_rs_fc(&f.a, *f.kiter, rhs, pos.as_mut_ptr(), val.as_mut_ptr());
        pos.truncate(size(nadd));
        val.truncate(size(nadd));
        (pos, val)
    }
}
