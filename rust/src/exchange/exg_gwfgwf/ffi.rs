//! C entry points for GwfGwfExchangeModule.
//!
//! # Safety
//! The exchange arrays hold `nexg` values (`auxvar` `naux * nexg`), the
//! model arrays `nodes` values (`ia` `nodes + 1`, `flowja` `nja`), the
//! anisotropy angles `nodes` values or null when NPF does not use them, the
//! edge arrays `nedges` values (`propsedge` `5 * nedges`) or null when the
//! model does not calculate specific discharge, and the matrix buffers
//! `2 * nexg` values. A model with a null `ibound` is not local.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Edges, ExgModel, GwfExchange, MatrixOps};
use crate::exchange::ghost_node::ffi::{
    GncArgs, run_exchange_fc as run_gnc_fc, run_exchange_fn as run_gnc_fn,
};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

#[repr(C)]
pub struct GwfExgModelArgs {
    nodes: i32,
    nja: i32,
    moffset: i32,
    ibound: *const i32,
    x: *const f64,
    rhs: *mut f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    flowja: *mut f64,
    icelltype: *const i32,
    sat: *const f64,
    k11: *const f64,
    k22: *const f64,
    k33: *const f64,
    angle1: *const f64,
    angle2: *const f64,
    angle3: *const f64,
    ik22: i32,
    iangle1: i32,
    iangle2: i32,
    iangle3: i32,
    iavgkeff: i32,
    nedges: i32,
    lastedge: *mut i32,
    nodedge: *mut i32,
    ihcedge: *mut i32,
    propsedge: *mut f64,
}

#[repr(C)]
pub struct GwfExgArgs {
    nexg: i32,
    inewton: i32,
    icellavg: i32,
    ivarcv: i32,
    idewatcv: i32,
    ianglex: i32,
    icdist: i32,
    naux: i32,
    nodem1: *const i32,
    nodem2: *const i32,
    ihc: *const i32,
    cl1: *const f64,
    cl2: *const f64,
    hwva: *const f64,
    auxvar: *const f64,
    idxglo: *const i32,
    idxsymglo: *const i32,
    condsat: *mut f64,
    cond: *mut f64,
    simvals: *mut f64,
    m1: GwfExgModelArgs,
    m2: GwfExgModelArgs,
    opspos: *mut i32,
    opsval: *mut f64,
    opsdiag: *mut i32,
}

unsafe fn model(a: &GwfExgModelArgs) -> ExgModel<'_> {
    unsafe {
        let n = size(a.nodes);
        let edges = if a.lastedge.is_null() {
            None
        } else {
            let ne = size(a.nedges);
            Some(Edges {
                nedges: a.nedges,
                lastedge: &mut *a.lastedge,
                nodedge: values_mut(a.nodedge, ne),
                ihcedge: values_mut(a.ihcedge, ne),
                propsedge: values_mut(a.propsedge, 5 * ne),
            })
        };
        ExgModel {
            moffset: a.moffset,
            ibound: values(a.ibound, n),
            x: values(a.x, n),
            rhs: values_mut(a.rhs, n),
            top: values(a.top, n),
            bot: values(a.bot, n),
            ia: values(a.ia, n + 1),
            flowja: values_mut(a.flowja, size(a.nja)),
            icelltype: values(a.icelltype, n),
            sat: values(a.sat, n),
            k11: values(a.k11, n),
            k22: values(a.k22, n),
            k33: values(a.k33, n),
            angle1: values(a.angle1, n),
            angle2: values(a.angle2, n),
            angle3: values(a.angle3, n),
            ik22: a.ik22,
            iangle1: a.iangle1,
            iangle2: a.iangle2,
            iangle3: a.iangle3,
            iavgkeff: a.iavgkeff,
            edges,
        }
    }
}

unsafe fn exchange(a: &GwfExgArgs) -> GwfExchange<'_> {
    unsafe {
        let nexg = size(a.nexg);
        let naux = size(a.naux);
        GwfExchange {
            nexg,
            inewton: a.inewton,
            icellavg: a.icellavg,
            ivarcv: a.ivarcv,
            idewatcv: a.idewatcv,
            ianglex: size(a.ianglex),
            icdist: size(a.icdist),
            naux,
            nodem1: values(a.nodem1, nexg),
            nodem2: values(a.nodem2, nexg),
            ihc: values(a.ihc, nexg),
            cl1: values(a.cl1, nexg),
            cl2: values(a.cl2, nexg),
            hwva: values(a.hwva, nexg),
            auxvar: values(a.auxvar, naux * nexg),
            idxglo: values(a.idxglo, nexg),
            idxsymglo: values(a.idxsymglo, nexg),
            condsat: values_mut(a.condsat, nexg),
            cond: values_mut(a.cond, nexg),
            simvals: values_mut(a.simvals, nexg),
            m1: model(&a.m1),
            m2: model(&a.m2),
        }
    }
}

/// Saturated conductances; see `GwfExchange::calc_cond_sat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_gwf_rs_cond_sat(a: *const GwfExgArgs) {
    unsafe { exchange(&*a).calc_cond_sat() }
}

/// Conductances; see `GwfExchange::condcalc`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_gwf_rs_condcalc(a: *const GwfExgArgs) {
    unsafe { exchange(&*a).condcalc() }
}

/// Newton-Raphson terms; returns the number of matrix additions (see
/// `GwfExchange::newton`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_gwf_rs_fn(a: *const GwfExgArgs) -> i32 {
    unsafe {
        let a = &*a;
        let n = 2 * size(a.nexg);
        let mut ops = MatrixOps {
            pos: values_mut(a.opspos, n),
            value: values_mut(a.opsval, n),
            diag: values_mut(a.opsdiag, n),
            n: 0,
        };
        exchange(a).newton(&mut ops);
        ops.n as i32
    }
}

/// Run the fc stage of an exchange with no mover (gwf_gwf_fc), with its
/// ghost nodes `gnc` (null without): the conductances, the ghost-node
/// terms, and for Newton-Raphson the exchange's and the ghost nodes'
/// terms. `ia` holds the `neq + 1` row pointers of the solution matrix and
/// `amat` its `namat` values.
pub unsafe fn run_fc_stage(
    a: &GwfExgArgs,
    gnc: *const GncArgs,
    neq: i32,
    ia: *const i32,
    namat: i32,
    amat: *mut f64,
) {
    unsafe {
        let ia = values(ia, size(neq) + 1);
        let amat = values_mut(amat, size(namat));
        let mut ex = exchange(a);
        ex.condcalc();
        ex.fill_cond(ia, amat);
        if !gnc.is_null() {
            run_gnc_fc(&*gnc, ex.cond, amat);
        }
        if a.inewton != 0 {
            let n = 2 * size(a.nexg);
            let mut ops = MatrixOps {
                pos: values_mut(a.opspos, n),
                value: values_mut(a.opsval, n),
                diag: values_mut(a.opsdiag, n),
                n: 0,
            };
            ex.fill_newton(ia, amat, &mut ops);
            if !gnc.is_null() {
                run_gnc_fn(&*gnc, ex.condsat, ex.ihc, a.ivarcv, amat);
            }
        }
    }
}

/// Exchange flows; see `GwfExchange::calc_simvals`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_gwf_rs_simvals(a: *const GwfExgArgs) {
    unsafe { exchange(&*a).calc_simvals() }
}

/// Specific discharge edges; returns an error code (see
/// `GwfExchange::set_flow_to_npf`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_gwf_rs_flow_to_npf(a: *const GwfExgArgs) -> i32 {
    unsafe { exchange(&*a).set_flow_to_npf() }
}

/// Exchange flows in the model flowja; see `GwfExchange::add_to_flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_gwf_rs_add_to_flowja(a: *const GwfExgArgs) {
    unsafe { exchange(&*a).add_to_flowja() }
}
