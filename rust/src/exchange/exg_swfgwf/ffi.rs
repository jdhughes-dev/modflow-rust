//! C entry points for SwfGwfExchangeModule.
//!
//! # Safety
//! The exchange arrays hold `nexg` values, the model arrays `nodes` values
//! (`ia` `nodes + 1`, `flowja` `nja`, `width` none for a 2D model), `cxs`
//! the cross sections (see CxsArgs), and the matrix buffers `4 * nexg`
//! values. A model with a null `ibound` is not local.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{ExgGwf, ExgSwf, SwfGwfExchange, add_to_flowja};
use crate::exchange::exg_gwfgwf::MatrixOps;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};

#[repr(C)]
pub struct SwfExgModelArgs {
    nodes: i32,
    nja: i32,
    moffset: i32,
    is2d: i32,
    ibound: *const i32,
    x: *const f64,
    ia: *const i32,
    flowja: *mut f64,
    bot: *const f64,
    idcxs: *const i32,
    width: *const f64,
    cxs: CxsArgs,
}

#[repr(C)]
pub struct GwfExgModelArgs {
    nodes: i32,
    nja: i32,
    moffset: i32,
    ibound: *const i32,
    x: *const f64,
    ia: *const i32,
    flowja: *mut f64,
}

#[repr(C)]
pub struct SwfGwfArgs {
    nexg: i32,
    ifixedcond: i32,
    nodeswf: *const i32,
    nodegwf: *const i32,
    bedleak: *const f64,
    cfact: *const f64,
    idxglo: *const i32,
    idxsymglo: *const i32,
    simvals: *mut f64,
    swf: SwfExgModelArgs,
    gwf: GwfExgModelArgs,
    opspos: *mut i32,
    opsval: *mut f64,
    opsdiag: *mut i32,
}

/// Number of cells of a model, 0 if it is not local.
fn nodes(ibound: *const i32, nodes: i32) -> usize {
    if ibound.is_null() { 0 } else { size(nodes) }
}

unsafe fn exchange(a: &SwfGwfArgs) -> SwfGwfExchange<'_> {
    unsafe {
        let nexg = size(a.nexg);
        let (s, g) = (&a.swf, &a.gwf);
        let ns = nodes(s.ibound, s.nodes);
        let ng = nodes(g.ibound, g.nodes);
        let nw = if s.width.is_null() { 0 } else { ns };
        SwfGwfExchange {
            ifixedcond: a.ifixedcond,
            nodeswf: values(a.nodeswf, nexg),
            nodegwf: values(a.nodegwf, nexg),
            bedleak: values(a.bedleak, nexg),
            cfact: values(a.cfact, nexg),
            idxglo: values(a.idxglo, nexg),
            idxsymglo: values(a.idxsymglo, nexg),
            swf: ExgSwf {
                moffset: s.moffset,
                ibound: values(s.ibound, ns),
                x: values(s.x, ns),
                bot: values(s.bot, ns),
                is2d: s.is2d,
                idcxs: values(s.idcxs, ns),
                width: values(s.width, nw),
                cxs: cxs(&s.cxs),
            },
            gwf: ExgGwf {
                moffset: g.moffset,
                ibound: values(g.ibound, ng),
                x: values(g.x, ng),
            },
        }
    }
}

/// Newton-Raphson terms; returns the number of matrix additions (see
/// `SwfGwfExchange::fill`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_gwf_rs_fc(a: *const SwfGwfArgs, rhs: *mut f64, nrhs: i32) -> i32 {
    unsafe {
        let a = &*a;
        let n = 4 * size(a.nexg);
        let mut ops = MatrixOps {
            pos: values_mut(a.opspos, n),
            value: values_mut(a.opsval, n),
            diag: values_mut(a.opsdiag, n),
            n: 0,
        };
        exchange(a).fill(values_mut(rhs, size(nrhs)), &mut ops);
        ops.n as i32
    }
}

/// Flow of each exchange; see `SwfGwfExchange::simvals`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_gwf_rs_simvals(a: *const SwfGwfArgs) {
    unsafe {
        let a = &*a;
        exchange(a).simvals(values_mut(a.simvals, size(a.nexg)));
    }
}

/// Exchange flows added to the flowja diagonal of each local model; see
/// `add_to_flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_gwf_rs_add_to_flowja(a: *const SwfGwfArgs) {
    unsafe {
        let a = &*a;
        let nexg = size(a.nexg);
        let simvals = values(a.simvals, nexg);
        let s = &a.swf;
        if !s.ibound.is_null() {
            let n = size(s.nodes);
            add_to_flowja(
                values(a.nodeswf, nexg),
                simvals,
                1.0,
                values(s.ibound, n),
                values(s.ia, n + 1),
                values_mut(s.flowja, size(s.nja)),
            );
        }
        let g = &a.gwf;
        if !g.ibound.is_null() {
            let n = size(g.nodes);
            add_to_flowja(
                values(a.nodegwf, nexg),
                simvals,
                -1.0,
                values(g.ibound, n),
                values(g.ia, n + 1),
                values_mut(g.flowja, size(g.nja)),
            );
        }
    }
}
