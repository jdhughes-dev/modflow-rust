//! C entry points for TspMvtModule.
//!
//! # Safety
//! The entry arrays (`id1`, `id2`, `flow`, `qty`, `rate`) hold `nlist`
//! values, `conc` `nconc`, `nodelist` `nnode` (null when the provider is an
//! advanced transport package), and `qmfrommvr` `nrc`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// Provider concentration of each mover entry.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_mvt_rs_provider(
    nlist: i32,
    id1: *const i32,
    nconc: i32,
    conc: *const f64,
    nnode: i32,
    nodelist: *const i32,
    qty: *mut f64,
) {
    unsafe {
        let n = size(nlist);
        let nodes = if nodelist.is_null() {
            None
        } else {
            Some(values(nodelist, size(nnode)))
        };
        super::provider_values(
            values(id1, n),
            values(conc, size(nconc)),
            nodes,
            values_mut(qty, n),
        );
    }
}

/// Mass (or energy) moved into each receiver.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_mvt_rs_qmfrommvr(
    nlist: i32,
    id2: *const i32,
    flow: *const f64,
    qty: *const f64,
    eqnsclfac: f64,
    nrc: i32,
    qmfrommvr: *mut f64,
) {
    unsafe {
        let n = size(nlist);
        super::update_qmfrommvr(
            values(id2, n),
            values(flow, n),
            values(qty, n),
            eqnsclfac,
            values_mut(qmfrommvr, size(nrc)),
        );
    }
}

/// Mover rate of each entry for the budget.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_mvt_rs_rates(
    nlist: i32,
    flow: *const f64,
    qty: *const f64,
    eqnsclfac: f64,
    rate: *mut f64,
) {
    unsafe {
        let n = size(nlist);
        super::rates(
            values(flow, n),
            values(qty, n),
            eqnsclfac,
            values_mut(rate, n),
        );
    }
}
