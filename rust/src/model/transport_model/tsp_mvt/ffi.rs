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

/// A mover term for a solution run from Rust (MvtTermArgsType): its
/// `nlist` entries, the provider values `conc` (`nconc`; at the cells
/// `nodelist` of `nnode`, null for an advanced transport package, and
/// `conc` null with no provider model), and the receiver's `qmfrommvr`
/// (`nrc`; null unless an advanced transport package receives).
#[repr(C)]
pub struct MvtTermArgs {
    nlist: i32,
    nconc: i32,
    nnode: i32,
    nrc: i32,
    id1: *const i32,
    id2: *const i32,
    flow: *const f64,
    qty: *mut f64,
    conc: *const f64,
    nodelist: *const i32,
    qmfrommvr: *mut f64,
}

/// Run the mover's fc (mvt_fc): the provider value of each entry of the
/// `terms`, then the mass (or energy) moved into each receiver, scaled by
/// `eqnsclfac`.
///
/// # Safety
/// The arrays of each term hold the sizes it gives.
pub unsafe fn run_fc_stage(terms: &[MvtTermArgs], eqnsclfac: f64) {
    unsafe {
        run_provider_stage(terms);
        run_receiver_stage(terms, eqnsclfac);
    }
}

/// The provider value of each entry of the `terms` (mvt_fill_mvrterm, the
/// cf of an exchange's mover).
///
/// # Safety
/// The arrays of each term hold the sizes it gives.
pub unsafe fn run_provider_stage(terms: &[MvtTermArgs]) {
    for t in terms {
        if t.nlist == 0 || t.conc.is_null() {
            continue;
        }
        unsafe { tsp_mvt_rs_provider(t.nlist, t.id1, t.nconc, t.conc, t.nnode, t.nodelist, t.qty) };
    }
}

/// The mass (or energy) moved into each receiver of the `terms`, scaled by
/// `eqnsclfac` (mvt_update_qmfrommvr, the fc of an exchange's mover).
///
/// # Safety
/// The arrays of each term hold the sizes it gives.
pub unsafe fn run_receiver_stage(terms: &[MvtTermArgs], eqnsclfac: f64) {
    for t in terms {
        if t.nlist == 0 || t.qmfrommvr.is_null() {
            continue;
        }
        unsafe {
            tsp_mvt_rs_qmfrommvr(t.nlist, t.id2, t.flow, t.qty, eqnsclfac, t.nrc, t.qmfrommvr)
        };
    }
}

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
