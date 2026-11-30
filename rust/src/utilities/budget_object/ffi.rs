//! C entry points for BudgetObjectModule.
//!
//! # Safety
//! Each term's `id1`, `id2`, and `flow` hold `maxlist` values; `cellid`
//! holds `ncv` values, or is null, and `values` `ncv` rows of `ncol`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{FlowTerm, flow_table_rows, ncol};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// A budget term of the flow table.
#[repr(C)]
pub struct FlowTermArgs {
    id1: *const i32,
    id2: *const i32,
    flow: *const f64,
    maxlist: i32,
    nlist: i32,
    ordered: i32,
    fja: i32,
}

/// Rows of the summary of flows (see `flow_table_rows`); returns the
/// number of value columns, or -1 if `ncol` is not it.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budobj_rs_flow_rows(
    terms: *const FlowTermArgs,
    nterms: i32,
    ncv: i32,
    icellid: i32,
    cellid: *mut i32,
    vals: *mut f64,
    nc: i32,
) -> i32 {
    unsafe {
        let ncv = size(ncv);
        let t: Vec<FlowTerm> = values(terms, size(nterms))
            .iter()
            .map(|a| FlowTerm {
                id1: values(a.id1, size(a.maxlist)),
                id2: values(a.id2, size(a.maxlist)),
                flow: values(a.flow, size(a.maxlist)),
                nlist: size(a.nlist).min(size(a.maxlist)),
                ordered: a.ordered != 0,
                fja: a.fja != 0,
            })
            .collect();
        if ncol(&t) != size(nc) {
            return -1;
        }
        let nci = if cellid.is_null() { 0 } else { ncv };
        flow_table_rows(
            &t,
            ncv,
            size(icellid),
            values_mut(cellid, nci),
            values_mut(vals, ncv * size(nc)),
        );
        nc
    }
}
