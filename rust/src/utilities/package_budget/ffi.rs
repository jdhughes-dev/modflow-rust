//! C entry points for PackageBudgetModule.
//!
//! # Safety
//! The arrays hold `nbound` entries, with `src_naux` and `naux` auxiliary
//! values for each.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::copy_values;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// Copy `nbound` entries read from a budget file.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn pb_rs_copy_values(
    nbound: i32,
    src_nodelist: *const i32,
    src_flow: *const f64,
    src_naux: i32,
    src_auxvar: *const f64,
    nodelist: *mut i32,
    flow: *mut f64,
    naux: i32,
    auxvar: *mut f64,
) {
    let (nb, sna, na) = (size(nbound), size(src_naux), size(naux));
    unsafe {
        copy_values(
            values(src_nodelist, nb),
            values(src_flow, nb),
            values(src_auxvar, sna * nb),
            sna,
            values_mut(nodelist, nb),
            values_mut(flow, nb),
            values_mut(auxvar, na * nb),
            na,
        )
    }
}
