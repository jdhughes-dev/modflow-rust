//! C entry points for TvsModule.
//!
//! # Safety
//! `ss` and `sy` hold `nodes` values, the input arrays `nodesuser`,
//! `nodeu` and `node` `nrow`, and `status` `2 * nrow`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Tvs;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

#[repr(C)]
pub struct TvsArgs {
    nodes: i32,
    nodesuser: i32,
    iusesy: i32,
    ss: *mut f64,
    sy: *mut f64,
    ss_src: *const f64,
    sy_src: *const f64,
}

/// Apply the changes of the tracked rows; see `Tvs::apply_changes`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_tvs_rs_apply(
    a: *const TvsArgs,
    nrow: i32,
    nodeu: *const i32,
    node: *const i32,
    status: *mut i32,
) {
    unsafe {
        let a = &*a;
        let nodes = size(a.nodes);
        let nu = size(a.nodesuser);
        let nr = size(nrow);
        let mut t = Tvs {
            iusesy: a.iusesy,
            ss: values_mut(a.ss, nodes),
            sy: values_mut(a.sy, nodes),
            ss_src: values(a.ss_src, nu),
            sy_src: values(a.sy_src, nu),
        };
        t.apply_changes(
            values(nodeu, nr),
            values(node, nr),
            values_mut(status, 2 * nr),
        );
    }
}
