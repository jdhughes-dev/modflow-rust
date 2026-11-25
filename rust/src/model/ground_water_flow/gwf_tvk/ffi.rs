//! C entry points for TvkModule.
//!
//! # Safety
//! The cell arrays (`k11`, `k22`, `k33`, `nodekchange`) hold `nodes`
//! values, the input arrays `nodesuser`, `nodeu` and `node` `nrow`, and
//! `status` `3 * nrow`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Tvk;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

#[repr(C)]
pub struct TvkArgs {
    nodes: i32,
    nodesuser: i32,
    ik22overk: i32,
    ik33overk: i32,
    k11: *mut f64,
    k22: *mut f64,
    k33: *mut f64,
    nodekchange: *mut i32,
    k11_src: *const f64,
    k22_src: *const f64,
    k33_src: *const f64,
}

/// Apply the changes of the tracked rows; see `Tvk::apply_changes`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_tvk_rs_apply(
    a: *const TvkArgs,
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
        let mut t = Tvk {
            ik22overk: a.ik22overk,
            ik33overk: a.ik33overk,
            k11: values_mut(a.k11, nodes),
            k22: values_mut(a.k22, nodes),
            k33: values_mut(a.k33, nodes),
            nodekchange: values_mut(a.nodekchange, nodes),
            k11_src: values(a.k11_src, nu),
            k22_src: values(a.k22_src, nu),
            k33_src: values(a.k33_src, nu),
        };
        t.apply_changes(
            values(nodeu, nr),
            values(node, nr),
            values_mut(status, 3 * nr),
        );
    }
}
