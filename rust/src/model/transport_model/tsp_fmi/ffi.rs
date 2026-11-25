//! C entry points for TspFmiModule.
//!
//! # Safety
//! Cell arrays hold `nodes` values (`ia` one more) and connection arrays
//! `nja` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Fmi;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

#[repr(C)]
pub struct FmiArgs {
    nodes: i32,
    nja: i32,
    eqnsclfac: f64,
    ia: *const i32,
    ja: *const i32,
    gwfflowja: *const f64,
    gwfhead: *const f64,
    gwfsat: *const f64,
}

unsafe fn fmi(a: &FmiArgs) -> Fmi<'_> {
    let nodes = size(a.nodes);
    let nja = size(a.nja);
    unsafe {
        Fmi {
            nodes,
            ia: values(a.ia, nodes + 1),
            ja: values(a.ja, nja),
            gwfflowja: values(a.gwfflowja, nja),
            gwfhead: values(a.gwfhead, nodes),
            gwfsat: values(a.gwfsat, nodes),
            eqnsclfac: a.eqnsclfac,
        }
    }
}

/// Flow residual correction; returns the number of diagonal additions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_fmi_rs_fc(a: *const FmiArgs, ipos: *mut i32, value: *mut f64) -> i32 {
    unsafe {
        let m = fmi(&*a);
        let n = m.nodes;
        m.fc(values_mut(ipos, n), values_mut(value, n)) as i32
    }
}

/// Flow correction rates added to `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_fmi_rs_cq(
    a: *const FmiArgs,
    ibound: *const i32,
    cnew: *const f64,
    flowcorrect: *mut f64,
    flowja: *mut f64,
) {
    unsafe {
        let a = &*a;
        let m = fmi(a);
        let n = m.nodes;
        m.cq(
            values(ibound, n),
            values(cnew, n),
            values_mut(flowcorrect, n),
            values_mut(flowja, size(a.nja)),
        );
    }
}

/// Dry and rewet cells; the counts are returned in `ndry` and `nrewet`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_fmi_rs_active_status(
    a: *const FmiArgs,
    ibound: *mut i32,
    ibdgwfsat0: *mut i32,
    cnew: *mut f64,
    dry: *mut i32,
    rewet: *mut i32,
    ndry: *mut i32,
    nrewet: *mut i32,
) {
    unsafe {
        let m = fmi(&*a);
        let n = m.nodes;
        let (nd, nr) = m.set_active_status(
            values_mut(ibound, n),
            values_mut(ibdgwfsat0, n),
            values_mut(cnew, n),
            values_mut(dry, n),
            values_mut(rewet, n),
        );
        *ndry = nd as i32;
        *nrewet = nr as i32;
    }
}
