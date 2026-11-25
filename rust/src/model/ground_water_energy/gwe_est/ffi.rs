//! C entry points for GweEstModule.
//!
//! # Safety
//! EstArgs gives each array with its length: the cell arrays hold `nodes`
//! values (`ia` one more), the storage change arrays `nodes` values when
//! their flags are set, and the decay arrays `ndecay`. `cold`, `cnew`,
//! `rhs`, and `ratesto` hold `nodes` values, `ratedcyw` and `ratedcys`
//! `ndecay`, `flowja` `nja`, and the matrix additions `nodes`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Est;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

#[repr(C)]
pub struct EstArgs {
    nodes: i32,
    idcy: i32,
    idcysrc: i32,
    ndecay: i32,
    igwfstrgss: i32,
    igwfstrgsy: i32,
    eqnsclfac: f64,
    delt: f64,
    area: *const f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ibound: *const i32,
    gwfsat: *const f64,
    gwfstrgss: *const f64,
    gwfstrgsy: *const f64,
    porosity: *const f64,
    cps: *const f64,
    rhos: *const f64,
    decay_water: *const f64,
    decay_solid: *const f64,
    decaylastw: *mut f64,
    decaylasts: *mut f64,
}

unsafe fn est(a: &EstArgs) -> Est<'_> {
    let nodes = size(a.nodes);
    let nd = size(a.ndecay);
    let nss = if a.igwfstrgss != 0 { nodes } else { 0 };
    let nsy = if a.igwfstrgsy != 0 { nodes } else { 0 };
    unsafe {
        Est {
            nodes,
            area: values(a.area, nodes),
            top: values(a.top, nodes),
            bot: values(a.bot, nodes),
            ia: values(a.ia, nodes + 1),
            ibound: values(a.ibound, nodes),
            gwfsat: values(a.gwfsat, nodes),
            igwfstrgss: a.igwfstrgss,
            igwfstrgsy: a.igwfstrgsy,
            gwfstrgss: values(a.gwfstrgss, nss),
            gwfstrgsy: values(a.gwfstrgsy, nsy),
            porosity: values(a.porosity, nodes),
            cps: values(a.cps, nodes),
            rhos: values(a.rhos, nodes),
            idcy: a.idcy,
            idcysrc: a.idcysrc,
            decay_water: values(a.decay_water, nd),
            decay_solid: values(a.decay_solid, nd),
            eqnsclfac: a.eqnsclfac,
            delt: a.delt,
        }
    }
}

/// Storage and decay terms: add to `rhs` and return the number of diagonal
/// additions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwe_est_rs_fc(
    a: *const EstArgs,
    cold: *const f64,
    rhs: *mut f64,
    ipos: *mut i32,
    value: *mut f64,
) -> i32 {
    unsafe {
        let a = &*a;
        let m = est(a);
        let n = m.nodes;
        let nd = size(a.ndecay);
        m.fc(
            values(cold, n),
            values_mut(a.decaylastw, nd),
            values_mut(a.decaylasts, nd),
            values_mut(rhs, n),
            values_mut(ipos, n),
            values_mut(value, n),
        ) as i32
    }
}

/// Storage and decay rates added to `flowja`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwe_est_rs_cq(
    a: *const EstArgs,
    cnew: *const f64,
    cold: *const f64,
    ratesto: *mut f64,
    ratedcyw: *mut f64,
    ratedcys: *mut f64,
    flowja: *mut f64,
    nja: i32,
) {
    unsafe {
        let a = &*a;
        let m = est(a);
        let n = m.nodes;
        let nd = size(a.ndecay);
        m.cq(
            values(cnew, n),
            values(cold, n),
            values_mut(ratesto, n),
            values_mut(ratedcyw, nd),
            values_mut(ratedcys, nd),
            values_mut(flowja, size(nja)),
        );
    }
}
