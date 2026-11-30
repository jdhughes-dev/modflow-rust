//! C entry points for PrtModule.
//!
//! # Safety
//! `ia` holds nodes + 1 values, `flowja` nja, the cell arrays nodes, and
//! `isto` and `itrm` nsto and ntrm 1-based cell numbers.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{CellMass, mass_budget, max_time, release_action, timed_out};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// The flows, cells of the particles, and mass arrays of a PRT model.
#[repr(C)]
pub struct MassBudgetArgs {
    ia: *const i32,
    flowja: *mut f64,
    isto: *const i32,
    itrm: *const i32,
    masssto: *mut f64,
    massstoold: *const f64,
    masstrm: *mut f64,
    ratesto: *mut f64,
    ratetrm: *mut f64,
    delt: f64,
    nodes: i32,
    nja: i32,
    nsto: i32,
    ntrm: i32,
}

/// Mass flow rates and budget terms (see `mass_budget`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_rs_mass_budget(a: *const MassBudgetArgs) {
    unsafe {
        let a = &*a;
        let nodes = size(a.nodes);
        let cells = |p: *const i32, n: i32| -> Vec<usize> {
            values(p, size(n)).iter().map(|&c| size(c - 1)).collect()
        };
        mass_budget(
            a.delt,
            values(a.ia, nodes + 1),
            &cells(a.isto, a.nsto),
            &cells(a.itrm, a.ntrm),
            values_mut(a.flowja, size(a.nja)),
            &mut CellMass {
                masssto: values_mut(a.masssto, nodes),
                massstoold: values(a.massstoold, nodes),
                masstrm: values_mut(a.masstrm, nodes),
                ratesto: values_mut(a.ratesto, nodes),
                ratetrm: values_mut(a.ratetrm, nodes),
            },
        );
    }
}

/// What to do with a particle on release (see `release_action`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_rs_release_action(
    istatus: i32,
    trelease: f64,
    tstop: f64,
    totimc: f64,
) -> i32 {
    release_action(istatus, trelease, tstop, totimc)
}

/// Time to track a particle to (see `max_time`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_rs_max_time(
    endofsimulation: i32,
    extend: i32,
    tstop: f64,
    totimc: f64,
    delt: f64,
) -> f64 {
    max_time(endofsimulation != 0, extend != 0, tstop, totimc, delt)
}

/// 1 if a particle timed out (see `timed_out`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_rs_timed_out(
    istatus: i32,
    ttrack: f64,
    tstop: f64,
    endofsimulation: i32,
) -> i32 {
    timed_out(istatus, ttrack, tstop, endofsimulation != 0) as i32
}
