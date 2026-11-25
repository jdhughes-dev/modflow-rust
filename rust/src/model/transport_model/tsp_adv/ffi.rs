//! C entry points for TspAdvModule.
//!
//! # Safety
//! `grid` describes the model grid (see GridArgs). In AdvArgs `mask` and
//! `flowja` hold a value for each connection, `ibound` for each cell,
//! `rgrad` three for each connection and `dnm` three for each symmetric
//! connection (both null unless the scheme is UTVD). `cnew`, `rhs`, `gwfsat`,
//! and `thetam` hold a value for each cell, the flows `flowja` of the model,
//! and the matrix additions `nadd` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Adv, MatrixAdds};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid, size};

#[repr(C)]
pub struct AdvArgs {
    iadvwt: i32,
    eqnsclfac: f64,
    mask: *const i32,
    ibound: *const i32,
    flowja: *const f64,
    rgrad: *const [f64; 3],
    dnm: *const [f64; 3],
}

unsafe fn adv<'a>(g: &'a GridArgs, a: &'a AdvArgs) -> Adv<'a> {
    unsafe {
        let grid = grid(g);
        let nodes = grid.nodes;
        let nja = grid.ja.len();
        let njas = grid.hwva.len();
        Adv {
            iadvwt: a.iadvwt,
            eqnsclfac: a.eqnsclfac,
            mask: values(a.mask, nja),
            ibound: values(a.ibound, nodes),
            flowja: values(a.flowja, nja),
            rgrad: values(a.rgrad, nja),
            dnm: values(a.dnm, njas),
            grid,
        }
    }
}

/// Advection terms: add to `rhs` and return the matrix additions in order.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_adv_rs_fc(
    g: *const GridArgs,
    a: *const AdvArgs,
    cnew: *const f64,
    rhs: *mut f64,
    ipos: *mut i32,
    value: *mut f64,
    nadd: i32,
) -> i32 {
    unsafe {
        let adv = adv(&*g, &*a);
        let nodes = adv.grid.nodes;
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nadd)),
            value: values_mut(value, size(nadd)),
            count: 0,
        };
        adv.fc(values(cnew, nodes), values_mut(rhs, nodes), &mut adds);
        adds.count as i32
    }
}

/// Advective flow of each connection, added to `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_adv_rs_cq(
    g: *const GridArgs,
    a: *const AdvArgs,
    cnew: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let adv = adv(&*g, &*a);
        let nodes = adv.grid.nodes;
        let nja = adv.grid.ja.len();
        adv.cq(values(cnew, nodes), values_mut(flowja, nja));
    }
}

/// Largest stable time step; `nrmax` is its cell (1-based), or 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_adv_rs_dt(
    g: *const GridArgs,
    a: *const AdvArgs,
    ats_percel: f64,
    gwfsat: *const f64,
    thetam: *const f64,
    nrmax: *mut i32,
) -> f64 {
    unsafe {
        let adv = adv(&*g, &*a);
        let nodes = adv.grid.nodes;
        let (dtmax, n) = adv.dt(ats_percel, values(gwfsat, nodes), values(thetam, nodes));
        *nrmax = match n {
            Some(n) => n as i32 + 1,
            None => 0,
        };
        dtmax
    }
}
