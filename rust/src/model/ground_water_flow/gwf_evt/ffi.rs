//! C entry points for EvtModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values (`pxdp` and `petm` `nseg - 1`
//! for each) and `area` `nodes` values, as described by BoundaryArgs. An
//! array that is not allocated, and `nodesontop` when ET goes to fixed
//! cells, is passed as null.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Evapotranspiration, cf};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// ET input, as the Fortran passes it.
#[repr(C)]
pub struct EvtArgs {
    pub(crate) nseg: i32,
    pub(crate) surface: *const f64,
    pub(crate) rate: *const f64,
    pub(crate) depth: *const f64,
    pub(crate) pxdp: *const f64,
    pub(crate) petm: *const f64,
    pub(crate) petm0: *const f64,
    pub(crate) area: *const f64,
}

/// Diagonal and right-hand side terms of each boundary.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_evt_cf(
    args: *const BoundaryArgs,
    eargs: *const EvtArgs,
    nodesontop: *const i32,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let e = &*eargs;
        let (nb, n) = sizes(a);
        let nseg = (e.nseg.max(1) - 1) as usize;
        let et = Evapotranspiration {
            surface: values(e.surface, nb),
            rate: values(e.rate, nb),
            depth: values(e.depth, nb),
            nseg: e.nseg,
            pxdp: values(e.pxdp, nseg * nb),
            petm: values(e.petm, nseg * nb),
            petm0: values(e.petm0, nb),
            area: values(e.area, n),
        };
        cf(
            &boundaries(a),
            values(nodesontop, nb),
            &et,
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}
