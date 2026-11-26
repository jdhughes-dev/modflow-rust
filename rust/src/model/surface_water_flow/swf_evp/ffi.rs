//! C entry points for SwfEvpModule.
//!
//! # Safety
//! `args` describes the boundaries (see BoundaryArgs). In EvpArgs
//! `evaporation`, `hcof`, and `rhs` hold a value for each boundary, the cell
//! arrays a value for each cell (`length` and `width` none for a 2D grid),
//! and `cxs` the cross sections (see CxsArgs).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Evp;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};

#[repr(C)]
pub struct EvpArgs {
    iflowred: i32,
    reduction_depth: f64,
    evaporation: *const f64,
    xold: *const f64,
    bot: *const f64,
    area: *const f64,
    length: *const f64,
    width: *const f64,
    idcxs: *const i32,
    cxs: CxsArgs,
}

/// See `Evp::cf`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_evp_rs_cf(
    args: *const BoundaryArgs,
    eargs: *const EvpArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let e = &*eargs;
        let (nb, n) = sizes(a);
        let n1d = if e.length.is_null() { 0 } else { n };
        let evp = Evp {
            evaporation: values(e.evaporation, nb),
            iflowred: e.iflowred,
            reduction_depth: e.reduction_depth,
            xold: values(e.xold, n),
            bot: values(e.bot, n),
            area: values(e.area, n),
            length: values(e.length, n1d),
            width: values(e.width, n1d),
            idcxs: values(e.idcxs, n),
            cxs: cxs(&e.cxs),
        };
        evp.cf(&boundaries(a), values_mut(hcof, nb), values_mut(rhs, nb));
    }
}
