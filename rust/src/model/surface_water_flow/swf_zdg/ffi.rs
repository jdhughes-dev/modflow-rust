//! C entry points for SwfZdgModule.
//!
//! # Safety
//! `args` describes the boundaries (see BoundaryArgs). In ZdgArgs `idcxs`,
//! `width`, `slope`, `rough`, `hcof`, and `rhs` hold a value for each
//! boundary, `bot` a value for each cell, and `cxs` the cross sections (see
//! CxsArgs).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Zdg;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};

#[repr(C)]
pub struct ZdgArgs {
    unitconv: f64,
    idcxs: *const i32,
    width: *const f64,
    slope: *const f64,
    rough: *const f64,
    bot: *const f64,
    cxs: CxsArgs,
}

/// See `Zdg::cf`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_zdg_rs_cf(
    args: *const BoundaryArgs,
    zargs: *const ZdgArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let z = &*zargs;
        let (nb, n) = sizes(a);
        let zdg = Zdg {
            idcxs: values(z.idcxs, nb),
            width: values(z.width, nb),
            slope: values(z.slope, nb),
            rough: values(z.rough, nb),
            unitconv: z.unitconv,
            bot: values(z.bot, n),
            cxs: cxs(&z.cxs),
        };
        zdg.cf(&boundaries(a), values_mut(hcof, nb), values_mut(rhs, nb));
    }
}
