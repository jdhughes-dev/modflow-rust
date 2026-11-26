//! C entry points for SwfCdbModule.
//!
//! # Safety
//! `args` describes the boundaries (see BoundaryArgs). In CdbArgs `idcxs`,
//! `width`, `hcof`, and `rhs` hold a value for each boundary, `bot` a value
//! for each cell, and `cxs` the cross sections (see CxsArgs).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Cdb;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};

#[repr(C)]
pub struct CdbArgs {
    gravconv: f64,
    idcxs: *const i32,
    width: *const f64,
    bot: *const f64,
    cxs: CxsArgs,
}

/// See `Cdb::cf`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cdb_rs_cf(
    args: *const BoundaryArgs,
    cargs: *const CdbArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let c = &*cargs;
        let (nb, n) = sizes(a);
        let cdb = Cdb {
            idcxs: values(c.idcxs, nb),
            width: values(c.width, nb),
            gravconv: c.gravconv,
            bot: values(c.bot, n),
            cxs: cxs(&c.cxs),
        };
        cdb.cf(&boundaries(a), values_mut(hcof, nb), values_mut(rhs, nb));
    }
}
