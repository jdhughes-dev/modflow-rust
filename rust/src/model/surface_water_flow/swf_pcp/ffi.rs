//! C entry points for SwfPcpModule.
//!
//! # Safety
//! `args` describes the boundaries (see BoundaryArgs). In PcpArgs
//! `precipitation`, `hcof`, and `rhs` hold a value for each boundary, the
//! cell arrays a value for each cell (`length` and `width` none for a 2D
//! grid), and `cxs` the cross sections (see CxsArgs).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Pcp;
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};

#[repr(C)]
pub struct PcpArgs {
    precipitation: *const f64,
    area: *const f64,
    length: *const f64,
    width: *const f64,
    idcxs: *const i32,
    cxs: CxsArgs,
}

/// See `Pcp::cf`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_pcp_rs_cf(
    args: *const BoundaryArgs,
    pargs: *const PcpArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let p = &*pargs;
        let (nb, n) = sizes(a);
        let n1d = if p.length.is_null() { 0 } else { n };
        let pcp = Pcp {
            precipitation: values(p.precipitation, nb),
            area: values(p.area, n),
            length: values(p.length, n1d),
            width: values(p.width, n1d),
            idcxs: values(p.idcxs, n),
            cxs: cxs(&p.cxs),
        };
        pcp.cf(&boundaries(a), values_mut(hcof, nb), values_mut(rhs, nb));
    }
}
