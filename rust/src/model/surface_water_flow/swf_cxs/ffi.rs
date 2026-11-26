//! C entry points for SwfCxsModule.
//!
//! # Safety
//! With CXS input (`inunit` nonzero), `iacross` holds `nsections + 1`
//! values and the point arrays `npoints` values; otherwise they may be
//! null.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Cxs;
use crate::model::model_utilities::boundary_package::ffi::values;
use crate::model::model_utilities::discretization_base::ffi::size;

#[repr(C)]
pub struct CxsArgs {
    inunit: i32,
    nsections: i32,
    npoints: i32,
    iacross: *const i32,
    xfraction: *const f64,
    height: *const f64,
    manfraction: *const f64,
}

pub(crate) unsafe fn cxs(a: &CxsArgs) -> Cxs<'_> {
    unsafe {
        let (ns, np) = if a.inunit == 0 {
            (0, 0)
        } else {
            (size(a.nsections) + 1, size(a.npoints))
        };
        Cxs {
            inunit: a.inunit,
            iacross: values(a.iacross, ns),
            xfraction: values(a.xfraction, np),
            height: values(a.height, np),
            manfraction: values(a.manfraction, np),
        }
    }
}

/// See `Cxs::area`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_area(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
    depth: f64,
) -> f64 {
    unsafe { cxs(&*a).area(idcxs, width, depth) }
}

/// See `Cxs::wetted_perimeter`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_wetted_perimeter(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
    depth: f64,
) -> f64 {
    unsafe { cxs(&*a).wetted_perimeter(idcxs, width, depth) }
}

/// See `Cxs::roughness`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_roughness(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
    depth: f64,
    rough: f64,
) -> f64 {
    unsafe { cxs(&*a).roughness(idcxs, width, depth, rough) }
}

/// See `Cxs::conveyance`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_conveyance(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
    depth: f64,
    rough: f64,
) -> f64 {
    unsafe { cxs(&*a).conveyance(idcxs, width, depth, rough) }
}

/// See `Cxs::hydraulic_radius`; the area is used when `iarea` is set.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_hydraulic_radius(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
    depth: f64,
    area: f64,
    iarea: i32,
) -> f64 {
    let area = if iarea != 0 { Some(area) } else { None };
    unsafe { cxs(&*a).hydraulic_radius(idcxs, width, depth, area) }
}

/// See `Cxs::wetted_top_width`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_wetted_top_width(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
    depth: f64,
) -> f64 {
    unsafe { cxs(&*a).wetted_top_width(idcxs, width, depth) }
}

/// See `Cxs::maximum_top_width`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_cxs_rs_maximum_top_width(
    a: *const CxsArgs,
    idcxs: i32,
    width: f64,
) -> f64 {
    unsafe { cxs(&*a).maximum_top_width(idcxs, width) }
}
