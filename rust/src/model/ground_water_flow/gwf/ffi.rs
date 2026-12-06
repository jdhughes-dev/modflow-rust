//! C entry points for the order of the stages of a GWF model.
//!
//! # Safety
//! `bnd_inewton` holds `p.nbnd` values, and `code` and `ip` `maxstage`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{GwfPackages, Stage, cf_stages, fc_stages};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};

/// Write each stage's code and package number; returns the number of
/// stages, or -1 when there are more than `maxstage`.
unsafe fn put(stages: &[Stage], maxstage: i32, code: *mut i32, ip: *mut i32) -> i32 {
    let n = stages.len();
    if n > maxstage.max(0) as usize {
        return -1;
    }
    let (code, ip) = unsafe { (values_mut(code, n), values_mut(ip, n)) };
    for (i, s) in stages.iter().enumerate() {
        code[i] = s.code;
        ip[i] = s.ip;
    }
    n as i32
}

/// The calculate-coefficients stages of a GWF model (gwf_cf).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_cf_stages(
    p: &GwfPackages,
    maxstage: i32,
    code: *mut i32,
    ip: *mut i32,
) -> i32 {
    unsafe { put(&cf_stages(p), maxstage, code, ip) }
}

/// The fill-coefficients stages of a GWF model (gwf_fc).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_fc_stages(
    p: &GwfPackages,
    inwtflag: i32,
    bnd_inewton: *const i32,
    maxstage: i32,
    code: *mut i32,
    ip: *mut i32,
) -> i32 {
    unsafe {
        let bnd = values(bnd_inewton, p.nbnd.max(0) as usize);
        put(&fc_stages(p, inwtflag, bnd), maxstage, code, ip)
    }
}
