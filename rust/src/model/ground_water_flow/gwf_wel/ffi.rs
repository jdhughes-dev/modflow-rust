//! C entry points for WelModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values and cell arrays and the model
//! right-hand side `nodes` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Wells, cf, fn_};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};

/// Well rates and reduction options, as the Fortran passes them. The cell
/// type is null when withdrawals are not reduced.
#[repr(C)]
pub struct WellArgs {
    pub(crate) iflowred: i32,
    pub(crate) iflowredlen: i32,
    pub(crate) iafrauxcol: i32,
    pub(crate) flowred: f64,
    pub(crate) q: *const f64,
    pub(crate) icelltype: *const i32,
    pub(crate) top: *const f64,
    pub(crate) bot: *const f64,
}

/// Well arguments as slices.
unsafe fn wells<'a>(w: &'a WellArgs, nb: usize, n: usize) -> Wells<'a> {
    unsafe {
        Wells {
            q: values(w.q, nb),
            iflowred: w.iflowred,
            flowred: w.flowred,
            iflowredlen: w.iflowredlen,
            iafrauxcol: w.iafrauxcol,
            icelltype: values(w.icelltype, n),
            top: values(w.top, n),
            bot: values(w.bot, n),
        }
    }
}

/// Right-hand side term of each well.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_wel_cf(
    args: *const BoundaryArgs,
    wargs: *const WellArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        let w = wells(&*wargs, nb, n);
        cf(
            &boundaries(a),
            &w,
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}

/// Newton-Raphson terms of each reduced withdrawal: update the model `rhs`
/// and return the diagonal term of each well in `amat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_wel_fn(
    args: *const BoundaryArgs,
    wargs: *const WellArgs,
    wrhs: *const f64,
    rhs: *mut f64,
    amat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        let w = wells(&*wargs, nb, n);
        fn_(
            &boundaries(a),
            &w,
            values(wrhs, nb),
            values_mut(rhs, n),
            values_mut(amat, nb),
        );
    }
}
