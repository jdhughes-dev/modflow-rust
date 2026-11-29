//! C entry points for GeomUtilModule.
//!
//! # Safety
//! `p` holds 3 coordinates and `t` the 5 values of a cumulative transform.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Affine, compose, transform};

/// A transform's arguments, each flag nonzero if the value is given.
#[repr(C)]
pub struct AffineArgs {
    xorigin: f64,
    yorigin: f64,
    zorigin: f64,
    sinrot: f64,
    cosrot: f64,
    ixorigin: i32,
    iyorigin: i32,
    izorigin: i32,
    isinrot: i32,
    icosrot: i32,
    invert: i32,
}

/// `v` if its flag is set.
fn given(v: f64, flag: i32) -> Option<f64> {
    if flag != 0 { Some(v) } else { None }
}

/// The transform of the arguments (see `Affine::new`).
fn affine(a: &AffineArgs) -> Affine {
    Affine::new(
        [
            given(a.xorigin, a.ixorigin),
            given(a.yorigin, a.iyorigin),
            given(a.zorigin, a.izorigin),
        ],
        given(a.sinrot, a.isinrot),
        given(a.cosrot, a.icosrot),
    )
}

/// Transform the coordinates `p` in place (see `transform`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn geom_rs_transform(a: *const AffineArgs, p: *mut [f64; 3]) {
    unsafe {
        let a = &*a;
        *p = transform(*p, &affine(a), a.invert != 0);
    }
}

/// Compose a transform onto `t` in place (see `compose`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn geom_rs_compose(a: *const AffineArgs, t: *mut [f64; 5]) {
    unsafe {
        let a = &*a;
        compose(&mut *t, &affine(a), a.invert != 0);
    }
}
