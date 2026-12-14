//! C entry points for GeomUtilModule.
//!
//! # Safety
//! `f` holds the 5 values of a frame (origin x, y, z, then the cosine and
//! sine of its rotation) and `p` 3 coordinates.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Frame, from_frame, to_frame};

/// The frame of its 5 values.
fn frame(f: &[f64; 5]) -> Frame {
    Frame {
        xorigin: f[0],
        yorigin: f[1],
        zorigin: f[2],
        cosrot: f[3],
        sinrot: f[4],
    }
}

/// Convert `p` in place to the frame's local coordinates (see `to_frame`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn geom_rs_to_frame(f: *const [f64; 5], p: *mut [f64; 3]) {
    unsafe {
        *p = to_frame(&frame(&*f), *p);
    }
}

/// Convert `p` in place from the frame's local coordinates (see
/// `from_frame`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn geom_rs_from_frame(f: *const [f64; 5], p: *mut [f64; 3]) {
    unsafe {
        *p = from_frame(&frame(&*f), *p);
    }
}
