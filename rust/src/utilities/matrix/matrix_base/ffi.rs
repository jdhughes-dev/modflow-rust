//! C entry points for adding terms to the values of a solution matrix.
//!
//! # Safety
//! `pos` and `val` hold `n` values, `idxglo` `nja`, and `amat` `namat`.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::add_values;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};

/// Add `n` values at model positions `pos` to the matrix values `amat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn matrix_rs_add_values(
    n: i32,
    pos: *const i32,
    val: *const f64,
    nja: i32,
    idxglo: *const i32,
    namat: i32,
    amat: *mut f64,
) {
    let n = n.max(0) as usize;
    unsafe {
        add_values(
            values(pos, n),
            values(val, n),
            values(idxglo, nja.max(0) as usize),
            values_mut(amat, namat.max(0) as usize),
        );
    }
}
