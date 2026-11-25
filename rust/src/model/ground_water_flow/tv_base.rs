//! Time-varying property changes shared by TVK and TVS (TvBase.f90).

use crate::utilities::constants::DNODATA;

/// Status of one property of one changed row.
pub const TV_UNCHANGED: i32 = 0;
pub const TV_CHANGED: i32 = 1;
/// The new value is out of range (error).
pub const TV_INVALID: i32 = 2;
/// The cell is not in the active model domain (error).
pub const TV_INACTIVE: i32 = 3;
/// The property is not used by the model (TVS SY with no convertible cells;
/// error).
pub const TV_UNUSED: i32 = 4;

/// Copy the input value of a row to its cell, if the row sets one; returns
/// the cell (0-based) or the status when nothing is copied. `nodeu` and
/// `node` are 1-based and `node` may be outside the model.
pub fn set_value(src: &[f64], dst: &mut [f64], nodeu: i32, node: i32) -> Result<usize, i32> {
    if src[nodeu as usize - 1] == DNODATA {
        return Err(TV_UNCHANGED);
    }
    if node < 1 || node as usize > dst.len() {
        return Err(TV_INACTIVE);
    }
    let n = node as usize - 1;
    dst[n] = src[nodeu as usize - 1];
    Ok(n)
}
