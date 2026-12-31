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

/// Add the user node (1-based) of each row of a period to `tracked`, the
/// nodes ever set in the order first set, without duplicates (rp); returns
/// the rows (1-based) whose cell is not one of the grid's `nodeu_count`.
pub fn track_rows(nodeu: &[i32], nodeu_count: i32, tracked: &mut Vec<i32>) -> Vec<usize> {
    let mut seen: std::collections::HashSet<i32> = tracked.iter().copied().collect();
    let mut bad = Vec::new();
    for (n, &nu) in nodeu.iter().enumerate() {
        if nu < 1 || nu > nodeu_count {
            bad.push(n + 1);
            continue;
        }
        if seen.insert(nu) {
            tracked.push(nu);
        }
    }
    bad
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rows_are_tracked_once_in_first_set_order() {
        let mut tracked = vec![4];
        let bad = track_rows(&[2, 4, 9, 2, -1, 1], 8, &mut tracked);
        assert_eq!(tracked, [4, 2, 1]);
        assert_eq!(bad, [3, 5]);
    }
}
