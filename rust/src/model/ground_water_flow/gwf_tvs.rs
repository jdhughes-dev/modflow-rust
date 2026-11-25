//! Time-varying storage (gwf-tvs.f90).

pub mod ffi;

use super::tv_base::{TV_CHANGED, TV_INVALID, TV_UNUSED, set_value};
use crate::utilities::constants::DZERO;

/// The STO storage properties TVS changes and the input values of the
/// period.
pub struct Tvs<'a> {
    pub iusesy: i32,
    pub ss: &'a mut [f64],
    pub sy: &'a mut [f64],
    pub ss_src: &'a [f64],
    pub sy_src: &'a [f64],
}

impl Tvs<'_> {
    /// Set SS and SY of each changed row (tvs_apply_row_changes with
    /// tvs_validate_change). `status` gets the status of each row's SS and
    /// SY, in that order.
    pub fn apply_changes(&mut self, nodeu: &[i32], node: &[i32], status: &mut [i32]) {
        for i in 0..nodeu.len() {
            status[2 * i] = match set_value(self.ss_src, self.ss, nodeu[i], node[i]) {
                Ok(n) => valid(self.ss[n]),
                Err(s) => s,
            };
            status[2 * i + 1] = match set_value(self.sy_src, self.sy, nodeu[i], node[i]) {
                Ok(n) => {
                    if self.iusesy != 1 {
                        TV_UNUSED
                    } else {
                        valid(self.sy[n])
                    }
                }
                Err(s) => s,
            };
        }
    }
}

/// A storage property must not be negative.
fn valid(s: f64) -> i32 {
    if s < DZERO { TV_INVALID } else { TV_CHANGED }
}
