//! Time-varying hydraulic conductivity (gwf-tvk.f90).

pub mod ffi;

use super::tv_base::{TV_CHANGED, TV_INVALID, set_value};
use crate::utilities::constants::DZERO;

/// The NPF conductivities TVK changes and the input values of the period.
pub struct Tvk<'a> {
    pub ik22overk: i32,
    pub ik33overk: i32,
    pub k11: &'a mut [f64],
    pub k22: &'a mut [f64],
    pub k33: &'a mut [f64],
    pub nodekchange: &'a mut [i32],
    pub k11_src: &'a [f64],
    pub k22_src: &'a [f64],
    pub k33_src: &'a [f64],
}

impl Tvk<'_> {
    /// Set K, K22, and K33 of each changed row and flag the cell
    /// (tvk_apply_row_changes with tvk_validate_change). `status` gets the
    /// status of each row's K, K22, and K33, in that order.
    pub fn apply_changes(&mut self, nodeu: &[i32], node: &[i32], status: &mut [i32]) {
        for i in 0..nodeu.len() {
            status[3 * i] = match set_value(self.k11_src, self.k11, nodeu[i], node[i]) {
                Ok(n) => {
                    self.nodekchange[n] = 1;
                    valid(self.k11[n])
                }
                Err(s) => s,
            };
            status[3 * i + 1] = match set_value(self.k22_src, self.k22, nodeu[i], node[i]) {
                Ok(n) => {
                    self.nodekchange[n] = 1;
                    if self.ik22overk == 1 {
                        self.k22[n] *= self.k11[n];
                    }
                    valid(self.k22[n])
                }
                Err(s) => s,
            };
            status[3 * i + 2] = match set_value(self.k33_src, self.k33, nodeu[i], node[i]) {
                Ok(n) => {
                    self.nodekchange[n] = 1;
                    if self.ik33overk == 1 {
                        self.k33[n] *= self.k11[n];
                    }
                    valid(self.k33[n])
                }
                Err(s) => s,
            };
        }
    }
}

/// A conductivity must be greater than zero.
fn valid(k: f64) -> i32 {
    if k <= DZERO { TV_INVALID } else { TV_CHANGED }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::ground_water_flow::tv_base::{TV_INACTIVE, TV_UNCHANGED};
    use crate::utilities::constants::DNODATA;

    #[test]
    fn changes_are_set_scaled_and_checked() {
        let mut k11 = [1.0, 1.0];
        let mut k22 = [1.0, 1.0];
        let mut k33 = [1.0, 1.0];
        let mut flags = [0, 0];
        let mut t = Tvk {
            ik22overk: 0,
            ik33overk: 1,
            k11: &mut k11,
            k22: &mut k22,
            k33: &mut k33,
            nodekchange: &mut flags,
            k11_src: &[2.0, -1.0, 5.0],
            k22_src: &[DNODATA, DNODATA, 5.0],
            k33_src: &[0.5, DNODATA, DNODATA],
        };
        let mut status = [0; 9];
        // the third user cell is not in the model
        t.apply_changes(&[1, 2, 3], &[1, 2, 0], &mut status);
        assert_eq!(
            status,
            [
                TV_CHANGED,
                TV_UNCHANGED,
                TV_CHANGED,
                TV_INVALID,
                TV_UNCHANGED,
                TV_UNCHANGED,
                TV_INACTIVE,
                TV_INACTIVE,
                TV_UNCHANGED,
            ]
        );
        // K33 is a ratio, scaled by the new K
        assert_eq!(k33[0], 1.0);
        assert_eq!(k11, [2.0, -1.0]);
        assert_eq!(flags, [1, 1]);
    }
}
