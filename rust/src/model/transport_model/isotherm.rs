//! Sorption isotherms (Isotherm/LinearIsotherm.f90,
//! FreundlichIsotherm.f90, LangmuirIsotherm.f90, and IsothermEnum.f90).

use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;

pub const SORPTION_OFF: i32 = 0;
pub const SORPTION_LINEAR: i32 = 1;
pub const SORPTION_FREUND: i32 = 2;
pub const SORPTION_LANG: i32 = 3;

/// Constant that limits the Freundlich derivative at zero concentration.
const FREUND_K: f64 = 10.0;

/// An isotherm with its primary coefficient (Kd, Kf, or Kl) and secondary
/// parameter (a for Freundlich, Sbar for Langmuir) of each cell.
pub struct Isotherm<'a> {
    pub isrb: i32,
    pub distcoef: &'a [f64],
    pub sp2: &'a [f64],
}

impl Isotherm<'_> {
    /// Sorbed concentration at cell n.
    pub fn value(&self, c: &[f64], n: usize) -> f64 {
        match self.isrb {
            SORPTION_LINEAR => self.distcoef[n] * c[n],
            SORPTION_FREUND => {
                let kf = self.distcoef[n];
                let a = self.sp2[n];
                let eps = (FREUND_K / (a * kf)).powf(DONE / (a - DONE));
                if c[n] > DZERO {
                    kf * (c[n] + eps).powf(a) - kf * eps.powf(a)
                } else {
                    DZERO
                }
            }
            SORPTION_LANG => {
                let kl = self.distcoef[n];
                let ok = c[n] > DZERO;
                if ok {
                    let denom = DONE + kl * c[n];
                    guarded_div(self.sp2[n] * kl * c[n], denom, ok)
                } else {
                    DZERO
                }
            }
            _ => DZERO,
        }
    }

    /// Derivative of the sorbed concentration with concentration at cell n.
    pub fn derivative(&self, c: &[f64], n: usize) -> f64 {
        match self.isrb {
            SORPTION_LINEAR => self.distcoef[n],
            SORPTION_FREUND => {
                let kf = self.distcoef[n];
                let a = self.sp2[n];
                let eps = (FREUND_K / (a * kf)).powf(DONE / (a - DONE));
                if c[n] > DZERO {
                    a * kf * (c[n] + eps).powf(a - DONE)
                } else {
                    DZERO
                }
            }
            SORPTION_LANG => {
                let kl = self.distcoef[n];
                let ok = c[n] > DZERO;
                if ok {
                    let d = DONE + kl * c[n];
                    let denom = d * d;
                    guarded_div(self.sp2[n] * kl, denom, ok)
                } else {
                    DZERO
                }
            }
            _ => DZERO,
        }
    }
}
