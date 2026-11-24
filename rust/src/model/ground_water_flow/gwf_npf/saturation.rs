//! Cell saturation and Newton-Raphson under-relaxation of the NPF package
//! (sgwf_npf_thksat, cf_default_flow, npf_initial_saturation, npf_nur).

use super::DEFAULT_FLOW;
use crate::utilities::constants::{DONE, DP9, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::smoothing_functions::s_quadratic_saturation;

/// Cell geometry and the options that set how saturation is computed.
pub struct Cells<'a> {
    pub inewton: i32,
    pub satomega: f64,
    pub ibound: &'a [i32],
    pub icelltype: &'a [i32],
    pub top: &'a [f64],
    pub bot: &'a [f64],
}

impl Cells<'_> {
    /// Saturated fraction of cell n at head hn (sgwf_npf_thksat): linear
    /// below the top, or smoothed with Newton-Raphson.
    pub fn thksat(&self, n: usize, hn: f64) -> f64 {
        let (tp, bt) = (self.top[n], self.bot[n]);
        if self.inewton != 0 {
            s_quadratic_saturation(tp, bt, hn, Some(self.satomega))
        } else if hn >= tp {
            DONE
        } else {
            guarded_div(hn - bt, tp - bt, hn < tp)
        }
    }

    /// Saturation of each convertible cell of the default formulation at
    /// the current heads (default_flow_cf); `ia` is 1-based.
    pub fn cf(&self, ia: &[i32], iformulation: &[i32], hnew: &[f64], sat: &mut [f64]) {
        for n in 0..self.ibound.len() {
            if iformulation[ia[n] as usize - 1] != DEFAULT_FLOW {
                continue;
            }
            if self.icelltype[n] != 0 {
                sat[n] = if self.ibound[n] == 0 {
                    DZERO
                } else {
                    self.thksat(n, hnew[n])
                };
            }
        }
    }

    /// Saturation used for the saturated conductance (calc_initial_sat):
    /// full, or from the starting head with THICKSTRT.
    pub fn initial_sat(&self, ithickstartflag: &[i32], strt: &[f64], n: usize) -> f64 {
        if self.ibound[n] != 0 && ithickstartflag[n] != 0 {
            self.thksat(n, strt[n])
        } else {
            DONE
        }
    }

    /// Saturation of each cell at the starting heads
    /// (npf_initial_saturation).
    pub fn initial_saturation(&self, ithickstartflag: &[i32], strt: &[f64], sat: &mut [f64]) {
        for n in 0..self.ibound.len() {
            sat[n] = if self.icelltype[n] != 0 {
                if self.ibound[n] == 0 {
                    DZERO
                } else {
                    self.thksat(n, strt[n])
                }
            } else {
                self.initial_sat(ithickstartflag, strt, n)
            };
        }
    }
}

/// Largest change made by the under-relaxation and its cell (1-based).
pub struct NurResult {
    pub inewtonur: i32,
    pub dxmax: f64,
    pub locmax: i32,
}

/// Move a head below the bottom of a convertible stack most of the way
/// back toward that bottom (npf_nur); `ibotnode` is 1-based.
#[allow(clippy::too_many_arguments)]
pub fn nur(
    ibound: &[i32],
    icelltype: &[i32],
    ibotnode: &[i32],
    bot: &[f64],
    x: &mut [f64],
    xtemp: &[f64],
    dx: &mut [f64],
    r: &mut NurResult,
) {
    for n in 0..ibound.len() {
        if ibound[n] < 1 {
            continue;
        }
        let ibot = ibotnode[n] as usize - 1;
        if icelltype[n] > 0 && icelltype[ibot] > 0 {
            let botm = bot[ibot];
            if x[n] < botm {
                r.inewtonur = 1;
                let xx = xtemp[n] * (DONE - DP9) + botm * DP9;
                let dxx = xx - xtemp[n];
                if dxx.abs() > r.dxmax.abs() {
                    r.locmax = n as i32 + 1;
                    r.dxmax = dxx;
                }
                x[n] = xx;
                dx[n] = xtemp[n] - x[n];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cells<'a>(inewton: i32, ibound: &'a [i32]) -> Cells<'a> {
        Cells {
            inewton,
            satomega: 1.0e-6,
            ibound,
            icelltype: &[1, 1, 0],
            top: &[10.0; 3],
            bot: &[0.0; 3],
        }
    }

    #[test]
    fn saturation_is_the_wetted_fraction() {
        let c = cells(0, &[1, 0, 1]);
        let mut sat = [9.0; 3];
        c.cf(
            &[1, 2, 3, 4],
            &[DEFAULT_FLOW; 3],
            &[2.5, 5.0, 5.0],
            &mut sat,
        );
        assert_eq!(sat, [0.25, 0.0, 9.0]);
        assert_eq!(c.thksat(0, 12.0), 1.0);
        let c = cells(1, &[1, 1, 1]);
        assert_eq!(
            c.thksat(0, 5.0),
            s_quadratic_saturation(10.0, 0.0, 5.0, Some(1.0e-6))
        );
    }

    #[test]
    fn heads_below_the_bottom_are_relaxed() {
        let mut x = [-10.0, 5.0];
        let mut dx = [0.0; 2];
        let mut r = NurResult {
            inewtonur: 0,
            dxmax: 0.0,
            locmax: 0,
        };
        nur(
            &[1, 1],
            &[1, 1],
            &[1, 2],
            &[0.0, 0.0],
            &mut x,
            &[10.0, 5.0],
            &mut dx,
            &mut r,
        );
        let xx = 10.0 * (DONE - DP9);
        assert_eq!(x, [xx, 5.0]);
        assert_eq!(dx, [10.0 - xx, 0.0]);
        assert_eq!((r.inewtonur, r.locmax, r.dxmax), (1, 1, xx - 10.0));
    }
}
