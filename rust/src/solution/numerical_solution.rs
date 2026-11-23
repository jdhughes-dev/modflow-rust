//! Nonlinear iteration kernels of a numerical solution
//! (NumericalSolution.f90): under-relaxation, backtracking, the
//! dependent-variable change and its largest value, and the scaling of the
//! dependent variable.
//!
//! These are the local computations; a parallel solution combines their
//! results across processes in the Fortran before and after calling them.
//! Cells with `active` below 1 are skipped, and node numbers returned are
//! 1-based.

pub mod ffi;

use crate::utilities::constants::{DEM20, DEM30, DHALF, DONE, DPREC, DTHREE, DZERO};

/// Under-relaxation methods (NONLINEAR_METHOD / nonmeth).
pub const UR_SIMPLE: i32 = 1;
pub const UR_COOLEY: i32 = 2;
pub const UR_DBD: i32 = 3;

/// Under-relaxation settings and the state kept between outer iterations.
pub struct UnderRelax<'a> {
    pub nonmeth: i32,
    pub gamma: f64,
    pub theta: f64,
    pub akappa: f64,
    pub amomentum: f64,
    /// Cooley: largest change, its weighted average, and the last factor
    pub bigch: &'a mut f64,
    pub bigchold: &'a mut f64,
    pub relaxold: &'a mut f64,
    /// change of each cell before under-relaxation
    pub dxold: &'a mut [f64],
    /// delta-bar-delta: factor, weighted change, and last change of each cell
    pub wsave: &'a mut [f64],
    pub hchold: &'a mut [f64],
    pub deold: &'a mut [f64],
}

/// Under-relax the change from `xtemp` to `x` by the simple, Cooley, or
/// delta-bar-delta method (sln_underrelax); `bigch` is the largest change.
pub fn underrelax(
    ur: &mut UnderRelax,
    kiter: i32,
    bigch: f64,
    active: &[i32],
    x: &mut [f64],
    xtemp: &[f64],
) {
    let neq = x.len();
    match ur.nonmeth {
        UR_SIMPLE => {
            // simple dampening, as in the MODFLOW-2005 PCG solver
            for n in 0..neq {
                if active[n] < 1 {
                    continue;
                }
                let delx = x[n] - xtemp[n];
                ur.dxold[n] = delx;
                x[n] = xtemp[n] + ur.gamma * delx;
            }
        }
        UR_COOLEY => {
            *ur.bigch = bigch;
            let relax;
            if kiter == 1 {
                relax = DONE;
                *ur.relaxold = DONE;
                *ur.bigchold = bigch;
            } else {
                let es = *ur.bigch / (*ur.bigchold * *ur.relaxold);
                let aes = es.abs();
                relax = if es < -DONE {
                    DHALF / aes
                } else {
                    (DTHREE + es) / (DTHREE + aes)
                };
            }
            *ur.relaxold = relax;
            // weighted average of past changes
            *ur.bigchold = (DONE - ur.gamma) * *ur.bigch + ur.gamma * *ur.bigchold;
            if relax < DONE {
                for n in 0..neq {
                    if active[n] < 1 {
                        continue;
                    }
                    let delx = x[n] - xtemp[n];
                    ur.dxold[n] = delx;
                    x[n] = xtemp[n] + relax * delx;
                }
            }
        }
        UR_DBD => {
            for n in 0..neq {
                if active[n] < 1 {
                    continue;
                }
                let mut delx = x[n] - xtemp[n];
                if kiter == 1 {
                    ur.wsave[n] = DONE;
                    ur.hchold[n] = DEM20;
                    ur.deold[n] = DZERO;
                }
                // decrease the factor when the change flips sign, otherwise
                // increase it
                let mut ww = if ur.deold[n] * delx < DZERO {
                    ur.theta * ur.wsave[n]
                } else {
                    ur.wsave[n] + ur.akappa
                };
                if ww > DONE {
                    ww = DONE;
                }
                ur.wsave[n] = ww;
                if kiter == 1 {
                    ur.hchold[n] = delx;
                } else {
                    ur.hchold[n] = (DONE - ur.gamma) * delx + ur.gamma * ur.hchold[n];
                }
                ur.deold[n] = delx;
                ur.dxold[n] = delx;
                let amom = if kiter > 4 { ur.amomentum } else { DZERO };
                delx = delx * ww + amom * ur.hchold[n];
                x[n] = xtemp[n] + delx;
            }
        }
        _ => {}
    }
}

/// Largest change from `xtemp` to `x`, with its sign, and its node, 0 when
/// no active cell changed (sln_get_dxmax).
pub fn dxmax(active: &[i32], x: &[f64], xtemp: &[f64]) -> (f64, i32) {
    let mut nb = 0;
    let mut bigch = DZERO;
    let mut abigch = DZERO;
    for n in 0..x.len() {
        if active[n] < 1 {
            continue;
        }
        let hdif = x[n] - xtemp[n];
        let ahdif = hdif.abs();
        if ahdif > abigch {
            bigch = hdif;
            abigch = ahdif;
            nb = n as i32 + 1;
        }
    }
    (bigch, nb)
}

/// Change from `xtemp` to `x`, zero in inactive cells (sln_calcdx).
pub fn calcdx(active: &[i32], x: &[f64], xtemp: &[f64], dx: &mut [f64]) {
    for n in 0..x.len() {
        dx[n] = if active[n] < 1 {
            DZERO
        } else {
            x[n] - xtemp[n]
        };
    }
}

/// Value of largest magnitude, with its sign; a later value replaces the
/// current one only when larger in magnitude (sln_maxval).
pub fn maxval(v: &[f64]) -> f64 {
    let mut vmax = v[0];
    for &d in &v[1..] {
        let mut denom = vmax.abs();
        if denom == DZERO {
            denom = DPREC;
        }
        if d.abs() / denom > DONE {
            vmax = d;
        }
    }
    vmax
}

/// Whether to backtrack: 1 when the reduced largest change is at least the
/// closure criterion, otherwise 0 (get_backtracking_flag).
pub fn backtracking_flag(
    active: &[i32],
    x: &[f64],
    xtemp: &[f64],
    breduc: f64,
    dvclose: f64,
) -> i32 {
    let mut dx_abs_max = DZERO;
    for n in 0..x.len() {
        if active[n] < 1 {
            continue;
        }
        let dx_abs = (x[n] - xtemp[n]).abs();
        if dx_abs > dx_abs_max {
            dx_abs_max = dx_abs;
        }
    }
    if breduc * dx_abs_max >= dvclose { 1 } else { 0 }
}

/// Reduce the change from `xtemp` to `x` by `breduc` (apply_backtracking).
pub fn apply_backtracking(active: &[i32], x: &mut [f64], xtemp: &[f64], breduc: f64) {
    for n in 0..x.len() {
        if active[n] < 1 {
            continue;
        }
        let delx = breduc * (x[n] - xtemp[n]);
        x[n] = xtemp[n] + delx;
    }
}

/// Divide `x` and `b` by the magnitude of `dscale`, or 1 when it is below
/// 1e-30, which `dscale` then holds (ims_misc_dvscale with IOPT 0).
pub fn dvscale(dscale: &mut f64, x: &mut [f64], b: &mut [f64]) {
    *dscale = dscale.abs();
    if *dscale < DEM30 {
        *dscale = DONE;
    }
    for n in 0..x.len() {
        b[n] /= *dscale;
        x[n] /= *dscale;
    }
}

/// Undo `dvscale` (ims_misc_dvscale with IOPT 1).
pub fn dvunscale(dscale: f64, x: &mut [f64], b: &mut [f64]) {
    for n in 0..x.len() {
        b[n] *= dscale;
        x[n] *= dscale;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn largest_change_keeps_its_sign_and_skips_inactive_cells() {
        let active = [1, 0, 1];
        let x = [1.0, 9.0, -2.0];
        let xtemp = [0.5, 0.0, 0.0];
        assert_eq!(dxmax(&active, &x, &xtemp), (-2.0, 3));
        let mut dx = [0.0; 3];
        calcdx(&active, &x, &xtemp, &mut dx);
        assert_eq!(dx, [0.5, 0.0, -2.0]);
        assert_eq!(maxval(&[0.0, -3.0, 2.0]), -3.0);
    }

    #[test]
    fn backtracking_halves_the_change() {
        let active = [1, 1];
        let mut x = [2.0, 4.0];
        let xtemp = [0.0, 0.0];
        assert_eq!(backtracking_flag(&active, &x, &xtemp, 0.5, 2.0), 1);
        assert_eq!(backtracking_flag(&active, &x, &xtemp, 0.5, 2.5), 0);
        apply_backtracking(&active, &mut x, &xtemp, 0.5);
        assert_eq!(x, [1.0, 2.0]);
    }

    #[test]
    fn delta_bar_delta_first_iteration_keeps_the_change() {
        let (mut bigch, mut bigchold, mut relaxold) = (0.0, 0.0, 0.0);
        let (mut dxold, mut wsave, mut hchold, mut deold) = ([0.0], [0.0], [0.0], [0.0]);
        let mut ur = UnderRelax {
            nonmeth: UR_DBD,
            gamma: 0.0,
            theta: 0.7,
            akappa: 0.1,
            amomentum: 0.0,
            bigch: &mut bigch,
            bigchold: &mut bigchold,
            relaxold: &mut relaxold,
            dxold: &mut dxold,
            wsave: &mut wsave,
            hchold: &mut hchold,
            deold: &mut deold,
        };
        let mut x = [1.0];
        underrelax(&mut ur, 1, 1.0, &[1], &mut x, &[0.0]);
        assert_eq!(x, [1.0]);
        // the change flips sign, so the factor drops to theta
        let mut x = [0.0];
        underrelax(&mut ur, 2, -1.0, &[1], &mut x, &[1.0]);
        assert_eq!(x, [1.0 - 0.7]);
    }

    #[test]
    fn scaling_round_trip() {
        let mut dscale = -4.0;
        let (mut x, mut b) = ([8.0], [2.0]);
        dvscale(&mut dscale, &mut x, &mut b);
        assert_eq!((dscale, x, b), (4.0, [2.0], [0.5]));
        dvunscale(dscale, &mut x, &mut b);
        assert_eq!((x, b), ([8.0], [2.0]));
    }
}
