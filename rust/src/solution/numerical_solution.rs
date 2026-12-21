//! Nonlinear iteration kernels of a numerical solution
//! (NumericalSolution.f90): under-relaxation, backtracking, the
//! dependent-variable change and its largest value, and the scaling of the
//! dependent variable; and the decisions of the outer iteration: when to
//! backtrack and stop backtracking, whether an iteration closed, and which
//! change the outer iteration CSV file reports.
//!
//! These are the local computations; a parallel solution combines their
//! results across processes in the Fortran before and after calling them.
//! Cells with `active` below 1 are skipped, and node numbers returned are
//! 1-based.

pub mod driver;
pub mod ffi;
pub mod stages;

use crate::utilities::constants::{DEM15, DEM20, DEM30, DHALF, DONE, DPREC, DSAME, DTHREE, DZERO};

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

/// Backtracking of one outer iteration (sln_backtracking): the Fortran
/// rebuilds the system and computes the residual norm, and this decides
/// whether to reduce the change again.
#[repr(C)]
#[derive(Debug, Default, Clone, PartialEq)]
pub struct Backtracking {
    /// maximum number of backtracks
    pub numtrack: i32,
    /// factor of the previous residual that starts backtracking
    pub btol: f64,
    /// residual below which backtracking stops
    pub res_lim: f64,
    /// residual norm of the previous outer iteration
    pub res_prev: f64,
    /// residual norm of this outer iteration
    pub res_new: f64,
    /// residual norm before backtracking
    pub resin: f64,
    /// why backtracking stopped: 1 residual reduced, 2 too many backtracks,
    /// 4 change below the closure criterion, 0 otherwise
    pub ibflag: i32,
    /// number of backtracks done
    pub ibtcnt: i32,
    /// current backtrack, starting at 1
    pub nb: i32,
}

impl Backtracking {
    /// Record the residual norm of iteration `kiter` before backtracking;
    /// whether to backtrack, which needs a residual that grew by more than
    /// `btol` since the last iteration.
    pub fn begin(&mut self, kiter: i32, res: f64) -> bool {
        self.ibflag = 0;
        self.ibtcnt = 0;
        self.nb = 0;
        self.resin = res;
        if kiter == 1 {
            self.res_prev = res;
            return false;
        }
        self.res_new = res;
        if self.res_new > self.res_prev * self.btol {
            self.nb = 1;
            true
        } else {
            false
        }
    }

    /// After the change is reduced, or not when `btflag` is 0 as it is
    /// already below the closure criterion: whether to compute the residual
    /// of the reduced change.
    pub fn reduced(&mut self, btflag: i32) -> bool {
        if btflag == 0 {
            self.ibflag = 4;
            return false;
        }
        self.ibtcnt = self.nb;
        true
    }

    /// The residual norm of the reduced change; whether to backtrack again.
    pub fn next(&mut self, res: f64) -> bool {
        self.res_new = res;
        if self.nb == self.numtrack {
            self.ibflag = 2;
            return false;
        }
        if self.res_new < self.res_prev * self.btol {
            self.ibflag = 1;
            return false;
        }
        if self.res_new < self.res_lim {
            return false;
        }
        self.nb += 1;
        true
    }

    /// End backtracking: the residual of this iteration is the previous one
    /// of the next.
    pub fn finish(&mut self, kiter: i32) {
        if kiter > 1 {
            self.res_prev = self.res_new;
        }
    }
}

/// Whether the largest dependent-variable change closes the iteration
/// (sln_has_converged and sln_package_convergence).
pub fn has_converged(max_dvc: f64, dvclose: f64) -> bool {
    max_dvc.abs() <= dvclose
}

/// Whether an iteration with Newton under-relaxation closed: the changes of
/// the cells it did not adjust and the largest change are both within the
/// closure criterion (sln_nur_has_converged).
pub fn nur_has_converged(dxold_max: f64, hncg: f64, dvclose: f64) -> bool {
    dxold_max.abs() <= dvclose && hncg.abs() <= dvclose
}

/// What the outer iteration CSV record reports: the largest change of the
/// solution (1), no change (0), or the package change (2).
pub fn outer_csv_source(hncg: f64, dpak: f64) -> i32 {
    if hncg.abs() > dpak.abs() {
        1
    } else if hncg == DZERO && dpak == DZERO {
        0
    } else {
        2
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn backtracking() -> Backtracking {
        Backtracking {
            numtrack: 3,
            btol: 1.1,
            res_lim: 1e-3,
            ..Default::default()
        }
    }

    #[test]
    fn first_iteration_only_records_the_residual() {
        let mut b = backtracking();
        assert!(!b.begin(1, 5.0));
        assert_eq!((b.res_prev, b.resin, b.ibflag, b.ibtcnt), (5.0, 5.0, 0, 0));
        b.finish(1);
        assert_eq!(b.res_prev, 5.0);
    }

    #[test]
    fn backtracks_until_the_residual_drops() {
        let mut b = backtracking();
        b.res_prev = 1.0;
        assert!(b.begin(2, 2.0));
        assert!(b.reduced(1));
        assert!(b.next(1.5));
        assert!(b.reduced(1));
        assert!(!b.next(0.5));
        assert_eq!((b.ibflag, b.ibtcnt), (1, 2));
        b.finish(2);
        assert_eq!(b.res_prev, 0.5);
    }

    #[test]
    fn backtracking_stops_at_its_limits() {
        let mut b = backtracking();
        b.res_prev = 1.0;
        assert!(b.begin(2, 2.0));
        for _ in 0..2 {
            assert!(b.reduced(1));
            assert!(b.next(3.0));
        }
        assert!(b.reduced(1));
        assert!(!b.next(3.0));
        assert_eq!((b.ibflag, b.ibtcnt), (2, 3));

        let mut b = backtracking();
        b.res_prev = 1.0;
        assert!(b.begin(2, 2.0));
        assert!(!b.reduced(0));
        assert_eq!((b.ibflag, b.ibtcnt), (4, 0));
        b.finish(2);
        assert_eq!(b.res_prev, 2.0);

        let mut b = backtracking();
        b.res_prev = 1.0;
        assert!(!b.begin(2, 1.05));
        b.finish(2);
        assert_eq!(b.res_prev, 1.05);
    }

    #[test]
    fn closure_and_csv_source() {
        assert!(has_converged(-0.01, 0.01));
        assert!(!has_converged(0.011, 0.01));
        assert!(nur_has_converged(0.001, -0.01, 0.01));
        assert!(!nur_has_converged(0.02, 0.0, 0.01));
        assert_eq!(outer_csv_source(-2.0, 1.0), 1);
        assert_eq!(outer_csv_source(0.0, 0.0), 0);
        assert_eq!(outer_csv_source(1.0, -1.0), 2);
    }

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

/// Pseudo-transient continuation settings and the state kept between
/// outer iterations (the PTC options and ptcdel and l2norm0 of a
/// NumericalSolutionType).
pub struct Ptc<'a> {
    /// -1 not in the first stress period, 0 never, 1 always (iallowptc)
    pub iallowptc: i32,
    /// 0 for the pseudo-time step from the storage, else from the norms
    pub iptcopt: i32,
    /// initial pseudo-time step, used when positive
    pub ptcdel0: f64,
    /// exponent of the change of the pseudo-time step
    pub ptcexp: f64,
    pub ptcdel: &'a mut f64,
    pub l2norm0: &'a mut f64,
}

/// A line of the PTC output file: the header goes before the values on
/// the first outer iteration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PtcLine {
    pub header: bool,
    pub ptcdel: f64,
    pub l2norm0: f64,
    pub l2norm: f64,
    pub bnorm: f64,
    pub ptcval: f64,
}

// PTC is not used in the first stress period (PTC_FIRST_OFF)
const PTC_FIRST_OFF: i32 = -1;

/// The residual of the system (sln_calc_residual): A x - b in `r`, zero
/// in the inactive rows, with each row summed in column order.
pub fn residual(
    ia: &[i32],
    ja: &[i32],
    amat: &[f64],
    x: &[f64],
    rhs: &[f64],
    active: &[i32],
    r: &mut [f64],
) {
    for irow in 0..rhs.len() {
        let mut y = DZERO;
        for ipos in ia[irow] as usize - 1..ia[irow + 1] as usize - 1 {
            y += amat[ipos] * x[ja[ipos] as usize - 1];
        }
        r[irow] = if active[irow] < 1 {
            DZERO
        } else {
            -rhs[irow] + y
        };
    }
}

/// The residual norm of the system (sln_l2norm): the 2-norm of A x - b
/// over the active rows, summed in row order.
pub fn l2norm(ia: &[i32], ja: &[i32], amat: &[f64], x: &[f64], rhs: &[f64], active: &[i32]) -> f64 {
    let mut n2 = DZERO;
    for irow in 0..rhs.len() {
        let mut y = DZERO;
        for ipos in ia[irow] as usize - 1..ia[irow + 1] as usize - 1 {
            y += amat[ipos] * x[ja[ipos] as usize - 1];
        }
        let r = if active[irow] < 1 {
            DZERO
        } else {
            -rhs[irow] + y
        };
        n2 += r * r;
    }
    n2.sqrt()
}

/// Prepare the system for the linear solve (sln_ls before the solver):
/// save `x` in `xtemp`; give an active row with a near-zero diagonal a
/// diagonal of -1, and an inactive or constant row the identity with its
/// value on the right-hand side; for a symmetric matrix, move the
/// constant columns of active rows to the right-hand side; and add the
/// pseudo-transient continuation terms when `iptc` asks for them and the
/// residual has changed, which clears `iptc` when it has not. Returns the
/// PTC output line, when the terms were added.
#[allow(clippy::too_many_arguments)]
pub fn prepare_system(
    ia: &[i32],
    ja: &[i32],
    amat: &mut [f64],
    rhs: &mut [f64],
    x: &[f64],
    xtemp: &mut [f64],
    active: &[i32],
    symmetric: bool,
    ptc: &mut Ptc,
    iptc: &mut i32,
    ptcf: f64,
    kiter: i32,
    kstp: i32,
    kper: i32,
) -> Option<PtcLine> {
    let neq = rhs.len();
    for ieq in 0..neq {
        xtemp[ieq] = x[ieq];
        let idiag = ia[ieq] as usize - 1;
        if active[ieq] > 0 {
            let diagval = -DONE;
            if amat[idiag].abs() < DEM15 {
                amat[idiag] = diagval;
                rhs[ieq] += diagval * x[ieq];
            }
        } else {
            amat[idiag] = DONE;
            for v in &mut amat[idiag + 1..ia[ieq + 1] as usize - 1] {
                *v = DZERO;
            }
            rhs[ieq] = x[ieq];
        }
    }
    if symmetric {
        for ieq in 0..neq {
            if active[ieq] <= 0 {
                continue;
            }
            for ipos in ia[ieq] as usize - 1..ia[ieq + 1] as usize - 1 {
                let jcol = ja[ipos] as usize - 1;
                if jcol == ieq {
                    continue;
                }
                if active[jcol] < 0 {
                    rhs[ieq] -= amat[ipos] * x[jcol];
                    amat[ipos] = DZERO;
                }
            }
        }
    }
    let iallowptc = if ptc.iallowptc == PTC_FIRST_OFF {
        i32::from(kper > 1)
    } else {
        ptc.iallowptc
    };
    let mut l2 = DZERO;
    if *iptc * iallowptc != 0 {
        l2 = l2norm(ia, ja, amat, x, rhs, active);
        // no terms when the residual has not grown since the last step or
        // changed since the last iteration
        if kiter == 1 {
            if (kper > 1 || kstp > 1) && l2 <= *ptc.l2norm0 {
                *iptc = 0;
            }
        } else if crate::utilities::math_util::is_close(l2, *ptc.l2norm0, DSAME, DZERO) {
            *iptc = 0;
        }
    }
    if *iptc * iallowptc == 0 {
        return None;
    }
    if kiter == 1 {
        if ptc.ptcdel0 > DZERO {
            *ptc.ptcdel = ptc.ptcdel0;
        } else if ptc.iptcopt == 0 {
            // ptcf is the reciprocal of the pseudo-time step
            *ptc.ptcdel = DONE / ptcf;
        } else {
            let mut bnorm = DZERO;
            for ieq in 0..neq {
                if active[ieq] > 0 {
                    bnorm += rhs[ieq] * rhs[ieq];
                }
            }
            *ptc.ptcdel = bnorm.sqrt() / l2;
        }
    } else if l2 > DZERO {
        *ptc.ptcdel *= (*ptc.l2norm0 / l2).powf(ptc.ptcexp);
    } else {
        *ptc.ptcdel = DZERO;
    }
    let ptcval = if *ptc.ptcdel > DZERO {
        DONE / *ptc.ptcdel
    } else {
        DONE
    };
    let mut bnorm = DZERO;
    for ieq in 0..neq {
        if active[ieq] > 0 {
            bnorm += rhs[ieq] * rhs[ieq];
            amat[ia[ieq] as usize - 1] += -ptcval;
            rhs[ieq] -= ptcval * x[ieq];
        }
    }
    let line = PtcLine {
        header: kiter == 1,
        ptcdel: *ptc.ptcdel,
        l2norm0: *ptc.l2norm0,
        l2norm: l2,
        bnorm: bnorm.sqrt(),
        ptcval,
    };
    *ptc.l2norm0 = l2;
    Some(line)
}
