//! Temporal discretization (tdis.f90): the time step counters, the length
//! of each time step, and the simulation and period times.
//!
//! Period numbers are 1-based, as in the Fortran and the listing file.

pub mod ffi;

use super::ats::{self, AtsRecord};
use crate::utilities::constants::{
    DDYPERYR, DHRPERDAY, DONE, DSECPERDY, DSECPERHR, DSECPERYR, DSIXTY, DZERO,
};
use crate::utilities::guarded_div::guarded_div;

/// Time step counters, flags (1 true, 0 false), and times of the
/// simulation, as the TDIS module variables hold them.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Clock {
    pub kper: i32,
    pub kstp: i32,
    pub readnewdata: i32,
    pub endofperiod: i32,
    pub endofsimulation: i32,
    pub delt: f64,
    pub pertim: f64,
    pub topertim: f64,
    pub totim: f64,
    pub totimc: f64,
    pub totimsav: f64,
    pub pertimsav: f64,
    pub totalsimtime: f64,
}

/// Length, number of time steps, and time step multiplier of each period.
pub struct Periods<'a> {
    pub perlen: &'a [f64],
    pub nstp: &'a [i32],
    pub tsmult: &'a [f64],
}

/// x raised to the integer power m by repeated squaring, in the order of
/// libgcc `__powidf2`, which gfortran calls for a real to an integer power.
pub fn powi(x: f64, m: i32) -> f64 {
    let mut n = m.unsigned_abs();
    let mut x = x;
    let mut y = if n % 2 == 1 { x } else { DONE };
    loop {
        n >>= 1;
        if n == 0 {
            break;
        }
        x *= x;
        if n % 2 == 1 {
            y *= x;
        }
    }
    if m < 0 {
        guarded_div(DONE, y, m < 0)
    } else {
        y
    }
}

/// Length of the first time step of a period: the period length divided
/// by the number of steps (in single precision, as Fortran `float`) when
/// the multiplier is 1, otherwise the first term of the geometric series.
fn first_delt(perlen: f64, nstp: i32, tsmult: f64) -> f64 {
    if tsmult != DONE {
        perlen * (DONE - tsmult) / (DONE - powi(tsmult, nstp))
    } else {
        perlen / (nstp as f32 as f64)
    }
}

/// Advance the period and step counters (tdis_set_counters).
pub fn set_counters(c: &mut Clock) {
    c.readnewdata = 0;
    if c.endofperiod != 0 {
        c.kstp = 1;
        c.kper += 1;
        c.readnewdata = 1;
    } else {
        c.kstp += 1;
    }
}

/// Reset the period times at the first step of a period.
pub fn start_step(c: &mut Clock) {
    if c.kstp == 1 {
        c.pertim = DZERO;
        c.topertim = DZERO;
    }
}

/// Length of the time step of a period without adaptive time stepping
/// (tdis_set_delt); the last step ends the period exactly.
pub fn set_delt(c: &mut Clock, p: &Periods) {
    let k = (c.kper - 1) as usize;
    if c.kstp == 1 {
        c.topertim = c.totim;
        c.delt = first_delt(p.perlen[k], p.nstp[k], p.tsmult[k]);
    } else if c.kstp == p.nstp[k] {
        c.delt = c.topertim + p.perlen[k] - c.totim;
    } else {
        c.delt *= p.tsmult[k];
    }
}

/// Whether the period ends with this step: near its length when the
/// period is adaptive (`ats` is its record), otherwise at its last step.
fn end_of_period(c: &Clock, p: &Periods, ats: Option<&AtsRecord>) -> bool {
    let k = (c.kper - 1) as usize;
    match ats {
        Some(r) => ats::end_of_period(r, c.pertim, p.perlen[k]),
        None => c.kstp == p.nstp[k],
    }
}

/// Set the end of period and end of simulation flags for the current step;
/// a retried step can clear them (tdis_set_end_flags).
fn set_end_flags(c: &mut Clock, p: &Periods, ats: Option<&AtsRecord>) {
    let eop = end_of_period(c, p, ats);
    c.endofperiod = eop as i32;
    c.endofsimulation = (eop && c.kper as usize == p.perlen.len()) as i32;
}

/// Advance the times by `delt` and set the end of period and simulation
/// flags (the end of tdis_set_timestep).
pub fn advance(c: &mut Clock, p: &Periods, ats: Option<&AtsRecord>) {
    c.totimsav = c.totim;
    c.pertimsav = c.pertim;
    c.totimc = c.totimsav;
    c.totim = c.totimsav + c.delt;
    c.pertim = c.pertimsav + c.delt;
    set_end_flags(c, p, ats);
    if c.endofperiod != 0 {
        c.pertim = p.perlen[(c.kper - 1) as usize];
    }
}

/// Retry the time step with length `deltnew` (tdis_delt_reset).
pub fn delt_reset(c: &mut Clock, p: &Periods, ats: Option<&AtsRecord>, deltnew: f64) {
    c.delt = deltnew;
    c.totim = c.totimsav + c.delt;
    c.pertim = c.pertimsav + c.delt;
    set_end_flags(c, p, ats);
    if c.endofsimulation != 0 {
        c.totim = c.totalsimtime;
    }
}

/// Simulation length: the period lengths summed in order.
pub fn total_time(perlen: &[f64]) -> f64 {
    let mut t = DZERO;
    for &len in perlen {
        t += len;
    }
    t
}

/// Time step length, period time, and total time in seconds, minutes,
/// hours, days, and years, or none when the time unit is undefined
/// (tdis_ot).
pub fn time_summary(itmuni: i32, delt: f64, pertim: f64, totim: f64) -> Option<[[f64; 5]; 3]> {
    let cnv = match itmuni {
        1 => DONE,
        2 => DSIXTY,
        3 => DSECPERHR,
        4 => DSECPERDY,
        5 => DSECPERYR,
        _ => return None,
    };
    let mut rows = [[DZERO; 5]; 3];
    for (row, t) in rows.iter_mut().zip([delt, pertim, totim]) {
        let sec = cnv * t;
        let mn = sec / DSIXTY;
        let hr = mn / DSIXTY;
        let dy = hr / DHRPERDAY;
        let yr = dy / DDYPERYR;
        *row = [sec, mn, hr, dy, yr];
    }
    Some(rows)
}

/// A problem found by the timing check (check_tdis_timing), with the
/// period, and for a step too short, the step and its length.
#[derive(Debug, PartialEq)]
pub enum TimingCheck {
    /// fewer than one time step in the period (error)
    NoSteps(i32),
    /// a zero period length (warning; its steps are not checked)
    ZeroLength(i32),
    /// a multiplier of zero or less (error)
    BadMultiplier(i32),
    /// a negative period length (error)
    NegativeLength(i32),
    /// a step too short to advance the time (error)
    StepTooShort { kper: i32, kstp: i32, dt: f64 },
}

/// Check every period, in order; the steps of a period are checked only
/// when its other data are valid and its length is not zero.
pub fn check_timing(p: &Periods) -> Vec<TimingCheck> {
    let mut found = Vec::new();
    let mut tstart = DZERO;
    let mut tend = DZERO;
    for k in 0..p.perlen.len() {
        let kper = k as i32 + 1;
        let mut valid = true;
        if p.nstp[k] <= 0 {
            found.push(TimingCheck::NoSteps(kper));
            valid = false;
        }
        if p.tsmult[k] <= DZERO {
            found.push(TimingCheck::BadMultiplier(kper));
            valid = false;
        }
        if p.perlen[k] < DZERO {
            found.push(TimingCheck::NegativeLength(kper));
            valid = false;
        }
        if !valid {
            continue;
        }
        if p.perlen[k] == DZERO {
            found.push(TimingCheck::ZeroLength(kper));
            continue;
        }
        let mut dt = DZERO;
        for kstp in 1..=p.nstp[k] {
            if kstp == 1 {
                dt = first_delt(p.perlen[k], p.nstp[k], p.tsmult[k]);
            } else {
                dt *= p.tsmult[k];
            }
            tend = tstart + dt;
            if tstart == tend {
                found.push(TimingCheck::StepTooShort { kper, kstp, dt });
                break;
            }
        }
        tstart = tend;
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integer_power_matches_repeated_squaring() {
        assert_eq!(powi(2.0, 10), 1024.0);
        assert_eq!(powi(1.5, 0), 1.0);
        assert_eq!(powi(2.0, -2), 0.25);
        // 1.1^5 as x * (x^2)^2, not ((x * x) * x) * x * x
        let x: f64 = 1.1;
        let x2 = x * x;
        assert_eq!(powi(x, 5), x * (x2 * x2));
    }

    #[test]
    fn steps_of_a_period_end_at_its_length() {
        let p = Periods {
            perlen: &[10.0],
            nstp: &[3],
            tsmult: &[1.2],
        };
        let mut c = Clock {
            endofperiod: 1,
            totalsimtime: 10.0,
            ..Default::default()
        };
        for _ in 0..3 {
            set_counters(&mut c);
            start_step(&mut c);
            set_delt(&mut c, &p);
            advance(&mut c, &p, None);
        }
        assert_eq!((c.kper, c.kstp), (1, 3));
        assert_eq!((c.endofperiod, c.endofsimulation), (1, 1));
        assert_eq!(c.pertim, 10.0);
        assert!((c.totim - 10.0).abs() < 1.0e-12);
    }

    #[test]
    fn timing_problems_are_reported() {
        let ok = Periods {
            perlen: &[1.0, 2.0],
            nstp: &[1, 2],
            tsmult: &[1.0, 1.0],
        };
        assert!(check_timing(&ok).is_empty());
        // every period is checked, after a zero-length one too
        let bad = Periods {
            perlen: &[0.0, 2.0, -1.0],
            nstp: &[1, 0, 1],
            tsmult: &[1.0, 1.0, 0.0],
        };
        assert_eq!(
            check_timing(&bad),
            vec![
                TimingCheck::ZeroLength(1),
                TimingCheck::NoSteps(2),
                TimingCheck::BadMultiplier(3),
                TimingCheck::NegativeLength(3),
            ]
        );
        assert_eq!(total_time(ok.perlen), 3.0);
    }
}
