//! Adaptive time stepping (ats.f90): the length of each time step of an
//! adaptive period, its retry after a failed solution, and the stable time
//! step the models submit.
//!
//! The input is read and checked, and the messages written, in Fortran.

pub mod ffi;

use crate::utilities::constants::{DNODATA, DONE, DSAME, DZERO};

/// Settings of one ATS PERIODDATA record.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AtsRecord {
    pub dt0: f64,
    pub dtmin: f64,
    pub dtmax: f64,
    pub dtadj: f64,
    pub dtfailadj: f64,
}

/// Record (1-based) of each period (1-based), 0 when the period is not
/// adaptive; a later record for the same period wins (ats_process_input).
pub fn process_input(iperats: &[i32], kperats: &mut [i32]) {
    let nper = kperats.len() as i32;
    for (n, &kkper) in iperats.iter().enumerate() {
        if kkper > 0 && kkper <= nper {
            kperats[(kkper - 1) as usize] = n as i32 + 1;
        }
    }
}

/// Time step length requested by a model: `dt` itself, or `dt` divided or
/// multiplied by `dtadj` for a direction `idir` of -1 or 1. The smallest
/// positive request becomes `dtstable`. Returns the request
/// (ats_submit_delt).
pub fn submit_delt(dtadj: f64, dt: f64, idir: Option<i32>, dtstable: &mut f64) -> f64 {
    let mut dt_temp = DZERO;
    match idir {
        Some(idir) => {
            if dtadj > DONE {
                if idir == -1 {
                    dt_temp = dt / dtadj;
                } else if idir == 1 {
                    dt_temp = dt * dtadj;
                }
            }
        }
        None => dt_temp = dt,
    }
    if dt_temp > DZERO && dt_temp < *dtstable {
        *dtstable = dt_temp;
    }
    dt_temp
}

/// Time step length of an adaptive period (ats_set_delt): `dt0` for the
/// first step when given, otherwise the stable step submitted during the
/// last one, limited to `dtmin` and `dtmax` and shortened to end the period
/// when less than `dtmin` would remain.
pub fn set_delt(
    r: &AtsRecord,
    kstp: i32,
    pertim: f64,
    perlen: f64,
    dtstable: &mut f64,
    delt: &mut f64,
) {
    let tstart = pertim;
    if kstp == 1 {
        if r.dt0 != DZERO {
            *delt = r.dt0;
        }
    } else if *dtstable != DNODATA {
        *delt = *dtstable;
        *dtstable = DNODATA;
    }
    if *delt < r.dtmin {
        *delt = r.dtmin;
    }
    if *delt > r.dtmax {
        *delt = r.dtmax;
    }
    if tstart + *delt > perlen - r.dtmin {
        *delt = perlen - tstart;
    }
}

/// Shorten `delt` by `dtfailadj` after a failed solution; true when the
/// shorter step is at least `dtmin` and is to be tried (ats_reset_delt).
pub fn reset_delt(r: &AtsRecord, last_step_failed: i32, delt: &mut f64) -> bool {
    if last_step_failed != 0 && r.dtfailadj > DONE {
        let delt_temp = *delt / r.dtfailadj;
        if delt_temp >= r.dtmin {
            *delt = delt_temp;
            return true;
        }
    }
    false
}

/// Whether the period ends: its time is within roundoff of its length
/// (ats_period_ended).
pub fn period_ended(pertim: f64, perlen: f64) -> bool {
    perlen - pertim < DSAME * DONE.max(perlen.abs())
}

#[cfg(test)]
mod tests {
    use super::*;

    const R: AtsRecord = AtsRecord {
        dt0: 1.0,
        dtmin: 0.1,
        dtmax: 5.0,
        dtadj: 2.0,
        dtfailadj: 4.0,
    };

    #[test]
    fn last_record_for_a_period_wins() {
        let mut kperats = [0; 3];
        process_input(&[2, 4, 2], &mut kperats);
        assert_eq!(kperats, [0, 3, 0]);
    }

    #[test]
    fn step_follows_the_smallest_submission_and_ends_the_period() {
        let mut dtstable = DNODATA;
        assert_eq!(submit_delt(R.dtadj, 3.0, Some(1), &mut dtstable), 6.0);
        assert_eq!(submit_delt(R.dtadj, 3.0, None, &mut dtstable), 3.0);
        assert_eq!(dtstable, 3.0);
        let mut delt = 1.0;
        set_delt(&R, 2, 1.0, 10.0, &mut dtstable, &mut delt);
        assert_eq!((delt, dtstable), (3.0, DNODATA));
        // less than dtmin would remain, so the step ends the period
        set_delt(&R, 3, 8.0, 10.0, &mut dtstable, &mut delt);
        assert_eq!(delt, 2.0);
        assert!(period_ended(8.0 + delt, 10.0));
        assert!(!period_ended(10.0 - 0.05, 10.0));
    }

    #[test]
    fn failed_step_is_retried_until_below_dtmin() {
        let mut delt = 1.0;
        assert!(reset_delt(&R, 1, &mut delt));
        assert_eq!(delt, 0.25);
        assert!(!reset_delt(&R, 1, &mut delt));
        assert_eq!(delt, 0.25);
        assert!(!reset_delt(&R, 0, &mut delt));
    }
}
