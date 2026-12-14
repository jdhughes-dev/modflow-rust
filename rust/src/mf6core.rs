//! Control of the run loop of the simulation (mf6core.f90).
//!
//! Rust decides when: the stages that prepare, run, and finalize a time
//! step and their order, whether a time step whose solution failed is
//! tried again with a shorter step, and whether the run goes on to another
//! time step. The Fortran runs each stage over its lists of models,
//! exchanges, connections, solutions, and solution groups, and writes the
//! messages. The length of a retried step comes from adaptive time
//! stepping (`timing::ats`).

pub mod ffi;

use crate::utilities::sim::converge_reset;
use crate::utilities::sim_variables::SimControl;

// Stage codes, shared with mf6core.f90 (STAGE_ and the same name there).

// Prepare a time step (Mf6PrepareTimestep)
pub const TDIS_COUNTERS: i32 = 1;
pub const IDM_RP: i32 = 2;
pub const MODEL_RP: i32 = 3;
pub const SYNC_BFR_EXG_RP: i32 = 4;
pub const EXG_RP: i32 = 5;
pub const CON_RP: i32 = 6;
pub const SYNC_AFT_CON_RP: i32 = 7;
pub const CONVERGE_RESET: i32 = 8;
pub const MODEL_DT: i32 = 9;
pub const EXG_DT: i32 = 10;
pub const CON_DT: i32 = 11;
pub const SLN_DT: i32 = 12;
pub const EXPORT_PREPARE: i32 = 13;
pub const TDIS_TIMESTEP: i32 = 14;
pub const TS_ADVANCE: i32 = 15;

// Run a try of a time step (Mf6DoTimestep)
pub const SGP_CA: i32 = 21;

// Finalize a time step (Mf6FinalizeTimestep)
pub const MODEL_MESSAGE: i32 = 31;
pub const OUTPUT_START: i32 = 32;
pub const MODEL_OT: i32 = 33;
pub const EXG_OT: i32 = 34;
pub const CON_OT: i32 = 35;
pub const SLN_OT: i32 = 36;
pub const EXPORT_STEP: i32 = 37;
pub const OUTPUT_STOP: i32 = 38;

// Simulation modes (ConstantsModule)
pub const MVALIDATE: i32 = 0;
pub const MNORMAL: i32 = 1;

/// The stages that prepare a time step: advance the time step counters,
/// read and prepare the models, then the exchanges and connections, start
/// the step converged, take the time step limits of each object, set the
/// time step, and advance the time series.
pub fn prepare_stages() -> Vec<i32> {
    vec![
        TDIS_COUNTERS,
        IDM_RP,
        MODEL_RP,
        SYNC_BFR_EXG_RP,
        EXG_RP,
        CON_RP,
        SYNC_AFT_CON_RP,
        CONVERGE_RESET,
        MODEL_DT,
        EXG_DT,
        CON_DT,
        SLN_DT,
        EXPORT_PREPARE,
        TDIS_TIMESTEP,
        TS_ADVANCE,
    ]
}

/// The stages of a try of a time step: solve each solution group, after
/// advancing the time series to the shorter step of a retry.
pub fn do_stages(c: &SimControl) -> Vec<i32> {
    let mut s = Vec::new();
    if c.failed_step_retry > 0 {
        s.push(TS_ADVANCE);
    }
    s.push(SGP_CA);
    s
}

/// The stages that finalize a time step in simulation mode `isim_mode`:
/// in validation mode only the end message of each model; in normal mode
/// the output of the models (with their end messages), exchanges,
/// connections, and solutions, and the export; otherwise none.
pub fn finalize_stages(isim_mode: i32) -> Vec<i32> {
    match isim_mode {
        MVALIDATE => vec![MODEL_MESSAGE],
        MNORMAL => vec![
            OUTPUT_START,
            MODEL_OT,
            EXG_OT,
            CON_OT,
            SLN_OT,
            EXPORT_STEP,
            OUTPUT_STOP,
        ],
        _ => Vec::new(),
    }
}

/// The stage at position `next` (0-based) of `stages`, which moves past
/// it; 0 when there are no more.
pub fn next_stage(stages: &[i32], next: &mut usize) -> i32 {
    match stages.get(*next) {
        Some(&s) => {
            *next += 1;
            s
        }
        None => 0,
    }
}

/// Start the first try of a time step (Mf6DoTimestep).
pub fn begin_timestep(c: &mut SimControl) {
    c.failed_step_retry = 0;
}

/// After a try of the time step: whether to try again, given whether
/// adaptive time stepping is finished trying. A retry starts converged and
/// is counted (Mf6DoTimestep and sim_step_retry).
pub fn retry_timestep(c: &mut SimControl, finished_trying: bool) -> bool {
    if finished_trying {
        return false;
    }
    converge_reset(c);
    c.failed_step_retry += 1;
    true
}

/// Whether the run goes on to another time step: the simulation has not
/// ended and the last time step converged, or failed with CONTINUE
/// (Mf6Run).
pub fn run_continues(endofsimulation: bool, has_converged: bool) -> bool {
    !endofsimulation && has_converged
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failed_tries_are_counted_until_finished() {
        let mut c = SimControl {
            failed_step_retry: 3,
            ..Default::default()
        };
        begin_timestep(&mut c);
        assert_eq!(c.failed_step_retry, 0);
        c.isimcnvg = 0;
        assert!(retry_timestep(&mut c, false));
        assert_eq!((c.failed_step_retry, c.isimcnvg), (1, 1));
        c.isimcnvg = 0;
        assert!(!retry_timestep(&mut c, true));
        assert_eq!((c.failed_step_retry, c.isimcnvg), (1, 0));
    }

    #[test]
    fn a_retry_advances_the_time_series_before_solving() {
        let mut c = SimControl::default();
        assert_eq!(do_stages(&c), vec![SGP_CA]);
        c.failed_step_retry = 1;
        assert_eq!(do_stages(&c), vec![TS_ADVANCE, SGP_CA]);
    }

    #[test]
    fn only_normal_mode_writes_output() {
        assert_eq!(finalize_stages(MVALIDATE), vec![MODEL_MESSAGE]);
        assert_eq!(finalize_stages(MNORMAL).first(), Some(&OUTPUT_START));
        assert_eq!(finalize_stages(MNORMAL).last(), Some(&OUTPUT_STOP));
        assert!(finalize_stages(2).is_empty());
    }

    #[test]
    fn models_are_prepared_before_exchanges_and_the_step_is_set_last() {
        let s = prepare_stages();
        let at = |code| s.iter().position(|&x| x == code).unwrap();
        assert!(at(MODEL_RP) < at(EXG_RP));
        assert!(at(EXG_RP) < at(CON_RP));
        assert!(at(SLN_DT) < at(TDIS_TIMESTEP));
        assert_eq!(s.last(), Some(&TS_ADVANCE));
    }

    #[test]
    fn stages_are_taken_in_order_until_none_are_left() {
        let s = [MODEL_RP, EXG_RP];
        let mut next = 0;
        assert_eq!(next_stage(&s, &mut next), MODEL_RP);
        assert_eq!(next_stage(&s, &mut next), EXG_RP);
        assert_eq!(next_stage(&s, &mut next), 0);
        assert_eq!(next, 2);
    }

    #[test]
    fn the_run_stops_at_the_end_or_on_failure() {
        assert!(run_continues(false, true));
        assert!(!run_continues(true, true));
        assert!(!run_continues(false, false));
    }
}
