//! The order of the stages of a numerical solution in a time step
//! (sln_ca, prepareSolve, solve, and finalizeSolve of NumericalSolution.f90).
//!
//! Rust decides when: which stages advance, solve, and finalize the
//! solution, in which order, which of them an outer iteration runs given
//! its settings and whether it has closed so far, and whether to start
//! another outer iteration. The Fortran runs each stage over the
//! solution's models and exchanges, and writes the tables and messages.
//! The stages of `solve` and `finalizeSolve` are also those a BMI caller
//! runs one at a time (prepare_solve, solve, and finalize_solve of
//! mf6xmi.F90).

// Stage codes, shared with NumericalSolution.f90 (STAGE_ and the same name
// there).

// Advance the solution (prepareSolve)
pub const SYNC_BFR_EXG_AD: i32 = 1;
pub const EXG_AD: i32 = 2;
pub const MODEL_AD: i32 = 3;
pub const SLN_AD: i32 = 4;

// Solve the solution in a time step (sln_ca)
pub const PREPARE_SOLVE: i32 = 11;
pub const VALIDATE_MESSAGE: i32 = 12;
pub const OUTER_ITERATIONS: i32 = 13;
pub const FINALIZE_SOLVE: i32 = 14;

// An outer iteration (solve)
pub const BACKTRACK: i32 = 21;
pub const FORMULATE_START: i32 = 22;
pub const BUILD: i32 = 23;
pub const PTC: i32 = 24;
pub const MODEL_NR: i32 = 25;
pub const FORMULATE_STOP: i32 = 26;
pub const DV_SCALE: i32 = 27;
pub const LINEAR_SOLVE: i32 = 28;
pub const CHECK_CONVERGENCE: i32 = 29;
pub const EXG_CC: i32 = 30;
pub const MODEL_CC: i32 = 31;
pub const PACKAGE_CONVERGENCE: i32 = 32;
pub const UNDERRELAX: i32 = 33;
pub const CALCDX: i32 = 34;
pub const NEWTON_UR: i32 = 35;
pub const CSV_OUTER: i32 = 36;
pub const CSV_INNER: i32 = 37;
pub const DV_UNSCALE: i32 = 38;

// Finalize the solution (finalizeSolve)
pub const OUTER_TABLE_FINALIZE: i32 = 41;
pub const CONVERGENCE_MESSAGE: i32 = 42;
pub const CONVERGENCE_SUMMARY: i32 = 43;
pub const GROUP_FAILED: i32 = 44;
pub const FLOWS_START: i32 = 45;
pub const MODEL_CQ: i32 = 46;
pub const EXG_CQ: i32 = 47;
pub const FLOWS_STOP: i32 = 48;
pub const BUDGETS_START: i32 = 49;
pub const MODEL_BD: i32 = 50;
pub const EXG_BD: i32 = 51;
pub const BUDGETS_STOP: i32 = 52;

// Simulation modes (ConstantsModule)
const MVALIDATE: i32 = 0;
const MNORMAL: i32 = 1;

// Print options (PRINT_OPTION of the IMS)
const PRINT_NONE: i32 = 0;
const PRINT_ALL: i32 = 2;

/// The settings of a solution that decide the stages of an outer iteration
/// and of finalizing it.
#[repr(C)]
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct SolveSettings {
    /// number of backtracking iterations, 0 without backtracking
    pub numtrack: i32,
    /// 1 to scale the dependent variable and right-hand side
    pub idv_scale: i32,
    /// under-relaxation method, 0 for none
    pub nonmeth: i32,
    /// unit of the outer iteration CSV file, 0 for none
    pub icsvouterout: i32,
    /// unit of the inner iteration CSV file, 0 for none
    pub icsvinnerout: i32,
    /// print option of the iteration summaries
    pub iprims: i32,
}

/// The stages that advance a solution: the exchanges, after the
/// synchronization before them, then the models, then the solution.
pub fn prepare_stages() -> Vec<i32> {
    vec![SYNC_BFR_EXG_AD, EXG_AD, MODEL_AD, SLN_AD]
}

/// The stages that solve a solution in a time step in simulation mode
/// `isim_mode`: advance it, then in validation mode only say the matrix is
/// not assembled; in normal mode run the outer iterations and finalize;
/// otherwise nothing more.
pub fn ca_stages(isim_mode: i32) -> Vec<i32> {
    match isim_mode {
        MVALIDATE => vec![PREPARE_SOLVE, VALIDATE_MESSAGE],
        MNORMAL => vec![PREPARE_SOLVE, OUTER_ITERATIONS, FINALIZE_SOLVE],
        _ => vec![PREPARE_SOLVE],
    }
}

/// Whether to start another outer iteration, moving `kiter` to it: the
/// first, or the next while the last did not close (`icnvg` is not 1),
/// up to `mxiter`. After the last, `kiter` is `mxiter` + 1, as after the
/// Fortran loop.
pub fn next_outer(kiter: &mut i32, mxiter: i32, icnvg: i32) -> bool {
    if *kiter > 0 && icnvg == 1 {
        return false;
    }
    *kiter += 1;
    *kiter <= mxiter
}

// The stages an outer iteration may run, in order
const SOLVE_ORDER: [i32; 18] = [
    BACKTRACK,
    FORMULATE_START,
    BUILD,
    PTC,
    MODEL_NR,
    FORMULATE_STOP,
    DV_SCALE,
    LINEAR_SOLVE,
    CHECK_CONVERGENCE,
    EXG_CC,
    MODEL_CC,
    PACKAGE_CONVERGENCE,
    UNDERRELAX,
    CALCDX,
    NEWTON_UR,
    CSV_OUTER,
    CSV_INNER,
    DV_UNSCALE,
];

/// Whether an outer iteration runs `stage`, given the settings and whether
/// the iteration has closed so far (`icnvg` is 1): backtracking when it is
/// used; the scaling when set; the package check of an iteration that
/// closed; the under-relaxation (or, without one, the change) and the
/// Newton under-relaxation of one that did not; the CSV records when the
/// files are written.
fn solve_runs(stage: i32, s: &SolveSettings, icnvg: i32) -> bool {
    match stage {
        BACKTRACK => s.numtrack > 0,
        DV_SCALE | DV_UNSCALE => s.idv_scale != 0,
        PACKAGE_CONVERGENCE => icnvg == 1,
        UNDERRELAX => icnvg != 1 && s.nonmeth != 0,
        CALCDX => icnvg != 1 && s.nonmeth == 0,
        NEWTON_UR => icnvg != 1,
        CSV_OUTER => s.icsvouterout > 0,
        CSV_INNER => s.icsvinnerout > 0,
        _ => true,
    }
}

/// The next stage of an outer iteration from position `next` (0-based) of
/// the order, which moves past it; 0 when there are no more. `icnvg` is
/// the iteration's closure flag when asked, as the earlier stages left it.
pub fn solve_stage(s: &SolveSettings, icnvg: i32, next: &mut usize) -> i32 {
    while *next < SOLVE_ORDER.len() {
        let stage = SOLVE_ORDER[*next];
        *next += 1;
        if solve_runs(stage, s, icnvg) {
            return stage;
        }
    }
    0
}

/// The stages that finalize a solution whose outer iterations closed or
/// not (`icnvg`): the iteration tables when printed, the convergence
/// message, the inner iteration summaries when all are printed, the
/// failure of the solution group when it did not close, then the flows
/// and budgets of the models and exchanges.
pub fn finalize_stages(s: &SolveSettings, icnvg: i32) -> Vec<i32> {
    let mut v = Vec::new();
    if s.iprims != PRINT_NONE {
        v.push(OUTER_TABLE_FINALIZE);
    }
    v.push(CONVERGENCE_MESSAGE);
    if s.iprims == PRINT_ALL {
        v.push(CONVERGENCE_SUMMARY);
    }
    if icnvg == 0 {
        v.push(GROUP_FAILED);
    }
    v.extend([
        FLOWS_START,
        MODEL_CQ,
        EXG_CQ,
        FLOWS_STOP,
        BUDGETS_START,
        MODEL_BD,
        EXG_BD,
        BUDGETS_STOP,
    ]);
    v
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

#[cfg(test)]
mod tests {
    use super::*;

    fn all(s: &SolveSettings, icnvg: i32) -> Vec<i32> {
        let mut next = 0;
        let mut v = Vec::new();
        loop {
            match solve_stage(s, icnvg, &mut next) {
                0 => return v,
                c => v.push(c),
            }
        }
    }

    #[test]
    fn a_plain_iteration_formulates_solves_and_checks() {
        let s = SolveSettings::default();
        assert_eq!(
            all(&s, 0),
            vec![
                FORMULATE_START,
                BUILD,
                PTC,
                MODEL_NR,
                FORMULATE_STOP,
                LINEAR_SOLVE,
                CHECK_CONVERGENCE,
                EXG_CC,
                MODEL_CC,
                CALCDX,
                NEWTON_UR,
            ]
        );
    }

    #[test]
    fn a_closed_iteration_checks_packages_instead_of_relaxing() {
        let s = SolveSettings {
            nonmeth: 3,
            ..Default::default()
        };
        let open = all(&s, 0);
        assert!(open.contains(&UNDERRELAX) && !open.contains(&CALCDX));
        assert!(!open.contains(&PACKAGE_CONVERGENCE));
        let closed = all(&s, 1);
        assert!(closed.contains(&PACKAGE_CONVERGENCE));
        assert!(!closed.contains(&UNDERRELAX) && !closed.contains(&NEWTON_UR));
    }

    #[test]
    fn closure_is_read_when_each_stage_is_asked() {
        // the iteration closes at the package check: no under-relaxation
        let s = SolveSettings::default();
        let mut next = 0;
        while solve_stage(&s, 1, &mut next) != PACKAGE_CONVERGENCE {}
        assert_eq!(solve_stage(&s, 0, &mut next), CALCDX);
    }

    #[test]
    fn settings_add_backtracking_scaling_and_csv_records() {
        let s = SolveSettings {
            numtrack: 5,
            idv_scale: 1,
            icsvouterout: 10,
            icsvinnerout: 11,
            ..Default::default()
        };
        let v = all(&s, 1);
        assert_eq!(v.first(), Some(&BACKTRACK));
        assert_eq!(v.last(), Some(&DV_UNSCALE));
        assert!(v.contains(&DV_SCALE) && v.contains(&CSV_OUTER) && v.contains(&CSV_INNER));
    }

    #[test]
    fn outer_iterations_stop_when_closed_or_at_the_limit() {
        let mut kiter = 0;
        assert!(next_outer(&mut kiter, 2, 0));
        assert!(next_outer(&mut kiter, 2, 0));
        assert!(!next_outer(&mut kiter, 2, 0));
        assert_eq!(kiter, 3);
        let mut kiter = 0;
        assert!(next_outer(&mut kiter, 5, 0));
        assert!(!next_outer(&mut kiter, 5, 1));
        assert_eq!(kiter, 1);
    }

    #[test]
    fn validation_skips_the_outer_iterations() {
        assert_eq!(ca_stages(0), vec![PREPARE_SOLVE, VALIDATE_MESSAGE]);
        assert_eq!(
            ca_stages(1),
            vec![PREPARE_SOLVE, OUTER_ITERATIONS, FINALIZE_SOLVE]
        );
        assert_eq!(ca_stages(2), vec![PREPARE_SOLVE]);
    }

    #[test]
    fn a_failed_solution_fails_its_group_before_the_flows() {
        let s = SolveSettings {
            iprims: 2,
            ..Default::default()
        };
        let v = finalize_stages(&s, 0);
        assert_eq!(
            &v[..4],
            &[
                OUTER_TABLE_FINALIZE,
                CONVERGENCE_MESSAGE,
                CONVERGENCE_SUMMARY,
                GROUP_FAILED
            ]
        );
        let quiet = finalize_stages(&SolveSettings::default(), 1);
        assert_eq!(&quiet[..2], &[CONVERGENCE_MESSAGE, FLOWS_START]);
        assert_eq!(quiet.last(), Some(&BUDGETS_STOP));
    }
}
