//! The order of the stages of a GWF model (gwf.f90).
//!
//! Rust decides which package routines run in the read-and-prepare
//! (`gwf_rp`), advance (`gwf_ad`), calculate-coefficients (`gwf_cf`),
//! fill-coefficients (`gwf_fc`), flow (`gwf_cq`), budget (`gwf_bd`), and
//! output (`gwf_ot`) stages, in which order, and which Newton-Raphson terms
//! are added. The Fortran runs the list of stages it is given.

pub mod ffi;

// Stage codes, shared with gwf.f90. A boundary package stage also names the
// package (1-based) in the boundary package list.
pub const NPF_CF: i32 = 1;
pub const BUY_CF: i32 = 2;
pub const BND_CF: i32 = 3;
pub const BUY_CF_BND: i32 = 4;
/// The NPF wetting and drying messages and errors the Fortran writes after
/// Rust ran NPF_CF.
pub const NPF_CF_MSG: i32 = 5;
pub const NPF_FC: i32 = 11;
pub const BUY_FC: i32 = 12;
pub const HFB_FC: i32 = 13;
pub const GNC_FC: i32 = 14;
pub const STO_FC: i32 = 15;
pub const CSUB_FC: i32 = 16;
pub const MVR_FC: i32 = 17;
pub const BND_FC: i32 = 18;
/// The CSUB error check the Fortran makes after Rust ran CSUB_FC.
pub const CSUB_CHECK: i32 = 19;
pub const NPF_FN: i32 = 21;
pub const BUY_FN: i32 = 22;
pub const GNC_FN: i32 = 23;
pub const STO_FN: i32 = 24;
pub const CSUB_FN: i32 = 25;
pub const BND_FN: i32 = 26;
/// Zero the flows between cells, before the packages add theirs.
pub const FLOWJA_ZERO: i32 = 30;
pub const NPF_CQ: i32 = 31;
pub const BUY_CQ: i32 = 32;
pub const HFB_CQ: i32 = 33;
pub const GNC_CQ: i32 = 34;
pub const STO_CQ: i32 = 35;
pub const CSUB_CQ: i32 = 36;
pub const BND_CQ: i32 = 37;
/// Fill an advanced package's budget object, which the Fortran holds,
/// after Rust ran its flow stage.
pub const BND_BUDOBJ: i32 = 38;
/// Add the flows between cells to the diagonal of each row, which then
/// holds the cell's flow residual.
pub const FLOWJA_DIAGSUM: i32 = 40;
pub const BUDGET_RESET: i32 = 41;
pub const STO_BD: i32 = 42;
pub const CSUB_BD: i32 = 43;
pub const MVR_BD: i32 = 44;
pub const BND_BD: i32 = 45;
/// The NPF specific discharge, after the exchanges added their flows.
pub const NPF_SPDIS: i32 = 46;
// output stages: observations, then saved flows, printed flows, dependent
// variables, and budget summaries
pub const OBS_OT: i32 = 50;
pub const CSUB_OBS_OT: i32 = 51;
pub const BND_OBS_OT: i32 = 52;
pub const STO_SAVE: i32 = 53;
pub const NPF_SAVE: i32 = 54;
pub const CSUB_SAVE: i32 = 55;
pub const BND_SAVE_MODEL: i32 = 56;
pub const BND_SAVE_PACKAGE: i32 = 57;
pub const MVR_SAVE: i32 = 58;
pub const NPF_PRINT: i32 = 59;
pub const GNC_PRINT: i32 = 60;
pub const BND_PRINT_MODEL: i32 = 61;
pub const BND_PRINT_PACKAGE: i32 = 62;
pub const MVR_PRINT: i32 = 63;
pub const CSUB_DV: i32 = 64;
pub const BUY_DV: i32 = 65;
pub const VSC_DV: i32 = 66;
pub const BND_DV: i32 = 67;
/// Save and print the heads (OC); sets the print flag when printed.
pub const OC_OT: i32 = 68;
pub const BND_BDSUMMARY: i32 = 69;
pub const MVR_BDSUMMARY: i32 = 70;
/// Add the rates times the time step length to the budget volumes.
pub const BUDGET_FINALIZE: i32 = 71;
/// Print the model budget table; sets the print flag.
pub const BUDGET_PRINT: i32 = 72;
pub const BUDGET_CSV: i32 = 73;
/// Print the times when heads or a budget were printed.
pub const TIMES_PRINT: i32 = 74;
/// Print that the solution did not converge.
pub const NOT_CONVERGED: i32 = 75;
// read-and-prepare stages
pub const NPF_RP: i32 = 80;
pub const BUY_RP: i32 = 81;
pub const VSC_RP: i32 = 82;
pub const HFB_RP: i32 = 83;
pub const OC_RP: i32 = 84;
pub const STO_RP: i32 = 85;
pub const CSUB_RP: i32 = 86;
pub const MVR_RP: i32 = 87;
pub const BND_RP: i32 = 88;
pub const BND_RP_LOG: i32 = 89;
pub const BND_RP_OBS: i32 = 90;
/// CSUB observations of the period, after Rust reads CSUB's period input
pub const CSUB_RP_OBS: i32 = 92;
/// Check whether the stress period is steady state.
pub const STEADY_CHECK: i32 = 91;
// advance stages
pub const VSC_AD: i32 = 100;
pub const NPF_AD: i32 = 101;
pub const STO_AD: i32 = 102;
pub const CSUB_AD: i32 = 103;
pub const BUY_AD: i32 = 104;
pub const MVR_AD: i32 = 105;
pub const BND_AD: i32 = 106;
pub const VSC_AD_BND: i32 = 107;
/// Check the boundary package's values (CHECK option of the simulation).
pub const BND_CK: i32 = 108;
pub const OBS_AD: i32 = 109;
/// Store the errors Rust found when it checked a boundary package's values
/// (BND_CK), which the model keeps until the next check.
pub const BND_CK_MSG: i32 = 110;

/// The packages of a GWF model: the input unit of each (zero when the
/// package is not used), the number of boundary packages, and the
/// Newton-Raphson flags of NPF, STO, and CSUB.
#[repr(C)]
pub struct GwfPackages {
    pub innpf: i32,
    pub inbuy: i32,
    pub inhfb: i32,
    pub ingnc: i32,
    pub insto: i32,
    pub incsub: i32,
    pub inmvr: i32,
    pub nbnd: i32,
    pub npf_inewton: i32,
    pub sto_inewton: i32,
    pub csub_inewton: i32,
    pub invsc: i32,
    pub inoc: i32,
}

/// A stage to run: its code and, for a boundary package stage, the
/// package number (1-based); zero otherwise.
#[derive(Debug, PartialEq, Clone, Copy)]
pub struct Stage {
    pub code: i32,
    pub ip: i32,
}

fn stage(code: i32) -> Stage {
    Stage { code, ip: 0 }
}

/// The read-and-prepare stages (gwf_rp): those of each package in use,
/// then the read, log, and observation stages of each boundary package,
/// then the steady-state check; none unless new data are read this time
/// step (`readnewdata`).
pub fn rp_stages(p: &GwfPackages, readnewdata: bool) -> Vec<Stage> {
    let mut s = Vec::new();
    if !readnewdata {
        return s;
    }
    for (inunit, code) in [
        (p.innpf, NPF_RP),
        (p.inbuy, BUY_RP),
        (p.invsc, VSC_RP),
        (p.inhfb, HFB_RP),
        (p.inoc, OC_RP),
        (p.insto, STO_RP),
        (p.incsub, CSUB_RP),
        (p.inmvr, MVR_RP),
    ] {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for ip in 1..=p.nbnd {
        for code in [BND_RP, BND_RP_LOG, BND_RP_OBS] {
            s.push(Stage { code, ip });
        }
    }
    s.push(stage(STEADY_CHECK));
    s
}

/// The advance stages (gwf_ad): those of each package in use, then each
/// boundary package with its VSC terms and, when the simulation checks
/// its input (`isimcheck`), its check, then the observations.
pub fn ad_stages(p: &GwfPackages, isimcheck: bool) -> Vec<Stage> {
    let mut s = Vec::new();
    for (inunit, code) in [
        (p.invsc, VSC_AD),
        (p.innpf, NPF_AD),
        (p.insto, STO_AD),
        (p.incsub, CSUB_AD),
        (p.inbuy, BUY_AD),
        (p.inmvr, MVR_AD),
    ] {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for ip in 1..=p.nbnd {
        s.push(Stage { code: BND_AD, ip });
        if p.invsc > 0 {
            s.push(Stage {
                code: VSC_AD_BND,
                ip,
            });
        }
        if isimcheck {
            s.push(Stage { code: BND_CK, ip });
        }
    }
    s.push(stage(OBS_AD));
    s
}

/// Start a time step's heads (gwf_ad): the last heads become the old
/// heads, or on a retry of a failed time step the old heads are restored.
pub fn advance_heads(restore: bool, x: &mut [f64], xold: &mut [f64]) {
    if restore {
        x.copy_from_slice(xold);
    } else {
        xold.copy_from_slice(x);
    }
}

/// The calculate-coefficients stages (gwf_cf): NPF, BUY, then each
/// boundary package followed by its BUY terms.
pub fn cf_stages(p: &GwfPackages) -> Vec<Stage> {
    let mut s = Vec::new();
    if p.innpf > 0 {
        s.push(stage(NPF_CF));
    }
    if p.inbuy > 0 {
        s.push(stage(BUY_CF));
    }
    for ip in 1..=p.nbnd {
        s.push(Stage { code: BND_CF, ip });
        if p.inbuy > 0 {
            s.push(Stage {
                code: BUY_CF_BND,
                ip,
            });
        }
    }
    s
}

/// The fill-coefficients stages (gwf_fc): the standard terms of each
/// package, then the Newton-Raphson terms. `inwtflag` is the solution's
/// Newton-Raphson flag; when it is 1 each package's own flag decides,
/// with `bnd_inewton` holding the flag of each boundary package.
pub fn fc_stages(p: &GwfPackages, inwtflag: i32, bnd_inewton: &[i32]) -> Vec<Stage> {
    let newton = |own: i32| if inwtflag == 1 { own } else { inwtflag };
    let inwt = newton(p.npf_inewton);
    let inwtsto = if p.insto > 0 {
        newton(p.sto_inewton)
    } else {
        inwtflag
    };
    let inwtcsub = if p.incsub > 0 {
        newton(p.csub_inewton)
    } else {
        inwtflag
    };
    let mut s = Vec::new();
    if p.innpf > 0 {
        s.push(stage(NPF_FC));
    }
    if p.inbuy > 0 {
        s.push(stage(BUY_FC));
    }
    if p.inhfb > 0 {
        s.push(stage(HFB_FC));
    }
    if p.ingnc > 0 {
        s.push(stage(GNC_FC));
    }
    if p.insto > 0 {
        s.push(stage(STO_FC));
    }
    if p.incsub > 0 {
        s.push(stage(CSUB_FC));
    }
    if p.inmvr > 0 {
        s.push(stage(MVR_FC));
    }
    for ip in 1..=p.nbnd {
        s.push(Stage { code: BND_FC, ip });
    }
    if p.innpf > 0 && inwt != 0 {
        s.push(stage(NPF_FN));
        if p.inbuy > 0 {
            s.push(stage(BUY_FN));
        }
    }
    if p.ingnc > 0 && inwt != 0 {
        s.push(stage(GNC_FN));
    }
    if p.insto > 0 && inwtsto != 0 {
        s.push(stage(STO_FN));
    }
    if p.incsub > 0 && inwtcsub != 0 {
        s.push(stage(CSUB_FN));
    }
    for ip in 1..=p.nbnd {
        if newton(bnd_inewton[ip as usize - 1]) != 0 {
            s.push(Stage { code: BND_FN, ip });
        }
    }
    s
}

/// The flow stages (gwf_cq): zero the flows, add the flows of NPF, BUY,
/// HFB, GNC, STO, and CSUB, then for each boundary package calculate its
/// terms again for the final heads, with their BUY terms, and add its
/// flows.
pub fn cq_stages(p: &GwfPackages) -> Vec<Stage> {
    let mut s = vec![stage(FLOWJA_ZERO)];
    let used = [
        (p.innpf, NPF_CQ),
        (p.inbuy, BUY_CQ),
        (p.inhfb, HFB_CQ),
        (p.ingnc, GNC_CQ),
        (p.insto, STO_CQ),
        (p.incsub, CSUB_CQ),
    ];
    for (inunit, code) in used {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for ip in 1..=p.nbnd {
        s.push(Stage { code: BND_CF, ip });
        if p.inbuy > 0 {
            s.push(Stage {
                code: BUY_CF_BND,
                ip,
            });
        }
        s.push(Stage { code: BND_CQ, ip });
    }
    s
}

/// The budget stages (gwf_bd): finish the flow residuals, reset the
/// budget, add the STO, CSUB, mover, and boundary package terms, and with
/// `icalcspdis` calculate the NPF specific discharge.
pub fn bd_stages(p: &GwfPackages, icalcspdis: i32) -> Vec<Stage> {
    let mut s = vec![stage(FLOWJA_DIAGSUM), stage(BUDGET_RESET)];
    let used = [(p.insto, STO_BD), (p.incsub, CSUB_BD), (p.inmvr, MVR_BD)];
    for (inunit, code) in used {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for ip in 1..=p.nbnd {
        s.push(Stage { code: BND_BD, ip });
    }
    if p.innpf > 0 && icalcspdis != 0 {
        s.push(stage(NPF_SPDIS));
    }
    s
}

/// The output stages (gwf_ot): observations, saved and then printed model
/// and package flows, dependent variables, heads, and budget summaries.
/// The model budget table is printed when `ibudfl` is set; TIMES_PRINT is
/// left to the Fortran only if heads or a budget were printed.
pub fn ot_stages(p: &GwfPackages, ibudfl: i32, icnvg: i32) -> Vec<Stage> {
    let mut s = vec![stage(OBS_OT)];
    if p.incsub > 0 {
        s.push(stage(CSUB_OBS_OT));
    }
    for ip in 1..=p.nbnd {
        s.push(Stage {
            code: BND_OBS_OT,
            ip,
        });
    }
    // saved flows
    for (inunit, code) in [
        (p.insto, STO_SAVE),
        (p.innpf, NPF_SAVE),
        (p.incsub, CSUB_SAVE),
    ] {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for code in [BND_SAVE_MODEL, BND_SAVE_PACKAGE] {
        for ip in 1..=p.nbnd {
            s.push(Stage { code, ip });
        }
    }
    if p.inmvr > 0 {
        s.push(stage(MVR_SAVE));
    }
    // printed flows
    for (inunit, code) in [(p.innpf, NPF_PRINT), (p.ingnc, GNC_PRINT)] {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for code in [BND_PRINT_MODEL, BND_PRINT_PACKAGE] {
        for ip in 1..=p.nbnd {
            s.push(Stage { code, ip });
        }
    }
    if p.inmvr > 0 {
        s.push(stage(MVR_PRINT));
    }
    // dependent variables
    for (inunit, code) in [(p.incsub, CSUB_DV), (p.inbuy, BUY_DV), (p.invsc, VSC_DV)] {
        if inunit > 0 {
            s.push(stage(code));
        }
    }
    for ip in 1..=p.nbnd {
        s.push(Stage { code: BND_DV, ip });
    }
    s.push(stage(OC_OT));
    // budget summaries
    for ip in 1..=p.nbnd {
        s.push(Stage {
            code: BND_BDSUMMARY,
            ip,
        });
    }
    if p.inmvr > 0 {
        s.push(stage(MVR_BDSUMMARY));
    }
    s.push(stage(BUDGET_FINALIZE));
    if ibudfl != 0 {
        s.push(stage(BUDGET_PRINT));
    }
    s.push(stage(BUDGET_CSV));
    s.push(stage(TIMES_PRINT));
    if icnvg == 0 {
        s.push(stage(NOT_CONVERGED));
    }
    s
}

/// The next stage the Fortran runs, from position `next` (0-based) of
/// `stages`, which moves past it. `run_in_rust` runs a stage it can and
/// returns the stage the Fortran runs in its place: the stage itself when
/// Rust did not run it, a follow-up stage, or None.
pub fn next_stage(
    stages: &[Stage],
    next: &mut usize,
    mut run_in_rust: impl FnMut(Stage) -> Option<Stage>,
) -> Option<Stage> {
    while *next < stages.len() {
        let s = stages[*next];
        *next += 1;
        if let Some(f) = run_in_rust(s) {
            return Some(f);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn packages() -> GwfPackages {
        GwfPackages {
            innpf: 1,
            inbuy: 0,
            inhfb: 0,
            ingnc: 0,
            insto: 1,
            incsub: 0,
            inmvr: 0,
            nbnd: 2,
            npf_inewton: 1,
            sto_inewton: 0,
            csub_inewton: 0,
            invsc: 0,
            inoc: 1,
        }
    }

    #[test]
    fn rp_and_ad_order() {
        let mut p = packages();
        p.nbnd = 1;
        assert!(rp_stages(&p, false).is_empty());
        assert_eq!(
            codes(&rp_stages(&p, true)),
            [
                (NPF_RP, 0),
                (OC_RP, 0),
                (STO_RP, 0),
                (BND_RP, 1),
                (BND_RP_LOG, 1),
                (BND_RP_OBS, 1),
                (STEADY_CHECK, 0)
            ]
        );
        p.invsc = 1;
        assert_eq!(
            codes(&ad_stages(&p, true)),
            [
                (VSC_AD, 0),
                (NPF_AD, 0),
                (STO_AD, 0),
                (BND_AD, 1),
                (VSC_AD_BND, 1),
                (BND_CK, 1),
                (OBS_AD, 0)
            ]
        );
        let (mut x, mut xold) = ([1.0, 2.0], [0.0, 0.0]);
        advance_heads(false, &mut x, &mut xold);
        assert_eq!(xold, [1.0, 2.0]);
        x[0] = 5.0;
        advance_heads(true, &mut x, &mut xold);
        assert_eq!(x, [1.0, 2.0]);
    }

    fn codes(s: &[Stage]) -> Vec<(i32, i32)> {
        s.iter().map(|s| (s.code, s.ip)).collect()
    }

    #[test]
    fn cf_runs_each_boundary_package_with_its_buy_terms() {
        let mut p = packages();
        p.inbuy = 1;
        assert_eq!(
            codes(&cf_stages(&p)),
            [
                (NPF_CF, 0),
                (BUY_CF, 0),
                (BND_CF, 1),
                (BUY_CF_BND, 1),
                (BND_CF, 2),
                (BUY_CF_BND, 2)
            ]
        );
    }

    #[test]
    fn next_skips_the_stages_rust_runs() {
        let s = fc_stages(&packages(), 0, &[1, 1]);
        let mut next = 0;
        let mut ran = Vec::new();
        let mut fortran = Vec::new();
        while let Some(st) = next_stage(&s, &mut next, |st| {
            if st.code == STO_FC {
                ran.push(st.code);
                Some(Stage {
                    code: CSUB_CHECK,
                    ip: 0,
                })
            } else if st.code == BND_FC {
                ran.push(st.code);
                None
            } else {
                Some(st)
            }
        }) {
            fortran.push(st.code);
        }
        assert_eq!(ran, [STO_FC, BND_FC, BND_FC]);
        assert_eq!(fortran, [NPF_FC, CSUB_CHECK]);
    }

    #[test]
    fn cq_zeroes_the_flows_then_runs_each_boundary_package_cf_first() {
        let mut p = packages();
        p.inbuy = 1;
        p.nbnd = 1;
        assert_eq!(
            codes(&cq_stages(&p)),
            [
                (FLOWJA_ZERO, 0),
                (NPF_CQ, 0),
                (BUY_CQ, 0),
                (STO_CQ, 0),
                (BND_CF, 1),
                (BUY_CF_BND, 1),
                (BND_CQ, 1)
            ]
        );
    }

    #[test]
    fn bd_adds_each_package_then_the_specific_discharge() {
        let mut p = packages();
        p.inmvr = 1;
        p.nbnd = 1;
        assert_eq!(
            codes(&bd_stages(&p, 1)),
            [
                (FLOWJA_DIAGSUM, 0),
                (BUDGET_RESET, 0),
                (STO_BD, 0),
                (MVR_BD, 0),
                (BND_BD, 1),
                (NPF_SPDIS, 0)
            ]
        );
        assert_eq!(codes(&bd_stages(&p, 0)).last(), Some(&(BND_BD, 1)));
    }

    #[test]
    fn ot_saves_then_prints_then_summarizes() {
        let mut p = packages();
        p.nbnd = 1;
        p.inmvr = 1;
        assert_eq!(
            codes(&ot_stages(&p, 1, 0)),
            [
                (OBS_OT, 0),
                (BND_OBS_OT, 1),
                (STO_SAVE, 0),
                (NPF_SAVE, 0),
                (BND_SAVE_MODEL, 1),
                (BND_SAVE_PACKAGE, 1),
                (MVR_SAVE, 0),
                (NPF_PRINT, 0),
                (BND_PRINT_MODEL, 1),
                (BND_PRINT_PACKAGE, 1),
                (MVR_PRINT, 0),
                (BND_DV, 1),
                (OC_OT, 0),
                (BND_BDSUMMARY, 1),
                (MVR_BDSUMMARY, 0),
                (BUDGET_FINALIZE, 0),
                (BUDGET_PRINT, 0),
                (BUDGET_CSV, 0),
                (TIMES_PRINT, 0),
                (NOT_CONVERGED, 0)
            ]
        );
        let s = codes(&ot_stages(&p, 0, 1));
        assert!(!s.contains(&(BUDGET_PRINT, 0)));
        assert_eq!(s.last(), Some(&(TIMES_PRINT, 0)));
    }

    #[test]
    fn fc_without_newton_has_only_standard_terms() {
        let s = fc_stages(&packages(), 0, &[1, 1]);
        assert_eq!(
            codes(&s),
            [(NPF_FC, 0), (STO_FC, 0), (BND_FC, 1), (BND_FC, 2)]
        );
    }

    #[test]
    fn fc_with_newton_follows_each_package_flag() {
        let s = fc_stages(&packages(), 1, &[0, 1]);
        assert_eq!(
            codes(&s),
            [
                (NPF_FC, 0),
                (STO_FC, 0),
                (BND_FC, 1),
                (BND_FC, 2),
                (NPF_FN, 0),
                (BND_FN, 2)
            ]
        );
    }
}
