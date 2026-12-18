//! The order of the stages of a GWF model (gwf.f90).
//!
//! Rust decides which package routines run in the calculate-coefficients
//! (`gwf_cf`), fill-coefficients (`gwf_fc`), flow (`gwf_cq`), and budget
//! (`gwf_bd`) stages, in which order, and which Newton-Raphson terms are
//! added. The Fortran runs
//! the list of stages it is given.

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
        }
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
