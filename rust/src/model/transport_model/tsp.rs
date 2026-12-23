//! The stages of a transport model (TransportModelModule, tsp.f90, with
//! gwt_fc and gwe_fc): the fill-coefficients stages a solution run from
//! Rust walks, and the flow, budget, and output stages of a time step.

pub mod ffi;

// The storage package of a transport model: MST (GWT) or EST (GWE)
pub const STO_MST: i32 = 1;
pub const STO_EST: i32 = 2;

// The fill-coefficients stages of a transport model (gwt_fc, gwe_fc),
// shared with tsp.f90 (TSP_ and the same name there): the storage stage
// is MST or EST and the dispersion stage DSP or CND
pub const FMI_FC: i32 = 1;
pub const MVT_FC: i32 = 2;
pub const STO_FC: i32 = 3;
pub const ADV_FC: i32 = 4;
pub const DSP_FC: i32 = 5;
pub const SSM_FC: i32 = 6;
pub const BND_FC: i32 = 7;
// the calculate-coefficients stage of a boundary package (bnd_cf), TSP_BND_CF
pub const BND_CF: i32 = 8;

// The flow (cq), budget (bd), and output (ot) stages of a time step, shared
// with tsp.f90 (TSP_ and the same name there)
pub const FLOWJA_ZERO: i32 = 11;
pub const ADV_CQ: i32 = 12;
pub const DSP_CQ: i32 = 13;
pub const STO_CQ: i32 = 14;
pub const SSM_CQ: i32 = 15;
pub const FMI_CQ: i32 = 16;
pub const BND_CQ: i32 = 17;
pub const FLOWJA_DIAGSUM: i32 = 18;
pub const BUDGET_RESET: i32 = 21;
pub const STO_BD: i32 = 22;
pub const SSM_BD: i32 = 23;
pub const FMI_BD: i32 = 24;
pub const MVT_BD: i32 = 25;
pub const BND_BD: i32 = 26;
pub const OBS_OT: i32 = 31;
pub const BND_OBS_OT: i32 = 32;
pub const STO_SAVE: i32 = 33;
pub const FLOWJA_SAVE: i32 = 34;
pub const FMI_SAVE: i32 = 35;
pub const SSM_SAVE: i32 = 36;
pub const BND_SAVE_MODEL: i32 = 37;
pub const BND_SAVE_PACKAGE: i32 = 38;
pub const MVT_SAVE: i32 = 39;
pub const SSM_PRINT: i32 = 40;
pub const BND_PRINT_MODEL: i32 = 41;
pub const BND_PRINT_PACKAGE: i32 = 42;
pub const MVT_PRINT: i32 = 43;
pub const STO_DV: i32 = 44;
pub const BND_DV: i32 = 45;
pub const OC_OT: i32 = 46;
pub const BND_BDSUMMARY: i32 = 47;
pub const MVT_BDSUMMARY: i32 = 48;
pub const BUDGET_FINALIZE: i32 = 49;
pub const BUDGET_PRINT: i32 = 50;
pub const BUDGET_CSV: i32 = 51;
pub const TIMES_PRINT: i32 = 52;
pub const NOT_CONVERGED: i32 = 53;

/// The packages of a transport model that decide its stages: above 0 (or
/// for dispersion not 0) when the package is in use, the storage package
/// (`isto`, MST or EST), and the number of boundary packages.
pub struct TspPackages {
    pub infmi: i32,
    pub isto: i32,
    pub inmvt: i32,
    pub insto: i32,
    pub inadv: i32,
    pub indsp: i32,
    pub inssm: i32,
    pub nbnd: i32,
}

/// The fill-coefficients stages (gwt_fc, gwe_fc), in order: FMI, MVT,
/// storage, ADV, dispersion, SSM, then each boundary package, as (code,
/// package number), the package number 0 but for a boundary package.
pub fn fc_stages(p: &TspPackages) -> Vec<(i32, i32)> {
    let mut s = vec![(FMI_FC, 0)];
    if p.inmvt > 0 {
        s.push((MVT_FC, 0));
    }
    if p.insto > 0 {
        s.push((STO_FC, 0));
    }
    if p.inadv > 0 {
        s.push((ADV_FC, 0));
    }
    if p.indsp != 0 {
        s.push((DSP_FC, 0));
    }
    if p.inssm > 0 {
        s.push((SSM_FC, 0));
    }
    for ip in 1..=p.nbnd {
        s.push((BND_FC, ip));
    }
    s
}

/// The flow stages (gwt_cq, gwe_cq), in order: zero the flows, ADV,
/// dispersion, storage, SSM, FMI, then each boundary package's cf and cq
/// stages, and last add the face flows to the diagonal (csr_diagsum).
pub fn cq_stages(p: &TspPackages) -> Vec<(i32, i32)> {
    let mut s = vec![(FLOWJA_ZERO, 0)];
    if p.inadv > 0 {
        s.push((ADV_CQ, 0));
    }
    if p.indsp != 0 {
        s.push((DSP_CQ, 0));
    }
    if p.insto > 0 {
        s.push((STO_CQ, 0));
    }
    if p.inssm > 0 {
        s.push((SSM_CQ, 0));
    }
    if p.infmi > 0 {
        s.push((FMI_CQ, 0));
    }
    for ip in 1..=p.nbnd {
        s.push((BND_CF, ip));
        s.push((BND_CQ, ip));
    }
    s.push((FLOWJA_DIAGSUM, 0));
    s
}

/// The budget stages (gwt_bd, gwe_bd), in order: reset the budget, then
/// storage, SSM, FMI, MVT, and each boundary package.
pub fn bd_stages(p: &TspPackages) -> Vec<(i32, i32)> {
    let mut s = vec![(BUDGET_RESET, 0)];
    if p.insto > 0 {
        s.push((STO_BD, 0));
    }
    if p.inssm > 0 {
        s.push((SSM_BD, 0));
    }
    if p.infmi > 0 {
        s.push((FMI_BD, 0));
    }
    if p.inmvt > 0 {
        s.push((MVT_BD, 0));
    }
    for ip in 1..=p.nbnd {
        s.push((BND_BD, ip));
    }
    s
}

/// The output stages (tsp_ot), in order: observations, saved flows,
/// printed flows, dependent variables, and budget summaries, with the
/// model budget table when `ibudfl` is set, the times, and the
/// nonconvergence message when `icnvg` is 0.
pub fn ot_stages(p: &TspPackages, ibudfl: i32, icnvg: i32) -> Vec<(i32, i32)> {
    let mut s = vec![(OBS_OT, 0)];
    let each = |s: &mut Vec<(i32, i32)>, code: i32| {
        for ip in 1..=p.nbnd {
            s.push((code, ip));
        }
    };
    each(&mut s, BND_OBS_OT);
    // saved flows: storage (gwt_ot_flow, gwe_ot_flow), then tsp_ot_flow
    if p.insto > 0 {
        s.push((STO_SAVE, 0));
    }
    s.push((FLOWJA_SAVE, 0));
    if p.infmi > 0 {
        s.push((FMI_SAVE, 0));
    }
    if p.inssm > 0 {
        s.push((SSM_SAVE, 0));
    }
    each(&mut s, BND_SAVE_MODEL);
    each(&mut s, BND_SAVE_PACKAGE);
    if p.inmvt > 0 {
        s.push((MVT_SAVE, 0));
    }
    // printed flows
    if p.inssm > 0 {
        s.push((SSM_PRINT, 0));
    }
    each(&mut s, BND_PRINT_MODEL);
    each(&mut s, BND_PRINT_PACKAGE);
    if p.inmvt > 0 {
        s.push((MVT_PRINT, 0));
    }
    // dependent variables: MST (gwt_ot_dv), then tsp_ot_dv
    if p.insto > 0 && p.isto == STO_MST {
        s.push((STO_DV, 0));
    }
    each(&mut s, BND_DV);
    s.push((OC_OT, 0));
    // budget summaries (tsp_ot_bdsummary)
    each(&mut s, BND_BDSUMMARY);
    if p.inmvt > 0 {
        s.push((MVT_BDSUMMARY, 0));
    }
    s.push((BUDGET_FINALIZE, 0));
    if ibudfl != 0 {
        s.push((BUDGET_PRINT, 0));
    }
    s.push((BUDGET_CSV, 0));
    s.push((TIMES_PRINT, 0));
    if icnvg == 0 {
        s.push((NOT_CONVERGED, 0));
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fc_stages_follow_gwt_fc() {
        let p = TspPackages {
            infmi: 1,
            isto: STO_MST,
            inmvt: 0,
            insto: 1,
            inadv: 1,
            indsp: -1,
            inssm: 1,
            nbnd: 2,
        };
        assert_eq!(
            fc_stages(&p),
            vec![
                (FMI_FC, 0),
                (STO_FC, 0),
                (ADV_FC, 0),
                (DSP_FC, 0),
                (SSM_FC, 0),
                (BND_FC, 1),
                (BND_FC, 2)
            ]
        );
    }

    #[test]
    fn flow_stages_follow_gwt_cq_and_gwt_bd() {
        let p = TspPackages {
            infmi: 1,
            isto: STO_MST,
            inmvt: 1,
            insto: 1,
            inadv: 1,
            indsp: 0,
            inssm: 1,
            nbnd: 1,
        };
        assert_eq!(
            cq_stages(&p),
            vec![
                (FLOWJA_ZERO, 0),
                (ADV_CQ, 0),
                (STO_CQ, 0),
                (SSM_CQ, 0),
                (FMI_CQ, 0),
                (BND_CF, 1),
                (BND_CQ, 1),
                (FLOWJA_DIAGSUM, 0)
            ]
        );
        assert_eq!(
            bd_stages(&p),
            vec![
                (BUDGET_RESET, 0),
                (STO_BD, 0),
                (SSM_BD, 0),
                (FMI_BD, 0),
                (MVT_BD, 0),
                (BND_BD, 1)
            ]
        );
    }

    #[test]
    fn ot_stages_follow_tsp_ot() {
        let p = TspPackages {
            infmi: 1,
            isto: STO_EST,
            inmvt: 0,
            insto: 1,
            inadv: 1,
            indsp: 1,
            inssm: 0,
            nbnd: 1,
        };
        assert_eq!(
            ot_stages(&p, 0, 1),
            vec![
                (OBS_OT, 0),
                (BND_OBS_OT, 1),
                (STO_SAVE, 0),
                (FLOWJA_SAVE, 0),
                (FMI_SAVE, 0),
                (BND_SAVE_MODEL, 1),
                (BND_SAVE_PACKAGE, 1),
                (BND_PRINT_MODEL, 1),
                (BND_PRINT_PACKAGE, 1),
                (BND_DV, 1),
                (OC_OT, 0),
                (BND_BDSUMMARY, 1),
                (BUDGET_FINALIZE, 0),
                (BUDGET_CSV, 0),
                (TIMES_PRINT, 0)
            ]
        );
    }
}
