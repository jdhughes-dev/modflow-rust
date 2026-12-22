//! The fill-coefficients stages of a transport model (TransportModelModule,
//! tsp.f90, with gwt_fc and gwe_fc) a solution run from Rust walks.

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

/// The packages of a transport model that decide its fill-coefficients
/// stages: above 0 (or for dispersion not 0) when the package is in use,
/// and the number of boundary packages.
pub struct TspPackages {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fc_stages_follow_gwt_fc() {
        let p = TspPackages {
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
}
