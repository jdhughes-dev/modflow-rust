//! The stages of a GWT model (GwtModule, gwt.f90) a solution run from Rust
//! walks.

pub mod ffi;

// The fill-coefficients stages of a GWT model (gwt_fc), shared with
// gwt.f90 (GWT_ and the same name there)
pub const FMI_FC: i32 = 1;
pub const MVT_FC: i32 = 2;
pub const MST_FC: i32 = 3;
pub const ADV_FC: i32 = 4;
pub const DSP_FC: i32 = 5;
pub const SSM_FC: i32 = 6;
pub const BND_FC: i32 = 7;

/// The packages of a GWT model that decide its fill-coefficients stages:
/// above 0 (or for DSP not 0) when the package is in use, and the number
/// of boundary packages.
pub struct GwtPackages {
    pub inmvt: i32,
    pub inmst: i32,
    pub inadv: i32,
    pub indsp: i32,
    pub inssm: i32,
    pub nbnd: i32,
}

/// The fill-coefficients stages (gwt_fc), in order: FMI, MVT, MST, ADV,
/// DSP, SSM, then each boundary package, as (code, package number), the
/// package number 0 but for a boundary package.
pub fn fc_stages(p: &GwtPackages) -> Vec<(i32, i32)> {
    let mut s = vec![(FMI_FC, 0)];
    if p.inmvt > 0 {
        s.push((MVT_FC, 0));
    }
    if p.inmst > 0 {
        s.push((MST_FC, 0));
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
        let p = GwtPackages {
            inmvt: 0,
            inmst: 1,
            inadv: 1,
            indsp: -1,
            inssm: 1,
            nbnd: 2,
        };
        assert_eq!(
            fc_stages(&p),
            vec![
                (FMI_FC, 0),
                (MST_FC, 0),
                (ADV_FC, 0),
                (DSP_FC, 0),
                (SSM_FC, 0),
                (BND_FC, 1),
                (BND_FC, 2)
            ]
        );
    }
}
