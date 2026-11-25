//! Reach with a specified stage (gwf-sfr-constant.f90).

use crate::model::ground_water_flow::gwf_sfr::Sfr;
use crate::utilities::constants::DZERO;

impl Sfr<'_> {
    /// Depth, leakage, and downstream flow of a constant-stage reach
    /// (sfr_calc_constant).
    pub fn calc_constant(
        &mut self,
        n: usize,
        d1: &mut f64,
        hgwf: f64,
        qgwf: &mut f64,
        qd: &mut f64,
    ) {
        self.stage[n] = self.sstage[n];
        *d1 = (self.stage[n] - self.strtop[n]).max(DZERO);
        let mut qsrc = self.calc_qsource(n, *d1);
        if self.gwf_conn(n) {
            *qgwf = -self.calc_qgwf(n, *d1, hgwf).0;
        } else {
            *qgwf = DZERO;
        }
        if *qgwf > qsrc {
            *d1 = DZERO;
            qsrc = self.calc_qsource(n, *d1);
            *qgwf = qsrc;
        }
        *qd = qsrc - *qgwf;
    }
}
