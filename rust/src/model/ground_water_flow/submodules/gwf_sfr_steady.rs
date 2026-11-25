//! Steady reach solution (gwf-sfr-steady.f90).

use crate::model::ground_water_flow::gwf_sfr::Sfr;
use crate::utilities::constants::{D1P1, DEM6, DEM30, DHALF, DONE, DP9, DP99, DTWO, DZERO};
use crate::utilities::guarded_div::guarded_div;

impl Sfr<'_> {
    /// Depth, leakage, and downstream flow of a reach without storage, by
    /// Newton iteration bracketed by bisection (sfr_calc_steady).
    #[allow(clippy::too_many_arguments)]
    pub fn calc_steady(
        &mut self,
        n: usize,
        d1: &mut f64,
        hgwf: f64,
        qu: f64,
        qi: f64,
        qfrommvr: f64,
        qr: f64,
        qe: f64,
        qro: f64,
        qgwf: &mut f64,
        qd: &mut f64,
    ) {
        let qc = qu + qi + qr - qe + qro + qfrommvr;
        let qsrcmp = qu + qi + qfrommvr + DHALF * (qr - qe + qro);
        let qmp = qsrcmp;
        *d1 = self.calc_reach_depth(n, qmp);
        let mut qsrc = self.calc_qsource(n, *d1);
        let tp = self.strtop[n];
        let bt = tp - self.bthick[n];
        let hsfr = *d1 + tp;
        *qd = if qsrc > DZERO { qsrc } else { DZERO };
        *qgwf = DZERO;
        let mut isolve = true;
        if hsfr <= tp && hgwf <= tp {
            isolve = false;
        }
        if hgwf <= tp && qc < DEM30 {
            isolve = false;
        }
        if !self.gwf_conn(n) {
            isolve = false;
        }
        if !isolve {
            *qgwf = -self.calc_qgwf(n, *d1, hgwf).0;
            if *qgwf > qsrc {
                *d1 = DZERO;
                qsrc = self.calc_qsource(n, *d1);
                *qgwf = qsrc;
            }
            *qd = qsrc - *qgwf;
            return;
        }
        let mut en1 = DZERO;
        let mut en2 = if *d1 > DEM30 {
            if (tp - hgwf) > DEM30 {
                DP9 * *d1
            } else {
                D1P1 * *d1 - (tp - hgwf)
            }
        } else if (tp - hgwf) > DEM30 {
            DONE
        } else {
            DP99 * (hgwf - tp)
        };
        let qgwf1 = if hgwf > tp {
            -self.calc_qgwf(n, DZERO, hgwf).0
        } else {
            DZERO
        };
        let mut qgwf2 = if hgwf > bt {
            -self.calc_qgwf(n, en2, hgwf).0
        } else {
            -self.calc_qgwf(n, en2, bt).0
        };
        if qgwf2 > qsrc {
            qgwf2 = qsrc;
        }
        *d1 = self.calc_reach_depth(n, qsrcmp - DHALF * qgwf1);
        let d2 = self.calc_reach_depth(n, qsrcmp - DHALF * qgwf2);
        let mut f1 = if *d1 > DEM30 {
            en1 - *d1
        } else {
            en1 = DZERO;
            en1 - DZERO
        };
        // (the Fortran also keeps f2, en2 less the depth, which it never reads)
        if d2 > DEM30 && en2 - d2 < DEM30 {
            en2 = d2;
        }
        let mut dpp = DHALF * (en1 + en2);
        let mut dx = dpp;
        let mut iic = 0;
        let mut iic2 = 0;
        let mut iic3 = 0;
        let mut fhstr1 = DZERO;
        let mut fhstr2 = DZERO;
        let mut qgwfp = DZERO;
        let mut qgwfold = DZERO;
        let mut dlh = DZERO;
        let mut dlhold = DZERO;
        for _ in 0..self.maxsfrit {
            let mut ibflg = false;
            *d1 = dpp;
            let d2 = *d1 + DTWO * self.deps;
            let q1 = self.calc_qman(n, *d1);
            let q2 = self.calc_qman(n, d2);
            let qgwf1 = -self.calc_qgwf(n, *d1, hgwf).0;
            let qgwf2 = -self.calc_qgwf(n, d2, hgwf).0;
            if qgwf1 >= qsrc {
                en2 = dpp;
                dpp = DHALF * (en1 + en2);
                qgwfp = -self.calc_qgwf(n, dpp, hgwf).0;
                if qgwfp > qsrc {
                    qgwfp = qsrc;
                }
                dx = self.calc_reach_depth(n, qsrcmp - DHALF * qgwfp);
                ibflg = true;
            } else {
                fhstr1 = (qsrcmp - DHALF * qgwf1) - q1;
                fhstr2 = (qsrcmp - DHALF * qgwf2) - q2;
            }
            if !ibflg {
                let mut derv = DZERO;
                if (*d1 - d2).abs() > DZERO {
                    derv = guarded_div(fhstr1 - fhstr2, *d1 - d2, (*d1 - d2).abs() > DZERO);
                }
                dlh = if derv.abs() > DEM30 {
                    guarded_div(-fhstr1, derv, derv.abs() > DEM30)
                } else {
                    DZERO
                };
                dpp = *d1 + dlh;
                if (dpp >= en2 || dpp <= en1) && (dlh.abs() > dlhold.abs() || dpp < DEM30) {
                    ibflg = true;
                    dpp = DHALF * (en1 + en2);
                }
                if qgwf1 * qgwfold < DEM30 {
                    iic2 += 1;
                } else {
                    iic2 = 0;
                }
                if qgwf1 < DEM30 {
                    iic3 += 1;
                } else {
                    iic3 = 0;
                }
                if dlh * dlhold < DEM30 || dlh.abs() > dlhold.abs() {
                    iic += 1;
                }
                let iic4 = iic3 > 7 && iic > 12;
                if iic2 > 7 || iic > 12 || iic4 {
                    ibflg = true;
                    dpp = DHALF * (en1 + en2);
                }
                qgwfp = -self.calc_qgwf(n, dpp, hgwf).0;
                if qgwfp > qsrc {
                    qgwfp = qsrc;
                    if (en1 - en2).abs() < self.dmaxchg * DEM6 {
                        dpp = self.calc_reach_depth(n, qsrcmp - DHALF * qgwfp);
                    }
                }
                dx = self.calc_reach_depth(n, qsrcmp - DHALF * qgwfp);
            }
            let fp = dpp - dx;
            let err = if ibflg {
                dlh = fp;
                if f1 * fp < DZERO {
                    en2 = dpp;
                } else {
                    en1 = dpp;
                    f1 = fp;
                }
                let a = fp.abs();
                let b = (en2 - en1).abs();
                if a < b { a } else { b }
            } else {
                dlh.abs()
            };
            if err < self.dmaxchg {
                *d1 = dpp;
                *qgwf = qgwfp;
                *qd = qsrc - *qgwf;
                break;
            }
            dlhold = dlh;
            qgwfold = if ibflg { qgwfp } else { qgwf1 };
        }
    }
}
