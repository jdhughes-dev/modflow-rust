//! Kinematic-wave reach solution (gwf-sfr-transient.f90).

use crate::model::ground_water_flow::gwf_sfr::Sfr;
use crate::model::model_utilities::gwf_sfr_common::{kinematic_residual, kinematic_storage};
use crate::utilities::constants::{DEM5, DEM30, DHALF, DTWO, DZERO};
use crate::utilities::guarded_div::guarded_div;

impl Sfr<'_> {
    /// Depth, leakage, and downstream flow of a reach with storage, solving
    /// the kinematic-wave equation by Newton iteration within Picard
    /// iterations on the leakage (sfr_calc_transient).
    #[allow(clippy::too_many_arguments)]
    pub fn calc_transient(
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
        let delt = self.delt;
        let length = self.length[n];
        let weight = self.storage_weight;
        let dq = self.deps;
        let qtol = dq * DTWO;
        let mut lbisect = false;
        let mut qlat = qr + qro - qe;
        *qgwf = DZERO;
        self.usinflow[n] = qu + qi + qfrommvr;
        let qa = self.usinflowold[n];
        let qb = self.dsflowold[n];
        let da = self.calc_reach_depth(n, qa);
        let db = self.calc_reach_depth(n, qb);
        let qc = self.usinflow[n];
        let dc = self.calc_reach_depth(n, qc);
        let xsa_a = self.calc_area_wet(n, da);
        let xsa_b = self.calc_area_wet(n, db);
        let xsa_c = self.calc_area_wet(n, dc);
        *qd = self.dsflow[n];
        if *qd == DZERO {
            *qd = (qc + qb) * DHALF;
        }
        let mut dd = self.calc_reach_depth(n, *qd);
        let mut ad = self.calc_area_wet(n, dd);
        *d1 = (dc + dd) * DHALF;
        let d1old = *d1;
        let igwfconn = self.gwf_conn(n);
        let mut en1 = DZERO;
        let mut en2 = DZERO;
        if igwfconn {
            en2 = hgwf - self.strtop[n];
            if en2 > DTWO * DEM5 && dc < DEM5 {
                lbisect = true;
                en1 = DEM5;
                *d1 = DHALF * (en1 + en2);
            }
            let q = qu + qi + qr - qe + qro + qfrommvr;
            *qgwf = -self.calc_qgwf(n, *d1, hgwf).0;
            if *qgwf > q {
                *qgwf = q;
            }
        }
        let q = qc + qlat - *qgwf;
        let d = self.calc_reach_depth(n, q);
        let a = self.calc_area_wet(n, d);
        let celerity = if d > DZERO {
            let q2 = q + dq;
            let d2 = self.calc_reach_depth(n, q2);
            let a2 = self.calc_area_wet(n, d2);
            guarded_div(q2 - q, a2 - a, d > DZERO)
        } else {
            DZERO
        };
        let courant = celerity * delt / length;
        if courant > DZERO {
            if courant < self.crmin[n] {
                self.crmin[n] = courant;
            }
            if courant > self.crmax[n] {
                self.crmax[n] = courant;
            }
            self.crsum[n] += courant;
            self.crcnt[n] += 1;
        }
        qlat /= length;
        let number_picard = if igwfconn { self.maxsfrpicard } else { 1 };
        for i in 1..=number_picard {
            if igwfconn {
                let q = qu + qi + qr - qe + qro + qfrommvr;
                *qgwf = -self.calc_qgwf(n, *d1, hgwf).0;
                if *qgwf > q {
                    *qgwf = q;
                }
            }
            let qsrc = qlat - *qgwf / length;
            for _ in 0..self.maxsfrit {
                let qd2 = *qd + dq;
                let dd2 = self.calc_reach_depth(n, qd2);
                let ad2 = self.calc_area_wet(n, dd2);
                let residual = kinematic_residual(
                    qa, qb, qc, *qd, xsa_a, xsa_b, xsa_c, ad, qsrc, length, weight, delt, courant,
                );
                let residual2 = kinematic_residual(
                    qa, qb, qc, qd2, xsa_a, xsa_b, xsa_c, ad2, qsrc, length, weight, delt, courant,
                );
                let qderv = (residual2 - residual) / dq;
                let mut delq = if qderv > DZERO {
                    guarded_div(-residual, qderv, qderv > DZERO)
                } else {
                    DZERO
                };
                if *qd + delq < DEM30 {
                    delq = -*qd;
                }
                *qd += delq;
                dd = self.calc_reach_depth(n, *qd);
                ad = self.calc_area_wet(n, dd);
                let residual_final = kinematic_residual(
                    qa, qb, qc, *qd, xsa_a, xsa_b, xsa_c, ad, qsrc, length, weight, delt, courant,
                );
                if delq.abs() < qtol && residual_final.abs() < qtol {
                    break;
                }
            }
            *qd = qd.max(DZERO);
            let delh = if lbisect {
                let dmid = (dc + dd) * DHALF;
                if dmid > *d1 {
                    en1 = *d1;
                } else {
                    en2 = *d1;
                }
                *d1 = DHALF * (en1 + en2);
                en2 - en1
            } else {
                *d1 = (dc + dd) * DHALF;
                *d1 - d1old
            };
            if i > 1 && delh.abs() < self.dmaxchg {
                break;
            }
        }
        self.storage[n] = kinematic_storage(xsa_a, xsa_b, xsa_c, ad, length, delt, courant);
    }
}
