//! Explicit reach solution with a TVD outflow (gwf-sfr-tvd.f90).

use crate::model::ground_water_flow::gwf_sfr::Sfr;
use crate::utilities::constants::{DEM30, DHALF, DONE, DSAME, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::math_util::is_close;

impl Sfr<'_> {
    /// Depth, leakage, and downstream flow of a reach whose outflow is the
    /// last outflow corrected by a flux limiter, and whose depth follows
    /// from the change in volume (sfr_calc_tvd).
    #[allow(clippy::too_many_arguments)]
    pub fn calc_tvd(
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
        // old area and depth from the start of the time step; the area has
        // the geometry of the previous time step, so a geometry change keeps
        // the water in the reach and changes only the depth it implies
        let a_old = self.xsaold[n];
        let mut d_old = (self.stageold[n] - self.strtop[n]).max(DZERO);
        if !is_close(self.calc_area_wet(n, d_old), a_old, DSAME, DZERO) {
            d_old = self.calc_depth_wet(n, a_old);
        }
        let q_out_old = self.calc_qman(n, d_old);
        let q_in_old = self.usinflowold[n];
        let celerity = self.calc_celerity(n, q_out_old);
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
        let mut q_tvd = q_out_old;
        if courant <= DONE {
            let iup = self.itvd_upstream[n];
            if iup > 0 {
                let q_in2_old = self.usinflowold[iup as usize - 1];
                let dq_loc = q_out_old - q_in_old;
                let dq_up = q_in_old - q_in2_old;
                if dq_loc.abs() > DEM30 {
                    let r = guarded_div(dq_up, dq_loc, dq_loc.abs() > DEM30);
                    let phi = (r + r.abs()) / (DONE + r.abs());
                    q_tvd = q_out_old + DHALF * (DONE - courant) * phi * dq_loc;
                }
            }
        }
        q_tvd = q_tvd.max(DZERO);
        let q_in_new = qu + qi + qfrommvr;
        let q_lat = qr + qro - qe;
        let igwfconn = self.gwf_conn(n);
        *qgwf = DZERO;
        *d1 = d_old;
        let mut d1_old = *d1;
        let mut a_new = DZERO;
        for i in 1..=self.maxsfrpicard {
            if igwfconn {
                *qgwf = -self.calc_qgwf(n, *d1, hgwf).0;
                let q_avail = q_in_new + q_lat;
                if *qgwf > q_avail {
                    *qgwf = q_avail;
                }
            }
            let mut v_new = a_old * length + delt * (q_in_new + q_lat - *qgwf - q_tvd);
            if v_new < DZERO {
                q_tvd = (q_in_new + q_lat - *qgwf + a_old * length / delt).max(DZERO);
                v_new = DZERO;
            }
            a_new = v_new / length;
            *d1 = d1.max(DZERO);
            if *d1 <= DZERO && a_new > DZERO {
                *d1 = a_new / self.station[self.iacross[n] as usize - 1].max(DEM30);
            }
            for _ in 0..self.maxsfrit {
                let res = self.calc_area_wet(n, *d1) - a_new;
                let tw = self.calc_top_width_wet(n, *d1);
                if tw > DEM30 {
                    *d1 -= guarded_div(res, tw, tw > DEM30);
                } else {
                    *d1 = DZERO;
                }
                if *d1 < DZERO {
                    *d1 = DZERO;
                }
                if res.abs() < self.deps {
                    break;
                }
            }
            let delh = (*d1 - d1_old).abs();
            if i > 1 && delh < self.dmaxchg {
                break;
            }
            d1_old = *d1;
        }
        *qd = q_tvd.max(DZERO);
        self.storage[n] = (a_old - a_new) * length / delt;
    }
}
