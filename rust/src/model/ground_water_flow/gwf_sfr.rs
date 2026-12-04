//! Streamflow routing package reach solution (gwf-sfr.f90).
//!
//! Reaches are 0-based. The connection, cross-section, and diversion
//! pointers (ia, ja, iacross, iadiv), the GWF node of each reach, and the
//! upstream reach for TVD hold the 1-based values of the Fortran.

pub mod ffi;

use crate::model::model_utilities::sfr_cross_section_utils::{
    cross_section_area, depth_for_area, mannings_section, saturated_topwidth, wetted_perimeter,
    wetted_topwidth,
};
use crate::utilities::constants::{
    DEM5, DEM30, DHALF, DHNOFLO, DNODATA, DONE, DP6, DTWO, DTWOTHIRDS, DZERO,
};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::smoothing_functions::{s_ch_smooth, s_cubic_saturation};
use std::hint::black_box;

/// The reaches of an SFR package.
pub struct Sfr<'a> {
    pub imover: i32,
    pub ivsc: i32,
    pub idense: i32,
    /// steady-state flag of the GWF model
    pub gwfiss: i32,
    pub istorage: i32,
    pub maxsfrit: i32,
    pub maxsfrpicard: i32,
    pub ats_courant: f64,
    pub unitconv: f64,
    pub deps: f64,
    pub dmaxchg: f64,
    pub storage_weight: f64,
    pub delt: f64,
    /// GWF cell status
    pub ibound: &'a [i32],
    pub iboundpak: &'a [i32],
    pub igwfnode: &'a [i32],
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub idir: &'a [i32],
    pub idiv: &'a [i32],
    pub qconn: &'a mut [f64],
    pub length: &'a [f64],
    pub strtop: &'a [f64],
    pub bthick: &'a [f64],
    pub hk: &'a [f64],
    pub slope: &'a [f64],
    pub rough: &'a [f64],
    pub ustrf: &'a [f64],
    pub ftotnd: &'a [f64],
    pub rain: &'a [f64],
    pub evap: &'a [f64],
    pub inflow: &'a [f64],
    pub runoff: &'a [f64],
    pub sstage: &'a [f64],
    pub ncrosspts: &'a [i32],
    pub iacross: &'a [i32],
    pub station: &'a [f64],
    pub xsheight: &'a [f64],
    pub xsrough: &'a [f64],
    pub iadiv: &'a [i32],
    /// priority of each diversion, 10 characters each
    pub divcprior: &'a [u8],
    pub divflow: &'a [f64],
    pub divq: &'a mut [f64],
    pub usflow: &'a mut [f64],
    pub dsflow: &'a mut [f64],
    pub dsflowold: &'a [f64],
    pub usinflow: &'a mut [f64],
    pub usinflowold: &'a [f64],
    /// wetted areas at the upstream inflow and downstream flow for the
    /// previous time step
    pub xsausold: &'a [f64],
    pub xsadsold: &'a [f64],
    /// wetted area at the reach stage for the previous time step
    pub xsaold: &'a [f64],
    /// 1 if the kinematic storage term used the upstream area only
    pub ikinup: &'a mut [i32],
    pub itvd_upstream: &'a [i32],
    pub crmin: &'a mut [f64],
    pub crmax: &'a mut [f64],
    pub crsum: &'a mut [f64],
    pub crcnt: &'a mut [i32],
    pub depth: &'a mut [f64],
    pub stage: &'a mut [f64],
    pub stageold: &'a [f64],
    pub gwflow: &'a mut [f64],
    pub simevap: &'a mut [f64],
    pub simrunoff: &'a mut [f64],
    pub storage: &'a mut [f64],
    /// relative densities of the reach and cell and cell elevation, three
    /// per reach (empty without BUY)
    pub denseterms: &'a [f64],
    /// viscosity ratios for flow out of and into the reach, two per reach
    /// (empty without VSC)
    pub viscratios: &'a [f64],
    /// mover arrays (empty without the mover)
    pub qfrommvr: &'a [f64],
    pub qformvr: &'a mut [f64],
    pub qtomvr: &'a [f64],
}

impl Sfr<'_> {
    /// Connection positions (0-based) of reach n other than itself.
    pub fn conns(&self, n: usize) -> std::ops::Range<usize> {
        self.ia[n] as usize..self.ia[n + 1] as usize - 1
    }

    /// Station, height, and roughness points of the cross section of reach n.
    fn xs(&self, n: usize) -> (&[f64], &[f64], &[f64]) {
        let i0 = self.iacross[n] as usize - 1;
        let i1 = self.iacross[n + 1] as usize - 1;
        (
            &self.station[i0..i1],
            &self.xsheight[i0..i1],
            &self.xsrough[i0..i1],
        )
    }

    /// Width of a reach without a cross-section table.
    fn width(&self, n: usize) -> f64 {
        self.station[self.iacross[n] as usize - 1]
    }

    fn qfrommvr(&self, n: usize) -> f64 {
        if self.imover == 1 {
            self.qfrommvr[n]
        } else {
            DZERO
        }
    }

    /// Solve reach n for groundwater head h and return the coefficient and
    /// right-hand side it adds to the GWF cell; with `update`, store the
    /// depth, stage, and flows (sfr_solve).
    pub fn solve(&mut self, n: usize, h: f64, update: bool) -> (f64, f64) {
        let mut hcof = DZERO;
        let mut rhs = DZERO;
        if self.iboundpak[n] == 0 {
            self.depth[n] = DZERO;
            self.stage[n] = DHNOFLO;
            self.usflow[n] = DZERO;
            self.simevap[n] = DZERO;
            self.simrunoff[n] = DZERO;
            self.dsflow[n] = DZERO;
            self.gwflow[n] = DZERO;
            return (hcof, rhs);
        }
        let hgwf = h;
        let mut d1 = DZERO;
        let mut qgwf = DZERO;
        let mut qd = self.dsflow[n];
        let mut qu = DZERO;
        for i in self.conns(n) {
            if self.idir[i] < 0 {
                continue;
            }
            let n2 = self.ja[i] as usize - 1;
            for ii in self.conns(n2) {
                if self.idir[ii] > 0 || self.ja[ii] as usize - 1 != n {
                    continue;
                }
                qu += self.qconn[ii];
            }
        }
        self.usflow[n] = qu;
        let sa = self.calc_surface_area(n);
        let sa_wet = self.calc_surface_area_wet(n, self.depth[n]);
        let qi = self.inflow[n];
        let qr = self.rain[n] * sa;
        let mut qe = self.evap[n] * sa_wet;
        let mut qro = self.runoff[n];
        let qfrommvr = self.qfrommvr(n);
        let mut qsrc = qu + qi + qr - qe + qro + qfrommvr;
        adjust_ro_ev(&mut qsrc, qu, qi, qr, &mut qro, &mut qe, qfrommvr);
        self.simevap[n] = qe;
        self.simrunoff[n] = qro;
        // inflow at the upstream end of the reach for the routing of the
        // next time step; storage is set only by the transient methods
        if self.istorage == 1 {
            self.usinflow[n] = qu + qi + qfrommvr;
            self.storage[n] = DZERO;
            self.ikinup[n] = 0;
        }
        if self.iboundpak[n] < 0 {
            self.calc_constant(n, &mut d1, hgwf, &mut qgwf, &mut qd);
        } else if self.gwfiss == 0 && self.istorage == 1 {
            if self.ats_courant != DNODATA {
                self.calc_tvd(
                    n, &mut d1, hgwf, qu, qi, qfrommvr, qr, qe, qro, &mut qgwf, &mut qd,
                );
            } else {
                self.calc_transient(
                    n, &mut d1, hgwf, qu, qi, qfrommvr, qr, qe, qro, &mut qgwf, &mut qd,
                );
            }
        } else {
            self.calc_steady(
                n, &mut d1, hgwf, qu, qi, qfrommvr, qr, qe, qro, &mut qgwf, &mut qd,
            );
        }
        let tp = self.strtop[n];
        let bt = tp - self.bthick[n];
        let hsfr = tp + d1;
        if update {
            self.depth[n] = d1;
            self.stage[n] = hsfr;
            self.update_flows(n, qd, qgwf);
        }
        let sumleak = qgwf;
        let sumrch = if hgwf < bt { qgwf } else { DZERO };
        let (_, gwfhcof, gwfrhs) = self.calc_qgwf(n, d1, hgwf);
        if sumleak.abs() > DZERO {
            if hgwf < bt {
                rhs -= sumrch;
            } else if (sumleak - qsrc) < -DEM30 {
                if self.gwfiss == 0 {
                    rhs = rhs + gwfrhs - sumrch;
                } else {
                    rhs += gwfrhs;
                }
                hcof = gwfhcof;
            } else if self.gwfiss == 0 {
                rhs = rhs - sumleak - sumrch;
            } else {
                rhs -= sumleak;
            }
        } else if hgwf < bt {
            rhs -= sumrch;
        }
        (hcof, rhs)
    }

    /// Store the downstream flow and leakage of reach n and divide the
    /// downstream flow among diversions, the mover, and the downstream
    /// reaches (sfr_update_flows).
    pub fn update_flows(&mut self, n: usize, mut qd: f64, qgwf: f64) {
        self.dsflow[n] = qd;
        self.gwflow[n] = qgwf;
        if qd > DZERO {
            for i in self.conns(n) {
                if self.idir[i] > 0 {
                    continue;
                }
                let idiv = self.idiv[i];
                if idiv == 0 {
                    continue;
                }
                let jpos = self.diversion(n, idiv);
                let qdiv = self.calc_div(n, idiv, &mut qd);
                self.qconn[i] = qdiv;
                self.divq[jpos] = qdiv;
            }
            if self.imover == 1 {
                self.qformvr[n] += qd;
                let q = qd - self.qtomvr[n];
                qd = if q > DZERO { q } else { DZERO };
            }
            for i in self.conns(n) {
                if self.idir[i] > 0 || self.idiv[i] > 0 {
                    continue;
                }
                let n2 = self.ja[i] as usize - 1;
                if self.iboundpak[n2] == 0 {
                    continue;
                }
                let f = self.ustrf[n2] / self.ftotnd[n];
                self.qconn[i] = qd * f;
            }
        } else {
            for i in self.conns(n) {
                if self.idir[i] > 0 {
                    continue;
                }
                self.qconn[i] = DZERO;
                let idiv = self.idiv[i];
                if idiv == 0 {
                    continue;
                }
                let jpos = self.diversion(n, idiv);
                self.divq[jpos] = DZERO;
            }
        }
    }

    /// Position (0-based) of diversion idiv (1-based) of reach n.
    fn diversion(&self, n: usize, idiv: i32) -> usize {
        (self.iadiv[n] + idiv - 2) as usize
    }

    /// Inflow to reach n less evaporation, at depth (sfr_calc_qsource).
    pub fn calc_qsource(&self, n: usize, depth: f64) -> f64 {
        let qu = self.usflow[n];
        let qi = self.inflow[n];
        let mut qro = self.runoff[n];
        let a = self.calc_surface_area(n);
        let ae = self.calc_surface_area_wet(n, depth);
        let qr = self.rain[n] * a;
        let mut qe = self.evap[n] * ae;
        let qfrommvr = self.qfrommvr(n);
        let mut qsrc = qu + qi + qr - qe + qro + qfrommvr;
        adjust_ro_ev(&mut qsrc, qu, qi, qr, &mut qro, &mut qe, qfrommvr);
        qsrc
    }

    /// Manning flow of reach n at depth (sfr_calc_qman).
    pub fn calc_qman(&self, n: usize, depth: f64) -> f64 {
        let mut qman = DZERO;
        if depth > DZERO {
            let (sat, _) = s_ch_smooth(depth);
            let s = self.slope[n];
            if self.ncrosspts[n] > 1 {
                let (st, ht, rf) = self.xs(n);
                qman = mannings_section(st, ht, rf, self.rough[n], self.unitconv, s, depth);
            } else {
                let r = self.rough[n];
                let aw = self.calc_area_wet(n, depth);
                let wp = self.calc_perimeter_wet(n, depth);
                let rh = if wp > DZERO {
                    guarded_div(aw, wp, wp > DZERO)
                } else {
                    DZERO
                };
                qman = self.unitconv * aw * (rh.powf(DTWOTHIRDS)) * s.sqrt() / r;
            }
            qman *= sat;
        }
        qman
    }

    /// Leakage from the GWF cell to reach n at depth and head hgwf, and
    /// its coefficient and right-hand side (sfr_calc_qgwf).
    pub fn calc_qgwf(&self, n: usize, depth: f64, hgwf: f64) -> (f64, f64, f64) {
        let node = self.igwfnode[n];
        if node < 1 || self.ibound[node as usize - 1] == 0 {
            return (DZERO, DZERO, DZERO);
        }
        let (sat, _) = s_ch_smooth(depth);
        let tp = self.strtop[n];
        let bt = tp - self.bthick[n];
        let hsfr = tp + depth;
        let h_temp = if hgwf < bt { bt } else { hgwf };
        let cond = self.calc_cond(n, depth, hsfr, h_temp);
        let mut qgwf = sat * cond * (h_temp - hsfr);
        let mut gwfrhs = -sat * cond * hsfr;
        let mut gwfhcof = -sat * cond;
        if self.idense != 0 {
            self.density_exchange(
                n,
                hsfr,
                hgwf,
                cond,
                tp,
                &mut qgwf,
                &mut gwfhcof,
                &mut gwfrhs,
            );
        }
        (qgwf, gwfhcof, gwfrhs)
    }

    /// Whether reach n is connected to a GWF cell (sfr_gwf_conn).
    pub fn gwf_conn(&self, n: usize) -> bool {
        self.igwfnode[n] > 0 && self.hk[n] > DZERO
    }

    /// Streambed conductance of reach n (sfr_calc_cond).
    pub fn calc_cond(&self, n: usize, depth: f64, hsfr: f64, h_temp: f64) -> f64 {
        let node = self.igwfnode[n];
        if node > 0 && self.ibound[node as usize - 1] > 0 {
            let mut vscratio = DONE;
            if self.ivsc == 1 {
                vscratio = if hsfr > h_temp {
                    self.viscratios[2 * n]
                } else {
                    self.viscratios[2 * n + 1]
                };
            }
            let wp = self.calc_perimeter_wet(n, depth);
            self.hk[n] * vscratio * self.length[n] * wp / self.bthick[n]
        } else {
            DZERO
        }
    }

    /// Flow to diversion i (1-based) of reach n, taken from qd
    /// (sfr_calc_div).
    pub fn calc_div(&self, n: usize, i: i32, qd: &mut f64) -> f64 {
        let jpos = self.diversion(n, i);
        let cp = &self.divcprior[jpos * 10..jpos * 10 + 10];
        let cp = std::str::from_utf8(cp).unwrap_or("").trim_end();
        let mut v = self.divflow[jpos];
        match cp {
            "EXCESS" => v = if *qd < v { DZERO } else { *qd - v },
            "FRACTION" => v *= *qd,
            "THRESHOLD" => {
                if *qd < v {
                    v = DZERO;
                }
            }
            "UPTO" => {
                if v > *qd {
                    v = *qd;
                }
            }
            _ => v = DZERO,
        }
        *qd -= v;
        v
    }

    /// Depth of reach n for flow q1 (sfr_calc_reach_depth).
    pub fn calc_reach_depth(&self, n: usize, q1: f64) -> f64 {
        if q1 > DZERO {
            if self.ncrosspts[n] > 1 {
                self.calc_xs_depth(n, q1)
            } else {
                let qconst = self.unitconv * self.width(n) * self.slope[n].sqrt() / self.rough[n];
                // keep the power of the flow behind its test
                (black_box(q1) / qconst).powf(DP6)
            }
        } else {
            DZERO
        }
    }

    /// Depth of a reach with a cross-section table for flow qrch, by
    /// Newton iteration (sfr_calc_xs_depth).
    pub fn calc_xs_depth(&self, n: usize, qrch: f64) -> f64 {
        let perturbation = self.deps * DTWO;
        let mut d = DZERO;
        let mut q0 = DZERO;
        let mut residual = q0 - qrch;
        for _ in 0..self.maxsfrit {
            let q1 = self.calc_qman(n, d + perturbation);
            let dq = q1 - q0;
            let derv = if dq != DZERO {
                guarded_div(perturbation, q1 - q0, dq != DZERO)
            } else {
                DZERO
            };
            let dd = derv * residual;
            d -= dd;
            q0 = self.calc_qman(n, d);
            residual = q0 - qrch;
            if dd.abs() < self.dmaxchg {
                break;
            }
        }
        d
    }

    /// Kinematic-wave celerity of reach n at flow q (sfr_calc_celerity).
    pub fn calc_celerity(&self, n: usize, q: f64) -> f64 {
        let mut celerity = DZERO;
        let d = self.calc_reach_depth(n, q);
        if d > DZERO {
            let a = self.calc_area_wet(n, d);
            let d = self.calc_reach_depth(n, q + self.deps);
            let a2 = self.calc_area_wet(n, d);
            if a2 > a {
                celerity = guarded_div(self.deps, a2 - a, a2 > a);
            }
        }
        celerity
    }

    /// Add the density terms to the leakage of reach n and its coefficient
    /// and right-hand side (sfr_calculate_density_exchange).
    #[allow(clippy::too_many_arguments)]
    pub fn density_exchange(
        &self,
        n: usize,
        stage: f64,
        head: f64,
        cond: f64,
        tops: f64,
        flow: &mut f64,
        gwfhcof: &mut f64,
        gwfrhs: &mut f64,
    ) {
        let dt = &self.denseterms[3 * n..3 * n + 3];
        let (ss, stage_below_bot, rdensesfr) = if stage >= tops {
            (stage, false, dt[0])
        } else {
            (tops, true, dt[1])
        };
        let (hh, head_below_bot, rdensegwf) = if head >= tops {
            (head, false, dt[1])
        } else {
            (tops, true, dt[0])
        };
        if rdensegwf == DZERO || (stage_below_bot && head_below_bot) {
            return;
        }
        let rdenseavg = DHALF * (rdensesfr + rdensegwf);
        let mut d1 = cond * (rdenseavg - DONE);
        *gwfhcof -= d1;
        *gwfrhs -= d1 * ss;
        d1 *= hh - ss;
        *flow += d1;
        if !stage_below_bot && !head_below_bot {
            let elevgwf = dt[2];
            let elevsfr = tops;
            let elevavg = DHALF * (elevsfr + elevgwf);
            let havg = DHALF * (hh + ss);
            let d2 = cond * (havg - elevavg) * (rdensegwf - rdensesfr);
            *gwfrhs += d2;
            *flow += d2;
        }
    }

    /// Wetted cross-sectional area of reach n (calc_area_wet).
    pub fn calc_area_wet(&self, n: usize, depth: f64) -> f64 {
        if self.ncrosspts[n] > 1 {
            let (st, ht, _) = self.xs(n);
            cross_section_area(st, ht, depth)
        } else {
            self.width(n) * depth
        }
    }

    /// Depth at which reach n has a wetted area (calc_depth_wet).
    pub fn calc_depth_wet(&self, n: usize, area: f64) -> f64 {
        let (st, ht, _) = self.xs(n);
        depth_for_area(st, ht, area)
    }

    /// Wetted perimeter of reach n (calc_perimeter_wet).
    pub fn calc_perimeter_wet(&self, n: usize, depth: f64) -> f64 {
        if self.ncrosspts[n] > 1 {
            let (st, ht, _) = self.xs(n);
            wetted_perimeter(st, ht, depth)
        } else {
            self.width(n)
        }
    }

    /// Surface area of reach n (calc_surface_area).
    pub fn calc_surface_area(&self, n: usize) -> f64 {
        let top_width = if self.ncrosspts[n] > 1 {
            saturated_topwidth(self.xs(n).0)
        } else {
            self.width(n)
        };
        top_width * self.length[n]
    }

    /// Wetted surface area of reach n (calc_surface_area_wet).
    pub fn calc_surface_area_wet(&self, n: usize, depth: f64) -> f64 {
        self.calc_top_width_wet(n, depth) * self.length[n]
    }

    /// Wetted top width of reach n, smoothed to zero as it dries
    /// (calc_top_width_wet).
    pub fn calc_top_width_wet(&self, n: usize, depth: f64) -> f64 {
        let sat = s_cubic_saturation(DEM5, DZERO, depth, Some(DEM5));
        if self.ncrosspts[n] > 1 {
            let (st, ht, _) = self.xs(n);
            sat * wetted_topwidth(st, ht, depth)
        } else {
            sat * self.width(n)
        }
    }
}

/// Limit runoff and evaporation so the flow of a reach is not negative
/// (sfr_adjust_ro_ev).
pub fn adjust_ro_ev(
    qc: &mut f64,
    qu: f64,
    qi: f64,
    qr: f64,
    qro: &mut f64,
    qe: &mut f64,
    qfrommvr: f64,
) {
    if *qc < DZERO {
        let qt = qu + qi + qr + *qro + qfrommvr;
        if qt < DZERO {
            if *qro < DZERO {
                *qro = -(qu + qi + qr + qfrommvr);
                *qe = DZERO;
            }
        } else if *qe > DZERO {
            *qe = qu + qi + qr + *qro + qfrommvr;
        }
        *qc = qu + qi + qr - *qe + *qro + qfrommvr;
    }
}
