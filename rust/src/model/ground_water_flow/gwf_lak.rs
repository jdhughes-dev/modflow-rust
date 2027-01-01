//! Lake package stage solution and lake-aquifer exchange (gwf-lak.f90 and
//! gwf-lak-implicit.f90).
//!
//! Lakes, connections, and outlets are 0-based. The pointers into the
//! connection and table arrays (idxlakeconn, ialaktab), the GWF cell of
//! each connection, and the lakes of each outlet hold the 1-based values of
//! the Fortran.

pub mod ffi;

use crate::solution::linear_methods::ims_linear_base::is_close;
use crate::utilities::constants::{
    DCD, DEM6, DEP20, DFIVETHIRDS, DGRAVITY, DHALF, DONE, DONETHIRD, DPREC, DTEN, DTWO, DTWOTHIRDS,
    DZERO,
};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::input_output::{TABCENTER, TABLEFT};
use crate::utilities::smoothing_functions::s_quadratic_saturation;
use crate::utilities::table::{LINELENGTH, Table, TableOptions};
use std::hint::black_box;

/// Lake of a vol2stage search that did not converge: lake (1-based),
/// volume error, stage, volume, and last stage change.
pub type Vol2StageFailed =
    extern "C" fn(iout: i32, ilak: i32, fm: f64, stage: f64, vol: f64, ds: f64);

/// The lakes, connections, and outlets of a LAK package.
pub struct Lak<'a> {
    pub nlakes: usize,
    pub noutlets: usize,
    pub maxbound: usize,
    pub nbound: i32,
    pub imover: i32,
    pub ivsc: i32,
    pub idense: i32,
    pub gwfiss: i32,
    pub igwhcopt: i32,
    pub inewton: i32,
    pub maxlakit: i32,
    pub iimplicit: i32,
    pub iout: i32,
    pub convlength: f64,
    pub convtime: f64,
    pub outdmax: f64,
    pub surfdep: f64,
    pub dmaxchg: f64,
    pub delh: f64,
    pub delt: f64,
    /// called when vol2stage does not converge
    pub vol2stage_failed: Option<Vol2StageFailed>,
    /// GWF heads, cell status, and cell type
    pub xnew: &'a [f64],
    pub ibound: &'a [i32],
    pub icelltype: &'a [i32],
    // lakes
    pub iboundpak: &'a [i32],
    pub idxlakeconn: &'a [i32],
    pub ntabrow: &'a [i32],
    pub ialaktab: &'a [i32],
    pub laketop: &'a [f64],
    pub lakebot: &'a [f64],
    pub sareamax: &'a [f64],
    pub rainfall: &'a [f64],
    pub evaporation: &'a [f64],
    pub runoff: &'a [f64],
    pub inflow: &'a [f64],
    pub withdrawal: &'a [f64],
    pub xnewpak: &'a mut [f64],
    pub xoldpak: &'a mut [f64],
    pub ncncvr: &'a mut [i32],
    pub ilegacy: &'a mut [i32],
    pub nstuck: &'a mut [i32],
    pub surfin: &'a mut [f64],
    pub surfout: &'a mut [f64],
    pub surfout1: &'a mut [f64],
    pub precip: &'a mut [f64],
    pub precip1: &'a mut [f64],
    pub evap: &'a mut [f64],
    pub evap1: &'a mut [f64],
    pub evapo: &'a mut [f64],
    pub withr: &'a mut [f64],
    pub withr1: &'a mut [f64],
    pub flwin: &'a mut [f64],
    pub flwiter: &'a mut [f64],
    pub flwiter1: &'a mut [f64],
    pub seep: &'a mut [f64],
    pub seep1: &'a mut [f64],
    pub seep0: &'a mut [f64],
    pub stageiter: &'a mut [f64],
    pub iseepc: &'a mut [i32],
    pub idhc: &'a mut [i32],
    pub en1: &'a mut [f64],
    pub en2: &'a mut [f64],
    pub r1: &'a mut [f64],
    pub r2: &'a mut [f64],
    pub dh0: &'a mut [f64],
    pub s0: &'a [f64],
    // stage tables
    pub tabstage: &'a [f64],
    pub tabvolume: &'a [f64],
    pub tabsarea: &'a [f64],
    pub tabwarea: &'a [f64],
    // connections
    pub gwfconn: &'a [i32],
    pub ictype: &'a [i32],
    pub belev: &'a [f64],
    pub telev: &'a [f64],
    pub sarea: &'a [f64],
    pub warea: &'a [f64],
    pub satcond: &'a [f64],
    pub hcof: &'a mut [f64],
    pub rhs: &'a mut [f64],
    /// connected heads at the last outer iteration (empty without IMPLICIT)
    pub holdconn: &'a mut [f64],
    /// the bound array, ncolbnd values per connection
    pub bound: &'a mut [f64],
    pub ncolbnd: usize,
    /// relative densities of the lake and cell and cell elevation, three per
    /// connection (empty without BUY)
    pub denseterms: &'a [f64],
    /// viscosity ratios for flow out of and into the lake, two per
    /// connection (empty without VSC)
    pub viscratios: &'a [f64],
    // outlets
    pub lakein: &'a [i32],
    pub lakeout: &'a [i32],
    pub iouttype: &'a [i32],
    pub outrate: &'a [f64],
    pub outinvert: &'a [f64],
    pub outwidth: &'a [f64],
    pub outrough: &'a [f64],
    pub outslope: &'a [f64],
    pub simoutrate: &'a mut [f64],
    /// mover rates received by each lake and provided by each outlet (empty
    /// without the mover)
    pub qfrommvr: &'a [f64],
    pub qtomvr: &'a [f64],
    pub qformvr: &'a mut [f64],
}

/// Value at z of the piecewise-linear function through x and y, extended
/// beyond the last point (lak_linear_interpolation).
pub fn linear_interpolation(x: &[f64], y: &[f64], z: f64) -> f64 {
    let n = x.len();
    let mut v = DZERO;
    if z <= x[0] {
        v = y[0];
    } else if z > x[n - 1] {
        let dx = x[n - 1] - x[n - 2];
        let mut dydx = DZERO;
        if dx.abs() > DZERO {
            dydx = guarded_div(y[n - 1] - y[n - 2], dx, dx.abs() > DZERO);
        }
        let dx = z - x[n - 1];
        v = y[n - 1] + dydx * dx;
    } else {
        for i in 1..n {
            let dx = x[i] - x[i - 1];
            let mut dydx = DZERO;
            if z >= x[i - 1] && z <= x[i] {
                if dx.abs() > DZERO {
                    dydx = guarded_div(y[i] - y[i - 1], dx, dx.abs() > DZERO);
                }
                let dx = z - x[i - 1];
                v = y[i - 1] + dydx * dx;
                break;
            }
        }
    }
    v
}

impl Lak<'_> {
    /// Connection positions (0-based) of lake n.
    pub fn conns(&self, n: usize) -> std::ops::Range<usize> {
        self.idxlakeconn[n] as usize - 1..self.idxlakeconn[n + 1] as usize - 1
    }

    /// Table rows (0-based) of lake n.
    fn table(&self, n: usize) -> std::ops::Range<usize> {
        self.ialaktab[n] as usize - 1..self.ialaktab[n + 1] as usize - 1
    }

    /// GWF cell (0-based) of connection j.
    fn node(&self, j: usize) -> usize {
        self.gwfconn[j] as usize - 1
    }

    /// Whether outlet i leaves lake n.
    fn leaves(&self, i: usize, n: usize) -> bool {
        self.lakein[i] as usize == n + 1
    }

    /// Surface area of lake n at stage (lak_calculate_sarea).
    pub fn calculate_sarea(&self, n: usize, stage: f64) -> f64 {
        let mut sarea = DZERO;
        if self.ntabrow[n] > 0 {
            let t = self.table(n);
            let (first, last) = (t.start, t.end - 1);
            if stage <= self.tabstage[first] {
                sarea = self.tabsarea[first];
            } else if stage >= self.tabstage[last] {
                sarea = self.tabsarea[last];
            } else {
                sarea = linear_interpolation(&self.tabstage[t.clone()], &self.tabsarea[t], stage);
            }
        } else {
            for i in self.conns(n) {
                let sat = s_quadratic_saturation(self.telev[i], self.belev[i], stage, None);
                sarea += sat * self.sarea[i];
            }
        }
        sarea
    }

    /// Wetted area of lake n at stage, against the connected heads or hin
    /// (lak_calculate_warea).
    pub fn calculate_warea(&self, n: usize, stage: f64, hin: Option<f64>) -> f64 {
        let mut warea = DZERO;
        for i in self.conns(n) {
            let head = match hin {
                Some(h) => h,
                None => self.xnew[self.node(i)],
            };
            warea += self.calculate_conn_warea(n, i, stage, head);
        }
        warea
    }

    /// Wetted area of connection j of lake n (lak_calculate_conn_warea).
    pub fn calculate_conn_warea(&self, n: usize, j: usize, stage: f64, head: f64) -> f64 {
        let topl = self.telev[j];
        let botl = self.belev[j];
        let mut vv = self.calculate_cond_head(j, stage, head);
        if self.ictype[j] == 2 || self.ictype[j] == 3 {
            if vv > topl {
                vv = topl;
            }
            let t = self.table(n);
            let (first, last) = (t.start, t.end - 1);
            if vv <= self.tabstage[first] {
                self.tabwarea[first]
            } else if vv >= self.tabstage[last] {
                self.tabwarea[last]
            } else {
                linear_interpolation(&self.tabstage[t.clone()], &self.tabwarea[t], vv)
            }
        } else {
            let sat = if self.icelltype[self.node(j)] == 0 {
                DONE
            } else {
                s_quadratic_saturation(topl, botl, vv, None)
            };
            sat * self.warea[j]
        }
    }

    /// Volume of lake n at stage (lak_calculate_vol).
    pub fn calculate_vol(&self, n: usize, stage: f64) -> f64 {
        let mut volume = DZERO;
        if self.ntabrow[n] > 0 {
            let t = self.table(n);
            let (first, last) = (t.start, t.end - 1);
            if stage <= self.tabstage[first] {
                volume = self.tabvolume[first];
            } else if stage >= self.tabstage[last] {
                let ds = stage - self.tabstage[last];
                let sa = self.tabsarea[last];
                volume = self.tabvolume[last] + ds * sa;
            } else {
                volume = linear_interpolation(&self.tabstage[t.clone()], &self.tabvolume[t], stage);
            }
        } else {
            for i in self.conns(n) {
                let topl = self.telev[i];
                let botl = self.belev[i];
                let sat = s_quadratic_saturation(topl, botl, stage, None);
                let sa = sat * self.sarea[i];
                let v = if stage < botl {
                    DZERO
                } else if stage > botl && stage < topl {
                    sa * (stage - botl)
                } else {
                    sa * (topl - botl) + sa * (stage - topl)
                };
                volume += v;
            }
        }
        volume
    }

    /// Total conductance of lake n at stage (lak_calculate_conductance).
    pub fn calculate_conductance(&self, n: usize, stage: f64) -> f64 {
        let mut conductance = DZERO;
        for i in self.conns(n) {
            conductance += self.calculate_conn_conductance(n, i, stage, stage);
        }
        conductance
    }

    /// Stage or head that sets the conductance of connection j
    /// (lak_calculate_cond_head).
    pub fn calculate_cond_head(&self, j: usize, stage: f64, head: f64) -> f64 {
        let topl = self.telev[j];
        let ss = stage.min(topl);
        let hh = head.min(topl);
        if self.igwhcopt > 0 {
            hh
        } else if self.inewton > 0 {
            ss.max(hh)
        } else {
            DHALF * (ss + hh)
        }
    }

    /// Conductance of connection j of lake n (lak_calculate_conn_conductance).
    pub fn calculate_conn_conductance(&self, n: usize, j: usize, stage: f64, head: f64) -> f64 {
        let mut vscratio = DONE;
        let topl = self.telev[j];
        let botl = self.belev[j];
        let vv = self.calculate_cond_head(j, stage, head);
        let mut sat = s_quadratic_saturation(topl, botl, vv, None);
        if self.ictype[j] == 0 {
            if (topl - botl).abs() < DPREC {
                sat = DONE;
            }
        } else if self.ictype[j] == 1 {
            if self.icelltype[self.node(j)] == 0 {
                sat = DONE;
            }
        } else if self.ictype[j] == 2 || self.ictype[j] == 3 {
            sat = if self.icelltype[self.node(j)] == 0 {
                let vv = self.telev[j];
                self.calculate_conn_warea(n, j, vv, vv)
            } else {
                self.calculate_conn_warea(n, j, stage, head)
            };
        }
        if self.ivsc == 1 {
            vscratio = if stage > head {
                self.viscratios[2 * j]
            } else {
                self.viscratios[2 * j + 1]
            };
        }
        sat * self.satcond[j] * vscratio
    }

    /// Exchange of lake n with all its cells at stage, positive into the
    /// lake (lak_calculate_exchange).
    pub fn calculate_exchange(&self, n: usize, stage: f64) -> f64 {
        let mut totflow = DZERO;
        for j in self.conns(n) {
            let hgwf = self.xnew[self.node(j)];
            totflow += self.calculate_conn_exchange(n, j, stage, hgwf).0;
        }
        totflow
    }

    /// Exchange through connection j of lake n, positive into the lake, and
    /// the coefficient and right-hand side it adds to the cell
    /// (lak_calculate_conn_exchange).
    pub fn calculate_conn_exchange(
        &self,
        n: usize,
        j: usize,
        stage: f64,
        head: f64,
    ) -> (f64, f64, f64) {
        let cond = self.calculate_conn_conductance(n, j, stage, head);
        let botl = self.belev[j];
        let ss = if stage >= botl { stage } else { botl };
        let hh = if head >= botl { head } else { botl };
        let mut flow = cond * (hh - ss);
        let (mut gwfhcof, mut gwfrhs) = if head >= botl {
            (-cond, -cond * ss)
        } else {
            (DZERO, flow)
        };
        if self.idense != 0 {
            self.calculate_density_exchange(
                j,
                stage,
                head,
                cond,
                botl,
                &mut flow,
                &mut gwfhcof,
                &mut gwfrhs,
            );
        }
        (flow, gwfhcof, gwfrhs)
    }

    /// Exchange through connection j of lake n and its derivatives with
    /// stage and head (lak_calculate_conn_exchange_deriv).
    pub fn calculate_conn_exchange_deriv(
        &self,
        n: usize,
        j: usize,
        stage: f64,
        head: f64,
    ) -> (f64, f64, f64) {
        let cond = self.calculate_conn_conductance(n, j, stage, head);
        let botl = self.belev[j];
        let (ss, dps) = if stage >= botl {
            (stage, DONE)
        } else {
            (botl, DZERO)
        };
        let (hh, dph) = if head >= botl {
            (head, DONE)
        } else {
            (botl, DZERO)
        };
        let flow = cond * (hh - ss);
        (flow, -cond * dps, cond * dph)
    }

    /// Exchange through connection j of lake n limited by the water in
    /// source: inflow is added to it with iflag 1, and outflow taken from it
    /// with iflag 2. Returns the flow, whether the lake went dry, and the
    /// cell coefficient and right-hand side (lak_estimate_conn_exchange).
    pub fn estimate_conn_exchange(
        &self,
        iflag: i32,
        n: usize,
        j: usize,
        stage: f64,
        head: f64,
        source: &mut f64,
    ) -> (f64, i32, f64, f64) {
        let mut idry = 0;
        let (mut flow, gwfhcof, gwfrhs) = self.calculate_conn_exchange(n, j, stage, head);
        if iflag == 1 {
            if flow > DZERO {
                *source += flow;
            }
        } else if iflag == 2 {
            if -flow > *source {
                flow = -*source;
                *source = DZERO;
                idry = 1;
            } else if flow < DZERO {
                *source += flow;
            }
        }
        (flow, idry, gwfhcof, gwfrhs)
    }

    /// Whether lake n is embedded: its first (and only) connection is an
    /// embedded connection; a lake with no connections is not
    /// (lak_is_embedded).
    pub fn is_embedded(&self, n: usize) -> bool {
        let c = self.conns(n);
        !c.is_empty() && (self.ictype[c.start] == 2 || self.ictype[c.start] == 3)
    }

    /// Rainfall on lake n (lak_calculate_rainfall).
    pub fn calculate_rainfall(&self, n: usize, stage: f64) -> f64 {
        let sa = if self.is_embedded(n) {
            self.sareamax[n]
        } else {
            self.calculate_sarea(n, stage)
        };
        self.rainfall[n] * sa
    }

    /// Mover inflow to lake n (lak_calculate_external).
    pub fn calculate_external(&self, n: usize) -> f64 {
        if self.imover == 1 {
            self.qfrommvr[n]
        } else {
            DZERO
        }
    }

    /// Withdrawal from lake n limited by avail, which it reduces
    /// (lak_calculate_withdrawal).
    pub fn calculate_withdrawal(&self, n: usize, avail: &mut f64) -> f64 {
        let mut wr = self.withdrawal[n];
        if wr > *avail {
            wr = -*avail;
        } else if wr > DZERO {
            wr = -wr;
        }
        *avail += wr;
        wr
    }

    /// Evaporation from lake n limited by avail, which it reduces
    /// (lak_calculate_evaporation).
    pub fn calculate_evaporation(&self, n: usize, stage: f64, avail: &mut f64) -> f64 {
        let sa = self.calculate_sarea(n, stage);
        let mut ev = sa * self.evaporation[n];
        if ev > *avail {
            ev = if is_close(*avail, DPREC) {
                DZERO
            } else {
                -*avail
            };
        } else {
            ev = -ev;
        }
        *avail += ev;
        ev
    }

    /// Inflow to lake n from upstream outlets (lak_calculate_outlet_inflow).
    pub fn calculate_outlet_inflow(&self, n: usize) -> f64 {
        let mut outinf = DZERO;
        for i in 0..self.noutlets {
            if self.lakeout[i] as usize == n + 1 {
                outinf -= self.simoutrate[i];
                if self.imover == 1 {
                    outinf -= self.qtomvr[i];
                }
            }
        }
        outinf
    }

    /// Rate of outlet i at depth d over its invert, and the gravity term.
    fn outlet_rate(&self, i: usize, stage: f64) -> f64 {
        let mut rate = DZERO;
        let mut d = stage - self.outinvert[i];
        if self.outdmax > DZERO && d > self.outdmax {
            d = self.outdmax;
        }
        let g = DGRAVITY * self.convlength * self.convtime * self.convtime;
        match self.iouttype[i] {
            0 => rate = self.outrate[i],
            1 => {
                if d > DZERO {
                    // keep the root of the depth behind its test
                    let d = black_box(d);
                    let c = self.convlength.powf(DONETHIRD) * self.convtime;
                    let mut gsm = DZERO;
                    if self.outrough[i] > DZERO {
                        gsm = guarded_div(DONE, self.outrough[i], self.outrough[i] > DZERO);
                    }
                    rate =
                        -c * gsm * self.outwidth[i] * d.powf(DFIVETHIRDS) * self.outslope[i].sqrt();
                }
            }
            2 if d > DZERO => {
                let d = black_box(d);
                rate = -DTWOTHIRDS * DCD * self.outwidth[i] * d * (DTWO * g * d).sqrt();
            }
            _ => {}
        }
        rate
    }

    /// Outflow of the outlets of lake n at stage, a specified rate limited
    /// by avail, which it reduces; stores each outlet rate
    /// (lak_calculate_outlet_outflow).
    pub fn calculate_outlet_outflow(&mut self, n: usize, stage: f64, avail: &mut f64) -> f64 {
        let mut outoutf = DZERO;
        for i in 0..self.noutlets {
            if !self.leaves(i, n) {
                continue;
            }
            let mut rate = self.outlet_rate(i, stage);
            if self.iouttype[i] == 0 && -rate > *avail {
                rate = -*avail;
            }
            self.simoutrate[i] = rate;
            *avail += rate;
            outoutf += rate;
        }
        outoutf
    }

    /// Outflow of the outlets of lake n at stage without the limit
    /// (lak_outlet_outflow_rate).
    pub fn outlet_outflow_rate(&self, n: usize, stage: f64) -> f64 {
        let mut qout = DZERO;
        for i in 0..self.noutlets {
            if self.leaves(i, n) {
                qout += self.outlet_rate(i, stage);
            }
        }
        qout
    }

    /// Outflow of lake n through outlets that leave the model
    /// (lak_get_external_outlet).
    pub fn get_external_outlet(&self, n: usize) -> f64 {
        let mut outoutf = DZERO;
        for i in 0..self.noutlets {
            if self.leaves(i, n) && self.lakeout[i] <= 0 {
                outoutf += self.simoutrate[i];
            }
        }
        outoutf
    }

    /// Mover outflow of lake n through outlets that leave the model
    /// (lak_get_external_mover).
    pub fn get_external_mover(&self, n: usize) -> f64 {
        let mut outoutf = DZERO;
        if self.imover == 1 {
            for i in 0..self.noutlets {
                if self.leaves(i, n) && self.lakeout[i] <= 0 {
                    outoutf += self.qtomvr[i];
                }
            }
        }
        outoutf
    }

    /// Stage of lake n holding volume vol, by secant and bisection
    /// (lak_vol2stage).
    pub fn vol2stage(&self, n: usize, vol: f64) -> f64 {
        let mut s0 = self.lakebot[n];
        let v0 = self.calculate_vol(n, s0);
        let mut s1 = self.laketop[n];
        let v1 = self.calculate_vol(n, s1);
        if vol <= v0 {
            return s0;
        }
        if vol >= v1 {
            let sa = self.calculate_sarea(n, s1);
            return s1 + (vol - v1) / sa;
        }
        let en0 = s0;
        let en1 = s1;
        let mut sm = DZERO;
        let mut f0 = vol - v0;
        let mut f1 = vol - v1;
        let mut fm = DZERO;
        let mut ibs = 0;
        let mut ds = DZERO;
        let mut ds0 = DZERO;
        for i in 1..=150 {
            let denom = f1 - f0;
            if denom != DZERO {
                ds = guarded_div(f1 * (s1 - s0), denom, denom != DZERO);
            } else {
                ibs = 13;
            }
            if i == 1 {
                ds0 = ds;
            }
            if sm < en0 || sm > en1 {
                ibs = 13;
            }
            if ds * ds0 < DPREC || ds.abs() > ds0.abs() {
                ibs += 1;
            }
            if ibs > 12 {
                ds = DHALF * (s1 - s0);
                ibs = 0;
            }
            sm = s1 - ds;
            if ds.abs() < DEM6 {
                break;
            }
            let vm = self.calculate_vol(n, sm);
            fm = vol - vm;
            s0 = s1;
            f0 = f1;
            s1 = sm;
            f1 = fm;
            ds0 = ds;
        }
        if ds.abs() >= DEM6
            && let Some(f) = self.vol2stage_failed
        {
            f(self.iout, n as i32 + 1, fm, sm, vol, ds);
        }
        sm
    }

    /// Store the stage of each lake and the conductance of each connection
    /// in the bound array (lak_bound_update).
    pub fn bound_update(&mut self) {
        if self.nbound == 0 {
            return;
        }
        for n in 0..self.nlakes {
            let hlak = self.xnewpak[n];
            for j in self.conns(n) {
                let head = self.xnew[self.node(j)];
                let clak = self.calculate_conn_conductance(n, j, hlak, head);
                self.bound[j * self.ncolbnd] = hlak;
                self.bound[j * self.ncolbnd + 1] = clak;
            }
        }
    }

    /// Solve the stage of each active lake by substitution, or with
    /// only_legacy only the lakes on the legacy solver (lak_solve).
    pub fn solve(&mut self, update: bool, only_legacy: bool) {
        let delt = self.delt;
        for n in 0..self.nlakes {
            if only_legacy && self.ilegacy[n] == 0 {
                self.ncncvr[n] = 1;
                continue;
            }
            self.ncncvr[n] = 0;
            self.surfin[n] = DZERO;
            self.surfout[n] = DZERO;
            self.surfout1[n] = DZERO;
            if self.xnewpak[n] < self.lakebot[n] {
                self.xnewpak[n] = self.lakebot[n];
            }
            if self.gwfiss != 0 {
                self.xoldpak[n] = self.xnewpak[n];
            }
            self.iseepc[n] = 0;
            self.idhc[n] = 0;
            self.en1[n] = self.lakebot[n];
            self.r1[n] = self.calculate_residual(n, self.en1[n], None);
            self.en2[n] = self.laketop[n];
            self.r2[n] = self.calculate_residual(n, self.en2[n], None);
        }
        for i in 0..self.noutlets {
            if only_legacy && self.ilegacy[self.lakein[i] as usize - 1] == 0 {
                continue;
            }
            self.simoutrate[i] = DZERO;
        }
        for n in 0..self.nlakes {
            self.surfin[n] = self.calculate_outlet_inflow(n);
        }
        for n in 0..self.nlakes {
            let hlak0 = self.xoldpak[n];
            let hlak = self.xnewpak[n];
            let ro = self.runoff[n];
            let qinf = self.inflow[n];
            let ex = self.calculate_external(n);
            let v0 = self.calculate_vol(n, hlak0);
            let v1 = self.calculate_vol(n, hlak);
            self.flwin[n] = self.surfin[n] + ro + qinf + ex + v0.max(v1) / delt;
        }
        for n in 0..self.nlakes {
            let outinf = self.calculate_outlet_inflow(n);
            self.flwin[n] += outinf;
        }
        let maxiter = self.maxlakit;
        for iter in 1..=maxiter {
            let mut ncnv = 0;
            for &c in self.ncncvr.iter() {
                if c == 0 {
                    ncnv = 1;
                }
            }
            if iter == maxiter {
                ncnv = 0;
            }
            let converged = ncnv == 0;
            for n in 0..self.nlakes {
                self.evap[n] = DZERO;
                self.precip[n] = DZERO;
                self.precip1[n] = DZERO;
                self.seep[n] = DZERO;
                self.seep1[n] = DZERO;
                self.evap1[n] = DZERO;
                self.evapo[n] = DZERO;
                self.withr[n] = DZERO;
                self.withr1[n] = DZERO;
                self.flwiter[n] = self.flwin[n];
                self.flwiter1[n] = self.flwin[n];
                if self.gwfiss != 0 {
                    self.flwiter[n] = DEP20;
                    self.flwiter1[n] = DEP20;
                }
                for j in self.conns(n) {
                    self.hcof[j] = DZERO;
                    self.rhs[j] = DZERO;
                }
            }
            for n in 0..self.nlakes {
                if only_legacy && self.ilegacy[n] == 0 {
                    continue;
                }
                self.estimate_seepage_single(n, ncnv);
            }
            for n in 0..self.nlakes {
                if only_legacy && self.ilegacy[n] == 0 {
                    continue;
                }
                self.solve_single(n, iter, maxiter, ncnv, update);
            }
            if converged {
                break;
            }
        }
        if self.imover == 1 && !only_legacy {
            for i in 0..self.noutlets {
                self.qformvr[i] += -self.simoutrate[i];
            }
        }
    }

    /// One Newton update of the stage of lake n, with a bisection backup
    /// (lak_solve_single).
    pub fn solve_single(&mut self, n: usize, iter: i32, maxiter: i32, ncnv: i32, update: bool) {
        let delt = self.delt;
        let delh = self.delh;
        if self.iboundpak[n] == 0 {
            self.ncncvr[n] = 1;
            return;
        }
        let mut ibflg = 0;
        let mut hlak = self.xnewpak[n];
        if iter < maxiter {
            self.stageiter[n] = self.xnewpak[n];
        }
        // water still available at the stage and the perturbed stage
        let mut flwiter = self.flwiter[n];
        let mut flwiter1 = self.flwiter1[n];
        let ra = self.calculate_rainfall(n, hlak);
        self.precip[n] = ra;
        flwiter += ra;
        let ra = self.calculate_rainfall(n, hlak + delh);
        self.precip1[n] = ra;
        flwiter1 += ra;
        self.withr[n] = self.calculate_withdrawal(n, &mut flwiter);
        self.withr1[n] = self.calculate_withdrawal(n, &mut flwiter1);
        self.evap[n] = self.calculate_evaporation(n, hlak, &mut flwiter);
        self.evap1[n] = self.calculate_evaporation(n, hlak + delh, &mut flwiter1);
        self.surfout1[n] = self.calculate_outlet_outflow(n, hlak + delh, &mut flwiter1);
        self.surfout[n] = self.calculate_outlet_outflow(n, hlak, &mut flwiter);
        self.flwiter[n] = flwiter;
        self.flwiter1[n] = flwiter1;
        self.surfin[n] = self.calculate_outlet_inflow(n);
        if ncnv != 1 {
            return;
        }
        let dh = if self.iboundpak[n] > 0 && update {
            let hlak0 = self.xoldpak[n];
            hlak = self.xnewpak[n];
            let v0 = self.calculate_vol(n, hlak0);
            let v1 = self.calculate_vol(n, hlak);
            let ro = self.runoff[n];
            let qinf = self.inflow[n];
            let ex = self.calculate_external(n);
            self.flwin[n] = self.surfin[n] + ro + qinf + ex + v0.max(v1) / delt;
            let mut resid = self.precip[n]
                + self.evap[n]
                + self.withr[n]
                + ro
                + qinf
                + ex
                + self.surfin[n]
                + self.surfout[n]
                + self.seep[n];
            let mut resid1 = self.precip1[n]
                + self.evap1[n]
                + self.withr1[n]
                + ro
                + qinf
                + ex
                + self.surfin[n]
                + self.surfout1[n]
                + self.seep1[n];
            hlak = self.xnewpak[n];
            if self.gwfiss != 1 {
                let v1 = self.calculate_vol(n, hlak);
                resid += (v0 - v1) / delt;
                let v1 = self.calculate_vol(n, hlak + delh);
                resid1 += (v0 - v1) / delt;
            }
            let mut d;
            if (resid1 - resid).abs() > DZERO {
                let derv = (resid1 - resid) / delh;
                d = DZERO;
                if derv.abs() > DPREC {
                    d = guarded_div(resid, derv, derv.abs() > DPREC);
                }
            } else {
                if resid < DZERO {
                    resid = DZERO;
                }
                d = self.vol2stage(n, resid);
                d = hlak - d;
                self.ncncvr[n] = 1;
            }
            let mut ts = hlak - d;
            if iter == 1 {
                self.dh0[n] = d;
            }
            let adh = d.abs();
            let adh0 = self.dh0[n].abs();
            let mut residb = DZERO;
            if (ts >= self.en2[n] || ts < self.en1[n])
                && (adh > adh0 || (ts - self.lakebot[n]) < DPREC)
            {
                residb = resid;
                self.bisection(n, &mut ibflg, hlak, &mut ts, &mut d, &mut residb);
            }
            if iter == 1 {
                self.seep0[n] = self.seep[n];
            }
            if self.seep[n] * self.seep0[n] < DPREC {
                self.iseepc[n] += 1;
            } else {
                self.iseepc[n] = 0;
            }
            let mut idhp = 0;
            if d * self.dh0[n] < DPREC {
                idhp = 1;
            }
            if d.abs() > adh0 {
                idhp = 1;
            }
            if idhp == 1 {
                self.idhc[n] += 1;
            }
            if ibflg == 1 && (self.iseepc[n] > 7 || self.idhc[n] > 12) {
                self.bisection(n, &mut ibflg, hlak, &mut ts, &mut d, &mut residb);
            }
            d
        } else {
            DZERO
        };
        hlak -= dh;
        if hlak < self.lakebot[n] {
            hlak = self.lakebot[n];
        }
        let area = self.calculate_sarea(n, hlak);
        let qtolfact = if area > DZERO {
            guarded_div(delt, area, area > DZERO)
        } else {
            DZERO
        };
        let resid = self.calculate_residual(n, hlak, None);
        if dh.abs() < delh && resid.abs() * qtolfact < self.dmaxchg {
            self.ncncvr[n] = 1;
        }
        self.xnewpak[n] = hlak;
        self.seep0[n] = self.seep[n];
        self.dh0[n] = dh;
    }

    /// Seepage of lake n at its stage and the perturbed stage, and on the
    /// last pass the cell coefficients and right-hand sides
    /// (lak_estimate_seepage_single).
    pub fn estimate_seepage_single(&mut self, n: usize, ncnv: i32) {
        let delh = self.delh;
        if self.iboundpak[n] == 0 {
            return;
        }
        for i in 1..=2 {
            if self.gwfiss != 0 {
                self.xoldpak[n] = self.xnewpak[n];
            }
            let hlak = self.xnewpak[n];
            for j in self.conns(n) {
                let igwfnode = self.node(j);
                let head = self.xnew[igwfnode];
                if self.ncncvr[n] == 2 || self.ibound[igwfnode] <= 0 {
                    continue;
                }
                let mut src = self.flwiter[n];
                let (qlakgw, idry, gwfhcof, gwfrhs) =
                    self.estimate_conn_exchange(i, n, j, hlak, head, &mut src);
                self.flwiter[n] = src;
                let mut src = self.flwiter1[n];
                let (qlakgw1, _, _, _) =
                    self.estimate_conn_exchange(i, n, j, hlak + delh, head, &mut src);
                self.flwiter1[n] = src;
                if ncnv == 0 && i == 2 {
                    if j + 1 == self.maxbound {
                        self.ncncvr[n] = 2;
                    }
                    if idry != 1 {
                        self.hcof[j] = gwfhcof;
                        self.rhs[j] = gwfrhs;
                    } else {
                        self.hcof[j] = DZERO;
                        self.rhs[j] = qlakgw;
                    }
                }
                if i == 2 {
                    self.seep[n] += qlakgw;
                    self.seep1[n] += qlakgw1;
                }
            }
        }
    }

    /// Bisect for the stage of lake n that reduces the residual
    /// (lak_bisection).
    pub fn bisection(
        &mut self,
        n: usize,
        ibflg: &mut i32,
        hlak: f64,
        temporary_stage: &mut f64,
        dh: &mut f64,
        residual: &mut f64,
    ) {
        *ibflg = 1;
        let mut temporary_stage0 = hlak;
        let mut endpoint1 = self.en1[n];
        let mut endpoint2 = self.en2[n];
        // the Fortran evaluates the residual here and discards it
        let _ = self.calculate_residual(n, *temporary_stage, None);
        if hlak > endpoint1 && hlak < endpoint2 {
            endpoint2 = hlak;
        }
        for _ in 0..self.maxlakit {
            *temporary_stage = DHALF * (endpoint1 + endpoint2);
            *residual = self.calculate_residual(n, *temporary_stage, None);
            if residual.abs() == DZERO || (temporary_stage0 - *temporary_stage).abs() < self.dmaxchg
            {
                break;
            }
            let residuala = self.calculate_residual(n, endpoint1, None);
            if DONE.copysign(residuala) == DONE.copysign(*residual) {
                endpoint1 = *temporary_stage;
            } else {
                endpoint2 = *temporary_stage;
            }
            temporary_stage0 = *temporary_stage;
        }
        *dh = hlak - *temporary_stage;
    }

    /// Water available to lake n at stage hlak from the aquifer, rain,
    /// runoff, inflow, the mover, and storage, with the heads raised by
    /// headp; also returns the rain, runoff, inflow, and mover terms
    /// (lak_calculate_available).
    pub fn calculate_available(
        &self,
        n: usize,
        hlak: f64,
        headp: Option<f64>,
    ) -> (f64, f64, f64, f64, f64) {
        let hp = headp.unwrap_or(DZERO);
        let mut avail = DZERO;
        for j in self.conns(n) {
            let igwfnode = self.node(j);
            if self.ibound[igwfnode] == 0 {
                continue;
            }
            let head = self.xnew[igwfnode] + hp;
            self.estimate_conn_exchange(1, n, j, hlak, head, &mut avail);
        }
        let ra = self.calculate_rainfall(n, hlak);
        avail += ra;
        let ro = self.runoff[n];
        avail += ro;
        let qinf = self.inflow[n];
        avail += qinf;
        let ex = self.calculate_external(n);
        avail += ex;
        let v0 = self.calculate_vol(n, self.xoldpak[n]);
        avail += v0 / self.delt;
        (avail, ra, ro, qinf, ex)
    }

    /// Residual of the water budget of lake n at stage hlak; stores the
    /// outlet rates at that stage (lak_calculate_residual).
    pub fn calculate_residual(&mut self, n: usize, hlak: f64, headp: Option<f64>) -> f64 {
        let hp = headp.unwrap_or(DZERO);
        let (mut avail, ra, ro, qinf, ex) = self.calculate_available(n, hlak, Some(hp));
        let mut seep = DZERO;
        for j in self.conns(n) {
            let igwfnode = self.node(j);
            if self.ibound[igwfnode] == 0 {
                continue;
            }
            let head = self.xnew[igwfnode] + hp;
            let (qlakgw, _, _, _) = self.estimate_conn_exchange(2, n, j, hlak, head, &mut avail);
            seep += qlakgw;
        }
        let wr = self.calculate_withdrawal(n, &mut avail);
        let ev = self.calculate_evaporation(n, hlak, &mut avail);
        let sout = self.calculate_outlet_outflow(n, hlak, &mut avail);
        let sin = self.calculate_outlet_inflow(n);
        let mut resid = ra + ev + wr + ro + qinf + ex + sin + sout + seep;
        if self.gwfiss != 1 {
            let hlak0 = self.xoldpak[n];
            let v0 = self.calculate_vol(n, hlak0);
            let v1 = self.calculate_vol(n, hlak);
            resid += (v0 - v1) / self.delt;
        }
        resid
    }

    /// Add the density terms to the exchange through connection j and its
    /// coefficient and right-hand side (lak_calculate_density_exchange).
    #[allow(clippy::too_many_arguments)]
    pub fn calculate_density_exchange(
        &self,
        j: usize,
        stage: f64,
        head: f64,
        cond: f64,
        botl: f64,
        flow: &mut f64,
        gwfhcof: &mut f64,
        gwfrhs: &mut f64,
    ) {
        let dt = &self.denseterms[3 * j..3 * j + 3];
        let (ss, stage_below_bot, rdenselak) = if stage >= botl {
            (stage, false, dt[0])
        } else {
            (botl, true, dt[1])
        };
        let (hh, head_below_bot, rdensegwf) = if head >= botl {
            (head, false, dt[1])
        } else {
            (botl, true, dt[0])
        };
        if rdensegwf == DZERO || (stage_below_bot && head_below_bot) {
            return;
        }
        let rdenseavg = DHALF * (rdenselak + rdensegwf);
        let mut d1 = cond * (rdenseavg - DONE);
        *gwfhcof -= d1;
        *gwfrhs -= d1 * ss;
        d1 *= hh - ss;
        *flow += d1;
        if !stage_below_bot && !head_below_bot {
            let elevgwf = dt[2];
            let elevlak = if self.ictype[j] == 0 || self.ictype[j] == 3 {
                botl
            } else {
                elevgwf
            };
            let elevavg = DHALF * (elevlak + elevgwf);
            let havg = DHALF * (hh + ss);
            let d2 = cond * (havg - elevavg) * (rdensegwf - rdenselak);
            *gwfrhs += d2;
            *flow += d2;
        }
    }

    /// Water budget of lake n at stage without the lakebed seepage, with the
    /// losses ramped to zero as the lake dries (lak_budget_nogwf).
    pub fn budget_nogwf(&self, n: usize, stage: f64) -> f64 {
        let ra = self.calculate_rainfall(n, stage);
        let ro = self.runoff[n];
        let qin = self.inflow[n];
        let ex = self.calculate_external(n);
        let surfin = self.calculate_outlet_inflow(n);
        let qout = self.outlet_outflow_rate(n, stage);
        let sa = self.calculate_sarea(n, stage);
        let mut sf = DONE;
        if self.surfdep > DZERO {
            sf = s_quadratic_saturation(
                self.lakebot[n] + self.surfdep,
                self.lakebot[n],
                stage,
                None,
            );
        }
        let mut b = ra
            + ro
            + qin
            + ex
            + surfin
            + (qout - self.evaporation[n] * sa - self.withdrawal[n]) * sf;
        if self.gwfiss != 1 {
            let v0 = self.calculate_vol(n, self.xoldpak[n]);
            let v1 = self.calculate_vol(n, stage);
            b += (v0 - v1) / self.delt;
        }
        b
    }

    /// Switch a lake to the legacy solver when its stage keeps changing much
    /// faster than its connected heads (lak_set_legacy).
    pub fn set_legacy(&mut self, kiter: i32, icnvgmod: i32) {
        let headratio = DTEN;
        let nstuckmax = 5;
        if self.iimplicit == 0 {
            return;
        }
        if kiter == 1 {
            for n in 0..self.nlakes {
                self.ilegacy[n] = 0;
                self.nstuck[n] = 0;
                for j in self.conns(n) {
                    let igwfnode = self.node(j);
                    if self.ibound[igwfnode] >= 1 {
                        self.holdconn[j] = self.xnew[igwfnode];
                    }
                }
            }
            return;
        }
        if icnvgmod != 0 {
            return;
        }
        for n in 0..self.nlakes {
            if self.iboundpak[n] < 1 {
                continue;
            }
            let dstage = (self.xnewpak[n] - self.s0[n]).abs();
            let mut dhead = DZERO;
            for j in self.conns(n) {
                let igwfnode = self.node(j);
                if self.ibound[igwfnode] >= 1 {
                    dhead = dhead.max((self.xnew[igwfnode] - self.holdconn[j]).abs());
                    self.holdconn[j] = self.xnew[igwfnode];
                }
            }
            if self.ilegacy[n] != 0 {
                continue;
            }
            if dstage > self.dmaxchg && dstage > headratio * dhead {
                self.nstuck[n] += 1;
            } else {
                self.nstuck[n] = 0;
            }
            if self.nstuck[n] > nstuckmax {
                self.ilegacy[n] = 1;
            }
        }
    }
}

/// The error for a lake (`itemno` > 0) or outlet (`itemno` <= 0, the
/// negative of the outlet number) that is not one of the `nlakes` lakes
/// or `noutlets` outlets (lak_check_valid); None when it is.
pub fn check_valid(itemno: i32, nlakes: usize, noutlets: usize) -> Option<String> {
    let ival = itemno.unsigned_abs() as usize;
    if itemno > 0 {
        if ival < 1 || ival > nlakes {
            return Some(format!(
                "LAKENO {itemno} must be greater than 0 and less than or equal to {nlakes}."
            ));
        }
    } else if ival < 1 || ival > noutlets {
        return Some(format!(
            "IOUTLET {itemno} must be greater than 0 and less than or equal to {noutlets}."
        ));
    }
    None
}

/// A value in a LAK period's PRINT_INPUT table.
pub enum Term {
    Text(String),
    Real(f64),
}

/// One row of a LAK period's PRINT_INPUT table: the lake or outlet
/// number, the setting, and two values.
pub struct PeriodRow {
    pub itemno: i32,
    pub keyword: String,
    pub values: [Term; 2],
}

/// The PRINT_INPUT table of a LAK period (lak_rp): `text` and `packname`
/// name the package, `kper` is the period.
pub fn period_table(text: &str, packname: &str, kper: i32, rows: &[PeriodRow]) -> Table {
    let title = format!(
        "{} PACKAGE ({}) DATA FOR PERIOD {kper:>6}",
        text.trim(),
        packname.trim()
    );
    let mut t = Table::new(
        title.as_bytes(),
        TableOptions {
            maxbound: 1,
            ntableterm: 4,
            transient: false,
            lineseparator: true,
            sep: b' ',
            finalize: false,
        },
    );
    let padded = |text: &str| {
        let mut b = text.as_bytes().to_vec();
        b.resize(LINELENGTH, b' ');
        b
    };
    let _ = t.initialize_column(&padded("NUMBER"), 10, TABCENTER);
    let _ = t.initialize_column(&padded("KEYWORD"), 20, TABLEFT);
    for n in 1..=2 {
        let _ = t.initialize_column(&padded(&format!("VALUE {n:>6}")), 15, TABCENTER);
    }
    for r in rows {
        let _ = t.add_integer(r.itemno);
        let _ = t.add_string(r.keyword.as_bytes());
        for v in &r.values {
            let _ = match v {
                Term::Text(s) => t.add_string(s.as_bytes()),
                Term::Real(x) => t.add_real(*x),
            };
        }
    }
    t.finalize_table();
    t
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn items_are_checked_as_lakes_or_outlets() {
        assert_eq!(check_valid(2, 2, 0), None);
        assert_eq!(
            check_valid(3, 2, 0).as_deref(),
            Some("LAKENO 3 must be greater than 0 and less than or equal to 2.")
        );
        assert_eq!(check_valid(-1, 2, 1), None);
        assert_eq!(
            check_valid(-2, 2, 1).as_deref(),
            Some("IOUTLET -2 must be greater than 0 and less than or equal to 1.")
        );
        assert!(check_valid(0, 2, 1).is_some());
    }

    #[test]
    fn period_table_has_four_columns() {
        let rows = [PeriodRow {
            itemno: 1,
            keyword: "STATUS".to_string(),
            values: [
                Term::Text("ACTIVE".to_string()),
                Term::Text(" ".to_string()),
            ],
        }];
        let t = period_table("             LAK", "LAK-1", 2, &rows);
        assert_eq!(t.terms.len(), 4);
        assert_eq!(t.title, b"LAK PACKAGE (LAK-1) DATA FOR PERIOD      2");
        assert!(!t.out.is_empty());
    }
}
