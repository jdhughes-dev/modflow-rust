//! CSUB delay interbeds (gwf-csub-delay.f90).

use crate::model::ground_water_flow::gwf_csub::{
    Csub, ERR_CHECK, ERR_DELAY_THETA, ERR_DELAY_THICK, calc_znode,
};
use crate::utilities::compaction_util::compact_layer;
use crate::utilities::constants::{DHALF, DHUNDRED, DONE, DPREC, DTHREE, DTWO, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::linear_algebra_utils::solve_tridiagonal;
use crate::utilities::smoothing_functions::{
    s_quadratic_saturation, s_quadratic_saturation_derivative, s_quadratic0sp,
    s_quadratic0sp_derivative,
};

/// Storage coefficients of a delay cell and their derivative.
pub struct DelayStorage {
    pub ssk: f64,
    pub sske: f64,
    /// d(ssk)/d(effective stress)
    pub dsskde: f64,
    /// inelastic weight (0 elastic, 1 inelastic) for the budget split
    pub wfac: f64,
}

impl Csub<'_> {
    /// Count a delay interbed in a non-convertible cell with a head below
    /// the top of a delay cell (csub_delay_head_check).
    pub fn delay_head_check(&mut self, ib: usize) {
        let Some(idelay) = self.delay(ib) else { return };
        let node = self.node(ib);
        for n in 0..self.ndelaycells {
            let z = self.dbz[self.db(n, idelay)];
            let h = self.dbh[self.db(n, idelay)];
            let dzhalf = DHALF * self.dbdzini[self.db(0, idelay)];
            if self.stoiconv[node] == 0 {
                let ztop = z + dzhalf;
                if h < ztop {
                    self.idb_nconv_count[0] += 1;
                    return;
                }
            }
        }
    }

    /// Solve the delay interbed heads for a cell head (csub_delay_sln);
    /// `update` records the largest head change.
    pub fn delay_sln(&mut self, ib: usize, hcell: f64, update: bool) {
        let dclose = DHUNDRED * DPREC;
        self.delay_calc_stress(ib, hcell);
        self.error(ERR_CHECK, 0, 0, DZERO);
        if self.thickini[ib] > DZERO {
            let idelay = self.delay(ib).unwrap();
            let mut iter = 0;
            let mut dhmax0 = DZERO;
            loop {
                iter += 1;
                self.delay_assemble(ib, hcell);
                solve_tridiagonal(
                    self.dbal, self.dbad, self.dbau, self.dbrhs, self.dbdh, self.dbaw,
                );
                let mut dhmax = DZERO;
                for n in 0..self.ndelaycells {
                    let i = self.db(n, idelay);
                    let dh = self.dbdh[n] - self.dbh[i];
                    if dh.abs() > dhmax.abs() {
                        dhmax = dh;
                        if update {
                            self.dbdhmax[idelay] = dhmax;
                        }
                    }
                    self.dbh[i] = self.dbdh[n];
                }
                self.delay_calc_stress(ib, hcell);
                let icnvg = if dhmax.abs() < dclose {
                    true
                } else {
                    iter != 1 && dhmax.abs() - dhmax0.abs() < DPREC
                };
                if icnvg {
                    break;
                }
                dhmax0 = dhmax;
            }
        }
    }

    /// Delay cell elevations and their offsets from the interbed center
    /// (csub_delay_init_zcell).
    pub fn delay_init_zcell(&mut self, ib: usize) {
        let Some(idelay) = self.delay(ib) else { return };
        let node = self.node(ib);
        let b = self.thickini[ib];
        let bot = self.grid.bot[node];
        let top = bot + b;
        let hbar = top;
        // node elevation with the interbed bottom at the cell bottom
        let znode = calc_znode(top, bot, hbar);
        let dz = DHALF * self.dbdzini[self.db(0, idelay)];
        let dzz = DHALF * b;
        let mut z = znode + dzz;
        let mut zr = dzz;
        for n in 0..self.ndelaycells {
            let i = self.db(n, idelay);
            z -= dz;
            self.dbz[i] = z;
            z -= dz;
            zr -= dz;
            if zr.abs() < dz {
                zr = DZERO;
            }
            self.dbrelz[i] = zr;
            zr -= dz;
        }
    }

    /// Geostatic and effective stress in the delay cells
    /// (csub_delay_calc_stress).
    pub fn delay_calc_stress(&mut self, ib: usize, hcell: f64) {
        let idelay = self.delay(ib).unwrap();
        let node = self.node(ib);
        let mut sigma = self.cg_gs[node];
        let botaq = self.grid.bot[node];
        let dzhalf = DHALF * self.dbdzini[self.db(0, idelay)];
        let top = self.dbz[self.db(0, idelay)] + dzhalf;
        let hbar = s_quadratic0sp(hcell, botaq, Some(self.satomega));
        let sgm = self.sgm[node];
        let sgs = self.sgs[node];
        // geostatic stress at the top of the interbed
        let sadd = if hcell < top {
            ((top - hbar) * sgm) + ((hbar - botaq) * sgs)
        } else {
            (top - botaq) * sgs
        };
        sigma -= sadd;
        for n in 0..self.ndelaycells {
            let i = self.db(n, idelay);
            let h = self.dbh[i];
            let z = self.dbz[i];
            let top = z + dzhalf;
            let bot = z - dzhalf;
            let hbar = s_quadratic0sp(h, bot, Some(self.satomega));
            let sadd = if h < top {
                ((top - hbar) * sgm) + ((hbar - bot) * sgs)
            } else {
                (top - bot) * sgs
            };
            sigma += sadd;
            let phead = hbar - bot;
            self.dbgeo[i] = sigma;
            self.dbes[i] = sigma - phead;
        }
    }

    /// Skeletal specific storage of a delay cell
    /// (csub_delay_calc_ssksske).
    pub fn delay_calc_ssksske(&mut self, ib: usize, n: usize, hcell: f64) -> DelayStorage {
        let idelay = self.delay(ib).unwrap();
        let i = self.db(n, idelay);
        let ielastic = self.ielastic[ib];
        let f = if self.lhead_based {
            DONE
        } else {
            let node = self.node(ib);
            let theta = self.dbthetaini[i];
            let topcell = self.grid.top[node];
            let botcell = self.grid.bot[node];
            let hbarcell = s_quadratic0sp(hcell, botcell, Some(self.satomega));
            // center of the saturated part of the cell
            let zcell = calc_znode(topcell, botcell, hbarcell);
            let zcenter = zcell + self.dbrelz[i];
            let dzhalf = DHALF * self.dbdzini[self.db(0, idelay)];
            let top = zcenter + dzhalf;
            let bot = zcenter - dzhalf;
            let h = self.dbh[i];
            let hbar = s_quadratic0sp(h, bot, Some(self.satomega));
            let znode = calc_znode(top, bot, hbar);
            // effective stress at the bottom of the delay cell
            let zbot = self.dbz[i] - dzhalf;
            let es = self.dbes[i];
            let es0 = self.dbes0[i];
            self.calc_sfacts(node, zbot, znode, theta, es, es0, self.dbgeo[i])
        };
        self.idbconvert[i] = 0;
        let sske = f * self.rci[ib];
        let mut ssk = f * self.rci[ib];
        let mut dsskde = DZERO;
        let mut wfac = DZERO;
        if ielastic == 0 {
            let es = self.dbes[i];
            let pcs = self.dbpcs[i];
            if self.pcsomega > DZERO && pcs > DZERO {
                // smooth switch over a window of pcsomega * pcs above pcs
                let estop = pcs + self.pcsomega * pcs;
                let w = s_quadratic_saturation(estop, pcs, es, None);
                ssk = f * (self.rci[ib] + w * (self.ci[ib] - self.rci[ib]));
                if w > DHALF {
                    self.idbconvert[i] = 1;
                }
                wfac = w;
                let dwde = s_quadratic_saturation_derivative(estop, pcs, es, None);
                dsskde = f * (self.ci[ib] - self.rci[ib]) * dwde;
            } else if es > pcs {
                self.idbconvert[i] = 1;
                ssk = f * self.ci[ib];
                wfac = DONE;
            }
        }
        DelayStorage {
            ssk,
            sske,
            dsskde,
            wfac,
        }
    }

    /// Fill the tridiagonal delay interbed system (csub_delay_assemble).
    pub fn delay_assemble(&mut self, ib: usize, hcell: f64) {
        for n in 0..self.ndelaycells {
            let (aii, au, al, r) = if self.inewton == 0 {
                self.delay_assemble_fc(ib, n, hcell)
            } else {
                self.delay_assemble_fn(ib, n, hcell)
            };
            self.dbal[n] = al;
            self.dbau[n] = au;
            self.dbad[n] = aii;
            self.dbrhs[n] = r;
        }
    }

    /// Conductance terms of delay cell n: the diagonal, upper, lower, and
    /// right-hand side.
    fn delay_conductance(
        &self,
        ib: usize,
        n: usize,
        hcell: f64,
        dzini: f64,
    ) -> (f64, f64, f64, f64) {
        let mut aii = DZERO;
        let mut au = DZERO;
        let mut al = DZERO;
        let mut r = DZERO;
        let c = self.kv[ib] / dzini;
        let c2 = DTWO * c;
        let _c3 = DTHREE * c;
        aii -= c2;
        if n == 0 || n == self.ndelaycells - 1 {
            aii -= c;
            r -= c2 * hcell;
        }
        if n > 0 {
            al = c;
        }
        if n < self.ndelaycells - 1 {
            au = c;
        }
        (aii, au, al, r)
    }

    /// Standard formulation terms of delay cell n
    /// (csub_delay_assemble_fc).
    pub fn delay_assemble_fc(&mut self, ib: usize, n: usize, hcell: f64) -> (f64, f64, f64, f64) {
        let idelay = self.delay(ib).unwrap();
        let i = self.db(n, idelay);
        let ielastic = self.ielastic[ib];
        let node = self.node(ib);
        let dzini = self.dbdzini[self.db(0, idelay)];
        let dzhalf = DHALF * dzini;
        let tled = DONE / self.delt;
        let (mut aii, au, al, mut r) = self.delay_conductance(ib, n, hcell, dzini);
        let z = self.dbz[i];
        let zbot = z - dzhalf;
        let h = self.dbh[i];
        let h0 = self.dbh0[i];
        let dz = self.dbdz(i);
        let dz0 = self.dbdz0(i);
        let theta = self.dbtheta(i);
        let theta0 = self.dbtheta0(i);
        let hbar = s_quadratic0sp(h, zbot, Some(self.satomega));
        let (dsn, dsn0) = self.delay_calc_sat(node, idelay, n, h, h0);
        let s = self.delay_calc_ssksske(ib, n, hcell);
        let (ssk, sske) = (s.ssk, s.sske);
        let smult = dzini * tled;
        let gs = self.dbgeo[i];
        let es0 = self.dbes0[i];
        let pcs = self.dbpcs[i];
        aii -= smult * dsn * ssk;
        if ielastic != 0 {
            r -= smult * (dsn * ssk * (gs + zbot) - dsn0 * sske * es0);
        } else {
            r -= smult * (dsn * ssk * (gs + zbot - pcs) + dsn0 * sske * (pcs - es0));
        }
        r += smult * dsn * ssk * (h - hbar);
        // water compressibility
        let wcf = self.brg * tled;
        let wc = dz * wcf * theta;
        let wc0 = dz0 * wcf * theta0;
        aii -= dsn * wc;
        r -= dsn0 * wc0 * h0;
        (aii, au, al, r)
    }

    /// Newton-Raphson formulation terms of delay cell n
    /// (csub_delay_assemble_fn).
    pub fn delay_assemble_fn(&mut self, ib: usize, n: usize, hcell: f64) -> (f64, f64, f64, f64) {
        let idelay = self.delay(ib).unwrap();
        let i = self.db(n, idelay);
        let ielastic = self.ielastic[ib];
        let node = self.node(ib);
        let dzini = self.dbdzini[self.db(0, idelay)];
        let dzhalf = DHALF * dzini;
        let tled = DONE / self.delt;
        let (mut aii, au, al, mut r) = self.delay_conductance(ib, n, hcell, dzini);
        let z = self.dbz[i];
        let zbot = z - dzhalf;
        let h = self.dbh[i];
        let h0 = self.dbh0[i];
        let dz = self.dbdz(i);
        let dz0 = self.dbdz0(i);
        let theta = self.dbtheta(i);
        let theta0 = self.dbtheta0(i);
        let hbar = s_quadratic0sp(h, zbot, Some(self.satomega));
        let hbarderv = s_quadratic0sp_derivative(h, zbot, Some(self.satomega));
        let (dsn, dsn0) = self.delay_calc_sat(node, idelay, n, h, h0);
        let dsnderv = self.delay_calc_sat_derivative(node, idelay, n, hcell);
        let s = self.delay_calc_ssksske(ib, n, hcell);
        let (ssk, sske, dsskde) = (s.ssk, s.sske, s.dsskde);
        let smult = dzini * tled;
        let gs = self.dbgeo[i];
        let es0 = self.dbes0[i];
        let pcs = self.dbpcs[i];
        let qsto;
        let mut stoderv;
        if ielastic != 0 {
            qsto = smult * (dsn * ssk * (gs - hbar + zbot) - dsn0 * sske * es0);
            stoderv = -smult * dsn * ssk * hbarderv + smult * ssk * (gs - hbar + zbot) * dsnderv;
        } else {
            qsto = smult * (dsn * ssk * (gs - hbar + zbot - pcs) + dsn0 * sske * (pcs - es0));
            stoderv =
                -smult * dsn * ssk * hbarderv + smult * ssk * (gs - hbar + zbot - pcs) * dsnderv;
            // d(es)/d(h) = -hbarderv
            stoderv -= smult * dsn * dsskde * hbarderv * (gs - hbar + zbot - pcs);
        }
        if self.ieslag != 0 {
            if ielastic != 0 {
                stoderv -= smult * sske * es0 * dsnderv;
            } else {
                stoderv += smult * sske * (pcs - es0) * dsnderv;
            }
        }
        aii += stoderv;
        r = r - qsto + stoderv * h;
        // water compressibility
        let wcf = self.brg * tled;
        let wc = dz * wcf * theta;
        let wc0 = dz0 * wcf * theta0;
        let qwc = dsn0 * wc0 * h0 - dsn * wc * h;
        let mut wcderv = -dsn * wc - wc * h * dsnderv;
        if self.ieslag != 0 {
            wcderv += wc0 * h0 * dsnderv;
        }
        aii += wcderv;
        r = r - qwc + wcderv * h;
        (aii, au, al, r)
    }

    /// Saturation of delay cell n for the current and previous head
    /// (csub_delay_calc_sat).
    pub fn delay_calc_sat(
        &self,
        node: usize,
        idelay: usize,
        n: usize,
        hcell: f64,
        hcellold: f64,
    ) -> (f64, f64) {
        let (snnew, mut snold) = if self.stoiconv[node] != 0 {
            let i = self.db(n, idelay);
            let dzhalf = DHALF * self.dbdzini[i];
            let top = self.dbz[i] + dzhalf;
            let bot = self.dbz[i] - dzhalf;
            (
                s_quadratic_saturation(top, bot, hcell, Some(self.satomega)),
                s_quadratic_saturation(top, bot, hcellold, Some(self.satomega)),
            )
        } else {
            (DONE, DONE)
        };
        if self.ieslag != 0 {
            snold = snnew;
        }
        (snnew, snold)
    }

    /// Derivative of the saturation of delay cell n
    /// (csub_delay_calc_sat_derivative).
    pub fn delay_calc_sat_derivative(
        &self,
        node: usize,
        idelay: usize,
        n: usize,
        hcell: f64,
    ) -> f64 {
        if self.stoiconv[node] != 0 {
            let i = self.db(n, idelay);
            let dzhalf = DHALF * self.dbdzini[i];
            let top = self.dbz[i] + dzhalf;
            let bot = self.dbz[i] - dzhalf;
            s_quadratic_saturation_derivative(top, bot, hcell, Some(self.satomega))
        } else {
            DZERO
        }
    }

    /// Elastic and inelastic storage change in a delay interbed
    /// (csub_delay_calc_dstor).
    pub fn delay_calc_dstor(&mut self, ib: usize, hcell: f64) -> (f64, f64) {
        let idelay = self.delay(ib).unwrap();
        let ielastic = self.ielastic[ib];
        let node = self.node(ib);
        let mut stoe = DZERO;
        let mut stoi = DZERO;
        let mut ske = DZERO;
        let mut sk = DZERO;
        if self.thickini[ib] > DZERO {
            let fmult = self.dbdzini[self.db(0, idelay)];
            let dzhalf = DHALF * self.dbdzini[self.db(0, idelay)];
            for n in 0..self.ndelaycells {
                let s = self.delay_calc_ssksske(ib, n, hcell);
                let (ssk, sske, wfac) = (s.ssk, s.sske, s.wfac);
                let i = self.db(n, idelay);
                let z = self.dbz[i];
                let zbot = z - dzhalf;
                let h = self.dbh[i];
                let h0 = self.dbh0[i];
                let (dsn, dsn0) = self.delay_calc_sat(node, idelay, n, h, h0);
                let hbar = s_quadratic0sp(h, zbot, Some(self.satomega));
                let (v1, v2) = if ielastic != 0 {
                    (
                        dsn * ssk * (self.dbgeo[i] - hbar + zbot) - dsn0 * sske * self.dbes0[i],
                        DZERO,
                    )
                } else {
                    (
                        dsn * ssk * (self.dbgeo[i] - hbar + zbot - self.dbpcs[i]),
                        dsn0 * sske * (self.dbpcs[i] - self.dbes0[i]),
                    )
                };
                // split the inelastic and elastic storage by wfac
                stoi += wfac * v1 * fmult;
                stoe += ((DONE - wfac) * v1 + v2) * fmult;
                ske += sske * fmult;
                sk += ssk * fmult;
            }
        }
        self.ske[ib] = ske;
        self.sk[ib] = sk;
        (stoe, stoi)
    }

    /// Water compressibility storage change in a delay interbed
    /// (csub_delay_calc_wcomp).
    pub fn delay_calc_wcomp(&self, ib: usize) -> f64 {
        let mut dwc = DZERO;
        if self.thickini[ib] > DZERO {
            let idelay = self.delay(ib).unwrap();
            let node = self.node(ib);
            let tled = DONE / self.delt;
            for n in 0..self.ndelaycells {
                let i = self.db(n, idelay);
                let h = self.dbh[i];
                let h0 = self.dbh0[i];
                let dz = self.dbdz(i);
                let dz0 = self.dbdz0(i);
                let (dsn, dsn0) = self.delay_calc_sat(node, idelay, n, h, h0);
                let wc = dz * self.brg * self.dbtheta(i);
                let wc0 = dz0 * self.brg * self.dbtheta0(i);
                let v = dsn0 * wc0 * h0 - dsn * wc * h;
                dwc += v * tled;
            }
        }
        dwc
    }

    /// Total, inelastic, and elastic compaction of a delay interbed
    /// (csub_delay_calc_comp).
    pub fn delay_calc_comp(&mut self, ib: usize, hcell: f64, hcellold: f64) -> (f64, f64, f64) {
        let idelay = self.delay(ib).unwrap();
        let ielastic = self.ielastic[ib];
        let node = self.node(ib);
        let mut comp = DZERO;
        let mut compi = DZERO;
        let mut compe = DZERO;
        let (snnew, _) = self.calc_sat(node, hcell, hcellold);
        if self.thickini[ib] > DZERO {
            let fmult = self.dbdzini[self.db(0, idelay)];
            for n in 0..self.ndelaycells {
                let i = self.db(n, idelay);
                let h = self.dbh[i];
                let h0 = self.dbh0[i];
                let (dsn, dsn0) = self.delay_calc_sat(node, idelay, n, h, h0);
                let s = self.delay_calc_ssksske(ib, n, hcell);
                let (ssk, sske, wfac) = (s.ssk, s.sske, s.wfac);
                let (v1, v2) = if ielastic != 0 {
                    (dsn * ssk * self.dbes[i] - sske * self.dbes0[i], DZERO)
                } else {
                    (
                        dsn * ssk * (self.dbes[i] - self.dbpcs[i]),
                        dsn0 * sske * (self.dbpcs[i] - self.dbes0[i]),
                    )
                };
                let v = (v1 + v2) * fmult;
                comp += v;
                self.dbcomp[i] = v * snnew;
                compi += wfac * v1 * fmult;
                compe += ((DONE - wfac) * v1 + v2) * fmult;
            }
        }
        comp *= self.rnb[ib];
        compi *= self.rnb[ib];
        compe *= self.rnb[ib];
        (comp, compi, compe)
    }

    /// Delay cell thickness and porosity after compaction
    /// (csub_delay_update).
    pub fn delay_update(&mut self, ib: usize) {
        let idelay = self.delay(ib).unwrap();
        let mut tthick = DZERO;
        let mut wtheta = DZERO;
        for n in 0..self.ndelaycells {
            let i = self.db(n, idelay);
            let mut comp = self.dbtcomp[i] + self.dbcomp[i];
            // compaction of a single interbed of the system
            comp /= self.rnb[ib];
            if comp.abs() > DZERO {
                let mut thick = self.dbdzini[i];
                let mut theta = self.dbthetaini[i];
                compact_layer(comp, &mut thick, &mut theta);
                if thick <= DZERO {
                    self.error(ERR_DELAY_THICK, ib as i32 + 1, n as i32 + 1, thick);
                }
                if theta <= DZERO {
                    self.error(ERR_DELAY_THETA, ib as i32 + 1, n as i32 + 1, theta);
                }
                self.dbdz[i] = thick;
                self.dbtheta[i] = theta;
                tthick += thick;
                wtheta += thick * theta;
            } else {
                let thick = self.dbdz(i);
                let theta = self.dbtheta(i);
                tthick += thick;
                wtheta += thick * theta;
            }
        }
        // thickness-weighted porosity
        if tthick > DZERO {
            wtheta = guarded_div(wtheta, tthick, tthick > DZERO);
        } else {
            tthick = DZERO;
            wtheta = DZERO;
        }
        self.thick[ib] = tthick;
        self.theta[ib] = wtheta;
    }

    /// Delay interbed terms for the cell; hcof h - rhs is the flow to the
    /// cell (csub_delay_fc).
    pub fn delay_fc(&self, ib: usize) -> (f64, f64) {
        let idelay = self.delay(ib).unwrap();
        let mut hcof = DZERO;
        let mut rhs = DZERO;
        if self.thickini[ib] > DZERO {
            let last = self.db(self.ndelaycells - 1, idelay);
            let c1 = DTWO * self.kv[ib] / self.dbdzini[self.db(0, idelay)];
            rhs = -c1 * self.dbh[self.db(0, idelay)];
            let c2 = DTWO * self.kv[ib] / self.dbdzini[last];
            rhs -= c2 * self.dbh[last];
            hcof = c1 + c2;
        }
        (hcof, rhs)
    }

    /// Flow across the top (n = 0) or bottom delay cell
    /// (csub_calc_delay_flow).
    pub fn calc_delay_flow(&self, ib: usize, n: usize, hcell: f64) -> f64 {
        let idelay = self.delay(ib).unwrap();
        let i = self.db(n, idelay);
        let c = DTWO * self.kv[ib] / self.dbdzini[i];
        c * (hcell - self.dbh[i])
    }
}
