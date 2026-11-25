//! Kinematic-wave routing through the unsaturated zone (uzf-waves.f90).

use crate::model::model_utilities::uzf_cell_group::{CellGroup, Store, TooManyWaves};
use crate::utilities::constants::{
    DEM3, DEM6, DEM7, DEM9, DEM12, DEM15, DEM30, DEP20, DONE, DTWO, DZERO,
};
use crate::utilities::guarded_div::guarded_div;

impl CellGroup<'_> {
    /// Start a cell with one wave at its initial water content (setwaves).
    pub fn setwaves(&mut self, icell: usize) {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        self.flux_to_wt[c] = DZERO;
        self.set_nw(c, 1);
        let thick = self.celtop[c] - self.water_table[c];
        for j in 1..=self.nwaves_max {
            self.wave_depth[at(j)] = DZERO;
            self.wave_theta[at(j)] = self.theta_res[c];
        }
        if thick > DZERO {
            self.wave_depth[at(1)] = thick;
            self.wave_theta[at(1)] = self.theta_init[c];
            let mut top = self.wave_theta[at(1)] - self.theta_res[c];
            if top < DZERO {
                top = DZERO;
            }
            let mut bottom = self.theta_sat[c] - self.theta_res[c];
            if bottom < DZERO {
                bottom = DZERO;
            }
            self.wave_flux[at(1)] = self.vks[c] * (top / bottom).powf(self.bc_eps[c]);
            if self.wave_theta[at(1)] < self.theta_res[c] {
                self.wave_theta[at(1)] = self.theta_res[c];
            }
            if top > DZERO {
                self.wave_speed[at(1)] = DZERO;
            } else {
                self.wave_flux[at(1)] = DZERO;
                self.wave_speed[at(1)] = DZERO;
            }
        } else {
            self.wave_flux[at(1)] = DZERO;
            self.wave_depth[at(1)] = DZERO;
            self.wave_speed[at(1)] = DZERO;
            self.wave_theta[at(1)] = self.theta_res[c];
        }
    }

    /// Route the waves of a cell through the time step and add the water
    /// reaching the water table to `totfluxtot` (routewaves).
    pub fn routewaves(
        &mut self,
        totfluxtot: &mut f64,
        delt: f64,
        ietflag: i32,
        icell: usize,
    ) -> Result<(), TooManyWaves> {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        self.flux_to_wt[c] = DZERO;
        self.et_uz[c] = DZERO;
        let thick = self.celtop[c] - self.water_table[c];
        let thickold = self.celtop[c] - self.water_table_old[c];
        if thickold < DZERO {
            for j in 1..=self.nw(c) {
                self.wave_theta[at(j)] = self.theta_res[c];
                self.wave_depth[at(j)] = DZERO;
                self.wave_speed[at(j)] = DZERO;
                self.wave_flux[at(j)] = DZERO;
            }
            self.set_nw(c, 1);
        }
        self.uzflow(thick, thickold, delt, ietflag, c)?;
        *totfluxtot += self.flux_to_wt[c];
        Ok(())
    }

    /// Copy wave j + shft to wave j for j from strt to stp by cntr
    /// (shift_waves).
    pub fn shift_waves(&mut self, icell: usize, shft: isize, strt: usize, stp: usize, cntr: isize) {
        let b = self.base(icell) as isize - 1;
        let count = (stp as isize - strt as isize + cntr) / cntr;
        let mut j = strt as isize;
        for _ in 0..count.max(0) {
            let (to, from) = ((b + j) as usize, (b + j + shft) as usize);
            self.wave_theta[to] = self.wave_theta[from];
            self.wave_depth[to] = self.wave_depth[from];
            self.wave_flux[to] = self.wave_flux[from];
            self.wave_speed[to] = self.wave_speed[from];
            j += cntr;
        }
    }

    /// Save the waves of a cell (store_waves).
    pub fn store_waves(&mut self, icell: usize, store: Store) {
        let b = self.base(icell);
        let n = self.nw(icell);
        let s = match store {
            Store::Solve => &mut self.wavsav,
            Store::Et => &mut self.etsav,
        };
        for j in 0..n {
            s.theta[j] = self.wave_theta[b + j];
            s.depth[j] = self.wave_depth[b + j];
            s.flux[j] = self.wave_flux[b + j];
            s.speed[j] = self.wave_speed[b + j];
        }
        *s.nwaves = n as i32;
    }

    /// Restore the saved waves of a cell (load_waves).
    pub fn load_waves(&mut self, icell: usize, store: Store) {
        let b = self.base(icell);
        let s = match store {
            Store::Solve => &self.wavsav,
            Store::Et => &self.etsav,
        };
        let n = *s.nwaves as usize;
        for j in 0..n {
            self.wave_theta[b + j] = s.theta[j];
            self.wave_depth[b + j] = s.depth[j];
            self.wave_flux[b + j] = s.flux[j];
            self.wave_speed[b + j] = s.speed[j];
        }
        self.nwaves[icell] = n as i32;
    }

    /// Add a wave for a rise of the water table or a change in
    /// infiltration, move the waves down, and remove evapotranspiration
    /// (uzflow).
    fn uzflow(
        &mut self,
        thick: f64,
        thickold: f64,
        delt: f64,
        ietflag: i32,
        icell: usize,
    ) -> Result<(), TooManyWaves> {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        let mut time = DZERO;
        self.flux_to_wt[c] = DZERO;
        let (eps_thick, eps_flux) = factors(self.itmuni);
        if (thick - thickold) > eps_thick {
            let thetadif = (self.wave_theta[at(1)] - self.theta_res[c]).abs();
            if thetadif > DEM6 {
                self.shift_waves(c, -1, self.nw(c) + 1, 2, -1);
                if self.wave_depth[at(2)] < DEM30 {
                    self.wave_depth[at(2)] = (*self.ntrailwaves as f64 + DTWO) * DEM6;
                }
                if self.wave_theta[at(2)] > self.theta_res[c] {
                    let dtheta = self.wave_theta[at(2)] - self.theta_res[c];
                    self.wave_speed[at(2)] = guarded_div(
                        self.wave_flux[at(2)],
                        dtheta,
                        self.wave_theta[at(2)] > self.theta_res[c],
                    );
                } else {
                    self.wave_speed[at(2)] = DZERO;
                }
                self.wave_theta[at(1)] = self.theta_res[c];
                self.wave_flux[at(1)] = DZERO;
                self.wave_speed[at(1)] = DZERO;
                self.wave_depth[at(1)] = thick;
                self.set_nw(c, self.nw(c) + 1);
                if self.nw(c) >= self.nwaves_max {
                    return Err(TooManyWaves);
                }
            } else {
                self.wave_depth[at(1)] = thick;
            }
        }
        let mut thetab = self.wave_theta[at(1)];
        let mut fluxb = self.wave_flux[at(1)];
        self.flux_to_wt[c] = DZERO;
        let mut single_wave = false;
        let dflux_surf = self.surf_infil[c] - self.wave_flux[at(self.nw(c))];
        if dflux_surf > eps_flux || dflux_surf < -eps_flux {
            self.set_nw(c, self.nw(c) + 1);
            if self.nw(c) >= self.nwaves_max {
                return Err(TooManyWaves);
            }
        } else if self.nw(c) == 1 {
            single_wave = true;
        }
        if self.nw(c) > 1 {
            let mut trail_added = false;
            if dflux_surf < -eps_flux {
                self.trailwav(c)?;
                trail_added = true;
            }
            self.leadwav(
                &mut time,
                &mut single_wave,
                trail_added,
                &mut thetab,
                &mut fluxb,
                dflux_surf,
                eps_flux,
                delt,
                c,
            );
        }
        if single_wave {
            self.flux_to_wt[c] += (delt - time) * self.wave_flux[at(1)];
        }
        if ietflag > 0 {
            self.uzet(c, delt, ietflag)?;
        }
        Ok(())
    }

    /// Add trailing waves behind a drop in infiltration (trailwav).
    pub fn trailwav(&mut self, icell: usize) -> Result<(), TooManyWaves> {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        let (thts, thtr, eps, vks) = (
            self.theta_sat[c],
            self.theta_res[c],
            self.bc_eps[c],
            self.vks[c],
        );
        let ntrail = *self.ntrailwaves;
        let eps_m1 = eps - DONE;
        let dtheta_inv = DONE / (thts - thtr);
        let nw = self.nw(c);
        let nwaves_m1 = nw - 1;
        let sat = (self.surf_infil[c] / vks).powf(DONE / eps);
        let theta_surf = (sat * (thts - thtr)) + thtr;
        if self.wave_theta[at(nwaves_m1)] - theta_surf > DEM9 {
            let mut fnuminc = DZERO;
            for jk in 1..=ntrail {
                fnuminc += jk as f64;
            }
            let theta_step = guarded_div(
                self.wave_theta[at(nwaves_m1)] - theta_surf,
                fnuminc - DONE,
                self.wave_theta[at(nwaves_m1)] - theta_surf > DEM9,
            );
            let mut jj = ntrail;
            let ftrail = ntrail as f64 + DONE;
            for j in nw..=(nw as i32 + ntrail - 1).max(0) as usize {
                if j > self.nwaves_max {
                    return Err(TooManyWaves);
                }
                if j > nw {
                    self.wave_theta[at(j)] =
                        self.wave_theta[at(j - 1)] - ((ftrail - jj as f64) * theta_step);
                } else {
                    self.wave_theta[at(j)] = self.wave_theta[at(j - 1)] - DEM9;
                }
                jj -= 1;
                if self.wave_theta[at(j)] <= thtr + DEM9 {
                    self.wave_theta[at(j)] = thtr + DEM9;
                }
                let sat = (self.wave_theta[at(j)] - thtr) * dtheta_inv;
                self.wave_flux[at(j)] = vks * sat.powf(eps);
                self.wave_speed[at(j)] = leadspeed(
                    self.wave_theta[at(j)],
                    self.wave_theta[at(j - 1)],
                    self.wave_flux[at(j)],
                    self.wave_flux[at(j - 1)],
                    thts,
                    thtr,
                    eps,
                    vks,
                );
                self.wave_depth[at(j)] = DZERO;
                if j == nw {
                    self.wave_depth[at(j)] += (ntrail + 1) as f64 * DEM9;
                } else {
                    self.wave_depth[at(j)] = self.wave_depth[at(j - 1)] - DEM9;
                }
            }
            self.nwaves[c] = nw as i32 + ntrail - 1;
            if self.nw(c) >= self.nwaves_max {
                return Err(TooManyWaves);
            }
        } else {
            self.wave_theta[at(nw)] = self.wave_theta[at(nw - 1)];
            self.wave_depth[at(nw)] = DZERO;
            let mut sat = (self.wave_theta[at(nw)] - thtr) * dtheta_inv;
            self.wave_flux[at(nw)] = vks * sat.powf(eps);
            if sat < DEM30 {
                sat = DZERO;
            }
            self.wave_speed[at(nw)] = eps * vks * dtheta_inv * sat.powf(eps_m1);
            self.wave_theta[at(nw)] = theta_surf;
        }
        Ok(())
    }

    /// Set the leading wave, then move the waves down through the time step,
    /// merging waves that overtake one another and removing those that
    /// reach the water table (leadwav).
    #[allow(clippy::too_many_arguments)]
    fn leadwav(
        &mut self,
        time: &mut f64,
        single_wave: &mut bool,
        trail_added: bool,
        thetab: &mut f64,
        fluxb: &mut f64,
        dflux_surf: f64,
        eps_flux: f64,
        delt: f64,
        icell: usize,
    ) {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        let (thts, thtr, eps, vks) = (
            self.theta_sat[c],
            self.theta_res[c],
            self.bc_eps[c],
            self.vks[c],
        );
        if !trail_added && dflux_surf > eps_flux {
            let n = self.nw(c);
            self.wave_flux[at(n)] = self.surf_infil[c];
            if self.wave_flux[at(n)] < DEM30 {
                self.wave_flux[at(n)] = DZERO;
            }
            self.wave_theta[at(n)] =
                (((self.wave_flux[at(n)] / vks).powf(DONE / eps)) * (thts - thtr)) + thtr;
            self.wave_speed[at(n)] = leadspeed(
                self.wave_theta[at(n - 1)],
                self.wave_theta[at(n)],
                self.wave_flux[at(n - 1)],
                self.wave_flux[at(n)],
                thts,
                thtr,
                eps,
                vks,
            );
            self.wave_depth[at(n)] = DZERO;
        }
        let mut diff = DONE;
        let mut wave_exited = false;
        let mut flux_bot_prev = self.wave_flux[at(1)];
        if self.nw(c) == 0 {
            *single_wave = true;
        }
        if *single_wave {
            return;
        }
        while diff > DEM6 {
            let n = self.nw(c);
            let nwavp1 = n + 1;
            let time_left = delt - *time;
            for j in 1..=n {
                self.overtake_time[j - 1] = DEP20;
                self.wave_merges[j - 1] = 0;
            }
            let mut dt_first = time_left;
            if n > 2 {
                for j in 2..nwavp1 {
                    let ftest = self.wave_speed[at(j - 1)] - self.wave_speed[at(j)];
                    if ftest.abs() > DEM30 {
                        self.overtake_time[j - 1] = guarded_div(
                            self.wave_depth[at(j)] - self.wave_depth[at(j - 1)],
                            ftest,
                            ftest.abs() > DEM30,
                        );
                        if self.overtake_time[j - 1] < DEM30 {
                            self.overtake_time[j - 1] = DEP20;
                        }
                    }
                }
            }
            let mut dt_to_bottom = DEP20;
            if n > 1 && self.wave_speed[at(2)] > DZERO {
                let mut bottom = self.wave_speed[at(2)];
                if bottom < DEM15 {
                    bottom = DEM15;
                }
                dt_to_bottom = (self.wave_depth[at(1)] - self.wave_depth[at(2)]) / bottom;
                if dt_to_bottom < DZERO {
                    dt_to_bottom = DEM12;
                }
            }
            let mut j_first = 0;
            for j in (3..=n).rev() {
                if dt_first - self.overtake_time[j - 1] > -DEM9 {
                    self.wave_merges[j - 1] = 1;
                    j_first = j;
                    dt_first = self.overtake_time[j - 1];
                }
            }
            for j in 3..=n {
                if dt_first - self.overtake_time[j - 1] < DEM9 && j != j_first {
                    self.wave_merges[j - 1] = 0;
                }
            }
            let mut iremove = 0;
            let mut time_new = *time;
            let mut fcheck = (*time + dt_first) - delt;
            if dt_first < DEM7 {
                fcheck = -DONE;
            }
            if dt_to_bottom < dt_first && *time + dt_to_bottom < delt {
                for j in 2..nwavp1 {
                    self.wave_depth[at(j)] += self.wave_speed[at(j)] * dt_to_bottom;
                }
                *fluxb = self.wave_flux[at(2)];
                *thetab = self.wave_theta[at(2)];
                wave_exited = true;
                self.shift_waves(c, 1, 1, n - 1, 1);
                iremove = 1;
                time_new = *time + dt_to_bottom;
                self.wave_speed[at(1)] = DZERO;
            } else if fcheck < DZERO && n > 2 {
                for j in 2..nwavp1 {
                    self.wave_depth[at(j)] += self.wave_speed[at(j)] * dt_first;
                }
                for j in 3..n + 1 {
                    if self.wave_merges[j - 1] == 1 {
                        let jmerge = j;
                        let (theta1, flux1) = if j == 3 {
                            (*thetab, *fluxb)
                        } else {
                            (self.wave_theta[at(j - 2)], self.wave_flux[at(j - 2)])
                        };
                        self.wave_speed[at(j)] = leadspeed(
                            theta1,
                            self.wave_theta[at(j)],
                            flux1,
                            self.wave_flux[at(j)],
                            thts,
                            thtr,
                            eps,
                            vks,
                        );
                        self.shift_waves(c, 1, jmerge - 1, n - 1, 1);
                        iremove += 1;
                    }
                }
                time_new += dt_first;
            } else {
                for j in 2..nwavp1 {
                    self.wave_depth[at(j)] += self.wave_speed[at(j)] * time_left;
                }
                time_new = delt;
            }
            self.flux_to_wt[c] += flux_bot_prev * (time_new - *time);
            if wave_exited {
                flux_bot_prev = self.wave_flux[at(1)];
                wave_exited = false;
            }
            self.set_nw(c, n - iremove);
            *time = time_new;
            diff = delt - *time;
            if self.nw(c) == 1 {
                *single_wave = true;
                break;
            }
        }
    }

    /// Water stored above the residual water content between the top of a
    /// cell and depth d1, which is limited to the depth of the first wave
    /// (unsat_stor).
    pub fn unsat_stor(&self, icell: usize, d1: &mut f64) -> f64 {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        let thtr = self.theta_res[c];
        let n = self.nw(c);
        let mut fm = DZERO;
        let mut jabove = n + 1;
        if *d1 > self.wave_depth[at(1)] {
            *d1 = self.wave_depth[at(1)];
        }
        for j in 1..=n {
            if self.wave_depth[at(j)] - *d1 < -DEM30 {
                jabove = j;
                break;
            }
        }
        if jabove > n {
            fm += (self.wave_theta[at(n)] - thtr) * *d1;
        } else if n > 1 {
            if jabove > 1 {
                fm +=
                    (self.wave_theta[at(jabove - 1)] - thtr) * (*d1 - self.wave_depth[at(jabove)]);
            }
            for j in jabove..n {
                fm += (self.wave_theta[at(j)] - thtr)
                    * (self.wave_depth[at(j)] - self.wave_depth[at(j + 1)]);
            }
            fm += (self.wave_theta[at(n)] - thtr) * self.wave_depth[at(n)];
        } else {
            fm += (self.wave_theta[at(1)] - thtr) * *d1;
        }
        fm
    }

    /// Update the waves of a cell at the end of a time step for the new
    /// water table (update_wav).
    pub fn update_wav(&mut self, icell: usize, delt: f64, iss: i32, itest: i32) {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        let thtr = self.theta_res[c];
        let bot = self.water_table[c];
        let top = self.celtop[c];
        let thick = top - bot;
        let nwaves_hold = self.nw(c);
        if itest == 1 {
            self.wave_flux[at(1)] = DZERO;
            self.wave_theta[at(1)] = thtr;
            return;
        }
        if iss == 1 {
            let dtheta_inv = if self.theta_sat[c] - thtr < DEM7 {
                DONE / DEM7
            } else {
                guarded_div(
                    DONE,
                    self.theta_sat[c] - thtr,
                    self.theta_sat[c] - thtr >= DEM7,
                )
            };
            self.flux_to_wt[c] = self.surf_infil[c] * delt;
            self.water_table_old[c] = self.water_table[c];
            self.wave_theta[at(1)] = self.theta_init[c];
            self.wave_flux[at(1)] =
                self.vks[c] * ((self.wave_theta[at(1)] - thtr) * dtheta_inv).powf(self.bc_eps[c]);
            self.wave_depth[at(1)] = thick;
            self.wave_speed[at(1)] = thick;
            self.set_nw(c, 1);
        } else {
            if self.water_table[c] - self.water_table_old[c] > DEM30 {
                let mut jabove = 0;
                for j in 1..=self.nw(c) {
                    if self.wave_depth[at(j)] - thick < -DEM30 {
                        jabove = j;
                        break;
                    }
                }
                self.wave_depth[at(1)] = thick;
                if jabove > 1 {
                    self.wave_speed[at(1)] = DZERO;
                    self.set_nw(c, self.nw(c) - jabove + 2);
                    self.wave_theta[at(1)] = self.wave_theta[at(jabove - 1)];
                    self.wave_flux[at(1)] = self.wave_flux[at(jabove - 1)];
                    if jabove > 2 {
                        let shft = jabove - 2;
                        self.shift_waves(c, shft as isize, 2, nwaves_hold - shft, 1);
                    }
                } else if jabove == 0 {
                    let n = self.nw(c);
                    self.wave_speed[at(1)] = DZERO;
                    self.wave_theta[at(1)] = self.wave_theta[at(n)];
                    self.wave_flux[at(1)] = self.wave_flux[at(n)];
                    self.set_nw(c, 1);
                }
            }
            if thick <= DZERO {
                self.wave_speed[at(1)] = DZERO;
                self.set_nw(c, 1);
                self.wave_theta[at(1)] = thtr;
                self.wave_flux[at(1)] = DZERO;
            }
            self.water_table_old[c] = self.water_table[c];
        }
    }

    /// Add the water released from storage as the water table rises
    /// (uz_rise).
    pub fn uz_rise(&self, icell: usize, totfluxtot: &mut f64) {
        let c = icell;
        if self.water_table[c] - self.water_table_old[c] > DEM30 {
            let mut d1 = self.celtop[c] - self.water_table_old[c];
            let fm1 = self.unsat_stor(c, &mut d1);
            let mut d1 = self.celtop[c] - self.water_table[c];
            let fm2 = self.unsat_stor(c, &mut d1);
            *totfluxtot += fm1 - fm2;
        }
    }

    /// Water content at a depth below the top of a cell
    /// (get_water_content_at_depth).
    pub fn get_water_content_at_depth(&self, icell: usize, depth: f64) -> f64 {
        let c = icell;
        if self.water_table[c] < self.celtop[c] && self.celtop[c] - depth > self.water_table[c] {
            let mut d1 = depth - DEM3;
            let mut d2 = depth + DEM3;
            let f1 = self.unsat_stor(c, &mut d1);
            let f2 = self.unsat_stor(c, &mut d2);
            self.theta_res[c] + (f2 - f1) / (d2 - d1)
        } else {
            self.theta_sat[c]
        }
    }

    /// Average water content of the unsaturated part of a cell (get_wcnew).
    pub fn get_wcnew(&self, icell: usize) -> f64 {
        let c = icell;
        let hgwf = self.water_table[c];
        let top = self.celtop[c];
        let bot = self.celbot[c];
        let thk = top - if bot > hgwf { bot } else { hgwf };
        if thk > DZERO {
            let mut d = thk;
            let fm = self.unsat_stor(c, &mut d);
            guarded_div(fm, thk, thk > DZERO) + self.theta_res[c]
        } else {
            DZERO
        }
    }
}

/// Smallest change in thickness and in flux that adds a wave, in the
/// length and time units of the simulation (factors).
fn factors(itmuni: i32) -> (f64, f64) {
    let factor1 = match itmuni {
        1 => DONE / 86400.0,
        2 => DONE / 1440.0,
        3 => DONE / 24.0,
        5 => 365.0,
        _ => DONE,
    };
    // the Fortran literal 0.3048 is single precision
    let factor2 = DONE / (0.3048_f32 as f64);
    (DEM9 * factor1 * factor2, DEM9 * factor1 * factor2)
}

/// Speed of the wave front between water contents theta1 and theta2
/// (leadspeed).
#[allow(clippy::too_many_arguments)]
pub fn leadspeed(
    theta1: f64,
    theta2: f64,
    flux1: f64,
    mut flux2: f64,
    thts: f64,
    thtr: f64,
    eps: f64,
    vks: f64,
) -> f64 {
    let comp1 = theta2 - theta1;
    let comp2 = (flux2 - flux1).abs();
    let comp3 = theta1 - thtr;
    if comp2 < DEM15 {
        flux2 = flux1 + DEM15;
    }
    let mut speed = if comp1.abs() < DEM30 {
        let eps_m1 = eps - DONE;
        let thsrinv = DONE / (thts - thtr);
        let epsfksths = eps * vks * thsrinv;
        let mut fhold = DEM30;
        if comp3 > DEM30 {
            fhold = (comp3 * thsrinv).powf(eps);
        }
        if fhold < DEM30 {
            fhold = DEM30;
        }
        epsfksths * fhold.powf(eps_m1)
    } else {
        guarded_div(flux2 - flux1, theta2 - theta1, comp1.abs() >= DEM30)
    };
    if speed < DEM30 {
        speed = DEM30;
    }
    speed
}
