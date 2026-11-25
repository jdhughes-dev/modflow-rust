//! Evapotranspiration from the unsaturated zone and the water table
//! (uzf-et.f90).

use super::uzf_waves::leadspeed;
use crate::model::model_utilities::uzf_cell_group::{CellGroup, Store, TooManyWaves};
use crate::model::model_utilities::uzf_et_util::{etfunc_lin, etfunc_nlin};
use crate::utilities::constants::{
    DEM3, DEM4, DEM5, DEM6, DEM7, DEM10, DEM15, DEM30, DONE, DTHREE, DTWO, DZERO,
};
use crate::utilities::guarded_div::guarded_div;

impl CellGroup<'_> {
    /// Potential evapotranspiration left for the water table (setgwpet).
    pub fn setgwpet(&mut self, icell: usize, delt: f64) {
        let mut pet = self.pet[icell] - self.et_uz[icell] / delt;
        if pet < DZERO {
            pet = DZERO;
        }
        self.gw_pet[icell] = pet;
    }

    /// Potential evapotranspiration left for the cell below (setbelowpet).
    pub fn setbelowpet(&mut self, icell: usize, jbelow: usize, delt: f64) {
        let mut pet = DZERO;
        if self.ext_depth_uz[jbelow] > DEM3 {
            pet =
                self.pet[icell] - self.et_uz[icell] / delt - self.gwet[icell] / self.uzfarea[icell];
            if pet < DZERO {
                pet = DZERO;
            }
        }
        self.pet[jbelow] = pet;
    }

    /// Evapotranspiration from the water table and its terms (simgwet).
    pub fn simgwet(
        &mut self,
        igwetflag: i32,
        icell: usize,
        hgwf: f64,
        trhs: &mut f64,
        thcof: &mut f64,
        det: &mut f64,
    ) {
        let c = icell;
        self.gwet[c] = DZERO;
        *trhs = DZERO;
        *thcof = DZERO;
        *det = DZERO;
        let s = self.landtop[c];
        let x = self.ext_depth[c];
        let pet = self.gw_pet[c];
        if self.celbot[c] > hgwf || x < DEM6 {
            return;
        }
        if igwetflag == 1 {
            etfunc_lin(
                s,
                x,
                pet,
                det,
                trhs,
                thcof,
                hgwf,
                self.celtop[c],
                self.celbot[c],
            );
        } else if igwetflag == 2 {
            etfunc_nlin(s, x, pet, det, trhs, hgwf);
        }
        *trhs *= self.uzfarea[c];
        *thcof *= self.uzfarea[c];
        self.gwet[c] = *trhs - (*thcof * hgwf);
    }

    /// Remove evapotranspiration from the waves within the extinction depth
    /// (uzet).
    pub fn uzet(&mut self, icell: usize, delt: f64, ietflag: i32) -> Result<(), TooManyWaves> {
        let c = icell;
        let b = self.base(c);
        let at = |j: usize| b + j - 1;
        let nmax = self.nwaves_max;
        let (thts, thtr, eps, vks) = (
            self.theta_sat[c],
            self.theta_res[c],
            self.bc_eps[c],
            self.vks[c],
        );
        self.et_uz[c] = DZERO;
        if self.ext_depth_uz[c] < DEM7 {
            return Ok(());
        }
        // the extinction depth is not zero past the return above
        let ok = self.ext_depth_uz[c] >= DEM7;
        let petsub = guarded_div(
            self.root_act[c] * self.pet[c] * self.ext_depth_uz[c],
            self.ext_depth[c],
            ok,
        );
        let mut thetaout = guarded_div(delt * petsub, self.ext_depth[c], ok);
        if ietflag == 1 {
            thetaout = guarded_div(delt * self.pet[c], self.ext_depth[c], ok);
        }
        if thetaout < DEM10 {
            return Ok(());
        }
        let mut depth = self.wave_depth[at(1)];
        let st = self.unsat_stor(c, &mut depth);
        if st < DEM4 {
            return Ok(());
        }
        let nwv = self.nwaves[c];
        let mut itest = false;
        self.store_waves(c, Store::Et);
        let mut factor = DONE;
        let dtheta_inv = if thts - thtr < DEM7 {
            DONE / DEM7
        } else {
            guarded_div(DONE, thts - thtr, thts - thtr >= DEM7)
        };
        let mut fmp = DZERO;
        let mut extwc1 = self.theta_ext[c] - thtr;
        if extwc1 < DEM6 {
            extwc1 = DEM7;
        }
        let theta_min = thtr + extwc1;
        let mut numadd = 0;
        let mut fm = st;
        let mut k = 0;
        while !itest {
            k += 1;
            if k > 1 && (fmp - petsub).abs() > DEM5 * petsub {
                let ok = k > 1 && (fmp - petsub).abs() > DEM5 * petsub;
                factor = guarded_div(factor, guarded_div(fm, petsub, ok), ok);
            }
            let n = self.nw(c);
            if n == 1 && self.wave_depth[at(1)] <= self.ext_depth_uz[c] {
                if ietflag == 2 {
                    thetaout = self.wave_et(c, 1, factor);
                }
                if (self.wave_theta[at(1)] - thetaout) > theta_min {
                    self.wave_theta[at(1)] -= thetaout;
                    let sat = (self.wave_theta[at(1)] - thtr) * dtheta_inv;
                    self.wave_flux[at(1)] = vks * sat.powf(eps);
                } else if self.wave_theta[at(1)] > theta_min {
                    self.wave_theta[at(1)] = theta_min;
                    let sat = (self.wave_theta[at(1)] - thtr) * dtheta_inv;
                    self.wave_flux[at(1)] = vks * sat.powf(eps);
                }
            } else if n > 1 && self.wave_depth[at(n)] > self.ext_depth_uz[c] {
                if ietflag == 2 {
                    thetaout = self.wave_et(c, n, factor);
                }
                if n + 1 > nmax {
                    return Err(TooManyWaves);
                }
                if self.wave_theta[at(n)] - thetaout > theta_min {
                    self.wave_theta[at(n + 1)] = self.wave_theta[at(n)] - thetaout;
                    numadd = 1;
                } else if self.wave_theta[at(n)] > theta_min {
                    self.wave_theta[at(n + 1)] = theta_min;
                    numadd = 1;
                }
                if numadd == 1 {
                    self.wave_flux[at(n + 1)] =
                        vks * ((self.wave_theta[at(n + 1)] - thtr) * dtheta_inv).powf(eps);
                    self.wave_speed[at(n + 1)] = leadspeed(
                        self.wave_theta[at(n)],
                        self.wave_theta[at(n + 1)],
                        self.wave_flux[at(n)],
                        self.wave_flux[at(n + 1)],
                        thts,
                        thtr,
                        eps,
                        vks,
                    );
                    self.wave_depth[at(n + 1)] = self.ext_depth_uz[c];
                    self.set_nw(c, n + 1);
                    if self.nw(c) > nmax {
                        return Err(TooManyWaves);
                    }
                } else {
                    numadd = 0;
                }
            } else if n == 1 {
                if n + 1 > nmax {
                    return Err(TooManyWaves);
                }
                if ietflag == 2 {
                    thetaout = self.wave_et(c, 1, factor);
                }
                let theta2 = if (self.wave_theta[at(1)] - thetaout) > theta_min {
                    Some(self.wave_theta[at(1)] - thetaout)
                } else if self.wave_theta[at(1)] > theta_min {
                    Some(theta_min)
                } else {
                    None
                };
                if let Some(theta2) = theta2
                    && thetaout > DEM30
                {
                    self.wave_theta[at(2)] = theta2;
                    let sat = (self.wave_theta[at(2)] - thtr) * dtheta_inv;
                    self.wave_flux[at(2)] = vks * sat.powf(eps);
                    self.wave_depth[at(2)] = self.ext_depth_uz[c];
                    self.wave_speed[at(2)] = leadspeed(
                        self.wave_theta[at(1)],
                        self.wave_theta[at(2)],
                        self.wave_flux[at(1)],
                        self.wave_flux[at(2)],
                        thts,
                        thtr,
                        eps,
                        vks,
                    );
                    self.set_nw(c, n + 1);
                    if self.nw(c) > nmax {
                        return Err(TooManyWaves);
                    }
                }
            } else {
                let mut j;
                if self.wave_depth[at(1)] - self.ext_depth_uz[c] > DEM7 {
                    let mut jext = 2;
                    let mut diff;
                    loop {
                        diff = self.wave_depth[at(jext)] - self.ext_depth_uz[c];
                        if diff > DZERO {
                            jext += 1;
                        } else {
                            break;
                        }
                    }
                    if self.wave_theta[at(jext)] > theta_min {
                        if diff.abs() > DEM5 {
                            if self.nw(c) + 1 > nmax {
                                return Err(TooManyWaves);
                            }
                            self.shift_waves(c, -1, self.nw(c) + 1, jext, -1);
                            self.wave_depth[at(jext)] = self.ext_depth_uz[c];
                            self.set_nw(c, self.nw(c) + 1);
                            if self.nw(c) > nmax {
                                return Err(TooManyWaves);
                            }
                        }
                        j = jext;
                    } else {
                        let mut jwet = self.nw(c);
                        j = jext + 1;
                        while j < self.nw(c) {
                            if self.wave_theta[at(j)] > theta_min {
                                jwet = j;
                                j = self.nw(c) + 1;
                            }
                            j += 1;
                        }
                        j = jwet;
                    }
                } else {
                    j = 1;
                }
                let mut hasprev = false;
                let mut fluxprev = DZERO;
                while j <= self.nw(c) {
                    if ietflag == 2 {
                        thetaout = self.wave_et(c, j, factor);
                    }
                    if self.wave_theta[at(j)] > theta_min {
                        if self.wave_theta[at(j)] - thetaout > theta_min {
                            self.wave_theta[at(j)] -= thetaout;
                        } else if self.wave_theta[at(j)] > theta_min {
                            self.wave_theta[at(j)] = theta_min;
                        }
                        if j == 1 {
                            self.wave_flux[at(j)] =
                                vks * ((self.wave_theta[at(j)] - thtr) * dtheta_inv).powf(eps);
                            fluxprev = self.wave_flux[at(j)];
                        }
                        if j > 1 {
                            let flux1 = if hasprev {
                                fluxprev
                            } else {
                                let sat = (self.wave_theta[at(j - 1)] - thtr) * dtheta_inv;
                                vks * sat.powf(eps)
                            };
                            let sat = (self.wave_theta[at(j)] - thtr) * dtheta_inv;
                            let flux2 = vks * sat.powf(eps);
                            self.wave_flux[at(j)] = flux2;
                            fluxprev = flux2;
                            self.wave_speed[at(j)] = leadspeed(
                                self.wave_theta[at(j - 1)],
                                self.wave_theta[at(j)],
                                flux1,
                                flux2,
                                thts,
                                thtr,
                                eps,
                                vks,
                            );
                        }
                        hasprev = true;
                    } else {
                        hasprev = false;
                    }
                    j += 1;
                }
            }
            // merge waves with the same water content
            let mut j: usize = 1;
            while j < self.nw(c) {
                if (self.wave_theta[at(j)] - self.wave_theta[at(j + 1)]).abs() < DEM6 {
                    self.shift_waves(c, 1, j + 1, self.nw(c) - 1, 1);
                    self.set_nw(c, self.nw(c) - 1);
                } else {
                    j += 1;
                }
            }
            let mut depth = self.wave_depth[at(1)];
            fm = self.unsat_stor(c, &mut depth);
            self.et_uz[c] = st - fm;
            fm = self.et_uz[c] / delt;
            if self.et_uz[c] < DZERO || (petsub - fm < -DEM15 && ietflag == 2) {
                self.load_waves(c, Store::Et);
                self.nwaves[c] = nwv;
                self.et_uz[c] = DZERO;
            } else {
                itest = true;
            }
            fmp = fm;
            if k > 100 {
                itest = true;
            } else if ietflag < 2 {
                fmp = petsub;
                itest = true;
            }
        }
        Ok(())
    }

    /// Water content removed from wave j by evapotranspiration based on
    /// capillary pressure.
    fn wave_et(&self, icell: usize, j: usize, factor: f64) -> f64 {
        let k = self.base(icell) + j - 1;
        let hcap = self.caph(icell, self.wave_theta[k]);
        self.rate_et_z(icell, factor, self.wave_flux[k], hcap)
    }

    /// Capillary pressure head at water content tho (caph).
    pub fn caph(&self, icell: usize, tho: f64) -> f64 {
        let c = icell;
        let mut caph = -DEM6;
        let mut star = (tho - self.theta_res[c]) / (self.theta_sat[c] - self.theta_res[c]);
        if star < DEM15 {
            star = DEM15;
        }
        let lambda = DTWO / (self.bc_eps[c] - DTHREE);
        if star > DEM15 {
            if tho - self.theta_sat[c] < DEM15 {
                caph = self.air_entry[c] * star.powf(-DONE / lambda);
            } else {
                caph = DZERO;
            }
        }
        caph
    }

    /// Evapotranspiration rate at pressure head h (rate_et_z).
    pub fn rate_et_z(&self, icell: usize, factor: f64, fktho: f64, h: f64) -> f64 {
        let rate = factor * fktho * (h - self.root_pot[icell]);
        if rate < DZERO { DZERO } else { rate }
    }
}
