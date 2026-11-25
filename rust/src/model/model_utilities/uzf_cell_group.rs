//! Unsaturated-zone cells, with flow routed as kinematic waves
//! (UzfCellGroup.f90).
//!
//! Cells are 0-based. Waves keep the 1-based numbers of the Fortran: wave j
//! of cell c is element c * nwaves_max + j - 1 of the wave arrays.

pub mod ffi;

use crate::utilities::constants::{DEM5, DEM7, DEM14, DEM15, DHALF, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::smoothing_functions::{clamp_prec, s_cubic_linear, s_linear, s_scurve};

/// Waves of one cell saved to be restored later.
pub struct WaveStore<'a> {
    pub depth: &'a mut [f64],
    pub theta: &'a mut [f64],
    pub flux: &'a mut [f64],
    pub speed: &'a mut [f64],
    pub nwaves: &'a mut i32,
}

/// Which saved waves to use: those kept across a solve or across the
/// evapotranspiration iterations.
#[derive(Clone, Copy)]
pub enum Store {
    Solve,
    Et,
}

/// More waves are needed than NWAVESETS allows.
#[derive(Debug)]
pub struct TooManyWaves;

/// The unsaturated-zone cells of a UZF package.
pub struct CellGroup<'a> {
    /// wave capacity of each cell
    pub nwaves_max: usize,
    /// trailing waves created when infiltration drops
    pub ntrailwaves: &'a mut i32,
    /// time unit of the simulation (ITMUNI)
    pub itmuni: i32,
    pub wave_depth: &'a mut [f64],
    pub wave_theta: &'a mut [f64],
    pub wave_flux: &'a mut [f64],
    pub wave_speed: &'a mut [f64],
    pub nwaves: &'a mut [i32],
    pub theta_res: &'a mut [f64],
    pub theta_sat: &'a mut [f64],
    pub theta_init: &'a mut [f64],
    pub bc_eps: &'a mut [f64],
    pub vks: &'a mut [f64],
    pub celtop: &'a mut [f64],
    pub celbot: &'a mut [f64],
    pub landtop: &'a mut [f64],
    pub surfdep: &'a mut [f64],
    pub cellarea: &'a mut [f64],
    pub uzfarea: &'a mut [f64],
    pub landflag: &'a mut [i32],
    /// uzf cell below (1-based), 0 if none
    pub cell_below: &'a mut [i32],
    pub water_table: &'a mut [f64],
    pub water_table_old: &'a mut [f64],
    pub finf_spec: &'a mut [f64],
    pub finf: &'a mut [f64],
    pub finf_rej: &'a mut [f64],
    pub surf_infil: &'a mut [f64],
    pub surf_infil_below: &'a mut [f64],
    pub surf_seep: &'a mut [f64],
    pub flux_to_wt: &'a mut [f64],
    pub pet: &'a mut [f64],
    pub pet_max: &'a mut [f64],
    pub gw_pet: &'a mut [f64],
    pub gwet: &'a mut [f64],
    pub et_uz: &'a mut [f64],
    pub ext_depth: &'a mut [f64],
    pub ext_depth_uz: &'a mut [f64],
    pub theta_ext: &'a mut [f64],
    pub air_entry: &'a mut [f64],
    pub root_pot: &'a mut [f64],
    pub root_act: &'a mut [f64],
    pub wavsav: WaveStore<'a>,
    pub etsav: WaveStore<'a>,
    pub overtake_time: &'a mut [f64],
    pub wave_merges: &'a mut [i32],
}

/// Terms a cell adds to the groundwater equation.
pub struct Terms {
    /// water reaching the water table this time step
    pub totfluxtot: f64,
    pub trhs: f64,
    pub thcof: f64,
    pub deriv: f64,
    pub watercontent: f64,
}

impl CellGroup<'_> {
    /// Element of wave 1 of cell icell.
    pub fn base(&self, icell: usize) -> usize {
        icell * self.nwaves_max
    }

    pub fn nw(&self, icell: usize) -> usize {
        self.nwaves[icell] as usize
    }

    pub fn set_nw(&mut self, icell: usize, n: usize) {
        self.nwaves[icell] = n as i32;
    }

    /// Cell below icell, if there is one.
    pub fn below(&self, icell: usize) -> Option<usize> {
        let j = self.cell_below[icell];
        (j > 0).then(|| j as usize - 1)
    }

    /// Set the properties of a cell (setdata).
    #[allow(clippy::too_many_arguments)]
    pub fn setdata(
        &mut self,
        icell: usize,
        area: f64,
        top: f64,
        bot: f64,
        surfdep: f64,
        vks: f64,
        thtr: f64,
        thts: f64,
        thti: f64,
        eps: f64,
        ntrail: i32,
        landflag: i32,
        ivertcon: i32,
    ) {
        self.landflag[icell] = landflag;
        self.cell_below[icell] = ivertcon;
        self.surfdep[icell] = surfdep;
        self.uzfarea[icell] = area;
        self.cellarea[icell] = area;
        if self.landflag[icell] == 1 {
            self.celtop[icell] = top - DHALF * self.surfdep[icell];
        } else {
            self.celtop[icell] = top;
        }
        self.celbot[icell] = bot;
        self.vks[icell] = vks;
        self.theta_res[icell] = thtr;
        self.theta_sat[icell] = thts;
        self.theta_init[icell] = thti;
        self.bc_eps[icell] = eps;
        *self.ntrailwaves = ntrail;
        self.pet[icell] = DZERO;
        self.ext_depth[icell] = DZERO;
        self.theta_ext[icell] = DZERO;
        self.air_entry[icell] = DZERO;
        self.root_pot[icell] = DZERO;
    }

    /// Set the water table from the head, within the cell (sethead).
    pub fn sethead(&mut self, icell: usize, hgwf: f64) {
        self.water_table[icell] = self.celbot[icell];
        if hgwf > self.celbot[icell] {
            self.water_table[icell] = hgwf;
        }
        if self.water_table[icell] > self.celtop[icell] {
            self.water_table[icell] = self.celtop[icell];
        }
        self.water_table_old[icell] = self.water_table[icell];
    }

    /// Set the infiltration rate, applied only at land surface
    /// (setdatafinf).
    pub fn setdatafinf(&mut self, icell: usize, finf: f64) {
        if self.landflag[icell] == 1 {
            self.finf_spec[icell] = finf;
            self.finf[icell] = finf;
        } else {
            self.finf_spec[icell] = DZERO;
            self.finf[icell] = DZERO;
        }
        self.finf_rej[icell] = DZERO;
        self.surf_infil[icell] = DZERO;
        self.surf_infil_below[icell] = DZERO;
    }

    /// Scale the area of a cell (setdatauzfarea).
    pub fn setdatauzfarea(&mut self, icell: usize, areamult: f64) {
        self.uzfarea[icell] = self.cellarea[icell] * areamult;
    }

    /// Set the potential evapotranspiration and extinction depth, and pass
    /// the land surface down to the cell below (setdataet).
    pub fn setdataet(&mut self, icell: usize, jbelow: Option<usize>, pet: f64, extdp: f64) {
        if self.landflag[icell] == 1 {
            self.pet[icell] = pet;
            self.gw_pet[icell] = pet;
        } else {
            self.pet[icell] = DZERO;
            self.gw_pet[icell] = DZERO;
        }
        let thick = self.celtop[icell] - self.celbot[icell];
        self.ext_depth[icell] = extdp;
        if self.landflag[icell] > 0 {
            self.landtop[icell] = self.celtop[icell];
            self.pet_max[icell] = self.pet[icell];
        }
        if self.landtop[icell] - self.ext_depth[icell] < self.celbot[icell] {
            self.ext_depth_uz[icell] = thick;
        } else {
            self.ext_depth_uz[icell] =
                self.celtop[icell] - (self.landtop[icell] - self.ext_depth[icell]);
        }
        if self.ext_depth_uz[icell] < DZERO {
            self.ext_depth_uz[icell] = DZERO;
        }
        if self.ext_depth_uz[icell] > DEM7 && self.ext_depth[icell] < DEM7 {
            self.ext_depth[icell] = self.ext_depth_uz[icell];
        }
        if let Some(jb) = jbelow {
            self.landtop[jb] = self.landtop[icell];
            self.pet_max[jb] = self.pet_max[icell];
        }
    }

    /// Set the extinction water content (setdataetwc).
    pub fn setdataetwc(&mut self, icell: usize, jbelow: Option<usize>, extwc: f64) {
        self.theta_ext[icell] = extwc;
        if let Some(jb) = jbelow {
            self.theta_ext[jb] = extwc;
        }
    }

    /// Set the air entry and root potentials and the root activity
    /// (setdataetha).
    pub fn setdataetha(
        &mut self,
        icell: usize,
        jbelow: Option<usize>,
        ha: f64,
        hroot: f64,
        rootact: f64,
    ) {
        self.air_entry[icell] = ha;
        self.root_pot[icell] = hroot;
        self.root_act[icell] = rootact;
        if let Some(jb) = jbelow {
            self.air_entry[jb] = ha;
            self.root_pot[jb] = hroot;
            self.root_act[jb] = rootact;
        }
    }

    /// Clear the groundwater discharge to land at a new time step (advance).
    pub fn advance(&mut self, icell: usize) {
        self.surf_seep[icell] = DZERO;
    }

    /// Route infiltration through a cell for the time step at head hgwf and
    /// return its terms, or None if it needs more waves than allowed; the
    /// waves are restored afterwards when `reset_state` is set (solve).
    #[allow(clippy::too_many_arguments)]
    pub fn solve(
        &mut self,
        icell: usize,
        ietflag: i32,
        issflag: i32,
        iseepflag: i32,
        hgwf: f64,
        qfrommvr: f64,
        reset_state: bool,
        delt: f64,
    ) -> Option<Terms> {
        let c = icell;
        let jbelow = self.below(c);
        let mut totfluxtot = DZERO;
        let mut trhsfinf = DZERO;
        let mut thcoffinf = DZERO;
        let mut trhsseep = DZERO;
        let mut thcofseep = DZERO;
        self.finf_rej[c] = DZERO;
        self.surf_infil[c] = self.finf[c] + qfrommvr / self.uzfarea[c];
        self.water_table[c] = hgwf;
        self.surf_seep[c] = DZERO;
        let mut seep = DZERO;
        let mut finfact = DZERO;
        self.et_uz[c] = DZERO;
        self.surf_infil_below[c] = DZERO;
        if let Some(jb) = jbelow {
            self.finf[jb] = DZERO;
        }
        if self.water_table[c] < self.celbot[c] {
            self.water_table[c] = self.celbot[c];
        }
        let mut deriv1 = DZERO;
        let mut deriv2 = DZERO;
        let mut derivfinf = DZERO;
        if reset_state {
            self.store_waves(c, Store::Solve);
        }
        if self.water_table[c] > self.celtop[c] {
            self.water_table[c] = self.celtop[c];
        }
        if self.surf_infil[c] > self.vks[c] {
            self.surf_infil[c] = self.vks[c];
        }
        if self.landflag[c] == 1 {
            self.rejfinf(
                c,
                &mut deriv1,
                hgwf,
                &mut trhsfinf,
                &mut thcoffinf,
                &mut finfact,
            );
            self.surf_infil[c] = finfact;
        }
        self.finf_rej[c] = self.finf[c] + (qfrommvr / self.uzfarea[c]) - self.surf_infil[c];
        if iseepflag > 0 && self.landflag[c] == 1 {
            self.gwseep(
                c,
                &mut deriv2,
                hgwf,
                &mut trhsseep,
                &mut thcofseep,
                &mut seep,
            );
            self.surf_seep[c] = seep;
        }
        let mut test = self.water_table[c];
        if self.water_table_old[c] - test < -DEM15 {
            test = self.water_table_old[c];
        }
        if self.celtop[c] - test > DEM15 {
            if issflag == 0 {
                if self.routewaves(&mut totfluxtot, delt, ietflag, c).is_err() {
                    if reset_state {
                        self.load_waves(c, Store::Solve);
                    }
                    return None;
                }
                self.uz_rise(c, &mut totfluxtot);
                self.flux_to_wt[c] = totfluxtot;
                if let Some(jb) = jbelow {
                    self.addrech(
                        c,
                        jb,
                        hgwf,
                        &mut trhsfinf,
                        &mut thcoffinf,
                        &mut derivfinf,
                        delt,
                    );
                }
            } else {
                self.flux_to_wt[c] = self.surf_infil[c] * delt;
                totfluxtot = self.surf_infil[c] * delt;
            }
            thcoffinf = DZERO;
            trhsfinf = self.flux_to_wt[c] * self.uzfarea[c] / delt;
            if !reset_state {
                self.update_wav(c, delt, issflag, 0);
            }
        } else {
            self.flux_to_wt[c] = self.surf_infil[c] * delt;
            totfluxtot = self.surf_infil[c] * delt;
            if !reset_state {
                self.update_wav(c, delt, issflag, 1);
            }
        }
        let terms = Terms {
            totfluxtot,
            deriv: deriv1 + deriv2 + derivfinf,
            trhs: trhsfinf + trhsseep,
            thcof: thcoffinf + thcofseep,
            watercontent: self.get_wcnew(c),
        };
        if reset_state {
            self.load_waves(c, Store::Solve);
        }
        Some(terms)
    }

    /// Pass the water reaching the water table of a cell to the cell below
    /// as it rises to the bottom of the cell (addrech).
    #[allow(clippy::too_many_arguments)]
    fn addrech(
        &mut self,
        icell: usize,
        jbelow: usize,
        hgwf: f64,
        trhs: &mut f64,
        thcof: &mut f64,
        deriv: &mut f64,
        delt: f64,
    ) {
        let c = icell;
        let range = DEM5;
        *deriv = DZERO;
        *thcof = DZERO;
        *trhs = self.uzfarea[c] * self.flux_to_wt[c] / delt;
        if self.flux_to_wt[c] < DEM14 {
            return;
        }
        let x = hgwf - (self.celbot[c] - range);
        let (scale, dydx) = s_scurve(x, range);
        *deriv = self.uzfarea[c] * dydx * self.flux_to_wt[c] / delt;
        self.finf[jbelow] = (DONE - scale) * self.flux_to_wt[c] / delt;
        let mut fcheck = self.finf[jbelow] - self.vks[jbelow];
        if fcheck < DEM14 {
            fcheck = DZERO;
        }
        self.finf[jbelow] -= fcheck;
        self.surf_infil_below[c] = self.finf[jbelow];
        self.flux_to_wt[c] = scale * self.flux_to_wt[c] + fcheck * delt;
        *trhs = self.uzfarea[c] * self.flux_to_wt[c] / delt;
    }

    /// Reduce infiltration as the water table nears land surface (rejfinf).
    fn rejfinf(
        &mut self,
        icell: usize,
        deriv: &mut f64,
        hgwf: f64,
        trhs: &mut f64,
        thcof: &mut f64,
        finfact: &mut f64,
    ) {
        let c = icell;
        let q = self.surf_infil[c];
        *finfact = q;
        *trhs = *finfact * self.uzfarea[c];
        let (x, range) = clamp_prec(self.celtop[c] - hgwf, self.surfdep[c]);
        let (scale, dydx) = s_linear(x, range);
        *deriv = -q * dydx * self.uzfarea[c] * scale;
        if scale < DONE {
            *finfact = q * scale;
            let ok = scale < DONE;
            *trhs = guarded_div(*finfact * self.uzfarea[c] * self.celtop[c], range, ok);
            *thcof = guarded_div(*finfact * self.uzfarea[c], range, ok);
        }
    }

    /// Groundwater discharge to land surface (gwseep).
    fn gwseep(
        &mut self,
        icell: usize,
        deriv: &mut f64,
        hgwf: f64,
        trhs: &mut f64,
        thcof: &mut f64,
        seep: &mut f64,
    ) {
        let c = icell;
        let q = self.uzfarea[c] * self.vks[c];
        let range = self.surfdep[c];
        let x = hgwf - self.celtop[c];
        let (scale, deriv1) = s_cubic_linear(x, range);
        *seep = scale * q * (hgwf - self.celtop[c]) / range;
        *trhs = scale * q * self.celtop[c] / range;
        *thcof = -scale * q / range;
        let d1 = -deriv1 * q * x / range;
        let d2 = -scale * q / range;
        *deriv = d1 + d2;
        if *seep < DZERO {
            *seep = DZERO;
            *deriv = DZERO;
            *trhs = DZERO;
            *thcof = DZERO;
        }
    }
}
