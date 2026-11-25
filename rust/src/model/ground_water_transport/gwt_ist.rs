//! Immobile storage and transfer (gwt-ist.f90).

pub mod ffi;

use super::gwt_mst::get_zero_order_decay;
use crate::model::transport_model::isotherm::{
    Isotherm, SORPTION_FREUND, SORPTION_LANG, SORPTION_LINEAR, SORPTION_OFF, freundlich_kd,
    langmuir_kd,
};
use crate::utilities::constants::{DONE, DZERO};

/// The package; the sorption arrays are empty unless sorption is active
/// and the decay arrays unless decay is.
pub struct Ist<'a> {
    pub nodes: usize,
    pub area: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub ia: &'a [i32],
    pub ibound: &'a [i32],
    pub gwfsat: &'a [f64],
    pub idcy: i32,
    pub volfrac: &'a [f64],
    pub porosity: &'a [f64],
    pub zetaim: &'a [f64],
    pub bulk_density: &'a [f64],
    pub isotherm: Isotherm<'a>,
    pub decay: &'a [f64],
    pub decay_sorbed: &'a [f64],
    pub cimold: &'a [f64],
    pub delt: f64,
}

/// The nine terms of the immobile domain balance and their sum f
/// (get_ddterm).
#[allow(clippy::too_many_arguments)]
fn get_ddterm(
    thetaim: f64,
    vcell: f64,
    delt: f64,
    swtpdt: f64,
    volfracim: f64,
    rhobim: f64,
    kdnew: f64,
    kdold: f64,
    lambda1im: f64,
    lambda2im: f64,
    gamma1im: f64,
    gamma2im: f64,
    zetaim: f64,
) -> ([f64; 9], f64) {
    let tled = DONE / delt;
    let d = [
        thetaim * vcell * tled,
        thetaim * vcell * tled,
        volfracim * rhobim * vcell * kdnew * tled,
        volfracim * rhobim * vcell * kdold * tled,
        thetaim * lambda1im * vcell,
        lambda2im * volfracim * rhobim * kdnew * vcell,
        thetaim * gamma1im * vcell,
        gamma2im * volfracim * rhobim * vcell,
        vcell * swtpdt * zetaim,
    ];
    let f = d[0] + d[2] + d[4] + d[5] + d[8];
    (d, f)
}

/// Diagonal and right-hand side for the mobile domain (get_hcofrhs).
fn get_hcofrhs(d: &[f64; 9], f: f64, cimold: f64) -> (f64, f64) {
    let hcof = d[8] * d[8] / f - d[8];
    let mut rhs = (d[1] + d[3]) * cimold - d[6] - d[7];
    rhs = rhs * d[8] / f;
    (hcof, -rhs)
}

/// Immobile domain concentration (get_ddconc).
fn get_ddconc(d: &[f64; 9], f: f64, cimold: f64, cnew: f64) -> f64 {
    let cimnew = (d[1] + d[3]) * cimold + d[8] * cnew - d[6] - d[7];
    cimnew / f
}

/// Add a rate to the inflow or outflow of budget item i.
fn add_budterm(budterm: &mut [[f64; 2]], i: usize, rate: f64) {
    if rate > DZERO {
        budterm[i][0] += rate;
    } else {
        budterm[i][1] -= rate;
    }
}

/// Add the immobile domain rates to the budget items
/// (accumulate_budterm).
fn accumulate_budterm(
    budterm: &mut [[f64; 2]],
    d: &[f64; 9],
    cimnew: f64,
    cimold: f64,
    cnew: f64,
    idcy: i32,
) {
    add_budterm(budterm, 0, -d[0] * cimnew + d[1] * cimold);
    add_budterm(budterm, 1, -d[2] * cimnew + d[3] * cimold);
    let rate = match idcy {
        1 => -d[4] * cimnew,
        2 => -d[6],
        _ => DZERO,
    };
    add_budterm(budterm, 2, rate);
    let rate = match idcy {
        1 => -d[5] * cimnew,
        2 => -d[7],
        _ => DZERO,
    };
    add_budterm(budterm, 3, rate);
    add_budterm(budterm, 4, d[8] * cnew - d[8] * cimnew);
}

impl Ist<'_> {
    /// Balance terms of cell n, updating the last zero-order decay rates
    /// when `kiter` is not zero.
    fn ddterm(
        &self,
        n: usize,
        cimnew: &[f64],
        kiter: i32,
        decaylast: &mut [f64],
        decayslast: &mut [f64],
    ) -> ([f64; 9], f64) {
        let vcell = self.area[n] * (self.top[n] - self.bot[n]);
        let swtpdt = self.gwfsat[n];
        let thetaim = self.volfrac[n] * self.porosity[n];
        let zetaim = self.zetaim[n];
        let mut kdnew = DZERO;
        let mut kdold = DZERO;
        let mut volfracim = DZERO;
        let mut rhobim = DZERO;
        let mut lambda1im = DZERO;
        let mut lambda2im = DZERO;
        let mut gamma1im = DZERO;
        let mut gamma2im = DZERO;
        if self.idcy == 1 {
            lambda1im = self.decay[n];
        }
        if self.idcy == 2 {
            gamma1im = get_zero_order_decay(
                self.decay[n],
                decaylast[n],
                kiter,
                self.cimold[n],
                cimnew[n],
                self.delt,
            );
            if kiter != 0 {
                decaylast[n] = gamma1im;
            }
        }
        if self.isotherm.isrb > 0 {
            volfracim = self.volfrac[n];
            rhobim = self.bulk_density[n];
            let cimsrbnew = self.isotherm.value(cimnew, n);
            let cimsrbold = self.isotherm.value(self.cimold, n);
            let distcoef = self.isotherm.distcoef[n];
            match self.isotherm.isrb {
                SORPTION_LINEAR => {
                    kdnew = distcoef;
                    kdold = distcoef;
                }
                SORPTION_FREUND => {
                    let sp2 = self.isotherm.sp2[n];
                    kdnew = freundlich_kd(cimnew[n], distcoef, sp2);
                    kdold = freundlich_kd(self.cimold[n], distcoef, sp2);
                }
                SORPTION_LANG => {
                    let sp2 = self.isotherm.sp2[n];
                    kdnew = langmuir_kd(cimnew[n], distcoef, sp2);
                    kdold = langmuir_kd(self.cimold[n], distcoef, sp2);
                }
                _ => {}
            }
            if self.idcy == 1 {
                lambda2im = self.decay_sorbed[n];
            } else if self.idcy == 2 {
                gamma2im = get_zero_order_decay(
                    self.decay_sorbed[n],
                    decayslast[n],
                    kiter,
                    cimsrbold,
                    cimsrbnew,
                    self.delt,
                );
                if kiter != 0 {
                    decayslast[n] = gamma2im;
                }
            }
        }
        get_ddterm(
            thetaim, vcell, self.delt, swtpdt, volfracim, rhobim, kdnew, kdold, lambda1im,
            lambda2im, gamma1im, gamma2im, zetaim,
        )
    }

    /// Immobile domain terms of the mobile domain cells (ist_fc); `kiter`
    /// is the iteration count of the time step, at least one.
    #[allow(clippy::too_many_arguments)]
    pub fn fc(
        &self,
        cimnew: &[f64],
        kiter: i32,
        decaylast: &mut [f64],
        decayslast: &mut [f64],
        rhs: &mut [f64],
        ipos: &mut [i32],
        value: &mut [f64],
    ) -> usize {
        let mut count = 0;
        for n in 0..self.nodes {
            if self.ibound[n] <= 0 {
                continue;
            }
            let (d, f) = self.ddterm(n, cimnew, kiter, decaylast, decayslast);
            let (hhcof, rrhs) = get_hcofrhs(&d, f, self.cimold[n]);
            ipos[count] = self.ia[n];
            value[count] = hhcof;
            count += 1;
            rhs[n] += rrhs;
        }
        count
    }

    /// Immobile domain rates added to the diagonal of `flowja`, the
    /// immobile concentrations, the budget items, and the sorbed
    /// concentration (ist_cq and ist_calc_csrb).
    #[allow(clippy::too_many_arguments)]
    pub fn cq(
        &self,
        x: &[f64],
        decaylast: &mut [f64],
        decayslast: &mut [f64],
        flowja: &mut [f64],
        strg: &mut [f64],
        cimnew: &mut [f64],
        budterm: &mut [[f64; 2]],
        cimsrb: &mut [f64],
    ) {
        for b in budterm.iter_mut() {
            *b = [DZERO, DZERO];
        }
        for n in 0..self.nodes {
            let mut rate = DZERO;
            let mut cnew_im = DZERO;
            if self.ibound[n] > 0 {
                let (d, f) = self.ddterm(n, cimnew, 0, decaylast, decayslast);
                let cimold = self.cimold[n];
                let (hhcof, rrhs) = get_hcofrhs(&d, f, cimold);
                rate = hhcof * x[n] - rrhs;
                cnew_im = get_ddconc(&d, f, cimold, x[n]);
                accumulate_budterm(budterm, &d, cnew_im, cimold, x[n], self.idcy);
            }
            strg[n] = rate;
            let idiag = self.ia[n] as usize - 1;
            flowja[idiag] += rate;
            cimnew[n] = cnew_im;
        }
        if self.isotherm.isrb != SORPTION_OFF {
            for n in 0..cimsrb.len() {
                let mut csrb = DZERO;
                if self.ibound[n] > 0 {
                    csrb = self.isotherm.value(cimnew, n);
                }
                cimsrb[n] = csrb;
            }
        }
    }
}
