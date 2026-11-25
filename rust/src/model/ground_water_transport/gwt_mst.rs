//! Mobile storage and transfer (gwt-mst.f90).

pub mod ffi;

use crate::model::transport_model::isotherm::{
    Isotherm, SORPTION_FREUND, SORPTION_LANG, SORPTION_LINEAR, SORPTION_OFF,
};
use crate::utilities::constants::{DNODATA, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;

pub const DECAY_OFF: i32 = 0;
pub const DECAY_FIRST_ORDER: i32 = 1;
pub const DECAY_ZERO_ORDER: i32 = 2;

/// Flow model values the package reads (from FMI); the storage arrays are
/// empty unless their flags are set.
pub struct Fmi<'a> {
    pub gwfsat: &'a [f64],
    pub satold: &'a [f64],
    pub igwfstrgss: i32,
    pub igwfstrgsy: i32,
    pub gwfstrgss: &'a [f64],
    pub gwfstrgsy: &'a [f64],
}

/// The package; the sorption arrays are empty unless sorption is active
/// and the decay arrays unless decay is.
pub struct Mst<'a> {
    pub nodes: usize,
    pub area: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub ia: &'a [i32],
    pub ibound: &'a [i32],
    pub fmi: Fmi<'a>,
    pub idcy: i32,
    pub thetam: &'a [f64],
    pub volfracim: &'a [f64],
    pub bulk_density: &'a [f64],
    pub isotherm: Isotherm<'a>,
    pub decay: &'a [f64],
    pub decay_sorbed: &'a [f64],
    pub delt: f64,
}

/// Diagonal additions in order, as connection positions (1-based) and
/// values.
pub struct MatrixAdds<'a> {
    pub ipos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub count: usize,
}

impl MatrixAdds<'_> {
    fn add(&mut self, pos: usize, v: f64) {
        self.ipos[self.count] = pos as i32 + 1;
        self.value[self.count] = v;
        self.count += 1;
    }
}

/// Rates of each cell (ratesto, ratedcy, ratesrb, ratedcys), empty when
/// their term is inactive.
pub struct Rates<'a> {
    pub sto: &'a mut [f64],
    pub dcy: &'a mut [f64],
    pub srb: &'a mut [f64],
    pub dcys: &'a mut [f64],
}

/// Zero-order decay rate, limited so the decay cannot make the
/// concentration negative (get_zero_order_decay).
pub fn get_zero_order_decay(
    decay_rate_usr: f64,
    decay_rate_last: f64,
    kiter: i32,
    cold: f64,
    cnew: f64,
    delt: f64,
) -> f64 {
    if decay_rate_usr < DZERO {
        return decay_rate_usr;
    }
    let mut decay_rate;
    if kiter == 1 {
        decay_rate = decay_rate_usr.min(cold / delt);
    } else {
        decay_rate = decay_rate_last;
        if cnew < DZERO || cnew > cold {
            decay_rate = decay_rate_last + cnew / delt;
        }
        decay_rate = decay_rate_usr.min(decay_rate);
    }
    decay_rate.max(DZERO)
}

impl Mst<'_> {
    fn vcell(&self, n: usize) -> f64 {
        self.area[n] * (self.top[n] - self.bot[n])
    }

    fn idiag(&self, n: usize) -> usize {
        self.ia[n] as usize - 1
    }

    fn volfracm(&self, n: usize) -> f64 {
        DONE - self.volfracim[n]
    }

    /// Saturation at the end of the last time step (gwfsatold).
    fn gwfsatold(&self, n: usize, thetam: f64) -> f64 {
        let f = &self.fmi;
        if f.satold[n] != DNODATA {
            return f.satold[n];
        }
        let mut satold = f.gwfsat[n];
        let ok = f.igwfstrgsy != 0 && thetam > DZERO;
        if ok {
            let vcell = self.vcell(n);
            satold += guarded_div(f.gwfstrgsy[n] * self.delt, vcell * thetam, ok);
            satold = satold.clamp(DZERO, DONE);
        }
        satold
    }

    /// Storage coefficient and right-hand side of cell n (mst_fc_sto).
    fn sto_terms(&self, n: usize, cold: f64) -> (f64, f64) {
        let tled = DONE / self.delt;
        let vnew = self.vcell(n) * self.fmi.gwfsat[n] * self.thetam[n];
        let mut vold = vnew;
        if self.fmi.igwfstrgss != 0 {
            vold += self.fmi.gwfstrgss[n] * self.delt;
        }
        if self.fmi.igwfstrgsy != 0 {
            vold += self.fmi.gwfstrgsy[n] * self.delt;
        }
        (-vnew * tled, -vold * tled * cold)
    }

    /// Decay coefficient and right-hand side of cell n (mst_fc_dcy).
    fn dcy_terms(&self, n: usize, cnew: f64, decay_rate: f64) -> (f64, f64) {
        let vcell = self.vcell(n);
        let swtpdt = self.fmi.gwfsat[n];
        let mut hhcof = DZERO;
        let mut rrhs = DZERO;
        if self.idcy == DECAY_FIRST_ORDER {
            if cnew > DZERO {
                hhcof = -self.decay[n] * vcell * swtpdt * self.thetam[n];
            }
        } else if self.idcy == DECAY_ZERO_ORDER {
            rrhs = decay_rate * vcell * swtpdt * self.thetam[n];
        }
        (hhcof, rrhs)
    }

    /// Sorbed-phase decay coefficient and right-hand side of cell n, with
    /// the zero-order decay rate if it is computed (mst_fc_dcy_srb).
    fn dcy_srb_terms(
        &self,
        n: usize,
        cold: &[f64],
        cnew: &[f64],
        decayslast: f64,
        kiter: i32,
    ) -> (f64, f64, Option<f64>) {
        let mut hhcof = DZERO;
        let mut rrhs = DZERO;
        let mut rate = None;
        let vcell = self.vcell(n);
        let swnew = self.fmi.gwfsat[n];
        let distcoef = self.isotherm.distcoef[n];
        let volfracm = self.volfracm(n);
        let rhobm = self.bulk_density[n];
        let term = self.decay_sorbed[n] * volfracm * rhobm * swnew * vcell;
        if self.idcy == DECAY_FIRST_ORDER {
            match self.isotherm.isrb {
                SORPTION_LINEAR => {
                    if cnew[n] > DZERO {
                        hhcof = -term * distcoef;
                    }
                }
                SORPTION_FREUND | SORPTION_LANG => {
                    let csrb = self.isotherm.value(cnew, n);
                    rrhs = term * csrb;
                }
                _ => {}
            }
        } else if self.idcy == DECAY_ZERO_ORDER && distcoef > DZERO {
            let csrbold = self.isotherm.value(cold, n);
            let csrbnew = self.isotherm.value(cnew, n);
            let decay_rate = get_zero_order_decay(
                self.decay_sorbed[n],
                decayslast,
                kiter,
                csrbold,
                csrbnew,
                self.delt,
            );
            rate = Some(decay_rate);
            rrhs = decay_rate * volfracm * rhobm * swnew * vcell;
        }
        (hhcof, rrhs, rate)
    }

    /// Storage, decay, and sorption terms (mst_fc).
    #[allow(clippy::too_many_arguments)]
    pub fn fc(
        &self,
        cold: &[f64],
        cnew: &[f64],
        kiter: i32,
        decaylast: &mut [f64],
        decayslast: &mut [f64],
        rhs: &mut [f64],
        adds: &mut MatrixAdds,
    ) {
        let isrb = self.isotherm.isrb;
        // storage
        for n in 0..self.nodes {
            if self.ibound[n] <= 0 {
                continue;
            }
            let (hhcof, rrhs) = self.sto_terms(n, cold[n]);
            adds.add(self.idiag(n), hhcof);
            rhs[n] += rrhs;
        }
        // decay
        if self.idcy != DECAY_OFF {
            for n in 0..self.nodes {
                if self.ibound[n] <= 0 {
                    continue;
                }
                if self.idcy == DECAY_FIRST_ORDER {
                    if cnew[n] > DZERO {
                        let (hhcof, _) = self.dcy_terms(n, cnew[n], DZERO);
                        adds.add(self.idiag(n), hhcof);
                    }
                } else if self.idcy == DECAY_ZERO_ORDER {
                    let decay_rate = get_zero_order_decay(
                        self.decay[n],
                        decaylast[n],
                        kiter,
                        cold[n],
                        cnew[n],
                        self.delt,
                    );
                    decaylast[n] = decay_rate;
                    let (_, rrhs) = self.dcy_terms(n, cnew[n], decay_rate);
                    rhs[n] += rrhs;
                }
            }
        }
        // sorption
        if isrb != SORPTION_OFF {
            let tled = DONE / self.delt;
            for n in 0..self.nodes {
                if self.ibound[n] <= 0 {
                    continue;
                }
                let vcell = self.vcell(n);
                let volfracm = self.volfracm(n);
                let rhobm = self.bulk_density[n];
                let sat_new = self.fmi.gwfsat[n];
                let sat_old = self.gwfsatold(n, self.thetam[n]);
                let derv = self.isotherm.derivative(cnew, n);
                let hhcof = -volfracm * rhobm * sat_new * derv * vcell * tled;
                adds.add(self.idiag(n), hhcof);
                let rrhs = -volfracm * rhobm * sat_new * derv * cnew[n] * vcell * tled;
                rhs[n] += rrhs;
                let rrhs = volfracm * rhobm * sat_new * self.isotherm.value(cnew, n) * vcell * tled;
                rhs[n] += rrhs;
                let rrhs =
                    -volfracm * rhobm * sat_old * self.isotherm.value(cold, n) * vcell * tled;
                rhs[n] += rrhs;
            }
        }
        // decay of the sorbed phase
        if isrb != SORPTION_OFF && self.idcy != DECAY_OFF {
            for n in 0..self.nodes {
                if self.ibound[n] <= 0 {
                    continue;
                }
                let (hhcof, rrhs, rate) = self.dcy_srb_terms(n, cold, cnew, decayslast[n], kiter);
                if let Some(rate) = rate {
                    decayslast[n] = rate;
                }
                adds.add(self.idiag(n), hhcof);
                rhs[n] += rrhs;
            }
        }
    }

    /// Storage, decay, and sorption rates of each cell, added to the
    /// diagonal of `flowja`, and the sorbed concentration (mst_cq and
    /// mst_calc_csrb).
    #[allow(clippy::too_many_arguments)]
    pub fn cq(
        &self,
        cnew: &[f64],
        cold: &[f64],
        decaylast: &[f64],
        decayslast: &[f64],
        flowja: &mut [f64],
        r: &mut Rates,
        csrb: &mut [f64],
    ) {
        let isrb = self.isotherm.isrb;
        // storage
        for n in 0..self.nodes {
            r.sto[n] = DZERO;
            if self.ibound[n] <= 0 {
                continue;
            }
            let (hhcof, rrhs) = self.sto_terms(n, cold[n]);
            let rate = hhcof * cnew[n] - rrhs;
            r.sto[n] = rate;
            let idiag = self.idiag(n);
            flowja[idiag] += rate;
        }
        // decay
        if self.idcy != DECAY_OFF {
            for n in 0..self.nodes {
                r.dcy[n] = DZERO;
                if self.ibound[n] <= 0 {
                    continue;
                }
                let decay_rate = if self.idcy == DECAY_ZERO_ORDER {
                    get_zero_order_decay(
                        self.decay[n],
                        decaylast[n],
                        0,
                        cold[n],
                        cnew[n],
                        self.delt,
                    )
                } else {
                    DZERO
                };
                let (hhcof, rrhs) = self.dcy_terms(n, cnew[n], decay_rate);
                let rate = hhcof * cnew[n] - rrhs;
                r.dcy[n] = rate;
                let idiag = self.idiag(n);
                flowja[idiag] += rate;
            }
        }
        // sorption
        if isrb != SORPTION_OFF {
            let tled = DONE / self.delt;
            for n in 0..self.nodes {
                r.srb[n] = DZERO;
                let mut rate = DZERO;
                if self.ibound[n] <= 0 {
                    continue;
                }
                let vcell = self.vcell(n);
                let rhobm = self.bulk_density[n];
                let volfracm = self.volfracm(n);
                let sat_new = self.fmi.gwfsat[n];
                let sat_old = self.gwfsatold(n, self.thetam[n]);
                let derv = self.isotherm.derivative(cnew, n);
                let contribution = -volfracm * rhobm * sat_new * derv * cnew[n] * vcell * tled;
                rate += contribution;
                let contribution = -volfracm * rhobm * sat_new * derv * cnew[n] * vcell * tled;
                rate -= contribution;
                let contribution =
                    volfracm * rhobm * sat_new * self.isotherm.value(cnew, n) * vcell * tled;
                rate -= contribution;
                let contribution =
                    -volfracm * rhobm * sat_old * self.isotherm.value(cold, n) * vcell * tled;
                rate -= contribution;
                r.srb[n] = rate;
                let idiag = self.idiag(n);
                flowja[idiag] += rate;
            }
        }
        // decay of the sorbed phase
        if isrb != SORPTION_OFF && self.idcy != DECAY_OFF {
            for n in 0..self.nodes {
                r.dcys[n] = DZERO;
                if self.ibound[n] <= 0 {
                    continue;
                }
                let (hhcof, rrhs, _) = self.dcy_srb_terms(n, cold, cnew, decayslast[n], 0);
                let rate = hhcof * cnew[n] - rrhs;
                r.dcys[n] = rate;
                let idiag = self.idiag(n);
                flowja[idiag] += rate;
            }
        }
        // sorbed concentration
        if isrb != SORPTION_OFF {
            for (n, c) in csrb.iter_mut().enumerate() {
                *c = DZERO;
                if self.ibound[n] > 0 {
                    *c = self.isotherm.value(cnew, n);
                }
            }
        }
    }
}
