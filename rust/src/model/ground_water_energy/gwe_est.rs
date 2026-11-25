//! Energy storage and transfer (gwe-est.f90).

pub mod ffi;

use crate::utilities::constants::{DONE, DZERO};

pub const DECAY_ZERO_ORDER: i32 = 2;
pub const DECAY_WATER: i32 = 1;
pub const DECAY_SOLID: i32 = 2;
pub const DECAY_BOTH: i32 = 3;

/// The package; the decay arrays are empty unless decay is active and the
/// storage change arrays unless their flags are set.
pub struct Est<'a> {
    pub nodes: usize,
    pub area: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub ia: &'a [i32],
    pub ibound: &'a [i32],
    pub gwfsat: &'a [f64],
    pub igwfstrgss: i32,
    pub igwfstrgsy: i32,
    pub gwfstrgss: &'a [f64],
    pub gwfstrgsy: &'a [f64],
    pub porosity: &'a [f64],
    pub cps: &'a [f64],
    pub rhos: &'a [f64],
    pub idcy: i32,
    pub idcysrc: i32,
    pub decay_water: &'a [f64],
    pub decay_solid: &'a [f64],
    pub eqnsclfac: f64,
    pub delt: f64,
}

impl Est<'_> {
    fn vcell(&self, n: usize) -> f64 {
        self.area[n] * (self.top[n] - self.bot[n])
    }

    fn decay_water_on(&self) -> bool {
        self.idcy == DECAY_ZERO_ORDER && (self.idcysrc == DECAY_WATER || self.idcysrc == DECAY_BOTH)
    }

    fn decay_solid_on(&self) -> bool {
        self.idcy == DECAY_ZERO_ORDER && (self.idcysrc == DECAY_SOLID || self.idcysrc == DECAY_BOTH)
    }

    /// Storage diagonal and right-hand side of cell n (est_fc_sto).
    fn sto(&self, n: usize, cold: f64) -> (f64, f64) {
        let tled = DONE / self.delt;
        let vcell = self.vcell(n);
        let vnew = vcell * self.gwfsat[n] * self.porosity[n];
        let mut vold = vnew;
        if self.igwfstrgss != 0 {
            vold += self.gwfstrgss[n] * self.delt;
        }
        if self.igwfstrgsy != 0 {
            vold += self.gwfstrgsy[n] * self.delt;
        }
        let vsolid = vcell * (DONE - self.porosity[n]);
        let term = (self.rhos[n] * self.cps[n]) * vsolid;
        let hhcof = -(self.eqnsclfac * vnew + term) * tled;
        let rrhs = -(self.eqnsclfac * vold + term) * tled * cold;
        (hhcof, rrhs)
    }

    /// Zero-order decay in water of cell n.
    fn dcy_water(&self, n: usize) -> f64 {
        self.decay_water[n] * self.vcell(n) * self.gwfsat[n] * self.porosity[n]
    }

    /// Zero-order decay in solids of cell n.
    fn dcy_solid(&self, n: usize) -> f64 {
        self.decay_solid[n] * self.vcell(n) * (DONE - self.porosity[n]) * self.rhos[n]
    }

    /// Storage and decay terms (est_fc); returns the number of diagonal
    /// additions.
    pub fn fc(
        &self,
        cold: &[f64],
        decaylastw: &mut [f64],
        decaylasts: &mut [f64],
        rhs: &mut [f64],
        ipos: &mut [i32],
        value: &mut [f64],
    ) -> usize {
        let mut count = 0;
        for n in 0..self.nodes {
            if self.ibound[n] <= 0 {
                continue;
            }
            let (hhcof, rrhs) = self.sto(n, cold[n]);
            ipos[count] = self.ia[n];
            value[count] = hhcof;
            count += 1;
            rhs[n] += rrhs;
        }
        if self.idcy == DECAY_ZERO_ORDER {
            if self.decay_water_on() {
                for n in 0..self.nodes {
                    if self.ibound[n] <= 0 {
                        continue;
                    }
                    decaylastw[n] = self.decay_water[n];
                    rhs[n] += self.dcy_water(n);
                }
            }
            if self.decay_solid_on() {
                for n in 0..self.nodes {
                    if self.ibound[n] <= 0 {
                        continue;
                    }
                    decaylasts[n] = self.decay_solid[n];
                    rhs[n] += self.dcy_solid(n);
                }
            }
        }
        count
    }

    /// Storage and decay rates, added to the diagonal of `flowja` (est_cq).
    pub fn cq(
        &self,
        cnew: &[f64],
        cold: &[f64],
        ratesto: &mut [f64],
        ratedcyw: &mut [f64],
        ratedcys: &mut [f64],
        flowja: &mut [f64],
    ) {
        for n in 0..self.nodes {
            ratesto[n] = DZERO;
            if self.ibound[n] <= 0 {
                continue;
            }
            let (hhcof, rrhs) = self.sto(n, cold[n]);
            let rate = hhcof * cnew[n] - rrhs;
            ratesto[n] = rate;
            flowja[self.ia[n] as usize - 1] += rate;
        }
        if self.idcy == DECAY_ZERO_ORDER {
            if self.decay_water_on() {
                for n in 0..self.nodes {
                    ratedcyw[n] = DZERO;
                    if self.ibound[n] <= 0 {
                        continue;
                    }
                    let rate = DZERO * cnew[n] - self.dcy_water(n);
                    ratedcyw[n] = rate;
                    flowja[self.ia[n] as usize - 1] += rate;
                }
            }
            if self.decay_solid_on() {
                for n in 0..self.nodes {
                    ratedcys[n] = DZERO;
                    if self.ibound[n] <= 0 {
                        continue;
                    }
                    let rate = DZERO * cnew[n] - self.dcy_solid(n);
                    ratedcys[n] = rate;
                    flowja[self.ia[n] as usize - 1] += rate;
                }
            }
        }
    }
}
