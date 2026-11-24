//! Viscosity (gwf-vsc.f90).
//!
//! The viscosity of each cell and boundary, the ratio of the reference
//! viscosity to it, and the conductivities NPF uses with those ratios.

pub mod ffi;

/// Viscosity relation of a species.
#[derive(Clone, Copy)]
pub struct Species {
    /// 1 linear, otherwise the nonlinear temperature relation
    pub ivisc: i32,
    pub dviscdc: f64,
    pub cviscref: f64,
}

/// Reference viscosity and the constants of the nonlinear relation.
#[derive(Clone, Copy)]
pub struct Relation {
    pub viscref: f64,
    pub a2: f64,
    pub a3: f64,
    pub a4: f64,
}

impl Relation {
    /// Viscosity after adding the effect of species `s` at concentration
    /// `c` to `visc` (one step of calc_visc).
    fn add(&self, visc: f64, s: &Species, c: f64) -> f64 {
        if s.ivisc == 1 {
            visc + s.dviscdc * (c - s.cviscref)
        } else {
            let expon = -(self.a3 * ((c - s.cviscref) / ((c + self.a4) * (s.cviscref + self.a4))));
            let mu_t = self.viscref * self.a2.powf(expon);
            (visc - self.viscref) + mu_t
        }
    }

    /// Viscosity at the concentrations of the species (calc_visc).
    pub fn viscosity(&self, species: &[Species], conc: &[f64]) -> f64 {
        let mut visc = self.viscref;
        for (s, &c) in species.iter().zip(conc) {
            visc = self.add(visc, s, c);
        }
        visc
    }

    /// Add the effect of one species to the viscosity of each cell, for a
    /// cell whose transport model is active (vsc_calcvisc, one species at a
    /// time).
    pub fn add_species(&self, s: &Species, conc: &[f64], icbund: &[i32], visc: &mut [f64]) {
        for n in 0..visc.len() {
            let c = if icbund[n] == 0 { 0.0 } else { conc[n] };
            visc[n] = self.add(visc[n], s, c);
        }
    }
}

/// Ratio of the reference viscosity to a viscosity (calc_vsc_ratio).
pub fn ratio(viscref: f64, visc: f64) -> f64 {
    viscref / visc
}

/// Viscosity ratio of the flow between n and m (0-based), from the cell
/// with the higher head (get_visc_ratio).
pub fn connection_ratio(viscref: f64, visc: &[f64], n: usize, m: usize, hn: f64, hm: f64) -> f64 {
    let cell = if hm > hn { m } else { n };
    ratio(viscref, visc[cell])
}

/// Conductivities of each cell scaled by its viscosity ratio
/// (update_k_with_vsc), with each cell flagged as changed.
pub struct Conductivities<'a> {
    pub k11input: &'a [f64],
    pub k22input: &'a [f64],
    pub k33input: &'a [f64],
    pub k11: &'a mut [f64],
    pub k22: &'a mut [f64],
    pub k33: &'a mut [f64],
    pub nodekchange: &'a mut [i32],
}

pub fn update_k(viscref: f64, visc: &[f64], k: Conductivities) {
    for n in 0..visc.len() {
        let r = ratio(viscref, visc[n]);
        k.k11[n] = k.k11input[n] * r;
        k.k22[n] = k.k22input[n] * r;
        k.k33[n] = k.k33input[n] * r;
        k.nodekchange[n] = 1;
    }
}

/// Boundaries of a package and their auxiliary variables.
pub struct Bounds<'a> {
    pub nodelist: &'a [i32],
    pub ibound: &'a [i32],
    /// `naux` values for each boundary
    pub auxvar: &'a [f64],
    pub naux: usize,
    /// auxiliary columns (1-based, 0 if absent) of the viscosity and of the
    /// concentration of each species (all 0 unless every species has one)
    pub locvisc: usize,
    pub locconc: &'a [i32],
}

impl Bounds<'_> {
    fn aux(&self, loc: usize, i: usize) -> f64 {
        self.auxvar[loc - 1 + self.naux * i]
    }

    /// Viscosity of boundary i (calc_bnd_viscosity).
    fn viscosity(&self, rel: &Relation, species: &[Species], i: usize) -> f64 {
        if self.locvisc > 0 {
            self.aux(self.locvisc, i)
        } else if self.locconc.first().is_some_and(|&l| l > 0) {
            let conc: Vec<f64> = self
                .locconc
                .iter()
                .map(|&l| if l > 0 { self.aux(l as usize, i) } else { 0.0 })
                .collect();
            rel.viscosity(species, &conc)
        } else {
            rel.viscref
        }
    }
}

/// Viscosity ratio of each GHB, DRN, or RIV boundary
/// (vsc_ad_standard_bnd).
pub fn ad_standard(rel: &Relation, species: &[Species], b: &Bounds, viscratio: &mut [f64]) {
    for (i, r) in viscratio.iter_mut().enumerate().take(b.nodelist.len()) {
        *r = ratio(rel.viscref, b.viscosity(rel, species, i));
    }
}

/// Viscosity ratios of each active LAK, SFR, or MAW boundary and of its
/// cell (vsc_ad_lak, vsc_ad_sfr, vsc_ad_maw).
pub fn ad_adv(
    rel: &Relation,
    species: &[Species],
    visc: &[f64],
    b: &Bounds,
    viscratios: &mut [[f64; 2]],
) {
    for (i, r) in viscratios.iter_mut().enumerate().take(b.nodelist.len()) {
        let node = b.nodelist[i] as usize - 1;
        if b.ibound[node] <= 0 {
            continue;
        }
        let v = b.viscosity(rel, species, i);
        *r = [ratio(rel.viscref, v), ratio(rel.viscref, visc[node])];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linear_and_temperature_relations() {
        let rel = Relation {
            viscref: 1.0e-3,
            a2: 10.0,
            a3: 248.37,
            a4: 133.15,
        };
        let lin = Species {
            ivisc: 1,
            dviscdc: 1.92e-6,
            cviscref: 0.0,
        };
        let temp = Species {
            ivisc: 2,
            dviscdc: 0.0,
            cviscref: 20.0,
        };
        assert_eq!(rel.viscosity(&[lin], &[10.0]), 1.0e-3 + 1.92e-6 * 10.0);
        // at the reference temperature the viscosity is the reference
        assert_eq!(rel.viscosity(&[temp], &[20.0]), 1.0e-3);
        let mut visc = [rel.viscref; 2];
        rel.add_species(&lin, &[10.0, 10.0], &[1, 0], &mut visc);
        assert_eq!(visc, [rel.viscosity(&[lin], &[10.0]), 1.0e-3]);
        assert_eq!(connection_ratio(1.0, &[2.0, 4.0], 0, 1, 1.0, 2.0), 0.25);
    }
}
