//! Particle mass budget of the PRT model (prt_cq and prt_cq_budterms of
//! prt.f90). Each particle has unit mass.

pub mod ffi;

use crate::utilities::constants::{DONE, DZERO};

/// Particle mass in each cell and the storage and termination rates.
pub struct CellMass<'a> {
    /// mass of active particles, now and at the end of the last step
    pub masssto: &'a mut [f64],
    pub massstoold: &'a [f64],
    /// mass of particles terminated this step
    pub masstrm: &'a mut [f64],
    pub ratesto: &'a mut [f64],
    pub ratetrm: &'a mut [f64],
}

/// Turn the particle mass moved between cells over the step into rates,
/// count the active particles in `isto` and the newly terminated in
/// `itrm` (0-based cells, one entry per particle), and add each cell's
/// storage rate to its diagonal in `flowja`.
pub fn mass_budget(
    delt: f64,
    ia: &[i32],
    isto: &[usize],
    itrm: &[usize],
    flowja: &mut [f64],
    m: &mut CellMass,
) {
    // net mass moved over the step to a rate
    let tled = DONE / delt;
    for q in flowja.iter_mut() {
        *q *= tled;
    }

    // budget terms (prt_cq_budterms)
    let nodes = m.masssto.len();
    for n in 0..nodes {
        m.masssto[n] = DZERO;
        m.masstrm[n] = DZERO;
        m.ratesto[n] = DZERO;
        m.ratetrm[n] = DZERO;
    }
    for &n in isto {
        m.masssto[n] += DONE;
    }
    for &n in itrm {
        m.masstrm[n] += DONE;
    }
    for n in 0..nodes {
        let ratesto = -(m.masssto[n] - m.massstoold[n]) * tled;
        let ratetrm = -m.masstrm[n] * tled;
        m.ratesto[n] = ratesto;
        m.ratetrm[n] = ratetrm;
        let idiag = (ia[n] - 1) as usize;
        flowja[idiag] += ratesto;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // two cells: one particle moved from cell 1 to cell 2 over a step of
    // 2, where another terminated; cell 1 held one particle before
    #[test]
    fn two_cells() {
        let ia = [1, 3, 5];
        let mut flowja = [0.0, -1.0, 0.0, 1.0];
        let (mut sto, old, mut trm, mut rsto, mut rtrm) =
            ([9.0; 2], [1.0, 0.0], [9.0; 2], [9.0; 2], [9.0; 2]);
        mass_budget(
            2.0,
            &ia,
            &[1],
            &[1],
            &mut flowja,
            &mut CellMass {
                masssto: &mut sto,
                massstoold: &old,
                masstrm: &mut trm,
                ratesto: &mut rsto,
                ratetrm: &mut rtrm,
            },
        );
        assert_eq!(sto, [0.0, 1.0]);
        assert_eq!(trm, [0.0, 1.0]);
        assert_eq!(rsto, [0.5, -0.5]);
        assert_eq!(rtrm, [0.0, -0.5]);
        assert_eq!(flowja, [0.5, -0.5, -0.5, 0.5]);
    }
}
