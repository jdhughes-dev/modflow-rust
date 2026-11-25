//! Advection (tsp-adv.f90).

pub mod ffi;

use super::gradient::least_squares_gradient::cell_gradients;
use super::interpolation_scheme::utvd_scheme::Utvd;
use super::interpolation_scheme::{
    ADV_SCHEME_CENTRAL, ADV_SCHEME_TVD, ADV_SCHEME_UPSTREAM, Coefficients,
    central_difference_scheme, tvd_scheme, upstream_scheme,
};
use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::constants::{DNODATA, DPREC, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// The advection package of a transport model.
pub struct Adv<'a> {
    pub grid: Grid<'a>,
    /// advection scheme (ADV_SCHEME_*)
    pub iadvwt: i32,
    /// governing equation scale factor
    pub eqnsclfac: f64,
    /// connections that are not masked (nonzero)
    pub mask: &'a [i32],
    pub ibound: &'a [i32],
    /// flow of each connection from the flow model
    pub flowja: &'a [f64],
    /// UTVD gradient reconstruction matrix, three values for each
    /// connection position
    pub rgrad: &'a [[f64; 3]],
    /// UTVD vector between the cells of each symmetric connection
    pub dnm: &'a [[f64; 3]],
}

/// Face interpolation for the current field.
enum Face {
    Upstream,
    Central,
    Tvd,
    Utvd(Utvd),
}

/// Matrix additions in order, as connection positions (1-based) and values.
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

impl Adv<'_> {
    /// The scheme with the values it needs from the field (set_field).
    fn face(&self, phi: &[f64]) -> Face {
        match self.iadvwt {
            ADV_SCHEME_UPSTREAM => Face::Upstream,
            ADV_SCHEME_CENTRAL => Face::Central,
            ADV_SCHEME_TVD => Face::Tvd,
            _ => {
                let grad = cell_gradients(&self.grid, self.rgrad, phi);
                Face::Utvd(Utvd::new(&self.grid, grad, phi))
            }
        }
    }

    /// Face coefficients of the connection at ipos (compute).
    fn compute(&self, face: &Face, phi: &[f64], n: usize, m: usize, ipos: usize) -> Coefficients {
        match face {
            Face::Upstream => upstream_scheme::compute(self.flowja, ipos),
            Face::Central => central_difference_scheme::compute(&self.grid, n, m, ipos),
            Face::Tvd => tvd_scheme::compute(&self.grid, self.ibound, self.flowja, phi, n, m, ipos),
            Face::Utvd(u) => u.compute(&self.grid, self.dnm, self.flowja, phi, n, m, ipos),
        }
    }

    /// Advection terms (adv_fc).
    pub fn fc(&self, cnew: &[f64], rhs: &mut [f64], adds: &mut MatrixAdds) {
        let g = &self.grid;
        let face = self.face(cnew);
        for n in 0..g.nodes {
            if self.ibound[n] == 0 {
                continue;
            }
            let idiag = g.ia[n] as usize - 1;
            let ia0 = g.ia[n] as usize;
            let ia1 = g.ia[n + 1] as usize - 1;
            for ipos in ia0..ia1 {
                let m = g.ja[ipos] as usize - 1;
                if self.ibound[m] == 0 {
                    continue;
                }
                if self.mask[ipos] == 0 {
                    continue;
                }
                let qnm = self.flowja[ipos] * self.eqnsclfac;
                let c = self.compute(&face, cnew, n, m, ipos);
                adds.add(idiag, qnm * c.c_n);
                adds.add(ipos, qnm * c.c_m);
                rhs[n] += qnm * c.rhs;
            }
        }
    }

    /// Advective flow of each connection (adv_cq).
    pub fn cq(&self, cnew: &[f64], flowja: &mut [f64]) {
        let g = &self.grid;
        let face = self.face(cnew);
        for n in 0..g.nodes {
            if self.ibound[n] == 0 {
                continue;
            }
            let ia0 = g.ia[n] as usize;
            let ia1 = g.ia[n + 1] as usize - 1;
            for ipos in ia0..ia1 {
                let m = g.ja[ipos] as usize - 1;
                if self.ibound[m] == 0 {
                    continue;
                }
                let qnm = self.flowja[ipos] * self.eqnsclfac;
                let c = self.compute(&face, cnew, n, m, ipos);
                flowja[ipos] =
                    flowja[ipos] + qnm * c.c_n * cnew[n] + qnm * c.c_m * cnew[m] - qnm * c.rhs;
            }
        }
    }

    /// Largest time step for which advection moves a particle no more than
    /// `ats_percel` of a cell, and the cell (0-based) that sets it
    /// (adv_dt).
    pub fn dt(&self, ats_percel: f64, gwfsat: &[f64], thetam: &[f64]) -> (f64, Option<usize>) {
        let g = &self.grid;
        let mut dtmax = DNODATA;
        let mut nrmax = None;
        if ats_percel == DNODATA {
            return (dtmax, nrmax);
        }
        for n in 0..g.nodes {
            if self.ibound[n] == 0 {
                continue;
            }
            let mut flowsumneg = DZERO;
            let mut flowsumpos = DZERO;
            let ia0 = g.ia[n] as usize;
            let ia1 = g.ia[n + 1] as usize - 1;
            for ipos in ia0..ia1 {
                if self.mask[ipos] == 0 {
                    continue;
                }
                let m = g.ja[ipos] as usize - 1;
                if self.ibound[m] == 0 {
                    continue;
                }
                let flownm = self.flowja[ipos];
                if flownm < DZERO {
                    flowsumneg -= flownm;
                } else {
                    flowsumpos += flownm;
                }
            }
            let flowmax = flowsumneg.max(flowsumpos);
            if flowmax < DPREC {
                continue;
            }
            // the division follows the test
            let cell_volume = g.cell_volume(n, g.top[n]);
            let mut dt = guarded_div(cell_volume * gwfsat[n] * thetam[n], flowmax, true);
            dt *= ats_percel;
            if dt < dtmax {
                dtmax = dt;
                nrmax = Some(n);
            }
        }
        (dtmax, nrmax)
    }
}
