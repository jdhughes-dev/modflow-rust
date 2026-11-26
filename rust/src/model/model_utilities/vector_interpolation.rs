//! Cell-center vectors from values normal to the cell faces
//! (VectorInterpolation.f90).
//!
//! Each face value is weighted by the distance from the cell center to the
//! face and by its normal, as in XT3D, to give the x and y components at
//! the cell center. GWF specific discharge and SWF velocity and stage
//! gradient use the same weights.

use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::constants::{DEM10, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Value, distance from the cell center, and unit normal (into the cell)
/// of the faces of one cell, with the weights computed from them.
#[derive(Default)]
pub struct Faces {
    vi: Vec<f64>,
    di: Vec<f64>,
    nix: Vec<f64>,
    niy: Vec<f64>,
    wix: Vec<f64>,
    wiy: Vec<f64>,
    bix: Vec<f64>,
    biy: Vec<f64>,
}

impl Faces {
    pub fn clear(&mut self) {
        for v in [
            &mut self.vi,
            &mut self.di,
            &mut self.nix,
            &mut self.niy,
            &mut self.wix,
            &mut self.wiy,
            &mut self.bix,
            &mut self.biy,
        ] {
            v.clear();
        }
    }

    pub fn push(&mut self, v: f64, d: f64, nx: f64, ny: f64) {
        self.vi.push(v);
        self.di.push(d);
        self.nix.push(nx);
        self.niy.push(ny);
    }

    /// x and y components at the cell center.
    pub fn vector(&mut self) -> (f64, f64) {
        let nc = self.vi.len();
        // distance-based weights
        let mut dsumx = DZERO;
        let mut dsumy = DZERO;
        for ic in 0..nc {
            self.wix.push(self.di[ic] * self.nix[ic].abs());
            self.wiy.push(self.di[ic] * self.niy[ic].abs());
            dsumx += self.wix[ic];
            dsumy += self.wiy[ic];
        }
        // a little more than the sum, so one face weighs (nearly) one
        dsumx += DEM10 * dsumx;
        dsumy += DEM10 * dsumy;
        for ic in 0..nc {
            self.wix[ic] = (dsumx - self.wix[ic]) * self.nix[ic].abs();
            self.wiy[ic] = (dsumy - self.wiy[ic]) * self.niy[ic].abs();
        }
        // B weights
        dsumx = DZERO;
        dsumy = DZERO;
        for ic in 0..nc {
            self.bix.push(self.wix[ic] * DONE.copysign(self.nix[ic]));
            self.biy.push(self.wiy[ic] * DONE.copysign(self.niy[ic]));
            dsumx += self.wix[ic] * self.nix[ic].abs();
            dsumy += self.wiy[ic] * self.niy[ic].abs();
        }
        if dsumx > DZERO {
            dsumx = guarded_div(DONE, dsumx, dsumx > DZERO);
        }
        if dsumy > DZERO {
            dsumy = guarded_div(DONE, dsumy, dsumy > DZERO);
        }
        let mut axy = DZERO;
        let mut ayx = DZERO;
        for ic in 0..nc {
            self.bix[ic] *= dsumx;
            self.biy[ic] *= dsumy;
            axy += self.bix[ic] * self.niy[ic];
            ayx += self.biy[ic] * self.nix[ic];
        }
        // a cell with one face, such as a corner triangle, gets zero
        let mut vx = DZERO;
        let mut vy = DZERO;
        for ic in 0..nc {
            vx += (self.bix[ic] - axy * self.biy[ic]) * self.vi[ic];
            vy += (self.biy[ic] - ayx * self.bix[ic]) * self.vi[ic];
        }
        let denom = DONE - axy * ayx;
        if denom != DZERO {
            vx = guarded_div(vx, denom, denom != DZERO);
            vy = guarded_div(vy, denom, denom != DZERO);
        }
        (vx, vy)
    }
}

/// Length and unit normal (x and y, from the cell to its neighbor) of the
/// connection at each position; they depend on the grid type, so the
/// Fortran computes them.
pub struct Normals<'a> {
    pub conlen: &'a [f64],
    pub xnormal: &'a [f64],
    pub ynormal: &'a [f64],
}

/// Distance from the center of cell n to the face of connection `ipos`
/// (0-based), whose cell-to-cell distance is `conlen`.
pub fn face_distance(grid: &Grid, n: usize, ipos: usize, conlen: f64) -> f64 {
    let m = grid.ja[ipos] as usize - 1;
    let isym = grid.jas[ipos] as usize - 1;
    let (cl1, cl2) = if m < n {
        (grid.cl2[isym], grid.cl1[isym])
    } else {
        (grid.cl1[isym], grid.cl2[isym])
    };
    let ooclsum = DONE / (cl1 + cl2);
    conlen * cl1 * ooclsum
}

/// Magnitude at each cell center of a vector given by its component
/// normal to each face (`value`, one per symmetric connection, positive
/// from the lower to the higher numbered cell) (vector_interpolation_2d).
pub fn vector_interpolation_2d(grid: &Grid, normals: &Normals, value: &[f64], vmag: &mut [f64]) {
    let mut faces = Faces::default();
    for n in 0..grid.nodes {
        faces.clear();
        for ipos in grid.ia[n] as usize..grid.ia[n + 1] as usize - 1 {
            let m = grid.ja[ipos] as usize - 1;
            let q = value[grid.jas[ipos] as usize - 1];
            let v = if n < m { q } else { -q };
            let d = face_distance(grid, n, ipos, normals.conlen[ipos]);
            faces.push(v, d, -normals.xnormal[ipos], -normals.ynormal[ipos]);
        }
        let (vx, vy) = faces.vector();
        let vz = DZERO;
        vmag[n] = (vx * vx + vy * vy + vz * vz).sqrt();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn opposite_faces_weigh_equally() {
        // faces half a cell away on either side, values signed by normal
        let mut f = Faces::default();
        f.push(2.0, 0.5, -1.0, 0.0);
        f.push(4.0, 0.5, 1.0, 0.0);
        let (vx, vy) = f.vector();
        assert!((vx - 1.0).abs() < 1e-12);
        assert_eq!(vy, 0.0);
    }
}
