//! Grid arrays and the operations every discretization shares
//! (DiscretizationBase.f90).

pub mod ffi;

use crate::utilities::constants::{DHALF, DONE, DZERO};
use crate::utilities::sin_cos::sin_cos;
use crate::utilities::smoothing_functions::s_quadratic_saturation;

/// The arrays of a grid. Cells are 0-based here; the connection arrays
/// hold 1-based values as in the Fortran.
pub struct Grid<'a> {
    pub nodes: usize,
    pub nlay: usize,
    pub nrow: usize,
    pub ncol: usize,
    pub ncpl: usize,
    /// user node of each cell (1-based); empty when the grid is not reduced
    pub nodeuser: &'a [i32],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub area: &'a [f64],
    pub xc: &'a [f64],
    pub yc: &'a [f64],
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub ihc: &'a [i32],
    pub cl1: &'a [f64],
    pub cl2: &'a [f64],
    pub hwva: &'a [f64],
    pub anglex: &'a [f64],
    /// center of each cell in a layer (DISV) or of each user cell (DISU)
    pub cellxy: &'a [[f64; 2]],
}

impl Grid<'_> {
    /// User node (0-based) of cell n.
    pub fn nodeuser(&self, n: usize) -> usize {
        if self.nodeuser.is_empty() {
            n
        } else {
            self.nodeuser[n] as usize - 1
        }
    }

    /// The cell below n (vertical connection to a higher cell number), if
    /// there is one.
    fn below(&self, n: usize) -> Option<usize> {
        (self.ia[n] as usize..self.ia[n + 1] as usize - 1).find_map(|ii| {
            let m = self.ja[ii] as usize - 1;
            let vertical = self.ihc[self.jas[ii] as usize - 1] == 0;
            (vertical && m > n).then_some(m)
        })
    }

    /// The first cell from n down that is active, or the bottom cell
    /// (highest_active).
    pub fn highest_active(&self, mut n: usize, ibound: &[i32]) -> usize {
        while let Some(m) = self.below(n) {
            n = m;
            if ibound[m] != 0 {
                break;
            }
        }
        n
    }

    /// The first cell below n that is saturated, or the bottom cell
    /// (highest_saturated).
    pub fn highest_saturated(&self, mut n: usize, sat: &[f64]) -> usize {
        while let Some(m) = self.below(n) {
            n = m;
            if sat[m] > DZERO {
                break;
            }
        }
        n
    }

    /// Volume of water in cell n at head x, or of the full cell without x
    /// (get_cell_volume).
    pub fn cell_volume(&self, n: usize, x: Option<f64>) -> f64 {
        let tp = self.top[n];
        let bt = self.bot[n];
        let thick = match x {
            Some(x) => {
                let sat = s_quadratic_saturation(tp, bt, x, None);
                (tp - bt) * sat
            }
            None => tp - bt,
        };
        self.area[n] * thick
    }

    /// Elevation of the middle of the saturated part of cell n.
    pub fn center_z(&self, n: usize, sat: f64) -> f64 {
        self.bot[n] + DHALF * sat * (self.top[n] - self.bot[n])
    }

    /// Unit normal of the vertical connection from n to m.
    pub fn vertical_normal(n: usize, m: usize) -> [f64; 3] {
        let z = if m < n { DONE } else { -DONE };
        [DZERO, DZERO, z]
    }

    /// Unit vector and length of the vertical connection from n to m,
    /// between the middles of the cells.
    pub fn vertical_vector(&self, n: usize, m: usize) -> ([f64; 3], f64) {
        let z1 = self.bot[n] + DHALF * (self.top[n] - self.bot[n]);
        let z2 = self.bot[m] + DHALF * (self.top[m] - self.bot[m]);
        (Self::vertical_normal(n, m), (z2 - z1).abs())
    }

    /// Unit normal of the connection from n to m at position ipos
    /// (0-based) from the angle of its face (DISV and DISU).
    pub fn anglex_normal(&self, n: usize, m: usize, ihc: i32, ipos: usize) -> [f64; 3] {
        if ihc == 0 {
            return Self::vertical_normal(n, m);
        }
        let angle = self.anglex[self.jas[ipos] as usize - 1];
        let dmult = if m < n { -DONE } else { DONE };
        let (s, c) = sin_cos(angle);
        [c * dmult, s * dmult, DZERO]
    }
}

/// Reduced node of each user node (zero when excluded, -1 when a cell
/// passes flow through) and user node of each reduced node, from IDOMAIN.
pub fn fill_node_maps(idomain: &[i32], nodereduced: &mut [i32], nodeuser: &mut [i32]) {
    let mut noder = 0;
    for (node, &id) in idomain.iter().enumerate() {
        if id > 0 {
            nodereduced[node] = noder as i32 + 1;
            nodeuser[noder] = node as i32 + 1;
            noder += 1;
        } else if id < 0 {
            nodereduced[node] = -1;
        } else {
            nodereduced[node] = 0;
        }
    }
}

/// Values of each user cell from the values of each cell: `dinact` for a
/// cell that is not in the grid (record_array).
pub fn to_user(nodereduced: &[i32], darray: &[f64], dinact: f64, dtemp: &mut [f64]) {
    for (t, &nr) in dtemp.iter_mut().zip(nodereduced) {
        *t = if nr <= 0 {
            dinact
        } else {
            darray[nr as usize - 1]
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn highest_active_skips_inactive_cells() {
        // one column of three cells
        let g = Grid {
            nodes: 3,
            nlay: 3,
            nrow: 1,
            ncol: 1,
            ncpl: 1,
            nodeuser: &[],
            top: &[3.0, 2.0, 1.0],
            bot: &[2.0, 1.0, 0.0],
            area: &[1.0; 3],
            xc: &[],
            yc: &[],
            ia: &[1, 3, 6, 8],
            ja: &[1, 2, 2, 1, 3, 3, 2],
            jas: &[0, 1, 0, 1, 2, 0, 2],
            ihc: &[0, 0],
            cl1: &[],
            cl2: &[],
            hwva: &[],
            anglex: &[],
            cellxy: &[],
        };
        assert_eq!(g.highest_active(0, &[0, 0, 1]), 2);
        assert_eq!(g.highest_active(0, &[0, 1, 1]), 1);
        assert_eq!(g.highest_active(0, &[0, 0, 0]), 2);
        assert_eq!(g.highest_saturated(0, &[1.0, 0.0, 0.0]), 2);
        assert_eq!(g.vertical_vector(0, 1), ([0.0, 0.0, -1.0], 1.0));
        let mut nodereduced = [0; 4];
        let mut nodeuser = [0; 2];
        fill_node_maps(&[1, -1, 0, 1], &mut nodereduced, &mut nodeuser);
        assert_eq!((nodereduced, nodeuser), ([1, -1, 0, 2], [1, 4]));
    }
}
