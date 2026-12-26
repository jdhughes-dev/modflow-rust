//! Structured grid (Dis.f90).

pub mod ffi;

use crate::model::model_utilities::connections::getjaindex;
use crate::model::model_utilities::discretization_base::{Grid, GridFile, GridVar};
use crate::model::model_utilities::disv_geom::line_unit_vector;
use crate::utilities::constants::{DHALF, DONE, DZERO};
use crate::utilities::fortran_format::pg;

/// Row and column (0-based) of cell n.
fn row_col(g: &Grid, n: usize) -> (usize, usize) {
    let ij = g.nodeuser(n) % (g.nrow * g.ncol);
    (ij / g.ncol, ij % g.ncol)
}

/// Direction from cell n to its horizontal neighbor m: the unit x and y.
fn direction(g: &Grid, n: usize, m: usize) -> (f64, f64) {
    let (i1, j1) = row_col(g, n);
    let (i2, j2) = row_col(g, m);
    if i2 < i1 {
        (DZERO, DONE)
    } else if j2 < j1 {
        (-DONE, DZERO)
    } else if j2 > j1 {
        (DONE, DZERO)
    } else {
        (DZERO, -DONE)
    }
}

/// Unit normal of the face between cell n and its neighbor m, outward
/// from n (connection_normal).
pub fn connection_normal(g: &Grid, n: usize, m: usize, ihc: i32) -> [f64; 3] {
    if ihc == 0 {
        return Grid::vertical_normal(n, m);
    }
    let (x, y) = direction(g, n, m);
    [x, y, DZERO]
}

/// Unit vector from the center of cell n to the center of its neighbor m,
/// and the distance between them (connection_vector). Horizontally the
/// centers are at the middle of the saturated thickness unless `nozee`.
pub fn connection_vector(
    g: &Grid,
    n: usize,
    m: usize,
    nozee: bool,
    satn: f64,
    satm: f64,
    ihc: i32,
) -> ([f64; 3], f64) {
    if ihc == 0 {
        return g.vertical_vector(n, m);
    }
    let (z1, z2) = if nozee {
        (DZERO, DZERO)
    } else {
        (g.center_z(n, satn), g.center_z(m, satm))
    };
    let ipos = getjaindex(g.ia, g.ja, n as i32 + 1, m as i32 + 1) as usize - 1;
    let isym = g.jas[ipos] as usize - 1;
    let ds = g.cl1[isym] + g.cl2[isym];
    let (x, y) = direction(g, n, m);
    let x2 = if x == DZERO { DZERO } else { x * ds };
    let y2 = if y == DZERO { DZERO } else { y * ds };
    line_unit_vector([DZERO, DZERO, z1], [x2, y2, z2])
}

/// Arrays of a structured grid read from input.
pub struct Input<'a> {
    pub nlay: usize,
    pub nrow: usize,
    pub ncol: usize,
    pub delr: &'a [f64],
    pub delc: &'a [f64],
    /// (ncol, nrow)
    pub top2d: &'a [f64],
    /// (ncol, nrow, nlay)
    pub bot3d: &'a [f64],
}

/// Cell arrays of a grid.
pub struct Cells<'a> {
    pub top: &'a mut [f64],
    pub bot: &'a mut [f64],
    pub area: &'a mut [f64],
    pub xc: &'a mut [f64],
    pub yc: &'a mut [f64],
}

/// Column and row centers, and the top, bottom, area, and center of each
/// cell (grid_finalize); `nodereduced` is empty when the grid is not
/// reduced.
pub fn finalize(inp: &Input, nodereduced: &[i32], cellx: &mut [f64], celly: &mut [f64], c: Cells) {
    let (nlay, nrow, ncol) = (inp.nlay, inp.nrow, inp.ncol);
    let delr = inp.delr;
    let delc = inp.delc;
    cellx[0] = DHALF * delr[0];
    celly[nrow - 1] = DHALF * delc[nrow - 1];
    for j in 1..ncol {
        cellx[j] = cellx[j - 1] + DHALF * delr[j - 1] + DHALF * delr[j];
    }
    // rows run in the negative y direction
    for i in (0..nrow - 1).rev() {
        celly[i] = celly[i + 1] + DHALF * delc[i + 1] + DHALF * delc[i];
    }
    let mut node = 0;
    for k in 0..nlay {
        for i in 0..nrow {
            for j in 0..ncol {
                node += 1;
                let noder = if nodereduced.is_empty() {
                    node as i32
                } else {
                    nodereduced[node - 1]
                };
                if noder <= 0 {
                    continue;
                }
                let nr = noder as usize - 1;
                let top = if k > 0 {
                    inp.bot3d[(k - 1) * nrow * ncol + i * ncol + j]
                } else {
                    inp.top2d[i * ncol + j]
                };
                c.top[nr] = top;
                c.bot[nr] = inp.bot3d[k * nrow * ncol + i * ncol + j];
                c.area[nr] = delr[j] * delc[i];
                c.xc[nr] = cellx[j];
                c.yc[nr] = celly[i];
            }
        }
    }
}

/// The variables of a DIS binary grid file (write_grb).
pub fn grid_file_vars<'a>(g: &GridFile<'a>) -> Vec<GridVar<'a>> {
    let pg = |x| pg(24, 15, x);
    vec![
        GridVar::int("NCELLS", g.nodesuser),
        GridVar::int("NLAY", g.nlay),
        GridVar::int("NROW", g.nrow),
        GridVar::int("NCOL", g.ncol),
        GridVar::int("NJA", g.nja),
        GridVar::dbl("XORIGIN", pg(g.xorigin), g.xorigin),
        GridVar::dbl("YORIGIN", pg(g.yorigin), g.yorigin),
        GridVar::dbl("ANGROT", pg(g.angrot), g.angrot),
        GridVar::dbls("DELR", g.ncol, g.delr),
        GridVar::dbls("DELC", g.nrow, g.delc),
        GridVar::dbls("TOP", g.ncpl, g.top),
        GridVar::dbls("BOTM", g.nodesuser, g.bot),
        GridVar::ints("IA", g.nodesuser + 1, g.iausr),
        GridVar::ints("JA", g.jausr.len() as i32, g.jausr),
        GridVar::ints("IDOMAIN", g.nodesuser, g.idomain),
        GridVar::ints("ICELLTYPE", g.nodesuser, g.icelltype),
    ]
}
