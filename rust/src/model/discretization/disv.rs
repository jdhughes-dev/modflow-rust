//! Vertex grid (Disv.f90).

pub mod ffi;

use super::dis::Cells;
use crate::model::model_utilities::discretization_base::{Grid, GridFile, GridVar};
use crate::model::model_utilities::disv_geom::{Layout, line_unit_vector, signed_cell_area};
use crate::utilities::constants::DZERO;
use crate::utilities::fortran_format::pg_e;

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
    let (zn, zm) = if nozee {
        (DZERO, DZERO)
    } else {
        (g.center_z(n, satn), g.center_z(m, satm))
    };
    let [xn, yn] = g.cellxy[g.nodeuser(n) % g.ncpl];
    let [xm, ym] = g.cellxy[g.nodeuser(m) % g.ncpl];
    line_unit_vector([xn, yn, zn], [xm, ym, zm])
}

/// Top, bottom, and center of each cell (grid_finalize); `nodereduced` is
/// empty when the grid is not reduced. `top1d` holds a value for each
/// cell of a layer and `bot2d` for each cell.
pub fn finalize(
    nlay: usize,
    ncpl: usize,
    nodereduced: &[i32],
    top1d: &[f64],
    bot2d: &[f64],
    cellxy: &[[f64; 2]],
    c: Cells,
) {
    for k in 0..nlay {
        for j in 0..ncpl {
            let node = k * ncpl + j;
            let noder = if nodereduced.is_empty() {
                node as i32 + 1
            } else {
                nodereduced[node]
            };
            if noder <= 0 {
                continue;
            }
            let nr = noder as usize - 1;
            c.top[nr] = if k > 0 {
                bot2d[(k - 1) * ncpl + j]
            } else {
                top1d[j]
            };
            c.bot[nr] = bot2d[node];
            c.xc[nr] = cellxy[j][0];
            c.yc[nr] = cellxy[j][1];
        }
    }
}

/// Signed area of each cell of a layer, and the area of each cell (connect).
pub fn areas(nlay: usize, nodereduced: &[i32], g: &Layout, area2d: &mut [f64], area: &mut [f64]) {
    let ncpl = area2d.len();
    for (j, a2d) in area2d.iter_mut().enumerate() {
        let a = signed_cell_area(g.verts(j), g.vertices);
        *a2d = a;
        for k in 0..nlay {
            let node = k * ncpl + j;
            let noder = if nodereduced.is_empty() {
                node as i32 + 1
            } else {
                nodereduced[node]
            };
            if noder > 0 {
                area[noder as usize - 1] = a;
            }
        }
    }
}

/// The variables of a DISV binary grid file (write_grb).
pub fn grid_file_vars<'a>(g: &GridFile<'a>) -> Vec<GridVar<'a>> {
    let pg = |x| pg_e(25, 15, Some(3), x);
    let mut vars = vec![
        GridVar::int("NCELLS", g.nodesuser),
        GridVar::int("NLAY", g.nlay),
        GridVar::int("NCPL", g.ncpl),
        GridVar::int("NVERT", g.nvert),
        GridVar::int("NJAVERT", g.javert.len() as i32),
        GridVar::int("NJA", g.nja),
        GridVar::dbl("XORIGIN", pg(g.xorigin), g.xorigin),
        GridVar::dbl("YORIGIN", pg(g.yorigin), g.yorigin),
        GridVar::dbl("ANGROT", pg(g.angrot), g.angrot),
        GridVar::dbls("TOP", g.ncpl, g.top),
        GridVar::dbls("BOTM", g.nodesuser, g.bot),
    ];
    vars.extend(GridVar::vertex_vars(g, g.ncpl));
    vars.extend([
        GridVar::ints("IA", g.nodesuser + 1, g.iausr),
        GridVar::ints("JA", g.jausr.len() as i32, g.jausr),
        GridVar::ints("IDOMAIN", g.nodesuser, g.idomain),
        GridVar::ints("ICELLTYPE", g.nodesuser, g.icelltype),
    ]);
    vars
}
