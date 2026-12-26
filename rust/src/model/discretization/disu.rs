//! Unstructured grid (Disu.f90).

pub mod ffi;

use super::dis::Cells;
use crate::model::model_utilities::discretization_base::{Grid, GridFile, GridVar};
use crate::model::model_utilities::disv_geom::line_unit_vector;
use crate::utilities::constants::DZERO;
use crate::utilities::fortran_format::pg;

/// Unit vector from the center of cell n to the center of its neighbor m,
/// and the distance between them (connection_vector). Horizontally the
/// centers are at the middle of the saturated thickness unless `nozee`;
/// vertically they are at the middle of the cells.
pub fn connection_vector(
    g: &Grid,
    n: usize,
    m: usize,
    nozee: bool,
    satn: f64,
    satm: f64,
    ihc: i32,
) -> ([f64; 3], f64) {
    let (zn, zm) = if ihc == 0 {
        (g.center_z(n, 1.0), g.center_z(m, 1.0))
    } else if nozee {
        (DZERO, DZERO)
    } else {
        (g.center_z(n, satn), g.center_z(m, satm))
    };
    line_unit_vector([g.xc[n], g.yc[n], zn], [g.xc[m], g.yc[m], zm])
}

/// Top, bottom, area, and center of each cell (grid_finalize);
/// `nodereduced` is empty when the grid is not reduced and `cellxy` when
/// there are no vertices.
pub fn finalize(
    nodereduced: &[i32],
    top1d: &[f64],
    bot1d: &[f64],
    area1d: &[f64],
    cellxy: &[[f64; 2]],
    c: Cells,
) {
    for node in 0..top1d.len() {
        let noder = if nodereduced.is_empty() {
            node as i32 + 1
        } else {
            nodereduced[node]
        };
        if noder <= 0 {
            continue;
        }
        let nr = noder as usize - 1;
        c.top[nr] = top1d[node];
        c.bot[nr] = bot1d[node];
        c.area[nr] = area1d[node];
        if !cellxy.is_empty() {
            c.xc[nr] = cellxy[node][0];
            c.yc[nr] = cellxy[node][1];
        }
    }
}

/// The variables of a DISU binary grid file (write_grb); the vertex
/// variables only when the grid has vertices.
pub fn grid_file_vars<'a>(g: &GridFile<'a>) -> Vec<GridVar<'a>> {
    let pg = |x| pg(24, 15, x);
    let mut vars = vec![
        GridVar::int("NODES", g.nodesuser),
        GridVar::int("NJA", g.nja),
        GridVar::dbl("XORIGIN", pg(g.xorigin), g.xorigin),
        GridVar::dbl("YORIGIN", pg(g.yorigin), g.yorigin),
        GridVar::dbl("ANGROT", pg(g.angrot), g.angrot),
        GridVar::dbls("TOP", g.nodesuser, g.top),
        GridVar::dbls("BOT", g.nodesuser, g.bot),
        GridVar::ints("IA", g.nodesuser + 1, g.iausr),
        GridVar::ints("JA", g.nja, g.jausr),
        GridVar::ints("IDOMAIN", g.nodesuser, g.idomain),
        GridVar::ints("ICELLTYPE", g.nodesuser, g.icelltype),
    ];
    if g.nvert > 0 {
        vars.extend(GridVar::vertex_vars(g, g.nodesuser));
    }
    vars
}
