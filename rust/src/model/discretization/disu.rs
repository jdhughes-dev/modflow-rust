//! Unstructured grid (Disu.f90).

pub mod ffi;

use super::dis::Cells;
use crate::model::model_utilities::discretization_base::Grid;
use crate::model::model_utilities::disv_geom::line_unit_vector;
use crate::utilities::constants::DZERO;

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
