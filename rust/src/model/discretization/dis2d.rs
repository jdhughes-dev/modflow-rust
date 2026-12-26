//! Structured two-dimensional grid (Dis2d.f90).

use crate::model::model_utilities::discretization_base::{GridFile, GridVar};
use crate::utilities::fortran_format::pg;

/// The variables of a DIS2D binary grid file (write_grb).
pub fn grid_file_vars<'a>(g: &GridFile<'a>) -> Vec<GridVar<'a>> {
    let pg = |x| pg(24, 15, x);
    vec![
        GridVar::int("NCELLS", g.nodesuser),
        GridVar::int("NROW", g.nrow),
        GridVar::int("NCOL", g.ncol),
        GridVar::int("NJA", g.nja),
        GridVar::dbl("XORIGIN", pg(g.xorigin), g.xorigin),
        GridVar::dbl("YORIGIN", pg(g.yorigin), g.yorigin),
        GridVar::dbl("ANGROT", pg(g.angrot), g.angrot),
        GridVar::dbls("DELR", g.ncol, g.delr),
        GridVar::dbls("DELC", g.nrow, g.delc),
        GridVar::dbls("BOTM", g.nodesuser, g.bot),
        GridVar::ints("IA", g.nodesuser + 1, g.iausr),
        GridVar::ints("JA", g.jausr.len() as i32, g.jausr),
        GridVar::ints("IDOMAIN", g.nodesuser, g.idomain),
        GridVar::ints("ICELLTYPE", g.nodesuser, g.icelltype),
    ]
}
