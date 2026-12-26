//! One-dimensional vertex grid (Disv1d.f90).

use crate::model::model_utilities::discretization_base::{GridFile, GridVar};
use crate::utilities::fortran_format::pg;

/// The variables of a DISV1D binary grid file (write_grb); the vertex
/// variables only when the grid has vertices. ICELLTYPE comes before
/// IDOMAIN, whose name is padded, as in the Fortran.
pub fn grid_file_vars<'a>(g: &GridFile<'a>) -> Vec<GridVar<'a>> {
    let pg = |x| pg(24, 15, x);
    let mut vars = vec![
        GridVar::int("NCELLS", g.nodesuser),
        GridVar::int("NJA", g.nja),
        GridVar::dbl("XORIGIN", pg(g.xorigin), g.xorigin),
        GridVar::dbl("YORIGIN", pg(g.yorigin), g.yorigin),
        GridVar::dbl("ANGROT", pg(g.angrot), g.angrot),
        GridVar::dbls("BOTM", g.nodesuser, g.bot),
        GridVar::ints("IA", g.nodesuser + 1, g.iausr),
        GridVar::ints("JA", g.nja, g.jausr),
        GridVar::ints("ICELLTYPE", g.nodesuser, g.icelltype),
        GridVar::ints("IDOMAIN  ", g.nodesuser, g.idomain),
    ];
    if g.nvert > 0 {
        vars.extend(GridVar::vertex_vars(g, g.nodesuser));
    }
    vars
}
