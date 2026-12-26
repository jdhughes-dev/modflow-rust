//! Two-dimensional vertex grid (Disv2d.f90).

use crate::model::model_utilities::discretization_base::{GridFile, GridVar};
use crate::utilities::fortran_format::pg_e;

/// The variables of a DISV2D binary grid file (write_grb).
pub fn grid_file_vars<'a>(g: &GridFile<'a>) -> Vec<GridVar<'a>> {
    let pg = |x| pg_e(25, 15, Some(3), x);
    let mut vars = vec![
        GridVar::int("NCELLS", g.nodesuser),
        GridVar::int("NODES", g.nodes),
        GridVar::int("NVERT", g.nvert),
        GridVar::int("NJAVERT", g.javert.len() as i32),
        GridVar::int("NJA", g.nja),
        GridVar::dbl("XORIGIN", pg(g.xorigin), g.xorigin),
        GridVar::dbl("YORIGIN", pg(g.yorigin), g.yorigin),
        GridVar::dbl("ANGROT", pg(g.angrot), g.angrot),
        GridVar::dbls("BOTM", g.nodesuser, g.bot),
    ];
    vars.extend(GridVar::vertex_vars(g, g.nodesuser));
    vars.extend([
        GridVar::ints("IA", g.nodesuser + 1, g.iausr),
        GridVar::ints("JA", g.jausr.len() as i32, g.jausr),
        GridVar::ints("IDOMAIN", g.nodesuser, g.idomain),
        GridVar::ints("ICELLTYPE", g.nodesuser, g.icelltype),
    ]);
    vars
}
