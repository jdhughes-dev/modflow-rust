//! Cell flows and positions shared by the grid tracking methods
//! (MethodModel.f90, and the load_cell_flows of MethodDis.f90 and
//! MethodDisv.f90).

pub mod ffi;

use crate::utilities::constants::DZERO;

/// The cell contains a water table (CellDefnModule).
pub const SATURATION_WATERTABLE: i32 = 1;

/// A cell's flows from the flow model.
pub struct CellFlowsIn<'a> {
    /// boundary flow into the cell across each face: the lateral faces,
    /// then the bottom and top as the last two
    pub bflow: &'a [f64],
    /// the cell's row of intercell flows, from the diagonal
    pub flowja: &'a [f64],
    /// position in the row of each face's neighbor, 0 if none
    pub facenbr: &'a [i32],
    /// whether the top face is an assigned boundary face
    pub top_is_boundary: bool,
    /// whether a boundary package removes water from a dry cell directly
    /// above (has_sink_above)
    pub sink_above: bool,
    /// saturation status of the cell (CellDefnModule)
    pub isatstat: i32,
    pub source: f64,
    pub sink: f64,
    pub storage: f64,
}

/// Flags and net distributed flow of a cell.
pub struct CellFlows {
    pub distflow: f64,
    pub iweaksink: i32,
    pub inoexitface: i32,
}

/// Flow into the cell across each face, the lateral faces (the first
/// repeated after the last) then the bottom and top, into `faceflow`
/// (load_cell_flows).
pub fn load_cell_flows(c: &CellFlowsIn, faceflow: &mut [f64]) -> CellFlows {
    let nfaces = faceflow.len();
    let nverts = nfaces - 3;
    let maxfaces = c.bflow.len();
    for q in faceflow.iter_mut() {
        *q = DZERO;
    }

    // boundary flows (load_cell_boundary_flows)
    for iv in 0..nverts {
        faceflow[iv] += c.bflow[iv];
    }
    faceflow[nverts] = faceflow[0];
    faceflow[nverts + 1] += c.bflow[maxfaces - 2];
    faceflow[nverts + 2] += c.bflow[maxfaces - 1];

    // intercell flows (load_cell_face_flows)
    for m in 0..nfaces {
        let n = c.facenbr[m];
        if n > 0 {
            faceflow[m] += c.flowja[n as usize];
        }
    }

    // no upward flow through a water table that is not a boundary face,
    // unless a sink in a dry cell above draws it (cap_cell_wt_flow)
    if !c.top_is_boundary
        && c.isatstat == SATURATION_WATERTABLE
        && faceflow[nverts + 2] < DZERO
        && !c.sink_above
    {
        faceflow[nverts + 2] = DZERO;
    }

    // any face with outflow (load_cell_no_exit_face)
    let mut inoexitface = 1;
    for q in faceflow.iter() {
        if *q < DZERO {
            inoexitface = 0;
        }
    }

    CellFlows {
        distflow: c.source + c.sink + c.storage,
        iweaksink: if c.sink != DZERO { 1 } else { 0 },
        inoexitface,
    }
}

/// Elevation in a neighbor at the same fraction of the saturated thickness
/// as `z` in the cell it leaves (load_particle, map_neighbor).
pub fn map_z(z: f64, topfrom: f64, botfrom: f64, top: f64, bot: f64, sat: f64) -> f64 {
    let zrel = (z - botfrom) / (topfrom - botfrom);
    bot + zrel * sat * (top - bot)
}

#[cfg(test)]
mod tests {
    use super::*;

    // a square cell with a well and a water table: the boundary and
    // intercell flows add on each face, and upward flow at the water table
    // is removed
    #[test]
    fn square_cell_flows() {
        let bflow = [0.5, 0.0, 0.0, 0.0, 0.0, -0.25];
        let flowja = [0.0, 1.0, -2.0, 0.75];
        let facenbr = [1, 0, 2, 0, 1, 3, 0];
        let mut faceflow = [9.0; 7];
        let f = load_cell_flows(
            &CellFlowsIn {
                bflow: &bflow,
                flowja: &flowja,
                facenbr: &facenbr,
                top_is_boundary: false,
                sink_above: false,
                isatstat: SATURATION_WATERTABLE,
                source: 0.0,
                sink: 0.5,
                storage: 0.0,
            },
            &mut faceflow,
        );
        assert_eq!(faceflow, [1.5, 0.0, -2.0, 0.0, 1.5, 0.75, 0.0]);
        assert_eq!((f.distflow, f.iweaksink, f.inoexitface), (0.5, 1, 0));
    }

    #[test]
    fn neighbor_z() {
        assert_eq!(map_z(1.5, 2.0, 1.0, 4.0, 0.0, 0.5), 1.0);
    }
}
