//! Flows of a particle-tracking model's cells (prt-fmi.f90).
//!
//! The storage, source, sink, and boundary-face flows of each cell, summed
//! from the flow model's packages, the boundary faces of each cell as a
//! bitmask, and the cells that go dry or rewet. Cell and face numbers are
//! 1-based; the boundary flows are stored by face, `nodes` values each.

pub mod ffi;

use crate::utilities::constants::{DHDRY, DZERO};

/// The face number of IFLOWFACE -1, the top of a cell.
pub const IFLOWFACE_TOP: i32 = -1;

/// Why a cell face cannot be marked or tested.
#[derive(Debug, PartialEq)]
pub enum FaceError {
    /// the cell number is not between 1 and the number of cells
    Cell(i32),
    /// the face number is below 1 or beyond the number of faces
    Face(i32),
    /// the bit for the face is beyond 31
    Bit(i32),
}

/// The bit of face `icellface` of cell `ic`, checked.
fn face_bit(nodes: usize, ic: i32, icellface: i32) -> Result<u32, FaceError> {
    if ic <= 0 || ic as usize > nodes {
        return Err(FaceError::Cell(ic));
    }
    if icellface <= 0 {
        return Err(FaceError::Face(icellface));
    }
    let bit_pos = icellface - 1;
    if !(0..=31).contains(&bit_pos) {
        return Err(FaceError::Bit(bit_pos));
    }
    Ok(bit_pos as u32)
}

/// Mark face `icellface` of cell `ic` as a boundary face.
pub fn mark_boundary_face(bfaces: &mut [i32], ic: i32, icellface: i32) -> Result<(), FaceError> {
    let bit = face_bit(bfaces.len(), ic, icellface)?;
    bfaces[ic as usize - 1] |= (1u32 << bit) as i32;
    Ok(())
}

/// Whether face `icellface` of cell `ic` is a boundary face.
pub fn is_boundary_face(bfaces: &[i32], ic: i32, icellface: i32) -> Result<bool, FaceError> {
    let bit = face_bit(bfaces.len(), ic, icellface)?;
    Ok((bfaces[ic as usize - 1] as u32 >> bit) & 1 == 1)
}

/// The cell face of an IFLOWFACE number; the top and bottom (-1 and -2)
/// are the last two of `max_faces`.
pub fn iflowface_to_icellface(iflowface: i32, max_faces: i32) -> i32 {
    if iflowface < 0 {
        iflowface + max_faces - IFLOWFACE_TOP
    } else {
        iflowface
    }
}

/// The 1-based index of the IFLOWFACE auxiliary variable among `naux`
/// names of `len` characters, or 0.
pub fn iflowface_aux(auxname: &[u8], len: usize, naux: usize) -> usize {
    for j in 0..naux {
        if auxname[j * len..(j + 1) * len].trim_ascii() == b"IFLOWFACE" {
            return j + 1;
        }
    }
    0
}

/// Sum the storage flows and clear the source, sink, and boundary flows
/// and faces.
pub fn start_flows(
    gwfstrgss: Option<&[f64]>,
    gwfstrgsy: Option<&[f64]>,
    storage: &mut [f64],
    source: &mut [f64],
    sink: &mut [f64],
    bflows: &mut [f64],
    bfaces: &mut [i32],
) {
    for (n, s) in storage.iter_mut().enumerate() {
        *s = DZERO;
        if let Some(ss) = gwfstrgss {
            *s += ss[n];
        }
        if let Some(sy) = gwfstrgsy {
            *s += sy[n];
        }
    }
    source.fill(DZERO);
    sink.fill(DZERO);
    bflows.fill(DZERO);
    bfaces.fill(0);
}

/// The flows of one package's boundaries and where they go.
pub struct Package<'a> {
    pub nodelist: &'a [i32],
    pub flow: &'a [f64],
    /// `naux` values for each boundary
    pub auxvar: &'a [f64],
    pub naux: usize,
    /// 1-based index of the IFLOWFACE auxiliary variable, or 0
    pub iauxiflowface: usize,
}

/// The flow arrays of the cells.
pub struct CellFlows<'a> {
    pub ibound: &'a [i32],
    pub max_faces: i32,
    pub source: &'a mut [f64],
    pub sink: &'a mut [f64],
    pub bflows: &'a mut [f64],
    pub bfaces: &'a mut [i32],
}

/// Add the flows of a package's boundaries in active cells: to a boundary
/// face if the boundary names one, else to the cell's source or sink flow
/// (accumulate_flows).
pub fn accumulate_package(p: &Package, c: &mut CellFlows) -> Result<(), FaceError> {
    let nodes = c.ibound.len();
    for ib in 0..p.nodelist.len() {
        let i = p.nodelist[ib];
        if i <= 0 {
            continue;
        }
        if i as usize > nodes {
            return Err(FaceError::Cell(i));
        }
        let n = i as usize - 1;
        if c.ibound[n] <= 0 {
            continue;
        }
        let qbnd = p.flow[ib];
        let mut icellface = 0;
        if p.iauxiflowface > 0 {
            let iflowface = p.auxvar[ib * p.naux + p.iauxiflowface - 1].round() as i32;
            icellface = iflowface_to_icellface(iflowface, c.max_faces);
        }
        if icellface > 0 {
            mark_boundary_face(c.bfaces, i, icellface)?;
            if icellface > c.max_faces {
                return Err(FaceError::Face(icellface));
            }
            c.bflows[(icellface as usize - 1) * nodes + n] += qbnd;
        } else if qbnd > DZERO {
            c.source[n] += qbnd;
        } else if qbnd < DZERO {
            c.sink[n] += qbnd;
        }
    }
    Ok(())
}

/// No change of a cell's state.
pub const CELL_SAME: i32 = 0;
/// The cell went dry and is made inactive.
pub const CELL_DRY: i32 = 1;
/// The cell rewet and is made active.
pub const CELL_REWET: i32 = 2;

/// Mark cells of zero saturation, make cells with a dry head inactive and
/// cells with a head active again, and record each change (fmi_ad).
pub fn dry_rewet(
    gwfsat: &[f64],
    gwfhead: &[f64],
    ibdgwfsat0: &mut [i32],
    ibound: &mut [i32],
    events: &mut [i32],
) {
    for n in 0..ibound.len() {
        ibdgwfsat0[n] = if gwfsat[n] > DZERO { 1 } else { 0 };
        events[n] = CELL_SAME;
        if ibound[n] > 0 && gwfhead[n] == DHDRY {
            ibound[n] = 0;
            events[n] = CELL_DRY;
        }
        if ibound[n] == 0 && gwfhead[n] != DHDRY {
            ibound[n] = 1;
            events[n] = CELL_REWET;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faces() {
        let mut b = [0; 2];
        mark_boundary_face(&mut b, 2, 32).unwrap();
        assert_eq!(b[1], i32::MIN);
        assert_eq!(is_boundary_face(&b, 2, 32), Ok(true));
        assert_eq!(is_boundary_face(&b, 2, 1), Ok(false));
        assert_eq!(is_boundary_face(&b, 3, 1), Err(FaceError::Cell(3)));
        assert_eq!(mark_boundary_face(&mut b, 1, 33), Err(FaceError::Bit(32)));
        assert_eq!(iflowface_to_icellface(-1, 6), 6);
        assert_eq!(iflowface_to_icellface(-2, 6), 5);
        assert_eq!(iflowface_to_icellface(3, 6), 3);
        assert_eq!(iflowface_aux(b"  AUX1   IFLOWFACE", 9, 2), 2);
    }

    #[test]
    fn accumulate() {
        let ibound = [1, 1, 0];
        let (mut src, mut snk) = ([0.0; 3], [0.0; 3]);
        let mut bf = [0.0; 9];
        let mut faces = [0; 3];
        let p = Package {
            nodelist: &[1, 2, 2, 3, 0],
            flow: &[1.0, -2.0, 3.0, 4.0, 5.0],
            auxvar: &[0.0, 0.0, -1.0, 0.0, 0.0],
            naux: 1,
            iauxiflowface: 1,
        };
        let mut c = CellFlows {
            ibound: &ibound,
            max_faces: 3,
            source: &mut src,
            sink: &mut snk,
            bflows: &mut bf,
            bfaces: &mut faces,
        };
        accumulate_package(&p, &mut c).unwrap();
        assert_eq!(src, [1.0, 0.0, 0.0]);
        assert_eq!(snk, [0.0, -2.0, 0.0]);
        assert_eq!(bf[2 * 3 + 1], 3.0);
        assert_eq!(faces, [0, 4, 0]);
        let mut events = [9; 3];
        let mut ib = [1, 0, 1];
        let mut sat0 = [0; 3];
        dry_rewet(
            &[1.0, 0.0, 0.5],
            &[1.0, 2.0, DHDRY],
            &mut sat0,
            &mut ib,
            &mut events,
        );
        assert_eq!((sat0, ib, events), ([1, 0, 1], [1, 1, 0], [0, 2, 1]));
    }
}
