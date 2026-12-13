//! Node lists of the list-based boundary packages (BoundaryPackageExt.f90).
//!
//! The cell of each boundary is read as a cell id (layer, row, and column,
//! or layer and cell, or node) or a user node number. The node numbers in a
//! node list are the 1-based reduced node numbers the Fortran uses; the
//! status and user node of each boundary tell the Fortran which error to
//! report.

pub mod ffi;

/// The cell of a boundary was found.
pub const CELL_OK: i32 = 0;
/// The cell id is not in the grid (check_cellid).
pub const CELL_INVALID: i32 = 1;
/// The cell is outside the active grid domain.
pub const CELL_INACTIVE: i32 = 2;

/// The user node number of a cell id in a grid of shape `mshape`
/// (get_node), or -1 when the cell id is not in the grid.
fn user_node(cellid: &[i32], mshape: &[i32]) -> i32 {
    let inside = |c: i32, n: i32| c >= 1 && c <= n;
    match mshape.len() {
        1 => cellid[0],
        2 => {
            let (nlay, ncpl) = (mshape[0], mshape[1]);
            if inside(cellid[0], nlay) && inside(cellid[1], ncpl) {
                cellid[1] + (cellid[0] - 1) * ncpl
            } else {
                -1
            }
        }
        _ => {
            let (nlay, nrow, ncol) = (mshape[0], mshape[1], mshape[2]);
            if inside(cellid[0], nlay) && inside(cellid[1], nrow) && inside(cellid[2], ncol) {
                cellid[2] + ncol * (cellid[1] - 1) + (cellid[0] - 1) * nrow * ncol
            } else {
                -1
            }
        }
    }
}

/// The reduced node number of user node `nodeu`, or 0 or less when the cell
/// is not active (get_nodenumber); `nodereduced` is empty when the grid is
/// not reduced.
fn reduced_node(nodeu: i32, nodereduced: &[i32]) -> i32 {
    if nodereduced.is_empty() {
        nodeu
    } else if nodeu >= 1 && nodeu as usize <= nodereduced.len() {
        nodereduced[nodeu as usize - 1]
    } else {
        0
    }
}

/// Fill the node list of `nodelist.len()` boundaries from their cell ids
/// (`mshape.len()` values each) in a grid of shape `mshape`
/// (cellid_to_nlist), and the user node and status of each boundary.
pub fn cellid_to_nlist(
    cellid: &[i32],
    mshape: &[i32],
    nodereduced: &[i32],
    nodelist: &mut [i32],
    nodeu: &mut [i32],
    status: &mut [i32],
) {
    let ndim = mshape.len();
    for n in 0..nodelist.len() {
        let c = &cellid[n * ndim..(n + 1) * ndim];
        let valid = c.iter().zip(mshape).all(|(&c, &m)| c >= 1 && c <= m);
        nodeu[n] = user_node(c, mshape);
        if !valid {
            status[n] = CELL_INVALID;
            nodelist[n] = nodeu[n];
            continue;
        }
        let noder = reduced_node(nodeu[n], nodereduced);
        status[n] = if noder <= 0 { CELL_INACTIVE } else { CELL_OK };
        nodelist[n] = noder;
    }
}

/// Fill the node list of `nodelist.len()` boundaries from their user node
/// numbers (nodeu_to_nlist), and the status of each boundary.
pub fn nodeu_to_nlist(
    nodeulist: &[i32],
    nodereduced: &[i32],
    nodelist: &mut [i32],
    status: &mut [i32],
) {
    for n in 0..nodelist.len() {
        let noder = reduced_node(nodeulist[n], nodereduced);
        status[n] = if noder <= 0 { CELL_INACTIVE } else { CELL_OK };
        nodelist[n] = noder;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cell_ids_of_a_structured_grid() {
        // 2 layers, 2 rows, 3 columns; the second cell is inactive
        let mut nodereduced = vec![0; 12];
        let mut k = 0;
        for (i, r) in nodereduced.iter_mut().enumerate() {
            if i != 1 {
                k += 1;
                *r = k;
            }
        }
        let cellid = [1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 1, 1];
        let mut nodelist = [0; 4];
        let mut nodeu = [0; 4];
        let mut status = [9; 4];
        cellid_to_nlist(
            &cellid,
            &[2, 2, 3],
            &nodereduced,
            &mut nodelist,
            &mut nodeu,
            &mut status,
        );
        assert_eq!(status, [CELL_OK, CELL_INACTIVE, CELL_OK, CELL_INVALID]);
        assert_eq!(nodeu[1], 2);
        assert_eq!(nodelist[0], 1);
        assert_eq!(nodelist[2], 11);
        assert_eq!(nodelist[3], -1);
    }

    #[test]
    fn cell_ids_of_a_vertex_grid_and_user_nodes() {
        let mut nodelist = [0; 2];
        let mut nodeu = [0; 2];
        let mut status = [9; 2];
        cellid_to_nlist(
            &[2, 3, 1, 4],
            &[2, 4],
            &[],
            &mut nodelist,
            &mut nodeu,
            &mut status,
        );
        assert_eq!(nodelist, [7, 4]);
        assert_eq!(status, [CELL_OK, CELL_OK]);
        nodeu_to_nlist(&[3, 1], &[0, 1, 2], &mut nodelist, &mut status);
        assert_eq!(nodelist, [2, 0]);
        assert_eq!(status, [CELL_OK, CELL_INACTIVE]);
    }
}
