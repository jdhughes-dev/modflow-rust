//! Node lists of the list-based boundary packages (BoundaryPackageExt.f90).
//!
//! The cell of each boundary is read as a cell id (layer, row, and column,
//! or layer and cell, or node) or a user node number. The node numbers in a
//! node list are the 1-based reduced node numbers the Fortran uses; the
//! status and user node of each boundary tell the Fortran which error to
//! report.

pub mod ffi;

use crate::utilities::input_output::{TABCENTER, TABLEFT};
use crate::utilities::table::{LINELENGTH, Table, TableOptions};

/// Length of a boundary name (LENBOUNDNAME).
const LENBOUNDNAME: usize = 40;
/// Length of an auxiliary variable name (LENAUXNAME).
const LENAUXNAME: usize = 16;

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

/// The node list of a boundary package read as arrays, one boundary for
/// each cell of a layer: `ilay` gives the layer of each of the `ncpl` cells
/// of a layer in a grid of `nlay` layers (nlarray_to_nodelist of DIS and
/// DISV). A cell not in the active grid keeps its reduced node number, 0 or
/// less. Returns None, for the Fortran to report, when a layer number is not
/// in the grid or `maxbound` is smaller than `ncpl`.
pub fn layer_array_to_nlist(
    ilay: &[i32],
    nlay: i32,
    nodereduced: &[i32],
    maxbound: usize,
) -> Option<Vec<i32>> {
    let ncpl = ilay.len();
    if ncpl > maxbound {
        return None;
    }
    let mut nodelist = vec![0; maxbound];
    for j in 0..ncpl {
        let il = ilay[j];
        if il < 1 || il > nlay {
            return None;
        }
        let nodeu = (il - 1) * ncpl as i32 + j as i32 + 1;
        nodelist[j] = reduced_node(nodeu, nodereduced);
    }
    Some(nodelist)
}

/// The input of a list-based boundary package for a stress period, as the
/// listing file shows it.
pub struct InputList<'a> {
    /// column headers (listlabel)
    pub listlabel: &'a str,
    /// grid shape: (nlay, nrow, ncol), (nlay, ncpl), or (nodes)
    pub mshape: &'a [i32],
    /// node of each boundary
    pub nodelist: &'a [i32],
    /// values of each boundary column (bound_value), one per boundary
    pub columns: &'a [Vec<f64>],
    /// boundary names, if the package has them
    pub boundnames: Option<&'a [String]>,
    /// auxiliary variable names
    pub auxnames: &'a [String],
    /// auxiliary values, one per name for each boundary
    pub auxvar: &'a [f64],
}

/// Text padded with blanks, or cut, to `n` characters.
fn padded(text: &str, n: usize) -> Vec<u8> {
    let mut b = text.as_bytes().to_vec();
    b.resize(n, b' ');
    b
}

/// The layer, row, and column of node `n` in a grid of `nlay` layers of
/// `nrow` rows and `ncol` columns, all -1 when there is no such node
/// (get_ijk).
fn get_ijk(n: i32, nrow: i32, ncol: i32, nlay: i32) -> (i32, i32, i32) {
    if n < 1 || n > nlay * nrow * ncol {
        return (-1, -1, -1);
    }
    let k = (n - 1) / (ncol * nrow) + 1;
    let ij = n - (k - 1) * ncol * nrow;
    let i = (ij - 1) / ncol + 1;
    (k, i, ij - (i - 1) * ncol)
}

/// The table of a period's boundaries written to the listing file, its
/// records queued (write_lstfile). The column headers are read from the
/// list label in fields: the sequence number up to `NO.`, 7 characters for
/// each grid dimension, and 16 for each value.
pub fn input_table(l: &InputList) -> Table {
    let ndim = l.mshape.len();
    let ldim = l.columns.len();
    let naux = l.auxnames.len();
    let named = l.boundnames.is_some();
    let first = l.listlabel.find("NO.").map_or(7, |p| p + 4);
    let mut widths = vec![first];
    widths.extend(std::iter::repeat_n(7, ndim));
    widths.extend(std::iter::repeat_n(16, ldim + usize::from(named) + naux));
    let label = l.listlabel.as_bytes();
    let mut pos = 0;
    let mut words = Vec::new();
    for w in &widths {
        let end = (pos + w).min(label.len());
        let field = String::from_utf8_lossy(&label[pos.min(end)..end]).to_string();
        words.push(padded(&field, LINELENGTH));
        pos += w;
    }
    let ntabcols = widths.len();
    let nbound = l.nodelist.len();
    let mut t = Table::new(
        b" ",
        TableOptions {
            maxbound: nbound as i32,
            ntableterm: ntabcols,
            transient: false,
            lineseparator: true,
            sep: b' ',
            finalize: true,
        },
    );
    let _ = t.initialize_column(&words[0], 10, TABCENTER);
    for w in &words[1..=ndim] {
        let _ = t.initialize_column(w, 7, TABCENTER);
    }
    for w in &words[1 + ndim..1 + ndim + ldim] {
        let _ = t.initialize_column(w, 16, TABCENTER);
    }
    if named {
        let _ = t.initialize_column(&padded("BOUNDNAME", LINELENGTH), LENBOUNDNAME, TABLEFT);
    }
    for name in l.auxnames {
        let _ = t.initialize_column(&padded(name, LENAUXNAME), 16, TABCENTER);
    }
    for (ii, &nod) in l.nodelist.iter().enumerate() {
        let _ = t.add_integer(ii as i32 + 1);
        match l.mshape {
            [nlay, nrow, ncol] => {
                let (k, i, j) = get_ijk(nod, *nrow, *ncol, *nlay);
                let _ = t.add_integer(k);
                let _ = t.add_integer(i);
                let _ = t.add_integer(j);
            }
            [nlay, ncpl] => {
                let (k, _, j) = get_ijk(nod, 1, *ncpl, *nlay);
                let _ = t.add_integer(k);
                let _ = t.add_integer(j);
            }
            _ => {
                let _ = t.add_integer(nod);
            }
        }
        for c in l.columns {
            let _ = t.add_real(c[ii]);
        }
        if let Some(names) = l.boundnames {
            let name = names.get(ii).map_or("", |s| s.as_str());
            let _ = t.add_string(&padded(name, LENBOUNDNAME));
        }
        for jj in 0..naux {
            let _ = t.add_real(l.auxvar[ii * naux + jj]);
        }
    }
    t
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layer_array_gives_a_boundary_in_each_column() {
        // two layers of three cells; the second cell of layer 2 is excluded
        let nodereduced = [1, 2, 3, 4, 0, 5];
        let nodelist = layer_array_to_nlist(&[1, 2, 2], 2, &nodereduced, 4).unwrap();
        assert_eq!(nodelist, [1, 0, 5, 0]);
        let nodelist = layer_array_to_nlist(&[2, 1, 1], 2, &[], 3).unwrap();
        assert_eq!(nodelist, [4, 2, 3]);
        assert!(layer_array_to_nlist(&[1, 3, 1], 2, &[], 3).is_none());
        assert!(layer_array_to_nlist(&[1, 1, 1], 2, &[], 2).is_none());
    }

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

    #[test]
    fn input_table_shows_each_boundary() {
        let label = format!(
            "{:>6}{:>7}{:>7}{:>7}{:>16}{:>16}",
            "NO.", "LAYER", "ROW", "COL", "STAGE", "CONDUCTANCE"
        );
        let columns = vec![vec![1.5, 2.0], vec![10.0, 20.0]];
        let names = vec!["A".to_string(), "B".to_string()];
        let aux = vec!["MULT".to_string()];
        let mut t = input_table(&InputList {
            listlabel: &label,
            mshape: &[2, 3, 4],
            nodelist: &[1, 24],
            columns: &columns,
            boundnames: Some(&names),
            auxnames: &aux,
            auxvar: &[0.5, 0.25],
        });
        let text: Vec<String> = t
            .out
            .drain(..)
            .map(|(_, l)| String::from_utf8_lossy(&l).trim_end().to_string())
            .collect();
        assert!(text[1].contains("NO.") && text[1].contains("BOUNDNAME"));
        assert_eq!(
            text[4],
            "    2         2       3       4     2.00000000       20.0000000      B                                         0.250000000"
        );
        assert_eq!(text.len(), 8);
    }
}
