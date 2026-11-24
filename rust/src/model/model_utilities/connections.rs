//! Cell connections of a grid (Connections.f90).
//!
//! Cell numbers in the connection arrays are 1-based, as in the Fortran;
//! cells passed to the functions here are 0-based.

pub mod ffi;

use super::disv_geom::{Cell, Layout};
use crate::utilities::constants::{DHALF, DPI, DTHREE, DTWO, DZERO};

/// Connections of each row of a matrix as they are added, the diagonal
/// first (SparseMatrix).
pub struct Sparse {
    pub rows: Vec<Vec<i32>>,
}

impl Sparse {
    pub fn new(nrow: usize) -> Self {
        Sparse {
            rows: vec![Vec::new(); nrow],
        }
    }

    /// Add column `j` (1-based) to row `i` unless it is there already.
    pub fn add(&mut self, i: usize, j: i32) {
        let row = &mut self.rows[i];
        if !row.contains(&j) {
            row.push(j);
        }
    }

    pub fn nnz(&self) -> usize {
        self.rows.iter().map(|r| r.len()).sum()
    }

    /// Sort each row after its first entry.
    pub fn sort(&mut self) {
        for row in &mut self.rows {
            if row.len() > 1 {
                row[1..].sort_unstable();
            }
        }
    }

    /// Fill the compressed row arrays.
    pub fn fill(&self, ia: &mut [i32], ja: &mut [i32]) {
        let mut ipos = 0;
        ia[0] = 1;
        for (i, row) in self.rows.iter().enumerate() {
            for &j in row {
                ja[ipos] = j;
                ipos += 1;
            }
            ia[i + 1] = ipos as i32 + 1;
        }
    }
}

/// 1-based node number of layer k, row i, and column j (all 1-based) of a
/// structured grid (get_node).
fn get_node(k: usize, i: usize, j: usize, nrow: usize, ncol: usize) -> usize {
    j + ncol * (i - 1) + (k - 1) * nrow * ncol
}

/// Reduced node number of a user node (1-based), or the node itself when
/// the grid is not reduced: zero for an excluded cell and -1 for a
/// pass-through cell.
fn reduced(nodereduced: &[i32], nodeu: usize) -> i32 {
    if nodereduced.is_empty() {
        nodeu as i32
    } else {
        nodereduced[nodeu - 1]
    }
}

/// First cell above (`up`) or below layer k at row i and column j of a
/// structured grid, skipping pass-through cells, if it is active.
fn vertical(
    nodereduced: &[i32],
    up: bool,
    k: usize,
    i: usize,
    j: usize,
    dims: [usize; 3],
) -> Option<i32> {
    let [nlay, nrow, ncol] = dims;
    let layers: Vec<usize> = if up {
        (1..k).rev().collect()
    } else {
        (k + 1..=nlay).collect()
    };
    let mut mr = -1;
    for kk in layers {
        mr = reduced(nodereduced, get_node(kk, i, j, nrow, ncol));
        if mr >= 0 {
            break;
        }
    }
    (mr > 0).then_some(mr)
}

/// Connections of a structured grid (disconnections); `nodereduced` is
/// empty when the grid is not reduced.
pub fn dis_sparse(nodes: usize, dims: [usize; 3], nodereduced: &[i32]) -> Sparse {
    let [nlay, nrow, ncol] = dims;
    let node = |k, i, j| reduced(nodereduced, get_node(k, i, j, nrow, ncol));
    let mut sparse = Sparse::new(nodes);
    for k in 1..=nlay {
        for i in 1..=nrow {
            for j in 1..=ncol {
                let nr = node(k, i, j);
                if nr <= 0 {
                    continue;
                }
                let row = nr as usize - 1;
                sparse.add(row, nr);
                let mut add = |mr: i32| {
                    if mr > 0 {
                        sparse.add(row, mr);
                    }
                };
                if k > 1 {
                    add(vertical(nodereduced, true, k, i, j, dims).unwrap_or(0));
                }
                if i > 1 {
                    add(node(k, i - 1, j));
                }
                if j > 1 {
                    add(node(k, i, j - 1));
                }
                if j < ncol {
                    add(node(k, i, j + 1));
                }
                if i < nrow {
                    add(node(k, i + 1, j));
                }
                if k < nlay {
                    add(vertical(nodereduced, false, k, i, j, dims).unwrap_or(0));
                }
            }
        }
    }
    sparse
}

/// Symmetric connection arrays of a structured grid, in the order of the
/// upper triangle.
pub struct SymArrays<'a> {
    pub ihc: &'a mut [i32],
    pub cl1: &'a mut [f64],
    pub cl2: &'a mut [f64],
    pub hwva: &'a mut [f64],
    pub anglex: &'a mut [f64],
}

/// Fill the symmetric connection arrays of a structured grid.
pub fn dis_symmetric(
    dims: [usize; 3],
    nodereduced: &[i32],
    delr: &[f64],
    delc: &[f64],
    top: &[f64],
    bot: &[f64],
    s: SymArrays,
) {
    let [nlay, nrow, ncol] = dims;
    let node = |k, i, j| reduced(nodereduced, get_node(k, i, j, nrow, ncol));
    let mut isym = 0;
    let mut set = |ihc, cl1, cl2, hwva, anglex| {
        s.ihc[isym] = ihc;
        s.cl1[isym] = cl1;
        s.cl2[isym] = cl2;
        s.hwva[isym] = hwva;
        s.anglex[isym] = anglex;
        isym += 1;
    };
    for k in 1..=nlay {
        for i in 1..=nrow {
            for j in 1..=ncol {
                let nr = node(k, i, j);
                if nr <= 0 {
                    continue;
                }
                let (ic, jc) = (i - 1, j - 1);
                if j < ncol && node(k, i, j + 1) > 0 {
                    set(1, DHALF * delr[jc], DHALF * delr[jc + 1], delc[ic], DZERO);
                }
                if i < nrow && node(k, i + 1, j) > 0 {
                    set(
                        1,
                        DHALF * delc[ic],
                        DHALF * delc[ic + 1],
                        delr[jc],
                        DTHREE / DTWO * DPI,
                    );
                }
                if k < nlay
                    && let Some(mr) = vertical(nodereduced, false, k, i, j, dims)
                {
                    let (n, m) = (nr as usize - 1, mr as usize - 1);
                    set(
                        0,
                        DHALF * (top[n] - bot[n]),
                        DHALF * (top[m] - bot[m]),
                        delr[jc] * delc[ic],
                        DZERO,
                    );
                }
            }
        }
    }
}

/// Reduced node (1-based) of layer k (1-based) and cell j (0-based) of a
/// vertex grid.
fn disv_node(nodereduced: &[i32], ncpl: usize, k: usize, j: usize) -> i32 {
    reduced(nodereduced, (k - 1) * ncpl + j + 1)
}

/// Connections of a vertex grid (disvconnections and vertexconnect),
/// before they are sorted.
pub fn disv_sparse(
    nodes: usize,
    nlay: usize,
    ncpl: usize,
    nvert: usize,
    nodereduced: &[i32],
    g: &Layout,
) -> Sparse {
    // the cells of each vertex
    let mut vertcells = Sparse::new(nvert);
    for j in 0..ncpl {
        for &iv in g.verts(j) {
            vertcells.add(iv as usize - 1, j as i32);
        }
    }
    let node = |k, j| disv_node(nodereduced, ncpl, k, j);
    let mut sparse = Sparse::new(nodes);
    for k in 1..=nlay {
        for j in 0..ncpl {
            let nr = node(k, j);
            if nr <= 0 {
                continue;
            }
            let row = nr as usize - 1;
            sparse.add(row, nr);
            let mut vertical = |layers: &mut dyn Iterator<Item = usize>| {
                let mut mr = -1;
                for kk in layers {
                    mr = node(kk, j);
                    if mr >= 0 {
                        break;
                    }
                }
                if mr > 0 {
                    sparse.add(row, mr);
                }
            };
            if k > 1 {
                vertical(&mut (1..k).rev());
            }
            if k < nlay {
                vertical(&mut (k + 1..=nlay));
            }
        }
    }
    // cells that share a vertex and an edge
    for cells in &vertcells.rows {
        for &j1 in cells {
            for k in 1..=nlay {
                let nr = node(k, j1 as usize);
                if nr <= 0 {
                    continue;
                }
                for &j2 in cells {
                    if j1 == j2 {
                        continue;
                    }
                    let mr = node(k, j2 as usize);
                    if mr <= 0 {
                        continue;
                    }
                    if g.shares_edge(j1 as usize, j2 as usize) {
                        sparse.add(nr as usize - 1, mr);
                    }
                }
            }
        }
    }
    sparse
}

/// Fill the symmetric connection arrays of a vertex grid; `nodeuser` is
/// empty when the grid is not reduced.
#[allow(clippy::too_many_arguments)]
pub fn disv_symmetric(
    ncpl: usize,
    ia: &[i32],
    ja: &[i32],
    jas: &[i32],
    nodeuser: &[i32],
    top: &[f64],
    bot: &[f64],
    g: &Layout,
    s: SymArrays,
) {
    let cell = |n: usize| {
        let nodeu = if nodeuser.is_empty() {
            n
        } else {
            nodeuser[n] as usize - 1
        };
        Cell {
            j: nodeu % ncpl,
            top: top[n],
            bot: bot[n],
        }
    };
    for n in 0..ia.len() - 1 {
        let c1 = cell(n);
        for ipos in ia[n] as usize..ia[n + 1] as usize - 1 {
            let m = ja[ipos] as usize - 1;
            if m < n {
                continue;
            }
            let p = g.cprops(c1, cell(m));
            let isym = jas[ipos] as usize - 1;
            s.ihc[isym] = p.ihc;
            s.hwva[isym] = p.hwva;
            s.cl1[isym] = p.cl1;
            s.cl2[isym] = p.cl2;
            s.anglex[isym] = p.anglex;
        }
    }
}

/// Connections of the active cells of a reduced unstructured grid
/// (disuconnections), before they are sorted.
pub fn disu_sparse(nodes: usize, nodereduced: &[i32], iainp: &[i32], jainp: &[i32]) -> Sparse {
    let mut sparse = Sparse::new(nodes);
    for nu in 0..iainp.len() - 1 {
        let nr = nodereduced[nu];
        if nr > 0 {
            sparse.add(nr as usize - 1, nr);
        }
        for ipos in iainp[nu] as usize..iainp[nu + 1] as usize - 1 {
            let mr = nodereduced[jainp[ipos] as usize - 1];
            if nr < 1 || mr < 1 {
                continue;
            }
            sparse.add(nr as usize - 1, mr);
        }
    }
    sparse
}

/// User connection arrays of an unstructured grid.
pub struct DisuInput<'a> {
    pub ihc: &'a [i32],
    pub cl12: &'a [f64],
    pub hwva: &'a [f64],
    pub angldegx: &'a [f64],
}

/// Keep the user connection values of the connections between active cells
/// of a reduced unstructured grid.
#[allow(clippy::too_many_arguments)]
pub fn disu_compress(
    nodereduced: &[i32],
    iainp: &[i32],
    jainp: &[i32],
    inp: DisuInput,
    ihc: &mut [i32],
    cl12: &mut [f64],
    hwva: &mut [f64],
    angldegx: &mut [f64],
) {
    let mut iposr = 0;
    for nu in 0..iainp.len() - 1 {
        let nr = nodereduced[nu];
        for ipos in iainp[nu] as usize - 1..iainp[nu + 1] as usize - 1 {
            let mr = nodereduced[jainp[ipos] as usize - 1];
            if nr < 1 || mr < 1 {
                continue;
            }
            ihc[iposr] = inp.ihc[ipos];
            cl12[iposr] = inp.cl12[ipos];
            hwva[iposr] = inp.hwva[ipos];
            angldegx[iposr] = inp.angldegx[ipos];
            iposr += 1;
        }
    }
}

/// Position of the symmetric counterpart of each connection, or 0 if there
/// is none (fillisym).
pub fn fill_isym(ia: &[i32], ja: &[i32], isym: &mut [i32]) {
    for n in 0..ia.len() - 1 {
        for ii in ia[n] as usize - 1..ia[n + 1] as usize - 1 {
            let m = ja[ii] as usize - 1;
            if m == n {
                isym[ii] = ii as i32 + 1;
                continue;
            }
            let row = ia[m] as usize - 1..ia[m + 1] as usize - 1;
            isym[ii] = row
                .clone()
                .zip(&ja[row])
                .find(|&(_, &j)| j as usize - 1 == n)
                .map_or(0, |(jj, _)| jj as i32 + 1);
        }
    }
}

/// Position of each connection in the upper triangle, 0 for the diagonal
/// (filljas).
pub fn fill_jas(ia: &[i32], ja: &[i32], isym: &[i32], jas: &mut [i32]) {
    let neq = ia.len() - 1;
    let mut ipos = 1;
    for n in 0..neq {
        jas[ia[n] as usize - 1] = 0;
        for ii in ia[n] as usize..ia[n + 1] as usize - 1 {
            if ja[ii] as usize - 1 > n {
                jas[ii] = ipos;
                ipos += 1;
            }
        }
    }
    for n in 0..neq {
        for ii in ia[n] as usize - 1..ia[n + 1] as usize - 1 {
            if (ja[ii] as usize) < n + 1 {
                jas[ii] = jas[isym[ii] as usize - 1];
            }
        }
    }
}

/// Start of the connections of each user node of a reduced grid; an
/// excluded node has none (iajausr).
pub fn fill_iausr(nodereduced: &[i32], ia: &[i32], iausr: &mut [i32]) {
    let nodesuser = nodereduced.len();
    iausr[nodesuser] = ia[ia.len() - 1];
    for n in (0..nodesuser).rev() {
        let nr = nodereduced[n];
        iausr[n] = if nr < 1 {
            iausr[n + 1]
        } else {
            ia[nr as usize - 1]
        };
    }
}

/// User node of each connection of a reduced grid.
pub fn fill_jausr(nodeuser: &[i32], ja: &[i32], jausr: &mut [i32]) {
    for (u, &nr) in jausr.iter_mut().zip(ja) {
        *u = nodeuser[nr as usize - 1];
    }
}

/// Position of the connection from node1 to node2 (1-based), -1 if either
/// is not a node, and 0 if they are not connected (getjaindex).
pub fn getjaindex(ia: &[i32], ja: &[i32], node1: i32, node2: i32) -> i32 {
    let nodes = ia.len() as i32 - 1;
    if node1 < 1 || node1 > nodes || node2 < 1 || node2 > nodes {
        return -1;
    }
    let n = node1 as usize - 1;
    if node1 == node2 {
        return ia[n];
    }
    let row = ia[n] as usize..ia[n + 1] as usize - 1;
    row.clone()
        .zip(&ja[row])
        .find(|&(_, &j)| j == node2)
        .map_or(0, |(i, _)| i as i32 + 1)
}

/// Connection lengths from the length of each cell (set_cl1_cl2_from_fleng).
pub fn cl1_cl2_from_fleng(
    ia: &[i32],
    ja: &[i32],
    jas: &[i32],
    fleng: &[f64],
    cl1: &mut [f64],
    cl2: &mut [f64],
) {
    for n in 0..ia.len() - 1 {
        for ii in ia[n] as usize..ia[n + 1] as usize - 1 {
            let m = ja[ii] as usize - 1;
            let isym = jas[ii] as usize - 1;
            cl1[isym] = fleng[n] * DHALF;
            cl2[isym] = fleng[m] * DHALF;
        }
    }
}

/// Start of each row from the number of connections of each (iac_to_ia).
pub fn iac_to_ia(iac: &[i32], ia: &mut [i32]) {
    ia[0] = 1;
    for (n, &c) in iac.iter().enumerate() {
        ia[n + 1] = ia[n] + c;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Compressed rows of a sparse matrix.
    fn csr(s: &Sparse) -> (Vec<i32>, Vec<i32>) {
        let mut ia = vec![0; s.rows.len() + 1];
        let mut ja = vec![0; s.nnz()];
        s.fill(&mut ia, &mut ja);
        (ia, ja)
    }

    #[test]
    fn a_pass_through_cell_connects_the_cells_above_and_below() {
        // one column of three layers; the middle one passes through
        let s = dis_sparse(2, [3, 1, 1], &[1, -1, 2]);
        let (ia, ja) = csr(&s);
        assert_eq!((ia, ja), (vec![1, 3, 5], vec![1, 2, 2, 1]));
    }

    #[test]
    fn structured_grid_symmetric_arrays() {
        let dims = [2, 1, 2];
        let s = dis_sparse(4, dims, &[]);
        let (ia, ja) = csr(&s);
        assert_eq!(ja, vec![1, 2, 3, 2, 1, 4, 3, 1, 4, 4, 2, 3]);
        let mut isym = vec![0; 12];
        let mut jas = vec![0; 12];
        fill_isym(&ia, &ja, &mut isym);
        fill_jas(&ia, &ja, &isym, &mut jas);
        assert_eq!(jas, vec![0, 1, 2, 0, 1, 3, 0, 2, 4, 0, 3, 4]);
        let (mut ihc, mut cl1, mut cl2, mut hwva, mut ax) = (
            vec![9; 4],
            vec![0.0; 4],
            vec![0.0; 4],
            vec![0.0; 4],
            vec![0.0; 4],
        );
        dis_symmetric(
            dims,
            &[],
            &[2.0, 4.0],
            &[3.0],
            &[10.0, 10.0, 5.0, 5.0],
            &[5.0, 5.0, 0.0, 0.0],
            SymArrays {
                ihc: &mut ihc,
                cl1: &mut cl1,
                cl2: &mut cl2,
                hwva: &mut hwva,
                anglex: &mut ax,
            },
        );
        assert_eq!(ihc, vec![1, 0, 0, 1]);
        assert_eq!(cl1, vec![1.0, 2.5, 2.5, 1.0]);
        assert_eq!(cl2, vec![2.0, 2.5, 2.5, 2.0]);
        assert_eq!(hwva, vec![3.0, 6.0, 12.0, 3.0]);
    }

    #[test]
    fn iausr_skips_excluded_cells() {
        let mut ia = vec![0; 4];
        iac_to_ia(&[2, 3, 2], &mut ia);
        assert_eq!(ia, vec![1, 3, 6, 8]);
        let mut iausr = vec![0; 5];
        fill_iausr(&[1, 0, 2, 3], &ia, &mut iausr);
        assert_eq!(iausr, vec![1, 3, 3, 6, 8]);
    }
}
