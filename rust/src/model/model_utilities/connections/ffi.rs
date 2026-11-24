//! C entry points for ConnectionsModule.
//!
//! # Safety
//! Arrays hold the number of values their sizes give: cell arrays `nodes`
//! (`ia` one more), user cell arrays `nodesuser` (`iainp` one more),
//! connection arrays `nja`, and symmetric arrays `njas`. `nodereduced` and
//! `nodeuser` are null when the grid is not reduced. A connection builder
//! returns a handle that `con_rs_fill` takes and frees.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{
    DisuInput, Sparse, SymArrays, cl1_cl2_from_fleng, dis_sparse, dis_symmetric, disu_compress,
    disu_sparse, disv_sparse, disv_symmetric, fill_iausr, fill_isym, fill_jas, fill_jausr,
    getjaindex, iac_to_ia,
};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::model_utilities::disv_geom::Layout;

/// Hand a connection builder to the Fortran with its number of entries.
unsafe fn handle(sparse: Sparse, nja: *mut i32) -> *mut Sparse {
    unsafe { *nja = sparse.nnz() as i32 };
    Box::into_raw(Box::new(sparse))
}

/// Connections of a structured grid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_dis(
    nodes: i32,
    nlay: i32,
    nrow: i32,
    ncol: i32,
    nodereduced: *const i32,
    nja: *mut i32,
) -> *mut Sparse {
    let dims = [size(nlay), size(nrow), size(ncol)];
    unsafe {
        let nodereduced = values(nodereduced, dims.iter().product());
        handle(dis_sparse(size(nodes), dims, nodereduced), nja)
    }
}

/// Layout of a vertex grid.
unsafe fn layout<'a>(
    ncpl: usize,
    nvert: usize,
    iavert: *const i32,
    javert: *const i32,
    vertices: *const [f64; 2],
    cellxy: *const [f64; 2],
) -> Layout<'a> {
    unsafe {
        let iavert = values(iavert, ncpl + 1);
        let njavert = iavert.last().map_or(0, |&n| size(n - 1));
        Layout {
            iavert,
            javert: values(javert, njavert),
            vertices: values(vertices, nvert),
            cellxy: values(cellxy, ncpl),
        }
    }
}

/// Connections of a vertex grid, before they are sorted.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_disv(
    nodes: i32,
    nlay: i32,
    ncpl: i32,
    nvert: i32,
    nodereduced: *const i32,
    iavert: *const i32,
    javert: *const i32,
    vertices: *const [f64; 2],
    cellxy: *const [f64; 2],
    nja: *mut i32,
) -> *mut Sparse {
    let (nlay, ncpl, nvert) = (size(nlay), size(ncpl), size(nvert));
    unsafe {
        let g = layout(ncpl, nvert, iavert, javert, vertices, cellxy);
        let nodereduced = values(nodereduced, nlay * ncpl);
        handle(
            disv_sparse(size(nodes), nlay, ncpl, nvert, nodereduced, &g),
            nja,
        )
    }
}

/// Connections of the active cells of a reduced unstructured grid, before
/// they are sorted.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_disu(
    nodes: i32,
    nodesuser: i32,
    nodereduced: *const i32,
    iainp: *const i32,
    jainp: *const i32,
    nja: *mut i32,
) -> *mut Sparse {
    let nodesuser = size(nodesuser);
    unsafe {
        let iainp = values(iainp, nodesuser + 1);
        let jainp = values(jainp, size(iainp[nodesuser] - 1));
        let nodereduced = values(nodereduced, nodesuser);
        handle(disu_sparse(size(nodes), nodereduced, iainp, jainp), nja)
    }
}

/// Fill the compressed row arrays from a connection builder, sorting each
/// row after the diagonal if `sort`, and free it.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_fill(sparse: *mut Sparse, sort: i32, ia: *mut i32, ja: *mut i32) {
    unsafe {
        let mut s = Box::from_raw(sparse);
        if sort != 0 {
            s.sort();
        }
        s.fill(values_mut(ia, s.rows.len() + 1), values_mut(ja, s.nnz()));
    }
}

/// Symmetric connection arrays.
unsafe fn sym_arrays<'a>(
    njas: usize,
    ihc: *mut i32,
    cl1: *mut f64,
    cl2: *mut f64,
    hwva: *mut f64,
    anglex: *mut f64,
) -> SymArrays<'a> {
    unsafe {
        SymArrays {
            ihc: values_mut(ihc, njas),
            cl1: values_mut(cl1, njas),
            cl2: values_mut(cl2, njas),
            hwva: values_mut(hwva, njas),
            anglex: values_mut(anglex, njas),
        }
    }
}

/// Fill the symmetric connection arrays of a structured grid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_dis_symmetric(
    nodes: i32,
    njas: i32,
    nlay: i32,
    nrow: i32,
    ncol: i32,
    nodereduced: *const i32,
    delr: *const f64,
    delc: *const f64,
    top: *const f64,
    bot: *const f64,
    ihc: *mut i32,
    cl1: *mut f64,
    cl2: *mut f64,
    hwva: *mut f64,
    anglex: *mut f64,
) {
    let dims = [size(nlay), size(nrow), size(ncol)];
    let nodes = size(nodes);
    unsafe {
        dis_symmetric(
            dims,
            values(nodereduced, dims.iter().product()),
            values(delr, dims[2]),
            values(delc, dims[1]),
            values(top, nodes),
            values(bot, nodes),
            sym_arrays(size(njas), ihc, cl1, cl2, hwva, anglex),
        );
    }
}

/// Fill the symmetric connection arrays of a vertex grid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_disv_symmetric(
    nodes: i32,
    nja: i32,
    njas: i32,
    ncpl: i32,
    nvert: i32,
    nodeuser: *const i32,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    top: *const f64,
    bot: *const f64,
    iavert: *const i32,
    javert: *const i32,
    vertices: *const [f64; 2],
    cellxy: *const [f64; 2],
    ihc: *mut i32,
    cl1: *mut f64,
    cl2: *mut f64,
    hwva: *mut f64,
    anglex: *mut f64,
) {
    let (nodes, nja, ncpl) = (size(nodes), size(nja), size(ncpl));
    unsafe {
        let g = layout(ncpl, size(nvert), iavert, javert, vertices, cellxy);
        disv_symmetric(
            ncpl,
            values(ia, nodes + 1),
            values(ja, nja),
            values(jas, nja),
            values(nodeuser, nodes),
            values(top, nodes),
            values(bot, nodes),
            &g,
            sym_arrays(size(njas), ihc, cl1, cl2, hwva, anglex),
        );
    }
}

/// Keep the user connection values of the connections between active cells
/// of a reduced unstructured grid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_disu_compress(
    nodesuser: i32,
    nja: i32,
    nodereduced: *const i32,
    iainp: *const i32,
    jainp: *const i32,
    ihcinp: *const i32,
    cl12inp: *const f64,
    hwvainp: *const f64,
    angldegxinp: *const f64,
    ihc: *mut i32,
    cl12: *mut f64,
    hwva: *mut f64,
    angldegx: *mut f64,
) {
    let (nodesuser, nja) = (size(nodesuser), size(nja));
    unsafe {
        let iainp = values(iainp, nodesuser + 1);
        let njainp = size(iainp[nodesuser] - 1);
        disu_compress(
            values(nodereduced, nodesuser),
            iainp,
            values(jainp, njainp),
            DisuInput {
                ihc: values(ihcinp, njainp),
                cl12: values(cl12inp, njainp),
                hwva: values(hwvainp, njainp),
                angldegx: values(angldegxinp, njainp),
            },
            values_mut(ihc, nja),
            values_mut(cl12, nja),
            values_mut(hwva, nja),
            values_mut(angldegx, nja),
        );
    }
}

/// Position of the symmetric counterpart of each connection.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_fillisym(
    neq: i32,
    nja: i32,
    ia: *const i32,
    ja: *const i32,
    isym: *mut i32,
) {
    let (neq, nja) = (size(neq), size(nja));
    unsafe {
        fill_isym(values(ia, neq + 1), values(ja, nja), values_mut(isym, nja));
    }
}

/// Position of each connection in the upper triangle.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_filljas(
    neq: i32,
    nja: i32,
    ia: *const i32,
    ja: *const i32,
    isym: *const i32,
    jas: *mut i32,
) {
    let (neq, nja) = (size(neq), size(nja));
    unsafe {
        fill_jas(
            values(ia, neq + 1),
            values(ja, nja),
            values(isym, nja),
            values_mut(jas, nja),
        );
    }
}

/// Start of the connections of each user node of a reduced grid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_iausr(
    nodes: i32,
    nodesuser: i32,
    nodereduced: *const i32,
    ia: *const i32,
    iausr: *mut i32,
) {
    let nodesuser = size(nodesuser);
    unsafe {
        fill_iausr(
            values(nodereduced, nodesuser),
            values(ia, size(nodes) + 1),
            values_mut(iausr, nodesuser + 1),
        );
    }
}

/// User node of each connection of a reduced grid.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_jausr(
    nodes: i32,
    nja: i32,
    nodeuser: *const i32,
    ja: *const i32,
    jausr: *mut i32,
) {
    let nja = size(nja);
    unsafe {
        fill_jausr(
            values(nodeuser, size(nodes)),
            values(ja, nja),
            values_mut(jausr, nja),
        );
    }
}

/// Position of the connection from node1 to node2, -1 if either is not a
/// node, and 0 if they are not connected.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_getjaindex(
    nodes: i32,
    nja: i32,
    ia: *const i32,
    ja: *const i32,
    node1: i32,
    node2: i32,
) -> i32 {
    unsafe {
        getjaindex(
            values(ia, size(nodes) + 1),
            values(ja, size(nja)),
            node1,
            node2,
        )
    }
}

/// Connection lengths from the length of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_cl1_cl2_from_fleng(
    nodes: i32,
    nja: i32,
    njas: i32,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    fleng: *const f64,
    cl1: *mut f64,
    cl2: *mut f64,
) {
    let (nodes, nja, njas) = (size(nodes), size(nja), size(njas));
    unsafe {
        cl1_cl2_from_fleng(
            values(ia, nodes + 1),
            values(ja, nja),
            values(jas, nja),
            values(fleng, nodes),
            values_mut(cl1, njas),
            values_mut(cl2, njas),
        );
    }
}

/// Start of each row from the number of connections of each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn con_rs_iac_to_ia(nodes: i32, iac: *const i32, ia: *mut i32) {
    let nodes = size(nodes);
    unsafe { iac_to_ia(values(iac, nodes), values_mut(ia, nodes + 1)) }
}
