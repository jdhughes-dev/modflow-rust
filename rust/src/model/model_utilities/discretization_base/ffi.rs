//! C entry points for DisBaseType.
//!
//! # Safety
//! GridArgs describes the arrays of a grid: cell arrays hold `nodes` values
//! (`ia` one more, `xc` and `yc` none when null), `nodeuser` `nodes` values
//! when the grid is reduced and is null otherwise, `ja` and `jas` `nja`,
//! the symmetric arrays `njas`, and `cellxy` `ncellxy` pairs. Cells passed
//! in and returned are 1-based.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Grid, fill_node_maps, to_user};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};

#[repr(C)]
pub struct GridArgs {
    nodes: i32,
    nja: i32,
    njas: i32,
    nlay: i32,
    nrow: i32,
    ncol: i32,
    ncpl: i32,
    ncellxy: i32,
    nodeuser: *const i32,
    top: *const f64,
    bot: *const f64,
    area: *const f64,
    xc: *const f64,
    yc: *const f64,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    ihc: *const i32,
    cl1: *const f64,
    cl2: *const f64,
    hwva: *const f64,
    anglex: *const f64,
    cellxy: *const [f64; 2],
}

pub fn size(n: i32) -> usize {
    n.max(0) as usize
}

/// The grid of the arguments.
pub unsafe fn grid(a: &GridArgs) -> Grid<'_> {
    let nodes = size(a.nodes);
    let nja = size(a.nja);
    let njas = size(a.njas);
    unsafe {
        Grid {
            nodes,
            nlay: size(a.nlay),
            nrow: size(a.nrow),
            ncol: size(a.ncol),
            ncpl: size(a.ncpl),
            nodeuser: values(a.nodeuser, nodes),
            top: values(a.top, nodes),
            bot: values(a.bot, nodes),
            area: values(a.area, nodes),
            xc: values(a.xc, nodes),
            yc: values(a.yc, nodes),
            ia: values(a.ia, nodes + 1),
            ja: values(a.ja, nja),
            jas: values(a.jas, nja),
            ihc: values(a.ihc, njas),
            cl1: values(a.cl1, njas),
            cl2: values(a.cl2, njas),
            hwva: values(a.hwva, njas),
            anglex: values(a.anglex, njas),
            cellxy: values(a.cellxy, size(a.ncellxy)),
        }
    }
}

/// Cell n (1-based) as a 0-based index.
pub fn cell(n: i32) -> usize {
    n as usize - 1
}

/// Write a vector to three values.
pub unsafe fn put3(p: *mut f64, v: [f64; 3]) {
    unsafe { values_mut(p, 3).copy_from_slice(&v) }
}

/// The first cell from n down that is active, or the bottom cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_highest_active(
    args: *const GridArgs,
    n: i32,
    ibound: *const i32,
) -> i32 {
    unsafe {
        let g = grid(&*args);
        let ibound = values(ibound, g.nodes);
        g.highest_active(cell(n), ibound) as i32 + 1
    }
}

/// The first cell below n that is saturated, or the bottom cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_highest_saturated(
    args: *const GridArgs,
    n: i32,
    sat: *const f64,
) -> i32 {
    unsafe {
        let g = grid(&*args);
        let sat = values(sat, g.nodes);
        g.highest_saturated(cell(n), sat) as i32 + 1
    }
}

/// Volume of water in cell n at head x, or of the full cell if `ix` is 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_cell_volume(args: *const GridArgs, n: i32, x: f64, ix: i32) -> f64 {
    let x = if ix != 0 { Some(x) } else { None };
    unsafe { grid(&*args).cell_volume(cell(n), x) }
}

/// Unit normal of the connection from n to m at position ipos from the
/// angle of its face.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_anglex_normal(
    args: *const GridArgs,
    n: i32,
    m: i32,
    ihc: i32,
    ipos: i32,
    normal: *mut f64,
) {
    unsafe {
        let g = grid(&*args);
        put3(normal, g.anglex_normal(cell(n), cell(m), ihc, cell(ipos)));
    }
}

/// Reduced node of each user node and user node of each reduced node.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_node_maps(
    nodesuser: i32,
    nodes: i32,
    idomain: *const i32,
    nodereduced: *mut i32,
    nodeuser: *mut i32,
) {
    unsafe {
        fill_node_maps(
            values(idomain, size(nodesuser)),
            values_mut(nodereduced, size(nodesuser)),
            values_mut(nodeuser, size(nodes)),
        );
    }
}

/// Values of each user cell from the values of each of the `nodes` cells.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dis_rs_to_user(
    nodesuser: i32,
    nodes: i32,
    nodereduced: *const i32,
    darray: *const f64,
    dinact: f64,
    dtemp: *mut f64,
) {
    let nodesuser = size(nodesuser);
    unsafe {
        to_user(
            values(nodereduced, nodesuser),
            values(darray, size(nodes)),
            dinact,
            values_mut(dtemp, nodesuser),
        );
    }
}
