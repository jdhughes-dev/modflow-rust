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

use super::{Grid, GridFile, fill_node_maps, to_user, write_grid_file};
use crate::model::discretization::{dis, dis2d, disu, disv, disv1d, disv2d};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::utilities::constants::{DIS, DIS2D, DISU, DISV, DISV1D, DISV2D};
use crate::utilities::input_output::ffi::write_and_close;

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

/// The values a discretization writes to its binary grid file; each array
/// is given with its number of values (null and 0 when the grid has none).
#[repr(C)]
pub struct GrbArgs {
    nodesuser: i32,
    nodes: i32,
    nlay: i32,
    nrow: i32,
    ncol: i32,
    ncpl: i32,
    nvert: i32,
    nja: i32,
    xorigin: f64,
    yorigin: f64,
    angrot: f64,
    delr: *const f64,
    ndelr: i32,
    delc: *const f64,
    ndelc: i32,
    top: *const f64,
    ntop: i32,
    bot: *const f64,
    nbot: i32,
    vertices: *const f64,
    nvertices: i32,
    cellxy: *const f64,
    ncellxy: i32,
    iausr: *const i32,
    niausr: i32,
    jausr: *const i32,
    njausr: i32,
    idomain: *const i32,
    nidomain: i32,
    iavert: *const i32,
    niavert: i32,
    javert: *const i32,
    njavert: i32,
}

/// Write the binary grid file of a `distype` grid to the file Rust holds for
/// unit `iu`, then close it. `icelltype` holds `nodesuser` values and `crs`
/// `ncrs` bytes, `ncrs` being negative when no CRS was given. 0 when the
/// file was written, 1 when a write failed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn grb_rs_write(
    distype: i32,
    iu: i32,
    a: &GrbArgs,
    icelltype: *const i32,
    crs: *const u8,
    ncrs: i32,
) -> i32 {
    let n = |k: i32| k.max(0) as usize;
    let g = unsafe {
        GridFile {
            nodesuser: a.nodesuser,
            nodes: a.nodes,
            nlay: a.nlay,
            nrow: a.nrow,
            ncol: a.ncol,
            ncpl: a.ncpl,
            nvert: a.nvert,
            nja: a.nja,
            xorigin: a.xorigin,
            yorigin: a.yorigin,
            angrot: a.angrot,
            delr: values(a.delr, n(a.ndelr)),
            delc: values(a.delc, n(a.ndelc)),
            top: values(a.top, n(a.ntop)),
            bot: values(a.bot, n(a.nbot)),
            vertices: values(a.vertices, n(a.nvertices)),
            cellxy: values(a.cellxy, n(a.ncellxy)),
            iausr: values(a.iausr, n(a.niausr)),
            jausr: values(a.jausr, n(a.njausr)),
            idomain: values(a.idomain, n(a.nidomain)),
            icelltype: values(icelltype, n(a.nodesuser)),
            iavert: values(a.iavert, n(a.niavert)),
            javert: values(a.javert, n(a.njavert)),
            crs: (ncrs >= 0).then(|| values(crs, n(ncrs))),
        }
    };
    let (name, vars) = match distype {
        DIS => ("DIS", dis::grid_file_vars(&g)),
        DISV => ("DISV", disv::grid_file_vars(&g)),
        DISU => ("DISU", disu::grid_file_vars(&g)),
        DIS2D => ("DIS2D", dis2d::grid_file_vars(&g)),
        DISV1D => ("DISV1D", disv1d::grid_file_vars(&g)),
        DISV2D => ("DISV2D", disv2d::grid_file_vars(&g)),
        _ => return 1,
    };
    write_and_close(iu, |w| write_grid_file(w, name, &g, vars))
}
