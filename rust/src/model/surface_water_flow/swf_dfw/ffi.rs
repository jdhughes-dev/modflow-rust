//! C entry points for SwfDfwModule.
//!
//! # Safety
//! `g` describes the model grid (see GridArgs). In DfwArgs the cell arrays
//! hold `nodes` values (`width` none for a 2D grid, `grad_dhds_mag` none
//! for a 1D grid), `isym` and `mask` a value for each connection, and
//! `cxs` the cross sections (see CxsArgs). The matrix buffers hold `nadd`
//! values, at least twice the number of connections. NormalsArgs holds a
//! value for each connection position.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Dfw, Edges, MatrixAdds, NurResult, calc_dhdsja, nur};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid, size};
use crate::model::model_utilities::vector_interpolation::{Normals, vector_interpolation_2d};
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};

#[repr(C)]
pub struct DfwArgs {
    is2d: i32,
    icentral: i32,
    iswrcond: i32,
    unitconv: f64,
    isym: *const i32,
    mask: *const i32,
    width: *const f64,
    manningsn: *const f64,
    idcxs: *const i32,
    grad_dhds_mag: *const f64,
    cxs: CxsArgs,
}

unsafe fn dfw<'a>(g: &'a GridArgs, a: &'a DfwArgs) -> Dfw<'a> {
    unsafe {
        let grid = grid(g);
        let n = grid.nodes;
        let nja = grid.ja.len();
        let nwidth = if a.width.is_null() { 0 } else { n };
        let ngrad = if a.is2d == 0 { 0 } else { n };
        Dfw {
            isym: values(a.isym, nja),
            mask: values(a.mask, nja),
            width: values(a.width, nwidth),
            is2d: a.is2d,
            icentral: a.icentral,
            iswrcond: a.iswrcond,
            unitconv: a.unitconv,
            manningsn: values(a.manningsn, n),
            idcxs: values(a.idcxs, n),
            grad_dhds_mag: values(a.grad_dhds_mag, ngrad),
            cxs: cxs(&a.cxs),
            grid,
        }
    }
}

/// Connection lengths and normals, a value for each position.
#[repr(C)]
pub struct NormalsArgs {
    conlen: *const f64,
    xnormal: *const f64,
    ynormal: *const f64,
}

unsafe fn normals(a: &NormalsArgs, nja: usize) -> Normals<'_> {
    unsafe {
        Normals {
            conlen: values(a.conlen, nja),
            xnormal: values(a.xnormal, nja),
            ynormal: values(a.ynormal, nja),
        }
    }
}

/// Stage gradient of each symmetric connection (see `calc_dhdsja`) and its
/// magnitude at each cell center (see `vector_interpolation_2d`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_dfw_rs_dhds(
    g: *const GridArgs,
    na: *const NormalsArgs,
    hnew: *const f64,
    dhdsja: *mut f64,
    grad_dhds_mag: *mut f64,
) {
    unsafe {
        let grid = grid(&*g);
        let hnew = values(hnew, grid.nodes);
        let dhdsja = values_mut(dhdsja, grid.cl1.len());
        calc_dhdsja(&grid, hnew, dhdsja);
        let normals = normals(&*na, grid.ja.len());
        vector_interpolation_2d(
            &grid,
            &normals,
            dhdsja,
            values_mut(grad_dhds_mag, grid.nodes),
        );
    }
}

/// Edge flows and the velocity output; `propsedge` holds 5 values for each
/// of the `nedges` edges, `vcomp` 3 for each cell.
#[repr(C)]
pub struct VelocityArgs {
    nedges: i32,
    nodedge: *const i32,
    propsedge: *const f64,
    vcomp: *mut f64,
    vmag: *mut f64,
}

/// Velocity at each cell center; see `Dfw::calc_velocity`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_dfw_rs_velocity(
    g: *const GridArgs,
    a: *const DfwArgs,
    na: *const NormalsArgs,
    va: *const VelocityArgs,
    hnew: *const f64,
    flowja: *const f64,
) {
    unsafe {
        let d = dfw(&*g, &*a);
        let v = &*va;
        let n = d.grid.nodes;
        let nja = d.grid.ja.len();
        let ne = size(v.nedges);
        let edges = Edges {
            nodedge: values(v.nodedge, ne),
            propsedge: values(v.propsedge as *const [f64; 5], ne),
        };
        d.calc_velocity(
            values(hnew, n),
            values(flowja, nja),
            &normals(&*na, nja),
            &edges,
            values_mut(v.vcomp as *mut [f64; 3], n),
            values_mut(v.vmag, n),
        );
    }
}

/// Newton-Raphson under-relaxation; see `nur`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn swf_dfw_rs_nur(
    nodes: i32,
    ibound: *const i32,
    icelltype: *const i32,
    bot: *const f64,
    x: *mut f64,
    xtemp: *const f64,
    dx: *mut f64,
    inewtonur: *mut i32,
    dxmax: *mut f64,
    locmax: *mut i32,
) {
    unsafe {
        let n = size(nodes);
        let mut r = NurResult {
            inewtonur: *inewtonur,
            dxmax: *dxmax,
            locmax: *locmax,
        };
        nur(
            values(ibound, n),
            values(icelltype, n),
            values(bot, n),
            values_mut(x, n),
            values(xtemp, n),
            values_mut(dx, n),
            &mut r,
        );
        *inewtonur = r.inewtonur;
        *dxmax = r.dxmax;
        *locmax = r.locmax;
    }
}

/// Newton-Raphson terms; returns the number of matrix additions (see
/// `Dfw::fill`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_dfw_rs_fc(
    g: *const GridArgs,
    a: *const DfwArgs,
    stage: *const f64,
    rhs: *mut f64,
    ipos: *mut i32,
    val: *mut f64,
    nadd: i32,
) -> i32 {
    unsafe {
        let d = dfw(&*g, &*a);
        let n = d.grid.nodes;
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nadd)),
            value: values_mut(val, size(nadd)),
            count: 0,
        };
        d.fill(values(stage, n), values_mut(rhs, n), &mut adds);
        adds.count as i32
    }
}

/// Flow of each connection; see `Dfw::cq`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_dfw_rs_cq(
    g: *const GridArgs,
    a: *const DfwArgs,
    stage: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let d = dfw(&*g, &*a);
        let n = d.grid.nodes;
        d.cq(values(stage, n), values_mut(flowja, d.grid.ja.len()));
    }
}
