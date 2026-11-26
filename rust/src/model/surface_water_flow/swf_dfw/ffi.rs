//! C entry points for SwfDfwModule.
//!
//! # Safety
//! `g` describes the model grid (see GridArgs). In DfwArgs the cell arrays
//! hold `nodes` values (`width` none for a 2D grid, `grad_dhds_mag` none
//! for a 1D grid), `isym` and `mask` a value for each connection, and
//! `cxs` the cross sections (see CxsArgs). The matrix buffers hold `nadd`
//! values, at least twice the number of connections.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Dfw, MatrixAdds, calc_dhdsja};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, cell, grid, size};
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

/// Stage gradient of each symmetric connection; see `calc_dhdsja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_dfw_rs_dhdsja(g: *const GridArgs, hnew: *const f64, dhdsja: *mut f64) {
    unsafe {
        let grid = grid(&*g);
        let hnew = values(hnew, grid.nodes);
        let dhdsja = values_mut(dhdsja, grid.cl1.len());
        calc_dhdsja(&grid, hnew, dhdsja);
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

/// Mean flow area of cells n and m (1-based) through connection `ipos`;
/// see `Dfw::flow_area_nm`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn swf_dfw_rs_flow_area_nm(
    g: *const GridArgs,
    a: *const DfwArgs,
    n: i32,
    m: i32,
    stage_n: f64,
    stage_m: f64,
    cln: f64,
    clm: f64,
    ipos: i32,
) -> f64 {
    unsafe {
        let d = dfw(&*g, &*a);
        d.flow_area_nm(cell(n), cell(m), stage_n, stage_m, cln, clm, cell(ipos))
    }
}
