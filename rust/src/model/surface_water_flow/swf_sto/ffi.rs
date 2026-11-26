//! C entry points for SwfStoModule.
//!
//! # Safety
//! `g` describes the model grid (see GridArgs). In StoArgs the cell arrays
//! hold `nodes` values (`length` and `width` none for a 2D grid) and `cxs`
//! the cross sections (see CxsArgs). The matrix buffers hold `nadd` values,
//! at least the number of cells.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::Sto;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid, size};
use crate::model::surface_water_flow::swf_cxs::ffi::{CxsArgs, cxs};
use crate::model::surface_water_flow::swf_dfw::MatrixAdds;

#[repr(C)]
pub struct StoArgs {
    delt: f64,
    ibound: *const i32,
    length: *const f64,
    width: *const f64,
    idcxs: *const i32,
    cxs: CxsArgs,
}

unsafe fn sto<'a>(g: &'a GridArgs, a: &'a StoArgs) -> Sto<'a> {
    unsafe {
        let grid = grid(g);
        let n = grid.nodes;
        let n1d = if a.length.is_null() { 0 } else { n };
        Sto {
            ibound: values(a.ibound, n),
            ia: grid.ia,
            bot: grid.bot,
            area: grid.area,
            length: values(a.length, n1d),
            width: values(a.width, n1d),
            idcxs: values(a.idcxs, n),
            delt: a.delt,
            cxs: cxs(&a.cxs),
        }
    }
}

/// Storage terms; returns the number of matrix additions (see `Sto::fill`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn swf_sto_rs_fc(
    g: *const GridArgs,
    a: *const StoArgs,
    stage_old: *const f64,
    stage_new: *const f64,
    rhs: *mut f64,
    ipos: *mut i32,
    val: *mut f64,
    nadd: i32,
) -> i32 {
    unsafe {
        let s = sto(&*g, &*a);
        let n = s.ibound.len();
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nadd)),
            value: values_mut(val, size(nadd)),
            count: 0,
        };
        s.fill(
            values(stage_old, n),
            values(stage_new, n),
            values_mut(rhs, n),
            &mut adds,
        );
        adds.count as i32
    }
}

/// Storage rates; see `Sto::cq`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn swf_sto_rs_cq(
    g: *const GridArgs,
    a: *const StoArgs,
    stage_new: *const f64,
    stage_old: *const f64,
    qsto: *mut f64,
    flowja: *mut f64,
) {
    unsafe {
        let gr = grid(&*g);
        let nja = gr.ja.len();
        let s = sto(&*g, &*a);
        let n = s.ibound.len();
        s.cq(
            values(stage_new, n),
            values(stage_old, n),
            values_mut(qsto, n),
            values_mut(flowja, nja),
        );
    }
}
