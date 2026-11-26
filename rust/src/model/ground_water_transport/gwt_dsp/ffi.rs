//! C entry points for GwtDspModule.
//!
//! # Safety
//! `grid` describes the model grid (see GridArgs). In DspArgs the cell
//! arrays hold `nodes` values (the dispersivities none unless `idisp` is
//! set, `diffc` and `thetam` none unless `idiffc` is set), `spdis` three
//! values for each cell, `normal` three and `dispcoef` one for each
//! symmetric connection, and `mask` and `isym` a value for each connection.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Dispersivity, Ellipse, MatrixAdds, calc_disp_ellipse, cq, fc};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid, size};
use crate::model::transport_model::tsp_dispersion_utils::calc_dispcoef;

#[repr(C)]
pub struct DspArgs {
    pub(crate) idisp: i32,
    pub(crate) idiffc: i32,
    pub(crate) ibdgwfsat0: *const i32,
    pub(crate) gwfsat: *const f64,
    pub(crate) spdis: *const [f64; 3],
    pub(crate) alh: *const f64,
    pub(crate) alv: *const f64,
    pub(crate) ath1: *const f64,
    pub(crate) ath2: *const f64,
    pub(crate) atv: *const f64,
    pub(crate) diffc: *const f64,
    pub(crate) thetam: *const f64,
    pub(crate) d11: *mut f64,
    pub(crate) d22: *mut f64,
    pub(crate) d33: *mut f64,
    pub(crate) angle1: *mut f64,
    pub(crate) angle2: *mut f64,
    pub(crate) angle3: *mut f64,
    pub(crate) normal: *const [f64; 3],
    pub(crate) dispcoef: *mut f64,
    pub(crate) mask: *const i32,
    pub(crate) isym: *const i32,
}

pub(crate) unsafe fn ellipse<'a>(a: &'a DspArgs, nodes: usize) -> Ellipse<'a> {
    unsafe {
        Ellipse {
            d11: values_mut(a.d11, nodes),
            d22: values_mut(a.d22, nodes),
            d33: values_mut(a.d33, nodes),
            angle1: values_mut(a.angle1, nodes),
            angle2: values_mut(a.angle2, nodes),
            angle3: values_mut(a.angle3, nodes),
        }
    }
}

/// Dispersion tensor of each cell, then, when `icoef` is set, the
/// dispersion coefficient of each connection (calcdispellipse and
/// calc_dispcoef).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_dsp_rs_ad(g: *const GridArgs, a: *const DspArgs, icoef: i32) {
    unsafe {
        let a = &*a;
        let grid = grid(&*g);
        let nodes = grid.nodes;
        let njas = grid.hwva.len();
        let nd = if a.idisp > 0 { nodes } else { 0 };
        let nc = if a.idiffc > 0 { nodes } else { 0 };
        let p = Dispersivity {
            idisp: a.idisp,
            idiffc: a.idiffc,
            alh: values(a.alh, nd),
            alv: values(a.alv, nd),
            ath1: values(a.ath1, nd),
            ath2: values(a.ath2, nd),
            atv: values(a.atv, nd),
            diffc: values(a.diffc, nc),
            thetam: values(a.thetam, nc),
        };
        let ibdgwfsat0 = values(a.ibdgwfsat0, nodes);
        let mut e = ellipse(a, nodes);
        calc_disp_ellipse(ibdgwfsat0, values(a.spdis, nodes), &p, &mut e);
        if icoef != 0 {
            calc_dispcoef(
                &grid,
                ibdgwfsat0,
                values(a.gwfsat, nodes),
                values(a.normal, njas),
                &e,
                values_mut(a.dispcoef, njas),
            );
        }
    }
}

/// Dispersion terms without XT3D; return the number of matrix additions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_dsp_rs_fc(
    g: *const GridArgs,
    a: *const DspArgs,
    ipos: *mut i32,
    value: *mut f64,
    nadd: i32,
) -> i32 {
    unsafe {
        let a = &*a;
        let grid = grid(&*g);
        let nja = grid.ja.len();
        let njas = grid.hwva.len();
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nadd)),
            value: values_mut(value, size(nadd)),
            count: 0,
        };
        fc(
            &grid,
            values(a.mask, nja),
            values(a.isym, nja),
            values(a.ibdgwfsat0, grid.nodes),
            values(a.dispcoef, njas),
            &mut adds,
        );
        adds.count as i32
    }
}

/// Dispersive flow of each connection without XT3D, added to `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_dsp_rs_cq(
    g: *const GridArgs,
    a: *const DspArgs,
    cnew: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let a = &*a;
        let grid = grid(&*g);
        let nodes = grid.nodes;
        let nja = grid.ja.len();
        let njas = grid.hwva.len();
        cq(
            &grid,
            values(a.ibdgwfsat0, nodes),
            values(a.dispcoef, njas),
            values(cnew, nodes),
            values_mut(flowja, nja),
        );
    }
}
