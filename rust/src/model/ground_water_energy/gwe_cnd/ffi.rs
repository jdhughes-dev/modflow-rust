//! C entry points for GweCndModule.
//!
//! # Safety
//! `grid` and DspArgs are as for gwt_dsp_rs_ad, with every dispersivity
//! holding `nodes` values; CndArgs holds `nodes` values in each array whose
//! flag is set. The matrix and flow terms use gwt_dsp_rs_fc and
//! gwt_dsp_rs_cq.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Conduction, calc_cond_ellipse};
use crate::model::ground_water_transport::gwt_dsp::Dispersivity;
use crate::model::ground_water_transport::gwt_dsp::ffi::{DspArgs, ellipse};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid};
use crate::model::transport_model::tsp_dispersion_utils::calc_dispcoef;

#[repr(C)]
pub struct CndArgs {
    iktw: i32,
    ikts: i32,
    eqnsclfac: f64,
    ktw: *const f64,
    kts: *const f64,
    porosity: *const f64,
}

/// Conduction and dispersion tensor of each cell, then, when `icoef` is
/// set, the coefficient of each connection (calcdispellipse and
/// calc_dispcoef). The coefficient takes the saturation of each cell as 1
/// when it is wet and 0 when it is dry.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwe_cnd_rs_ad(
    g: *const GridArgs,
    a: *const DspArgs,
    c: *const CndArgs,
    icoef: i32,
) {
    unsafe {
        let a = &*a;
        let c = &*c;
        let grid = grid(&*g);
        let nodes = grid.nodes;
        let njas = grid.hwva.len();
        let nd = if a.idisp > 0 { nodes } else { 0 };
        let p = Dispersivity {
            idisp: a.idisp,
            idiffc: 0,
            alh: values(a.alh, nd),
            alv: values(a.alv, nd),
            ath1: values(a.ath1, nd),
            ath2: values(a.ath2, nd),
            atv: values(a.atv, nd),
            diffc: &[],
            thetam: &[],
        };
        let cond = Conduction {
            iktw: c.iktw,
            ikts: c.ikts,
            ktw: values(c.ktw, if c.iktw > 0 { nodes } else { 0 }),
            kts: values(c.kts, if c.ikts > 0 { nodes } else { 0 }),
            porosity: values(c.porosity, nodes),
            eqnsclfac: c.eqnsclfac,
        };
        let ibdgwfsat0 = values(a.ibdgwfsat0, nodes);
        let gwfsat = values(a.gwfsat, nodes);
        let mut e = ellipse(a, nodes);
        calc_cond_ellipse(
            ibdgwfsat0,
            gwfsat,
            values(a.spdis, nodes),
            &p,
            &cond,
            &mut e,
        );
        if icoef != 0 {
            let wet: Vec<f64> = ibdgwfsat0.iter().map(|&i| i as f64).collect();
            calc_dispcoef(
                &grid,
                ibdgwfsat0,
                &wet,
                values(a.normal, njas),
                &e,
                values_mut(a.dispcoef, njas),
            );
        }
    }
}
