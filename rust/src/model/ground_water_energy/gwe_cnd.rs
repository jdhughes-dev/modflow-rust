//! Thermal conduction and dispersion (gwe-cnd.f90).
//!
//! The conductance of each connection and the matrix and flow terms are
//! those of GWT dispersion (gwt_dsp.rs); only the tensor differs.

pub mod ffi;

use crate::model::ground_water_transport::gwt_dsp::{Dispersivity, Ellipse};
use crate::utilities::constants::{DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// Thermal conductivities of water and solids; each is empty unless its
/// flag is set.
pub struct Conduction<'a> {
    pub iktw: i32,
    pub ikts: i32,
    pub ktw: &'a [f64],
    pub kts: &'a [f64],
    pub porosity: &'a [f64],
    pub eqnsclfac: f64,
}

/// Conduction and dispersion tensor of each cell from the specific
/// discharge and the bulk thermal conductivity (calcdispellipse).
pub fn calc_cond_ellipse(
    ibdgwfsat0: &[i32],
    gwfsat: &[f64],
    spdis: &[[f64; 3]],
    p: &Dispersivity,
    c: &Conduction,
    e: &mut Ellipse,
) {
    for n in 0..e.d11.len() {
        e.d11[n] = DZERO;
        e.d22[n] = DZERO;
        e.d33[n] = DZERO;
        e.angle1[n] = DZERO;
        e.angle2[n] = DZERO;
        e.angle3[n] = DZERO;
        if ibdgwfsat0[n] == 0 {
            continue;
        }
        let qx = spdis[n][0];
        let qy = spdis[n][1];
        let qz = spdis[n][2];
        let mut q = qx * qx + qy * qy + qz * qz;
        if q > DZERO {
            q = q.sqrt();
        }
        let (mut alh, mut alv, mut ath1, mut ath2, mut atv) = (DZERO, DZERO, DZERO, DZERO, DZERO);
        if p.idisp > 0 {
            alh = p.alh[n];
            alv = p.alv[n];
            ath1 = p.ath1[n];
            ath2 = p.ath2[n];
            atv = p.atv[n];
        }
        let mut ktbulk = DZERO;
        if c.iktw > 0 {
            ktbulk += c.porosity[n] * c.ktw[n] * gwfsat[n];
        }
        if c.ikts > 0 {
            ktbulk += (DONE - c.porosity[n]) * c.kts[n];
        }
        let mut al = DZERO;
        let mut at1 = DZERO;
        let mut at2 = DZERO;
        let qpos = q > DZERO;
        if qpos {
            let qzoq = guarded_div(qz, q, qpos);
            let qzoqsquared = qzoq * qzoq;
            al = alh * (DONE - qzoqsquared) + alv * qzoqsquared;
            at1 = ath1 * (DONE - qzoqsquared) + atv * qzoqsquared;
            at2 = ath2 * (DONE - qzoqsquared) + atv * qzoqsquared;
        }
        let qsw = q * gwfsat[n] * c.eqnsclfac;
        e.d11[n] = al * qsw + ktbulk;
        e.d22[n] = at1 * qsw + ktbulk;
        e.d33[n] = at2 * qsw + ktbulk;
        if p.idisp > 0 {
            e.angle3[n] = DZERO;
            let a = if qpos {
                (-DONE).max(DONE.min(guarded_div(qz, q, qpos)))
            } else {
                DZERO
            };
            e.angle2[n] = a.asin();
            if qx != DZERO || qy != DZERO {
                e.angle1[n] = qy.atan2(qx);
            } else {
                e.angle1[n] = DZERO;
            }
        }
    }
}
