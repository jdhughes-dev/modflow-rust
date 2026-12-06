//! C entry points for the order of the stages of a GWF model.
//!
//! # Safety
//! `bnd_inewton` holds `p.nbnd` values, and `code` and `ip` `maxstage`.
//! The arrays of [`GwfFcArgs`] hold the sizes it gives, and `sto` is null
//! or points to the STO stage arguments.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    BND_FC, CSUB_CHECK, CSUB_FC, CSUB_FN, GwfPackages, STO_FC, STO_FN, Stage, cf_stages, fc_next,
    fc_stages,
};
use crate::model::ground_water_flow::gwf_csub::ffi::{CsubStageArgs, run_stage as run_csub};
use crate::model::ground_water_flow::gwf_sto::ffi::{StoStageArgs, run_stage as run_sto};
use crate::model::model_utilities::boundary_package::ffi::{
    BndFcArgs, run_fc_stage, values, values_mut,
};

/// Write each stage's code and package number; returns the number of
/// stages, or -1 when there are more than `maxstage`.
unsafe fn put(stages: &[Stage], maxstage: i32, code: *mut i32, ip: *mut i32) -> i32 {
    let n = stages.len();
    if n > maxstage.max(0) as usize {
        return -1;
    }
    let (code, ip) = unsafe { (values_mut(code, n), values_mut(ip, n)) };
    for (i, s) in stages.iter().enumerate() {
        code[i] = s.code;
        ip[i] = s.ip;
    }
    n as i32
}

/// The calculate-coefficients stages of a GWF model (gwf_cf).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_cf_stages(
    p: &GwfPackages,
    maxstage: i32,
    code: *mut i32,
    ip: *mut i32,
) -> i32 {
    unsafe { put(&cf_stages(p), maxstage, code, ip) }
}

/// The arrays of a GWF model the stages run from Rust use: the previous and
/// current heads and the right-hand side (`nodes`), the row pointers
/// (`nodes + 1`) and solution positions (`nja`) of its connections, the
/// matrix values (`namat`), the STO and CSUB stage arguments, or null when
/// the Fortran runs the stage, and the fill-coefficients arguments of each
/// boundary package (`p.nbnd`).
#[repr(C)]
pub struct GwfFcArgs {
    nodes: i32,
    nja: i32,
    namat: i32,
    xold: *const f64,
    x: *const f64,
    rhs: *mut f64,
    ia: *const i32,
    idxglo: *const i32,
    amat: *mut f64,
    sto: *const StoStageArgs,
    csub: *const CsubStageArgs,
    bnd: *const BndFcArgs,
}

/// Run the fill-coefficients stages of a GWF model from position `next`
/// (0-based) that Rust runs, and write the next one the Fortran runs to
/// `code` and `ip`; returns 1, or 0 when no stage is left.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_rs_fc_next(
    p: &GwfPackages,
    inwtflag: i32,
    bnd_inewton: *const i32,
    a: &GwfFcArgs,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    unsafe {
        let newton = values(bnd_inewton, p.nbnd.max(0) as usize);
        let stages = fc_stages(p, inwtflag, newton);
        let n = a.nodes.max(0) as usize;
        let hold = values(a.xold, n);
        let hnew = values(a.x, n);
        let rhs = values_mut(a.rhs, n);
        let ia = values(a.ia, n + 1);
        let idxglo = values(a.idxglo, a.nja.max(0) as usize);
        let amat = values_mut(a.amat, a.namat.max(0) as usize);
        let bnd = values(a.bnd, p.nbnd.max(0) as usize);
        let mut k = (*next).max(0) as usize;
        let found = fc_next(&stages, &mut k, |s| {
            if (s.code == STO_FC || s.code == STO_FN) && !a.sto.is_null() {
                if run_sto(&*a.sto, s.code == STO_FN, hold, hnew, rhs, ia, idxglo, amat) {
                    return None;
                }
            } else if s.code == BND_FC && !bnd.is_empty() {
                if run_fc_stage(&bnd[s.ip as usize - 1], ia, idxglo, rhs, amat) {
                    return None;
                }
            } else if (s.code == CSUB_FC || s.code == CSUB_FN) && !a.csub.is_null() {
                run_csub(&*a.csub, s.code == CSUB_FN, hold, hnew, idxglo, rhs, amat);
                if s.code == CSUB_FC {
                    return Some(Stage {
                        code: CSUB_CHECK,
                        ip: 0,
                    });
                }
                return None;
            }
            Some(s)
        });
        *next = k as i32;
        match found {
            Some(s) => {
                *code = s.code;
                *ip = s.ip;
                1
            }
            None => 0,
        }
    }
}
