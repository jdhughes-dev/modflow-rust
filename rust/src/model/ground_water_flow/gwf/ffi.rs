//! C entry points for the order of the stages of a GWF model.
//!
//! # Safety
//! `bnd_inewton` and `bnd` hold `p.nbnd` values. The arrays of
//! [`GwfFcArgs`] hold the sizes it gives, and `sto` and `csub` are null or
//! point to the stage arguments. The pointers of [`BndCfArgs`] are those
//! the package's cf entry point takes.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    BND_CF, BND_FC, BND_FN, BUY_CF, BUY_CF_BND, BUY_FC, BUY_FN, CSUB_CHECK, CSUB_FC, CSUB_FN,
    GNC_FC, GNC_FN, GwfPackages, NPF_CF, NPF_CF_MSG, NPF_FC, NPF_FN, STO_FC, STO_FN, Stage,
    cf_stages, fc_stages, next_stage,
};
use crate::exchange::ghost_node::ffi::{GncStageArgs, run_stage as run_gnc};
use crate::model::ground_water_flow::gwf_buy::ffi::{
    BuyBndCfArgs, BuyCfArgs, BuyStageArgs, run_bnd_cf_stage as run_buy_bnd_cf,
    run_cf_stage as run_buy_cf, run_stage as run_buy,
};
use crate::model::ground_water_flow::gwf_csub::ffi::{CsubStageArgs, run_stage as run_csub};
use crate::model::ground_water_flow::gwf_drn::ffi::{gwf_drn_cf, gwf_drn_fn};
use crate::model::ground_water_flow::gwf_evt::ffi::{EvtArgs, gwf_evt_cf};
use crate::model::ground_water_flow::gwf_ghb::ffi::gwf_ghb_cf;
use crate::model::ground_water_flow::gwf_npf::ffi::{
    NpfCf, NpfCfArgs, NpfStageArgs, run_cf_stage as run_npf_cf, run_stage as run_npf,
};
use crate::model::ground_water_flow::gwf_rch::ffi::gwf_rch_cf;
use crate::model::ground_water_flow::gwf_riv::ffi::gwf_riv_cf;
use crate::model::ground_water_flow::gwf_sto::ffi::{StoStageArgs, run_stage as run_sto};
use crate::model::ground_water_flow::gwf_wel::ffi::{WellArgs, gwf_wel_cf, gwf_wel_fn};
use crate::model::model_utilities::boundary_package::assemble_diagonal;
use crate::model::model_utilities::boundary_package::ffi::{
    BndFcArgs, BoundaryArgs, run_fc_stage, values, values_mut,
};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, dis_rs_highest_active};

// Boundary packages whose cf stage Rust runs (BndCfArgs.kind)
const CF_FORTRAN: i32 = 0;
const CF_GHB: i32 = 1;
const CF_RIV: i32 = 2;
const CF_DRN: i32 = 3;
const CF_WEL: i32 = 4;
const CF_RCH: i32 = 5;
const CF_EVT: i32 = 6;

/// The arguments of a boundary package's calculate-coefficients stage run
/// from Rust: the package kind (`CF_FORTRAN` when the Fortran runs the
/// stage), the boundary arguments, the package's arrays (the conductance;
/// the GHB head, RIV stage, or DRN elevation; the RIV bottom), the DRN
/// options, the WEL arguments, the terms to fill, and for RCH and EVT the
/// grid, the cells on top of each boundary (null for fixed cells), the
/// recharge rates and cell areas (RCH), and the EVT arguments.
#[repr(C)]
pub struct BndCfArgs {
    kind: i32,
    args: BoundaryArgs,
    cond: *const f64,
    head: *const f64,
    rbot: *const f64,
    iauxddrncol: i32,
    icubic_scaling: i32,
    wel: *const WellArgs,
    hcof: *mut f64,
    rhs: *mut f64,
    grid: GridArgs,
    nodesontop: *const i32,
    recharge: *const f64,
    area: *const f64,
    evt: *const EvtArgs,
}

/// Run a boundary package's calculate-coefficients stage; false when the
/// Fortran runs it.
unsafe fn run_bnd_cf(b: &BndCfArgs) -> bool {
    unsafe {
        match b.kind {
            CF_GHB => gwf_ghb_cf(&b.args, b.cond, b.head, b.hcof, b.rhs),
            CF_RIV => gwf_riv_cf(&b.args, b.cond, b.head, b.rbot, b.hcof, b.rhs),
            CF_DRN => gwf_drn_cf(
                &b.args,
                b.iauxddrncol,
                b.icubic_scaling,
                b.cond,
                b.head,
                b.hcof,
                b.rhs,
            ),
            CF_WEL => gwf_wel_cf(&b.args, b.wel, b.hcof, b.rhs),
            CF_RCH => {
                move_to_highest_active(b);
                gwf_rch_cf(&b.args, b.nodesontop, b.recharge, b.area, b.hcof, b.rhs);
            }
            CF_EVT => {
                move_to_highest_active(b);
                gwf_evt_cf(&b.args, b.evt, b.nodesontop, b.hcof, b.rhs);
            }
            _ => return false,
        }
    }
    b.kind != CF_FORTRAN
}

/// Apply each RCH or EVT boundary to the highest active cell below the
/// cell it was given for, unless the cells are fixed (rch_cf, evt_cf).
unsafe fn move_to_highest_active(b: &BndCfArgs) {
    if b.nodesontop.is_null() {
        return;
    }
    let nb = b.args.nbound.max(0) as usize;
    unsafe {
        let top = values(b.nodesontop, nb);
        let nodelist = values_mut(b.args.nodelist as *mut i32, nb);
        let ibound = values(b.args.ibound, b.args.nodes.max(0) as usize);
        for i in 0..nb {
            let mut node = top[i];
            if node <= 0 {
                continue;
            }
            if ibound[node as usize - 1] == 0 {
                node = dis_rs_highest_active(&b.grid, node, b.args.ibound);
            }
            nodelist[i] = node;
        }
    }
}

/// Run a boundary package's Newton-Raphson stage, adding its terms to the
/// model right-hand side and the matrix values; false when the Fortran runs
/// it. GHB and RIV have no Newton-Raphson terms, and DRN only with a
/// drainage depth (drn_fn, wel_fn).
unsafe fn run_bnd_fn(
    b: &BndCfArgs,
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) -> bool {
    let nb = b.args.nbound.max(0) as usize;
    let mut terms = vec![0.0; nb];
    unsafe {
        match b.kind {
            CF_GHB | CF_RIV => return true,
            CF_DRN => {
                if b.iauxddrncol == 0 {
                    return true;
                }
                gwf_drn_fn(
                    &b.args,
                    b.iauxddrncol,
                    b.icubic_scaling,
                    b.cond,
                    b.head,
                    rhs.as_mut_ptr(),
                    terms.as_mut_ptr(),
                );
            }
            CF_WEL => gwf_wel_fn(&b.args, b.wel, b.rhs, rhs.as_mut_ptr(), terms.as_mut_ptr()),
            _ => return false,
        }
        assemble_diagonal(values(b.args.nodelist, nb), &terms, ia, idxglo, amat);
    }
    true
}

/// Run the calculate-coefficients stages of a GWF model from position
/// `next` (0-based) that Rust runs, given the cf arguments of each boundary
/// package (`p.nbnd`), of BUY (or null), and of the BUY terms of each
/// boundary package (or null) with the model heads `hnew`, and of NPF (or
/// null) for outer iteration `kiter`, and write the next one the Fortran runs to `code`
/// and `ip`; returns 1, or 0 when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_cf_next(
    p: &GwfPackages,
    bnd: *const BndCfArgs,
    buy: *const BuyCfArgs,
    buybnd: *const BuyBndCfArgs,
    npf: *const NpfCfArgs,
    kiter: i32,
    hnew: *const f64,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    unsafe {
        let stages = cf_stages(p);
        let bnd = values(bnd, p.nbnd.max(0) as usize);
        let mut k = (*next).max(0) as usize;
        let found = next_stage(&stages, &mut k, |s| {
            if s.code == NPF_CF && !npf.is_null() {
                match run_npf_cf(&*npf, kiter) {
                    NpfCf::Fortran => return Some(s),
                    NpfCf::Done => return None,
                    NpfCf::Messages => {
                        return Some(Stage {
                            code: NPF_CF_MSG,
                            ip: 0,
                        });
                    }
                }
            }
            if s.code == BND_CF && !bnd.is_empty() && run_bnd_cf(&bnd[s.ip as usize - 1]) {
                return None;
            }
            if s.code == BUY_CF && !buy.is_null() {
                run_buy_cf(&*buy);
                return None;
            }
            if s.code == BUY_CF_BND && !buybnd.is_null() {
                run_buy_bnd_cf(&*buybnd.add(s.ip as usize - 1), hnew);
                return None;
            }
            Some(s)
        });
        *next = k as i32;
        put_stage(found, code, ip)
    }
}

/// Write a stage's code and package number; 1, or 0 when there is none.
fn put_stage(found: Option<Stage>, code: &mut i32, ip: &mut i32) -> i32 {
    match found {
        Some(s) => {
            *code = s.code;
            *ip = s.ip;
            1
        }
        None => 0,
    }
}

/// The arrays of a GWF model the stages run from Rust use: the previous and
/// current heads and the right-hand side (`nodes`), the row pointers
/// (`nodes + 1`) and solution positions (`nja`) of its connections, the
/// matrix values (`namat`), the STO and CSUB stage arguments, or null when
/// the Fortran runs the stage, and the fill-coefficients and
/// calculate-coefficients arguments of each boundary package (`p.nbnd`),
/// the latter for its Newton-Raphson terms, and the BUY, NPF, and GNC
/// stage arguments, or null.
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
    bnd_cf: *const BndCfArgs,
    buy: *const BuyStageArgs,
    npf: *const NpfStageArgs,
    gnc: *const GncStageArgs,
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
        let bnd_cf = values(a.bnd_cf, p.nbnd.max(0) as usize);
        let mut k = (*next).max(0) as usize;
        let found = next_stage(&stages, &mut k, |s| {
            if (s.code == STO_FC || s.code == STO_FN) && !a.sto.is_null() {
                if run_sto(&*a.sto, s.code == STO_FN, hold, hnew, rhs, ia, idxglo, amat) {
                    return None;
                }
            } else if s.code == BND_FC && !bnd.is_empty() {
                if run_fc_stage(&bnd[s.ip as usize - 1], ia, idxglo, rhs, amat) {
                    return None;
                }
            } else if (s.code == NPF_FC || s.code == NPF_FN) && !a.npf.is_null() {
                if run_npf(
                    &*a.npf,
                    s.code == NPF_FN,
                    hnew.as_ptr(),
                    rhs.as_mut_ptr(),
                    idxglo.as_ptr(),
                    amat.len() as i32,
                    amat.as_mut_ptr(),
                ) {
                    return None;
                }
            } else if (s.code == GNC_FC || s.code == GNC_FN) && !a.gnc.is_null() {
                if run_gnc(&*a.gnc, s.code == GNC_FN, amat) {
                    return None;
                }
            } else if (s.code == BUY_FC || s.code == BUY_FN) && !a.buy.is_null() {
                run_buy(&*a.buy, s.code == BUY_FN, hnew, rhs, idxglo, amat);
                return None;
            } else if s.code == BND_FN && !bnd_cf.is_empty() {
                if run_bnd_fn(&bnd_cf[s.ip as usize - 1], ia, idxglo, rhs, amat) {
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
        put_stage(found, code, ip)
    }
}
