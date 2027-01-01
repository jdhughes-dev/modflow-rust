//! C entry points for the stages of a GWF model.
//!
//! A [`GwfModel`] holds the arguments of the stages Rust runs, which the
//! Fortran gives it at the start of each time step (`gwf_rs_set`), and the
//! cursors run the stages from it.
//!
//! # Safety
//! The arrays the stage arguments point to stay where they are between
//! `gwf_rs_set` calls. The arrays of [`GwfMatrixArgs`] hold the sizes it
//! gives.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    BND_BD, BND_BUDOBJ, BND_CF, BND_CK, BND_CK_MSG, BND_CQ, BND_FC, BND_FN, BND_RP, BND_RP_LOG,
    BND_RP_OBS, BUDGET_FINALIZE, BUDGET_RESET, BUY_CF, BUY_CF_BND, BUY_CQ, BUY_FC, BUY_FN, BUY_RP,
    CSUB_BD, CSUB_CHECK, CSUB_CQ, CSUB_FC, CSUB_FN, CSUB_RP, CSUB_RP_OBS, FLOWJA_DIAGSUM,
    FLOWJA_ZERO, GNC_CQ, GNC_FC, GNC_FN, GwfPackages, HFB_CQ, HFB_FC, HFB_RP, MVR_FC, MVR_RP,
    NPF_CF, NPF_CF_MSG, NPF_CQ, NPF_FC, NPF_FN, NPF_RP, OC_RP, STEADY_CHECK, STO_BD, STO_CQ,
    STO_FC, STO_FN, STO_RP, Stage, TIMES_PRINT, VSC_RP, ad_stages, advance_heads, bd_stages,
    cf_stages, cq_stages, fc_stages, next_stage, ot_stages, rp_stages,
};
use crate::exchange::ghost_node::ffi::{
    GncObjectArgs, GncStageArgs, run_cq_stage as run_gnc_cq, run_stage as run_gnc,
    stage_args_from_store as gnc_from_store,
};
use crate::model::ground_water_flow::gwf_buy::ffi::{
    BuyBndCfArgs, BuyCfArgs, BuyObjectArgs, BuyStageArgs, cf_args_from_store as buy_cf_from_store,
    run_bnd_cf_stage as run_buy_bnd_cf, run_cf_stage as run_buy_cf, run_cq_stage as run_buy_cq,
    run_stage as run_buy, stage_args_from_store as buy_from_store,
};
use crate::model::ground_water_flow::gwf_chd::{ChdRates, calc_rate as calc_chd_rate};
use crate::model::ground_water_flow::gwf_csub::ffi::{
    CsubStageArgs, run_bd_stage as run_csub_bd, run_cq_stage as run_csub_cq, run_stage as run_csub,
};
use crate::model::ground_water_flow::gwf_drn::Drains;
use crate::model::ground_water_flow::gwf_drn::ffi::{drn_qformvr, gwf_drn_cf, gwf_drn_fn};
use crate::model::ground_water_flow::gwf_evt::ffi::{EvtArgs, gwf_evt_cf};
use crate::model::ground_water_flow::gwf_evt::pxdp_valid;
use crate::model::ground_water_flow::gwf_ghb::ffi::gwf_ghb_cf;
use crate::model::ground_water_flow::gwf_hfb::ffi::{
    HfbStageArgs, run_cq_stage as run_hfb_cq, run_fc_stage as run_hfb_fc,
    stage_args_from_store as hfb_from_store, xt3d_barriers as hfb_xt3d_barriers,
};
use crate::model::ground_water_flow::gwf_hfb::{
    Barriers as HfbBarriers, Grid as HfbGrid, condsat_modify as hfb_condsat_modify,
    condsat_reset as hfb_condsat_reset, locate as hfb_locate,
};
use crate::model::ground_water_flow::gwf_lak::ffi::{
    LakArgs, LakStageArrays, run_cf_stage as run_lak_cf, run_cq_solve as run_lak_cq_solve,
    run_cq_terms as run_lak_cq_terms, run_fc_stage as run_lak_fc, run_fn_stage as run_lak_fn,
};
use crate::model::ground_water_flow::gwf_lak::{
    PeriodRow as LakPeriodRow, Term as LakTerm, check_valid as lak_check_valid,
    period_table as lak_period_table,
};
use crate::model::ground_water_flow::gwf_maw::ffi::{
    MawArgs, MawMover, run_cf_stage as run_maw_cf, run_cq_terms as run_maw_cq_terms,
    run_fc_stage as run_maw_fc, run_fn_stage as run_maw_fn,
};
use crate::model::ground_water_flow::gwf_mvr::GwfMvr;
use crate::model::ground_water_flow::gwf_npf::ffi::{
    NpfCf, NpfCfArgs, NpfObjectArgs, NpfStageArgs, run_cf_stage as run_npf_cf,
    run_cq_stage as run_npf_cq, run_stage as run_npf, stage_args_from_store as npf_from_store,
};
use crate::model::ground_water_flow::gwf_rch::ffi::gwf_rch_cf;
use crate::model::ground_water_flow::gwf_riv::ffi::gwf_riv_cf;
use crate::model::ground_water_flow::gwf_sfr::ffi::{
    SfrArgs, SfrStageArrays, run_cf_stage as run_sfr_cf, run_cq_terms as run_sfr_cq_terms,
    run_fc_solve as run_sfr_fc_solve, run_fn_stage as run_sfr_fn,
};
use crate::model::ground_water_flow::gwf_sto::ffi::{
    StoObjectArgs, StoStageArgs, run_bd_stage as run_sto_bd, run_cq_stage as run_sto_cq,
    run_stage as run_sto, stage_args_from_store as sto_from_store,
};
use crate::model::ground_water_flow::gwf_tvk::Tvk;
use crate::model::ground_water_flow::gwf_tvs::Tvs;
use crate::model::ground_water_flow::gwf_uzf::ffi::{
    UzfStageArgs, run_bd_stage as run_uzf_bd, run_cf_stage as run_uzf_cf,
    run_cq_solve as run_uzf_cq_solve, run_cq_terms as run_uzf_cq_terms, run_fc_stage as run_uzf_fc,
    run_fn_stage as run_uzf_fn,
};
use crate::model::ground_water_flow::gwf_uzf::{
    PeriodRow as UzfPeriodRow, period_table as uzf_period_table,
};
use crate::model::ground_water_flow::gwf_wel::ffi::{WellArgs, gwf_wel_cf, gwf_wel_fn};
use crate::model::ground_water_flow::tv_base::{
    TV_INACTIVE, TV_INVALID, TV_UNCHANGED, TV_UNUSED, track_rows,
};
use crate::model::ground_water_flow::{gwf_chd, gwf_drn, gwf_ghb, gwf_riv};
use crate::model::ground_water_transport::gwt_src::ffi::gwt_src_cf;
use crate::model::model_utilities::boundary_package::Boundaries;
use crate::model::model_utilities::boundary_package::ffi::{
    BndFcArgs, BoundaryArgs, run_fc_stage, values, values_mut,
};
use crate::model::model_utilities::boundary_package::{
    accumulate_discharge, accumulate_positive_rhs, assemble_diagonal, cq_simrate, cq_simtomvr,
};
use crate::model::model_utilities::boundary_package_ext::{
    CELL_OK, InputList, cellid_to_nlist, input_table, layer_array_to_nlist, nodeu_to_nlist,
};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, dis_rs_highest_active};
use crate::model::model_utilities::discretization_base::nodeu_to_string;
use crate::model::model_utilities::package_mover;
use crate::model::model_utilities::uzf_cell_group::ffi::{
    args_from_store as uzf_cells_from_store, cells as uzf_cells,
};
use crate::model::model_utilities::xt3d_interface::ffi::{
    Xt3dStageArgs, run_cq_stage as run_xt3d_cq, run_fc_stage as run_xt3d_fc,
    run_fhfb_stage as run_xt3d_fhfb, run_flowjahfb_stage as run_xt3d_flowjahfb,
    run_fn_stage as run_xt3d_fn,
};
use crate::utilities::budget::{Budget, LENBUDTXT, rate_accumulator};
use crate::utilities::constants::{DIS, DISV, DZERO};
use crate::utilities::fortran_format::{g, g0, i as fmt_i, pg};
use crate::utilities::input_output::ffi::write_line;
use crate::utilities::input_output::{TABCENTER, TABLEFT};
use crate::utilities::memory::memory_manager::MemoryStore;
use crate::utilities::memory::memory_manager::ffi::with_store;
use crate::utilities::output_control::print_save_manager::PrintSaveManager;
use crate::utilities::output_control::{OcRow, period_settings};
use crate::utilities::sim::ffi::{count_errors, store_error, store_error_filename, store_warning};
use crate::utilities::sparse::csr_diagsum;
use crate::utilities::table::ffi::write_records;
use crate::utilities::table::{Table, TableOptions};
use std::ffi::{CStr, c_char};

// Boundary packages whose cf stage Rust runs (BndCfArgs.kind)
const CF_FORTRAN: i32 = 0;
const CF_GHB: i32 = 1;
const CF_RIV: i32 = 2;
const CF_DRN: i32 = 3;
const CF_WEL: i32 = 4;
const CF_RCH: i32 = 5;
const CF_EVT: i32 = 6;
const CF_CHD: i32 = 7;
const CF_MAW: i32 = 8;
const CF_LAK: i32 = 9;
const CF_SFR: i32 = 10;
const CF_UZF: i32 = 11;
// the SRC and ESL packages of a transport model, and a package with no cf
// stage
const CF_SRC: i32 = 12;
const CF_NONE: i32 = 13;

/// The arguments of a boundary package's calculate-coefficients stage run
/// from Rust: the package kind (`CF_FORTRAN` when the Fortran runs the
/// stage), the boundary arguments, the package's arrays (the conductance;
/// the GHB head, RIV stage, or DRN elevation; the RIV bottom), the DRN
/// options, the WEL arguments, the terms to fill, and for RCH and EVT the
/// grid, the cells on top of each boundary (null for fixed cells), the
/// recharge rates and cell areas (RCH), the EVT arguments, and the SRC
/// or ESL loading rates.
#[repr(C)]
pub struct BndCfArgs {
    pub(crate) kind: i32,
    pub(crate) args: BoundaryArgs,
    cond: *const f64,
    head: *const f64,
    rbot: *const f64,
    iauxddrncol: i32,
    icubic_scaling: i32,
    wel: *const WellArgs,
    pub(crate) hcof: *mut f64,
    pub(crate) rhs: *mut f64,
    grid: GridArgs,
    nodesontop: *const i32,
    recharge: *const f64,
    area: *const f64,
    evt: *const EvtArgs,
    maw: *const MawArgs,
    lak: *const LakArgs,
    sfr: *const SfrArgs,
    uzf: *const UzfStageArgs,
    rate: *const f64,
}

/// Run a boundary package's calculate-coefficients stage; false when the
/// Fortran runs it.
///
/// # Safety
/// The arrays of `b` are those of the package.
pub unsafe fn run_bnd_cf(b: &BndCfArgs) -> bool {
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
            // CHD has no cf stage (bnd_cf)
            CF_CHD => {}
            CF_MAW => run_maw_cf(&*b.maw),
            CF_SRC => gwt_src_cf(&b.args, b.rate, b.hcof, b.rhs),
            CF_NONE => {}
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
            CF_GHB | CF_RIV | CF_CHD => return true,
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

/// The mover arrays of a GHB, RIV, DRN, or WEL package that sends water to
/// the mover (its PackageMoverType, at the package's memory path), and its
/// flows to the mover.
struct BndMover {
    nproviders: usize,
    qformvr: *mut f64,
    qtomvr: *const f64,
    simtomvr: *mut f64,
}

/// Add a boundary package's terms to the model, as run_fc_stage, and, with
/// a mover, first clear the flows available for the mover and then add the
/// discharge of each boundary to them (ghb_fc, riv_fc, drn_fc, wel_fc).
unsafe fn run_bnd_fc(
    fc: &BndFcArgs,
    cf: Option<&BndCfArgs>,
    mover: Option<&BndMover>,
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) -> bool {
    // CHD adds no terms (chd_fc)
    if cf.is_some_and(|b| b.kind == CF_CHD) {
        return true;
    }
    let (Some(m), Some(b)) = (mover, cf) else {
        return unsafe { run_fc_stage(fc, ia, idxglo, rhs, amat) };
    };
    let nb = b.args.nbound.max(0) as usize;
    unsafe {
        package_mover::fc(values_mut(m.qformvr, m.nproviders));
        if !run_fc_stage(fc, ia, idxglo, rhs, amat) {
            return false;
        }
        let qformvr = values_mut(m.qformvr, nb);
        let (hcof, brhs) = (values(b.hcof, nb), values(b.rhs, nb));
        match b.kind {
            CF_GHB | CF_RIV => accumulate_discharge(
                values(b.args.nodelist, nb),
                values(b.args.xnew, b.args.nodes.max(0) as usize),
                hcof,
                brhs,
                qformvr,
            ),
            CF_DRN => drn_qformvr(
                &b.args,
                b.iauxddrncol,
                b.icubic_scaling,
                b.cond,
                b.head,
                b.hcof,
                b.rhs,
                m.qformvr,
            ),
            CF_WEL => accumulate_positive_rhs(brhs, qformvr),
            _ => {}
        }
    }
    true
}

/// Add a boundary package's flows to the diagonal of the model flows
/// `flowja` and store them in `simvals`, less, with a mover, the flows to
/// the mover (bnd_cq); false when the Fortran runs the stage, for a package
/// whose cf stage the Fortran runs.
unsafe fn run_bnd_cq(
    b: &BndCfArgs,
    simvals: *mut f64,
    mover: Option<&BndMover>,
    ia: &[i32],
    hnew: &[f64],
    flowja: &mut [f64],
) -> bool {
    if b.kind == CF_FORTRAN || simvals.is_null() {
        return false;
    }
    // CHD calculates its flows in the budget stage (chd_cq)
    if b.kind == CF_CHD {
        return true;
    }
    let nb = b.args.nbound.max(0) as usize;
    unsafe {
        cq_simrate(
            values(b.args.nodelist, nb),
            values(b.args.ibound, hnew.len()),
            ia,
            values(b.hcof, nb),
            values(b.rhs, nb),
            hnew,
            flowja,
            values_mut(simvals, nb),
        );
        if let Some(m) = mover
            && nb > 0
        {
            cq_simtomvr(
                values(b.args.nodelist, nb),
                values(b.args.ibound, hnew.len()),
                values(m.qtomvr, nb),
                values_mut(simvals, nb),
                values_mut(m.simtomvr, nb),
            );
        }
    }
    true
}

/// Add a boundary package's flows to the model budget as its budget text
/// `text`, labeled with the package name, and with a mover its flows to the
/// mover as `<text>-TO-MVR` (bnd_bd); false when the Fortran runs the
/// stage: for a package whose flow stage it runs, or whose texts do not
/// match the budget's, which the Fortran reports.
unsafe fn run_bnd_bd(
    b: &BndCfArgs,
    simvals: *const f64,
    mover: Option<&BndMover>,
    text: &str,
    name: &str,
    budget: &mut Budget,
) -> bool {
    if b.kind == CF_FORTRAN || simvals.is_null() {
        return false;
    }
    // the text is cut to the length of a package name, as in the Fortran
    let tomvr: String = format!("{}-TO-MVR", text.trim())
        .chars()
        .take(LENBUDTXT)
        .collect();
    let matched = match mover {
        Some(_) => budget.names_match(&[text, &tomvr]),
        None => budget.names_match(&[text]),
    };
    if !matched {
        return false;
    }
    let nb = b.args.nbound.max(0) as usize;
    let (rin, rout) = rate_accumulator(unsafe { values(simvals, nb) });
    budget.add_entry(rin, rout, text, Some(name));
    if let Some(m) = mover {
        let (rin, rout) = rate_accumulator(unsafe { values(m.simtomvr, nb) });
        budget.add_entry(rin, rout, &tomvr, Some(name));
    }
    true
}

/// The arrays of a CHD package that Rust runs the budget stage of: the
/// flows into and out of each constant-head cell from active cells, and the
/// model's connections.
struct ChdArrays {
    ratein: *mut f64,
    rateout: *mut f64,
    ja: *const i32,
}

/// Calculate the flow into each constant-head cell from the flows of its
/// connections, store it in `simvals` and the CHD terms, and add it to the
/// diagonal of `flowja`, then add the flows in from and out to active cells
/// to the model budget (chd_bd, calc_chd_rate); false when the text does
/// not match the budget's, which the Fortran reports.
#[allow(clippy::too_many_arguments)]
unsafe fn run_chd_bd(
    b: &BndCfArgs,
    simvals: *mut f64,
    c: &ChdArrays,
    text: &str,
    name: &str,
    ia: &[i32],
    flowja: &mut [f64],
    budget: &mut Budget,
) -> bool {
    if !budget.names_match(&[text]) {
        return false;
    }
    let nb = b.args.nbound.max(0) as usize;
    unsafe {
        let ratein = values_mut(c.ratein, nb);
        let rateout = values_mut(c.rateout, nb);
        calc_chd_rate(
            values(b.args.nodelist, nb),
            values(b.args.ibound, b.args.nodes.max(0) as usize),
            ia,
            values(c.ja, flowja.len()),
            flowja,
            ChdRates {
                rhs: values_mut(b.rhs, nb),
                hcof: values_mut(b.hcof, nb),
                simvals: values_mut(simvals, nb),
                ratein,
                rateout,
            },
        );
        let (rin, _) = rate_accumulator(values(c.ratein, nb));
        let (rout, _) = rate_accumulator(values(c.rateout, nb));
        budget.add_entry(rin, rout, text, Some(name));
    }
    true
}

/// The stage arguments of a GWF model: the packages in use and, for each
/// stage Rust runs, its arguments (empty or none when the Fortran runs it).
pub struct GwfModel {
    /// memory paths of the model and of its connections
    path: String,
    con_path: String,
    p: GwfPackages,
    /// whether NPF calculates the specific discharge
    icalcspdis: i32,
    bnd_inewton: Vec<i32>,
    bnd_fc: Vec<BndFcArgs>,
    bnd_cf: Vec<BndCfArgs>,
    /// the flows of each boundary package whose flow stage Rust runs, null
    /// for the others
    bnd_simvals: Vec<*mut f64>,
    /// the mover arrays of each boundary package that Rust runs and that
    /// sends water to the mover
    bnd_mover: Vec<Option<BndMover>>,
    /// the arrays of each CHD package that Rust runs
    bnd_chd: Vec<Option<ChdArrays>>,
    /// the MAW arguments, with the boundary package of each, which `bnd_cf`
    /// points to, and the mover arrays of each MAW package with a mover
    maw: Vec<(usize, MawArgs)>,
    maw_mover: Vec<Option<MawMover>>,
    /// the LAK arguments, as for MAW, and the arrays of each LAK package
    /// that Rust runs
    lak: Vec<(usize, LakArgs)>,
    lak_arrays: Vec<Option<LakStageArrays>>,
    /// the SFR arguments and arrays, as for LAK
    sfr: Vec<(usize, SfrArgs)>,
    sfr_arrays: Vec<Option<SfrStageArrays>>,
    /// the UZF stage arguments, as for MAW
    uzf: Vec<(usize, UzfStageArgs)>,
    /// the memory path and input context memory path, the budget text and
    /// name, and the type of each boundary package, set once
    /// (`gwf_rs_packages`)
    bnd_paths: Vec<(String, String)>,
    bnd_names: Vec<(String, String)>,
    bnd_ftypes: Vec<String>,
    /// the grid type of the model's discretization (DIS, DISV, or DISU)
    distype: i32,
    /// how each boundary package reads its period input: BND_ARRAYS,
    /// BND_ARRAYGRID, and BND_EXT bits (`gwf_rs_bnd_flags`)
    bnd_flags: Vec<i32>,
    /// for RCH and EVT without FIXED_CELL, the cells on top of each
    /// boundary (nodesontop, maxbound values); null for other packages
    bnd_tops: Vec<*mut i32>,
    /// the errors of the last boundary package check Rust ran
    messages: Vec<String>,
    /// the input context memory path of each package Rust reads period
    /// input for, by package type (STO, HFB, ...)
    inputs: Vec<(String, String)>,
    /// the user nodes TVK and TVS have set, in the order first set, when
    /// Rust reads their period input (tracked_nodeu)
    tvk_tracked: Vec<i32>,
    tvs_tracked: Vec<i32>,
    /// output control: its input context memory path and the name,
    /// print/save manager, and save unit of each variable it controls
    oc: Option<GwfOc>,
    buy_bnd: Vec<BuyBndCfArgs>,
    npf_cf: Option<NpfCfArgs>,
    buy_cf: Option<BuyCfArgs>,
    sto: Option<StoStageArgs>,
    csub: Option<CsubStageArgs>,
    buy: Option<BuyStageArgs>,
    npf: Option<NpfStageArgs>,
    gnc: Option<GncStageArgs>,
    hfb: Option<HfbStageArgs>,
    /// WEL and EVT arguments read from the memory store, with the boundary
    /// package of each, which `bnd_cf` points to
    wel: Vec<(usize, WellArgs)>,
    evt: Vec<(usize, EvtArgs)>,
    /// the model's own water mover, null without one
    mvr: *mut GwfMvr,
    /// the XT3D stage arguments of NPF, none without XT3D
    xt3d: Option<Xt3dStageArgs>,
}

/// The stage arguments of a GWF model as the Fortran gives them: the
/// packages in use, the Newton-Raphson flag and the fc and cf arguments of
/// each boundary package (`p.nbnd`), and the BUY terms of each boundary
/// package, and the NPF cf and CSUB stage arguments, each null when the
/// Fortran runs the stage. Rust reads the STO, NPF, BUY, and GNC stage
/// arguments from the memory store, with what their objects hold, and the
/// HFB stage arguments and those of the GHB, RIV, DRN, WEL, RCH, and EVT
/// packages, at the memory paths `gwf_rs_packages` gave.
#[repr(C)]
pub struct GwfModelArgs {
    p: GwfPackages,
    bnd_inewton: *const i32,
    bnd_fc: *const BndFcArgs,
    bnd_cf: *const BndCfArgs,
    buy_bnd: *const BuyBndCfArgs,
    npf_cf: *const NpfCfArgs,
    sto: *const StoObjectArgs,
    csub: *const CsubStageArgs,
    buy: *const BuyObjectArgs,
    npf: *const NpfObjectArgs,
    gnc: *const GncObjectArgs,
    /// the model's own water mover, null without one
    mvr: *mut GwfMvr,
    /// the XT3D stage arguments of NPF, null without XT3D
    xt3d: *const Xt3dStageArgs,
}

/// Two strings for each of `n` boundary packages (the memory path and the
/// input context memory path, or the budget text and the package name),
/// from `n` pairs of blank-padded strings of `len` characters, each
/// trimmed at the end.
unsafe fn bnd_paths(p: *const c_char, len: i32, n: usize) -> Vec<(String, String)> {
    let len = len.max(0) as usize;
    let chars = unsafe { values(p as *const u8, 2 * n * len) };
    let mut paths = Vec::new();
    if chars.is_empty() {
        return paths;
    }
    let text = |k: usize| {
        String::from_utf8_lossy(&chars[k * len..(k + 1) * len])
            .trim_end()
            .to_string()
    };
    for i in 0..n {
        paths.push((text(2 * i), text(2 * i + 1)));
    }
    paths
}

/// Fill the boundary arguments, terms, and fc arguments of the boundary
/// package at memory path `pkg`, with its input context at memory path
/// `input`, of the GWF model at memory path `model` from the memory store.
/// The node list and terms are the package's; the auxiliary values are its
/// input context's, which the package points to. The viscosity ratios are
/// kept from the Fortran, which holds them.
///
/// # Safety
/// The variables of the model, its DIS, the package, and its input context
/// are allocated.
unsafe fn bnd_from_store(
    store: &mut MemoryStore,
    model: &str,
    pkg: &str,
    input: &str,
    cf: &mut BndCfArgs,
    fc: &mut BndFcArgs,
) {
    unsafe {
        let nbound: i32 = store.scalar(pkg, "NBOUND");
        let naux: i32 = store.scalar(pkg, "NAUX");
        let nodelist = store.data_of(pkg, "NODELIST") as *const i32;
        let ibound = store.data_of(model, "IBOUND") as *const i32;
        let hcof = store.data_of(pkg, "HCOF") as *mut f64;
        let rhs = store.data_of(pkg, "RHS") as *mut f64;
        cf.args.nbound = nbound;
        cf.args.nodes = store.scalar(&format!("{model}/DIS"), "NODES");
        cf.args.naux = naux;
        cf.args.iauxmultcol = store.scalar(pkg, "IAUXMULTCOL");
        cf.args.nodelist = nodelist;
        cf.args.ibound = ibound;
        cf.args.xnew = store.data_of(model, "X") as *const f64;
        cf.args.auxvar = if naux > 0 {
            store.data_of(input, "AUXVAR") as *const f64
        } else {
            std::ptr::null()
        };
        cf.hcof = hcof;
        cf.rhs = rhs;
        fc.nbound = nbound;
        fc.wetlake = match cf.kind {
            // recharge and ET leave out the cells of wet lakes
            CF_RCH | CF_EVT => 1,
            _ => 0,
        };
        fc.nodelist = nodelist;
        fc.ibound = ibound;
        fc.hcof = hcof;
        fc.rhs = rhs;
    }
}

/// Point the cf arguments of a GHB, RIV, DRN, or RCH package at its own
/// arrays in the memory store: the heads, stages, or elevations, the
/// conductances, and the river bottoms at its input context, the drain
/// options at the package, and the recharge rates at its input context with
/// the cell areas of the model's DIS. For RCH, the cells on top of each
/// boundary are kept from the Fortran, which holds them.
///
/// # Safety
/// The variables of the model's DIS, the package, and its input context are
/// allocated.
unsafe fn bnd_arrays_from_store(
    store: &mut MemoryStore,
    model: &str,
    pkg: &str,
    input: &str,
    cf: &mut BndCfArgs,
) {
    let mut array = |path: &str, name: &str| store.data_of(path, name) as *const f64;
    match cf.kind {
        CF_GHB => {
            cf.cond = array(input, "COND");
            cf.head = array(input, "BHEAD");
        }
        CF_RIV => {
            cf.cond = array(input, "COND");
            cf.head = array(input, "STAGE");
            cf.rbot = array(input, "RBOT");
        }
        CF_DRN => {
            cf.cond = array(input, "COND");
            cf.head = array(input, "ELEV");
            cf.iauxddrncol = unsafe { store.scalar(pkg, "IAUXDDRNCOL") };
            cf.icubic_scaling = unsafe { store.scalar(pkg, "ICUBIC_SCALING") };
        }
        CF_RCH => {
            cf.recharge = array(input, "RECHARGE");
            cf.area = array(&format!("{model}/DIS"), "AREA");
        }
        _ => {}
    }
}

/// The WEL arguments of the package at memory path `pkg`, with its input
/// context at memory path `input`, of the GWF model at memory path `model`:
/// the flow reduction options at the package, the rates at its input
/// context, and the cell types of the model's NPF and its cell tops and
/// bottoms.
///
/// # Safety
/// The variables of the model's DIS, the package, and its input context are
/// allocated.
unsafe fn wel_from_store(store: &mut MemoryStore, model: &str, pkg: &str, input: &str) -> WellArgs {
    let dis = format!("{model}/DIS");
    let npf = format!("{model}/NPF");
    unsafe {
        WellArgs {
            iflowred: store.scalar(pkg, "IFLOWRED"),
            iflowredlen: store.scalar(pkg, "IFLOWREDLEN"),
            iafrauxcol: store.scalar(pkg, "IAFRAUXCOL"),
            flowred: store.scalar(pkg, "FLOWRED"),
            q: store.data_of(input, "Q") as *const f64,
            icelltype: if store.find(&npf, "ICELLTYPE").is_some() {
                store.data_of(&npf, "ICELLTYPE") as *const i32
            } else {
                std::ptr::null()
            },
            top: store.data_of(&dis, "TOP") as *const f64,
            bot: store.data_of(&dis, "BOT") as *const f64,
        }
    }
}

/// The EVT arguments of the package at memory path `pkg`, with its input
/// context at memory path `input`, of the GWF model at memory path `model`:
/// the number of segments at the package, the surfaces, rates, extinction
/// depths, and segment depths and rates at its input context, and the cell
/// areas of the model's DIS. The surface rates of the last segment are kept
/// from the Fortran's arguments `f`, as the Fortran holds whether they are
/// given.
///
/// # Safety
/// The variables of the model's DIS, the package, and its input context are
/// allocated.
unsafe fn evt_from_store(
    store: &mut MemoryStore,
    model: &str,
    pkg: &str,
    input: &str,
    f: &EvtArgs,
) -> EvtArgs {
    unsafe {
        let nseg: i32 = store.scalar(pkg, "NSEG");
        let mut array = |path: &str, name: &str| store.data_of(path, name) as *const f64;
        let segments = |array: &mut dyn FnMut(&str, &str) -> *const f64, name: &str| {
            if nseg > 1 {
                array(input, name)
            } else {
                std::ptr::null()
            }
        };
        EvtArgs {
            nseg,
            surface: array(input, "SURFACE"),
            rate: array(input, "RATE"),
            depth: array(input, "DEPTH"),
            pxdp: segments(&mut array, "PXDP"),
            petm: segments(&mut array, "PETM"),
            petm0: f.petm0,
            area: array(&format!("{model}/DIS"), "AREA"),
        }
    }
}

/// A copy of the `n` values at `p`, or none when `p` is null.
unsafe fn copy_all<T>(p: *const T, n: usize) -> Vec<T> {
    let mut v = Vec::new();
    if !p.is_null() {
        for i in 0..n {
            v.push(unsafe { std::ptr::read(p.add(i)) });
        }
    }
    v
}

/// A copy of the value at `p`, or none when `p` is null.
unsafe fn copy_one<T>(p: *const T) -> Option<T> {
    if p.is_null() {
        None
    } else {
        Some(unsafe { std::ptr::read(p) })
    }
}

/// A new GWF model with no packages, with the memory paths of the model
/// and of its connections.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_create(
    path: *const c_char,
    con_path: *const c_char,
) -> *mut GwfModel {
    let text = |p: *const c_char| {
        unsafe { CStr::from_ptr(p) }
            .to_str()
            .unwrap_or("")
            .to_string()
    };
    let path = text(path);
    let con_path = text(con_path);
    let p = GwfPackages {
        innpf: 0,
        inbuy: 0,
        inhfb: 0,
        ingnc: 0,
        insto: 0,
        incsub: 0,
        inmvr: 0,
        nbnd: 0,
        npf_inewton: 0,
        sto_inewton: 0,
        csub_inewton: 0,
        invsc: 0,
        inoc: 0,
    };
    Box::into_raw(Box::new(GwfModel {
        path,
        con_path,
        p,
        icalcspdis: 0,
        bnd_inewton: Vec::new(),
        bnd_fc: Vec::new(),
        bnd_cf: Vec::new(),
        bnd_simvals: Vec::new(),
        bnd_chd: Vec::new(),
        maw: Vec::new(),
        maw_mover: Vec::new(),
        lak: Vec::new(),
        lak_arrays: Vec::new(),
        sfr: Vec::new(),
        sfr_arrays: Vec::new(),
        uzf: Vec::new(),
        bnd_mover: Vec::new(),
        bnd_paths: Vec::new(),
        bnd_names: Vec::new(),
        bnd_ftypes: Vec::new(),
        distype: 0,
        messages: Vec::new(),
        inputs: Vec::new(),
        tvk_tracked: Vec::new(),
        tvs_tracked: Vec::new(),
        bnd_flags: Vec::new(),
        bnd_tops: Vec::new(),
        oc: None,
        buy_bnd: Vec::new(),
        npf_cf: None,
        buy_cf: None,
        sto: None,
        csub: None,
        buy: None,
        npf: None,
        gnc: None,
        hfb: None,
        wel: Vec::new(),
        evt: Vec::new(),
        mvr: std::ptr::null_mut(),
        xt3d: None,
    }))
}

/// Set the boundary packages of a GWF model, once: for each of `nbnd`
/// packages, its memory path and input context memory path (`bnd_path`,
/// `lenpath` characters each, padded with blanks), its budget text and
/// name (`bnd_text`, `lentext` characters each), and its type (`ftype`,
/// `lenftype` characters each); and the grid type of the model's
/// discretization.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_rs_packages(
    h: &mut GwfModel,
    nbnd: i32,
    lenpath: i32,
    bnd_path: *const c_char,
    lentext: i32,
    bnd_text: *const c_char,
    lenftype: i32,
    ftype: *const c_char,
    distype: i32,
) {
    let n = nbnd.max(0) as usize;
    unsafe {
        h.bnd_paths = bnd_paths(bnd_path, lenpath, n);
        h.bnd_names = bnd_paths(bnd_text, lentext, n);
        let len = lenftype.max(0) as usize;
        let chars = values(ftype as *const u8, n * len);
        h.bnd_ftypes = (0..n)
            .map(|i| {
                String::from_utf8_lossy(chars.get(i * len..(i + 1) * len).unwrap_or(&[]))
                    .trim()
                    .to_string()
            })
            .collect();
    }
    h.distype = distype;
}

/// NPF reads period input only for its TVK package (npf_rp); returns
/// false, for the Fortran to run TVK, when TVK reads time series or Rust
/// cannot find its arrays, which holds for the whole run.
unsafe fn npf_rp(h: &mut GwfModel) -> bool {
    let npf = format!("{}/NPF", h.path);
    if with_store(|store| unsafe { store.scalar::<i32>(&npf, "INTVK") == 0 }) {
        return true;
    }
    let input = h.input("TVK").to_string();
    let tv = format!("{}/TVK", h.path);
    let dis = format!("{}/DIS", h.path);
    let distype = h.distype;
    let mut tracked = std::mem::take(&mut h.tvk_tracked);
    let found = with_store(|store| unsafe {
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nu = store.scalar::<i32>(&dis, "NODESUSER").max(0) as usize;
        let k = if store.scalar::<i32>(&npf, "INVSC") > 0 {
            ["K11INPUT", "K22INPUT", "K33INPUT"]
        } else {
            ["K11", "K22", "K33"]
        };
        let src = ["K", "K22", "K33"];
        if input.is_empty()
            || store.len_of(&input, "TS6_FILENAME") > 0
            || k.iter().any(|v| store.len_of(&npf, v) < nodes)
            || store.len_of(&npf, "NODEKCHANGE") < nodes
            || src.iter().any(|v| store.len_of(&input, v) < nu)
        {
            return None;
        }
        let mut errors = Vec::new();
        let Some(rows) = tv_period(store, &dis, distype, &input, &mut tracked, &mut errors) else {
            return Some((errors, false));
        };
        // the changes are made at this time step, to the cells flagged
        let kper: i32 = store.scalar("TDIS", "KPER");
        let kstp: i32 = store.scalar("TDIS", "KSTP");
        for (name, v) in [("KCHANGEPER", kper), ("KCHANGESTP", kstp)] {
            let p = store.data_of(&npf, name) as *mut i32;
            if !p.is_null() {
                *p = v;
            }
        }
        let nodekchange = values_mut(store.data_of(&npf, "NODEKCHANGE") as *mut i32, nodes);
        nodekchange.fill(0);
        let mut t = Tvk {
            ik22overk: store.scalar(&npf, "IK22OVERK"),
            ik33overk: store.scalar(&npf, "IK33OVERK"),
            k11: values_mut(store.data_of(&npf, k[0]) as *mut f64, nodes),
            k22: values_mut(store.data_of(&npf, k[1]) as *mut f64, nodes),
            k33: values_mut(store.data_of(&npf, k[2]) as *mut f64, nodes),
            nodekchange,
            k11_src: values(store.data_of(&input, src[0]) as *const f64, nu),
            k22_src: values(store.data_of(&input, src[1]) as *const f64, nu),
            k33_src: values(store.data_of(&input, src[2]) as *const f64, nu),
        };
        let mut status = vec![0; 3 * rows.nodeu.len()];
        t.apply_changes(&rows.nodeu, &rows.node, &mut status);
        let vals = [&*t.k11, &*t.k22, &*t.k33];
        let iout: i32 = store.scalar(&tv, "IOUT");
        let iprpak: i32 = store.scalar(&tv, "IPRPAK");
        for i in 0..rows.nodeu.len() {
            for (j, var) in ["K", "K22", "K33"].into_iter().enumerate() {
                tv_message(
                    status[3 * i + j],
                    "TVK",
                    var,
                    &rows.cells[i],
                    rows.node[i],
                    |n| vals[j][n],
                    (kper, iout, iprpak),
                    &mut errors,
                );
            }
        }
        Some((errors, true))
    });
    h.tvk_tracked = tracked;
    match found {
        Some((errors, synced)) => {
            tv_errors(&errors, synced, &tv);
            true
        }
        None => false,
    }
}

/// The cells a TVK or TVS package has set: their user nodes, their reduced
/// nodes (which may be outside the model), and their names in the listing.
struct TvRows {
    nodeu: Vec<i32>,
    node: Vec<i32>,
    cells: Vec<String>,
}

/// Read the cells of the period rows of the TVK or TVS package with input
/// path `input`, if it has a period block for this period, and add them to
/// `tracked` (rp); `errors` gets the rows whose cell is not in the grid.
/// Returns the cells set so far, or none when there is no period block or
/// no cell has been set.
unsafe fn tv_period(
    store: &mut MemoryStore,
    dis: &str,
    distype: i32,
    input: &str,
    tracked: &mut Vec<i32>,
    errors: &mut Vec<String>,
) -> Option<TvRows> {
    let kper: i32 = unsafe { store.scalar("TDIS", "KPER") };
    if unsafe { store.scalar::<i32>(input, "IPER") } != kper {
        return None;
    }
    let ndim = store.len_of(dis, "MSHAPE");
    let mshape = unsafe { values(store.data_of(dis, "MSHAPE") as *const i32, ndim) }.to_vec();
    let nbound = unsafe { store.scalar::<i32>(input, "NBOUND") }.max(0) as usize;
    if nbound > 0 {
        let cellid = unsafe { values(store.data_of(input, "CELLID") as *const i32, ndim * nbound) };
        let nodeu: Vec<i32> = cellid
            .chunks(ndim)
            .map(|c| match mshape.as_slice() {
                [nlay, nrow, ncol] => get_node(c[0], c[1], c[2], *nlay, *nrow, *ncol),
                [nlay, ncpl] => get_node(c[0], 1, c[1], *nlay, 1, *ncpl),
                _ => c[0],
            })
            .collect();
        let count: i32 = mshape.iter().product();
        for n in track_rows(&nodeu, count, tracked) {
            errors.push(format!(
                "CELLID at PERIOD row {n} is not in the active model domain."
            ));
        }
    }
    if tracked.is_empty() {
        return None;
    }
    let nodes = unsafe { store.scalar::<i32>(dis, "NODES") }.max(0) as usize;
    let nodesuser = unsafe { store.scalar::<i32>(dis, "NODESUSER") }.max(0) as usize;
    let nodereduced = if nodes < nodesuser {
        unsafe { values(store.data_of(dis, "NODEREDUCED") as *const i32, nodesuser) }
    } else {
        &[]
    };
    let (nrow, ncol) = match mshape.as_slice() {
        [_, nrow, ncol] => (*nrow as usize, *ncol as usize),
        [_, ncpl] => (1, *ncpl as usize),
        _ => (1, 1),
    };
    Some(TvRows {
        node: tracked
            .iter()
            .map(|&nu| {
                if nodereduced.is_empty() {
                    nu
                } else {
                    nodereduced[nu as usize - 1]
                }
            })
            .collect(),
        // a cell outside the model is named by its user node, which the
        // Fortran cannot find from its reduced node
        cells: tracked
            .iter()
            .map(|&nu| nodeu_to_string(distype, nrow, ncol, nu as usize))
            .collect(),
        nodeu: tracked.clone(),
    })
}

/// Write the listing line of the status of one property of one cell
/// (`node`, 1-based) that TVK or TVS (`pkg`) set, and keep its error
/// (tvk_message, tvs_message); `value` gives the property of a cell
/// (0-based), `out` the stress period, listing unit, and PRINT_INPUT flag.
#[allow(clippy::too_many_arguments)]
fn tv_message(
    status: i32,
    pkg: &str,
    var: &str,
    cell: &str,
    node: i32,
    value: impl Fn(usize) -> f64,
    out: (i32, i32, i32),
    errors: &mut Vec<String>,
) {
    let (kper, iout, iprpak) = out;
    match status {
        TV_UNCHANGED => return,
        TV_INACTIVE => {
            errors.push(format!("CELLID {cell} is not in the active model domain."));
            return;
        }
        _ => {}
    }
    let v = value(node as usize - 1);
    match status {
        TV_INVALID if pkg == "TVK" => errors.push(format!(
            " {pkg} changed hydraulic property {var} is <= 0 for cell {cell} {}",
            pg(15, 6, v)
        )),
        TV_INVALID => errors.push(format!(
            " {pkg} changed storage property {var} is < 0 for cell {cell} {}",
            pg(15, 6, v)
        )),
        TV_UNUSED => errors.push(format!(
            " {pkg} cannot change {var} for cell {cell} because SY is unused in this \
             model (all ICONVERT flags are 0)."
        )),
        _ => {}
    }
    if iprpak != 0 {
        let line = format!(
            "{pkg} package: Setting {var} value for cell {cell} at start of stress period \
             {kper} = {}",
            g(12, 5, None, v)
        );
        write_line(iout, line.as_bytes());
    }
}

/// Store the errors a TVK or TVS package found, and when it set the
/// tracked cells (`synced`) and errors were stored, name its input file
/// and terminate (store_error_filename).
fn tv_errors(errors: &[String], synced: bool, tv: &str) {
    for e in errors {
        store_error(e.trim_end());
    }
    if synced && count_errors() > 0 {
        let fname = with_store(|store| store.string(tv, "INPUT_FNAME"));
        store_error_filename(fname.trim());
    }
}

/// BUY and VSC check at the first time step that each species has a
/// concentration (buy_rp, vsc_rp); returns false at that step, for the
/// Fortran to check, which holds the concentrations.
unsafe fn first_step_only(_h: &GwfModel) -> bool {
    with_store(|store| unsafe {
        store.scalar::<i32>("TDIS", "KSTP") * store.scalar::<i32>("TDIS", "KPER") != 1
    })
}

/// Warn when a steady-state period uses adaptive time steps
/// (steady_period_check).
unsafe fn steady_period_check(h: &GwfModel) -> bool {
    let warn = with_store(|store| unsafe {
        let kper: i32 = store.scalar("TDIS", "KPER");
        let nper = store.len_of("ATS", "KPERATS");
        let kperats = values(store.data_of("ATS", "KPERATS") as *const i32, nper);
        (store.scalar::<i32>(&h.path, "ISS") == 1
            && kper >= 1
            && kperats.get(kper as usize - 1).is_some_and(|&k| k > 0))
        .then_some(kper)
    });
    if let Some(kper) = warn {
        store_warning(&format!(
            "GWF Model ({}) is steady state for period {kper} and adaptive time \
             stepping is active.  Adaptive time stepping may not work properly \
             for steady-state conditions.",
            h.path
        ));
    }
    true
}

/// Read the barriers of the stress period, if HFB has a period block for
/// it, and put them in the saturated conductances (hfb_rp); returns false,
/// for the Fortran to run the stage and report the errors, when a cell is
/// not in the grid or a barrier is not on a connection or shares one.
unsafe fn hfb_rp(h: &GwfModel) -> bool {
    let input = h.input("HFB");
    if input.is_empty() {
        return false;
    }
    let hfb = format!("{}/HFB", h.path);
    let dis = format!("{}/DIS", h.path);
    let npf = format!("{}/NPF", h.path);
    let con = &h.con_path;
    let distype = h.distype;
    let mut warnings = Vec::new();
    let ran = with_store(|store| unsafe {
        let iout: i32 = store.scalar(&hfb, "IOUT");
        let kper: i32 = store.scalar("TDIS", "KPER");
        if store.scalar::<i32>(input, "IPER") != kper {
            write_line(iout, b"");
            write_line(iout, b" REUSING HFBS FROM LAST STRESS PERIOD");
            return true;
        }
        // the grid
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nodesuser = store.scalar::<i32>(&dis, "NODESUSER").max(0) as usize;
        let ndim = store.len_of(&dis, "MSHAPE");
        let mshape = values(store.data_of(&dis, "MSHAPE") as *const i32, ndim).to_vec();
        let reduced = nodes < nodesuser;
        let nodereduced = if reduced {
            values(store.data_of(&dis, "NODEREDUCED") as *const i32, nodesuser).to_vec()
        } else {
            Vec::new()
        };
        let nodeuser = if reduced {
            values(store.data_of(&dis, "NODEUSER") as *const i32, nodes).to_vec()
        } else {
            Vec::new()
        };
        let (nrow, ncol) = match mshape.as_slice() {
            [_, nrow, ncol] => (*nrow as usize, *ncol as usize),
            [_, ncpl] => (1, *ncpl as usize),
            _ => (1, 1),
        };
        let cell = |nodeu: i32| nodeu_to_string(distype, nrow, ncol, nodeu.max(0) as usize);
        let cell_of = |noder: i32| {
            let nodeu = if reduced {
                nodeuser[noder as usize - 1]
            } else {
                noder
            };
            cell(nodeu)
        };
        // the period's barriers, as the cells' reduced node numbers
        let nbound = store.scalar::<i32>(input, "NBOUND").max(0) as usize;
        let cellids1 =
            values(store.data_of(input, "CELLID1") as *const i32, ndim * nbound).to_vec();
        let cellids2 =
            values(store.data_of(input, "CELLID2") as *const i32, ndim * nbound).to_vec();
        let hydchr_in = values(store.data_of(input, "HYDCHR") as *const f64, nbound).to_vec();
        let user_node = |c: &[i32]| match mshape.as_slice() {
            [nlay, nrow, ncol] => get_node(c[0], c[1], c[2], *nlay, *nrow, *ncol),
            [nlay, ncpl] => get_node(c[0], 1, c[1], *nlay, 1, *ncpl),
            _ => c[0],
        };
        let mut noden = Vec::new();
        let mut nodem = Vec::new();
        let mut hydchr = Vec::new();
        let mut excluded = Vec::new();
        for n in 0..nbound {
            let nodeu1 = user_node(&cellids1[n * ndim..(n + 1) * ndim]);
            let nodeu2 = user_node(&cellids2[n * ndim..(n + 1) * ndim]);
            let mut noder = [0; 2];
            for (k, nodeu) in [nodeu1, nodeu2].into_iter().enumerate() {
                if nodeu < 1 || nodeu as usize > nodesuser {
                    return false;
                }
                noder[k] = if reduced {
                    nodereduced[nodeu as usize - 1]
                } else {
                    nodeu
                };
            }
            if noder[0] <= 0 || noder[1] <= 0 {
                let short = |s: String| s.chars().take(20).collect::<String>();
                excluded.push(format!(
                    "HFB connection between inactive cell(s) will be excluded: {} to {}.",
                    short(cell(nodeu1)),
                    short(cell(nodeu2))
                ));
                continue;
            }
            noden.push(noder[0]);
            nodem.push(noder[1]);
            hydchr.push(hydchr_in[n]);
        }
        let nhfb = noden.len();
        let maxhfb = store.scalar::<i32>(&hfb, "MAXHFB").max(0) as usize;
        if nhfb > maxhfb {
            return false;
        }
        // where each barrier is in the connections
        let ia_len = store.len_of(con, "IA");
        let nja = store.len_of(con, "JA");
        let njas = store.len_of(con, "HWVA");
        let ia = values(store.data_of(con, "IA") as *const i32, ia_len);
        let ja = values(store.data_of(con, "JA") as *const i32, nja);
        let jas = values(store.data_of(con, "JAS") as *const i32, nja);
        let g = HfbGrid {
            ia,
            ja,
            jas,
            ihc: values(store.data_of(con, "IHC") as *const i32, njas),
            hwva: values(store.data_of(con, "HWVA") as *const f64, njas),
            top: values(store.data_of(&dis, "TOP") as *const f64, nodes),
            bot: values(store.data_of(&dis, "BOT") as *const f64, nodes),
            icelltype: values(store.data_of(&npf, "ICELLTYPE") as *const i32, nodes),
        };
        let mut idxloc = vec![0; nhfb];
        let mut dup = vec![0; nhfb];
        hfb_locate(&g, &noden, &nodem, njas, &mut idxloc, &mut dup);
        if idxloc.iter().zip(&dup).any(|(&i, &d)| i == 0 || d != 0) {
            return false;
        }
        // restore the conductances of the last period's barriers
        let condsat = values_mut(store.data_of(&npf, "CONDSAT") as *mut f64, njas);
        let old_n = store.scalar::<i32>(&hfb, "NHFB").max(0) as usize;
        let old_idxloc = values(store.data_of(&hfb, "IDXLOC") as *const i32, old_n);
        let csatsav = values_mut(store.data_of(&hfb, "CSATSAV") as *mut f64, maxhfb);
        hfb_condsat_reset(jas, old_idxloc, condsat, &csatsav[..old_n]);
        // the new barriers
        let iprpak: i32 = store.scalar(&hfb, "IPRPAK");
        write_line(iout, b"");
        write_line(iout, b"");
        write_line(iout, b" READING HFB DATA");
        if iprpak > 0 {
            write_line(
                iout,
                format!(
                    "{:>10}{:>20}{:>20}{:>15}",
                    "HFB NUM", "CELL1", "CELL2", "HYDCHR"
                )
                .as_bytes(),
            );
        }
        let p = store.data_of(&hfb, "NHFB") as *mut i32;
        *p = nhfb as i32;
        values_mut(store.data_of(&hfb, "NODEN") as *mut i32, maxhfb)[..nhfb]
            .copy_from_slice(&noden);
        values_mut(store.data_of(&hfb, "NODEM") as *mut i32, maxhfb)[..nhfb]
            .copy_from_slice(&nodem);
        values_mut(store.data_of(&hfb, "HYDCHR") as *mut f64, maxhfb)[..nhfb]
            .copy_from_slice(&hydchr);
        values_mut(store.data_of(&hfb, "IDXLOC") as *mut i32, maxhfb)[..nhfb]
            .copy_from_slice(&idxloc);
        if iprpak != 0 {
            let a20 = |s: String| {
                let s: String = s.trim().chars().take(20).collect();
                format!("{s:>20}")
            };
            for i in 0..nhfb {
                write_line(
                    iout,
                    format!(
                        "{}{}{}{}",
                        fmt_i(10, i as i64 + 1),
                        a20(cell_of(noden[i])),
                        a20(cell_of(nodem[i])),
                        pg(15, 6, hydchr[i])
                    )
                    .as_bytes(),
                );
            }
        }
        write_line(
            iout,
            format!("   {nhfb} HFBs READ FOR STRESS PERIOD {kper}").as_bytes(),
        );
        write_line(iout, b" END READING HFB DATA");
        // put the barriers in the saturated conductances
        let inewton: i32 = store.scalar(&hfb, "INEWTON");
        let b = HfbBarriers {
            noden: &noden,
            nodem: &nodem,
            idxloc: &idxloc,
            hydchr: &hydchr,
        };
        hfb_condsat_modify(&g, &b, inewton, condsat, &mut csatsav[..nhfb]);
        warnings = excluded;
        true
    });
    for w in warnings {
        store_warning(&w);
    }
    ran
}

/// Read the cells with a starting effective stress of the stress period,
/// if CSUB has a period block for it, and write them to the listing file
/// when CSUB prints its input (csub_rp); the Fortran then runs the CSUB
/// observations of the period (CSUB_RP_OBS). Returns false, for the
/// Fortran to run the stage and report the error, when a cell is not in
/// the grid.
unsafe fn csub_rp(h: &GwfModel) -> bool {
    let input = h.input("CSUB");
    if input.is_empty() {
        return false;
    }
    let csub = format!("{}/CSUB", h.path);
    let dis = format!("{}/DIS", h.path);
    let distype = h.distype;
    with_store(|store| unsafe {
        let iout: i32 = store.scalar(&csub, "IOUT");
        let kper: i32 = store.scalar("TDIS", "KPER");
        if store.scalar::<i32>(input, "IPER") != kper {
            write_line(iout, b"");
            write_line(iout, b" REUSING CSUBS FROM LAST STRESS PERIOD");
            return true;
        }
        let nb_input = store.data_of(input, "NBOUND") as *const i32;
        let nbound = if nb_input.is_null() {
            store.scalar::<i32>(&csub, "NBOUND")
        } else {
            *nb_input
        };
        let nb = nbound.max(0) as usize;
        let maxsig0 = store.len_of(&csub, "NODELISTSIG0");
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nodesuser = store.scalar::<i32>(&dis, "NODESUSER").max(0) as usize;
        let ndim = store.len_of(&dis, "MSHAPE");
        let mshape = values(store.data_of(&dis, "MSHAPE") as *const i32, ndim).to_vec();
        let reduced = nodes < nodesuser;
        let nodereduced = if reduced {
            values(store.data_of(&dis, "NODEREDUCED") as *const i32, nodesuser)
        } else {
            &[]
        };
        let nodeuser = if reduced {
            values(store.data_of(&dis, "NODEUSER") as *const i32, nodes)
        } else {
            &[]
        };
        let cellids = values(store.data_of(input, "CELLID") as *const i32, ndim * nb);
        let sig0 = values(store.data_of(input, "SIG0") as *const f64, nb);
        // the reduced node of each cell, 0 for an inactive cell
        let mut noders = Vec::with_capacity(nb);
        for n in 0..nb {
            let c = &cellids[n * ndim..(n + 1) * ndim];
            let nodeu = match mshape.as_slice() {
                [nlay, nrow, ncol] => get_node(c[0], c[1], c[2], *nlay, *nrow, *ncol),
                [nlay, ncpl] => get_node(c[0], 1, c[1], *nlay, 1, *ncpl),
                _ => c[0],
            };
            if nodeu < 1 || nodeu as usize > nodesuser {
                return false;
            }
            noders.push(if reduced {
                nodereduced[nodeu as usize - 1]
            } else {
                nodeu
            });
        }
        if nb > maxsig0 {
            return false;
        }
        *(store.data_of(&csub, "NBOUND") as *mut i32) = nbound;
        let nodelistsig0 = values_mut(store.data_of(&csub, "NODELISTSIG0") as *mut i32, maxsig0);
        let iprpak: i32 = store.scalar(&csub, "IPRPAK");
        let mut t = (iprpak != 0).then(|| {
            let title = format!(
                "CSUB PACKAGE (CSUB) DATA FOR PERIOD {}",
                fmt_i(6, kper as i64)
            );
            let mut t = Table::new(
                title.as_bytes(),
                TableOptions {
                    maxbound: 1,
                    ntableterm: 2,
                    transient: false,
                    lineseparator: true,
                    sep: b' ',
                    finalize: false,
                },
            );
            let pad = |s: &str| format!("{s:<300}");
            let _ = t.initialize_column(pad("CELLID").as_bytes(), 20, TABCENTER);
            let _ = t.initialize_column(pad("SIG0").as_bytes(), 15, TABLEFT);
            t
        });
        let (nrow, ncol) = match mshape.as_slice() {
            [_, nrow, ncol] => (*nrow as usize, *ncol as usize),
            [_, ncpl] => (1, *ncpl as usize),
            _ => (1, 1),
        };
        for n in 0..nb {
            let noder = noders[n];
            if noder <= 0 {
                continue;
            }
            nodelistsig0[n] = noder;
            if let Some(t) = t.as_mut() {
                let nodeu = if reduced {
                    nodeuser[noder as usize - 1]
                } else {
                    noder
                };
                let cell = nodeu_to_string(distype, nrow, ncol, nodeu as usize);
                let cell: String = cell.chars().take(20).collect();
                let _ = t.add_string(format!("{cell:<20}").as_bytes());
                let _ = t.add_real(sig0[n]);
            }
        }
        if let Some(mut t) = t {
            t.finalize_table();
            write_records(&mut t, iout);
        }
        true
    })
}

/// When MVR has no period block for the stress period, the movers of the
/// last one are used again (mvr_rp); returns false, for the Fortran to
/// read the movers, when it has one.
unsafe fn mvr_reuse(h: &GwfModel) -> bool {
    let input = h.input("MVR");
    if input.is_empty() {
        return false;
    }
    let mvr = format!("{}/MVR", h.path);
    with_store(|store| unsafe {
        if store.scalar::<i32>(&mvr, "INUNIT") == 0 {
            return true;
        }
        let kper: i32 = store.scalar("TDIS", "KPER");
        if store.scalar::<i32>(input, "IPER") == kper {
            return false;
        }
        let iout: i32 = store.scalar(&mvr, "IOUT");
        write_line(iout, b"");
        write_line(iout, b" REUSING MVRS FROM LAST STRESS PERIOD");
        true
    })
}

/// The user node number of layer `ilay`, row `irow`, and column `icol` of a
/// grid of `nlay` layers of `nrow` rows and `ncol` columns, or -1 when there
/// is no such cell (get_node).
fn get_node(ilay: i32, irow: i32, icol: i32, nlay: i32, nrow: i32, ncol: i32) -> i32 {
    let inside = |c: i32, n: i32| c > 0 && c <= n;
    if inside(ilay, nlay) && inside(irow, nrow) && inside(icol, ncol) {
        icol + ncol * (irow - 1) + (ilay - 1) * nrow * ncol
    } else {
        -1
    }
}

/// The output control of a GWF model, as Rust reads its period blocks.
pub struct GwfOc {
    input: String,
    cnames: Vec<String>,
    psms: Vec<*mut PrintSaveManager>,
    idataun: Vec<i32>,
}

/// Set the output control of the model: its input context memory path and
/// the `n` variables it controls, each a name of `lencname` characters in
/// `cnames`, a print/save manager in `psms`, and a save unit in `idataun`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_oc(
    h: &mut GwfModel,
    input: *const c_char,
    n: i32,
    lencname: i32,
    cnames: *const u8,
    psms: *const *mut PrintSaveManager,
    idataun: *const i32,
) {
    let n = n.max(0) as usize;
    let len = lencname.max(0) as usize;
    unsafe {
        let chars = values(cnames, n * len);
        h.oc = Some(GwfOc {
            input: CStr::from_ptr(input).to_str().unwrap_or("").to_string(),
            cnames: chars
                .chunks(len.max(1))
                .map(|c| String::from_utf8_lossy(c).trim_end().to_string())
                .collect(),
            psms: values(psms, n).to_vec(),
            idataun: values(idataun, n).to_vec(),
        });
    }
}

/// Read the output control period block of the stress period, if it has
/// one, into the print/save managers, writing the settings to the listing
/// file (oc_rp); returns false, for the Fortran to run the stage and report
/// the error, when a setting has one.
unsafe fn oc_rp(h: &GwfModel) -> bool {
    let Some(oc) = &h.oc else {
        return false;
    };
    if oc.input.is_empty() {
        return true;
    }
    let path = format!("{}/OC", h.path);
    with_store(|store| unsafe {
        let iout: i32 = store.scalar(&path, "IOUT");
        let kper: i32 = store.scalar("TDIS", "KPER");
        let iper: i32 = store.scalar(&oc.input, "IPER");
        if iper != kper {
            write_line(iout, b"");
            write_line(
                iout,
                format!(
                    " OUTPUT CONTROL FOR STRESS PERIOD {kper} IS REPEATED USING SETTINGS FROM A PREVIOUS STRESS PERIOD."
                )
                .as_bytes(),
            );
            return true;
        }
        let nlist = store.scalar::<i32>(&oc.input, "NBOUND").max(0) as usize;
        let actions = store.strings(&oc.input, "OCACTION");
        let rtypes = store.strings(&oc.input, "RTYPE");
        let settings = store.strings(&oc.input, "SETTING");
        if actions.len() < nlist || rtypes.len() < nlist || settings.len() < nlist {
            return false;
        }
        let rows: Vec<OcRow> = (0..nlist)
            .map(|n| OcRow {
                action: actions[n].clone(),
                rtype: rtypes[n].clone(),
                setting: settings[n].clone(),
            })
            .collect();
        let Some((psms, lines)) = period_settings(&oc.cnames, &oc.idataun, &rows) else {
            return false;
        };
        let p = store.data_of(&path, "IPEROC") as *mut i32;
        if !p.is_null() {
            *p = iper;
        }
        write_line(iout, b"");
        write_line(
            iout,
            format!(" BEGIN READING OUTPUT CONTROL FOR STRESS PERIOD {iper}").as_bytes(),
        );
        for l in lines {
            write_line(iout, l.as_bytes());
        }
        for (to, from) in oc.psms.iter().zip(psms) {
            if !to.is_null() {
                **to = from;
            }
        }
        write_line(iout, b"");
        write_line(
            iout,
            format!(" END READING OUTPUT CONTROL FOR STRESS PERIOD {iper}").as_bytes(),
        );
        true
    })
}

/// Set the input context memory path of the model's package of type
/// `ftype` (such as STO or HFB).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_input(h: &mut GwfModel, ftype: *const c_char, path: *const c_char) {
    let text = |p: *const c_char| {
        unsafe { CStr::from_ptr(p) }
            .to_str()
            .unwrap_or("")
            .to_string()
    };
    let (ftype, path) = (text(ftype), text(path));
    h.inputs.retain(|(f, _)| *f != ftype);
    h.inputs.push((ftype, path));
}

impl GwfModel {
    /// The input context memory path of the package of type `ftype`, empty
    /// when the model has none.
    fn input(&self, ftype: &str) -> &str {
        self.inputs
            .iter()
            .find(|(f, _)| f == ftype)
            .map_or("", |(_, p)| p.as_str())
    }
}

/// Save the storage properties of the last time step when TVS changes
/// them, read the storage type of the stress period, steady state or
/// transient, when the STO package has a period block for it, writing it
/// to the listing file, and read the period input of its TVS package
/// (sto_rp); returns false, for the Fortran to run the stage, when the
/// storage type is not known or TVS reads time series, or Rust cannot find
/// the arrays.
unsafe fn sto_rp(h: &mut GwfModel) -> bool {
    let sto = format!("{}/STO", h.path);
    let dis = format!("{}/DIS", h.path);
    let input = h.input("STO").to_string();
    let tvs_input = h.input("TVS").to_string();
    let tv = format!("{}/TVS", h.path);
    let path = h.path.clone();
    let distype = h.distype;
    let mut tracked = std::mem::take(&mut h.tvs_tracked);
    let found = with_store(|store| unsafe {
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nu = store.scalar::<i32>(&dis, "NODESUSER").max(0) as usize;
        let intvs: i32 = store.scalar(&sto, "INTVS");
        let integratechanges: i32 = store.scalar(&sto, "INTEGRATECHANGES");
        let iusesy: i32 = store.scalar(&sto, "IUSESY");
        if input.is_empty()
            || (intvs != 0
                && (tvs_input.is_empty()
                    || store.len_of(&tvs_input, "TS6_FILENAME") > 0
                    || ["SS", "SY"]
                        .iter()
                        .any(|v| store.len_of(&tvs_input, v) < nu)))
            || ["SS", "SY"].iter().any(|v| store.len_of(&sto, v) < nodes)
            || (integratechanges != 0
                && (store.len_of(&sto, "OLDSS") < nodes
                    || (iusesy == 1 && store.len_of(&sto, "OLDSY") < nodes)))
        {
            return None;
        }
        let kper: i32 = store.scalar("TDIS", "KPER");
        let inunit: i32 = store.scalar(&sto, "INUNIT");
        let period = inunit > 0 && store.scalar::<i32>(&input, "IPER") == kper;
        let iss = match store.string(&input, "STORAGE").as_str() {
            _ if !period => 0,
            "STEADY-STATE" => 1,
            "TRANSIENT" => 0,
            _ => return None,
        };
        // the storage properties of the last time step
        if integratechanges != 0 {
            let ss = values(store.data_of(&sto, "SS") as *const f64, nodes).to_vec();
            values_mut(store.data_of(&sto, "OLDSS") as *mut f64, nodes).copy_from_slice(&ss);
            if iusesy == 1 {
                let sy = values(store.data_of(&sto, "SY") as *const f64, nodes).to_vec();
                values_mut(store.data_of(&sto, "OLDSY") as *mut f64, nodes).copy_from_slice(&sy);
            }
        }
        let mut errors = Vec::new();
        if inunit <= 0 {
            return Some((errors, false));
        }
        if period {
            let iout: i32 = store.scalar(&sto, "IOUT");
            write_line(iout, b"");
            write_line(iout, b"");
            write_line(iout, b" PROCESSING STORAGE PERIOD DATA");
            let p = store.data_of(&path, "ISS") as *mut i32;
            if !p.is_null() {
                *p = iss;
            }
            write_line(iout, b" END PROCESSING STORAGE PERIOD DATA");
            write_line(iout, b"");
            write_line(iout, b"");
            let css = if iss == 1 {
                "STEADY-STATE"
            } else {
                "TRANSIENT"
            };
            write_line(iout, format!(" STRESS PERIOD {kper} IS {css}").as_bytes());
            write_line(iout, b"");
        }
        // TVS has its own period blocks
        if intvs == 0 {
            return Some((errors, false));
        }
        let Some(rows) = tv_period(store, &dis, distype, &tvs_input, &mut tracked, &mut errors)
        else {
            return Some((errors, false));
        };
        let mut t = Tvs {
            iusesy,
            ss: values_mut(store.data_of(&sto, "SS") as *mut f64, nodes),
            sy: values_mut(store.data_of(&sto, "SY") as *mut f64, nodes),
            ss_src: values(store.data_of(&tvs_input, "SS") as *const f64, nu),
            sy_src: values(store.data_of(&tvs_input, "SY") as *const f64, nu),
        };
        let mut status = vec![0; 2 * rows.nodeu.len()];
        t.apply_changes(&rows.nodeu, &rows.node, &mut status);
        let vals = [&*t.ss, &*t.sy];
        let iout: i32 = store.scalar(&tv, "IOUT");
        let iprpak: i32 = store.scalar(&tv, "IPRPAK");
        for i in 0..rows.nodeu.len() {
            for (j, var) in ["SS", "SY"].into_iter().enumerate() {
                tv_message(
                    status[2 * i + j],
                    "TVS",
                    var,
                    &rows.cells[i],
                    rows.node[i],
                    |n| vals[j][n],
                    (kper, iout, iprpak),
                    &mut errors,
                );
            }
        }
        Some((errors, true))
    });
    h.tvs_tracked = tracked;
    match found {
        Some((errors, synced)) => {
            tv_errors(&errors, synced, &tv);
            true
        }
        None => false,
    }
}

/// Read the period input of UZF package `i` (0-based), when it has a
/// period block for this period (uzf_rp): check each row's UZF cell, write
/// the PRINT_INPUT table, and then set the waves of each cell at the start
/// of a transient simulation or after a steady-state first period, and the
/// starting water contents. Rust stores the errors and terminates as the
/// Fortran does; returns false, for the Fortran to run the stage, when
/// Rust cannot find the package's arrays.
unsafe fn uzf_rp(h: &GwfModel, i: usize) -> bool {
    let (Some((pkg, input)), Some((text, packname)), Some(ftype)) =
        (h.bnd_paths.get(i), h.bnd_names.get(i), h.bnd_ftypes.get(i))
    else {
        return false;
    };
    let dis = format!("{}/DIS", h.path);
    let model = &h.path;
    let distype = h.distype;
    // the period rows, checked, and the PRINT_INPUT table
    let first = with_store(|store| unsafe {
        let nodes = store.scalar::<i32>(pkg, "NODES").max(0) as usize;
        let ietflag: i32 = store.scalar(pkg, "IETFLAG");
        let mut names = vec!["FINF"];
        if ietflag != 0 {
            names.extend(["PET", "EXTDP", "EXTWC"]);
            if ietflag == 2 {
                names.extend(["HA", "HROOT", "ROOTACT"]);
            }
        }
        if uzf_cells_from_store(store, pkg).is_none_or(|a| a.ncells as usize != nodes)
            || ["WCNEW", "IGWFNODE"]
                .iter()
                .any(|v| store.len_of(pkg, v) < nodes)
            || names.iter().any(|v| store.len_of(input, v) < nodes)
        {
            return None;
        }
        let kper: i32 = store.scalar("TDIS", "KPER");
        let maxbound: i32 = store.scalar(pkg, "MAXBOUND");
        let iss: i32 = store.scalar(model, "ISS");
        for (name, v) in [("NBOUND", maxbound), ("ISSFLAG", iss)] {
            let p = store.data_of(pkg, name) as *mut i32;
            if !p.is_null() {
                *p = v;
            }
        }
        let iout: i32 = store.scalar(pkg, "IOUT");
        let mut errors = Vec::new();
        if store.scalar::<i32>(input, "IPER") != kper {
            write_line(iout, b"");
            write_line(
                iout,
                format!(" REUSING {}S FROM LAST STRESS PERIOD", ftype.trim()).as_bytes(),
            );
            return Some((errors, false));
        }
        let nlist = store.scalar::<i32>(input, "NBOUND").max(0) as usize;
        let ifno = values(store.data_of(input, "IFNO") as *const i32, nlist).to_vec();
        let iprpak: i32 = store.scalar(pkg, "IPRPAK");
        let named = store.scalar::<i32>(pkg, "INAMEDBOUND") == 1;
        let boundnames = if iprpak != 0 && named {
            store.strings(pkg, "BOUNDNAME")
        } else {
            Vec::new()
        };
        let igwfnode = values(store.data_of(pkg, "IGWFNODE") as *const i32, nodes).to_vec();
        let columns: Vec<Vec<f64>> = names
            .iter()
            .map(|v| values(store.data_of(input, v) as *const f64, nodes).to_vec())
            .collect();
        let nodesuser = store.scalar::<i32>(&dis, "NODESUSER").max(0) as usize;
        let ndis = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nodeuser = if ndis < nodesuser {
            values(store.data_of(&dis, "NODEUSER") as *const i32, ndis).to_vec()
        } else {
            Vec::new()
        };
        let ndim = store.len_of(&dis, "MSHAPE");
        let mshape = values(store.data_of(&dis, "MSHAPE") as *const i32, ndim).to_vec();
        let (nrow, ncol) = match mshape.as_slice() {
            [_, nrow, ncol] => (*nrow as usize, *ncol as usize),
            [_, ncpl] => (1, *ncpl as usize),
            _ => (1, 1),
        };
        let tag = format!(
            "{} PACKAGE ({}) DATA FOR PERIOD {kper}",
            text.trim(),
            packname.trim()
        );
        let mut rows = Vec::new();
        for &n in &ifno {
            if n < 1 || n as usize > nodes {
                errors.push(format!(
                    "{tag}: UZFNO {n} must be greater than 0 and less than or equal to {nodes}."
                ));
                continue;
            }
            if iprpak == 0 {
                continue;
            }
            let k = n as usize - 1;
            let node = igwfnode[k];
            let cellid = if node > 0 {
                let nodeu = if nodeuser.is_empty() {
                    node
                } else {
                    nodeuser[node as usize - 1]
                };
                nodeu_to_string(distype, nrow, ncol, nodeu as usize)
            } else {
                "none".to_string()
            };
            rows.push(UzfPeriodRow {
                n,
                cellid,
                values: columns.iter().map(|c| c[k]).collect(),
                boundname: named.then(|| boundnames.get(k).cloned().unwrap_or_default()),
            });
        }
        if iprpak != 0 {
            let mut t = uzf_period_table(text, packname, kper, ietflag, named, &rows);
            write_records(&mut t, iout);
        }
        Some((errors, true))
    });
    let Some((errors, period)) = first else {
        return false;
    };
    for e in &errors {
        store_error(e);
    }
    if period && count_errors() > 0 {
        let fname = with_store(|store| store.string(pkg, "INPUT_FNAME"));
        store_error_filename(fname.trim());
    }
    // the waves and starting water contents
    with_store(|store| unsafe {
        let kper: i32 = store.scalar("TDIS", "KPER");
        let issflag: i32 = store.scalar(pkg, "ISSFLAG");
        let issflagold: i32 = store.scalar(pkg, "ISSFLAGOLD");
        let Some(a) = uzf_cells_from_store(store, pkg) else {
            return;
        };
        let nodes = a.ncells.max(0) as usize;
        let mut cells = uzf_cells(&a);
        if (issflag == 0 && kper == 1) || (kper == 2 && issflagold == 1) {
            for n in 0..nodes {
                cells.setwaves(n);
            }
        }
        if kper == 1 {
            let wcnew = values_mut(store.data_of(pkg, "WCNEW") as *mut f64, nodes);
            for (n, wc) in wcnew.iter_mut().enumerate() {
                *wc = cells.get_wcnew(n);
            }
        }
        let p = store.data_of(pkg, "ISSFLAGOLD") as *mut i32;
        if !p.is_null() {
            *p = issflag;
        }
    });
    true
}

/// The lake settings of a LAK period that must not be negative.
const LAK_NONNEG: [&str; 5] = ["RAINFALL", "EVAPORATION", "RUNOFF", "INFLOW", "WITHDRAWAL"];
/// The outlet settings of a LAK period.
const LAK_OUTLET: [&str; 5] = ["RATE", "INVERT", "WIDTH", "ROUGH", "SLOPE"];

/// Read the period input of LAK package `i` (0-based) (lak_rp): when the
/// input has a period block, check each row's lake or outlet, set each
/// lake's STATUS and IBOUND, mark the outlets whose INVERT, WIDTH, ROUGH,
/// or SLOPE the period sets, write the PRINT_INPUT table, store the errors
/// and terminate as the Fortran does, and set the lake stage, conductance,
/// and bottom of each connection and, with a mover, the lake of each
/// outlet; in every period, set the node and bottom of each connection.
/// Returns false, for the Fortran to run the stage, when Rust cannot find
/// the package's arrays, or when PRINT_INPUT would print the value of a
/// lake or outlet that is not in the package.
unsafe fn lak_rp(h: &GwfModel, i: usize) -> bool {
    let (Some((pkg, input)), Some((text, packname)), Some(ftype)) =
        (h.bnd_paths.get(i), h.bnd_names.get(i), h.bnd_ftypes.get(i))
    else {
        return false;
    };
    let dis = format!("{}/DIS", h.path);
    let model = &h.path;
    let first = with_store(|store| unsafe {
        let nlakes = store.scalar::<i32>(pkg, "NLAKES").max(0) as usize;
        let noutlets = store.scalar::<i32>(pkg, "NOUTLETS").max(0) as usize;
        let maxbound: i32 = store.scalar(pkg, "MAXBOUND");
        let nconn = maxbound.max(0) as usize;
        let ncolbnd = store.scalar::<i32>(pkg, "NCOLBND").max(0) as usize;
        let imover: i32 = store.scalar(pkg, "IMOVER");
        let iimplicit: i32 = store.scalar(pkg, "IIMPLICIT");
        // where the lakes' IBOUND is
        let (ibpath, iboff) = if iimplicit == 0 {
            (pkg.as_str(), 0)
        } else {
            let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
            let ioffset = store.scalar::<i32>(pkg, "IOFFSET").max(0) as usize;
            (model.as_str(), nodes + ioffset)
        };
        let short = |store: &MemoryStore, path: &str, names: &[&str], n: usize| {
            names.iter().any(|v| store.len_of(path, v) < n)
        };
        if ncolbnd < 3
            || store.len_of(pkg, "BOUND") < ncolbnd * nconn
            || store.len_of(pkg, "IDXLAKECONN") < nlakes + 1
            || store.len_of(ibpath, "IBOUND") < iboff + nlakes
            || short(
                store,
                pkg,
                &["NODELIST", "GWFCONN", "SATCOND", "BELEV"],
                nconn,
            )
            || short(store, pkg, &["XNEWPAK", "STATUS"], nlakes)
            || short(
                store,
                pkg,
                &["INVERT_SET", "WIDTH_SET", "ROUGH_SET", "SLOPE_SET"],
                noutlets,
            )
            || short(store, input, &["STAGE"], nlakes)
            || short(store, input, &LAK_NONNEG, nlakes)
            || short(store, input, &LAK_OUTLET, noutlets)
            || (imover == 1 && short(store, pkg, &["IPRMAP", "LAKEIN"], noutlets))
        {
            return None;
        }
        let idx = values(store.data_of(pkg, "IDXLAKECONN") as *const i32, nlakes + 1);
        if idx[0] < 1 || idx.windows(2).any(|w| w[1] < w[0]) || idx[nlakes] as usize - 1 > nconn {
            return None;
        }
        let kper: i32 = store.scalar("TDIS", "KPER");
        let iout: i32 = store.scalar(pkg, "IOUT");
        if store.scalar::<i32>(input, "IPER") != kper {
            let p = store.data_of(pkg, "NBOUND") as *mut i32;
            if !p.is_null() {
                *p = maxbound;
            }
            write_line(iout, b"");
            write_line(
                iout,
                format!(" REUSING {}S FROM LAST STRESS PERIOD", ftype.trim()).as_bytes(),
            );
            return Some((Vec::new(), false));
        }
        let nlist = store.scalar::<i32>(input, "NBOUND").max(0) as usize;
        if store.len_of(input, "IFNO") < nlist {
            return None;
        }
        let ifno = values(store.data_of(input, "IFNO") as *const i32, nlist).to_vec();
        let settings = store.strings(input, "SETTING");
        let status = store.strings(input, "STATUS");
        let naux: i32 = store.scalar(pkg, "NAUX");
        let iprpak: i32 = store.scalar(pkg, "IPRPAK");
        let (auxname, auxval) = if naux > 0 {
            let n = store.len_of(input, "AUXVAL");
            (
                store.strings(input, "AUXNAME"),
                values(store.data_of(input, "AUXVAL") as *const f64, n).to_vec(),
            )
        } else {
            (Vec::new(), Vec::new())
        };
        if settings.len() < nlist
            || status.len() < nlist
            || (naux > 0 && (auxname.len() < nlist || auxval.len() < nlist))
        {
            return None;
        }
        // PRINT_INPUT prints a lake's or outlet's value only for one in
        // the package; the Fortran also prints the last auxiliary value of
        // any earlier row for a row with a lake not in the package
        if iprpak != 0 {
            let outside = ifno.iter().zip(&settings).any(|(&n, s)| {
                let s = s.trim();
                let nmax = if LAK_OUTLET.contains(&s) {
                    noutlets
                } else if s == "STAGE" || LAK_NONNEG.contains(&s) || s == "PERIOD_AUXILIARY" {
                    nlakes
                } else {
                    return false;
                };
                n < 1 || n as usize > nmax || (s == "PERIOD_AUXILIARY" && naux == 0)
            });
            if outside {
                return None;
            }
        }
        let p = store.data_of(pkg, "NBOUND") as *mut i32;
        if !p.is_null() {
            *p = maxbound;
        }
        let p = store.data_of(pkg, "CHECK_ATTR") as *mut i32;
        if !p.is_null() {
            *p = 1;
        }
        let mut lake_status = store.strings(pkg, "STATUS");
        let ibound = values_mut(
            (store.data_of(ibpath, "IBOUND") as *mut i32).add(iboff),
            nlakes,
        );
        let lake_values = |store: &mut MemoryStore, name: &str, n: usize| {
            values(store.data_of(input, name) as *const f64, n).to_vec()
        };
        let stage = lake_values(store, "STAGE", nlakes);
        let mut errors = Vec::new();
        let mut rows = Vec::new();
        for (n, &itemno) in ifno.iter().enumerate() {
            let setting = settings[n].trim();
            let mut word = String::new();
            let mut auxvaldbl = 0.0;
            let lake = (itemno >= 1 && itemno as usize <= nlakes).then(|| itemno as usize - 1);
            if setting == "STATUS" {
                word = status[n].trim_end().to_string();
                let bad = lak_check_valid(itemno, nlakes, noutlets);
                if let (None, Some(k)) = (&bad, lake) {
                    match word.as_str() {
                        "CONSTANT" => ibound[k] = -1,
                        "INACTIVE" => ibound[k] = 0,
                        "ACTIVE" => ibound[k] = 1,
                        _ => errors.push(format!(
                            "Unknown {} STATUS keyword: {word}.",
                            text.trim_end()
                        )),
                    }
                    lake_status[k] = word.clone();
                }
                errors.extend(bad);
            }
            if setting == "STAGE" {
                errors.extend(lak_check_valid(itemno, nlakes, noutlets));
            }
            let mut value = None;
            if LAK_NONNEG.contains(&setting) {
                let v = lake_values(store, setting, nlakes);
                match lak_check_valid(itemno, nlakes, noutlets) {
                    Some(e) => errors.push(e),
                    None => {
                        if let Some(k) = lake {
                            value = Some(v[k]);
                            if v[k] < DZERO {
                                errors.push(format!(
                                    "Lake {itemno} was assigned a {} value of {}. Value must be positive.",
                                    setting.to_lowercase(),
                                    g0(v[k])
                                ));
                            }
                        }
                    }
                }
            }
            if LAK_OUTLET.contains(&setting) {
                let bad = lak_check_valid(-itemno, nlakes, noutlets);
                if bad.is_none() && itemno >= 1 && itemno as usize <= noutlets {
                    let k = itemno as usize - 1;
                    let flag = match setting {
                        "INVERT" => Some("INVERT_SET"),
                        "WIDTH" => Some("WIDTH_SET"),
                        "ROUGH" => Some("ROUGH_SET"),
                        "SLOPE" => Some("SLOPE_SET"),
                        _ => None,
                    };
                    if let Some(flag) = flag {
                        values_mut(store.data_of(pkg, flag) as *mut i32, noutlets)[k] = 1;
                    }
                }
                errors.extend(bad);
                if iprpak != 0 {
                    value = Some(lake_values(store, setting, noutlets)[itemno as usize - 1]);
                }
            }
            if naux > 0 && setting == "PERIOD_AUXILIARY" && lake.is_some() {
                word = auxname[n].trim_end().to_string();
                auxvaldbl = auxval[n];
            }
            if iprpak == 0 {
                continue;
            }
            let blank = || LakTerm::Text(" ".to_string());
            let values = match setting {
                "STATUS" => [LakTerm::Text(word), blank()],
                "STAGE" => [LakTerm::Real(stage[itemno as usize - 1]), blank()],
                "PERIOD_AUXILIARY" => [LakTerm::Text(word), LakTerm::Real(auxvaldbl)],
                _ => match value {
                    Some(v) => [LakTerm::Real(v), blank()],
                    None => [blank(), blank()],
                },
            };
            let keyword = if setting == "PERIOD_AUXILIARY" {
                "AUXILIARY"
            } else {
                setting
            };
            rows.push(LakPeriodRow {
                itemno,
                keyword: keyword.to_string(),
                values,
            });
        }
        store.set_strings(pkg, "STATUS", &lake_status);
        if iprpak != 0 {
            let mut t = lak_period_table(text, packname, kper, &rows);
            write_records(&mut t, iout);
        }
        Some((errors, true))
    });
    let Some((errors, period)) = first else {
        return false;
    };
    for e in &errors {
        store_error(e);
    }
    if period && count_errors() > 0 {
        let fname = with_store(|store| store.string(pkg, "INPUT_FNAME"));
        store_error_filename(fname.trim());
    }
    // the connections' bound values
    with_store(|store| unsafe {
        let nlakes = store.scalar::<i32>(pkg, "NLAKES").max(0) as usize;
        let noutlets = store.scalar::<i32>(pkg, "NOUTLETS").max(0) as usize;
        let nconn = store.scalar::<i32>(pkg, "MAXBOUND").max(0) as usize;
        let ncolbnd = store.scalar::<i32>(pkg, "NCOLBND").max(0) as usize;
        let idx = values(store.data_of(pkg, "IDXLAKECONN") as *const i32, nlakes + 1).to_vec();
        let gwfconn = values(store.data_of(pkg, "GWFCONN") as *const i32, nconn).to_vec();
        let belev = values(store.data_of(pkg, "BELEV") as *const f64, nconn).to_vec();
        let nodelist = values_mut(store.data_of(pkg, "NODELIST") as *mut i32, nconn);
        let bound = values_mut(store.data_of(pkg, "BOUND") as *mut f64, ncolbnd * nconn);
        if period {
            let xnewpak = values(store.data_of(pkg, "XNEWPAK") as *const f64, nlakes).to_vec();
            let satcond = values(store.data_of(pkg, "SATCOND") as *const f64, nconn).to_vec();
            for n in 0..nlakes {
                for j in (idx[n] - 1) as usize..(idx[n + 1] - 1) as usize {
                    bound[j * ncolbnd] = xnewpak[n];
                    bound[j * ncolbnd + 1] = satcond[j];
                }
            }
            if store.scalar::<i32>(pkg, "IMOVER") == 1 {
                let lakein = values(store.data_of(pkg, "LAKEIN") as *const i32, noutlets).to_vec();
                values_mut(store.data_of(pkg, "IPRMAP") as *mut i32, noutlets)
                    .copy_from_slice(&lakein);
            }
        }
        for n in 0..nlakes {
            for j in (idx[n] - 1) as usize..(idx[n + 1] - 1) as usize {
                nodelist[j] = gwfconn[j];
                bound[j * ncolbnd + 2] = belev[j];
            }
        }
    });
    true
}

/// The boundary package reads its period input as arrays (READASARRAYS).
const BND_ARRAYS: i32 = 1;
/// The boundary package reads user node numbers (READARRAYGRID).
const BND_ARRAYGRID: i32 = 2;
/// The boundary package is list based (BndExtType).
const BND_EXT: i32 = 4;
/// The boundary package has observations.
const BND_OBS: i32 = 8;

/// Set how each of the `n` boundary packages reads its period input, and
/// where RCH and EVT keep the cells on top of their boundaries (null for
/// other packages and with FIXED_CELL).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_bnd_flags(
    h: &mut GwfModel,
    n: i32,
    flags: *const i32,
    tops: *const *mut i32,
) {
    let n = n.max(0) as usize;
    h.bnd_flags = unsafe { values(flags, n) }.to_vec();
    h.bnd_tops = unsafe { std::slice::from_raw_parts(tops, n) }.to_vec();
}

/// Read the boundaries of the stress period of boundary package `i`
/// (0-based), if its input has them: their number, node list, and names,
/// for CHD the cells' IBOUND, and for RCH and EVT the cells on top of
/// each boundary (bnd_rp, rch_rp, evt_rp). Rust reads CHD, WEL, GHB, RIV,
/// and DRN list input (with viscosity, the conductances read are kept in
/// CONDINPUT), and RCH and EVT list or array
/// input; returns false, for the Fortran to read, for other packages or
/// input, or when the input has an error the Fortran reports: a cell not
/// in the active grid or already a constant head, a layer number not in
/// the grid, or EVT depth proportions that do not increase from 0 to 1.
unsafe fn bnd_rp(h: &GwfModel, i: usize) -> bool {
    let (Some((pkg, input)), Some(ftype)) = (h.bnd_paths.get(i), h.bnd_ftypes.get(i)) else {
        return false;
    };
    let flags = h.bnd_flags.get(i).copied().unwrap_or(0);
    let top = h.bnd_tops.get(i).copied().unwrap_or(std::ptr::null_mut());
    if ftype == "UZF" {
        return unsafe { uzf_rp(h, i) };
    }
    if ftype == "LAK" {
        return unsafe { lak_rp(h, i) };
    }
    let et = matches!(ftype.as_str(), "RCH" | "EVT");
    if !(et || matches!(ftype.as_str(), "CHD" | "WEL" | "GHB" | "RIV" | "DRN"))
        || flags & BND_EXT == 0
        || (flags & BND_ARRAYS != 0 && !(et && matches!(h.distype, DIS | DISV)))
    {
        return false;
    }
    let dis = format!("{}/DIS", h.path);
    with_store(|store| unsafe {
        // with viscosity, GHB, RIV, and DRN keep the conductances read
        let ivsc = if et {
            0
        } else {
            store.scalar::<i32>(pkg, "IVSC")
        };
        if ivsc != 0 && ivsc != 1 {
            return false;
        }
        let kper: i32 = store.scalar("TDIS", "KPER");
        if store.scalar::<i32>(input, "IPER") != kper {
            return true;
        }
        if flags & BND_ARRAYS != 0 {
            return layer_array_rp(store, &dis, pkg, input, ftype, top);
        }
        // the period's boundaries, checked before anything changes
        let nb_input = store.data_of(input, "NBOUND") as *const i32;
        let nb = if nb_input.is_null() {
            store.scalar::<i32>(pkg, "NBOUND")
        } else {
            *nb_input
        };
        let nbu = nb.max(0) as usize;
        let maxbound = store.len_of(pkg, "NODELIST");
        if nbu > maxbound || (ivsc == 1 && store.len_of(pkg, "CONDINPUT") < nbu) {
            return false;
        }
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nodesuser: i32 = store.scalar(&dis, "NODESUSER");
        let nodereduced = if (nodes as i32) < nodesuser {
            values(
                store.data_of(&dis, "NODEREDUCED") as *const i32,
                nodesuser as usize,
            )
        } else {
            &[]
        };
        let mut nodelist = vec![0; nbu];
        let mut status = vec![0; nbu];
        let arraygrid = flags & BND_ARRAYGRID != 0;
        if arraygrid {
            let nodeulist = values(store.data_of(input, "NODEULIST") as *const i32, nbu);
            nodeu_to_nlist(nodeulist, nodereduced, &mut nodelist, &mut status);
        } else {
            let ndim = store.scalar::<i32>(&dis, "NDIM").max(0) as usize;
            let mshape = values(store.data_of(&dis, "MSHAPE") as *const i32, ndim);
            let cellid = values(store.data_of(input, "CELLID") as *const i32, ndim * nbu);
            let mut nodeu = vec![0; nbu];
            cellid_to_nlist(
                cellid,
                mshape,
                nodereduced,
                &mut nodelist,
                &mut nodeu,
                &mut status,
            );
        }
        if status.iter().any(|&st| st != CELL_OK) {
            return false;
        }
        if ftype == "EVT" {
            let nseg = store.scalar::<i32>(pkg, "NSEG").max(1) as usize;
            if nseg > 1 {
                let npx = store.len_of(pkg, "PXDP");
                if npx < (nseg - 1) * nbu {
                    return false;
                }
                let pxdp = values(store.data_of(pkg, "PXDP") as *const f64, npx);
                if !pxdp_valid(pxdp, nseg, nbu) {
                    return false;
                }
            }
        }
        // a constant head cell is marked in IBOUND, and only one package
        // may hold it
        let ibound_new = if ftype == "CHD" {
            let ibound = values(store.data_of(&h.path, "IBOUND") as *const i32, nodes);
            let ibcnum: i32 = store.scalar(pkg, "IBCNUM");
            let nb_old = store.scalar::<i32>(pkg, "NBOUND").max(0) as usize;
            let old = values(store.data_of(pkg, "NODELIST") as *const i32, nb_old);
            let mut ib = ibound.to_vec();
            for &node in old {
                ib[node as usize - 1] = ibcnum;
            }
            for &node in &nodelist {
                let k = node as usize - 1;
                if ib[k] < 0 {
                    return false;
                }
                ib[k] = -ibcnum;
            }
            Some(ib)
        } else {
            None
        };
        // the new boundaries
        *(store.data_of(pkg, "NBOUND") as *mut i32) = nb;
        values_mut(store.data_of(pkg, "NODELIST") as *mut i32, maxbound)[..nbu]
            .copy_from_slice(&nodelist);
        if let Some(ib) = ibound_new {
            values_mut(store.data_of(&h.path, "IBOUND") as *mut i32, nodes).copy_from_slice(&ib);
        }
        if !arraygrid && store.scalar::<i32>(pkg, "INAMEDBOUND") != 0 {
            let names = store.strings(input, "BOUNDNAME");
            store.set_strings(pkg, "BOUNDNAME", &names);
        }
        set_tops(top, &nodelist);
        if ivsc == 1 {
            // the conductances before the viscosity ratio (store_user_cond)
            let cond = values(store.data_of(pkg, "COND") as *const f64, nbu).to_vec();
            values_mut(store.data_of(pkg, "CONDINPUT") as *mut f64, nbu).copy_from_slice(&cond);
        }
        true
    })
}

/// Copy the node list of RCH or EVT into the cells on top of each boundary
/// (set_nodesontop), unless the package has FIXED_CELL (`top` is null).
unsafe fn set_tops(top: *mut i32, nodelist: &[i32]) {
    if !top.is_null() {
        unsafe { values_mut(top, nodelist.len()) }.copy_from_slice(nodelist);
    }
}

/// Read the layer of each boundary of an RCH or EVT package read as arrays,
/// when the period block gives it (layarr_to_nlist): one boundary for each
/// cell of a layer of a DIS or DISV grid. Returns false, for the Fortran to
/// report, when a layer number is not in the grid or MAXBOUND is too small.
unsafe fn layer_array_rp(
    store: &mut MemoryStore,
    dis: &str,
    pkg: &str,
    input: &str,
    ftype: &str,
    top: *mut i32,
) -> bool {
    // read state of the layer array (RS_VALUES or RS_NETCDF when read)
    let state: i32 = unsafe { store.scalar(input, &format!("INI{ftype}")) };
    if state == 1 || state == 3 {
        let ndim = unsafe { store.scalar::<i32>(dis, "NDIM") }.max(0) as usize;
        let mshape = unsafe { values(store.data_of(dis, "MSHAPE") as *const i32, ndim) };
        if mshape.len() < 2 {
            return false;
        }
        let nlay = mshape[0];
        let ncpl: i32 = mshape[1..].iter().product();
        let name = format!("I{ftype}");
        if store.len_of(input, &name) < ncpl.max(0) as usize {
            return false;
        }
        let ilay = unsafe { values(store.data_of(input, &name) as *const i32, ncpl as usize) };
        let nodes = unsafe { store.scalar::<i32>(dis, "NODES") };
        let nodesuser: i32 = unsafe { store.scalar(dis, "NODESUSER") };
        let nodereduced = if nodes < nodesuser {
            unsafe {
                values(
                    store.data_of(dis, "NODEREDUCED") as *const i32,
                    nodesuser as usize,
                )
            }
        } else {
            &[]
        };
        let maxbound = store.len_of(pkg, "NODELIST");
        let Some(nodelist) = layer_array_to_nlist(ilay, nlay, nodereduced, maxbound) else {
            return false;
        };
        unsafe {
            *(store.data_of(pkg, "NBOUND") as *mut i32) = ncpl;
            values_mut(store.data_of(pkg, "NODELIST") as *mut i32, maxbound)
                .copy_from_slice(&nodelist);
        }
    }
    // the cells on top are copied every period the package reads
    let nb = unsafe { store.scalar::<i32>(pkg, "NBOUND") }.max(0) as usize;
    let maxbound = store.len_of(pkg, "NODELIST");
    let nodelist = unsafe { values(store.data_of(pkg, "NODELIST") as *const i32, maxbound) };
    unsafe { set_tops(top, &nodelist[..nb.min(maxbound)]) };
    true
}

/// Write the period's input of boundary package `i` (0-based) to its
/// listing file when the package prints its input (bnd_rp_log); returns
/// false for a package type Rust does not know. The advanced packages
/// write their input as they read it.
unsafe fn log_bnd(h: &GwfModel, i: usize) -> bool {
    let (Some((pkg, input)), Some(ftype)) = (h.bnd_paths.get(i), h.bnd_ftypes.get(i)) else {
        return false;
    };
    let names: &[&str] = match ftype.as_str() {
        "CHD" => &["HEAD"],
        "WEL" => &["Q"],
        "DRN" => &["ELEV", "COND"],
        "GHB" => &["BHEAD", "COND"],
        "RIV" => &["STAGE", "COND", "RBOT"],
        "RCH" => &["RECHARGE"],
        "EVT" => &["SURFACE", "RATE", "DEPTH"],
        "MAW" | "SFR" | "LAK" | "UZF" => return true,
        _ => return false,
    };
    // the column scaled by the auxiliary multiplier
    let scaled = match ftype.as_str() {
        "DRN" | "GHB" | "RIV" | "EVT" => 1,
        _ => 0,
    };
    let dis = format!("{}/DIS", h.path);
    with_store(|store| unsafe {
        if store.scalar::<i32>(pkg, "IPRPAK") == 0 || store.scalar::<i32>(pkg, "ISADVPAK") != 0 {
            return;
        }
        let nb = store.scalar::<i32>(pkg, "NBOUND").max(0) as usize;
        let naux = store.scalar::<i32>(pkg, "NAUX").max(0) as usize;
        let iauxmultcol = store.scalar::<i32>(pkg, "IAUXMULTCOL");
        let iout = store.scalar::<i32>(pkg, "IOUT");
        let listlabel = store.string(pkg, "LISTLABEL");
        let mut auxnames = store.strings(pkg, "AUXNAME");
        auxnames.resize(naux, String::new());
        let boundnames =
            (store.scalar::<i32>(pkg, "INAMEDBOUND") != 0).then(|| store.strings(pkg, "BOUNDNAME"));
        let ndim = store.len_of(&dis, "MSHAPE");
        let mshape = values(store.data_of(&dis, "MSHAPE") as *const i32, ndim).to_vec();
        let nodelist = values(store.data_of(pkg, "NODELIST") as *const i32, nb).to_vec();
        let auxvar = if naux > 0 {
            values(store.data_of(input, "AUXVAR") as *const f64, naux * nb).to_vec()
        } else {
            Vec::new()
        };
        let mut columns = Vec::new();
        for (jj, name) in names.iter().enumerate() {
            let mut c = values(store.data_of(input, name) as *const f64, nb).to_vec();
            if jj == scaled && iauxmultcol > 0 {
                for (ii, v) in c.iter_mut().enumerate() {
                    *v *= auxvar[ii * naux + iauxmultcol as usize - 1];
                }
            }
            columns.push(c);
        }
        let mut t = input_table(&InputList {
            listlabel: &listlabel,
            mshape: &mshape,
            nodelist: &nodelist,
            columns: &columns,
            boundnames: boundnames.as_deref(),
            auxnames: &auxnames,
            auxvar: &auxvar,
        });
        write_records(&mut t, iout);
    });
    true
}

/// Check the values of boundary package `i` (0-based) of a GWF model when
/// Rust checks packages of its type (GHB, RIV, DRN, and CHD; bnd_ck),
/// keeping the errors found; false when the Fortran checks it.
///
/// # Safety
/// The variables of the model's DIS and NPF, the package, and its input
/// context are allocated.
unsafe fn check_bnd(h: &mut GwfModel, i: usize) -> bool {
    let (Some((pkg, input)), Some(ftype)) = (h.bnd_paths.get(i), h.bnd_ftypes.get(i)) else {
        return false;
    };
    if !matches!(ftype.as_str(), "GHB" | "RIV" | "DRN" | "CHD") {
        return false;
    }
    let dis = format!("{}/DIS", h.path);
    let npf = format!("{}/NPF", h.path);
    let distype = h.distype;
    h.messages = with_store(|store| unsafe {
        let nb = store.scalar::<i32>(pkg, "NBOUND").max(0) as usize;
        let naux = store.scalar::<i32>(pkg, "NAUX").max(0) as usize;
        let iauxmultcol: i32 = store.scalar(pkg, "IAUXMULTCOL");
        let nodes = store.scalar::<i32>(&dis, "NODES").max(0) as usize;
        let nodesuser = store.scalar::<i32>(&dis, "NODESUSER").max(0) as usize;
        let (nrow, ncol) = match distype {
            DIS => (
                store.scalar::<i32>(&dis, "NROW").max(1) as usize,
                store.scalar::<i32>(&dis, "NCOL").max(1) as usize,
            ),
            DISV => (1, store.scalar::<i32>(&dis, "NCPL").max(1) as usize),
            _ => (1, 1),
        };
        let mut array =
            |path: &str, name: &str, n: usize| values(store.data_of(path, name) as *const f64, n);
        let auxvar = if naux > 0 {
            array(input, "AUXVAR", naux * nb)
        } else {
            &[]
        };
        let bot = array(&dis, "BOT", nodes);
        let (head, cond, rbot) = match ftype.as_str() {
            "GHB" => (array(input, "BHEAD", nb), array(input, "COND", nb), &[][..]),
            "RIV" => (
                array(input, "STAGE", nb),
                array(input, "COND", nb),
                array(input, "RBOT", nb),
            ),
            "DRN" => (array(input, "ELEV", nb), array(input, "COND", nb), &[][..]),
            _ => (array(input, "HEAD", nb), &[][..], &[][..]),
        };
        let nodeuser = if nodes < nodesuser {
            values(store.data_of(&dis, "NODEUSER") as *const i32, nodes)
        } else {
            &[]
        };
        let iauxddrncol = if ftype == "DRN" {
            store.scalar(pkg, "IAUXDDRNCOL")
        } else {
            0
        };
        let b = Boundaries {
            nodelist: values(store.data_of(pkg, "NODELIST") as *const i32, nb),
            ibound: &[],
            xnew: &[],
            naux,
            iauxmultcol,
            auxvar,
            viscratio: &[],
        };
        let icelltype = values(store.data_of(&npf, "ICELLTYPE") as *const i32, nodes);
        match ftype.as_str() {
            "GHB" => gwf_ghb::check(&b, head, cond, bot, icelltype),
            "RIV" => gwf_riv::check(&b, head, rbot, cond, bot, icelltype),
            "DRN" => {
                let d = Drains {
                    cond,
                    elev: head,
                    iauxddrncol,
                    icubic_scaling: 0,
                };
                gwf_drn::check(&b, &d, bot, icelltype)
            }
            _ => {
                let cell = |n: usize| {
                    let nodeu = if nodeuser.is_empty() {
                        n + 1
                    } else {
                        nodeuser[n] as usize
                    };
                    nodeu_to_string(distype, nrow, ncol, nodeu)
                };
                gwf_chd::check(&b, head, bot, icelltype, &cell)
            }
        }
    });
    true
}

/// The number of errors the last boundary package check Rust ran found.
#[unsafe(no_mangle)]
pub extern "C" fn gwf_rs_message_count(h: &GwfModel) -> i32 {
    h.messages.len() as i32
}

/// Copy error `i` (1-based) of the last boundary package check Rust ran to
/// `out`, at most `len` characters, padded with blanks.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_message(h: &GwfModel, i: i32, out: *mut u8, len: i32) {
    let out = unsafe { values_mut(out, len.max(0) as usize) };
    out.fill(b' ');
    if let Some(m) = h.messages.get((i - 1).max(0) as usize) {
        let n = m.len().min(out.len());
        out[..n].copy_from_slice(&m.as_bytes()[..n]);
    }
}

/// Free a GWF model.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_free(h: *mut GwfModel) {
    if !h.is_null() {
        unsafe { drop(Box::from_raw(h)) }
    }
}

/// Set the stage arguments of a GWF model.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_set(h: &mut GwfModel, a: &GwfModelArgs) {
    unsafe {
        let nbnd = a.p.nbnd.max(0) as usize;
        h.p = std::ptr::read(&a.p);
        h.icalcspdis = if h.p.innpf > 0 {
            let npf = format!("{}/NPF", h.path);
            with_store(|store| store.scalar(&npf, "ICALCSPDIS"))
        } else {
            0
        };
        h.bnd_inewton = copy_all(a.bnd_inewton, nbnd);
        h.bnd_fc = copy_all(a.bnd_fc, nbnd);
        h.bnd_cf = copy_all(a.bnd_cf, nbnd);
        h.wel.clear();
        h.evt.clear();
        h.bnd_simvals = vec![std::ptr::null_mut(); nbnd];
        h.bnd_mover = (0..nbnd).map(|_| None).collect();
        h.bnd_chd = (0..nbnd).map(|_| None).collect();
        h.maw.clear();
        h.maw_mover = (0..nbnd).map(|_| None).collect();
        h.lak.clear();
        h.lak_arrays = (0..nbnd).map(|_| None).collect();
        h.sfr.clear();
        h.uzf.clear();
        h.sfr_arrays = (0..nbnd).map(|_| None).collect();
        let paths = h.bnd_paths.clone();
        h.mvr = a.mvr;
        for (i, (pkg, input)) in paths.iter().enumerate() {
            let (Some(cf), Some(fc)) = (h.bnd_cf.get_mut(i), h.bnd_fc.get_mut(i)) else {
                continue;
            };
            if cf.kind == CF_FORTRAN {
                continue;
            }
            let model = &h.path;
            let con_path = &h.con_path;
            with_store(|store| {
                bnd_from_store(store, model, pkg, input, cf, fc);
                bnd_arrays_from_store(store, model, pkg, input, cf);
                h.bnd_simvals[i] = store.data_of(pkg, "SIMVALS") as *mut f64;
                if cf.kind == CF_LAK {
                    let mover = store.scalar::<i32>(pkg, "IMOVER") != 0;
                    let mut ptr = |name: &str| store.data_of(pkg, name);
                    h.lak_arrays[i] = Some(LakStageArrays {
                        nodesontop: ptr("NODESONTOP") as *const i32,
                        nodelist: ptr("NODELIST") as *mut i32,
                        gwfconn: ptr("GWFCONN") as *mut i32,
                        s0: ptr("S0") as *mut f64,
                        qgwf0: ptr("QGWF0") as *mut f64,
                        chterm: ptr("CHTERM") as *mut f64,
                        qsto: ptr("QSTO") as *mut f64,
                        qleak: ptr("QLEAK") as *mut f64,
                        nproviders: if mover {
                            store.scalar::<i32>(pkg, "NPROVIDERS").max(0) as usize
                        } else {
                            0
                        },
                    });
                } else if cf.kind == CF_SFR {
                    let mover = store.scalar::<i32>(pkg, "IMOVER") != 0;
                    let mut ptr = |name: &str| store.data_of(pkg, name);
                    h.sfr_arrays[i] = Some(SfrStageArrays {
                        igwftopnode: ptr("IGWFTOPNODE") as *const i32,
                        igwfnode: ptr("IGWFNODE") as *mut i32,
                        nodelist: ptr("NODELIST") as *mut i32,
                        isfrorder: ptr("ISFRORDER") as *const i32,
                        stage0: ptr("STAGE0") as *mut f64,
                        usflow0: ptr("USFLOW0") as *mut f64,
                        xsaus: ptr("XSAUS") as *mut f64,
                        xsads: ptr("XSADS") as *mut f64,
                        xsa: ptr("XSA") as *mut f64,
                        qextoutflow: ptr("QEXTOUTFLOW") as *mut f64,
                        qoutflow: ptr("QOUTFLOW") as *mut f64,
                        nproviders: if mover {
                            store.scalar::<i32>(pkg, "NPROVIDERS").max(0) as usize
                        } else {
                            0
                        },
                    });
                } else if cf.kind == CF_UZF {
                    // UZF's mover arguments come with its stage arguments
                } else if cf.kind == CF_MAW {
                    if store.scalar::<i32>(pkg, "IMOVER") != 0 {
                        h.maw_mover[i] = Some(MawMover {
                            nproviders: store.scalar::<i32>(pkg, "NPROVIDERS").max(0) as usize,
                            qformvr: store.data_of(pkg, "QFORMVR") as *mut f64,
                            qfrommvr: store.data_of(pkg, "QFROMMVR") as *const f64,
                        });
                    }
                } else if store.scalar::<i32>(pkg, "IMOVER") != 0 {
                    h.bnd_mover[i] = Some(BndMover {
                        nproviders: store.scalar::<i32>(pkg, "NPROVIDERS").max(0) as usize,
                        qformvr: store.data_of(pkg, "QFORMVR") as *mut f64,
                        qtomvr: store.data_of(pkg, "QTOMVR") as *const f64,
                        simtomvr: store.data_of(pkg, "SIMTOMVR") as *mut f64,
                    });
                }
                if cf.kind == CF_CHD {
                    h.bnd_chd[i] = Some(ChdArrays {
                        ratein: store.data_of(pkg, "RATECHDIN") as *mut f64,
                        rateout: store.data_of(pkg, "RATECHDOUT") as *mut f64,
                        ja: store.data_of(con_path, "JA") as *const i32,
                    });
                }
            });
            if cf.kind == CF_WEL {
                let w = with_store(|store| wel_from_store(store, model, pkg, input));
                h.wel.push((i, w));
            } else if cf.kind == CF_MAW {
                h.maw.push((i, std::ptr::read(cf.maw)));
            } else if cf.kind == CF_LAK {
                h.lak.push((i, std::ptr::read(cf.lak)));
            } else if cf.kind == CF_SFR {
                h.sfr.push((i, std::ptr::read(cf.sfr)));
            } else if cf.kind == CF_UZF {
                h.uzf.push((i, std::ptr::read(cf.uzf)));
            } else if cf.kind == CF_EVT {
                let e = with_store(|store| evt_from_store(store, model, pkg, input, &*cf.evt));
                h.evt.push((i, e));
            }
        }
        // point to the arguments once they are all read, so they stay put
        for (i, w) in &h.wel {
            h.bnd_cf[*i].wel = w;
        }
        for (i, e) in &h.evt {
            h.bnd_cf[*i].evt = e;
        }
        for (i, m) in &h.maw {
            h.bnd_cf[*i].maw = m;
        }
        for (i, l) in &h.lak {
            h.bnd_cf[*i].lak = l;
        }
        for (i, f) in &h.sfr {
            h.bnd_cf[*i].sfr = f;
        }
        for (i, u) in &h.uzf {
            h.bnd_cf[*i].uzf = u;
        }
        h.buy_bnd = copy_all(a.buy_bnd, nbnd);
        h.npf_cf = copy_one(a.npf_cf);
        let path = &h.path;
        let con_path = &h.con_path;
        h.sto = copy_one(a.sto).map(|o| with_store(|store| sto_from_store(store, path, &o)));
        h.csub = copy_one(a.csub);
        h.xt3d = copy_one(a.xt3d);
        h.buy =
            copy_one(a.buy).map(|o| with_store(|store| buy_from_store(store, path, con_path, &o)));
        h.buy_cf = if h.p.inbuy > 0 {
            Some(with_store(|store| buy_cf_from_store(store, path)))
        } else {
            None
        };
        h.npf =
            copy_one(a.npf).map(|o| with_store(|store| npf_from_store(store, path, con_path, &o)));
        h.gnc =
            copy_one(a.gnc).map(|o| with_store(|store| gnc_from_store(store, path, con_path, &o)));
        h.hfb = if h.p.inhfb > 0 {
            Some(with_store(|store| hfb_from_store(store, path, con_path)))
        } else {
            None
        };
    }
}

/// The read-and-prepare stage of a GWF model with packages `p` at
/// position `next` (0-based), when new data are read this time step
/// (`readnewdata` 1), written to `code` and `ip`; returns 1, or 0 when no
/// stage is left. The Fortran runs each.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_rp_next(
    h: &mut GwfModel,
    p: &GwfPackages,
    readnewdata: i32,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = rp_stages(p, readnewdata != 0);
    let mut k = (*next).max(0) as usize;
    let found = next_stage(&stages, &mut k, |s| {
        if s.code == CSUB_RP && unsafe { csub_rp(h) } {
            return Some(Stage {
                code: CSUB_RP_OBS,
                ip: s.ip,
            });
        }
        if s.code == MVR_RP && unsafe { mvr_reuse(h) } {
            return None;
        }
        let ran = match s.code {
            BND_RP_LOG => unsafe { log_bnd(h, (s.ip - 1).max(0) as usize) },
            STO_RP => unsafe { sto_rp(h) },
            OC_RP => unsafe { oc_rp(h) },
            NPF_RP => unsafe { npf_rp(h) },
            BUY_RP | VSC_RP => unsafe { first_step_only(h) },
            HFB_RP => unsafe { hfb_rp(h) },
            BND_RP => unsafe { bnd_rp(h, (s.ip - 1).max(0) as usize) },
            // a package's observations find their boundaries in the Fortran
            BND_RP_OBS => h
                .bnd_flags
                .get((s.ip - 1).max(0) as usize)
                .is_some_and(|f| f & BND_OBS == 0),
            STEADY_CHECK => unsafe { steady_period_check(h) },
            _ => false,
        };
        (!ran).then_some(s)
    });
    *next = k as i32;
    put_stage(found, code, ip)
}

/// The advance stage of a GWF model with packages `p` at position `next`
/// (0-based), as for `gwf_rs_rp_next`; `isimcheck` 1 when the simulation
/// checks its input. At position 0 Rust first starts the time step's
/// heads: the `nodes` heads `x` become the old heads `xold`, or the old
/// heads are restored when `irestore` is 1. Rust checks the values of the
/// GHB, RIV, DRN, and CHD packages itself, and hands the Fortran the errors
/// it found (BND_CK_MSG).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_rs_ad_next(
    h: &mut GwfModel,
    p: &GwfPackages,
    isimcheck: i32,
    irestore: i32,
    nodes: i32,
    x: *mut f64,
    xold: *mut f64,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    if *next <= 0 {
        let n = nodes.max(0) as usize;
        unsafe { advance_heads(irestore != 0, values_mut(x, n), values_mut(xold, n)) };
    }
    let stages = ad_stages(p, isimcheck != 0);
    let mut k = (*next).max(0) as usize;
    let found = next_stage(&stages, &mut k, |s| {
        if s.code != BND_CK || !unsafe { check_bnd(h, (s.ip - 1).max(0) as usize) } {
            return Some(s);
        }
        (!h.messages.is_empty()).then_some(Stage {
            code: BND_CK_MSG,
            ip: s.ip,
        })
    });
    *next = k as i32;
    put_stage(found, code, ip)
}

/// Run the calculate-coefficients stages of a GWF model from position
/// `next` (0-based) that Rust runs, for outer iteration `kiter` with the
/// model heads `hnew`, and write the next one the Fortran runs to `code`
/// and `ip`; returns 1, or 0 when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_cf_next(
    h: &GwfModel,
    kiter: i32,
    hnew: *const f64,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    unsafe {
        let stages = cf_stages(&h.p);
        let mut k = (*next).max(0) as usize;
        let found = next_stage(&stages, &mut k, |s| {
            if s.code == NPF_CF
                && let Some(npf) = &h.npf_cf
            {
                return match run_npf_cf(npf, kiter) {
                    NpfCf::Fortran => Some(s),
                    NpfCf::Done => None,
                    NpfCf::Messages => Some(Stage {
                        code: NPF_CF_MSG,
                        ip: 0,
                    }),
                };
            }
            if s.code == BND_CF
                && let Some(u) = uzf_stage(h, s.ip as usize - 1)
            {
                run_uzf_cf(u);
                return None;
            }
            if s.code == BND_CF
                && let Some((_, arrays, b, _)) = sfr_stage(h, s.ip as usize - 1)
            {
                run_sfr_cf(b.args.nbound.max(0) as usize, arrays, &b.grid, ibound_of(b));
                return None;
            }
            if s.code == BND_CF
                && let Some((l, arrays, b)) = lak_stage(h, s.ip as usize - 1)
            {
                run_lak_cf(l, arrays, &b.grid);
                return None;
            }
            if s.code == BND_CF
                && let Some(b) = h.bnd_cf.get(s.ip as usize - 1)
                && run_bnd_cf(b)
            {
                return None;
            }
            if s.code == BUY_CF
                && let Some(buy) = &h.buy_cf
            {
                run_buy_cf(buy);
                return None;
            }
            if s.code == BUY_CF_BND
                && let Some(b) = h.buy_bnd.get(s.ip as usize - 1)
            {
                run_buy_bnd_cf(b, hnew);
                return None;
            }
            Some(s)
        });
        *next = k as i32;
        put_stage(found, code, ip)
    }
}

/// The arguments, arrays, and cf arguments of boundary package `pkg`
/// (0-based) when it is a LAK package whose stages Rust runs.
unsafe fn lak_stage(h: &GwfModel, pkg: usize) -> Option<(&LakArgs, &LakStageArrays, &BndCfArgs)> {
    let b = h.bnd_cf.get(pkg)?;
    if b.kind != CF_LAK {
        return None;
    }
    let arrays = h.lak_arrays.get(pkg)?.as_ref()?;
    Some((unsafe { &*b.lak }, arrays, b))
}

/// The stage arguments of boundary package `pkg` (0-based) when it is a
/// UZF package whose stages Rust runs.
unsafe fn uzf_stage(h: &GwfModel, pkg: usize) -> Option<&UzfStageArgs> {
    let b = h.bnd_cf.get(pkg)?;
    if b.kind != CF_UZF {
        return None;
    }
    Some(unsafe { &*b.uzf })
}

/// The model's `ibound`, as a boundary package's arguments point to it.
unsafe fn ibound_of(b: &BndCfArgs) -> &[i32] {
    unsafe { values(b.args.ibound, b.args.nodes.max(0) as usize) }
}

/// The arguments, arrays, and cf and fc arguments of boundary package
/// `pkg` (0-based) when it is an SFR package whose stages Rust runs.
unsafe fn sfr_stage(
    h: &GwfModel,
    pkg: usize,
) -> Option<(&SfrArgs, &SfrStageArrays, &BndCfArgs, &BndFcArgs)> {
    let b = h.bnd_cf.get(pkg)?;
    if b.kind != CF_SFR {
        return None;
    }
    let arrays = h.sfr_arrays.get(pkg)?.as_ref()?;
    Some((unsafe { &*b.sfr }, arrays, b, h.bnd_fc.get(pkg)?))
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

/// The solution arrays of a GWF model the fill-coefficients stages add to:
/// the previous and current heads and the right-hand side (`nodes`), the
/// row pointers (`nodes + 1`) and solution positions (`nja`) of its
/// connections, and the matrix values (`namat`).
#[repr(C)]
pub struct GwfMatrixArgs {
    nodes: i32,
    nja: i32,
    namat: i32,
    /// the model's equations, its cells and then those of its advanced
    /// packages, such as the MAW wells
    nrhs: i32,
    xold: *const f64,
    x: *const f64,
    rhs: *mut f64,
    ia: *const i32,
    idxglo: *const i32,
    amat: *mut f64,
}

impl GwfMatrixArgs {
    /// The model's dependent variable.
    pub fn x(&self) -> *const f64 {
        self.x
    }
}

/// Run the fill-coefficients stages of a GWF model from position `next`
/// (0-based) that Rust runs, with the solution's Newton-Raphson flag
/// `inwtflag`, and write the next one the Fortran runs to `code` and `ip`;
/// returns 1, or 0 when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_fc_next(
    h: &GwfModel,
    inwtflag: i32,
    a: &GwfMatrixArgs,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    unsafe {
        let stages = fc_stages(&h.p, inwtflag, &h.bnd_inewton);
        let n = a.nodes.max(0) as usize;
        let hold = values(a.xold, n);
        let hnew = values(a.x, n);
        let rhs_all = values_mut(a.rhs, (a.nrhs.max(0) as usize).max(n));
        let ia = values(a.ia, n + 1);
        let idxglo = values(a.idxglo, a.nja.max(0) as usize);
        let amat = values_mut(a.amat, a.namat.max(0) as usize);
        let mut k = (*next).max(0) as usize;
        let found = next_stage(&stages, &mut k, |s| {
            let pkg = (s.ip as usize).wrapping_sub(1);
            if (s.code == BND_FC || s.code == BND_FN)
                && let Some(u) = uzf_stage(h, pkg)
            {
                let rhs = &mut rhs_all[..n];
                if s.code == BND_FN {
                    run_uzf_fn(u, ia, idxglo, rhs, amat);
                    return None;
                }
                // the Fortran reports a failed solve
                return if run_uzf_fc(u, ia, idxglo, rhs, amat) {
                    None
                } else {
                    Some(s)
                };
            }
            if (s.code == BND_FC || s.code == BND_FN)
                && let Some((f, arrays, b, fc)) = sfr_stage(h, pkg)
            {
                let rhs = &mut rhs_all[..n];
                let nb = b.args.nbound.max(0) as usize;
                let hcof = values_mut(b.hcof, nb);
                let brhs = values_mut(b.rhs, nb);
                if s.code == BND_FC {
                    run_sfr_fc_solve(f, arrays, nb, hnew, hcof, brhs);
                    run_fc_stage(fc, ia, idxglo, rhs, amat);
                } else {
                    run_sfr_fn(f, arrays, nb, hnew, hcof, brhs, ia, idxglo, rhs, amat);
                }
                return None;
            }
            if (s.code == BND_FC || s.code == BND_FN)
                && let Some((l, arrays, _)) = lak_stage(h, pkg)
            {
                let rhs = &mut rhs_all[..n];
                if s.code == BND_FC {
                    run_lak_fc(l, arrays, ia, idxglo, rhs, amat);
                } else {
                    run_lak_fn(l, arrays, ia, idxglo, rhs, amat);
                }
                return None;
            }
            // MAW adds terms to the rows of its wells, after the cells
            if (s.code == BND_FC || s.code == BND_FN)
                && let Some(b) = h.bnd_cf.get(pkg)
                && b.kind == CF_MAW
            {
                if s.code == BND_FC {
                    let mover = h.maw_mover.get(pkg).and_then(|m| m.as_ref());
                    run_maw_fc(&*b.maw, mover, rhs_all, amat);
                } else {
                    run_maw_fn(&*b.maw, rhs_all, amat);
                }
                return None;
            }
            let rhs = &mut rhs_all[..n];
            if s.code == STO_FC || s.code == STO_FN {
                if let Some(sto) = &h.sto
                    && run_sto(sto, s.code == STO_FN, hold, hnew, rhs, ia, idxglo, amat)
                {
                    return None;
                }
            } else if s.code == BND_FC {
                if let Some(b) = h.bnd_fc.get(pkg)
                    && run_bnd_fc(
                        b,
                        h.bnd_cf.get(pkg),
                        h.bnd_mover.get(pkg).and_then(|m| m.as_ref()),
                        ia,
                        idxglo,
                        rhs,
                        amat,
                    )
                {
                    return None;
                }
            } else if (s.code == NPF_FC || s.code == NPF_FN)
                && let Some(x) = &h.xt3d
            {
                if s.code == NPF_FC {
                    run_xt3d_fc(x, hnew, rhs, idxglo, amat);
                } else {
                    run_xt3d_fn(x, hnew, rhs, idxglo, amat);
                }
                return None;
            } else if s.code == NPF_FC || s.code == NPF_FN {
                if let Some(npf) = &h.npf
                    && run_npf(
                        npf,
                        s.code == NPF_FN,
                        hnew.as_ptr(),
                        rhs.as_mut_ptr(),
                        idxglo.as_ptr(),
                        amat.len() as i32,
                        amat.as_mut_ptr(),
                    )
                {
                    return None;
                }
            } else if s.code == MVR_FC {
                if !h.mvr.is_null() {
                    (*h.mvr).fc();
                    return None;
                }
            } else if s.code == GNC_FC || s.code == GNC_FN {
                if let Some(gnc) = &h.gnc
                    && run_gnc(gnc, s.code == GNC_FN, amat)
                {
                    return None;
                }
            } else if s.code == HFB_FC {
                if let (Some(hfb), Some(x)) = (&h.hfb, &h.xt3d)
                    && hfb.ixt3d != 0
                    && let Some(barriers) = hfb_xt3d_barriers(hfb, hnew, false)
                {
                    run_xt3d_fhfb(x, &barriers, hnew, rhs, idxglo, amat);
                    return None;
                }
                if let Some(hfb) = &h.hfb
                    && run_hfb_fc(hfb, hnew, idxglo, amat)
                {
                    return None;
                }
            } else if s.code == BUY_FC || s.code == BUY_FN {
                if let Some(buy) = &h.buy {
                    run_buy(buy, s.code == BUY_FN, hnew, rhs, idxglo, amat);
                    return None;
                }
            } else if s.code == BND_FN {
                if let Some(b) = h.bnd_cf.get(pkg)
                    && run_bnd_fn(b, ia, idxglo, rhs, amat)
                {
                    return None;
                }
            } else if (s.code == CSUB_FC || s.code == CSUB_FN)
                && let Some(csub) = &h.csub
            {
                run_csub(csub, s.code == CSUB_FN, hold, hnew, idxglo, rhs, amat);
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

/// The arrays of a GWF model the flow stages use: the previous and current
/// heads (`nodes`) and the flows between cells (`nja`), with the row
/// pointers of the model's connections (`nodes + 1`).
#[repr(C)]
pub struct GwfFlowArgs {
    nodes: i32,
    nja: i32,
    isuppress_output: i32,
    xold: *const f64,
    x: *const f64,
    ia: *const i32,
    flowja: *mut f64,
}

/// Run the flow stages of a GWF model from position `next` (0-based) that
/// Rust runs, and write the next one the Fortran runs to `code` and `ip`;
/// returns 1, or 0 when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_cq_next(
    h: &GwfModel,
    a: &GwfFlowArgs,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    unsafe {
        let stages = cq_stages(&h.p);
        let n = a.nodes.max(0) as usize;
        let hold = values(a.xold, n);
        let hnew = values(a.x, n);
        let ia = values(a.ia, n + 1);
        let flowja = values_mut(a.flowja, a.nja.max(0) as usize);
        let mut k = (*next).max(0) as usize;
        let found = next_stage(&stages, &mut k, |s| {
            let pkg = (s.ip as usize).wrapping_sub(1);
            match s.code {
                FLOWJA_ZERO => {
                    for q in flowja.iter_mut() {
                        *q = 0.0;
                    }
                    return None;
                }
                NPF_CQ => {
                    if let Some(x) = &h.xt3d {
                        run_xt3d_cq(x, hnew, flowja);
                        return None;
                    }
                    if let Some(npf) = &h.npf
                        && run_npf_cq(npf, hnew.as_ptr(), flowja.as_mut_ptr())
                    {
                        return None;
                    }
                }
                BUY_CQ => {
                    if let Some(buy) = &h.buy {
                        run_buy_cq(buy, hnew.as_ptr(), flowja.as_mut_ptr());
                        return None;
                    }
                }
                HFB_CQ => {
                    if let (Some(hfb), Some(x)) = (&h.hfb, &h.xt3d)
                        && hfb.ixt3d != 0
                        && let Some(barriers) = hfb_xt3d_barriers(hfb, hnew, true)
                    {
                        run_xt3d_flowjahfb(x, &barriers, hnew, flowja);
                        return None;
                    }
                    if let Some(hfb) = &h.hfb
                        && run_hfb_cq(hfb, hnew, flowja)
                    {
                        return None;
                    }
                }
                GNC_CQ => {
                    if let Some(gnc) = &h.gnc
                        && run_gnc_cq(gnc, flowja.as_mut_ptr())
                    {
                        return None;
                    }
                }
                STO_CQ => {
                    if let Some(sto) = &h.sto
                        && run_sto_cq(sto, hold, hnew, ia, flowja)
                    {
                        return None;
                    }
                }
                CSUB_CQ => {
                    if let Some(csub) = &h.csub {
                        let suppress = a.isuppress_output != 0;
                        if run_csub_cq(csub, hold, hnew, suppress, flowja) {
                            return Some(Stage {
                                code: CSUB_CHECK,
                                ip: 0,
                            });
                        }
                        return None;
                    }
                }
                BND_CF => {
                    if let Some(u) = uzf_stage(h, pkg) {
                        run_uzf_cf(u);
                        return None;
                    }
                    if let Some((_, arrays, b, _)) = sfr_stage(h, pkg) {
                        run_sfr_cf(b.args.nbound.max(0) as usize, arrays, &b.grid, ibound_of(b));
                        return None;
                    }
                    if let Some((l, arrays, b)) = lak_stage(h, pkg) {
                        run_lak_cf(l, arrays, &b.grid);
                        return None;
                    }
                    if let Some(b) = h.bnd_cf.get(pkg)
                        && run_bnd_cf(b)
                    {
                        return None;
                    }
                }
                BUY_CF_BND => {
                    if let Some(b) = h.buy_bnd.get(pkg) {
                        run_buy_bnd_cf(b, hnew.as_ptr());
                        return None;
                    }
                }
                BND_CQ if uzf_stage(h, pkg).is_some() && !h.bnd_simvals[pkg].is_null() => {
                    let u = uzf_stage(h, pkg).unwrap();
                    let simvals = h.bnd_simvals[pkg];
                    // the Fortran reports a failed solve
                    if run_uzf_cq_solve(u)
                        && run_bnd_cq(&h.bnd_cf[pkg], simvals, None, ia, hnew, flowja)
                    {
                        run_uzf_cq_terms(u);
                        return Some(Stage {
                            code: BND_BUDOBJ,
                            ip: s.ip,
                        });
                    }
                }
                BND_CQ if sfr_stage(h, pkg).is_some() => {
                    let (f, arrays, b, _) = sfr_stage(h, pkg).unwrap();
                    let simvals = h.bnd_simvals[pkg];
                    if run_bnd_cq(b, simvals, None, ia, hnew, flowja) {
                        run_sfr_cq_terms(f, arrays);
                        return Some(Stage {
                            code: BND_BUDOBJ,
                            ip: s.ip,
                        });
                    }
                }
                BND_CQ if lak_stage(h, pkg).is_some() => {
                    let (l, arrays, b) = lak_stage(h, pkg).unwrap();
                    let simvals = h.bnd_simvals[pkg];
                    run_lak_cq_solve(l);
                    if run_bnd_cq(b, simvals, None, ia, hnew, flowja) {
                        run_lak_cq_terms(l, arrays, simvals);
                        return Some(Stage {
                            code: BND_BUDOBJ,
                            ip: s.ip,
                        });
                    }
                }
                BND_CQ if h.bnd_cf.get(pkg).is_some_and(|b| b.kind == CF_MAW) => {
                    let b = &h.bnd_cf[pkg];
                    run_maw_cf(&*b.maw);
                    let simvals = h.bnd_simvals[pkg];
                    if run_bnd_cq(b, simvals, None, ia, hnew, flowja) {
                        run_maw_cq_terms(&*b.maw);
                        return Some(Stage {
                            code: BND_BUDOBJ,
                            ip: s.ip,
                        });
                    }
                }
                BND_CQ => {
                    let mover = h.bnd_mover.get(pkg).and_then(|m| m.as_ref());
                    if let (Some(b), Some(&simvals)) = (h.bnd_cf.get(pkg), h.bnd_simvals.get(pkg))
                        && run_bnd_cq(b, simvals, mover, ia, hnew, flowja)
                    {
                        return None;
                    }
                }
                _ => {}
            }
            Some(s)
        });
        *next = k as i32;
        put_stage(found, code, ip)
    }
}

/// Run the budget stages of a GWF model from position `next` (0-based)
/// that Rust runs, with the model budget, the flows between cells
/// `flowja` (`nja`), and the row pointers `ia` of its `nodes` cells, and
/// write the next one the Fortran runs to `code` and `ip`; returns 1, or 0
/// when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_bd_next(
    h: &GwfModel,
    budget: &mut Budget,
    nodes: i32,
    nja: i32,
    ia: *const i32,
    flowja: *mut f64,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    unsafe {
        let stages = bd_stages(&h.p, h.icalcspdis);
        let ia = values(ia, nodes.max(0) as usize + 1);
        let flowja = values_mut(flowja, nja.max(0) as usize);
        let mut k = (*next).max(0) as usize;
        let found = next_stage(&stages, &mut k, |s| {
            let pkg = (s.ip as usize).wrapping_sub(1);
            match s.code {
                FLOWJA_DIAGSUM => {
                    csr_diagsum(ia, flowja);
                    return None;
                }
                BUDGET_RESET => {
                    budget.reset();
                    return None;
                }
                STO_BD => {
                    if let Some(sto) = &h.sto
                        && run_sto_bd(sto, budget)
                    {
                        return None;
                    }
                }
                CSUB_BD => {
                    if let Some(csub) = &h.csub
                        && run_csub_bd(csub, budget)
                    {
                        return None;
                    }
                }
                BND_BD => {
                    if let (Some(u), Some((_, name))) = (uzf_stage(h, pkg), h.bnd_names.get(pkg)) {
                        if run_uzf_bd(u, name, budget) {
                            return None;
                        }
                        return Some(s);
                    }
                    if let (Some(b), Some(&simvals), Some((text, name)), Some(Some(c))) = (
                        h.bnd_cf.get(pkg),
                        h.bnd_simvals.get(pkg),
                        h.bnd_names.get(pkg),
                        h.bnd_chd.get(pkg),
                    ) {
                        if run_chd_bd(b, simvals, c, text, name, ia, flowja, budget) {
                            return None;
                        }
                        return Some(s);
                    }
                    if let (Some(b), Some(&simvals), Some((text, name))) = (
                        h.bnd_cf.get(pkg),
                        h.bnd_simvals.get(pkg),
                        h.bnd_names.get(pkg),
                    ) && run_bnd_bd(
                        b,
                        simvals,
                        h.bnd_mover.get(pkg).and_then(|m| m.as_ref()),
                        text,
                        name,
                        budget,
                    ) {
                        return None;
                    }
                }
                _ => {}
            }
            Some(s)
        });
        *next = k as i32;
        put_stage(found, code, ip)
    }
}

/// The next output stage (gwf_ot) the Fortran runs, as for gwf_rs_cf_next.
/// `ibudfl` is set when the model budget table is printed, and `ipflag` when
/// heads or the budget table were printed by the stages run so far. Rust
/// adds the step's volumes to the budget and leaves TIMES_PRINT out unless
/// something was printed.
///
/// # Safety
///
/// `h` is a handle from gwf_rs_create and `budget` one from budget_rs_new.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_rs_ot_next(
    h: &GwfModel,
    budget: &mut Budget,
    ibudfl: i32,
    icnvg: i32,
    ipflag: i32,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = ot_stages(&h.p, ibudfl, icnvg);
    let mut k = (*next).max(0) as usize;
    let found = next_stage(&stages, &mut k, |s| match s.code {
        BUDGET_FINALIZE => {
            let delt: f64 = with_store(|store| unsafe { store.scalar("TDIS", "DELT") });
            budget.finalize_step(delt);
            None
        }
        TIMES_PRINT if ipflag == 0 => None,
        _ => Some(s),
    });
    *next = k as i32;
    put_stage(found, code, ip)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::ground_water_flow::gwf::{BND_FC, NPF_FC, STO_FC};

    /// The stages a model without Rust stage arguments leaves to the Fortran.
    fn fortran_stages(h: &GwfModel, cf: bool) -> Vec<(i32, i32)> {
        let mut out = Vec::new();
        let (mut next, mut code, mut ip) = (0, 0, 0);
        let m = GwfMatrixArgs {
            nodes: 0,
            nja: 0,
            namat: 0,
            nrhs: 0,
            xold: std::ptr::null(),
            x: std::ptr::null(),
            rhs: std::ptr::null_mut(),
            ia: std::ptr::null(),
            idxglo: std::ptr::null(),
            amat: std::ptr::null_mut(),
        };
        unsafe {
            while if cf {
                gwf_rs_cf_next(h, 1, std::ptr::null(), &mut next, &mut code, &mut ip)
            } else {
                gwf_rs_fc_next(h, 0, &m, &mut next, &mut code, &mut ip)
            } != 0
            {
                out.push((code, ip));
            }
        }
        out
    }

    #[test]
    fn stages_without_arguments_run_in_fortran() {
        unsafe {
            let h = gwf_rs_create(c"GWF".as_ptr(), c"GWF/CON".as_ptr());
            let mut p = std::ptr::read(&(*h).p);
            p.innpf = 1;
            p.insto = 1;
            p.nbnd = 1;
            let inewton = [0];
            let a = GwfModelArgs {
                p,
                bnd_inewton: inewton.as_ptr(),
                bnd_fc: std::ptr::null(),
                bnd_cf: std::ptr::null(),
                buy_bnd: std::ptr::null(),
                npf_cf: std::ptr::null(),
                sto: std::ptr::null(),
                csub: std::ptr::null(),
                buy: std::ptr::null(),
                npf: std::ptr::null(),
                gnc: std::ptr::null(),
                mvr: std::ptr::null_mut(),
                xt3d: std::ptr::null(),
            };
            gwf_rs_set(&mut *h, &a);
            assert_eq!(fortran_stages(&*h, true), [(NPF_CF, 0), (BND_CF, 1)]);
            assert_eq!(
                fortran_stages(&*h, false),
                [(NPF_FC, 0), (STO_FC, 0), (BND_FC, 1)]
            );
            gwf_rs_free(h);
        }
    }
}
