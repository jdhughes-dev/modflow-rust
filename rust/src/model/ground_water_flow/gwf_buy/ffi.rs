//! C entry points for GwfBuyModule.
//!
//! # Safety
//! `npf` describes the NPF package (see NpfArgs); `dense`, `elev`, `hnew`,
//! and `rhs` hold a value for each cell, `flowja` for each connection, and
//! `pos` and `val` `cap` values. BndArgs describes the boundaries of a
//! package: `nodelist` holds `nbound` values, `auxvar` `naux` for each,
//! `locconc`, `drhodc`, and `crhoref` `nrhospecies`, and the boundary
//! arrays passed with it `nbound` (`denseterms` three for each).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Bounds, Buy, Eos, MatrixAdd, add_species, calcelev, cf_adv, cf_drn, cf_ghb, cf_riv};
use crate::model::ground_water_flow::gwf_npf::ffi::{
    NpfArgs, NpfObjectArgs, npf, npf_args_from_store,
};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::utilities::memory::memory_manager::MemoryStore;

/// Add one species' change in density to the density of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_add_species(
    nodes: i32,
    drhodc: f64,
    crhoref: f64,
    conc: *const f64,
    icbund: *const i32,
    dense: *mut f64,
) {
    let n = size(nodes);
    unsafe {
        add_species(
            drhodc,
            crhoref,
            values(conc, n),
            values(icbund, n),
            values_mut(dense, n),
        );
    }
}

/// Elevation of the middle of the saturated part of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_calcelev(
    nodes: i32,
    top: *const f64,
    bot: *const f64,
    sat: *const f64,
    elev: *mut f64,
) {
    let n = size(nodes);
    unsafe {
        calcelev(
            values(top, n),
            values(bot, n),
            values(sat, n),
            values_mut(elev, n),
        )
    }
}

/// Copy the matrix additions to `pos` and `val` if they fit, and return
/// their number.
unsafe fn put(adds: &[MatrixAdd], cap: i32, pos: *mut i32, val: *mut f64) -> i32 {
    if adds.len() <= size(cap) {
        unsafe {
            let p = values_mut(pos, adds.len());
            let v = values_mut(val, adds.len());
            for (k, &(i, x)) in adds.iter().enumerate() {
                p[k] = i;
                v[k] = x;
            }
        }
    }
    adds.len() as i32
}

/// Buoyancy terms of each connection: update `rhs` and return the matrix
/// additions (Newton-Raphson terms if `newton` is 1).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_fc(
    npfargs: *const NpfArgs,
    newton: i32,
    iform: i32,
    ireadelev: i32,
    denseref: f64,
    dense: *const f64,
    elev: *const f64,
    hnew: *const f64,
    rhs: *mut f64,
    cap: i32,
    pos: *mut i32,
    val: *mut f64,
) -> i32 {
    unsafe {
        let p = npf(&*npfargs);
        let nodes = p.ibound.len();
        let b = Buy {
            iform,
            ireadelev,
            denseref,
            dense: values(dense, nodes),
            elev: values(elev, nodes),
            npf: &p,
        };
        let mut adds = Vec::new();
        let (h, r) = (values(hnew, nodes), values_mut(rhs, nodes));
        if newton != 0 {
            b.fn_(h, r, &mut adds);
        } else {
            b.fc(h, r, &mut adds);
        }
        put(&adds, cap, pos, val)
    }
}

/// Add the buoyancy flow of each connection to the flows.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_cq(
    npfargs: *const NpfArgs,
    iform: i32,
    ireadelev: i32,
    denseref: f64,
    dense: *const f64,
    elev: *const f64,
    hnew: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let p = npf(&*npfargs);
        let nodes = p.ibound.len();
        let b = Buy {
            iform,
            ireadelev,
            denseref,
            dense: values(dense, nodes),
            elev: values(elev, nodes),
            npf: &p,
        };
        b.cq(values(hnew, nodes), values_mut(flowja, p.ja.len()));
    }
}

/// Boundaries of a package and the equation of state, as the Fortran
/// passes them.
#[repr(C)]
pub struct BndArgs {
    nodes: i32,
    nbound: i32,
    naux: i32,
    nrhospecies: i32,
    locdense: i32,
    locelev: i32,
    denseref: f64,
    nodelist: *const i32,
    ibound: *const i32,
    auxvar: *const f64,
    locconc: *const i32,
    drhodc: *const f64,
    crhoref: *const f64,
    dense: *const f64,
    elev: *const f64,
}

unsafe fn eos(a: &BndArgs) -> Eos<'_> {
    let (nodes, ns) = (size(a.nodes), size(a.nrhospecies));
    unsafe {
        Eos {
            denseref: a.denseref,
            drhodc: values(a.drhodc, ns),
            crhoref: values(a.crhoref, ns),
            dense: values(a.dense, nodes),
            elev: values(a.elev, nodes),
        }
    }
}

unsafe fn bounds(a: &BndArgs) -> Bounds<'_> {
    let (nb, naux) = (size(a.nbound), size(a.naux));
    unsafe {
        Bounds {
            nodelist: values(a.nodelist, nb),
            ibound: values(a.ibound, size(a.nodes)),
            auxvar: values(a.auxvar, naux * nb),
            naux,
            locdense: size(a.locdense),
            locconc: values(a.locconc, size(a.nrhospecies)),
        }
    }
}

/// Correct the terms of each general-head boundary for density.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_cf_ghb(
    args: *const BndArgs,
    bhead: *const f64,
    cond: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let nb = size(a.nbound);
        cf_ghb(
            &eos(a),
            &bounds(a),
            size(a.locelev),
            values(bhead, nb),
            values(cond, nb),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}

/// Correct the terms of each river reach for density.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_cf_riv(
    args: *const BndArgs,
    hnew: *const f64,
    stage: *const f64,
    rbot: *const f64,
    cond: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let nb = size(a.nbound);
        cf_riv(
            &eos(a),
            &bounds(a),
            size(a.locelev),
            values(hnew, size(a.nodes)),
            values(stage, nb),
            values(rbot, nb),
            values(cond, nb),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}

/// Scale the terms of each drain by the relative density of its cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_cf_drn(args: *const BndArgs, hcof: *mut f64, rhs: *mut f64) {
    unsafe {
        let a = &*args;
        let nb = size(a.nbound);
        cf_drn(
            &eos(a),
            &bounds(a),
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}

/// Density terms of each LAK, SFR, or MAW boundary.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn buy_rs_cf_adv(args: *const BndArgs, denseterms: *mut [f64; 3]) {
    unsafe {
        let a = &*args;
        cf_adv(&eos(a), &bounds(a), values_mut(denseterms, size(a.nbound)));
    }
}

/// The arguments of the BUY stage of a GWF model run from Rust: the NPF
/// arguments, the density options and arrays, and the NPF Newton-Raphson
/// flag.
#[repr(C)]
pub struct BuyStageArgs {
    pub npf: NpfArgs,
    pub iform: i32,
    pub ireadelev: i32,
    pub denseref: f64,
    pub dense: *const f64,
    pub elev: *const f64,
    pub npf_inewton: i32,
}

/// Run the BUY fill-coefficients stage (buy_fc), or its Newton-Raphson
/// terms when `newton` (buy_fn, only with the NPF Newton-Raphson
/// formulation), adding the terms to the model right-hand side and to the
/// matrix values `amat` at the solution position `idxglo` of each
/// connection.
///
/// # Safety
/// `hnew` and `rhs` hold the model's nodes and `idxglo` its connections.
pub unsafe fn run_stage(
    s: &BuyStageArgs,
    newton: bool,
    hnew: &[f64],
    rhs: &mut [f64],
    idxglo: &[i32],
    amat: &mut [f64],
) {
    if newton && s.npf_inewton == 0 {
        return;
    }
    unsafe {
        let p = npf(&s.npf);
        let nodes = p.ibound.len();
        let b = Buy {
            iform: s.iform,
            ireadelev: s.ireadelev,
            denseref: s.denseref,
            dense: values(s.dense, nodes),
            elev: values(s.elev, nodes),
            npf: &p,
        };
        let mut adds = Vec::new();
        if newton {
            b.fn_(hnew, rhs, &mut adds);
        } else {
            b.fc(hnew, rhs, &mut adds);
        }
        for &(i, x) in &adds {
            amat[(idxglo[i as usize - 1] - 1) as usize] += x;
        }
    }
}

/// Run the BUY flow stage (buy_cq): add the buoyancy flow of each
/// connection to the flows `flowja`.
///
/// # Safety
/// `hnew` holds the model's cells, and `flowja` its connections.
pub unsafe fn run_cq_stage(s: &BuyStageArgs, hnew: *const f64, flowja: *mut f64) {
    unsafe {
        buy_rs_cq(
            &s.npf,
            s.iform,
            s.ireadelev,
            s.denseref,
            s.dense,
            s.elev,
            hnew,
            flowja,
        );
    }
}

/// The arguments of the BUY calculate-coefficients stage run from Rust:
/// whether the cell elevations are recalculated (`run`), and the arrays
/// they are calculated from.
#[repr(C)]
pub struct BuyCfArgs {
    pub run: i32,
    pub nodes: i32,
    pub top: *const f64,
    pub bot: *const f64,
    pub sat: *const f64,
    pub elev: *mut f64,
}

/// Run the BUY calculate-coefficients stage (buy_cf): recalculate the cell
/// elevations when they were not read and the formulation uses them.
///
/// # Safety
/// The arrays hold `nodes` values.
pub unsafe fn run_cf_stage(s: &BuyCfArgs) {
    if s.run != 0 {
        unsafe { buy_rs_calcelev(s.nodes, s.top, s.bot, s.sat, s.elev) };
    }
}

/// Kinds of the BUY boundary stage (buy_cf_bnd).
const BND_NONE: i32 = 0;
const BND_GHB: i32 = 1;
const BND_RIV: i32 = 2;
const BND_DRN: i32 = 3;
const BND_ADV: i32 = 4;

/// The arguments of the BUY boundary stage of one package run from Rust:
/// the kind (none, GHB, RIV, DRN, or LAK, SFR, and MAW), the BUY boundary
/// arguments, the GHB head or RIV stage, the RIV bottom, the conductance
/// and its auxiliary multiplier column, the terms to correct, and the
/// density terms of LAK, SFR, and MAW.
#[repr(C)]
pub struct BuyBndCfArgs {
    pub kind: i32,
    pub args: BndArgs,
    pub head: *const f64,
    pub rbot: *const f64,
    pub cond: *const f64,
    pub iauxmultcol: i32,
    pub hcof: *mut f64,
    pub rhs: *mut f64,
    pub denseterms: *mut [f64; 3],
}

/// Run the BUY boundary stage of one package (buy_cf_bnd) with the model
/// heads `hnew`.
///
/// # Safety
/// The arrays hold the sizes given by the arguments.
pub unsafe fn run_bnd_cf_stage(b: &BuyBndCfArgs, hnew: *const f64) {
    unsafe {
        let a = &b.args;
        let nb = size(a.nbound);
        // the conductance with its multiplier (cond_mult)
        let mut cond = Vec::new();
        if b.kind == BND_GHB || b.kind == BND_RIV {
            let c = values(b.cond, nb);
            let naux = size(a.naux);
            let aux = values(a.auxvar, naux * nb);
            for i in 0..nb {
                if b.iauxmultcol > 0 {
                    cond.push(c[i] * aux[i * naux + b.iauxmultcol as usize - 1]);
                } else {
                    cond.push(c[i]);
                }
            }
        }
        match b.kind {
            BND_GHB => buy_rs_cf_ghb(a, b.head, cond.as_ptr(), b.hcof, b.rhs),
            BND_RIV => buy_rs_cf_riv(a, hnew, b.head, b.rbot, cond.as_ptr(), b.hcof, b.rhs),
            BND_DRN => buy_rs_cf_drn(a, b.hcof, b.rhs),
            BND_ADV => buy_rs_cf_adv(a, b.denseterms),
            BND_NONE => {}
            _ => {}
        }
    }
}

/// What the Fortran BUY object holds for its stages run from Rust: the
/// connection normals it set up (null when not used).
#[repr(C)]
pub struct BuyObjectArgs {
    pub normal_nm: *const [f64; 3],
    pub normal_mn: *const [f64; 3],
}

/// The BUY stage arguments of the GWF model at memory path `model`, with
/// its connections at memory path `con`, read from the memory store, with
/// the connection normals of the BUY object.
///
/// # Safety
/// The variables of the model, its DIS, connections, NPF, and BUY are
/// allocated.
pub unsafe fn stage_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    con: &str,
    o: &BuyObjectArgs,
) -> BuyStageArgs {
    let buy = format!("{model}/BUY");
    let npf_o = NpfObjectArgs {
        ext: 0,
        cond: std::ptr::null_mut(),
        perched: std::ptr::null_mut(),
        term: std::ptr::null_mut(),
        upstream: std::ptr::null_mut(),
        normal_nm: o.normal_nm,
        normal_mn: o.normal_mn,
    };
    unsafe {
        BuyStageArgs {
            npf: npf_args_from_store(store, model, con, &npf_o),
            iform: store.scalar(&buy, "IFORM"),
            ireadelev: store.scalar(&buy, "IREADELEV"),
            denseref: store.scalar(&buy, "DENSEREF"),
            dense: store.data_of(&buy, "DENSE") as *const f64,
            elev: store.data_of(&buy, "ELEV") as *const f64,
            npf_inewton: store.scalar(&format!("{model}/NPF"), "INEWTON"),
        }
    }
}

/// The BUY cf stage arguments of the GWF model at memory path `model`,
/// read from the memory store: the cell elevations are recalculated when
/// they were not read and the formulation uses them (buy_cf).
///
/// # Safety
/// The variables of the model, its DIS, NPF, and BUY are allocated.
pub unsafe fn cf_args_from_store(store: &mut MemoryStore, model: &str) -> BuyCfArgs {
    let buy = format!("{model}/BUY");
    let dis = format!("{model}/DIS");
    unsafe {
        let iform: i32 = store.scalar(&buy, "IFORM");
        let ireadelev: i32 = store.scalar(&buy, "IREADELEV");
        BuyCfArgs {
            run: (ireadelev == 0 && (iform == 1 || iform == 2)) as i32,
            nodes: store.scalar(&dis, "NODES"),
            top: store.data_of(&dis, "TOP") as *const f64,
            bot: store.data_of(&dis, "BOT") as *const f64,
            sat: store.data_of(&format!("{model}/NPF"), "SAT") as *const f64,
            elev: store.data_of(&buy, "ELEV") as *mut f64,
        }
    }
}
