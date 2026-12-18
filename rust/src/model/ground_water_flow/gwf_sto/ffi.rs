//! C entry points for the default storage of GwfStoModule.
//!
//! # Safety
//! Every array holds `nodes` values, except `ia` (`nodes`) indexing
//! `flowja` (`nja`), and `amat`, which holds two values per cell.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::Storage;
use crate::utilities::budget::{Budget, rate_accumulator};
use crate::utilities::memory::memory_manager::MemoryStore;

/// Options and per-cell input, as the Fortran passes them.
#[repr(C)]
pub struct StorageArgs {
    nodes: i32,
    delt: f64,
    satomega: f64,
    istor_coef: i32,
    iorig_ss: i32,
    iconf_ss: i32,
    integratechanges: i32,
    ibound: *const i32,
    iformulation: *const i32,
    iconvert: *const i32,
    top: *const f64,
    bot: *const f64,
    area: *const f64,
    ss: *const f64,
    sy: *const f64,
    oldss: *const f64,
    oldsy: *const f64,
}

/// `n` values at `p`, or none when `p` is null (an array not allocated).
unsafe fn values<'a>(p: *const f64, n: usize) -> &'a [f64] {
    if p.is_null() {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

/// Array arguments as slices of `nodes` values. The old ss and sy are
/// allocated only when changes are integrated, and the old sy only when a
/// cell is convertible.
unsafe fn storage(a: &StorageArgs) -> Storage<'_> {
    let n = a.nodes.max(0) as usize;
    unsafe {
        Storage {
            delt: a.delt,
            satomega: a.satomega,
            istor_coef: a.istor_coef,
            iorig_ss: a.iorig_ss,
            iconf_ss: a.iconf_ss,
            integratechanges: a.integratechanges,
            ibound: from_raw_parts(a.ibound, n),
            iformulation: from_raw_parts(a.iformulation, n),
            iconvert: from_raw_parts(a.iconvert, n),
            top: from_raw_parts(a.top, n),
            bot: from_raw_parts(a.bot, n),
            area: from_raw_parts(a.area, n),
            ss: from_raw_parts(a.ss, n),
            sy: from_raw_parts(a.sy, n),
            oldss: values(a.oldss, n),
            oldsy: values(a.oldsy, n),
        }
    }
}

/// Releasable stored volume of one cell at head `h`.
#[unsafe(no_mangle)]
pub extern "C" fn gwf_sto_stored_volume(
    iconvert: i32,
    istor_coef: i32,
    iorig_ss: i32,
    iconf_ss: i32,
    satomega: f64,
    top: f64,
    bot: f64,
    area: f64,
    ss: f64,
    sy: f64,
    h: f64,
) -> f64 {
    super::cell_stored_volume(
        iconvert, istor_coef, iorig_ss, iconf_ss, satomega, top, bot, area, ss, sy, h,
    )
}

/// Storage terms of each cell: update `rhs` and return the diagonal terms.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_sto_fc(
    args: *const StorageArgs,
    hold: *const f64,
    hnew: *const f64,
    rhs: *mut f64,
    amat: *mut [f64; 2],
    nterm: *mut i32,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        storage(a).fc(
            from_raw_parts(hold, n),
            from_raw_parts(hnew, n),
            from_raw_parts_mut(rhs, n),
            from_raw_parts_mut(amat, n),
            from_raw_parts_mut(nterm, n),
        );
    }
}

/// Newton-Raphson terms of each cell: update `rhs` and return the diagonal
/// terms.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_sto_fn(
    args: *const StorageArgs,
    hnew: *const f64,
    rhs: *mut f64,
    amat: *mut [f64; 2],
    nterm: *mut i32,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        storage(a).fn_(
            from_raw_parts(hnew, n),
            from_raw_parts_mut(rhs, n),
            from_raw_parts_mut(amat, n),
            from_raw_parts_mut(nterm, n),
        );
    }
}

/// Storage flows of each cell, added to `flowja`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_sto_cq(
    args: *const StorageArgs,
    hnew: *const f64,
    hold: *const f64,
    ia: *const i32,
    nja: i32,
    flowja: *mut f64,
    strgss: *mut f64,
    strgsy: *mut f64,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        storage(a).cq(
            from_raw_parts(hnew, n),
            from_raw_parts(hold, n),
            from_raw_parts(ia, n),
            from_raw_parts_mut(flowja, nja.max(0) as usize),
            from_raw_parts_mut(strgss, n),
            from_raw_parts_mut(strgsy, n),
        );
    }
}

/// Add the diagonal terms of each of `nodes` cells to the matrix values
/// `amat` of `namat` entries; `ia` holds `nodes + 1` values and `idxglo`
/// `nja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_sto_assemble(
    nodes: i32,
    nja: i32,
    namat: i32,
    terms: *const [f64; 2],
    nterm: *const i32,
    ia: *const i32,
    idxglo: *const i32,
    amat: *mut f64,
) {
    let n = nodes.max(0) as usize;
    if n == 0 {
        return;
    }
    unsafe {
        super::assemble(
            from_raw_parts(terms, n),
            from_raw_parts(nterm, n),
            from_raw_parts(ia, n + 1),
            from_raw_parts(idxglo, nja.max(0) as usize),
            from_raw_parts_mut(amat, namat.max(0) as usize),
        );
    }
}

/// The arguments of the STO stage of a GWF model run from Rust: the
/// storage arguments, the steady-state flag, whether an extension
/// formulation is active (the Fortran then runs the stage), the default
/// formulation's work arrays of diagonal terms, and the specific and
/// specific yield storage rates of each cell.
pub struct StoStageArgs {
    pub args: StorageArgs,
    pub iss: i32,
    pub ext: i32,
    pub terms: *mut [f64; 2],
    pub nterm: *mut i32,
    pub strgss: *mut f64,
    pub strgsy: *mut f64,
    /// whether any cell is convertible, which adds the specific yield term
    pub iusesy: i32,
}

/// Run the STO fill-coefficients stage (sto_fc), or its Newton-Raphson
/// terms when `newton` (sto_fn), adding the terms to the model right-hand
/// side and the matrix values. Returns false when the Fortran must run the
/// stage: an extension formulation is active, or a transient stress
/// period has a time step length of zero, which the Fortran reports.
///
/// # Safety
/// `hold`, `hnew`, and `rhs` hold `nodes` values; `ia`, `idxglo`, and
/// `amat` are as for [`gwf_sto_assemble`].
#[allow(clippy::too_many_arguments)]
pub unsafe fn run_stage(
    s: &StoStageArgs,
    newton: bool,
    hold: &[f64],
    hnew: &[f64],
    rhs: &mut [f64],
    ia: &[i32],
    idxglo: &[i32],
    amat: &mut [f64],
) -> bool {
    if s.ext != 0 {
        return false;
    }
    if s.iss != 0 {
        return true;
    }
    if !newton && s.args.delt == 0.0 {
        return false;
    }
    let n = s.args.nodes.max(0) as usize;
    unsafe {
        let terms = from_raw_parts_mut(s.terms, n);
        let nterm = from_raw_parts_mut(s.nterm, n);
        let st = storage(&s.args);
        if newton {
            st.fn_(hnew, rhs, terms, nterm);
        } else {
            st.fc(hold, hnew, rhs, terms, nterm);
        }
        super::assemble(terms, nterm, ia, idxglo, amat);
    }
    true
}

/// Run the STO flow stage (sto_cq): zero the storage rates of each cell
/// and, in a transient stress period, add each cell's change in storage to
/// the diagonal of the flows `flowja`. Returns false when an extension
/// formulation is active and the Fortran must run the stage.
///
/// # Safety
/// `hold` and `hnew` hold `nodes` values and `ia` `nodes + 1`.
pub unsafe fn run_cq_stage(
    s: &StoStageArgs,
    hold: &[f64],
    hnew: &[f64],
    ia: &[i32],
    flowja: &mut [f64],
) -> bool {
    if s.ext != 0 {
        return false;
    }
    let n = s.args.nodes.max(0) as usize;
    unsafe {
        let strgss = from_raw_parts_mut(s.strgss, n);
        let strgsy = from_raw_parts_mut(s.strgsy, n);
        for i in 0..n {
            strgss[i] = 0.0;
            strgsy[i] = 0.0;
        }
        if s.iss != 0 {
            return true;
        }
        storage(&s.args).cq(hnew, hold, ia, flowja, strgss, strgsy);
    }
    true
}

/// Run the STO budget stage (sto_bd): add the specific storage rates, and
/// the specific yield rates when a cell is convertible, to the model
/// budget. Returns false when the Fortran must run the stage: an extension
/// formulation is active, or the names do not match the budget's, which
/// the Fortran reports.
///
/// # Safety
/// The rates hold `nodes` values.
pub unsafe fn run_bd_stage(s: &StoStageArgs, budget: &mut Budget) -> bool {
    const BUDTXT: [&str; 2] = ["          STO-SS", "          STO-SY"];
    const ROWLABEL: &str = "         STORAGE";
    let nterms = if s.iusesy == 1 { 2 } else { 1 };
    if s.ext != 0 || !budget.names_match(&BUDTXT[..nterms]) {
        return false;
    }
    let n = s.args.nodes.max(0) as usize;
    unsafe {
        let rates = [from_raw_parts(s.strgss, n), from_raw_parts(s.strgsy, n)];
        for k in 0..nterms {
            let (rin, rout) = rate_accumulator(rates[k]);
            budget.add_entry(rin, rout, BUDTXT[k], Some(ROWLABEL));
        }
    }
    true
}

/// What the Fortran STO object holds for its stage run from Rust: whether
/// an extension formulation is active, or the default formulation is not
/// used (the Fortran then runs the stage), and the default formulation's
/// terms and their count.
#[repr(C)]
pub struct StoObjectArgs {
    pub ext: i32,
    pub terms: *mut [f64; 2],
    pub nterm: *mut i32,
}

/// The STO stage arguments of the GWF model at memory path `model`, read
/// from the memory store, with the arguments the Fortran STO object holds.
///
/// # Safety
/// The variables of the model, its DIS and STO, and TDIS are allocated.
pub unsafe fn stage_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    o: &StoObjectArgs,
) -> StoStageArgs {
    let sto = format!("{model}/STO");
    let dis = format!("{model}/DIS");
    unsafe {
        StoStageArgs {
            args: StorageArgs {
                nodes: store.scalar(&dis, "NODES"),
                delt: store.scalar("TDIS", "DELT"),
                satomega: store.scalar(&sto, "SATOMEGA"),
                istor_coef: store.scalar(&sto, "ISTOR_COEF"),
                iorig_ss: store.scalar(&sto, "IORIG_SS"),
                iconf_ss: store.scalar(&sto, "ICONF_SS"),
                integratechanges: store.scalar(&sto, "INTEGRATECHANGES"),
                ibound: store.data_of(model, "IBOUND") as *const i32,
                iformulation: store.data_of(&sto, "IFORM") as *const i32,
                iconvert: store.data_of(&sto, "ICONVERT") as *const i32,
                top: store.data_of(&dis, "TOP") as *const f64,
                bot: store.data_of(&dis, "BOT") as *const f64,
                area: store.data_of(&dis, "AREA") as *const f64,
                ss: store.data_of(&sto, "SS") as *const f64,
                sy: store.data_of(&sto, "SY") as *const f64,
                oldss: store.data_of(&sto, "OLDSS") as *const f64,
                oldsy: store.data_of(&sto, "OLDSY") as *const f64,
            },
            iss: store.scalar(model, "ISS"),
            ext: o.ext,
            terms: o.terms,
            nterm: o.nterm,
            strgss: store.data_of(&sto, "STRGSS") as *mut f64,
            strgsy: store.data_of(&sto, "STRGSY") as *mut f64,
            iusesy: store.scalar(&sto, "IUSESY"),
        }
    }
}
