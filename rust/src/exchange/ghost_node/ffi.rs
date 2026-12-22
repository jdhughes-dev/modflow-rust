//! C entry points for GhostNodeModule.
//!
//! # Safety
//! The ghost-node arrays hold `nexg` (or `numjs * nexg`) values, the model
//! arrays `nodes1` and `nodes2` values, the connection arrays `nodes1 + 1`
//! (`ia`), `nja` (`ja`, `jas`, `isym`, `flowja`), and `njas` (`ihc`) values,
//! and the addition buffers `4 * numjs * nexg` values. A null `rhs2` means
//! the two models are one (single-model GNC), and null cell types mean
//! convertible cells.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Additions, Gnc, GncConnections, GncModel, GncRhs};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::utilities::constants::DZERO;
use crate::utilities::matrix::matrix_base::add_at;
use crate::utilities::memory::memory_manager::MemoryStore;

#[repr(C)]
pub struct GncArgs {
    nexg: i32,
    numjs: i32,
    implicit: i32,
    nodem1: *const i32,
    nodem2: *const i32,
    nodesj: *const i32,
    alphasj: *const f64,
    cond: *const f64,
    idxglo: *const i32,
    idxsymglo: *const i32,
    idiagn: *const i32,
    idiagm: *const i32,
    jposinrown: *const i32,
    jposinrowm: *const i32,
    nodes1: i32,
    ibound1: *const i32,
    x1: *const f64,
    top1: *const f64,
    bot1: *const f64,
    icelltype1: *const i32,
    rhs1: *mut f64,
    nodes2: i32,
    ibound2: *const i32,
    x2: *const f64,
    top2: *const f64,
    bot2: *const f64,
    icelltype2: *const i32,
    rhs2: *mut f64,
    nja: i32,
    njas: i32,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    isym: *const i32,
    ihc: *const i32,
    addpos: *mut i32,
    addval: *mut f64,
}

unsafe fn gnc(a: &GncArgs) -> Gnc<'_> {
    unsafe {
        let nexg = size(a.nexg);
        let numjs = size(a.numjs);
        let n1 = size(a.nodes1);
        let n2 = size(a.nodes2);
        let ict1 = if a.icelltype1.is_null() { 0 } else { n1 };
        let ict2 = if a.icelltype2.is_null() { 0 } else { n2 };
        let njs = if a.implicit != 0 { numjs * nexg } else { 0 };
        Gnc {
            nexg,
            numjs,
            implicit: a.implicit != 0,
            nodem1: values(a.nodem1, nexg),
            nodem2: values(a.nodem2, nexg),
            nodesj: values(a.nodesj, numjs * nexg),
            alphasj: values(a.alphasj, numjs * nexg),
            cond: values(a.cond, nexg),
            idxglo: values(a.idxglo, nexg),
            idxsymglo: values(a.idxsymglo, nexg),
            idiagn: values(a.idiagn, nexg),
            idiagm: values(a.idiagm, nexg),
            jposinrown: values(a.jposinrown, njs),
            jposinrowm: values(a.jposinrowm, njs),
            m1: GncModel {
                ibound: values(a.ibound1, n1),
                x: values(a.x1, n1),
                top: values(a.top1, n1),
                bot: values(a.bot1, n1),
                icelltype: values(a.icelltype1, ict1),
            },
            m2: GncModel {
                ibound: values(a.ibound2, n2),
                x: values(a.x2, n2),
                top: values(a.top2, n2),
                bot: values(a.bot2, n2),
                icelltype: values(a.icelltype2, ict2),
            },
        }
    }
}

unsafe fn rhs(a: &GncArgs) -> GncRhs<'_> {
    unsafe {
        let rhs2 = if a.rhs2.is_null() {
            None
        } else {
            Some(values_mut(a.rhs2, size(a.nodes2)))
        };
        GncRhs {
            rhs1: values_mut(a.rhs1, size(a.nodes1)),
            rhs2,
        }
    }
}

unsafe fn conn(a: &GncArgs) -> GncConnections<'_> {
    unsafe {
        let nja = size(a.nja);
        GncConnections {
            ia: values(a.ia, size(a.nodes1) + 1),
            ja: values(a.ja, nja),
            jas: values(a.jas, nja),
            isym: values(a.isym, nja),
            ihc: values(a.ihc, size(a.njas)),
        }
    }
}

unsafe fn additions(a: &GncArgs) -> Additions<'_> {
    unsafe {
        let n = 4 * size(a.numjs) * size(a.nexg);
        Additions {
            ipos: values_mut(a.addpos, n),
            value: values_mut(a.addval, n),
            n: 0,
        }
    }
}

/// Ghost-node terms; returns the number of matrix additions
/// (see `Gnc::fc`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ghost_node_rs_fc(a: *const GncArgs) -> i32 {
    unsafe {
        let a = &*a;
        let mut add = additions(a);
        gnc(a).fc(&mut rhs(a), &mut add);
        add.n as i32
    }
}

/// Newton-Raphson terms; returns the number of matrix additions. A null
/// `ihc` takes the connection types and `condsat` from the model
/// connections (see `Gnc::newton`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ghost_node_rs_fn(
    a: *const GncArgs,
    ncondsat: i32,
    condsat: *const f64,
    ihc: *const i32,
    ivarcv: i32,
) -> i32 {
    unsafe {
        let a = &*a;
        let g = gnc(a);
        let mut add = additions(a);
        let c = conn(a);
        let (cn, ihc) = if ihc.is_null() {
            (Some(&c), &[][..])
        } else {
            (None, values(ihc, g.nexg))
        };
        g.newton(
            values(condsat, size(ncondsat)),
            cn,
            ihc,
            ivarcv,
            &mut rhs(a),
            &mut add,
        );
        add.n as i32
    }
}

/// Correction flow of ghost node `ignc` (1-based); see `Gnc::delta_q`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ghost_node_rs_delta_q(a: *const GncArgs, ignc: i32) -> f64 {
    unsafe { gnc(&*a).delta_q(ignc as usize - 1) }
}

/// Add the corrections to the model flows; see `Gnc::cq`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn ghost_node_rs_cq(a: *const GncArgs, flowja: *mut f64) {
    unsafe {
        let a = &*a;
        gnc(a).cq(&conn(a), values_mut(flowja, size(a.nja)));
    }
}

/// The arguments of the GNC stage of a GWF model run from Rust: the
/// arguments of the standard and the Newton-Raphson terms (the latter with
/// the cell types of the model), whether the GNC is within one model
/// (`smgnc`; the Fortran runs the stage otherwise), and the saturated
/// conductances and vertical conductance option of the Newton-Raphson
/// terms.
#[repr(C)]
pub struct GncStageArgs {
    pub fc: GncArgs,
    pub fn_: GncArgs,
    pub smgnc: i32,
    pub ncondsat: i32,
    pub condsat: *const f64,
    pub ivarcv: i32,
}

/// Run the GNC flow stage (gnc_cq): add the ghost-node corrections to the
/// flows `flowja`. Returns false when the Fortran must run the stage.
///
/// # Safety
/// `flowja` holds the model's connections.
pub unsafe fn run_cq_stage(s: &GncStageArgs, flowja: *mut f64) -> bool {
    if s.smgnc == 0 {
        return false;
    }
    unsafe { ghost_node_rs_cq(&s.fc, flowja) };
    true
}

/// Run the GNC fill-coefficients stage (gnc_fc: the conductances read
/// from the matrix values, then the ghost-node terms) or its Newton-Raphson
/// terms when `newton` (gnc_fn), adding them to the matrix values `amat`.
/// Returns false when the Fortran must run the stage.
///
/// # Safety
/// The arrays of the arguments hold the sizes they give, and the matrix
/// positions are within `amat`.
pub unsafe fn run_stage(s: &GncStageArgs, newton: bool, amat: &mut [f64]) -> bool {
    if s.smgnc == 0 {
        return false;
    }
    unsafe {
        let (a, n) = if newton {
            let n = ghost_node_rs_fn(&s.fn_, s.ncondsat, s.condsat, std::ptr::null(), s.ivarcv);
            (&s.fn_, n)
        } else {
            // the saturated conductance of each ghost-node connection
            // (gnc_fmsav)
            let nexg = s.fc.nexg.max(0) as usize;
            let idxglo = values(s.fc.idxglo, nexg);
            let cond = values_mut(s.fc.cond as *mut f64, nexg);
            for i in 0..nexg {
                cond[i] = if idxglo[i] > 0 {
                    amat[(idxglo[i] - 1) as usize]
                } else {
                    DZERO
                };
            }
            (&s.fc, ghost_node_rs_fc(&s.fc))
        };
        let n = n.max(0) as usize;
        add_at(values(a.addpos, n), values(a.addval, n), amat);
    }
    true
}

/// Run the ghost-node terms of an exchange (gnc_fc of an exchange GNC):
/// the conductance `cond` of each connection, then the terms, added to
/// the matrix values `amat`.
///
/// # Safety
/// The arrays of `a` hold the sizes it gives, and the matrix positions are
/// within `amat`.
pub unsafe fn run_exchange_fc(a: &GncArgs, cond: &[f64], amat: &mut [f64]) {
    unsafe {
        let nexg = a.nexg.max(0) as usize;
        values_mut(a.cond as *mut f64, nexg).copy_from_slice(&cond[..nexg]);
        let n = ghost_node_rs_fc(a).max(0) as usize;
        add_at(values(a.addpos, n), values(a.addval, n), amat);
    }
}

/// Run the Newton-Raphson ghost-node terms of an exchange (gnc_fn of an
/// exchange GNC) with the saturated conductances `condsat` and connection
/// types `ihc` of the exchange, added to the matrix values `amat`.
///
/// # Safety
/// As [`run_exchange_fc`]; `condsat` and `ihc` hold `nexg` values.
pub unsafe fn run_exchange_fn(
    a: &GncArgs,
    condsat: &[f64],
    ihc: &[i32],
    ivarcv: i32,
    amat: &mut [f64],
) {
    unsafe {
        let n = ghost_node_rs_fn(
            a,
            condsat.len() as i32,
            condsat.as_ptr(),
            ihc.as_ptr(),
            ivarcv,
        );
        let n = n.max(0) as usize;
        add_at(values(a.addpos, n), values(a.addval, n), amat);
    }
}

/// What the Fortran GNC object of a GWF model holds for its stage run from
/// Rust: the buffers of the matrix additions.
#[repr(C)]
pub struct GncObjectArgs {
    pub addpos: *mut i32,
    pub addval: *mut f64,
}

/// The GNC stage arguments of the GWF model at memory path `model`, with
/// its connections at memory path `con`, read from the memory store, with
/// the addition buffers of the GNC object (gnc_args, gnc_stage_args).
///
/// # Safety
/// The variables of the model, its DIS, connections, NPF, and GNC are
/// allocated.
pub unsafe fn stage_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    con: &str,
    o: &GncObjectArgs,
) -> GncStageArgs {
    let gnc = format!("{model}/GNC");
    let dis = format!("{model}/DIS");
    let npf = format!("{model}/NPF");
    unsafe {
        let implicit = store.scalar::<i32>(&gnc, "IMPLICIT") != 0;
        let smgnc = store.scalar::<i32>(&gnc, "SMGNC") != 0;
        let nodes: i32 = store.scalar(&dis, "NODES");
        let jpos = |store: &mut MemoryStore, name: &str| {
            if implicit {
                store.data_of(&gnc, name) as *const i32
            } else {
                std::ptr::null()
            }
        };
        let ibound = store.data_of(model, "IBOUND") as *const i32;
        let x = store.data_of(model, "X") as *const f64;
        let top = store.data_of(&dis, "TOP") as *const f64;
        let bot = store.data_of(&dis, "BOT") as *const f64;
        let rhs = store.data_of(model, "RHS") as *mut f64;
        let fc = GncArgs {
            nexg: store.scalar(&gnc, "NEXG"),
            numjs: store.scalar(&gnc, "NUMJS"),
            implicit: implicit as i32,
            nodem1: store.data_of(&gnc, "NODEM1") as *const i32,
            nodem2: store.data_of(&gnc, "NODEM2") as *const i32,
            nodesj: store.data_of(&gnc, "NODESJ") as *const i32,
            alphasj: store.data_of(&gnc, "ALPHASJ") as *const f64,
            cond: store.data_of(&gnc, "COND") as *const f64,
            idxglo: store.data_of(&gnc, "IDXGLO") as *const i32,
            idxsymglo: store.data_of(&gnc, "IDXSYMGLO") as *const i32,
            idiagn: store.data_of(&gnc, "IDIAGN") as *const i32,
            idiagm: store.data_of(&gnc, "IDIAGM") as *const i32,
            jposinrown: jpos(store, "JPOSINROWN"),
            jposinrowm: jpos(store, "JPOSINROWM"),
            nodes1: nodes,
            ibound1: ibound,
            x1: x,
            top1: top,
            bot1: bot,
            icelltype1: std::ptr::null(),
            rhs1: rhs,
            nodes2: nodes,
            ibound2: ibound,
            x2: x,
            top2: top,
            bot2: bot,
            icelltype2: std::ptr::null(),
            // the two models are one
            rhs2: std::ptr::null_mut(),
            nja: store.scalar(con, "NJA"),
            njas: store.scalar(con, "NJAS"),
            ia: store.data_of(con, "IA") as *const i32,
            ja: store.data_of(con, "JA") as *const i32,
            jas: store.data_of(con, "JAS") as *const i32,
            isym: store.data_of(con, "ISYM") as *const i32,
            ihc: store.data_of(con, "IHC") as *const i32,
            addpos: o.addpos,
            addval: o.addval,
        };
        // the Newton-Raphson terms use the cell types of the model
        let icelltype = store.data_of(&npf, "ICELLTYPE") as *const i32;
        let fn_ = GncArgs {
            icelltype1: icelltype,
            icelltype2: icelltype,
            ..std::ptr::read(&fc)
        };
        GncStageArgs {
            fc,
            fn_,
            smgnc: smgnc as i32,
            ncondsat: store.len_of(&npf, "CONDSAT") as i32,
            condsat: store.data_of(&npf, "CONDSAT") as *const f64,
            ivarcv: store.scalar(&npf, "IVARCV"),
        }
    }
}
