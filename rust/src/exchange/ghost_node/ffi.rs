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
