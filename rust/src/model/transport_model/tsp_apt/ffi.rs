//! C entry points for TspAptModule.
//!
//! # Safety
//! AptArgs gives each array with its length. A budget term with a null
//! `id1` is absent; its arrays hold `maxlist` values (`auxvar`
//! `naux * maxlist`). Term arrays come in groups of `nterm`, and the matrix
//! additions hold `maxadd` values. `rhs` holds the rows of the model.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Apt, BudObjPositions, BudObjTerm, BudTerm, COND_NONE, COND_UZE, Term};
use crate::model::model_utilities::boundary_package::cq_simrate;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::utilities::budget::{Budget, LENBUDTXT, rate_accumulator};
use crate::utilities::matrix::matrix_base::ffi::matrix_rs_add_at;

/// The most package terms of a package (APT_MAXTERM).
const MAXTERM: usize = 8;

#[repr(C)]
pub struct BudTermArgs {
    nlist: i32,
    maxlist: i32,
    naux: i32,
    id1: *const i32,
    id2: *const i32,
    flow: *const f64,
    auxvar: *const f64,
}

#[repr(C)]
pub struct TermArgs {
    kind: i32,
    nconc: i32,
    heatlat: f64,
    bud: BudTermArgs,
    conc: *const f64,
}

#[repr(C)]
pub struct AptArgs {
    ncv: i32,
    layout: i32,
    ifmvr: i32,
    nxnew: i32,
    nidx: i32,
    nfjfidx: i32,
    nvol: i32,
    ncond: i32,
    eqnsclfac: f64,
    delt: f64,
    xnew: *const f64,
    xnewpak: *const f64,
    xoldpak: *const f64,
    iboundpak: *const i32,
    qmfrommvr: *const f64,
    idxlocnode: *const i32,
    idxpakdiag: *const i32,
    idxdglo: *const i32,
    idxoffdglo: *const i32,
    idxsymdglo: *const i32,
    idxsymoffdglo: *const i32,
    idxfjfdglo: *const i32,
    idxfjfoffdglo: *const i32,
    vnew: *mut f64,
    vold: *const f64,
    ktf: *const f64,
    rfeatthk: *const f64,
    gwf: BudTermArgs,
    sto: BudTermArgs,
    tmvr: BudTermArgs,
    fjf: BudTermArgs,
}

/// Arguments of the expanded fc of a package for a solution run from Rust
/// (AptFcArgsType): `active` 0 when the Fortran runs the fc, the rows
/// `neq` of the model, the first `nterm` package terms, and the buffers of
/// `maxadd` matrix additions.
#[repr(C)]
pub struct AptFcArgs {
    active: i32,
    neq: i32,
    nterm: i32,
    maxadd: i32,
    a: AptArgs,
    terms: [TermArgs; MAXTERM],
    addpos: *mut i32,
    addval: *mut f64,
}

/// Run the expanded fc of a package (apt_fc_expanded): add its terms to the
/// model right-hand side `rhs` and the solution's matrix values `amat` of
/// `namat` entries. Returns false when the Fortran runs it.
///
/// # Safety
/// `rhs` holds `neq` values and the arguments are those of the package.
pub unsafe fn run_fc_stage(f: &AptFcArgs, rhs: *mut f64, namat: i32, amat: *mut f64) -> bool {
    if f.active == 0 {
        return false;
    }
    unsafe {
        let nadd = tsp_apt_rs_fc(
            &f.a,
            f.terms.as_ptr(),
            f.nterm,
            f.neq,
            rhs,
            f.maxadd,
            f.addpos,
            f.addval,
        );
        matrix_rs_add_at(nadd, f.addpos, f.addval, namat, amat);
    }
    true
}

unsafe fn bud(b: &BudTermArgs) -> BudTerm<'_> {
    let maxlist = size(b.maxlist);
    let naux = size(b.naux);
    unsafe {
        BudTerm {
            nlist: size(b.nlist),
            maxlist,
            naux,
            id1: values(b.id1, maxlist),
            id2: values(b.id2, maxlist),
            flow: values(b.flow, maxlist),
            auxvar: values(b.auxvar, naux * maxlist),
        }
    }
}

/// A flow budget term, with no entries when absent.
unsafe fn bud_or_empty(b: &BudTermArgs) -> BudTerm<'_> {
    if b.id1.is_null() {
        BudTerm {
            nlist: 0,
            maxlist: 0,
            naux: 0,
            id1: &[],
            id2: &[],
            flow: &[],
            auxvar: &[],
        }
    } else {
        unsafe { bud(b) }
    }
}

unsafe fn optional_bud(b: &BudTermArgs) -> Option<BudTerm<'_>> {
    if b.id1.is_null() {
        None
    } else {
        unsafe { Some(bud(b)) }
    }
}

unsafe fn term(t: &TermArgs) -> Term<'_> {
    unsafe {
        Term {
            kind: t.kind,
            bud: bud(&t.bud),
            conc: values(t.conc, size(t.nconc)),
            heatlat: t.heatlat,
        }
    }
}

unsafe fn apt(a: &AptArgs) -> Apt<'_> {
    let ncv = size(a.ncv);
    let nidx = size(a.nidx);
    let nfjf = size(a.nfjfidx);
    let nvol = size(a.nvol);
    let ncond = size(a.ncond);
    unsafe {
        Apt {
            ncv,
            layout: a.layout,
            eqnsclfac: a.eqnsclfac,
            delt: a.delt,
            xnew: values(a.xnew, size(a.nxnew)),
            xnewpak: values(a.xnewpak, ncv),
            xoldpak: values(a.xoldpak, ncv),
            iboundpak: values(a.iboundpak, ncv),
            qmfrommvr: values(a.qmfrommvr, ncv),
            idxlocnode: values(a.idxlocnode, ncv),
            idxpakdiag: values(a.idxpakdiag, ncv),
            idxdglo: values(a.idxdglo, nidx),
            idxoffdglo: values(a.idxoffdglo, nidx),
            idxsymdglo: values(a.idxsymdglo, nidx),
            idxsymoffdglo: values(a.idxsymoffdglo, nidx),
            idxfjfdglo: values(a.idxfjfdglo, nfjf),
            idxfjfoffdglo: values(a.idxfjfoffdglo, nfjf),
            gwf: bud(&a.gwf),
            sto: optional_bud(&a.sto),
            tmvr: optional_bud(&a.tmvr),
            fjf: optional_bud(&a.fjf),
            ifmvr: a.ifmvr != 0,
            vnew: values_mut(a.vnew, nvol),
            vold: values(a.vold, nvol),
            ktf: values(a.ktf, ncond),
            rfeatthk: values(a.rfeatthk, ncond),
        }
    }
}

/// Feature terms for the matrix: adds to `rhs` and returns the number of
/// matrix additions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_apt_rs_fc(
    a: *const AptArgs,
    terms: *const TermArgs,
    nterm: i32,
    neq: i32,
    rhs: *mut f64,
    maxadd: i32,
    ipos: *mut i32,
    value: *mut f64,
) -> i32 {
    unsafe {
        let mut m = apt(&*a);
        let targs = values(terms, size(nterm));
        let mut ts = Vec::with_capacity(targs.len());
        for t in targs {
            ts.push(term(t));
        }
        let n = size(maxadd);
        m.fc_expanded(
            &ts,
            values_mut(rhs, size(neq)),
            values_mut(ipos, n),
            values_mut(value, n),
        ) as i32
    }
}

/// One entry of a package term; `n1` and `n2` are returned 1-based.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_apt_rs_term(
    a: *const AptArgs,
    t: *const TermArgs,
    ientry: i32,
    n1: *mut i32,
    n2: *mut i32,
    rrate: *mut f64,
    rhsval: *mut f64,
    hcofval: *mut f64,
) {
    unsafe {
        let m = apt(&*a);
        let v = m.term(&term(&*t), ientry as usize - 1);
        *n1 = v.n1 as i32 + 1;
        *n2 = v.n2 as i32 + 1;
        *rrate = v.rrate;
        *rhsval = v.rhs;
        *hcofval = v.hcof;
    }
}

/// Storage term of feature `n` (1-based).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_apt_rs_stor_term(
    a: *const AptArgs,
    n: i32,
    rrate: *mut f64,
    rhsval: *mut f64,
    hcofval: *mut f64,
) {
    unsafe {
        let mut m = apt(&*a);
        let v = m.stor_term(n as usize - 1);
        *rrate = v.rrate;
        *rhsval = v.rhs;
        *hcofval = v.hcof;
    }
}

/// New and old volume of feature `icv` (1-based).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_apt_rs_volumes(
    a: *const AptArgs,
    icv: i32,
    vnew: *mut f64,
    vold: *mut f64,
) {
    unsafe {
        let mut m = apt(&*a);
        let (v1, v0) = m.get_volumes(icv as usize - 1);
        *vnew = v1;
        *vold = v0;
    }
}

/// Feature-cell coefficients for the budget; `hcof` and `rhs` hold
/// `nbound` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_apt_rs_cfupdate(
    a: *const AptArgs,
    nbound: i32,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let m = apt(&*a);
        let nb = size(nbound);
        m.cfupdate(values_mut(hcof, nb), values_mut(rhs, nb));
    }
}

/// Storage rate of each feature; `qsto` holds `ncv` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_apt_rs_qsto(a: *const AptArgs, qsto: *mut f64) {
    unsafe {
        let mut m = apt(&*a);
        let ncv = m.ncv;
        m.storage_rates(values_mut(qsto, ncv));
    }
}

/// A term of the package budget object (BudgetTermType) for Rust
/// (AptBudObjTermType): its flow type, `isfjf` 1 for FLOW-JA-FACE, which
/// the budget table leaves out, and its arrays of `maxlist` entries
/// (`auxvar` `naux * maxlist`); Rust writes `nlist`.
#[repr(C)]
pub struct BudObjTermArgs {
    text: [u8; LENBUDTXT],
    isfjf: i32,
    maxlist: i32,
    naux: i32,
    nlist: *mut i32,
    id1: *mut i32,
    id2: *mut i32,
    flow: *mut f64,
    auxvar: *mut f64,
}

/// Arguments of the flow stage of a package (AptCqArgsType): its matrix
/// arguments, the first `nterm` package terms, its boundary coefficients
/// (`nbound`), storage rates and constant feature flows (`ncv`), feature
/// auxiliary variables (`naux * ncv`), the auxiliary variables of the flow
/// package (`nfpauxvar`, `fpnaux` to a connection, the feature values going
/// to `iauxfpconc`, 0 for none), and the `nbudterm` terms of its budget
/// object, whose package terms follow `idxprepak` with the conduction
/// term of kind `icond` (COND_) after them, from the flow budget term
/// `cbud` for LKE and MWE, with its budget table.
#[repr(C)]
pub struct AptCqArgs {
    nbound: i32,
    nterm: i32,
    maxbound: i32,
    naux: i32,
    iauxfpconc: i32,
    fpnaux: i32,
    nfpauxvar: i32,
    nbudterm: i32,
    idxprepak: i32,
    idxlastpak: i32,
    icond: i32,
    a: AptArgs,
    terms: [TermArgs; MAXTERM],
    cbud: BudTermArgs,
    hcof: *mut f64,
    rhs: *mut f64,
    qsto: *mut f64,
    ccterm: *mut f64,
    featureauxvar: *const f64,
    fpauxvar: *mut f64,
    budterms: *const BudObjTermArgs,
    budtable: *mut Budget,
}

/// Run the flow stage of a package (apt_cq): the feature-cell
/// coefficients, the flow of each boundary into its cell added to the
/// diagonal of `flowja` (bnd_cq), the storage rates, the feature values
/// copied to the flow package, and the budget object with its table.
/// Returns false, having changed only the budget table, which it starts
/// over, when the table's names do not match, for the Fortran to report,
/// or when a UZE term is too short for its thermal equilibrium term.
///
/// # Safety
/// `nodelist`, `simvals` hold `nbound` values; `ibound` and `x` the model
/// cells, `ia` their offsets, and `flowja` the model connections.
#[allow(clippy::too_many_arguments)]
pub unsafe fn run_cq_stage(
    c: &AptCqArgs,
    nodelist: &[i32],
    ibound: &[i32],
    ia: &[i32],
    x: &[f64],
    flowja: &mut [f64],
    simvals: &mut [f64],
) -> bool {
    unsafe {
        let nbudterm = size(c.nbudterm);
        let budargs = values(c.budterms, nbudterm);
        let budget = &mut *c.budtable;
        // the table of the step starts over (accumulate_terms); the Fortran
        // starts it over too when it runs the stage
        budget.reset();
        let names: Vec<&str> = budargs
            .iter()
            .filter(|b| b.isfjf == 0)
            .map(|b| std::str::from_utf8(&b.text).unwrap_or(""))
            .collect();
        if !budget.names_match(&names) {
            return false;
        }
        let nb = size(c.nbound);
        let ncv = size(c.a.ncv);
        let hcof = values_mut(c.hcof, nb);
        let rhs = values_mut(c.rhs, nb);
        let qsto = values_mut(c.qsto, ncv);
        let mut m = apt(&c.a);
        let targs = &c.terms[..size(c.nterm)];
        let terms: Vec<Term> = targs.iter().map(|t| term(t)).collect();
        let mut bud: Vec<BudObjTerm> = budargs
            .iter()
            .map(|b| {
                let maxlist = size(b.maxlist);
                let naux = size(b.naux);
                BudObjTerm {
                    nlist: size(*b.nlist),
                    naux,
                    id1: values_mut(b.id1, maxlist),
                    id2: values_mut(b.id2, maxlist),
                    flow: values_mut(b.flow, maxlist),
                    auxvar: values_mut(b.auxvar, naux * maxlist),
                    count: 0,
                }
            })
            .collect();
        // UZE's thermal equilibrium term reads an entry of each term for
        // each connection; a term with fewer is left to the Fortran
        if c.icond == COND_UZE && !m.thermal_equilibrium_fits(&bud, size(c.idxlastpak) - 1) {
            return false;
        }
        m.cfupdate(hcof, rhs);
        cq_simrate(nodelist, ibound, ia, hcof, rhs, x, flowja, simvals);
        m.storage_rates(qsto);
        m.copy_to_flow_package(
            size(c.iauxfpconc),
            size(c.fpnaux),
            values_mut(c.fpauxvar, size(c.nfpauxvar)),
        );
        let naux = size(c.naux);
        let idx = m.fill_budobj(
            &terms,
            hcof,
            rhs,
            x,
            qsto,
            size(c.maxbound),
            naux,
            values(c.featureauxvar, naux * ncv),
            values_mut(c.ccterm, ncv),
            &BudObjPositions {
                has_fjf: budargs.first().is_some_and(|b| b.isfjf != 0),
                has_tmvr: budargs
                    .iter()
                    .any(|b| std::str::from_utf8(&b.text).unwrap_or("").trim() == "TO-MVR"),
                idxprepak: size(c.idxprepak),
                idxlastpak: size(c.idxlastpak),
            },
            &mut bud,
        );
        if c.icond != COND_NONE {
            m.fill_conduction(
                c.icond,
                &bud_or_empty(&c.cbud),
                x,
                size(c.maxbound),
                ia,
                &mut bud,
                idx,
                values_mut(c.ccterm, ncv),
                simvals,
                flowja,
            );
        }
        // the budget table of the step (accumulate_terms)
        for (b, t) in budargs.iter().zip(&bud) {
            *b.nlist = t.nlist as i32;
            if b.isfjf == 0 {
                let (rin, rout) = rate_accumulator(&t.flow[..t.nlist]);
                budget.add_entry(rin, rout, std::str::from_utf8(&b.text).unwrap_or(""), None);
            }
        }
    }
    true
}
