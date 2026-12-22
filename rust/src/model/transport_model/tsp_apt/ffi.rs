//! C entry points for TspAptModule.
//!
//! # Safety
//! AptArgs gives each array with its length. A budget term with a null
//! `id1` is absent; its arrays hold `maxlist` values (`auxvar`
//! `naux * maxlist`). Term arrays come in groups of `nterm`, and the matrix
//! additions hold `maxadd` values. `rhs` holds the rows of the model.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{Apt, BudTerm, Term};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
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
            naux,
            id1: values(b.id1, maxlist),
            id2: values(b.id2, maxlist),
            flow: values(b.flow, maxlist),
            auxvar: values(b.auxvar, naux * maxlist),
        }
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
