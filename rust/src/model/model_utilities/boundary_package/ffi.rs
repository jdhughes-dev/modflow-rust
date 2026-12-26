//! C entry points for the boundary flows of BndModule, and the boundary
//! arguments the stress packages share.
//!
//! # Safety
//! Boundary arrays hold `nbound` values (`auxvar` `naux` for each), cell
//! arrays `nodes` values (`ia` one more), and `flowja` `nja` values. An
//! array that is not allocated is passed as null.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_void;
use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::{Boundaries, assemble, assemble_diagonal, cq_simrate, cq_simtomvr};

/// Boundaries of a package, as the Fortran passes them.
#[repr(C)]
pub struct BoundaryArgs {
    pub nbound: i32,
    pub nodes: i32,
    pub naux: i32,
    pub iauxmultcol: i32,
    pub nodelist: *const i32,
    pub ibound: *const i32,
    pub xnew: *const f64,
    pub auxvar: *const f64,
    pub viscratio: *const f64,
}

/// `n` values at `p`, or none when `p` is null or `n` is zero.
pub unsafe fn values<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if p.is_null() || n == 0 {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

/// `n` values at `p` to update, or none when `p` is null or `n` is zero.
pub unsafe fn values_mut<'a, T>(p: *mut T, n: usize) -> &'a mut [T] {
    if p.is_null() || n == 0 {
        &mut []
    } else {
        unsafe { from_raw_parts_mut(p, n) }
    }
}

/// Number of boundaries and of cells.
pub fn sizes(a: &BoundaryArgs) -> (usize, usize) {
    (a.nbound.max(0) as usize, a.nodes.max(0) as usize)
}

/// Boundary arguments as slices.
pub unsafe fn boundaries(a: &BoundaryArgs) -> Boundaries<'_> {
    let (nb, n) = sizes(a);
    let naux = a.naux.max(0) as usize;
    unsafe {
        Boundaries {
            nodelist: values(a.nodelist, nb),
            ibound: values(a.ibound, n),
            xnew: values(a.xnew, n),
            naux,
            iauxmultcol: a.iauxmultcol,
            auxvar: values(a.auxvar, naux * nb),
            viscratio: values(a.viscratio, nb),
        }
    }
}

/// Flow from each boundary into its cell (bnd_cq_simrate).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn bnd_rs_cq_simrate(
    nbound: i32,
    nodes: i32,
    nja: i32,
    nodelist: *const i32,
    ibound: *const i32,
    ia: *const i32,
    hcof: *const f64,
    rhs: *const f64,
    hnew: *const f64,
    flowja: *mut f64,
    simvals: *mut f64,
) {
    let nb = nbound.max(0) as usize;
    let n = nodes.max(0) as usize;
    unsafe {
        cq_simrate(
            values(nodelist, nb),
            values(ibound, n),
            values(ia, n + 1),
            values(hcof, nb),
            values(rhs, nb),
            values(hnew, n),
            values_mut(flowja, nja.max(0) as usize),
            values_mut(simvals, nb),
        );
    }
}

/// Flow from each boundary sent to the mover (bnd_cq_simtomvr).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bnd_rs_cq_simtomvr(
    nbound: i32,
    nodes: i32,
    nodelist: *const i32,
    ibound: *const i32,
    qtomvr: *const f64,
    simvals: *mut f64,
    simtomvr: *mut f64,
) {
    let nb = nbound.max(0) as usize;
    unsafe {
        cq_simtomvr(
            values(nodelist, nb),
            values(ibound, nodes.max(0) as usize),
            values(qtomvr, nb),
            values_mut(simvals, nb),
            values_mut(simtomvr, nb),
        );
    }
}

/// Add the terms of each boundary to the model right-hand side and the
/// matrix values (bnd_fc); `wetlake` is 1 to leave out boundaries in wet
/// lake cells. `ia` holds `nodes + 1` and `idxglo` `nja` values, and `amat`
/// `namat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bnd_rs_fc(
    nbound: i32,
    nodes: i32,
    nja: i32,
    namat: i32,
    nodelist: *const i32,
    ibound: *const i32,
    wetlake: i32,
    hcof: *mut f64,
    bndrhs: *mut f64,
    ia: *const i32,
    idxglo: *const i32,
    rhs: *mut f64,
    amat: *mut f64,
) {
    let nb = nbound.max(0) as usize;
    let nodes = nodes.max(0) as usize;
    unsafe {
        assemble(
            values(nodelist, nb),
            values(ibound, nodes),
            wetlake != 0,
            values_mut(hcof, nb),
            values_mut(bndrhs, nb),
            values(ia, nodes + 1),
            values(idxglo, nja.max(0) as usize),
            values_mut(rhs, nodes),
            values_mut(amat, namat.max(0) as usize),
        );
    }
}

/// Add the nonzero diagonal term of each boundary to the matrix values
/// (drn_fn, wel_fn). `ia` holds `nodes + 1` and `idxglo` `nja` values, and
/// `amat` `namat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bnd_rs_add_diagonal(
    nbound: i32,
    nodes: i32,
    nja: i32,
    namat: i32,
    nodelist: *const i32,
    terms: *const f64,
    ia: *const i32,
    idxglo: *const i32,
    amat: *mut f64,
) {
    let nb = nbound.max(0) as usize;
    unsafe {
        assemble_diagonal(
            values(nodelist, nb),
            values(terms, nb),
            values(ia, nodes.max(0) as usize + 1),
            values(idxglo, nja.max(0) as usize),
            values_mut(amat, namat.max(0) as usize),
        );
    }
}

/// The arguments of a boundary package's fill-coefficients stage run from
/// Rust: its number of boundaries, `wetlake` (1 to leave out wet lake
/// cells, 0 not to, or -1 when the package fills its own terms in the
/// Fortran), and its cell numbers and terms.
#[repr(C)]
pub struct BndFcArgs {
    pub nbound: i32,
    pub wetlake: i32,
    pub nodelist: *const i32,
    pub ibound: *const i32,
    pub hcof: *mut f64,
    pub rhs: *mut f64,
    /// the package's own fc arguments when Rust runs its fc (IST), or null
    pub pak: *const c_void,
}

/// Add a boundary package's terms to the model right-hand side and the
/// matrix values (bnd_fc). Returns false when the package fills its own
/// terms in the Fortran.
///
/// # Safety
/// The arrays of `b` hold `nbound` values, and `ibound` the model's nodes.
pub unsafe fn run_fc_stage(
    b: &BndFcArgs,
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) -> bool {
    if b.wetlake < 0 {
        return false;
    }
    let nb = b.nbound.max(0) as usize;
    unsafe {
        assemble(
            values(b.nodelist, nb),
            values(b.ibound, rhs.len()),
            b.wetlake != 0,
            values_mut(b.hcof, nb),
            values_mut(b.rhs, nb),
            ia,
            idxglo,
            rhs,
            amat,
        );
    }
    true
}
