//! C entry points for GwfHfbModule.
//!
//! # Safety
//! `args` describes the model grid (see GridArgs), `icelltype` and `ibound`
//! hold a value for each cell and `hnew` for each cell of the model, and the
//! barrier arrays and `viscratio`, `aterm`, `condsav`, `csatsav`, `condhfb`,
//! and `apply` hold `nhfb` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Barriers, Grid, condsat_modify, condsat_reset, cq, fc, locate, xt3d_conductance};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid, size};

/// Number of cells, connections, and symmetric connections of the grid.
unsafe fn sizes(a: &GridArgs) -> (usize, usize, usize) {
    let g = unsafe { grid(a) };
    (g.nodes, g.ja.len(), g.hwva.len())
}

/// The arrays of the grid a barrier needs.
unsafe fn hfb_grid<'a>(a: &'a GridArgs, icelltype: *const i32) -> Grid<'a> {
    unsafe {
        let g = grid(a);
        Grid {
            ia: g.ia,
            ja: g.ja,
            jas: g.jas,
            ihc: g.ihc,
            hwva: g.hwva,
            top: g.top,
            bot: g.bot,
            icelltype: values(icelltype, g.nodes),
        }
    }
}

unsafe fn barriers<'a>(
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
) -> Barriers<'a> {
    let n = size(nhfb);
    unsafe {
        Barriers {
            noden: values(noden, n),
            nodem: values(nodem, n),
            idxloc: values(idxloc, n),
            hydchr: values(hydchr, n),
        }
    }
}

/// Position of each barrier's connection and the earlier barrier on the
/// same connection, if any.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_locate(
    args: *const GridArgs,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *mut i32,
    dup: *mut i32,
) {
    let n = size(nhfb);
    unsafe {
        let a = &*args;
        let (_, _, njas) = sizes(a);
        let g = hfb_grid(a, std::ptr::null());
        locate(
            &g,
            values(noden, n),
            values(nodem, n),
            njas,
            values_mut(idxloc, n),
            values_mut(dup, n),
        );
    }
}

/// Combine the saturated conductances with the barriers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_condsat_modify(
    args: *const GridArgs,
    icelltype: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    inewton: i32,
    condsat: *mut f64,
    csatsav: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (_, _, njas) = sizes(a);
        let b = barriers(nhfb, noden, nodem, idxloc, hydchr);
        condsat_modify(
            &hfb_grid(a, icelltype),
            &b,
            inewton,
            values_mut(condsat, njas),
            values_mut(csatsav, size(nhfb)),
        );
    }
}

/// Restore the saturated conductances.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_condsat_reset(
    args: *const GridArgs,
    nhfb: i32,
    idxloc: *const i32,
    condsat: *mut f64,
    csatsav: *const f64,
) {
    unsafe {
        let g = grid(&*args);
        let n = size(nhfb);
        condsat_reset(
            g.jas,
            values(idxloc, n),
            values_mut(condsat, g.hwva.len()),
            values(csatsav, n),
        );
    }
}

/// Conductance of each barrier for the XT3D correction; `flows` is 1 for
/// the flow calculation.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_xt3d_conductance(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    inewton: i32,
    flows: i32,
    hnew: *const f64,
    viscratio: *const f64,
    condhfb: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nodes, _, _) = sizes(a);
        let n = size(nhfb);
        xt3d_conductance(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            inewton,
            flows != 0,
            values(hnew, nodes),
            values(viscratio, n),
            values_mut(condhfb, n),
        );
    }
}

/// Conductance of each barrier's connection combined with the barrier.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_fc(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    ivsc: i32,
    hnew: *const f64,
    viscratio: *const f64,
    aterm: *const f64,
    condsav: *mut f64,
    apply: *mut i32,
) {
    unsafe {
        let a = &*args;
        let (nodes, _, _) = sizes(a);
        let n = size(nhfb);
        fc(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            ivsc,
            values(hnew, nodes),
            values(viscratio, n),
            values(aterm, n),
            values_mut(condsav, n),
            values_mut(apply, n),
        );
    }
}

/// Flow across each barrier.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_cq(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    ivsc: i32,
    hnew: *const f64,
    condsav: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nodes, nja, _) = sizes(a);
        cq(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            ivsc,
            values(hnew, nodes),
            values(condsav, size(nhfb)),
            values_mut(flowja, nja),
        );
    }
}

/// Replace the conductance of each barrier's connection in the matrix
/// values `amat` (`namat` entries) with the conductance combined with the
/// barrier; `isym` and `idxglo` hold `nja` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_assemble_fc(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    ivsc: i32,
    hnew: *const f64,
    viscratio: *const f64,
    isym: *const i32,
    idxglo: *const i32,
    namat: i32,
    amat: *mut f64,
    condsav: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nodes, nja, _) = sizes(a);
        let n = size(nhfb);
        super::assemble_fc(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            ivsc,
            values(hnew, nodes),
            values(viscratio, n),
            values(isym, nja),
            values(idxglo, nja),
            values_mut(amat, size(namat)),
            values_mut(condsav, n),
        );
    }
}
