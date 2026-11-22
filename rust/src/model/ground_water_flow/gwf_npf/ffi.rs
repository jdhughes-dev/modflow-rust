//! C entry points for the default flow of GwfNpfModule.
//!
//! # Safety
//! Cell arrays hold `nodes` values (`ia` one more), position arrays `nja`,
//! and symmetric connection arrays `njas`. An angle or normal array that is
//! not allocated is passed as null.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::Npf;

/// Options and arrays, as the Fortran passes them.
#[repr(C)]
pub struct NpfArgs {
    nodes: i32,
    nja: i32,
    njas: i32,
    inewton: i32,
    ivarcv: i32,
    idewatcv: i32,
    iperched: i32,
    ihighcellsat: i32,
    icellavg: i32,
    iavgkeff: i32,
    ik22: i32,
    iangle1: i32,
    iangle2: i32,
    iangle3: i32,
    satomega: f64,
    ibound: *const i32,
    icelltype: *const i32,
    k11: *const f64,
    k22: *const f64,
    k33: *const f64,
    angle1: *const f64,
    angle2: *const f64,
    angle3: *const f64,
    sat: *const f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    isym: *const i32,
    mask: *const i32,
    iformulation: *const i32,
    ihc: *const i32,
    condsat: *const f64,
    cl1: *const f64,
    cl2: *const f64,
    hwva: *const f64,
    normal_nm: *const [f64; 3],
    normal_mn: *const [f64; 3],
}

/// `n` values at `p`, or none when `p` is null.
unsafe fn values<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if p.is_null() {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

unsafe fn npf(a: &NpfArgs) -> Npf<'_> {
    let nodes = a.nodes.max(0) as usize;
    let nja = a.nja.max(0) as usize;
    let njas = a.njas.max(0) as usize;
    unsafe {
        Npf {
            inewton: a.inewton,
            ivarcv: a.ivarcv,
            idewatcv: a.idewatcv,
            iperched: a.iperched,
            ihighcellsat: a.ihighcellsat,
            icellavg: a.icellavg,
            iavgkeff: a.iavgkeff,
            ik22: a.ik22,
            iangle1: a.iangle1,
            iangle2: a.iangle2,
            iangle3: a.iangle3,
            satomega: a.satomega,
            ibound: from_raw_parts(a.ibound, nodes),
            icelltype: from_raw_parts(a.icelltype, nodes),
            k11: from_raw_parts(a.k11, nodes),
            k22: from_raw_parts(a.k22, nodes),
            k33: from_raw_parts(a.k33, nodes),
            angle1: values(a.angle1, nodes),
            angle2: values(a.angle2, nodes),
            angle3: values(a.angle3, nodes),
            sat: from_raw_parts(a.sat, nodes),
            top: from_raw_parts(a.top, nodes),
            bot: from_raw_parts(a.bot, nodes),
            ia: from_raw_parts(a.ia, nodes + 1),
            ja: from_raw_parts(a.ja, nja),
            jas: from_raw_parts(a.jas, nja),
            isym: from_raw_parts(a.isym, nja),
            mask: from_raw_parts(a.mask, nja),
            iformulation: from_raw_parts(a.iformulation, nja),
            ihc: from_raw_parts(a.ihc, njas),
            condsat: from_raw_parts(a.condsat, njas),
            cl1: from_raw_parts(a.cl1, njas),
            cl2: from_raw_parts(a.cl2, njas),
            hwva: from_raw_parts(a.hwva, njas),
            normal_nm: values(a.normal_nm, nja),
            normal_mn: values(a.normal_mn, nja),
        }
    }
}

/// Conductance of each connection of the default formulation; update `rhs`
/// for perched connections.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_fc(
    args: *const NpfArgs,
    hnew: *const f64,
    rhs: *mut f64,
    cond: *mut f64,
    perched: *mut i32,
) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        npf(a).fc(
            from_raw_parts(hnew, nodes),
            from_raw_parts_mut(rhs, nodes),
            from_raw_parts_mut(cond, nja),
            from_raw_parts_mut(perched, nja),
        );
    }
}

/// Newton-Raphson term and upstream cell of each connection of the default
/// formulation; update `rhs`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_fn(
    args: *const NpfArgs,
    hnew: *const f64,
    rhs: *mut f64,
    term: *mut f64,
    upstream: *mut i32,
) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        npf(a).fn_(
            from_raw_parts(hnew, nodes),
            from_raw_parts_mut(rhs, nodes),
            from_raw_parts_mut(term, nja),
            from_raw_parts_mut(upstream, nja),
        );
    }
}

/// Flow at each position of the default formulation, into `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_cq(args: *const NpfArgs, hnew: *const f64, flowja: *mut f64) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        npf(a).cq(from_raw_parts(hnew, nodes), from_raw_parts_mut(flowja, nja));
    }
}
