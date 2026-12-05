//! C entry points for Xt3dModule.
//!
//! # Safety
//! Cell arrays hold `nodes` values (`ia` one more), position arrays `nja`
//! (`vc` and `vn` three per position), symmetric connection arrays `njas`,
//! and `jax` `numextnbrs` (`iax` one more than the cells). `icelltype`,
//! `iallpc`, `iax`, and `jax` may be null when not used. A buffer of matrix
//! additions holds `nbuf` values. Cells passed in are 1-based.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::{MatrixAdds, Xt3d, add_buffer};

#[repr(C)]
pub struct Xt3dArgs {
    nodes: i32,
    nja: i32,
    njas: i32,
    numextnbrs: i32,
    nbrmax: i32,
    ixt3d: i32,
    inewton: i32,
    nozee: i32,
    lamatsaved: i32,
    vcthresh: f64,
    ibound: *const i32,
    icelltype: *const i32,
    iallpc: *const i32,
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
    vc: *const [f64; 3],
    dltot: *const f64,
    vn: *const [f64; 3],
    ihc: *const i32,
    cl1: *const f64,
    cl2: *const f64,
    hwva: *const f64,
    iax: *const i32,
    jax: *const i32,
}

/// `n` values at `p`, or none when `p` is null.
unsafe fn values<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if p.is_null() || n == 0 {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

/// `n` values at `p` to update, or none when `p` is null.
unsafe fn values_mut<'a, T>(p: *mut T, n: usize) -> &'a mut [T] {
    if p.is_null() || n == 0 {
        &mut []
    } else {
        unsafe { from_raw_parts_mut(p, n) }
    }
}

fn size(n: i32) -> usize {
    n.max(0) as usize
}

unsafe fn xt3d(a: &Xt3dArgs) -> Xt3d<'_> {
    let nodes = size(a.nodes);
    let nja = size(a.nja);
    let njas = size(a.njas);
    let lamatsaved = a.lamatsaved != 0;
    unsafe {
        Xt3d {
            ixt3d: a.ixt3d,
            inewton: a.inewton,
            nozee: a.nozee != 0,
            lamatsaved,
            nbrmax: size(a.nbrmax),
            vcthresh: a.vcthresh,
            ibound: values(a.ibound, nodes),
            icelltype: values(a.icelltype, nodes),
            iallpc: values(a.iallpc, if lamatsaved { nodes } else { 0 }),
            k11: values(a.k11, nodes),
            k22: values(a.k22, nodes),
            k33: values(a.k33, nodes),
            angle1: values(a.angle1, nodes),
            angle2: values(a.angle2, nodes),
            angle3: values(a.angle3, nodes),
            sat: values(a.sat, nodes),
            top: values(a.top, nodes),
            bot: values(a.bot, nodes),
            ia: values(a.ia, nodes + 1),
            ja: values(a.ja, nja),
            jas: values(a.jas, nja),
            isym: values(a.isym, nja),
            mask: values(a.mask, nja),
            vc: values(a.vc, nja),
            dltot: values(a.dltot, nja),
            vn: values(a.vn, nja),
            ihc: values(a.ihc, njas),
            cl1: values(a.cl1, njas),
            cl2: values(a.cl2, njas),
            hwva: values(a.hwva, njas),
            iax: values(a.iax, if a.iax.is_null() { 0 } else { nodes + 1 }),
            jax: values(a.jax, size(a.numextnbrs)),
        }
    }
}

/// Size of the buffer of matrix additions for a grid whose cells have at
/// most `nbrmax` neighbors.
#[unsafe(no_mangle)]
pub extern "C" fn xt3d_rs_buffer_size(nbrmax: i32) -> i32 {
    let nbrmax = size(nbrmax);
    (nbrmax * (4 + 8 * nbrmax)).max(1 << 16) as i32
}

/// Formulate from cell `nstart` until the buffer is full; return the next
/// cell, one more than the cells when done.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_fc(
    args: *const Xt3dArgs,
    nstart: i32,
    hnew: *const f64,
    rhs: *mut f64,
    qsat: *mut f64,
    ipos: *mut i32,
    value: *mut f64,
    nbuf: i32,
    count: *mut i32,
) -> i32 {
    unsafe {
        let a = &*args;
        let x = xt3d(a);
        let nodes = size(a.nodes);
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nbuf)),
            value: values_mut(value, size(nbuf)),
            count: 0,
        };
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        let next = x.fc(
            size(nstart - 1),
            values(hnew, nodes),
            values_mut(rhs, nodes),
            values_mut(qsat, qsat_n),
            &mut adds,
        );
        *count = adds.count as i32;
        next as i32 + 1
    }
}

/// Newton-Raphson terms from cell `nstart` until the buffer is full;
/// return the next cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_fn(
    args: *const Xt3dArgs,
    nstart: i32,
    hnew: *const f64,
    rhs: *mut f64,
    qsat: *const f64,
    ipos: *mut i32,
    value: *mut f64,
    nbuf: i32,
    count: *mut i32,
) -> i32 {
    unsafe {
        let a = &*args;
        let x = xt3d(a);
        let nodes = size(a.nodes);
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nbuf)),
            value: values_mut(value, size(nbuf)),
            count: 0,
        };
        let next = x.fn_(
            size(nstart - 1),
            values(hnew, nodes),
            values_mut(rhs, nodes),
            values(qsat, size(a.nja)),
            &mut adds,
        );
        *count = adds.count as i32;
        next as i32 + 1
    }
}

/// Matrix terms of the permanently confined cells.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_fcpc(
    args: *const Xt3dArgs,
    lsat: i32,
    amatpc: *mut f64,
    amatpcx: *mut f64,
) {
    unsafe {
        let a = &*args;
        xt3d(a).fcpc(
            lsat != 0,
            values_mut(amatpc, size(a.nja)),
            values_mut(amatpcx, size(a.numextnbrs)),
        );
    }
}

/// Barrier correction of the connection between cells `n` and `m`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_fhfb(
    args: *const Xt3dArgs,
    n: i32,
    m: i32,
    condhfb: f64,
    hnew: *const f64,
    rhs: *mut f64,
    qsat: *mut f64,
    ipos: *mut i32,
    value: *mut f64,
    nbuf: i32,
    count: *mut i32,
) {
    unsafe {
        let a = &*args;
        let nodes = size(a.nodes);
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nbuf)),
            value: values_mut(value, size(nbuf)),
            count: 0,
        };
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        xt3d(a).fhfb(
            size(n - 1),
            size(m - 1),
            condhfb,
            values(hnew, nodes),
            values_mut(rhs, nodes),
            values_mut(qsat, qsat_n),
            &mut adds,
        );
        *count = adds.count as i32;
    }
}

/// Add the XT3D flows to `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_flowja(
    args: *const Xt3dArgs,
    hnew: *const f64,
    qsat: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let a = &*args;
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        xt3d(a).flowja(
            values(hnew, size(a.nodes)),
            values(qsat, qsat_n),
            values_mut(flowja, size(a.nja)),
        );
    }
}

/// Add the barrier correction of the connection between `n` and `m` to
/// `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_flowjahfb(
    args: *const Xt3dArgs,
    n: i32,
    m: i32,
    condhfb: f64,
    hnew: *const f64,
    qsat: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let a = &*args;
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        xt3d(a).flowjahfb(
            size(n - 1),
            size(m - 1),
            condhfb,
            values(hnew, size(a.nodes)),
            values(qsat, qsat_n),
            values_mut(flowja, size(a.nja)),
        );
    }
}

/// Mark the permanently confined cells in `iallpc`; return 1 if any is.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn xt3d_rs_iallpc(args: *const Xt3dArgs, iallpc: *mut i32) -> i32 {
    unsafe {
        let a = &*args;
        xt3d(a).iallpc(values_mut(iallpc, size(a.nodes))) as i32
    }
}

/// Add `count` buffered values to the matrix values `amat` (`namat`
/// entries) at the solution positions of model connection positions
/// (`idxglo`, `nja` entries) or extended neighbor positions (`idxglox`,
/// `njax` entries).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn xt3d_rs_add_buffer(
    count: i32,
    ibuf: *const i32,
    vbuf: *const f64,
    nja: i32,
    idxglo: *const i32,
    njax: i32,
    idxglox: *const i32,
    namat: i32,
    amat: *mut f64,
) {
    let n = count.max(0) as usize;
    let njax = njax.max(0) as usize;
    unsafe {
        let idxglox: &[i32] = if njax == 0 {
            &[]
        } else {
            from_raw_parts(idxglox, njax)
        };
        add_buffer(
            from_raw_parts(ibuf, n),
            from_raw_parts(vbuf, n),
            from_raw_parts(idxglo, nja.max(0) as usize),
            idxglox,
            from_raw_parts_mut(amat, namat.max(0) as usize),
        );
    }
}
