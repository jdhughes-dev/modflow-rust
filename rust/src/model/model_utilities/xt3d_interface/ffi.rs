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
use crate::model::discretization::{dis, disu, disv};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid};
use crate::utilities::matrix::matrix_base::add_at;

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

/// The arguments of the XT3D stages of a GWF model run from Rust (NPF with
/// XT3D): the XT3D arrays, the grid and its kind (1 DIS, 2 DISV, 3 DISU)
/// for the vectors to the neighbors, the solution positions of the
/// extended neighbors (`idxglox`, `njax`), the saturated flows saved for
/// Newton-Raphson, and the saved terms of the permanently confined
/// connections.
#[repr(C)]
pub struct Xt3dStageArgs {
    pub args: Xt3dArgs,
    pub grid: GridArgs,
    pub gridkind: i32,
    pub njax: i32,
    pub idxglox: *const i32,
    pub qsat: *mut f64,
    pub amatpc: *const f64,
    pub amatpcx: *const f64,
}

/// Refill the unit vectors to the neighbors and their distances of the
/// row of each cell of `cells` (0-based), or of every cell when none are
/// given; they depend on the saturation, so nothing is refilled when
/// nozee is set (xt3d_vectors).
unsafe fn refill_vectors(s: &Xt3dStageArgs, cells: Option<&[usize]>) {
    let a = &s.args;
    if a.nozee != 0 || a.vc.is_null() {
        return;
    }
    let nodes = size(a.nodes);
    let nja = size(a.nja);
    unsafe {
        let g = grid(&s.grid);
        let ia = values(a.ia, nodes + 1);
        let ja = values(a.ja, nja);
        let jas = values(a.jas, nja);
        let ihc = values(a.ihc, size(a.njas));
        let sat = values(a.sat, nodes);
        let vc = values_mut(a.vc as *mut [f64; 3], nja);
        let dltot = values_mut(a.dltot as *mut f64, nja);
        let mut refill = |n: usize| {
            for ii in ia[n] as usize..(ia[n + 1] - 1) as usize {
                let m = (ja[ii] - 1) as usize;
                let ihc = ihc[(jas[ii] - 1) as usize];
                let (v, len) = match s.gridkind {
                    1 => dis::connection_vector(&g, n, m, false, sat[n], sat[m], ihc),
                    2 => disv::connection_vector(&g, n, m, false, sat[n], sat[m], ihc),
                    _ => disu::connection_vector(&g, n, m, false, sat[n], sat[m], ihc),
                };
                vc[ii] = v;
                dltot[ii] = len;
            }
        };
        match cells {
            Some(cells) => cells.iter().for_each(|&n| refill(n)),
            None => (0..nodes).for_each(refill),
        }
    }
}

/// Add the terms the kernel `step` fills, a buffer at a time, to the
/// matrix values in the order it fills them.
unsafe fn add_in_buffers(
    s: &Xt3dStageArgs,
    idxglo: &[i32],
    amat: &mut [f64],
    mut step: impl FnMut(usize, &mut MatrixAdds) -> usize,
) {
    let n = xt3d_rs_buffer_size(s.args.nbrmax) as usize;
    let mut ipos = vec![0; n];
    let mut value = vec![0.0; n];
    let idxglox = unsafe { values(s.idxglox, size(s.njax)) };
    let nodes = size(s.args.nodes);
    let mut nstart = 0;
    while nstart < nodes {
        let mut adds = MatrixAdds {
            ipos: &mut ipos,
            value: &mut value,
            count: 0,
        };
        nstart = step(nstart, &mut adds);
        let count = adds.count;
        add_buffer(&ipos[..count], &value[..count], idxglo, idxglox, amat);
    }
}

/// Run the NPF fill-coefficients stage with XT3D (xt3d_fc): add the saved
/// terms of the permanently confined connections, refill the vectors, and
/// add the XT3D terms to the model right-hand side and the matrix values.
///
/// # Safety
/// `hnew` and `rhs` hold the model's nodes, `idxglo` its connections, and
/// `amat` the matrix values.
pub unsafe fn run_fc_stage(
    s: &Xt3dStageArgs,
    hnew: &[f64],
    rhs: &mut [f64],
    idxglo: &[i32],
    amat: &mut [f64],
) {
    let a = &s.args;
    unsafe {
        if a.lamatsaved != 0 {
            add_at(idxglo, values(s.amatpc, size(a.nja)), amat);
            add_at(
                values(s.idxglox, size(a.numextnbrs)),
                values(s.amatpcx, size(a.numextnbrs)),
                amat,
            );
        }
        refill_vectors(s, None);
        let x = xt3d(a);
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        let qsat = values_mut(s.qsat, qsat_n);
        add_in_buffers(s, idxglo, amat, |nstart, adds| {
            x.fc(nstart, hnew, rhs, qsat, adds)
        });
    }
}

/// Run the NPF Newton-Raphson stage with XT3D (xt3d_fn).
///
/// # Safety
/// As for run_fc_stage.
pub unsafe fn run_fn_stage(
    s: &Xt3dStageArgs,
    hnew: &[f64],
    rhs: &mut [f64],
    idxglo: &[i32],
    amat: &mut [f64],
) {
    let a = &s.args;
    unsafe {
        let x = xt3d(a);
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        let qsat = values(s.qsat, qsat_n);
        add_in_buffers(s, idxglo, amat, |nstart, adds| {
            x.fn_(nstart, hnew, rhs, qsat, adds)
        });
    }
}

/// Run the NPF flow stage with XT3D (xt3d_flowja): refill the vectors and
/// add the XT3D flows to `flowja`.
///
/// # Safety
/// `hnew` holds the model's nodes and `flowja` its connections.
pub unsafe fn run_cq_stage(s: &Xt3dStageArgs, hnew: &[f64], flowja: &mut [f64]) {
    let a = &s.args;
    unsafe {
        refill_vectors(s, None);
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        xt3d(a).flowja(hnew, values(s.qsat, qsat_n), flowja);
    }
}

/// Run the HFB fill-coefficients stage with XT3D (hfb_fc): for each
/// barrier between active cells, given as its lower and higher numbered
/// cell (0-based) and its conductance, refill the vectors of the two cells
/// and add the barrier correction to the model right-hand side and the
/// matrix values (xt3d_fhfb).
///
/// # Safety
/// As for run_fc_stage.
pub unsafe fn run_fhfb_stage(
    s: &Xt3dStageArgs,
    barriers: &[(usize, usize, f64)],
    hnew: &[f64],
    rhs: &mut [f64],
    idxglo: &[i32],
    amat: &mut [f64],
) {
    let a = &s.args;
    let n = xt3d_rs_buffer_size(a.nbrmax) as usize;
    let mut ipos = vec![0; n];
    let mut value = vec![0.0; n];
    unsafe {
        let idxglox = values(s.idxglox, size(s.njax));
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        let qsat = values_mut(s.qsat, qsat_n);
        for &(n, m, condhfb) in barriers {
            refill_vectors(s, Some(&[n, m]));
            let mut adds = MatrixAdds {
                ipos: &mut ipos,
                value: &mut value,
                count: 0,
            };
            xt3d(a).fhfb(n, m, condhfb, hnew, rhs, qsat, &mut adds);
            let count = adds.count;
            add_buffer(&ipos[..count], &value[..count], idxglo, idxglox, amat);
        }
    }
}

/// Run the HFB flow stage with XT3D (hfb_cq): add the correction of each
/// barrier, given as for run_fhfb_stage, to `flowja` (xt3d_flowjahfb).
///
/// # Safety
/// As for run_cq_stage.
pub unsafe fn run_flowjahfb_stage(
    s: &Xt3dStageArgs,
    barriers: &[(usize, usize, f64)],
    hnew: &[f64],
    flowja: &mut [f64],
) {
    let a = &s.args;
    unsafe {
        let qsat_n = if a.inewton != 0 { size(a.nja) } else { 0 };
        let qsat = values(s.qsat, qsat_n);
        for &(n, m, condhfb) in barriers {
            refill_vectors(s, Some(&[n, m]));
            xt3d(a).flowjahfb(n, m, condhfb, hnew, qsat, flowja);
        }
    }
}
