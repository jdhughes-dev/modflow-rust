//! C entry points for MawModule.
//!
//! # Safety
//! The well arrays hold `nmawwells` values (`iaconn` one more, `qfw`
//! `nqfw`, `viscratios` `nvisc`), the connection arrays `maxbound` values
//! (`bound` `ncolbnd * maxbound`, `denseterms` `ndense`, and the matrix
//! positions `nidx`), the GWF arrays `nodes` values (`k22` `nk22`), and the
//! matrix buffers `2 * nmawwells + 4 * maxbound` values. Null NPF
//! properties (outside the saturated conductance) are empty.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{MatrixOps, Maw, MawGwf, damp_weight, nur, screen_length};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::model_utilities::package_mover::fc as fc_mover;
use crate::utilities::constants::DZERO;
use crate::utilities::matrix::matrix_base::apply_ops;

#[repr(C)]
pub struct MawArgs {
    nmawwells: i32,
    maxbound: i32,
    nbound: i32,
    ncolbnd: i32,
    inewton: i32,
    ieffradopt: i32,
    inonvert: i32,
    correct_flow: i32,
    ivsc: i32,
    idense: i32,
    iflowingwells: i32,
    imawiss: i32,
    imover: i32,
    ipartpen: i32,
    islantskin: i32,
    satomega: f64,
    theta: f64,
    kappa: f64,
    delt: f64,
    ishutoffcnt: *mut i32,
    nqfw: i32,
    nvisc: i32,
    ndense: i32,
    nidx: i32,
    // wells
    ngwfnodes: *const i32,
    iaconn: *const i32,
    ieqn: *const i32,
    iboundpak: *const i32,
    idxlocnode: *const i32,
    radius: *const f64,
    area: *const f64,
    bot: *const f64,
    rate: *const f64,
    well_head: *const f64,
    shutofflevel: *const f64,
    shutoffmin: *const f64,
    shutoffmax: *const f64,
    reduction_length: *const f64,
    pumpelev: *const f64,
    fwcond: *const f64,
    fwelev: *const f64,
    fwrlen: *const f64,
    xoldsto: *const f64,
    viscratios: *const f64,
    nurweight: *const f64,
    xnewpak: *mut f64,
    xsto: *mut f64,
    shutoffweight: *mut f64,
    shutoffdq: *mut f64,
    shutoffqold: *mut f64,
    ishutoff: *mut i32,
    ifwdischarge: *mut i32,
    ratesim: *mut f64,
    qsim0: *mut f64,
    fwcondsim: *mut f64,
    qout: *mut f64,
    qsto: *mut f64,
    qfw: *mut f64,
    qconst: *mut f64,
    // connections
    gwfnodes: *const i32,
    topscrn: *const f64,
    botscrn: *const f64,
    hk: *const f64,
    sradius: *const f64,
    angle: *const f64,
    connlen: *const f64,
    iboundconn: *const i32,
    idxdglo: *const i32,
    idxoffdglo: *const i32,
    idxsymdglo: *const i32,
    idxsymoffdglo: *const i32,
    denseterms: *const f64,
    simvals: *const f64,
    satcond: *mut f64,
    simcond: *mut f64,
    qleak: *mut f64,
    bound: *mut f64,
    hcof: *mut f64,
    rhs: *mut f64,
    // gwf
    nodes: i32,
    nk22: i32,
    ndim: i32,
    ik22: i32,
    xnew: *const f64,
    ibound: *const i32,
    icelltype: *const i32,
    k11: *const f64,
    k22: *const f64,
    k33: *const f64,
    gwfsat: *const f64,
    top: *const f64,
    gwfbot: *const f64,
    gwfarea: *const f64,
    // matrix buffers
    opspos: *mut i32,
    opsval: *mut f64,
    opsset: *mut i32,
}

unsafe fn maw(a: &MawArgs) -> Maw<'_> {
    unsafe {
        let nw = size(a.nmawwells);
        let nc = size(a.maxbound);
        let nodes = size(a.nodes);
        let nidx = size(a.nidx);
        Maw {
            nmawwells: nw,
            nbound: size(a.nbound),
            ncolbnd: size(a.ncolbnd),
            inewton: a.inewton,
            ieffradopt: a.ieffradopt,
            inonvert: a.inonvert,
            correct_flow: a.correct_flow != 0,
            ivsc: a.ivsc,
            idense: a.idense,
            iflowingwells: a.iflowingwells,
            imawiss: a.imawiss,
            imover: a.imover,
            ipartpen: a.ipartpen,
            islantskin: a.islantskin,
            satomega: a.satomega,
            theta: a.theta,
            kappa: a.kappa,
            delt: a.delt,
            ishutoffcnt: &mut *a.ishutoffcnt,
            ngwfnodes: values(a.ngwfnodes, nw),
            iaconn: values(a.iaconn, nw + 1),
            ieqn: values(a.ieqn, nw),
            iboundpak: values(a.iboundpak, nw),
            idxlocnode: values(a.idxlocnode, if nidx > 0 { nw } else { 0 }),
            radius: values(a.radius, nw),
            area: values(a.area, nw),
            bot: values(a.bot, nw),
            rate: values(a.rate, nw),
            well_head: values(a.well_head, nw),
            shutofflevel: values(a.shutofflevel, nw),
            shutoffmin: values(a.shutoffmin, nw),
            shutoffmax: values(a.shutoffmax, nw),
            reduction_length: values(a.reduction_length, nw),
            pumpelev: values(a.pumpelev, nw),
            fwcond: values(a.fwcond, nw),
            fwelev: values(a.fwelev, nw),
            fwrlen: values(a.fwrlen, nw),
            xoldsto: values(a.xoldsto, nw),
            viscratios: values(a.viscratios, size(a.nvisc)),
            nurweight: values(a.nurweight, nw),
            xnewpak: values_mut(a.xnewpak, nw),
            xsto: values_mut(a.xsto, nw),
            shutoffweight: values_mut(a.shutoffweight, nw),
            shutoffdq: values_mut(a.shutoffdq, nw),
            shutoffqold: values_mut(a.shutoffqold, nw),
            ishutoff: values_mut(a.ishutoff, nw),
            ifwdischarge: values_mut(a.ifwdischarge, nw),
            ratesim: values_mut(a.ratesim, nw),
            qsim0: values_mut(a.qsim0, nw),
            fwcondsim: values_mut(a.fwcondsim, nw),
            qout: values_mut(a.qout, nw),
            qsto: values_mut(a.qsto, nw),
            qfw: values_mut(a.qfw, size(a.nqfw)),
            qconst: values_mut(a.qconst, nw),
            gwfnodes: values(a.gwfnodes, nc),
            topscrn: values(a.topscrn, nc),
            botscrn: values(a.botscrn, nc),
            hk: values(a.hk, nc),
            sradius: values(a.sradius, nc),
            angle: values(a.angle, nc),
            connlen: values(a.connlen, nc),
            iboundconn: values(a.iboundconn, nc),
            idxdglo: values(a.idxdglo, nidx),
            idxoffdglo: values(a.idxoffdglo, nidx),
            idxsymdglo: values(a.idxsymdglo, nidx),
            idxsymoffdglo: values(a.idxsymoffdglo, nidx),
            denseterms: values(a.denseterms, size(a.ndense)),
            simvals: values(a.simvals, nc),
            satcond: values_mut(a.satcond, nc),
            simcond: values_mut(a.simcond, nc),
            qleak: values_mut(a.qleak, nc),
            bound: values_mut(a.bound, size(a.ncolbnd) * nc),
            hcof: values_mut(a.hcof, nc),
            rhs: values_mut(a.rhs, nc),
            gwf: MawGwf {
                ndim: a.ndim,
                ik22: a.ik22,
                xnew: values(a.xnew, nodes),
                ibound: values(a.ibound, nodes),
                icelltype: values(a.icelltype, nodes),
                k11: values(a.k11, if a.k11.is_null() { 0 } else { nodes }),
                k22: values(a.k22, size(a.nk22)),
                k33: values(a.k33, if a.k33.is_null() { 0 } else { nodes }),
                sat: values(a.gwfsat, if a.gwfsat.is_null() { 0 } else { nodes }),
                top: values(a.top, nodes),
                bot: values(a.gwfbot, nodes),
                area: values(a.gwfarea, nodes),
            },
        }
    }
}

unsafe fn ops(a: &MawArgs) -> MatrixOps<'_> {
    unsafe {
        let n = 2 * size(a.nmawwells) + 4 * size(a.maxbound);
        MatrixOps {
            ipos: values_mut(a.opspos, n),
            value: values_mut(a.opsval, n),
            set: values_mut(a.opsset, n),
            n: 0,
        }
    }
}

/// Saturated conductance of connection `j` of well `i` to cell `node`
/// (1-based); `c` gets the conductance before the length correction and
/// `tcontrast` the transmissivity contrast. Returns the error flags.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_satcond(
    a: *const MawArgs,
    i: i32,
    j: i32,
    node: i32,
    c: *mut f64,
    tcontrast: *mut f64,
) -> i32 {
    unsafe {
        let (cv, tc, ierr) =
            maw(&*a).calculate_satcond(i as usize - 1, j as usize - 1, node as usize - 1);
        *c = cv;
        *tcontrast = tc;
        ierr
    }
}

/// Saturation of connection `j` of well `n` to cell `node` (1-based), at
/// `hwell` when `use_hwell` is set.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_saturation(
    a: *const MawArgs,
    n: i32,
    j: i32,
    node: i32,
    use_hwell: i32,
    hwell: f64,
) -> f64 {
    unsafe {
        let h = if use_hwell != 0 { Some(hwell) } else { None };
        maw(&*a).calculate_saturation(n as usize - 1, j as usize - 1, node as usize - 1, h)
    }
}

/// See `Maw::cfupdate`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_cfupdate(a: *const MawArgs) {
    unsafe { maw(&*a).cfupdate() }
}

/// Well terms; returns the number of matrix operations (see `Maw::fc`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_fc(
    a: *const MawArgs,
    nrhs: i32,
    rhs: *mut f64,
    qfrommvr: *const f64,
    ratefw: *mut f64,
) -> i32 {
    unsafe {
        let a = &*a;
        let nw = size(a.nmawwells);
        let mut o = ops(a);
        maw(a).fc(
            values_mut(rhs, size(nrhs)),
            values(qfrommvr, nw),
            values_mut(ratefw, nw),
            &mut o,
        );
        o.n as i32
    }
}

/// Newton terms; returns the number of matrix operations (see
/// `Maw::newton`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_fn(a: *const MawArgs, nrhs: i32, rhs: *mut f64) -> i32 {
    unsafe {
        let a = &*a;
        let mut o = ops(a);
        maw(a).newton(values_mut(rhs, size(nrhs)), &mut o);
        o.n as i32
    }
}

/// See `Maw::rate_change`; `loc` gets the well.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_rate_change(a: *const MawArgs, loc: *mut i32) -> f64 {
    unsafe {
        let (l, d) = maw(&*a).rate_change();
        *loc = l;
        d
    }
}

/// See `Maw::max_supply`; `n` is 1-based.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_max_supply(a: *const MawArgs, n: i32) -> f64 {
    unsafe { maw(&*a).max_supply(n as usize - 1) }
}

/// See `Maw::cq`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn maw_rs_cq(a: *const MawArgs) {
    unsafe { maw(&*a).cq() }
}

/// Under-relaxation of the well heads; returns 1 if a head was changed
/// (see `nur`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn maw_rs_nur(
    nmawwells: i32,
    iboundpak: *const i32,
    bot: *const f64,
    nurdxold: *mut f64,
    nurweight: *mut f64,
    x: *mut f64,
    xtemp: *const f64,
    dx: *mut f64,
    dxmax: *mut f64,
    locmax: *mut i32,
) -> i32 {
    unsafe {
        let nw = size(nmawwells);
        nur(
            values(iboundpak, nw),
            values(bot, nw),
            values_mut(nurdxold, nw),
            values_mut(nurweight, nw),
            values_mut(x, nw),
            values(xtemp, nw),
            values_mut(dx, nw),
            &mut *dxmax,
            &mut *locmax,
        ) as i32
    }
}

/// See `damp_weight`.
#[unsafe(no_mangle)]
pub extern "C" fn maw_rs_damp_weight(
    dxprop: f64,
    dxold: f64,
    weight: f64,
    damptheta: f64,
    damptol: f64,
    weightmin: f64,
    recover: f64,
) -> f64 {
    damp_weight(
        dxprop, dxold, weight, damptheta, damptol, weightmin, recover,
    )
}

/// See `screen_length`.
#[unsafe(no_mangle)]
pub extern "C" fn maw_rs_screen_length(dz: f64, radius: f64, omega: f64) -> f64 {
    screen_length(dz, radius, omega)
}

/// The mover arrays of a MAW package that sends water to the mover and
/// receives it (its PackageMoverType, at the package's memory path).
pub struct MawMover {
    pub nproviders: usize,
    pub qformvr: *mut f64,
    pub qfrommvr: *const f64,
}

/// Run the MAW cf stage (maw_cf): the well and connection terms.
///
/// # Safety
/// `a` holds the arrays of the module's safety contract.
pub unsafe fn run_cf_stage(a: &MawArgs) {
    unsafe { maw(a).cfupdate() }
}

/// Run the MAW fill-coefficients stage (maw_fc): with a mover, clear the
/// water offered to it and use the water each active well receives; add
/// the well and connection terms to the model right-hand side and the
/// matrix values `amat`; then offer the mover the pumped and flowing
/// water of each active well.
///
/// # Safety
/// As for run_cf_stage; `rhs` holds the solution right-hand side.
pub unsafe fn run_fc_stage(
    a: &MawArgs,
    mover: Option<&MawMover>,
    rhs: &mut [f64],
    amat: &mut [f64],
) {
    let nw = size(a.nmawwells);
    unsafe {
        let iboundpak = values(a.iboundpak, nw);
        let mut qfrommvr = vec![0.0; nw];
        if let Some(m) = mover {
            fc_mover(values_mut(m.qformvr, m.nproviders));
            let q = values(m.qfrommvr, nw);
            for n in 0..nw {
                if iboundpak[n] != 0 {
                    qfrommvr[n] = q[n];
                }
            }
        }
        let mut ratefw = vec![0.0; nw];
        let mut o = ops(a);
        maw(a).fc(rhs, &qfrommvr, &mut ratefw, &mut o);
        apply_ops(&o.ipos[..o.n], &o.value[..o.n], &o.set[..o.n], amat);
        if let Some(m) = mover {
            let qformvr = values_mut(m.qformvr, nw);
            let ratesim = values(a.ratesim, nw);
            for n in 0..nw {
                if iboundpak[n] == 0 {
                    continue;
                }
                // pumped water, then flowing water
                if ratesim[n] < DZERO {
                    qformvr[n] += -ratesim[n];
                }
                qformvr[n] += -ratefw[n];
            }
        }
    }
}

/// Run the MAW Newton-Raphson stage (maw_fn).
///
/// # Safety
/// As for run_fc_stage.
pub unsafe fn run_fn_stage(a: &MawArgs, rhs: &mut [f64], amat: &mut [f64]) {
    unsafe {
        let mut o = ops(a);
        maw(a).newton(rhs, &mut o);
        apply_ops(&o.ipos[..o.n], &o.value[..o.n], &o.set[..o.n], amat);
    }
}

/// Run the MAW flow terms after the flows to the model (maw_cq): the well
/// flow, storage, and constant-head terms.
///
/// # Safety
/// As for run_cf_stage.
pub unsafe fn run_cq_terms(a: &MawArgs) {
    unsafe { maw(a).cq() }
}
