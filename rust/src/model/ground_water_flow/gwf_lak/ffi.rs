//! C entry points for LakModule. Lake, connection, and outlet numbers are
//! 1-based.

use super::{Lak, Vol2StageFailed};
use crate::model::ground_water_flow::submodules::gwf_lak_implicit::ImplicitPositions;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// The scalars and arrays of a LakType; optional arrays are null when
/// their option is off.
#[repr(C)]
pub struct LakArgs {
    nodes: i32,
    nlakes: i32,
    noutlets: i32,
    maxbound: i32,
    ntab: i32,
    nhold: i32,
    ncolbnd: i32,
    nbound: i32,
    imover: i32,
    ivsc: i32,
    idense: i32,
    gwfiss: i32,
    igwhcopt: i32,
    inewton: i32,
    maxlakit: i32,
    iimplicit: i32,
    iout: i32,
    convlength: f64,
    convtime: f64,
    outdmax: f64,
    surfdep: f64,
    dmaxchg: f64,
    delh: f64,
    delt: f64,
    vol2stage_failed: Option<Vol2StageFailed>,
    xnew: *const f64,
    ibound: *const i32,
    icelltype: *const i32,
    iboundpak: *const i32,
    idxlakeconn: *const i32,
    ntabrow: *const i32,
    ialaktab: *const i32,
    laketop: *const f64,
    lakebot: *const f64,
    sareamax: *const f64,
    rainfall: *const f64,
    evaporation: *const f64,
    runoff: *const f64,
    inflow: *const f64,
    withdrawal: *const f64,
    xnewpak: *mut f64,
    xoldpak: *mut f64,
    ncncvr: *mut i32,
    ilegacy: *mut i32,
    nstuck: *mut i32,
    surfin: *mut f64,
    surfout: *mut f64,
    surfout1: *mut f64,
    precip: *mut f64,
    precip1: *mut f64,
    evap: *mut f64,
    evap1: *mut f64,
    evapo: *mut f64,
    withr: *mut f64,
    withr1: *mut f64,
    flwin: *mut f64,
    flwiter: *mut f64,
    flwiter1: *mut f64,
    seep: *mut f64,
    seep1: *mut f64,
    seep0: *mut f64,
    stageiter: *mut f64,
    iseepc: *mut i32,
    idhc: *mut i32,
    en1: *mut f64,
    en2: *mut f64,
    r1: *mut f64,
    r2: *mut f64,
    dh0: *mut f64,
    s0: *const f64,
    tabstage: *const f64,
    tabvolume: *const f64,
    tabsarea: *const f64,
    tabwarea: *const f64,
    gwfconn: *const i32,
    ictype: *const i32,
    belev: *const f64,
    telev: *const f64,
    sarea: *const f64,
    warea: *const f64,
    satcond: *const f64,
    hcof: *mut f64,
    rhs: *mut f64,
    holdconn: *mut f64,
    bound: *mut f64,
    denseterms: *const f64,
    viscratios: *const f64,
    lakein: *const i32,
    lakeout: *const i32,
    iouttype: *const i32,
    outrate: *const f64,
    outinvert: *const f64,
    outwidth: *const f64,
    outrough: *const f64,
    outslope: *const f64,
    simoutrate: *mut f64,
    qfrommvr: *const f64,
    qtomvr: *const f64,
    qformvr: *mut f64,
}

/// The lakes of the arguments.
///
/// # Safety
/// Each pointer is to an array of its size in the Fortran type.
pub unsafe fn lak(a: &LakArgs) -> Lak<'_> {
    let nodes = size(a.nodes);
    let nl = size(a.nlakes);
    let nc = size(a.maxbound);
    let nt = size(a.ntab);
    let no = size(a.noutlets);
    let ncol = size(a.ncolbnd);
    let ndense = if a.idense != 0 { 3 * nc } else { 0 };
    let nvisc = if a.ivsc == 1 { 2 * nc } else { 0 };
    let (nmvrl, nmvro) = if a.imover == 1 { (nl, no) } else { (0, 0) };
    unsafe {
        Lak {
            nlakes: nl,
            noutlets: no,
            maxbound: nc,
            ncolbnd: ncol,
            nbound: a.nbound,
            imover: a.imover,
            ivsc: a.ivsc,
            idense: a.idense,
            gwfiss: a.gwfiss,
            igwhcopt: a.igwhcopt,
            inewton: a.inewton,
            maxlakit: a.maxlakit,
            iimplicit: a.iimplicit,
            iout: a.iout,
            convlength: a.convlength,
            convtime: a.convtime,
            outdmax: a.outdmax,
            surfdep: a.surfdep,
            dmaxchg: a.dmaxchg,
            delh: a.delh,
            delt: a.delt,
            vol2stage_failed: a.vol2stage_failed,
            xnew: values(a.xnew, nodes),
            ibound: values(a.ibound, nodes),
            icelltype: values(a.icelltype, nodes),
            iboundpak: values(a.iboundpak, nl),
            idxlakeconn: values(a.idxlakeconn, nl + 1),
            ntabrow: values(a.ntabrow, nl),
            ialaktab: values(a.ialaktab, nl + 1),
            laketop: values(a.laketop, nl),
            lakebot: values(a.lakebot, nl),
            sareamax: values(a.sareamax, nl),
            rainfall: values(a.rainfall, nl),
            evaporation: values(a.evaporation, nl),
            runoff: values(a.runoff, nl),
            inflow: values(a.inflow, nl),
            withdrawal: values(a.withdrawal, nl),
            xnewpak: values_mut(a.xnewpak, nl),
            xoldpak: values_mut(a.xoldpak, nl),
            ncncvr: values_mut(a.ncncvr, nl),
            ilegacy: values_mut(a.ilegacy, nl),
            nstuck: values_mut(a.nstuck, nl),
            surfin: values_mut(a.surfin, nl),
            surfout: values_mut(a.surfout, nl),
            surfout1: values_mut(a.surfout1, nl),
            precip: values_mut(a.precip, nl),
            precip1: values_mut(a.precip1, nl),
            evap: values_mut(a.evap, nl),
            evap1: values_mut(a.evap1, nl),
            evapo: values_mut(a.evapo, nl),
            withr: values_mut(a.withr, nl),
            withr1: values_mut(a.withr1, nl),
            flwin: values_mut(a.flwin, nl),
            flwiter: values_mut(a.flwiter, nl),
            flwiter1: values_mut(a.flwiter1, nl),
            seep: values_mut(a.seep, nl),
            seep1: values_mut(a.seep1, nl),
            seep0: values_mut(a.seep0, nl),
            stageiter: values_mut(a.stageiter, nl),
            iseepc: values_mut(a.iseepc, nl),
            idhc: values_mut(a.idhc, nl),
            en1: values_mut(a.en1, nl),
            en2: values_mut(a.en2, nl),
            r1: values_mut(a.r1, nl),
            r2: values_mut(a.r2, nl),
            dh0: values_mut(a.dh0, nl),
            s0: values(a.s0, nl),
            tabstage: values(a.tabstage, nt),
            tabvolume: values(a.tabvolume, nt),
            tabsarea: values(a.tabsarea, nt),
            tabwarea: values(a.tabwarea, nt),
            gwfconn: values(a.gwfconn, nc),
            ictype: values(a.ictype, nc),
            belev: values(a.belev, nc),
            telev: values(a.telev, nc),
            sarea: values(a.sarea, nc),
            warea: values(a.warea, nc),
            satcond: values(a.satcond, nc),
            hcof: values_mut(a.hcof, nc),
            rhs: values_mut(a.rhs, nc),
            holdconn: values_mut(a.holdconn, size(a.nhold)),
            bound: values_mut(a.bound, ncol * nc),
            denseterms: values(a.denseterms, ndense),
            viscratios: values(a.viscratios, nvisc),
            lakein: values(a.lakein, no),
            lakeout: values(a.lakeout, no),
            iouttype: values(a.iouttype, no),
            outrate: values(a.outrate, no),
            outinvert: values(a.outinvert, no),
            outwidth: values(a.outwidth, no),
            outrough: values(a.outrough, no),
            outslope: values(a.outslope, no),
            simoutrate: values_mut(a.simoutrate, no),
            qfrommvr: values(a.qfrommvr, nmvrl),
            qtomvr: values(a.qtomvr, nmvro),
            qformvr: values_mut(a.qformvr, nmvro),
        }
    }
}

/// 0-based index of a 1-based number.
fn idx(n: i32) -> usize {
    n as usize - 1
}

/// Surface area of lake n at stage.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_sarea(a: &LakArgs, n: i32, stage: f64) -> f64 {
    unsafe { lak(a) }.calculate_sarea(idx(n), stage)
}

/// Wetted area of lake n at stage, against head hin if ihin is 1.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_warea(
    a: &LakArgs,
    n: i32,
    stage: f64,
    ihin: i32,
    hin: f64,
) -> f64 {
    let hin = if ihin == 1 { Some(hin) } else { None };
    unsafe { lak(a) }.calculate_warea(idx(n), stage, hin)
}

/// Wetted area of connection j of lake n.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_conn_warea(
    a: &LakArgs,
    n: i32,
    j: i32,
    stage: f64,
    head: f64,
) -> f64 {
    unsafe { lak(a) }.calculate_conn_warea(idx(n), idx(j), stage, head)
}

/// Volume of lake n at stage.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_vol(a: &LakArgs, n: i32, stage: f64) -> f64 {
    unsafe { lak(a) }.calculate_vol(idx(n), stage)
}

/// Total conductance of lake n at stage.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_conductance(a: &LakArgs, n: i32, stage: f64) -> f64 {
    unsafe { lak(a) }.calculate_conductance(idx(n), stage)
}

/// Conductance of connection j of lake n.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_conn_conductance(
    a: &LakArgs,
    n: i32,
    j: i32,
    stage: f64,
    head: f64,
) -> f64 {
    unsafe { lak(a) }.calculate_conn_conductance(idx(n), idx(j), stage, head)
}

/// Exchange of lake n with all its cells at stage.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_exchange(a: &LakArgs, n: i32, stage: f64) -> f64 {
    unsafe { lak(a) }.calculate_exchange(idx(n), stage)
}

/// Exchange through connection j of lake n and its cell coefficient and
/// right-hand side.
///
/// # Safety
/// See [`lak`]; the outputs are single values.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn lak_rs_calculate_conn_exchange(
    a: &LakArgs,
    n: i32,
    j: i32,
    stage: f64,
    head: f64,
    flow: &mut f64,
    gwfhcof: &mut f64,
    gwfrhs: &mut f64,
) {
    (*flow, *gwfhcof, *gwfrhs) =
        unsafe { lak(a) }.calculate_conn_exchange(idx(n), idx(j), stage, head);
}

/// Exchange through connection j of lake n and its stage and head
/// derivatives.
///
/// # Safety
/// See [`lak`]; the outputs are single values.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn lak_rs_calculate_conn_exchange_deriv(
    a: &LakArgs,
    n: i32,
    j: i32,
    stage: f64,
    head: f64,
    flow: &mut f64,
    dqds: &mut f64,
    dqdh: &mut f64,
) {
    (*flow, *dqds, *dqdh) =
        unsafe { lak(a) }.calculate_conn_exchange_deriv(idx(n), idx(j), stage, head);
}

/// Exchange through connection j of lake n limited by source.
///
/// # Safety
/// See [`lak`]; the outputs are single values.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn lak_rs_estimate_conn_exchange(
    a: &LakArgs,
    iflag: i32,
    n: i32,
    j: i32,
    stage: f64,
    head: f64,
    source: &mut f64,
    flow: &mut f64,
    idry: &mut i32,
    gwfhcof: &mut f64,
    gwfrhs: &mut f64,
) {
    (*flow, *idry, *gwfhcof, *gwfrhs) =
        unsafe { lak(a) }.estimate_conn_exchange(iflag, idx(n), idx(j), stage, head, source);
}

/// Inflow to lake n from upstream outlets.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_outlet_inflow(a: &LakArgs, n: i32) -> f64 {
    unsafe { lak(a) }.calculate_outlet_inflow(idx(n))
}

/// Outflow of the outlets of lake n limited by avail; stores the rates.
///
/// # Safety
/// See [`lak`]; avail is a single value.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_outlet_outflow(
    a: &LakArgs,
    n: i32,
    stage: f64,
    avail: &mut f64,
) -> f64 {
    unsafe { lak(a) }.calculate_outlet_outflow(idx(n), stage, avail)
}

/// Outflow of lake n through outlets that leave the model (1), or its
/// mover outflow through them (2).
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_get_external(a: &LakArgs, what: i32, n: i32) -> f64 {
    let l = unsafe { lak(a) };
    if what == 1 {
        l.get_external_outlet(idx(n))
    } else {
        l.get_external_mover(idx(n))
    }
}

/// Stage of lake n holding volume vol.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_vol2stage(a: &LakArgs, n: i32, vol: f64) -> f64 {
    unsafe { lak(a) }.vol2stage(idx(n), vol)
}

/// Water available to lake n at stage hlak, with the heads raised by
/// headp.
///
/// # Safety
/// See [`lak`]; the outputs are single values.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn lak_rs_calculate_available(
    a: &LakArgs,
    n: i32,
    hlak: f64,
    headp: f64,
    avail: &mut f64,
    ra: &mut f64,
    ro: &mut f64,
    qinf: &mut f64,
    ex: &mut f64,
) {
    (*avail, *ra, *ro, *qinf, *ex) =
        unsafe { lak(a) }.calculate_available(idx(n), hlak, Some(headp));
}

/// Residual of the water budget of lake n at stage hlak, with the heads
/// raised by headp.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_calculate_residual(
    a: &LakArgs,
    n: i32,
    hlak: f64,
    headp: f64,
) -> f64 {
    unsafe { lak(a) }.calculate_residual(idx(n), hlak, Some(headp))
}

/// Store the lake stages and connection conductances in the bound array.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_bound_update(a: &LakArgs) {
    unsafe { lak(a) }.bound_update();
}

/// Solve the lake stages by substitution.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_solve(a: &LakArgs, update: i32, only_legacy: i32) {
    unsafe { lak(a) }.solve(update != 0, only_legacy != 0);
}

/// Water budget of lake n at stage without the lakebed seepage.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_budget_nogwf(a: &LakArgs, n: i32, stage: f64) -> f64 {
    unsafe { lak(a) }.budget_nogwf(idx(n), stage)
}

/// Switch stalled lakes to the legacy solver.
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn lak_rs_set_legacy(a: &LakArgs, kiter: i32, icnvgmod: i32) {
    unsafe { lak(a) }.set_legacy(kiter, icnvgmod);
}

/// Add the implicit lake rows and the lake-aquifer coupling to the model
/// right-hand side (`nrhs` entries) and the matrix values `amat` (`namat`
/// entries) (lak_fc_implicit). The per-lake and per-connection (`nconn`)
/// positions are described on [`ImplicitPositions`].
///
/// # Safety
/// See [`lak`].
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn lak_rs_fc_implicit(
    a: &LakArgs,
    nconn: i32,
    idxlocnode: *const i32,
    idxdiag: *const i32,
    idxcellid: *const i32,
    idxoffdglo: *const i32,
    idxsymdglo: *const i32,
    idxsymoffdglo: *const i32,
    celldiag: *const i32,
    nrhs: i32,
    rhs: *mut f64,
    namat: i32,
    amat: *mut f64,
) {
    unsafe {
        let l = lak(a);
        let nl = l.nlakes;
        let nc = size(nconn);
        let p = ImplicitPositions {
            idxlocnode: values(idxlocnode, nl),
            idxdiag: values(idxdiag, nl),
            idxcellid: values(idxcellid, nc),
            idxoffdglo: values(idxoffdglo, nc),
            idxsymdglo: values(idxsymdglo, nc),
            idxsymoffdglo: values(idxsymoffdglo, nc),
            celldiag: values(celldiag, nc),
        };
        l.fc_implicit_assemble(
            &p,
            values_mut(rhs, size(nrhs)),
            values_mut(amat, size(namat)),
        );
    }
}
