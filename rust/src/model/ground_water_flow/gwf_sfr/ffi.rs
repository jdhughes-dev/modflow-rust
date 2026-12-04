//! C entry points for SfrModule. Reach numbers are 1-based.

use super::Sfr;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// The scalars and arrays of an SfrType; optional arrays are null when
/// their option is off.
#[repr(C)]
pub struct SfrArgs {
    nodes: i32,
    maxbound: i32,
    nconn: i32,
    ncross: i32,
    ndiv: i32,
    imover: i32,
    ivsc: i32,
    idense: i32,
    gwfiss: i32,
    istorage: i32,
    maxsfrit: i32,
    maxsfrpicard: i32,
    ats_courant: f64,
    unitconv: f64,
    deps: f64,
    dmaxchg: f64,
    storage_weight: f64,
    delt: f64,
    ibound: *const i32,
    iboundpak: *const i32,
    igwfnode: *const i32,
    ia: *const i32,
    ja: *const i32,
    idir: *const i32,
    idiv: *const i32,
    qconn: *mut f64,
    length: *const f64,
    strtop: *const f64,
    bthick: *const f64,
    hk: *const f64,
    slope: *const f64,
    rough: *const f64,
    ustrf: *const f64,
    ftotnd: *const f64,
    rain: *const f64,
    evap: *const f64,
    inflow: *const f64,
    runoff: *const f64,
    sstage: *const f64,
    ncrosspts: *const i32,
    iacross: *const i32,
    station: *const f64,
    xsheight: *const f64,
    xsrough: *const f64,
    iadiv: *const i32,
    divcprior: *const u8,
    divflow: *const f64,
    divq: *mut f64,
    usflow: *mut f64,
    dsflow: *mut f64,
    dsflowold: *const f64,
    usinflow: *mut f64,
    usinflowold: *const f64,
    xsausold: *const f64,
    xsadsold: *const f64,
    xsaold: *const f64,
    ikinup: *mut i32,
    itvd_upstream: *const i32,
    crmin: *mut f64,
    crmax: *mut f64,
    crsum: *mut f64,
    crcnt: *mut i32,
    depth: *mut f64,
    stage: *mut f64,
    stageold: *const f64,
    gwflow: *mut f64,
    simevap: *mut f64,
    simrunoff: *mut f64,
    storage: *mut f64,
    denseterms: *const f64,
    viscratios: *const f64,
    qfrommvr: *const f64,
    qformvr: *mut f64,
    qtomvr: *const f64,
}

/// The reaches of the arguments.
///
/// # Safety
/// Each pointer is to an array of its size in the Fortran type.
pub unsafe fn sfr(a: &SfrArgs) -> Sfr<'_> {
    let nodes = size(a.nodes);
    let nb = size(a.maxbound);
    let nb1 = nb + 1;
    let nc = size(a.nconn);
    let nx = size(a.ncross);
    let nd = size(a.ndiv);
    let ndense = if a.idense != 0 { 3 * nb } else { 0 };
    let nvisc = if a.ivsc == 1 { 2 * nb } else { 0 };
    let nmvr = if a.imover == 1 { nb } else { 0 };
    unsafe {
        Sfr {
            imover: a.imover,
            ivsc: a.ivsc,
            idense: a.idense,
            gwfiss: a.gwfiss,
            istorage: a.istorage,
            maxsfrit: a.maxsfrit,
            maxsfrpicard: a.maxsfrpicard,
            ats_courant: a.ats_courant,
            unitconv: a.unitconv,
            deps: a.deps,
            dmaxchg: a.dmaxchg,
            storage_weight: a.storage_weight,
            delt: a.delt,
            ibound: values(a.ibound, nodes),
            iboundpak: values(a.iboundpak, nb),
            igwfnode: values(a.igwfnode, nb),
            ia: values(a.ia, nb1),
            ja: values(a.ja, nc),
            idir: values(a.idir, nc),
            idiv: values(a.idiv, nc),
            qconn: values_mut(a.qconn, nc),
            length: values(a.length, nb),
            strtop: values(a.strtop, nb),
            bthick: values(a.bthick, nb),
            hk: values(a.hk, nb),
            slope: values(a.slope, nb),
            rough: values(a.rough, nb),
            ustrf: values(a.ustrf, nb),
            ftotnd: values(a.ftotnd, nb),
            rain: values(a.rain, nb),
            evap: values(a.evap, nb),
            inflow: values(a.inflow, nb),
            runoff: values(a.runoff, nb),
            sstage: values(a.sstage, nb),
            ncrosspts: values(a.ncrosspts, nb),
            iacross: values(a.iacross, nb1),
            station: values(a.station, nx),
            xsheight: values(a.xsheight, nx),
            xsrough: values(a.xsrough, nx),
            iadiv: values(a.iadiv, nb1),
            divcprior: values(a.divcprior, nd * 10),
            divflow: values(a.divflow, nd),
            divq: values_mut(a.divq, nd),
            usflow: values_mut(a.usflow, nb),
            dsflow: values_mut(a.dsflow, nb),
            dsflowold: values(a.dsflowold, nb),
            usinflow: values_mut(a.usinflow, nb),
            usinflowold: values(a.usinflowold, nb),
            xsausold: values(a.xsausold, nb),
            xsadsold: values(a.xsadsold, nb),
            xsaold: values(a.xsaold, nb),
            ikinup: values_mut(a.ikinup, nb),
            itvd_upstream: values(a.itvd_upstream, nb),
            crmin: values_mut(a.crmin, nb),
            crmax: values_mut(a.crmax, nb),
            crsum: values_mut(a.crsum, nb),
            crcnt: values_mut(a.crcnt, nb),
            depth: values_mut(a.depth, nb),
            stage: values_mut(a.stage, nb),
            stageold: values(a.stageold, nb),
            gwflow: values_mut(a.gwflow, nb),
            simevap: values_mut(a.simevap, nb),
            simrunoff: values_mut(a.simrunoff, nb),
            storage: values_mut(a.storage, nb),
            denseterms: values(a.denseterms, ndense),
            viscratios: values(a.viscratios, nvisc),
            qfrommvr: values(a.qfrommvr, nmvr),
            qformvr: values_mut(a.qformvr, nmvr),
            qtomvr: values(a.qtomvr, nmvr),
        }
    }
}

/// 0-based reach of a 1-based reach number.
fn reach(n: i32) -> usize {
    n as usize - 1
}

/// Solve reach n for groundwater head h.
///
/// # Safety
/// See [`sfr`]; `hcof` and `rhs` are single values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_solve(
    a: &SfrArgs,
    n: i32,
    h: f64,
    update: i32,
    hcof: &mut f64,
    rhs: &mut f64,
) {
    (*hcof, *rhs) = unsafe { sfr(a) }.solve(reach(n), h, update != 0);
}

/// Store the downstream flow and leakage of reach n and divide the flow.
///
/// # Safety
/// See [`sfr`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_update_flows(a: &SfrArgs, n: i32, qd: f64, qgwf: f64) {
    unsafe { sfr(a) }.update_flows(reach(n), qd, qgwf);
}

/// Manning flow of reach n at depth.
///
/// # Safety
/// See [`sfr`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_calc_qman(a: &SfrArgs, n: i32, depth: f64) -> f64 {
    unsafe { sfr(a) }.calc_qman(reach(n), depth)
}

/// Streambed conductance of reach n.
///
/// # Safety
/// See [`sfr`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_calc_cond(
    a: &SfrArgs,
    n: i32,
    depth: f64,
    hsfr: f64,
    h_temp: f64,
) -> f64 {
    unsafe { sfr(a) }.calc_cond(reach(n), depth, hsfr, h_temp)
}

/// Depth of reach n for flow q.
///
/// # Safety
/// See [`sfr`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_calc_reach_depth(a: &SfrArgs, n: i32, q: f64) -> f64 {
    unsafe { sfr(a) }.calc_reach_depth(reach(n), q)
}

/// Kinematic-wave celerity of reach n at flow q.
///
/// # Safety
/// See [`sfr`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_calc_celerity(a: &SfrArgs, n: i32, q: f64) -> f64 {
    unsafe { sfr(a) }.calc_celerity(reach(n), q)
}

/// Geometry of reach n at depth: 1 wetted area, 2 wetted perimeter,
/// 3 surface area, 4 wetted surface area, 5 wetted top width.
///
/// # Safety
/// See [`sfr`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn sfr_rs_geometry(a: &SfrArgs, what: i32, n: i32, depth: f64) -> f64 {
    let s = unsafe { sfr(a) };
    let n = reach(n);
    match what {
        1 => s.calc_area_wet(n, depth),
        2 => s.calc_perimeter_wet(n, depth),
        3 => s.calc_surface_area(n),
        4 => s.calc_surface_area_wet(n, depth),
        _ => s.calc_top_width_wet(n, depth),
    }
}
