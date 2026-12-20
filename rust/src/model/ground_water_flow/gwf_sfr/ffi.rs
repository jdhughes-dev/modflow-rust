//! C entry points for SfrModule. Reach numbers are 1-based.

use super::Sfr;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{
    GridArgs, dis_rs_highest_active, size,
};
use crate::model::model_utilities::package_mover::fc as fc_mover;
use crate::utilities::constants::{DEM4, DEP20, DHALF, DNODATA, DZERO};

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

/// The arrays of an SFR package its stages run from Rust use besides its
/// arguments, read from the memory store at the package path: the cell on
/// top of each reach, the node list and cells it updates, the order the
/// reaches are solved in, the stages and upstream flows of the first
/// Picard iteration, the wetted areas of the storage option, and the
/// external and outflow terms; with a mover, the number of reaches that
/// provide water to it.
pub struct SfrStageArrays {
    pub igwftopnode: *const i32,
    pub igwfnode: *mut i32,
    pub nodelist: *mut i32,
    pub isfrorder: *const i32,
    pub stage0: *mut f64,
    pub usflow0: *mut f64,
    pub xsaus: *mut f64,
    pub xsads: *mut f64,
    pub xsa: *mut f64,
    pub qextoutflow: *mut f64,
    pub qoutflow: *mut f64,
    pub nproviders: usize,
}

/// Run the SFR cf stage (sfr_cf): connect each reach to the highest active
/// cell below the cell on top of it.
///
/// # Safety
/// `a` and `s` hold the arrays of the package; `grid` and `ibound` are the
/// model's.
pub unsafe fn run_cf_stage(nbound: usize, s: &SfrStageArrays, grid: &GridArgs, ibound: &[i32]) {
    unsafe {
        let top = values(s.igwftopnode, nbound);
        let igwfnode = values_mut(s.igwfnode, nbound);
        let nodelist = values_mut(s.nodelist, nbound);
        for n in 0..nbound {
            let mut node = top[n];
            if node > 0 && ibound[node as usize - 1] == 0 {
                node = dis_rs_highest_active(grid, node, ibound.as_ptr());
            }
            igwfnode[n] = node;
            nodelist[n] = node;
        }
    }
}

/// Solve the reaches of an SFR package in order with Picard iterations
/// until the largest stage change is small enough (sfr_fc before its terms
/// are added), storing each reach's terms in `hcof` and `rhs`; with a
/// mover, the water offered to it is cleared before each iteration.
///
/// # Safety
/// As for run_cf_stage; `xnew` holds the model's heads and `hcof` and
/// `rhs` the reaches.
pub unsafe fn run_fc_solve(
    a: &SfrArgs,
    s: &SfrStageArrays,
    nbound: usize,
    xnew: &[f64],
    hcof: &mut [f64],
    rhs: &mut [f64],
) {
    let nb = size(a.maxbound);
    unsafe {
        let order = values(s.isfrorder, nbound);
        let igwfnode = values(s.igwfnode, nbound);
        let stage0 = values_mut(s.stage0, nb);
        let usflow0 = values_mut(s.usflow0, nb);
        for i in 0..size(a.maxsfrpicard) {
            let mut dsmax = DZERO;
            if a.imover == 1 {
                fc_mover(values_mut(a.qformvr, s.nproviders));
            }
            for &r in order {
                let n = r as usize - 1;
                let node = igwfnode[n];
                let hgwf = if node > 0 {
                    xnew[node as usize - 1]
                } else {
                    DEP20
                };
                let stage = values_mut(a.stage, nb);
                if i == 0 {
                    stage0[n] = stage[n];
                    usflow0[n] = values(a.usflow, nb)[n];
                }
                let s0 = stage[n];
                let (hhcof, rrhs) = if values(a.iboundpak, nb)[n] != 0 {
                    sfr(a).solve(n, hgwf, true)
                } else {
                    values_mut(a.depth, nb)[n] = DZERO;
                    stage[n] = values(a.strtop, nb)[n];
                    sfr(a).update_flows(n, DZERO, DZERO);
                    if a.istorage == 1 {
                        values_mut(a.usinflow, nb)[n] = DZERO;
                        values_mut(a.storage, nb)[n] = DZERO;
                        values_mut(a.ikinup, nb)[n] = 0;
                    }
                    (DZERO, DZERO)
                };
                hcof[n] = hhcof;
                rhs[n] = rrhs;
                let ds = s0 - values(a.stage, nb)[n];
                if ds.abs() > dsmax.abs() {
                    dsmax = ds;
                }
            }
            if dsmax.abs() <= a.dmaxchg {
                break;
            }
        }
    }
}

/// Run the SFR Newton-Raphson stage (sfr_fn): replace the terms of each
/// active reach connected to a cell with the derivative of its leakage,
/// from a solve with a perturbed head that keeps the reach's storage.
///
/// # Safety
/// As for run_fc_solve; `ia`, `idxglo`, `rhs`, and `amat` are the model's.
#[allow(clippy::too_many_arguments)]
pub unsafe fn run_fn_stage(
    a: &SfrArgs,
    s: &SfrStageArrays,
    nbound: usize,
    xnew: &[f64],
    hcof: &[f64],
    brhs: &[f64],
    ia: &[i32],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) {
    let nb = size(a.maxbound);
    unsafe {
        let order = values(s.isfrorder, nbound);
        let nodelist = values(s.nodelist, nbound);
        let iboundpak = values(a.iboundpak, nb);
        for &r in order {
            let i = r as usize - 1;
            if iboundpak[i] < 1 || nodelist[i] < 1 {
                continue;
            }
            let n = nodelist[i] as usize - 1;
            let ipos = ia[n] as usize - 1;
            let rterm = hcof[i] * xnew[n];
            let hgwf = xnew[n] + DEM4;
            let (storage, ikinup) = if a.istorage == 1 {
                (values(a.storage, nb)[i], values(a.ikinup, nb)[i])
            } else {
                (DZERO, 0)
            };
            let (hcof1, rhs1) = sfr(a).solve(i, hgwf, false);
            if a.istorage == 1 {
                values_mut(a.storage, nb)[i] = storage;
                values_mut(a.ikinup, nb)[i] = ikinup;
            }
            let q1 = rhs1 - hcof1 * hgwf;
            let q2 = brhs[i] - hcof[i] * xnew[n];
            let drterm = (q2 - q1) / DEM4;
            amat[idxglo[ipos] as usize - 1] += drterm - hcof[i];
            rhs[n] = rhs[n] - rterm + drterm * xnew[n];
        }
    }
}

/// After the flows to the model of the SFR flow stage (sfr_cq): the
/// wetted areas of the storage option and the external and outflow terms
/// of each reach.
///
/// # Safety
/// As for run_cf_stage.
pub unsafe fn run_cq_terms(a: &SfrArgs, s: &SfrStageArrays) {
    let nb = size(a.maxbound);
    let nc = size(a.nconn);
    unsafe {
        if a.istorage == 1 {
            let xsaus = values_mut(s.xsaus, nb);
            let xsads = values_mut(s.xsads, nb);
            let xsa = values_mut(s.xsa, nb);
            for n in 0..nb {
                let f = sfr(a);
                let d = f.calc_reach_depth(n, f.usinflow[n]);
                xsaus[n] = f.calc_area_wet(n, d);
                let d = f.calc_reach_depth(n, f.dsflow[n]);
                xsads[n] = f.calc_area_wet(n, d);
                xsa[n] = if a.ats_courant != DNODATA {
                    let d = (f.stage[n] - f.strtop[n]).max(DZERO);
                    f.calc_area_wet(n, d)
                } else if f.ikinup[n] == 1 {
                    xsaus[n]
                } else {
                    DHALF * (xsaus[n] + xsads[n])
                };
            }
        }
        let ia = values(a.ia, nb + 1);
        let ja = values(a.ja, nc);
        let idir = values(a.idir, nc);
        let iboundpak = values(a.iboundpak, nb);
        let dsflow = values(a.dsflow, nb);
        let qtomvr_all = values(a.qtomvr, if a.imover == 1 { nb } else { 0 });
        let qextoutflow = values_mut(s.qextoutflow, nb);
        let qoutflow = values_mut(s.qoutflow, nb);
        for n in 0..nb {
            let mut qtomvr = DZERO;
            if a.imover == 1 {
                qtomvr = qtomvr_all[n];
                if qtomvr > DZERO {
                    qtomvr = -qtomvr;
                }
            }
            let mut qext = dsflow[n];
            let mut qout = DZERO;
            if qext > DZERO {
                qext = -qext;
            }
            // no external outflow when a downstream reach is active
            for i in ia[n] as usize..(ia[n + 1] - 1) as usize {
                if idir[i] > 0 {
                    continue;
                }
                let n2 = ja[i] as usize - 1;
                if iboundpak[n2] == 0 {
                    continue;
                }
                qext = DZERO;
                break;
            }
            if qext < DZERO {
                if qtomvr < DZERO {
                    qext -= qtomvr;
                }
            } else {
                qout = dsflow[n];
                if qout > DZERO {
                    qout = -qout;
                }
            }
            qextoutflow[n] = qext;
            qoutflow[n] = qout;
        }
    }
}
