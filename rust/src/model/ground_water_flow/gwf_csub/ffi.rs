//! C entry points for GwfCsubModule. Cell, interbed, and delay cell
//! numbers are 1-based.
//!
//! # Safety
//! CsubArgs holds the arrays of a GwfCsubType: cell arrays `nodes` values,
//! interbed arrays `ninterbeds`, `idb_nconv_count` two, `dbdhmax`
//! `ndelaybeds`, the delay cell arrays `ndelaycells` by `ndelaybeds`, the
//! delay solution arrays `ndelaycells`, and the overlying stress arrays
//! `nbound`. Arrays not yet allocated, and the current and previous
//! thickness and porosity when they alias the initial ones, are null.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_void;

use crate::utilities::budget::{Budget, rate_accumulator};
use crate::utilities::constants::DONE;

use super::{Csub, CsubError};
use crate::model::ground_water_flow::submodules::gwf_csub_budget::CsubBudget;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, cell, grid, size};

#[repr(C)]
pub struct CsubArgs {
    nodes: i32,
    ninterbeds: i32,
    ndelaycells: i32,
    ndelaybeds: i32,
    nbound: i32,
    ndim: i32,
    inewton: i32,
    ieslag: i32,
    iupdatematprop: i32,
    iupdatestress: i32,
    istoragec: i32,
    lhead_based: i32,
    ispecified_pcs: i32,
    ispecified_dbh: i32,
    ipch: i32,
    istrict_stress: i32,
    satomega: f64,
    pcsomega: f64,
    brg: f64,
    delt: f64,
    ctx: *mut c_void,
    error: Option<CsubError>,
    ibound: *const i32,
    stoiconv: *const i32,
    sgm: *const f64,
    sgs: *const f64,
    cg_ske_cr: *mut f64,
    cg_gs: *mut f64,
    cg_es: *mut f64,
    cg_es0: *mut f64,
    cg_comp: *mut f64,
    cg_tcomp: *mut f64,
    cg_ske: *mut f64,
    cg_sk: *mut f64,
    cg_thickini: *const f64,
    cg_thetaini: *const f64,
    cg_thick: *mut f64,
    cg_thick0: *const f64,
    cg_theta: *mut f64,
    cg_theta0: *const f64,
    nodelist: *const i32,
    idelay: *const i32,
    ielastic: *const i32,
    iconvert: *mut i32,
    iconvert_nr: *mut i32,
    ci: *mut f64,
    rci: *mut f64,
    pcs: *mut f64,
    rnb: *const f64,
    kv: *const f64,
    comp: *mut f64,
    tcomp: *mut f64,
    ske: *mut f64,
    sk: *mut f64,
    thickini: *const f64,
    thetaini: *const f64,
    thick: *mut f64,
    thick0: *const f64,
    theta: *mut f64,
    theta0: *const f64,
    idb_nconv_count: *mut i32,
    idbconvert: *mut i32,
    dbdhmax: *mut f64,
    dbz: *mut f64,
    dbrelz: *mut f64,
    dbh: *mut f64,
    dbh0: *mut f64,
    dbgeo: *mut f64,
    dbes: *mut f64,
    dbes0: *mut f64,
    dbpcs: *mut f64,
    dbdzini: *const f64,
    dbthetaini: *const f64,
    dbdz: *mut f64,
    dbdz0: *const f64,
    dbtheta: *mut f64,
    dbtheta0: *const f64,
    dbcomp: *mut f64,
    dbtcomp: *mut f64,
    dbal: *mut f64,
    dbad: *mut f64,
    dbau: *mut f64,
    dbrhs: *mut f64,
    dbdh: *mut f64,
    dbaw: *mut f64,
    nodelistsig0: *const i32,
    sig0: *const f64,
}

unsafe fn csub<'a>(a: &'a CsubArgs, g: &'a GridArgs) -> Csub<'a> {
    let nodes = size(a.nodes);
    let nib = size(a.ninterbeds);
    let ndc = size(a.ndelaycells);
    let ndb = size(a.ndelaybeds);
    let ndbc = ndc * ndb;
    let nbound = size(a.nbound);
    unsafe {
        Csub {
            grid: grid(g),
            ninterbeds: nib,
            ndelaycells: ndc,
            nbound,
            ndim: a.ndim,
            inewton: a.inewton,
            ieslag: a.ieslag,
            iupdatematprop: a.iupdatematprop,
            iupdatestress: a.iupdatestress,
            istoragec: a.istoragec,
            lhead_based: a.lhead_based != 0,
            ispecified_pcs: a.ispecified_pcs,
            ispecified_dbh: a.ispecified_dbh,
            ipch: a.ipch,
            istrict_stress: a.istrict_stress,
            satomega: a.satomega,
            pcsomega: a.pcsomega,
            brg: a.brg,
            delt: a.delt,
            ctx: a.ctx,
            error: a.error,
            ibound: values(a.ibound, nodes),
            stoiconv: values(a.stoiconv, nodes),
            sgm: values(a.sgm, nodes),
            sgs: values(a.sgs, nodes),
            cg_ske_cr: values_mut(a.cg_ske_cr, nodes),
            cg_gs: values_mut(a.cg_gs, nodes),
            cg_es: values_mut(a.cg_es, nodes),
            cg_es0: values_mut(a.cg_es0, nodes),
            cg_comp: values_mut(a.cg_comp, nodes),
            cg_tcomp: values_mut(a.cg_tcomp, nodes),
            cg_ske: values_mut(a.cg_ske, nodes),
            cg_sk: values_mut(a.cg_sk, nodes),
            cg_thickini: values(a.cg_thickini, nodes),
            cg_thetaini: values(a.cg_thetaini, nodes),
            cg_thick: values_mut(a.cg_thick, nodes),
            cg_thick0: values(a.cg_thick0, nodes),
            cg_theta: values_mut(a.cg_theta, nodes),
            cg_theta0: values(a.cg_theta0, nodes),
            nodelist: values(a.nodelist, nib),
            idelay: values(a.idelay, nib),
            ielastic: values(a.ielastic, nib),
            iconvert: values_mut(a.iconvert, nib),
            iconvert_nr: values_mut(a.iconvert_nr, nib),
            ci: values_mut(a.ci, nib),
            rci: values_mut(a.rci, nib),
            pcs: values_mut(a.pcs, nib),
            rnb: values(a.rnb, nib),
            kv: values(a.kv, nib),
            comp: values_mut(a.comp, nib),
            tcomp: values_mut(a.tcomp, nib),
            ske: values_mut(a.ske, nib),
            sk: values_mut(a.sk, nib),
            thickini: values(a.thickini, nib),
            thetaini: values(a.thetaini, nib),
            thick: values_mut(a.thick, nib),
            thick0: values(a.thick0, nib),
            theta: values_mut(a.theta, nib),
            theta0: values(a.theta0, nib),
            idb_nconv_count: values_mut(a.idb_nconv_count, if ndb > 0 { 2 } else { 0 }),
            idbconvert: values_mut(a.idbconvert, ndbc),
            dbdhmax: values_mut(a.dbdhmax, ndb),
            dbz: values_mut(a.dbz, ndbc),
            dbrelz: values_mut(a.dbrelz, ndbc),
            dbh: values_mut(a.dbh, ndbc),
            dbh0: values_mut(a.dbh0, ndbc),
            dbgeo: values_mut(a.dbgeo, ndbc),
            dbes: values_mut(a.dbes, ndbc),
            dbes0: values_mut(a.dbes0, ndbc),
            dbpcs: values_mut(a.dbpcs, ndbc),
            dbdzini: values(a.dbdzini, ndbc),
            dbthetaini: values(a.dbthetaini, ndbc),
            dbdz: values_mut(a.dbdz, ndbc),
            dbdz0: values(a.dbdz0, ndbc),
            dbtheta: values_mut(a.dbtheta, ndbc),
            dbtheta0: values(a.dbtheta0, ndbc),
            dbcomp: values_mut(a.dbcomp, ndbc),
            dbtcomp: values_mut(a.dbtcomp, ndbc),
            dbal: values_mut(a.dbal, ndc),
            dbad: values_mut(a.dbad, ndc),
            dbau: values_mut(a.dbau, ndc),
            dbrhs: values_mut(a.dbrhs, ndc),
            dbdh: values_mut(a.dbdh, ndc),
            dbaw: values_mut(a.dbaw, ndc),
            nodelistsig0: values(a.nodelistsig0, nbound),
            sig0: values(a.sig0, nbound),
        }
    }
}

/// Write a pair of results.
unsafe fn put2(p: *mut f64, q: *mut f64, v: (f64, f64)) {
    unsafe {
        *p = v.0;
        *q = v.1;
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_cg_calc_stress(a: &CsubArgs, g: &GridArgs, hnew: *const f64) {
    unsafe {
        let mut c = csub(a, g);
        let h = values(hnew, c.grid.nodes);
        c.cg_calc_stress(h);
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_set_initial_state(a: &CsubArgs, g: &GridArgs, hnew: *const f64) {
    unsafe {
        let mut c = csub(a, g);
        let h = values(hnew, c.grid.nodes);
        c.set_initial_state(h);
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_calc_sat(
    a: &CsubArgs,
    g: &GridArgs,
    node: i32,
    hcell: f64,
    hcellold: f64,
    snnew: *mut f64,
    snold: *mut f64,
) {
    unsafe {
        put2(
            snnew,
            snold,
            csub(a, g).calc_sat(cell(node), hcell, hcellold),
        )
    }
}

#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_cg_fc(
    a: &CsubArgs,
    g: &GridArgs,
    node: i32,
    tled: f64,
    area: f64,
    hcell: f64,
    hcellold: f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        put2(
            hcof,
            rhs,
            csub(a, g).cg_fc(cell(node), tled, area, hcell, hcellold),
        )
    }
}

#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_cg_fn(
    a: &CsubArgs,
    g: &GridArgs,
    node: i32,
    tled: f64,
    area: f64,
    hcell: f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe { put2(hcof, rhs, csub(a, g).cg_fn(cell(node), tled, area, hcell)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_cg_calc_comp(
    a: &CsubArgs,
    g: &GridArgs,
    node: i32,
    hcell: f64,
    hcellold: f64,
) -> f64 {
    unsafe { csub(a, g).cg_calc_comp(cell(node), hcell, hcellold) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_cg_update(a: &CsubArgs, g: &GridArgs, node: i32) {
    unsafe { csub(a, g).cg_update(cell(node)) }
}

/// Water compressibility terms: `what` 1 is the coarse-grained standard
/// formulation, 2 its Newton-Raphson terms, 3 and 4 the same for a
/// no-delay interbed `ib`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_wcomp(
    a: &CsubArgs,
    g: &GridArgs,
    what: i32,
    ib: i32,
    node: i32,
    tled: f64,
    area: f64,
    hcell: f64,
    hcellold: f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let c = csub(a, g);
        let n = cell(node);
        let v = match what {
            1 => c.cg_wcomp_fc(n, tled, area, hcell, hcellold),
            2 => c.cg_wcomp_fn(n, tled, area, hcell, hcellold),
            3 => c.nodelay_wcomp_fc(cell(ib), n, tled, area, hcell, hcellold),
            _ => c.nodelay_wcomp_fn(cell(ib), n, tled, area, hcell, hcellold),
        };
        put2(hcof, rhs, v);
    }
}

/// Interbed terms for a cell: the standard formulation when `newton` is
/// zero, otherwise the Newton-Raphson terms.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_interbed(
    a: &CsubArgs,
    g: &GridArgs,
    newton: i32,
    ib: i32,
    node: i32,
    area: f64,
    hcell: f64,
    hcellold: f64,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let mut c = csub(a, g);
        let v = if newton == 0 {
            c.interbed_fc(cell(ib), cell(node), area, hcell, hcellold)
        } else {
            c.interbed_fn(cell(ib), cell(node), area, hcell, hcellold)
        };
        put2(hcof, rhs, v);
    }
}

#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_nodelay_calc_comp(
    a: &CsubArgs,
    g: &GridArgs,
    ib: i32,
    hcell: f64,
    hcellold: f64,
    comp: *mut f64,
    rho1: *mut f64,
    rho2: *mut f64,
) {
    unsafe {
        let v = csub(a, g).nodelay_calc_comp(cell(ib), hcell, hcellold);
        *comp = v.0;
        *rho1 = v.1;
        *rho2 = v.2;
    }
}

/// Update the thickness and porosity of interbed `ib`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_interbed_update(a: &CsubArgs, g: &GridArgs, ib: i32) {
    unsafe {
        let mut c = csub(a, g);
        let i = cell(ib);
        if c.idelay[i] == 0 {
            c.nodelay_update(i);
        } else {
            c.delay_update(i);
        }
    }
}

/// Delay interbed procedures without results: `what` 1 sets the delay
/// cell elevations and 2 checks the delay cell heads.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_delay(a: &CsubArgs, g: &GridArgs, what: i32, ib: i32) {
    unsafe {
        let mut c = csub(a, g);
        match what {
            1 => c.delay_init_zcell(cell(ib)),
            _ => c.delay_head_check(cell(ib)),
        }
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_calc_delay_flow(
    a: &CsubArgs,
    g: &GridArgs,
    ib: i32,
    n: i32,
    hcell: f64,
) -> f64 {
    unsafe { csub(a, g).calc_delay_flow(cell(ib), cell(n), hcell) }
}

#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_delay_calc_comp(
    a: &CsubArgs,
    g: &GridArgs,
    ib: i32,
    hcell: f64,
    hcellold: f64,
    comp: *mut f64,
    compi: *mut f64,
    compe: *mut f64,
) {
    unsafe {
        let v = csub(a, g).delay_calc_comp(cell(ib), hcell, hcellold);
        *comp = v.0;
        *compi = v.1;
        *compe = v.2;
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_delay_calc_dstor(
    a: &CsubArgs,
    g: &GridArgs,
    ib: i32,
    hcell: f64,
    stoe: *mut f64,
    stoi: *mut f64,
) {
    unsafe { put2(stoe, stoi, csub(a, g).delay_calc_dstor(cell(ib), hcell)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_delay_calc_wcomp(a: &CsubArgs, g: &GridArgs, ib: i32) -> f64 {
    unsafe { csub(a, g).delay_calc_wcomp(cell(ib)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_delay_fc(
    a: &CsubArgs,
    g: &GridArgs,
    ib: i32,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe { put2(hcof, rhs, csub(a, g).delay_fc(cell(ib))) }
}

/// Budget arrays (see `CsubBudget`): `cg_stor`, `cell_wcstor`, and
/// `cell_thick` hold `nodes` values, `storagee` to `tcompi` `ninterbeds`,
/// and the delay interbed flows `ndelaybeds`.
#[repr(C)]
pub struct CsubBudgetArgs {
    cg_stor: *mut f64,
    cell_wcstor: *mut f64,
    cell_thick: *mut f64,
    storagee: *mut f64,
    storagei: *mut f64,
    tcompe: *mut f64,
    tcompi: *mut f64,
    dbflowtop: *mut f64,
    dbflowbot: *mut f64,
}

/// Storage and compaction rates (see `Csub::csub_cq`); `hnew` and `hold`
/// hold `nodes` values and `flowja` `nja`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_cq(
    a: &CsubArgs,
    g: &GridArgs,
    bud: &CsubBudgetArgs,
    hnew: *const f64,
    hold: *const f64,
    gwfiss: i32,
    isuppress_output: i32,
    flowja: *mut f64,
    nja: i32,
) {
    unsafe {
        run_cq(
            a,
            g,
            bud,
            values(hnew, size(a.nodes)),
            values(hold, size(a.nodes)),
            gwfiss,
            isuppress_output != 0,
            values_mut(flowja, size(nja)),
        );
    }
}

/// Storage and compaction rates (see `Csub::csub_cq`) into the budget
/// arrays `bud`.
///
/// # Safety
/// The budget arrays hold the sizes `CsubBudgetArgs` gives.
#[allow(clippy::too_many_arguments)]
unsafe fn run_cq(
    a: &CsubArgs,
    g: &GridArgs,
    bud: &CsubBudgetArgs,
    hnew: &[f64],
    hold: &[f64],
    gwfiss: i32,
    suppress: bool,
    flowja: &mut [f64],
) {
    unsafe {
        let nodes = size(a.nodes);
        let nib = size(a.ninterbeds);
        let ndb = size(a.ndelaybeds);
        let mut c = csub(a, g);
        let mut b = CsubBudget {
            cg_stor: values_mut(bud.cg_stor, nodes),
            cell_wcstor: values_mut(bud.cell_wcstor, nodes),
            cell_thick: values_mut(bud.cell_thick, nodes),
            storagee: values_mut(bud.storagee, nib),
            storagei: values_mut(bud.storagei, nib),
            tcompe: values_mut(bud.tcompe, nib),
            tcompi: values_mut(bud.tcompi, nib),
            dbflowtop: values_mut(bud.dbflowtop, ndb),
            dbflowbot: values_mut(bud.dbflowbot, ndb),
        };
        c.csub_cq(&mut b, hnew, hold, gwfiss, suppress, flowja);
    }
}

/// Largest delay interbed head change and storage difference, and their
/// interbeds (see `Csub::csub_cc_changes`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn csub_rs_cc(
    a: &CsubArgs,
    g: &GridArgs,
    hnew: *const f64,
    dmax: *mut f64,
    loc: *mut i32,
) {
    unsafe {
        let d = csub(a, g).csub_cc_changes(values(hnew, size(a.nodes)));
        let dmax = values_mut(dmax, 2);
        let loc = values_mut(loc, 2);
        for k in 0..2 {
            dmax[k] = d[k].0;
            loc[k] = d[k].1;
        }
    }
}

/// Add the coarse-grained storage and water compressibility terms of each
/// active cell to the model right-hand side and the matrix values `amat`
/// (`namat` entries); `newton` 1 for the Newton-Raphson terms.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_cg_assemble(
    a: &CsubArgs,
    g: &GridArgs,
    newton: i32,
    tled: f64,
    hnew: *const f64,
    hold: *const f64,
    idxglo: *const i32,
    rhs: *mut f64,
    namat: i32,
    amat: *mut f64,
) {
    unsafe {
        let mut c = csub(a, g);
        let nodes = c.ibound.len();
        let nja = c.grid.ja.len();
        c.cg_assemble(
            newton != 0,
            tled,
            values(hnew, nodes),
            values(hold, nodes),
            values(idxglo, nja),
            values_mut(rhs, nodes),
            values_mut(amat, namat.max(0) as usize),
        );
    }
}

/// Add the terms of each interbed, and the water compressibility terms of
/// a no-delay interbed, to the model right-hand side and the matrix values
/// `amat` (`namat` entries); `newton` 1 for the Newton-Raphson terms.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn csub_rs_interbed_assemble(
    a: &CsubArgs,
    g: &GridArgs,
    newton: i32,
    tled: f64,
    hnew: *const f64,
    hold: *const f64,
    idxglo: *const i32,
    rhs: *mut f64,
    namat: i32,
    amat: *mut f64,
) {
    unsafe {
        let mut c = csub(a, g);
        let nodes = c.ibound.len();
        let nja = c.grid.ja.len();
        c.interbed_assemble(
            newton != 0,
            tled,
            values(hnew, nodes),
            values(hold, nodes),
            values(idxglo, nja),
            values_mut(rhs, nodes),
            values_mut(amat, namat.max(0) as usize),
        );
    }
}

/// The arguments of the CSUB stages of a GWF model run from Rust: the CSUB,
/// grid, and budget arguments and the model's steady-state flag.
#[repr(C)]
pub struct CsubStageArgs {
    pub args: CsubArgs,
    pub grid: GridArgs,
    pub budget: CsubBudgetArgs,
    pub gwfiss: i32,
}

/// Run the CSUB fill-coefficients stage (csub_fc: the geostatic stress
/// update, then the coarse-grained and interbed terms of a transient
/// period), or its Newton-Raphson terms when `newton` (csub_fn), adding the
/// terms to the model right-hand side and the matrix values. Errors go to
/// the Fortran through the error callback, and the Fortran checks them
/// after the standard terms.
///
/// # Safety
/// `hold`, `hnew`, and `rhs` hold the model's nodes, `idxglo` its
/// connections, and `amat` the matrix values.
#[allow(clippy::too_many_arguments)]
pub unsafe fn run_stage(
    s: &CsubStageArgs,
    newton: bool,
    hold: &[f64],
    hnew: &[f64],
    idxglo: &[i32],
    rhs: &mut [f64],
    amat: &mut [f64],
) {
    unsafe {
        let mut c = csub(&s.args, &s.grid);
        if !newton {
            c.cg_calc_stress(hnew);
        }
        if s.gwfiss == 0 {
            let tled = DONE / c.delt;
            c.cg_assemble(newton, tled, hnew, hold, idxglo, rhs, amat);
            if c.ninterbeds != 0 {
                c.interbed_assemble(newton, tled, hnew, hold, idxglo, rhs, amat);
            }
        }
    }
}

/// Run the CSUB flow stage (csub_cq): the storage and compaction rates,
/// added to the diagonal of `flowja`, and, unless `suppress`, the
/// compaction totals and material properties. Returns true when the
/// material properties are updated, so the Fortran checks the errors the
/// update stored.
///
/// # Safety
/// `hold` and `hnew` hold the model's nodes and `flowja` its connections.
pub unsafe fn run_cq_stage(
    s: &CsubStageArgs,
    hold: &[f64],
    hnew: &[f64],
    suppress: bool,
    flowja: &mut [f64],
) -> bool {
    unsafe {
        run_cq(
            &s.args, &s.grid, &s.budget, hnew, hold, s.gwfiss, suppress, flowja,
        );
    }
    s.args.iupdatematprop != 0
}

/// Run the CSUB budget stage (csub_bd): add the coarse-grained storage,
/// the elastic and inelastic interbed storage when there are interbeds,
/// and the water compressibility rates to the model budget. Returns false
/// when the names do not match the budget's, which the Fortran reports.
///
/// # Safety
/// The rates hold the sizes `CsubBudgetArgs` gives.
pub unsafe fn run_bd_stage(s: &CsubStageArgs, budget: &mut Budget) -> bool {
    const ROWLABEL: &str = "            CSUB";
    let nodes = size(s.args.nodes);
    let nib = size(s.args.ninterbeds);
    let b = &s.budget;
    let mut terms: Vec<(&str, *mut f64, usize)> = vec![(" CSUB-CGELASTIC", b.cg_stor, nodes)];
    if nib > 0 {
        terms.push(("   CSUB-ELASTIC", b.storagee, nib));
        terms.push((" CSUB-INELASTIC", b.storagei, nib));
    }
    terms.push((" CSUB-WATERCOMP", b.cell_wcstor, nodes));
    let names: Vec<&str> = terms.iter().map(|t| t.0).collect();
    if !budget.names_match(&names) {
        return false;
    }
    for (text, rates, n) in terms {
        let (rin, rout) = rate_accumulator(unsafe { values(rates, n) });
        budget.add_entry(rin, rout, text, Some(ROWLABEL));
    }
    true
}
