//! The stages of a transport model (GWT or GWE) run from Rust: the
//! fill-coefficients stages, and the flow, budget, and output stages of a
//! time step.
//!
//! # Safety
//! The arrays of [`TspStageArgs`] and [`TspFlowArgs`] hold the sizes they
//! give, and their package arguments are those of the model's packages.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    ADV_CQ, ADV_FC, BND_BD, BND_CF, BND_CQ, BND_FC, BUDGET_FINALIZE, BUDGET_RESET, DSP_CQ, DSP_FC,
    FLOWJA_DIAGSUM, FLOWJA_ZERO, FMI_BD, FMI_CQ, FMI_FC, MVT_BD, MVT_FC, SSM_BD, SSM_CQ, SSM_FC, STO_BD,
    STO_CQ, STO_EST, STO_FC, STO_MST, TIMES_PRINT, TspPackages, bd_stages, cq_stages, fc_stages,
    ot_stages,
};
use std::ffi::c_void;

use crate::model::ground_water_energy::gwe_est::ffi::{EstArgs, gwe_est_rs_cq, gwe_est_rs_fc};
use crate::model::ground_water_flow::gwf::ffi::{BndCfArgs, run_bnd_cf};
use crate::model::ground_water_flow::gwf_chd::ffi::gwf_chd_rate;
use crate::model::ground_water_transport::gwt_dsp::ffi::{DspArgs, gwt_dsp_rs_cq, gwt_dsp_rs_fc};
use crate::model::ground_water_transport::gwt_ist::ffi::{
    IstFcArgs, IstFlowArgs, rates as ist_rates, run_cq_stage as run_ist_cq_stage,
    run_fc_stage as run_ist_fc_stage,
};
use crate::model::ground_water_transport::gwt_mst::ffi::{MstArgs, gwt_mst_rs_cq, gwt_mst_rs_fc};
use crate::model::model_utilities::boundary_package::cq_simrate;
use crate::model::model_utilities::boundary_package::ffi::{BndFcArgs, run_fc_stage};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::GridArgs;
use crate::model::model_utilities::discretization_base::ffi::grid;
use crate::model::model_utilities::xt3d_interface::ffi::{
    Xt3dStageArgs, run_cq_stage as run_xt3d_cq, run_fc_stage as run_xt3d_fc,
};
use crate::model::transport_model::tsp_adv::ffi::{AdvArgs, tsp_adv_rs_cq, tsp_adv_rs_fc};
use crate::model::transport_model::tsp_apt::ffi::{
    AptCqArgs, AptFcArgs, run_cq_stage as run_apt_cq_stage, run_fc_stage as run_apt_fc_stage,
};
use crate::model::transport_model::tsp_fmi::ffi::{FmiArgs, tsp_fmi_rs_cq, tsp_fmi_rs_fc};
use crate::model::transport_model::tsp_mvt::ffi::{
    MvtBdArgs, MvtTermArgs, run_bd_stage as run_mvt_bd_stage, run_fc_stage as run_mvt_fc_stage,
};
use crate::model::transport_model::tsp_ssm::{SsmTerm, ssm_term};
use crate::utilities::budget::ffi::{BudgetTermArgs, add_rate_terms};
use crate::utilities::budget::{Budget, rate_accumulator};
use crate::utilities::matrix::matrix_base::ffi::matrix_rs_add_values;
use crate::utilities::memory::memory_manager::ffi::with_store;
use crate::utilities::sparse::csr_diagsum;

/// A flow package of the SSM terms (SsmPackageArgsType of gwt.f90): the
/// advanced transport package flag, the cells and flows of its `nbound`
/// boundaries, and the source of their concentrations (`isrctype` 1 or 2
/// the auxiliary variable `iauxpos` of `naux` for each boundary, 3 or 4
/// the SPC values, `maxbound` of them; 2 and 4 mixed).
#[repr(C)]
pub struct SsmPackageArgs {
    iatp: i32,
    nbound: i32,
    isrctype: i32,
    naux: i32,
    iauxpos: i32,
    readasarrays: i32,
    maxbound: i32,
    nodelist: *const i32,
    flow: *const f64,
    auxvar: *const f64,
    dblvec: *const f64,
}

/// The fill-coefficients stage arguments of a transport model
/// (TspStageArgsType of tsp.f90): the packages in use (`indsp` below 0
/// when the Fortran runs dispersion, with XT3D before its arrays are
/// allocated), the model's dependent
/// variable, its previous values, and the right-hand side (`nodes`), the
/// solution positions of its connections (`nja`), the solution's matrix
/// values (`namat`), the storage package (`isto`, MST or EST, its
/// arguments at `sto`) and the dispersion arguments (DSP's or CND's, of
/// one layout), with the matrix addition buffers of each package (`nsto`,
/// `ndsp`, and `nadv` values; none for EST), and the FMI, ADV, SSM, and
/// boundary package arguments; with XT3D, the dispersion package's XT3D
/// stage arguments at `xt3d` (null without).
#[repr(C)]
pub struct TspStageArgs {
    nodes: i32,
    nja: i32,
    namat: i32,
    iflowerr: i32,
    inmvt: i32,
    insto: i32,
    inadv: i32,
    indsp: i32,
    inssm: i32,
    nbnd: i32,
    x: *const f64,
    xold: *const f64,
    rhs: *mut f64,
    idxglo: *const i32,
    amat: *mut f64,
    isto: i32,
    nsto: i32,
    sto: *const u8,
    stopos: *mut i32,
    stoval: *mut f64,
    ndsp: i32,
    dsp: *const DspArgs,
    dsppos: *mut i32,
    dspval: *mut f64,
    nadv: i32,
    advpos: *mut i32,
    advval: *mut f64,
    grid: GridArgs,
    fmi: FmiArgs,
    adv: AdvArgs,
    nflowpack: i32,
    iconc: i32,
    eqnsclfac: f64,
    ibound: *const i32,
    ssm: *const SsmPackageArgs,
    /// the fc arguments of each boundary package (`nbnd`)
    bndfc: *const BndFcArgs,
    /// the expanded fc arguments of each advanced transport package
    /// (`nbnd`; inactive for any other package)
    apt: *const AptFcArgs,
    /// the mover terms (`nmvt`) and the mover's scale factor
    nmvt: i32,
    mvtscale: f64,
    mvt: *const MvtTermArgs,
    /// the cf arguments of each boundary package (`nbnd`)
    bndcf: *const BndCfArgs,
    /// 1 when the model reset only zeroes the `nzero` arrays at `zero`
    /// (apt_reset), 0 when the Fortran runs it
    ireset: i32,
    nzero: i32,
    zero: *const ZeroArgs,
    xt3d: *const Xt3dStageArgs,
}

/// An array the model reset zeroes (TspZeroArgsType): `n` values at `x`.
#[repr(C)]
pub struct ZeroArgs {
    n: i32,
    x: *mut f64,
}

impl TspStageArgs {
    /// Add `nadd` values at the model's connection positions `pos` to the
    /// solution's matrix values (matrix_rs_add_values).
    unsafe fn add(&self, nadd: i32, pos: *const i32, val: *const f64) {
        unsafe {
            matrix_rs_add_values(nadd, pos, val, self.nja, self.idxglo, self.namat, self.amat)
        }
    }

    /// Run fill-coefficients stage `code` of the model, as its package's
    /// fc routine does; false when the Fortran runs it.
    unsafe fn run_fc(&self, code: i32, ip: i32, kiter: i32) -> bool {
        unsafe {
            match code {
                // fmi_fc: the flow error correction, when asked for
                FMI_FC => {
                    if self.iflowerr != 0 {
                        let n = self.nodes.max(0) as usize;
                        let (mut pos, mut val) = (vec![0; n], vec![0.0; n]);
                        let nadd = tsp_fmi_rs_fc(&self.fmi, pos.as_mut_ptr(), val.as_mut_ptr());
                        self.add(nadd, pos.as_ptr(), val.as_ptr());
                    }
                    true
                }
                STO_FC if self.isto == STO_MST => {
                    let nadd = gwt_mst_rs_fc(
                        self.sto as *const MstArgs,
                        self.xold,
                        self.x,
                        kiter,
                        self.rhs,
                        self.stopos,
                        self.stoval,
                        self.nsto,
                    );
                    self.add(nadd, self.stopos, self.stoval);
                    true
                }
                // est_fc: a buffer of one addition for each cell
                STO_FC if self.isto == STO_EST => {
                    let n = self.nodes.max(0) as usize;
                    let (mut pos, mut val) = (vec![0; n], vec![0.0; n]);
                    let nadd = gwe_est_rs_fc(
                        self.sto as *const EstArgs,
                        self.xold,
                        self.rhs,
                        pos.as_mut_ptr(),
                        val.as_mut_ptr(),
                    );
                    self.add(nadd, pos.as_ptr(), val.as_ptr());
                    true
                }
                ADV_FC => {
                    let nadd = tsp_adv_rs_fc(
                        &self.grid,
                        &self.adv,
                        self.x,
                        self.rhs,
                        self.advpos,
                        self.advval,
                        self.nadv,
                    );
                    self.add(nadd, self.advpos, self.advval);
                    true
                }
                // dsp_fc with XT3D (xt3d_fc)
                DSP_FC if self.indsp > 0 && !self.xt3d.is_null() => {
                    let n = self.nodes.max(0) as usize;
                    run_xt3d_fc(
                        &*self.xt3d,
                        values(self.x, n),
                        values_mut(self.rhs, n),
                        values(self.idxglo, self.nja.max(0) as usize),
                        values_mut(self.amat, self.namat.max(0) as usize),
                    );
                    true
                }
                DSP_FC if self.indsp > 0 => {
                    let nadd =
                        gwt_dsp_rs_fc(&self.grid, self.dsp, self.dsppos, self.dspval, self.ndsp);
                    self.add(nadd, self.dsppos, self.dspval);
                    true
                }
                // an expanded advanced transport package, IST, or a package
                // that copies its terms into the solution
                BND_FC => {
                    let i = ip as usize - 1;
                    if run_apt_fc_stage(&*self.apt.add(i), self.rhs, self.namat, self.amat) {
                        return true;
                    }
                    let b = &*self.bndfc.add(i);
                    if !b.pak.is_null() {
                        let f = &*(b.pak as *const IstFcArgs);
                        let (pos, val) = run_ist_fc_stage(f, self.rhs);
                        self.add(pos.len() as i32, pos.as_ptr(), val.as_ptr());
                        return true;
                    }
                    let grid = grid(&self.grid);
                    run_fc_stage(
                        b,
                        grid.ia,
                        values(self.idxglo, self.nja.max(0) as usize),
                        values_mut(self.rhs, grid.nodes),
                        values_mut(self.amat, self.namat.max(0) as usize),
                    )
                }
                MVT_FC => {
                    let terms = values(self.mvt, self.nmvt.max(0) as usize);
                    run_mvt_fc_stage(terms, self.mvtscale);
                    true
                }
                SSM_FC => {
                    self.run_ssm_fc();
                    true
                }
                _ => false,
            }
        }
    }

    /// Call `f` with the package (0-based), cell (0-based), and SSM terms
    /// of each boundary in a cell of the flow packages with no advanced
    /// transport package, the terms zero in an inactive cell (ssm_term,
    /// get_ssm_conc).
    unsafe fn for_each_ssm_term(&self, mut f: impl FnMut(usize, usize, SsmTerm)) {
        unsafe {
            let grid = grid(&self.grid);
            let nodes = grid.nodes;
            let ibound = values(self.ibound, nodes);
            let x = values(self.x, nodes);
            for (ip, p) in values(self.ssm, self.nflowpack.max(0) as usize)
                .iter()
                .enumerate()
            {
                if p.iatp != 0 {
                    continue;
                }
                let nbound = p.nbound.max(0) as usize;
                let nodelist = values(p.nodelist, nbound);
                let flow = values(p.flow, nbound);
                for i in 0..nbound {
                    let n = nodelist[i];
                    if n <= 0 {
                        continue;
                    }
                    let n = n as usize - 1;
                    let mut t = SsmTerm {
                        hcof: 0.0,
                        rhs: 0.0,
                        rate: 0.0,
                        cssm: 0.0,
                    };
                    if ibound[n] > 0 {
                        let (conc, mixed) = match p.isrctype {
                            1 | 2 => {
                                let k = i * p.naux.max(0) as usize + p.iauxpos as usize - 1;
                                (*p.auxvar.add(k), p.isrctype == 2)
                            }
                            3 | 4 => {
                                // spc get_value: an array read for every
                                // cell is indexed by user node
                                let k = if p.readasarrays != 0 && p.nbound != p.maxbound {
                                    grid.nodeuser(i)
                                } else {
                                    i
                                };
                                (*p.dblvec.add(k), p.isrctype == 4)
                            }
                            _ => (0.0, false),
                        };
                        t = ssm_term(flow[i], conc, mixed, x[n], self.eqnsclfac, self.iconc != 0);
                    }
                    f(ip, n, t);
                }
            }
        }
    }

    /// Add the SSM terms of each boundary of the flow packages with no
    /// advanced transport package to its cell's diagonal and right-hand
    /// side (ssm_fc).
    unsafe fn run_ssm_fc(&self) {
        unsafe {
            let grid = grid(&self.grid);
            let rhs = values_mut(self.rhs, grid.nodes);
            let idxglo = values(self.idxglo, self.nja.max(0) as usize);
            let amat = values_mut(self.amat, self.namat.max(0) as usize);
            self.for_each_ssm_term(|_, n, t| {
                let idiag = idxglo[grid.ia[n] as usize - 1] as usize - 1;
                amat[idiag] += t.hcof;
                rhs[n] += t.rhs;
            });
        }
    }
}

/// Run the model reset (model_reset: apt_reset zeroes each advanced
/// transport package's mover inflows); false when the Fortran runs it.
pub unsafe fn tsp_rs_reset(a: &TspStageArgs) -> bool {
    if a.ireset == 0 {
        return false;
    }
    unsafe {
        for z in values(a.zero, a.nzero.max(0) as usize) {
            values_mut(z.x, z.n.max(0) as usize).fill(0.0);
        }
    }
    true
}

/// Run the calculate-coefficients stage of each boundary package from
/// position `next` (0-based) that Rust runs (gwt_cf, gwe_cf), and write
/// the next one the Fortran runs to `code` (BND_CF) and `ip`; returns 1,
/// or 0 when no package is left.
pub unsafe fn tsp_rs_cf_next(
    a: &TspStageArgs,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let nbnd = a.nbnd.max(0) as usize;
    let mut k = (*next).max(0) as usize;
    while k < nbnd {
        k += 1;
        if unsafe { run_bnd_cf(&*a.bndcf.add(k - 1)) } {
            continue;
        }
        *next = k as i32;
        (*code, *ip) = (BND_CF, k as i32);
        return 1;
    }
    *next = k as i32;
    0
}

/// Run the fill-coefficients stages of a transport model from position `next`
/// (0-based) that Rust runs, for outer iteration `kiter`, and write the
/// next one the Fortran runs to `code` and `ip`; returns 1, or 0 when no
/// stage is left.
pub unsafe fn tsp_rs_fc_next(
    a: &TspStageArgs,
    kiter: i32,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = fc_stages(&TspPackages {
        infmi: 1,
        isto: a.isto,
        inmvt: a.inmvt,
        insto: a.insto,
        inadv: a.inadv,
        indsp: a.indsp,
        inssm: a.inssm,
        nbnd: a.nbnd,
    });
    walk_stages(&stages, next, code, ip, |c, p| unsafe {
        a.run_fc(c, p, kiter)
    })
}

// the transport boundary package kinds whose flow and budget stages Rust
// runs (BND_FLOW_ of BoundaryPackage.f90)
const BND_FLOW_SIMRATE: i32 = 1;
const BND_FLOW_CONSTANT: i32 = 2;
const BND_FLOW_APT: i32 = 3;
const BND_FLOW_IST: i32 = 4;

/// The flow and budget stage arguments of a transport boundary package
/// (BndFlowArgsType): its kind (0 when the Fortran runs the stages), the
/// flow of each boundary, for a constant concentration or temperature the
/// flows into and out of each constant cell, and for an advanced transport
/// package (AptCqArgs) or IST (IstFlowArgs) its own flow stage arguments.
#[repr(C)]
pub struct BndFlowArgs {
    kind: i32,
    simvals: *mut f64,
    ratein: *mut f64,
    rateout: *mut f64,
    pak: *const c_void,
}

/// The flow, budget, and output stage arguments of a transport model
/// (TspFlowArgsType of tsp.f90): the fc stage arguments (with no matrix),
/// the model flows (`nja`), the FMI flow correction (null unless applied),
/// the EST rates (null for MST), and the budget terms of the storage
/// package (`nstoterm`), of FMI (`nfmiterm`), of each SSM flow package
/// (`nflowpack`, texts only), and of each boundary package (`nbnd`, texts
/// only), with each boundary package's flow arguments.
#[repr(C)]
pub struct TspFlowArgs {
    stage: *const TspStageArgs,
    nja: i32,
    infmi: i32,
    flowja: *mut f64,
    flowcorrect: *mut f64,
    ratesto: *mut f64,
    ratedcyw: *mut f64,
    ratedcys: *mut f64,
    nstoterm: i32,
    nfmiterm: i32,
    stoterm: *const BudgetTermArgs,
    fmiterm: *const BudgetTermArgs,
    ssmterm: *const BudgetTermArgs,
    bndterm: *const BudgetTermArgs,
    bnd: *const BndFlowArgs,
    /// the mover's budget stage arguments, or null
    mvt: *const MvtBdArgs,
}

impl TspFlowArgs {
    /// The packages that decide the model's stages.
    unsafe fn packages(&self) -> TspPackages {
        let a = unsafe { &*self.stage };
        TspPackages {
            infmi: self.infmi,
            isto: a.isto,
            inmvt: a.inmvt,
            insto: a.insto,
            inadv: a.inadv,
            indsp: a.indsp,
            inssm: a.inssm,
            nbnd: a.nbnd,
        }
    }

    /// Run flow stage `code` of the model, as its package's cq routine
    /// does; false when the Fortran runs it.
    unsafe fn run_cq(&self, code: i32, ip: i32) -> bool {
        unsafe {
            let a = &*self.stage;
            let nja = self.nja.max(0) as usize;
            match code {
                FLOWJA_ZERO => values_mut(self.flowja, nja).fill(0.0),
                ADV_CQ => tsp_adv_rs_cq(&a.grid, &a.adv, a.x, self.flowja),
                // dsp_cq with XT3D (xt3d_flowja)
                DSP_CQ if a.indsp > 0 && !a.xt3d.is_null() => run_xt3d_cq(
                    &*a.xt3d,
                    values(a.x, a.nodes.max(0) as usize),
                    values_mut(self.flowja, nja),
                ),
                DSP_CQ if a.indsp > 0 => gwt_dsp_rs_cq(&a.grid, a.dsp, a.x, self.flowja),
                STO_CQ if a.isto == STO_MST => {
                    gwt_mst_rs_cq(a.sto as *const MstArgs, a.x, a.xold, self.flowja, self.nja)
                }
                STO_CQ if a.isto == STO_EST => gwe_est_rs_cq(
                    a.sto as *const EstArgs,
                    a.x,
                    a.xold,
                    self.ratesto,
                    self.ratedcyw,
                    self.ratedcys,
                    self.flowja,
                    self.nja,
                ),
                // ssm_cq: each boundary's mass flow on its cell's diagonal
                SSM_CQ => {
                    let ia = grid(&a.grid).ia;
                    let flowja = values_mut(self.flowja, nja);
                    a.for_each_ssm_term(|_, n, t| {
                        flowja[ia[n] as usize - 1] += t.rate;
                    });
                }
                // fmi_cq: the flow error correction, when applied
                FMI_CQ => {
                    if a.iflowerr != 0 {
                        tsp_fmi_rs_cq(&a.fmi, a.ibound, a.x, self.flowcorrect, self.flowja);
                    }
                }
                BND_CF => return run_bnd_cf(&*a.bndcf.add(ip as usize - 1)),
                BND_CQ => return self.run_bnd_cq(ip as usize - 1),
                FLOWJA_DIAGSUM => csr_diagsum(grid(&a.grid).ia, values_mut(self.flowja, nja)),
                _ => return false,
            }
        }
        true
    }

    /// Add the flows of boundary package `i` (0-based) to the diagonal of
    /// the model flows and store them: from its terms (bnd_cq without a
    /// mover), or for a constant concentration or temperature from the
    /// flows of each constant cell's connections (cnc_cq, ctp_cq); false
    /// when the Fortran runs the stage.
    unsafe fn run_bnd_cq(&self, i: usize) -> bool {
        unsafe {
            let a = &*self.stage;
            let f = &*self.bnd.add(i);
            let b = &*a.bndcf.add(i);
            let nb = b.args.nbound.max(0) as usize;
            let grid = grid(&a.grid);
            let nodes = grid.nodes;
            match f.kind {
                BND_FLOW_SIMRATE => cq_simrate(
                    values(b.args.nodelist, nb),
                    values(b.args.ibound, nodes),
                    grid.ia,
                    values(b.hcof, nb),
                    values(b.rhs, nb),
                    values(a.x, nodes),
                    values_mut(self.flowja, self.nja.max(0) as usize),
                    values_mut(f.simvals, nb),
                ),
                // apt_cq
                BND_FLOW_APT => {
                    return run_apt_cq_stage(
                        &*(f.pak as *const AptCqArgs),
                        values(b.args.nodelist, nb),
                        values(b.args.ibound, nodes),
                        grid.ia,
                        values(a.x, nodes),
                        values_mut(self.flowja, self.nja.max(0) as usize),
                        values_mut(f.simvals, nb),
                    );
                }
                // ist_cq
                BND_FLOW_IST => {
                    run_ist_cq_stage(&*(f.pak as *const IstFlowArgs), a.x, self.flowja, self.nja)
                }
                BND_FLOW_CONSTANT => {
                    if nb > 0 {
                        gwf_chd_rate(
                            nb as i32,
                            nodes as i32,
                            self.nja,
                            b.args.nodelist,
                            b.args.ibound,
                            grid.ia.as_ptr(),
                            grid.ja.as_ptr(),
                            self.flowja,
                            b.rhs,
                            b.hcof,
                            f.simvals,
                            f.ratein,
                            f.rateout,
                        );
                    }
                }
                _ => return false,
            }
        }
        true
    }

    /// Run budget stage `code` of the model, adding its terms to `budget`
    /// as its package's bd routine does; false when the Fortran runs it,
    /// as it does for terms whose texts do not match the budget's, which
    /// it reports.
    unsafe fn run_bd(&self, budget: &mut Budget, code: i32, ip: i32) -> bool {
        unsafe {
            match code {
                BUDGET_RESET => {
                    budget.reset();
                    true
                }
                STO_BD => {
                    self.nstoterm > 0
                        && add_rate_terms(budget, values(self.stoterm, self.nstoterm as usize))
                }
                FMI_BD => {
                    add_rate_terms(budget, values(self.fmiterm, self.nfmiterm.max(0) as usize))
                }
                SSM_BD => self.run_ssm_bd(budget),
                MVT_BD => !self.mvt.is_null() && run_mvt_bd_stage(&*self.mvt),
                BND_BD => self.run_bnd_bd(budget, ip as usize - 1),
                _ => false,
            }
        }
    }

    /// Add the mass flows into and out of the model of each flow package
    /// with no advanced transport package to the budget, as the package's
    /// text labeled SSM_ and its name (ssm_bd).
    unsafe fn run_ssm_bd(&self, budget: &mut Budget) -> bool {
        unsafe {
            let a = &*self.stage;
            let npack = a.nflowpack.max(0) as usize;
            let packages = values(a.ssm, npack);
            let terms = values(self.ssmterm, npack);
            let names: Vec<&str> = (0..npack)
                .filter(|&ip| packages[ip].iatp == 0)
                .map(|ip| terms[ip].text())
                .collect();
            if !budget.names_match(&names) {
                return false;
            }
            let mut rates = vec![(0.0, 0.0); npack];
            a.for_each_ssm_term(|ip, _, t| {
                if t.rate < 0.0 {
                    rates[ip].1 -= t.rate;
                } else {
                    rates[ip].0 += t.rate;
                }
            });
            for ip in 0..npack {
                if packages[ip].iatp == 0 {
                    let (rin, rout) = rates[ip];
                    budget.add_entry(rin, rout, terms[ip].text(), terms[ip].rowlabel());
                }
            }
        }
        true
    }

    /// Add the flows of boundary package `i` (0-based) to the budget as its
    /// text labeled with its name: the flows of its boundaries (bnd_bd), or
    /// for a constant concentration or temperature the flows into and out
    /// of the constant cells (cnc_bd, ctp_bd); false when the Fortran runs
    /// the stage.
    unsafe fn run_bnd_bd(&self, budget: &mut Budget, i: usize) -> bool {
        unsafe {
            let a = &*self.stage;
            let f = &*self.bnd.add(i);
            let t = &*self.bndterm.add(i);
            let nb = (*a.bndcf.add(i)).args.nbound.max(0) as usize;
            let (rin, rout) = match f.kind {
                BND_FLOW_SIMRATE | BND_FLOW_APT => rate_accumulator(values(f.simvals, nb)),
                // ist_bd
                BND_FLOW_IST => rate_accumulator(ist_rates(&*(f.pak as *const IstFlowArgs))),
                BND_FLOW_CONSTANT => (
                    rate_accumulator(values(f.ratein, nb)).0,
                    rate_accumulator(values(f.rateout, nb)).0,
                ),
                _ => return false,
            };
            if !budget.names_match(&[t.text()]) {
                return false;
            }
            budget.add_entry(rin, rout, t.text(), t.rowlabel());
        }
        true
    }
}

/// Walk `stages` from position `next` (0-based), running each with `run`
/// until one returns false, and write that one to `code` and `ip`; returns
/// 1, or 0 when no stage is left.
fn walk_stages(
    stages: &[(i32, i32)],
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
    mut run: impl FnMut(i32, i32) -> bool,
) -> i32 {
    let mut k = (*next).max(0) as usize;
    while k < stages.len() {
        let (c, p) = stages[k];
        k += 1;
        if run(c, p) {
            continue;
        }
        *next = k as i32;
        (*code, *ip) = (c, p);
        return 1;
    }
    *next = k as i32;
    0
}

/// Run the flow stages of a transport model (gwt_cq, gwe_cq) from position
/// `next` (0-based) that Rust runs, and write the next one the Fortran runs
/// to `code` and `ip`; returns 1, or 0 when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_rs_cq_next(
    f: &TspFlowArgs,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = cq_stages(&unsafe { f.packages() });
    walk_stages(&stages, next, code, ip, |c, p| unsafe { f.run_cq(c, p) })
}

/// Run the budget stages of a transport model (gwt_bd, gwe_bd) from
/// position `next` (0-based) that Rust runs, adding to the model budget,
/// and write the next one the Fortran runs to `code` and `ip`; returns 1,
/// or 0 when no stage is left.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_rs_bd_next(
    f: &TspFlowArgs,
    budget: &mut Budget,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = bd_stages(&unsafe { f.packages() });
    walk_stages(&stages, next, code, ip, |c, p| unsafe {
        f.run_bd(budget, c, p)
    })
}

/// The next output stage of a transport model (tsp_ot) the Fortran runs,
/// as for tsp_rs_cq_next. `ibudfl` is set when the model budget table is
/// printed, and `ipflag` when concentrations or temperatures or the budget
/// table were printed by the stages run so far. Rust adds the step's
/// volumes to the budget and leaves TIMES_PRINT out unless something was
/// printed.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tsp_rs_ot_next(
    f: &TspFlowArgs,
    budget: &mut Budget,
    ibudfl: i32,
    icnvg: i32,
    ipflag: i32,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = ot_stages(&unsafe { f.packages() }, ibudfl, icnvg);
    walk_stages(&stages, next, code, ip, |c, _| match c {
        BUDGET_FINALIZE => {
            let delt: f64 = with_store(|store| unsafe { store.scalar("TDIS", "DELT") });
            budget.finalize_step(delt);
            true
        }
        TIMES_PRINT => ipflag == 0,
        _ => false,
    })
}
