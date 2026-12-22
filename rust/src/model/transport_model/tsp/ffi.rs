//! The fill-coefficients stages of a transport model (GWT or GWE) run from
//! Rust.
//!
//! # Safety
//! The arrays of [`TspStageArgs`] hold the sizes it gives, and its package
//! arguments are those of the model's packages.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{
    ADV_FC, BND_CF, BND_FC, DSP_FC, FMI_FC, MVT_FC, SSM_FC, STO_EST, STO_FC, STO_MST, TspPackages,
    fc_stages,
};
use crate::model::ground_water_energy::gwe_est::ffi::{EstArgs, gwe_est_rs_fc};
use crate::model::ground_water_flow::gwf::ffi::{BndCfArgs, run_bnd_cf};
use crate::model::ground_water_transport::gwt_dsp::ffi::{DspArgs, gwt_dsp_rs_fc};
use crate::model::ground_water_transport::gwt_mst::ffi::{MstArgs, gwt_mst_rs_fc};
use crate::model::model_utilities::boundary_package::ffi::{BndFcArgs, run_fc_stage};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::GridArgs;
use crate::model::model_utilities::discretization_base::ffi::grid;
use crate::model::transport_model::tsp_adv::ffi::{AdvArgs, tsp_adv_rs_fc};
use crate::model::transport_model::tsp_apt::ffi::{AptFcArgs, run_fc_stage as run_apt_fc_stage};
use crate::model::transport_model::tsp_fmi::ffi::{FmiArgs, tsp_fmi_rs_fc};
use crate::model::transport_model::tsp_mvt::ffi::{MvtTermArgs, run_fc_stage as run_mvt_fc_stage};
use crate::model::transport_model::tsp_ssm::ssm_term;
use crate::utilities::matrix::matrix_base::ffi::matrix_rs_add_values;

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
/// when the Fortran runs dispersion, with XT3D), the model's dependent
/// variable, its previous values, and the right-hand side (`nodes`), the
/// solution positions of its connections (`nja`), the solution's matrix
/// values (`namat`), the storage package (`isto`, MST or EST, its
/// arguments at `sto`) and the dispersion arguments (DSP's or CND's, of
/// one layout), with the matrix addition buffers of each package (`nsto`,
/// `ndsp`, and `nadv` values; none for EST), and the FMI, ADV, SSM, and
/// boundary package arguments.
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
                DSP_FC if self.indsp > 0 => {
                    let nadd =
                        gwt_dsp_rs_fc(&self.grid, self.dsp, self.dsppos, self.dspval, self.ndsp);
                    self.add(nadd, self.dsppos, self.dspval);
                    true
                }
                // a package that copies its terms into the solution
                // an expanded advanced transport package, or a package that
                // copies its terms into the solution
                BND_FC => {
                    let i = ip as usize - 1;
                    if run_apt_fc_stage(&*self.apt.add(i), self.rhs, self.namat, self.amat) {
                        return true;
                    }
                    let b = &*self.bndfc.add(i);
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

    /// Add the SSM terms of each boundary of the flow packages with no
    /// advanced transport package to its cell's diagonal and right-hand
    /// side (ssm_fc, ssm_term, get_ssm_conc).
    unsafe fn run_ssm_fc(&self) {
        unsafe {
            let grid = grid(&self.grid);
            let nodes = grid.nodes;
            let ibound = values(self.ibound, nodes);
            let x = values(self.x, nodes);
            let rhs = values_mut(self.rhs, nodes);
            let idxglo = values(self.idxglo, self.nja.max(0) as usize);
            let amat = values_mut(self.amat, self.namat.max(0) as usize);
            for p in values(self.ssm, self.nflowpack.max(0) as usize) {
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
                    let (mut hcof, mut rhsval) = (0.0, 0.0);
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
                        let t =
                            ssm_term(flow[i], conc, mixed, x[n], self.eqnsclfac, self.iconc != 0);
                        (hcof, rhsval) = (t.hcof, t.rhs);
                    }
                    let idiag = idxglo[grid.ia[n] as usize - 1] as usize - 1;
                    amat[idiag] += hcof;
                    rhs[n] += rhsval;
                }
            }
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
        inmvt: a.inmvt,
        insto: a.insto,
        inadv: a.inadv,
        indsp: a.indsp,
        inssm: a.inssm,
        nbnd: a.nbnd,
    });
    let mut k = (*next).max(0) as usize;
    while k < stages.len() {
        let (c, p) = stages[k];
        k += 1;
        if unsafe { a.run_fc(c, p, kiter) } {
            continue;
        }
        *next = k as i32;
        (*code, *ip) = (c, p);
        return 1;
    }
    *next = k as i32;
    0
}
