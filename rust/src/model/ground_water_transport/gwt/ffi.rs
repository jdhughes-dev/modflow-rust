//! C entry points for the fill-coefficients stages of a GWT model.
//!
//! # Safety
//! The arrays of [`GwtStageArgs`] hold the sizes it gives, and its package
//! arguments are those of the model's packages.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{ADV_FC, DSP_FC, FMI_FC, GwtPackages, MST_FC, fc_stages};
use crate::model::ground_water_transport::gwt_dsp::ffi::{DspArgs, gwt_dsp_rs_fc};
use crate::model::ground_water_transport::gwt_mst::ffi::{MstArgs, gwt_mst_rs_fc};
use crate::model::model_utilities::discretization_base::ffi::GridArgs;
use crate::model::transport_model::tsp_adv::ffi::{AdvArgs, tsp_adv_rs_fc};
use crate::model::transport_model::tsp_fmi::ffi::{FmiArgs, tsp_fmi_rs_fc};
use crate::utilities::matrix::matrix_base::ffi::matrix_rs_add_values;

/// The fill-coefficients stage arguments of a GWT model (GwtStageArgsType
/// of gwt.f90): the packages in use (`indsp` below 0 when the Fortran
/// runs DSP, with XT3D), the model's concentrations, previous
/// concentrations, and right-hand side (`nodes`), the solution positions
/// of its connections (`nja`), the solution's matrix values (`namat`),
/// and the arguments and matrix addition buffers of FMI, ADV, MST, and
/// DSP (`nadv`, `nmst`, and `ndsp` values).
#[repr(C)]
pub struct GwtStageArgs {
    nodes: i32,
    nja: i32,
    namat: i32,
    iflowerr: i32,
    inmvt: i32,
    inmst: i32,
    inadv: i32,
    indsp: i32,
    inssm: i32,
    nbnd: i32,
    x: *const f64,
    xold: *const f64,
    rhs: *mut f64,
    idxglo: *const i32,
    amat: *mut f64,
    nadv: i32,
    nmst: i32,
    ndsp: i32,
    advpos: *mut i32,
    advval: *mut f64,
    mstpos: *mut i32,
    mstval: *mut f64,
    dsppos: *mut i32,
    dspval: *mut f64,
    grid: GridArgs,
    fmi: FmiArgs,
    adv: AdvArgs,
    mst: MstArgs,
    dsp: DspArgs,
}

impl GwtStageArgs {
    /// Add `nadd` values at the model's connection positions `pos` to the
    /// solution's matrix values (matrix_rs_add_values).
    unsafe fn add(&self, nadd: i32, pos: *const i32, val: *const f64) {
        unsafe {
            matrix_rs_add_values(nadd, pos, val, self.nja, self.idxglo, self.namat, self.amat)
        }
    }

    /// Run fill-coefficients stage `code` of the model, as its package's
    /// fc routine does; false when the Fortran runs it.
    unsafe fn run_fc(&self, code: i32, kiter: i32) -> bool {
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
                MST_FC => {
                    let nadd = gwt_mst_rs_fc(
                        &self.mst,
                        self.xold,
                        self.x,
                        kiter,
                        self.rhs,
                        self.mstpos,
                        self.mstval,
                        self.nmst,
                    );
                    self.add(nadd, self.mstpos, self.mstval);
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
                        gwt_dsp_rs_fc(&self.grid, &self.dsp, self.dsppos, self.dspval, self.ndsp);
                    self.add(nadd, self.dsppos, self.dspval);
                    true
                }
                _ => false,
            }
        }
    }
}

/// Run the fill-coefficients stages of a GWT model from position `next`
/// (0-based) that Rust runs, for outer iteration `kiter`, and write the
/// next one the Fortran runs to `code` and `ip`; returns 1, or 0 when no
/// stage is left.
pub unsafe fn gwt_rs_fc_next(
    a: &GwtStageArgs,
    kiter: i32,
    next: &mut i32,
    code: &mut i32,
    ip: &mut i32,
) -> i32 {
    let stages = fc_stages(&GwtPackages {
        inmvt: a.inmvt,
        inmst: a.inmst,
        inadv: a.inadv,
        indsp: a.indsp,
        inssm: a.inssm,
        nbnd: a.nbnd,
    });
    let mut k = (*next).max(0) as usize;
    while k < stages.len() {
        let (c, p) = stages[k];
        k += 1;
        if unsafe { a.run_fc(c, kiter) } {
            continue;
        }
        *next = k as i32;
        (*code, *ip) = (c, p);
        return 1;
    }
    *next = k as i32;
    0
}
