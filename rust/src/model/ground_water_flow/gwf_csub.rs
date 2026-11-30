//! Skeletal storage, compaction, and subsidence (gwf-csub.f90).
//!
//! The stresses, the coarse-grained and interbed storage terms, and the
//! delay interbed solution are here and in the gwf_csub_* submodules. The
//! Fortran keeps input, output, observations, the budget, and the assembly
//! of the terms into the matrix. Cells, interbeds, delay interbeds, and
//! delay cells are 0-based; the node and delay numbers read from the
//! Fortran arrays stay 1-based.

pub mod ffi;

use std::ffi::c_void;

use crate::model::model_utilities::discretization_base::Grid;
use crate::utilities::compaction_util::{adjust_eff_stress, storage_factor};
use crate::utilities::constants::{DEM3, DHALF, DONE, DZERO};
use crate::utilities::smoothing_functions::{
    s_quadratic_saturation, s_quadratic_saturation_derivative, s_quadratic0sp,
};

/// Derivative of the log of effective stress.
pub const DLOG10ES: f64 = 0.4342942;
/// Effective-stress regularization floor (fraction of geostatic stress).
pub const STRESSFLOOR: f64 = DEM3;

/// Report an error to the Fortran: the kind, an interbed or cell number,
/// a second number, and a value (see the Fortran csub_rs_error).
pub type CsubError = extern "C" fn(ctx: *mut c_void, kind: i32, i: i32, n: i32, value: f64);

/// Error kinds passed to CsubError; CHECK stops the run when errors have
/// been stored.
pub const ERR_CHECK: i32 = 0;
pub const ERR_CG_THICK: i32 = 1;
pub const ERR_CG_THETA: i32 = 2;
pub const ERR_NODELAY_THICK: i32 = 3;
pub const ERR_NODELAY_THETA: i32 = 4;
pub const ERR_DELAY_THICK: i32 = 5;
pub const ERR_DELAY_THETA: i32 = 6;
pub const ERR_CG_INDEX: i32 = 7;
pub const ERR_IB_INDEX: i32 = 8;

/// The scalars and arrays of a GwfCsubType. The current and previous
/// thickness and porosity arrays are empty when material properties are
/// not updated, and the initial arrays are used.
pub struct Csub<'a> {
    pub grid: Grid<'a>,
    pub ninterbeds: usize,
    pub ndelaycells: usize,
    pub nbound: usize,
    pub ndim: i32,
    pub inewton: i32,
    pub ieslag: i32,
    pub iupdatematprop: i32,
    pub iupdatestress: i32,
    pub istoragec: i32,
    pub lhead_based: bool,
    pub ispecified_pcs: i32,
    pub ispecified_dbh: i32,
    pub ipch: i32,
    pub istrict_stress: i32,
    pub satomega: f64,
    pub pcsomega: f64,
    pub brg: f64,
    pub delt: f64,
    pub ctx: *mut c_void,
    pub error: Option<CsubError>,
    // cells
    pub ibound: &'a [i32],
    pub stoiconv: &'a [i32],
    pub sgm: &'a [f64],
    pub sgs: &'a [f64],
    pub cg_ske_cr: &'a mut [f64],
    pub cg_gs: &'a mut [f64],
    pub cg_es: &'a mut [f64],
    pub cg_es0: &'a mut [f64],
    pub cg_comp: &'a mut [f64],
    pub cg_tcomp: &'a mut [f64],
    pub cg_ske: &'a mut [f64],
    pub cg_sk: &'a mut [f64],
    pub cg_thickini: &'a [f64],
    pub cg_thetaini: &'a [f64],
    pub cg_thick: &'a mut [f64],
    pub cg_thick0: &'a [f64],
    pub cg_theta: &'a mut [f64],
    pub cg_theta0: &'a [f64],
    // interbeds
    pub nodelist: &'a [i32],
    pub idelay: &'a [i32],
    pub ielastic: &'a [i32],
    pub iconvert: &'a mut [i32],
    pub iconvert_nr: &'a mut [i32],
    pub ci: &'a mut [f64],
    pub rci: &'a mut [f64],
    pub pcs: &'a mut [f64],
    pub rnb: &'a [f64],
    pub kv: &'a [f64],
    pub comp: &'a mut [f64],
    pub tcomp: &'a mut [f64],
    pub ske: &'a mut [f64],
    pub sk: &'a mut [f64],
    pub thickini: &'a [f64],
    pub thetaini: &'a [f64],
    pub thick: &'a mut [f64],
    pub thick0: &'a [f64],
    pub theta: &'a mut [f64],
    pub theta0: &'a [f64],
    // delay interbeds, a column of delay cells for each
    pub idb_nconv_count: &'a mut [i32],
    pub idbconvert: &'a mut [i32],
    pub dbdhmax: &'a mut [f64],
    pub dbz: &'a mut [f64],
    pub dbrelz: &'a mut [f64],
    pub dbh: &'a mut [f64],
    pub dbh0: &'a mut [f64],
    pub dbgeo: &'a mut [f64],
    pub dbes: &'a mut [f64],
    pub dbes0: &'a mut [f64],
    pub dbpcs: &'a mut [f64],
    pub dbdzini: &'a [f64],
    pub dbthetaini: &'a [f64],
    pub dbdz: &'a mut [f64],
    pub dbdz0: &'a [f64],
    pub dbtheta: &'a mut [f64],
    pub dbtheta0: &'a [f64],
    pub dbcomp: &'a mut [f64],
    pub dbtcomp: &'a mut [f64],
    pub dbal: &'a mut [f64],
    pub dbad: &'a mut [f64],
    pub dbau: &'a mut [f64],
    pub dbrhs: &'a mut [f64],
    pub dbdh: &'a mut [f64],
    pub dbaw: &'a mut [f64],
    // overlying geostatic stress
    pub nodelistsig0: &'a [i32],
    pub sig0: &'a [f64],
}

/// Node elevation between `zbar`, limited to `top`, and `bottom`
/// (csub_calc_znode).
pub fn calc_znode(top: f64, bottom: f64, zbar: f64) -> f64 {
    let v = if zbar > top { top } else { zbar };
    DHALF * (v + bottom)
}

impl Csub<'_> {
    /// Report an error to the Fortran.
    pub fn error(&self, kind: i32, i: i32, n: i32, value: f64) {
        if let Some(f) = self.error {
            f(self.ctx, kind, i, n, value);
        }
    }

    /// Cell (0-based) of interbed ib.
    pub fn node(&self, ib: usize) -> usize {
        self.nodelist[ib] as usize - 1
    }

    /// Delay interbed (0-based) of interbed ib, if it is one.
    pub fn delay(&self, ib: usize) -> Option<usize> {
        let idelay = self.idelay[ib];
        if idelay != 0 {
            Some(idelay as usize - 1)
        } else {
            None
        }
    }

    /// Position of delay cell n of delay interbed idelay.
    pub fn db(&self, n: usize, idelay: usize) -> usize {
        n + idelay * self.ndelaycells
    }

    fn updated(&self) -> bool {
        self.iupdatematprop != 0
    }

    pub fn cg_thick(&self, node: usize) -> f64 {
        if self.updated() {
            self.cg_thick[node]
        } else {
            self.cg_thickini[node]
        }
    }

    pub fn cg_thick0(&self, node: usize) -> f64 {
        if self.updated() {
            self.cg_thick0[node]
        } else {
            self.cg_thickini[node]
        }
    }

    pub fn cg_theta(&self, node: usize) -> f64 {
        if self.updated() {
            self.cg_theta[node]
        } else {
            self.cg_thetaini[node]
        }
    }

    pub fn cg_theta0(&self, node: usize) -> f64 {
        if self.updated() {
            self.cg_theta0[node]
        } else {
            self.cg_thetaini[node]
        }
    }

    pub fn thick(&self, ib: usize) -> f64 {
        if self.updated() {
            self.thick[ib]
        } else {
            self.thickini[ib]
        }
    }

    pub fn thick0(&self, ib: usize) -> f64 {
        if self.updated() {
            self.thick0[ib]
        } else {
            self.thickini[ib]
        }
    }

    pub fn theta(&self, ib: usize) -> f64 {
        if self.updated() {
            self.theta[ib]
        } else {
            self.thetaini[ib]
        }
    }

    pub fn theta0(&self, ib: usize) -> f64 {
        if self.updated() {
            self.theta0[ib]
        } else {
            self.thetaini[ib]
        }
    }

    pub fn dbdz(&self, i: usize) -> f64 {
        if self.updated() {
            self.dbdz[i]
        } else {
            self.dbdzini[i]
        }
    }

    pub fn dbdz0(&self, i: usize) -> f64 {
        if self.updated() {
            self.dbdz0[i]
        } else {
            self.dbdzini[i]
        }
    }

    pub fn dbtheta(&self, i: usize) -> f64 {
        if self.updated() {
            self.dbtheta[i]
        } else {
            self.dbthetaini[i]
        }
    }

    pub fn dbtheta0(&self, i: usize) -> f64 {
        if self.updated() {
            self.dbtheta0[i]
        } else {
            self.dbthetaini[i]
        }
    }

    /// Cell saturation for the current and previous head (csub_calc_sat).
    pub fn calc_sat(&self, node: usize, hcell: f64, hcellold: f64) -> (f64, f64) {
        let (snnew, mut snold) = if self.stoiconv[node] != 0 {
            let top = self.grid.top[node];
            let bot = self.grid.bot[node];
            (
                s_quadratic_saturation(top, bot, hcell, Some(self.satomega)),
                s_quadratic_saturation(top, bot, hcellold, Some(self.satomega)),
            )
        } else {
            (DONE, DONE)
        };
        if self.ieslag != 0 {
            snold = snnew;
        }
        (snnew, snold)
    }

    /// Derivative of the cell saturation with respect to head
    /// (csub_calc_sat_derivative).
    pub fn calc_sat_derivative(&self, node: usize, hcell: f64) -> f64 {
        if self.stoiconv[node] != 0 {
            let top = self.grid.top[node];
            let bot = self.grid.bot[node];
            s_quadratic_saturation_derivative(top, bot, hcell, Some(self.satomega))
        } else {
            DZERO
        }
    }

    /// Skeletal specific storage factor 1/((1 + void ratio) es)
    /// (csub_calc_sfacts).
    #[allow(clippy::too_many_arguments)]
    pub fn calc_sfacts(
        &self,
        node: usize,
        bot: f64,
        znode: f64,
        theta: f64,
        es: f64,
        es0: f64,
        geo: f64,
    ) -> f64 {
        let esv = if self.ieslag != 0 { es0 } else { es };
        let mut adjes = adjust_eff_stress(esv, bot, znode, self.sgs[node]);
        // floor the effective stress smoothly at a fraction of the
        // geostatic stress unless STRICT_EFFECTIVE_STRESS is set
        if self.istrict_stress == 0 && geo > DZERO {
            let esfloor = STRESSFLOOR * geo;
            adjes = s_quadratic0sp(adjes, esfloor, Some(esfloor));
        }
        storage_factor(adjes, theta)
    }
}
