//! C entry points for TspSsmModule.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::ssm_term;

/// Terms of one boundary; the flags are nonzero for true (`iconc` when the
/// dependent variable is a concentration).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn tsp_ssm_rs_term(
    qbnd: f64,
    cbnd: f64,
    lauxmixed: i32,
    ccell: f64,
    eqnsclfac: f64,
    iconc: i32,
    hcof: *mut f64,
    rhs: *mut f64,
    rate: *mut f64,
    cssm: *mut f64,
) {
    let t = ssm_term(qbnd, cbnd, lauxmixed != 0, ccell, eqnsclfac, iconc != 0);
    unsafe {
        *hcof = t.hcof;
        *rhs = t.rhs;
        *rate = t.rate;
        *cssm = t.cssm;
    }
}
