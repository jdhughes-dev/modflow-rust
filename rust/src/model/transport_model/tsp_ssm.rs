//! Source and sink mixing (tsp-ssm.f90).

pub mod ffi;

use crate::utilities::constants::{DONE, DZERO};

/// Terms of one flow boundary: diagonal and right-hand side, mass flow
/// rate, and the concentration of the flow.
pub struct SsmTerm {
    pub hcof: f64,
    pub rhs: f64,
    pub rate: f64,
    pub cssm: f64,
}

/// Terms of a boundary with flow `qbnd` into its cell, specified
/// concentration `cbnd`, and cell concentration `ccell`; a mixed boundary
/// takes the larger of the two for outflow (ssm_term).
pub fn ssm_term(qbnd: f64, cbnd: f64, lauxmixed: bool, ccell: f64, eqnsclfac: f64) -> SsmTerm {
    let mut ctmp = cbnd;
    let omega;
    if !lauxmixed {
        if qbnd >= DZERO {
            omega = DZERO;
        } else {
            ctmp = ccell;
            // no mass leaves at a negative concentration
            omega = if ctmp < DZERO { DZERO } else { DONE };
        }
    } else if qbnd >= DZERO || ctmp < ccell {
        omega = DZERO;
    } else {
        omega = DONE;
        ctmp = ccell;
    }
    let mut hcof = DZERO;
    let mut rhs = DZERO;
    if qbnd <= DZERO {
        hcof = qbnd * omega * eqnsclfac;
    } else {
        rhs = -qbnd * ctmp * (DONE - omega) * eqnsclfac;
    }
    SsmTerm {
        hcof,
        rhs,
        rate: hcof * ctmp - rhs,
        cssm: ctmp,
    }
}
