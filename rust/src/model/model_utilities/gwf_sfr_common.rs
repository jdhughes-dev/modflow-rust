//! Kinematic-wave terms of a stream reach (GwfSfrCommon.f90).

use crate::utilities::constants::{DHALF, DONE};

/// Residual of the kinematic-wave equation for a reach, from the upstream
/// (a, c) and downstream (b, d) flows and areas at the last (a, b) and
/// current (c, d) times (kinematic_residual).
#[allow(clippy::too_many_arguments)]
pub fn kinematic_residual(
    qa: f64,
    qb: f64,
    qc: f64,
    qd: f64,
    aa: f64,
    ab: f64,
    ac: f64,
    ad: f64,
    qsrc: f64,
    length: f64,
    weight: f64,
    delt: f64,
    courant: f64,
) -> f64 {
    let (f11, f12) = if courant > DONE {
        ((qd - qc) / length, (ac - aa) / delt)
    } else {
        (
            (weight * (qd - qc) + (DONE - weight) * (qb - qa)) / length,
            DHALF * ((ad - ab) + (ac - aa)) / delt,
        )
    };
    f11 + f12 - qsrc
}

/// Rate of storage change in a reach; water released from storage is
/// positive, as in the reach budget (kinematic_storage).
pub fn kinematic_storage(
    aa: f64,
    ab: f64,
    ac: f64,
    ad: f64,
    length: f64,
    delt: f64,
    courant: f64,
) -> f64 {
    if courant > DONE {
        (aa - ac) * length / delt
    } else {
        DHALF * ((aa + ab) - (ac + ad)) * length / delt
    }
}
