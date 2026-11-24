//! The mover arrays of a package that provides or receives water
//! (PackageMover.f90).

use crate::utilities::constants::DZERO;

/// Clear the flows to the mover and the flows available for it at the
/// start of a time step (ad).
pub fn ad(qtomvr: &mut [f64], qformvr: &mut [f64]) {
    for i in 0..qtomvr.len() {
        qtomvr[i] = DZERO;
        qformvr[i] = DZERO;
    }
}

/// Keep the flows from the mover of the last iteration and the flows
/// available for it, and clear the others (reset).
pub fn reset(
    qfrommvr0: &mut [f64],
    qfrommvr: &mut [f64],
    qtomvr: &mut [f64],
    qtformvr: &mut [f64],
    qformvr: &[f64],
) {
    for i in 0..qfrommvr.len() {
        qfrommvr0[i] = qfrommvr[i];
        qfrommvr[i] = DZERO;
    }
    for i in 0..qtomvr.len() {
        qtomvr[i] = DZERO;
        qtformvr[i] = qformvr[i];
    }
}

/// Clear the flows available for the mover before a package formulates
/// (fc).
pub fn fc(qformvr: &mut [f64]) {
    for q in qformvr {
        *q = DZERO;
    }
}

/// C entry points for PackageMoverModule.
pub mod ffi {
    use super::{ad, fc, reset};
    use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
    use crate::model::model_utilities::discretization_base::ffi::size;

    /// Clear the flows of the `nproviders` providers.
    ///
    /// # Safety
    /// The arrays hold `nproviders` values.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn pakmvr_rs_ad(nproviders: i32, qtomvr: *mut f64, qformvr: *mut f64) {
        let n = size(nproviders);
        unsafe { ad(values_mut(qtomvr, n), values_mut(qformvr, n)) }
    }

    /// Keep the last flows and clear the others.
    ///
    /// # Safety
    /// The receiver arrays hold `nreceivers` values and the provider
    /// arrays `nproviders`.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn pakmvr_rs_reset(
        nproviders: i32,
        nreceivers: i32,
        qfrommvr0: *mut f64,
        qfrommvr: *mut f64,
        qtomvr: *mut f64,
        qtformvr: *mut f64,
        qformvr: *const f64,
    ) {
        let (np, nr) = (size(nproviders), size(nreceivers));
        unsafe {
            reset(
                values_mut(qfrommvr0, nr),
                values_mut(qfrommvr, nr),
                values_mut(qtomvr, np),
                values_mut(qtformvr, np),
                values(qformvr, np),
            );
        }
    }

    /// Clear the flows available for the mover.
    ///
    /// # Safety
    /// `qformvr` holds `nproviders` values.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn pakmvr_rs_fc(nproviders: i32, qformvr: *mut f64) {
        unsafe { fc(values_mut(qformvr, size(nproviders))) }
    }
}
