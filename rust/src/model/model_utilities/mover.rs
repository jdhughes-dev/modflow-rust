//! A single water mover (Mover.f90).

use crate::utilities::constants::DZERO;

/// Mover types: a factor of the total available flow, the excess over a
/// rate, a rate available above a threshold, or up to a rate.
pub const FACTOR: i32 = 1;
pub const EXCESS: i32 = 2;
pub const THRESHOLD: i32 = 3;
pub const UPTO: i32 = 4;

/// Rate moved from a provider with `qa` still available and `qta` available
/// in total (qrcalc).
pub fn qrcalc(imvrtype: i32, value: f64, qa: f64, qta: f64) -> f64 {
    match imvrtype {
        FACTOR => {
            let qr = if qta > DZERO { qta * value } else { DZERO };
            if qa < qr { qa } else { qr }
        }
        EXCESS => {
            if qa > value {
                qa - value
            } else {
                DZERO
            }
        }
        THRESHOLD => {
            if value > qa {
                DZERO
            } else {
                value
            }
        }
        UPTO => {
            if qa > value {
                value
            } else {
                qa
            }
        }
        _ => DZERO,
    }
}

/// Take the moved rate from the provider's available flow and add it to
/// the provider's flow to the mover; return the rate that was available
/// and the rate moved (update_provider).
pub fn update_provider(
    imvrtype: i32,
    value: f64,
    qformvr: &mut f64,
    qtformvr: f64,
    qtomvr: &mut f64,
) -> (f64, f64) {
    let qavailable = *qformvr;
    let qpactual = qrcalc(imvrtype, value, qavailable, qtformvr);
    *qtomvr += qpactual;
    *qformvr -= qpactual;
    (qavailable, qpactual)
}

/// C entry points for MvrModule.
pub mod ffi {
    use super::update_provider;

    /// Move water from a provider through the elements of its mover
    /// arrays, and return the rate that was available and the rate moved.
    ///
    /// # Safety
    /// Each pointer is to a single value.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn mover_rs_update_provider(
        imvrtype: i32,
        value: f64,
        qformvr: *mut f64,
        qtformvr: *const f64,
        qtomvr: *mut f64,
        qavailable: *mut f64,
        qpactual: *mut f64,
    ) {
        unsafe {
            (*qavailable, *qpactual) =
                update_provider(imvrtype, value, &mut *qformvr, *qtformvr, &mut *qtomvr);
        }
    }

    /// Add the moved rate to the receiver's flow from the mover.
    ///
    /// # Safety
    /// `qfrommvr` is to a single value.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn mover_rs_update_receiver(qfrommvr: *mut f64, qpactual: f64) {
        unsafe { *qfrommvr += qpactual }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mover_types() {
        assert_eq!(qrcalc(FACTOR, 0.5, 3.0, 10.0), 3.0);
        assert_eq!(qrcalc(FACTOR, 0.2, 3.0, 10.0), 2.0);
        assert_eq!(qrcalc(EXCESS, 1.0, 3.0, 10.0), 2.0);
        assert_eq!(qrcalc(THRESHOLD, 4.0, 3.0, 10.0), 0.0);
        assert_eq!(qrcalc(UPTO, 4.0, 3.0, 10.0), 3.0);
        let (mut qformvr, mut qtomvr) = (3.0, 1.0);
        let r = update_provider(UPTO, 2.0, &mut qformvr, 3.0, &mut qtomvr);
        assert_eq!((r, qformvr, qtomvr), ((3.0, 2.0), 1.0, 3.0));
    }
}
