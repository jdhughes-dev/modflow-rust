//! Water mover package (gwf-mvr.f90).

use crate::utilities::constants::DZERO;

/// Rate each package provides to and receives from the movers, from the
/// provider and receiver package (1-based) and the rate of each mover
/// (mvr_ot_bdsummary).
pub fn rates(
    ipaksrc: &[i32],
    ipaktgt: &[i32],
    qpactual: &[f64],
    ratin: &mut [f64],
    ratout: &mut [f64],
) {
    for j in 0..ratin.len() {
        ratin[j] = DZERO;
        ratout[j] = DZERO;
    }
    for i in 0..qpactual.len() {
        ratin[ipaksrc[i] as usize - 1] += qpactual[i];
        ratout[ipaktgt[i] as usize - 1] += qpactual[i];
    }
}

/// C entry points for GwfMvrModule.
pub mod ffi {
    use super::rates;
    use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
    use crate::model::model_utilities::discretization_base::ffi::size;

    /// Rate each of the `npak` packages provides and receives.
    ///
    /// # Safety
    /// The mover arrays hold `nmvr` values and the rates `npak`.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_rates(
        nmvr: i32,
        npak: i32,
        ipaksrc: *const i32,
        ipaktgt: *const i32,
        qpactual: *const f64,
        ratin: *mut f64,
        ratout: *mut f64,
    ) {
        let (n, np) = (size(nmvr), size(npak));
        unsafe {
            rates(
                values(ipaksrc, n),
                values(ipaktgt, n),
                values(qpactual, n),
                values_mut(ratin, np),
                values_mut(ratout, np),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rates_by_package() {
        let (mut ratin, mut ratout) = ([9.0; 2], [9.0; 2]);
        rates(&[1, 1], &[2, 2], &[1.0, 2.0], &mut ratin, &mut ratout);
        assert_eq!((ratin, ratout), ([3.0, 0.0], [0.0, 3.0]));
    }
}
