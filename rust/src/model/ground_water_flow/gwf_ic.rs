//! Initial conditions (gwf-ic.f90).

/// Set the starting value of each cell (ic_ar).
pub fn ar(strt: &[f64], x: &mut [f64]) {
    x[..strt.len()].copy_from_slice(strt);
}

/// C entry points for GwfIcModule.
pub mod ffi {
    use super::ar;
    use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
    use crate::model::model_utilities::discretization_base::ffi::size;

    /// Set the starting value of each of the `nodes` cells.
    ///
    /// # Safety
    /// `strt` and `x` hold `nodes` values.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_ic_rs_ar(nodes: i32, strt: *const f64, x: *mut f64) {
        let nodes = size(nodes);
        unsafe { ar(values(strt, nodes), values_mut(x, nodes)) }
    }
}
