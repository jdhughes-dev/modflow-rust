//! Initial conditions (swf-ic.f90), set as for GWF (see gwf_ic).

/// C entry points for SwfIcModule.
pub mod ffi {
    use crate::model::ground_water_flow::gwf_ic::ar;
    use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
    use crate::model::model_utilities::discretization_base::ffi::size;

    /// Set the starting stage of each of the `nodes` cells.
    ///
    /// # Safety
    /// `strt` and `x` hold `nodes` values.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn swf_ic_rs_ar(nodes: i32, strt: *const f64, x: *mut f64) {
        let nodes = size(nodes);
        unsafe { ar(values(strt, nodes), values_mut(x, nodes)) }
    }
}
