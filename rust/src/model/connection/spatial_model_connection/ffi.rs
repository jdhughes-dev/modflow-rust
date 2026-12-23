//! The interface system of a connection as the Fortran gives it
//! (SmcArgsType of SpatialModelConnection.f90).

use std::slice::{from_raw_parts, from_raw_parts_mut};

/// The interface system of a connection: its rhs (`neq` values), row
/// pointers (`neq + 1`), and matrix values (`nja`), with the solution row
/// of each owned interface row (0 for the others) and the solution
/// position of each matrix value.
#[repr(C)]
pub struct SmcArgs {
    neq: i32,
    nja: i32,
    rhs: *mut f64,
    ia: *const i32,
    amat: *mut f64,
    rows: *const i32,
    ipos_to_sln: *const i32,
}

impl SmcArgs {
    /// Zero the interface system (spatialcon_cf).
    ///
    /// # Safety
    /// The arrays are those of the connection.
    pub unsafe fn reset(&self) {
        unsafe {
            from_raw_parts_mut(self.amat, self.nja.max(0) as usize).fill(0.0);
            from_raw_parts_mut(self.rhs, self.neq.max(0) as usize).fill(0.0);
        }
    }

    /// Add the owned rows to the solution's `rhs` and `amat`
    /// (spatialcon_fc).
    ///
    /// # Safety
    /// The arrays are those of the connection, and the solution's hold
    /// every row and position the connection maps to.
    pub unsafe fn add_to_solution(&self, rhs_sln: &mut [f64], amat_sln: &mut [f64]) {
        let neq = self.neq.max(0) as usize;
        let nja = self.nja.max(0) as usize;
        unsafe {
            super::add_to_solution(
                from_raw_parts(self.rows, neq),
                from_raw_parts(self.ia, neq + 1),
                from_raw_parts(self.ipos_to_sln, nja),
                from_raw_parts(self.rhs, neq),
                from_raw_parts(self.amat, nja),
                rhs_sln,
                amat_sln,
            );
        }
    }
}
