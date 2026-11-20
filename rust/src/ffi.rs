//! Helpers for C entry points called from Fortran.
//!
//! Each module keeps its entry points in an `ffi` submodule.
//!
//! Fortran passes scalars by reference, so arguments are pointers; an absent
//! optional argument is a null pointer.

/// Read an optional scalar passed by reference.
///
/// # Safety
/// `p` is null or points to a valid f64.
#[inline]
pub(crate) unsafe fn opt(p: *const f64) -> Option<f64> {
    if p.is_null() {
        None
    } else {
        Some(unsafe { *p })
    }
}
