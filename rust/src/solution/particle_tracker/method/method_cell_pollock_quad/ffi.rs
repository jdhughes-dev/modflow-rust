//! C entry points for MethodCellPollockQuadModule.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{QuadCell, QuadSubcell};

/// Load subcell `isc`, first finding the one holding (x, y) if `isc` is
/// not positive; returns the subcell number (see `QuadCell::subcell`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_mcpq_rs_load_subcell(
    cell: *const QuadCell,
    isc: i32,
    x: f64,
    y: f64,
    subcell: *mut QuadSubcell,
) -> i32 {
    unsafe {
        let c = &*cell;
        let mut isc = isc;
        if isc <= 0 {
            isc = c.find_subcell(x, y);
        }
        *subcell = c.subcell(isc);
        isc
    }
}
