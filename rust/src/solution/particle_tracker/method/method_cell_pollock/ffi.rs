//! C entry points for MethodCellPollockModule.

use super::cell_face;

/// Cell face a particle leaves the lone subcell by (see `cell_face`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_mcp_rs_cell_face(exitface: i32, ipvorigin: i32) -> i32 {
    cell_face(exitface, ipvorigin)
}
