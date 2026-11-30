//! C entry points for MethodCellModule.

use super::{CellState, assess, iboundary_to_icellface};

/// Assess a particle entering a cell (see `assess`): returns the
/// termination status, or 0, and sets the weak sink flag and the action.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub extern "C" fn prt_mcell_rs_assess(
    isatstat: i32,
    top: f64,
    inoexitface: i32,
    izone: i32,
    iweaksink: i32,
    z: f64,
    istopzone: i32,
    istopweaksink: i32,
    idrymeth: i32,
    passtobottom: i32,
    weaksink: &mut i32,
    action: &mut i32,
) -> i32 {
    let a = assess(&CellState {
        isatstat,
        top,
        inoexitface,
        izone,
        iweaksink,
        z,
        istopzone,
        istopweaksink,
        idrymeth,
        passtobottom: passtobottom != 0,
    });
    *weaksink = a.weaksink as i32;
    *action = a.action;
    a.status
}

/// Cell face of a boundary number (see `iboundary_to_icellface`).
#[unsafe(no_mangle)]
pub extern "C" fn prt_mcell_rs_icellface(iboundary: i32, npolyverts: i32, max_faces: i32) -> i32 {
    iboundary_to_icellface(iboundary, npolyverts, max_faces)
}
