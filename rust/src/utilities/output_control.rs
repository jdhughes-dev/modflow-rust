//! Output control (modflow6/src/Utilities/OutputControl).

pub mod print_save_manager;

/// Whether to print the budget or a variable this step: when output
/// control asks for it, at the end of a period, or when the step failed to
/// converge and the simulation will stop (set_print_flag).
pub fn print_flag(oc_print: bool, isimcontinue: i32, icnvg: i32, endofperiod: bool) -> bool {
    oc_print || (isimcontinue == 0 && icnvg == 0) || endofperiod
}

/// C entry points for OutputControlModule.
pub mod ffi {
    use super::print_flag;

    /// 1 if the budget or a variable is printed this step (see
    /// `print_flag`).
    #[unsafe(no_mangle)]
    pub extern "C" fn oc_rs_print_flag(
        oc_print: i32,
        isimcontinue: i32,
        icnvg: i32,
        endofperiod: i32,
    ) -> i32 {
        print_flag(oc_print != 0, isimcontinue, icnvg, endofperiod != 0) as i32
    }
}
