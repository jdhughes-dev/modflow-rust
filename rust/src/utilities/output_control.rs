//! Output control (modflow6/src/Utilities/OutputControl).

pub mod print_save_manager;

use print_save_manager::PrintSaveManager;

/// Length of an output control setting (LINELENGTH).
const LINELENGTH: usize = 300;

/// Whether to print the budget or a variable this step: when output
/// control asks for it, at the end of a period, or when the step failed to
/// converge and the simulation will stop (set_print_flag).
pub fn print_flag(oc_print: bool, isimcontinue: i32, icnvg: i32, endofperiod: bool) -> bool {
    oc_print || (isimcontinue == 0 && icnvg == 0) || endofperiod
}

/// A row of an output control period block: the action (PRINT or SAVE),
/// the record type (such as HEAD or BUDGET), and the setting (such as
/// LAST).
pub struct OcRow {
    pub action: String,
    pub rtype: String,
    pub setting: String,
}

/// The print/save managers of the variables `cnames`, saved to units
/// `idataun` (0 for none), with the settings of a period block, and the
/// listing lines each setting writes; None when a row has an error (an
/// unknown record type or setting, or a save with no file), which the
/// Fortran then reports (oc_rp).
pub fn period_settings(
    cnames: &[String],
    idataun: &[i32],
    rows: &[OcRow],
) -> Option<(Vec<PrintSaveManager>, Vec<String>)> {
    let padded = |s: &str| {
        let mut b = s.as_bytes().to_vec();
        b.resize(LINELENGTH.max(b.len()), b' ');
        b
    };
    let mut psms = vec![PrintSaveManager::default(); cnames.len()];
    let mut lines = Vec::new();
    for row in rows {
        let mut found = false;
        for (i, cname) in cnames.iter().enumerate() {
            if row.rtype.trim_end() != cname.trim_end() {
                continue;
            }
            found = true;
            lines.extend(
                psms[i]
                    .set(&padded(&row.action), &padded(&row.setting))
                    .ok()?,
            );
            if psms[i].save_steps.any() && idataun[i] == 0 {
                return None;
            }
        }
        if !found {
            return None;
        }
    }
    Some((psms, lines))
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

#[cfg(test)]
mod tests {
    use super::*;

    fn row(action: &str, rtype: &str, setting: &str) -> OcRow {
        OcRow {
            action: action.to_string(),
            rtype: rtype.to_string(),
            setting: setting.to_string(),
        }
    }

    #[test]
    fn period_settings_set_each_variable_or_fail() {
        let cnames = ["BUDGET".to_string(), "HEAD".to_string()];
        let (psms, lines) = period_settings(
            &cnames,
            &[0, 31],
            &[row("SAVE", "HEAD", "ALL"), row("PRINT", "BUDGET", "LAST")],
        )
        .unwrap();
        assert!(psms[1].save_steps.any() && !psms[0].save_steps.any());
        assert!(psms[0].should_print(3, true));
        assert!(!lines.is_empty());
        assert!(period_settings(&cnames, &[0, 31], &[row("SAVE", "BUDGET", "ALL")]).is_none());
        assert!(period_settings(&cnames, &[0, 31], &[row("PRINT", "DRAWDOWN", "ALL")]).is_none());
    }
}
