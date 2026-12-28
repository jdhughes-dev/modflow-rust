//! Steps at which a variable is printed and saved (PrintSaveManager.f90).

pub mod ffi;

use crate::model::model_utilities::time_step_select::TimeStepSelect;
use crate::utilities::input_output::urword;

/// The steps a variable is printed and saved at.
#[derive(Clone, Default)]
pub struct PrintSaveManager {
    pub save_steps: TimeStepSelect,
    pub print_steps: TimeStepSelect,
}

impl PrintSaveManager {
    /// Add a PRINT or SAVE setting, such as `PRINT LAST`, and return its
    /// listing lines (read).
    pub fn read(&mut self, linein: &[u8]) -> Result<Vec<String>, String> {
        let mut line = linein.to_vec();
        let mut lloc = 1;
        let (istart, istop) = urword(&line, &mut lloc).unwrap_or((line.len(), line.len()));
        if istart >= 1 && istop <= line.len() {
            line[istart - 1..istop].make_ascii_uppercase();
        }
        // as URWORD leaves it, with the last character a blank
        if let Some(c) = line.last_mut() {
            *c = b' ';
        }
        let kw = if istart >= 1 && istop <= line.len() {
            line[istart - 1..istop].to_vec()
        } else {
            Vec::new()
        };
        let rest = line.get(istop + 1..).unwrap_or(&[]);
        match kw.as_slice() {
            b"PRINT" => self.set(b"PRINT", rest),
            b"SAVE" => self.set(b"SAVE", rest),
            _ => Err(format!(
                "Looking for PRINT or SAVE. Found: {}",
                String::from_utf8_lossy(&line).trim_matches(' ')
            )),
        }
    }

    /// Add `ocsetting` to the steps printed or saved, as `ocaction` is
    /// PRINT or SAVE, and return its listing lines (set).
    pub fn set(&mut self, ocaction: &[u8], ocsetting: &[u8]) -> Result<Vec<String>, String> {
        let action = String::from_utf8_lossy(ocaction);
        match action.trim_end_matches(' ') {
            "PRINT" => {
                self.print_steps.read(ocsetting)?;
                Ok(self.print_steps.log("PRINTED"))
            }
            "SAVE" => {
                self.save_steps.read(ocsetting)?;
                Ok(self.save_steps.log("SAVED"))
            }
            _ => Err(format!(
                "Looking for PRINT or SAVE. Found: {}",
                action.trim_matches(' ')
            )),
        }
    }

    /// Whether to print at step `kstp` (should_print).
    pub fn should_print(&self, kstp: i32, endofperiod: bool) -> bool {
        self.print_steps.selection().is_selected(kstp, endofperiod)
    }

    /// Whether to save at step `kstp` (should_save).
    pub fn should_save(&self, kstp: i32, endofperiod: bool) -> bool {
        self.save_steps.selection().is_selected(kstp, endofperiod)
    }

    /// Whether to print and the unit to save to, 0 for none, at step
    /// `kstp`; a flag given (0 or 1) overrides output control (ocd_ot).
    pub fn ot_flags(
        &self,
        kstp: i32,
        endofperiod: bool,
        iprint_opt: Option<i32>,
        isav_opt: Option<i32>,
        idataun: i32,
    ) -> (bool, i32) {
        let print = match iprint_opt {
            Some(f) => f != 0,
            None => self.should_print(kstp, endofperiod),
        };
        let save = match isav_opt {
            Some(f) => f != 0,
            None => self.should_save(kstp, endofperiod),
        };
        (print, if save { idataun } else { 0 })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn print_and_save() {
        let mut p = PrintSaveManager::default();
        let log = p.read(b"print last ").unwrap();
        assert_eq!(log, ["      THE LAST TIME STEP WILL BE PRINTED"]);
        p.set(b"SAVE      ", b"FREQUENCY 2 ").unwrap();
        assert!(p.should_print(3, true) && !p.should_print(3, false));
        assert!(p.should_save(4, false) && !p.should_save(3, true));
        assert_eq!(p.ot_flags(3, false, Some(1), None, 40), (true, 0));
        assert_eq!(p.ot_flags(4, false, None, None, 40), (false, 40));
        assert!(p.read(b"KEEP LAST ").is_err());
    }
}
