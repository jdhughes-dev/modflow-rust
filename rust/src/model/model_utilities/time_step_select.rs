//! Time steps selected for printing or saving (TimeStepSelect.f90).

use crate::utilities::input_output::{urword, urword_int};

/// How time steps are selected.
pub struct Selection<'a> {
    pub all: bool,
    pub first: bool,
    pub last: bool,
    /// every freq-th step, if positive
    pub freq: i32,
    pub steps: &'a [i32],
}

impl Selection<'_> {
    /// Whether time step kstp is selected; `endofperiod` if it is the last
    /// of its stress period (is_selected).
    pub fn is_selected(&self, kstp: i32, endofperiod: bool) -> bool {
        self.all
            || (kstp == 1 && self.first)
            || (endofperiod && self.last)
            || (self.freq > 0 && kstp % self.freq == 0)
            || self.steps.contains(&kstp)
    }
}

/// A selection of time steps read from settings (TimeStepSelectType).
#[derive(Clone, Default)]
pub struct TimeStepSelect {
    pub all: bool,
    pub first: bool,
    pub last: bool,
    pub freq: i32,
    pub steps: Vec<i32>,
}

impl TimeStepSelect {
    /// Add the steps of a setting: ALL, FIRST, LAST, FREQUENCY n, or STEPS
    /// followed by step numbers, ending at the first that is not positive;
    /// or the error message (read).
    pub fn read(&mut self, line: &[u8]) -> Result<(), String> {
        let mut lloc = 1;
        let kw = match urword(line, &mut lloc) {
            Some((i, j)) => line[i - 1..j].to_ascii_uppercase(),
            None => Vec::new(),
        };
        match kw.as_slice() {
            b"ALL" => self.all = true,
            b"STEPS" => loop {
                let ival = urword_int(line, &mut lloc);
                if ival > 0 {
                    self.steps.push(ival);
                } else {
                    break;
                }
            },
            b"FREQUENCY" => self.freq = urword_int(line, &mut lloc),
            b"FIRST" => self.first = true,
            b"LAST" => self.last = true,
            _ => {
                return Err(format!(
                    "Looking for ALL, STEPS, FIRST, LAST, OR FREQUENCY. Found: {}",
                    String::from_utf8_lossy(line).trim_matches(' ')
                ));
            }
        }
        Ok(())
    }

    /// The selection as it is tested.
    pub fn selection(&self) -> Selection<'_> {
        Selection {
            all: self.all,
            first: self.first,
            last: self.last,
            freq: self.freq,
            steps: &self.steps,
        }
    }

    /// Whether any step is selected (any).
    pub fn any(&self) -> bool {
        self.all || self.first || self.last || self.freq > 0 || !self.steps.is_empty()
    }

    /// Listing lines describing the selection, steps `verb` (log).
    pub fn log(&self, verb: &str) -> Vec<String> {
        let mut lines = Vec::new();
        if self.all {
            lines.push(format!("      ALL TIME STEPS WILL BE {verb}"));
        }
        // the format writes 50 steps a record and continues with the steps
        for (k, chunk) in self.steps.chunks(50).enumerate() {
            let mut l = if k == 0 {
                format!("      THE FOLLOWING STEPS WILL BE {verb}: ")
            } else {
                String::new()
            };
            for s in chunk {
                l += &format!("{s} ");
            }
            lines.push(l);
        }
        if self.freq > 0 {
            lines.push(format!(
                "      THE FOLLOWING FREQUENCY WILL BE {verb}: {}",
                self.freq
            ));
        }
        if self.first {
            lines.push(format!("      THE FIRST TIME STEP WILL BE {verb}"));
        }
        if self.last {
            lines.push(format!("      THE LAST TIME STEP WILL BE {verb}"));
        }
        lines
    }
}

/// C entry points for TimeStepSelectModule.
pub mod ffi {
    use super::Selection;
    use crate::model::model_utilities::boundary_package::ffi::values;
    use crate::model::model_utilities::discretization_base::ffi::size;

    /// Whether time step kstp is selected; returns 1 if it is.
    ///
    /// # Safety
    /// `steps` holds `nsteps` values.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn tss_rs_is_selected(
        all: i32,
        first: i32,
        last: i32,
        freq: i32,
        nsteps: i32,
        steps: *const i32,
        kstp: i32,
        endofperiod: i32,
    ) -> i32 {
        let s = Selection {
            all: all != 0,
            first: first != 0,
            last: last != 0,
            freq,
            steps: unsafe { values(steps, size(nsteps)) },
        };
        s.is_selected(kstp, endofperiod != 0) as i32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frequency_and_listed_steps() {
        let s = Selection {
            all: false,
            first: false,
            last: true,
            freq: 3,
            steps: &[5],
        };
        let picked: Vec<i32> = (1..=7).filter(|&k| s.is_selected(k, k == 7)).collect();
        assert_eq!(picked, vec![3, 5, 6, 7]);
        let mut t = TimeStepSelect::default();
        t.read(b"steps 2 4 x 5 ").unwrap();
        t.read(b"LAST ").unwrap();
        assert_eq!(t.steps, [2, 4]);
        assert_eq!(
            t.log("PRINTED"),
            [
                "      THE FOLLOWING STEPS WILL BE PRINTED: 2 4 ",
                "      THE LAST TIME STEP WILL BE PRINTED"
            ]
        );
        assert!(t.read(b"NONE ").is_err());
        assert!(t.read(b"ALL").is_err());
    }
}
