//! Time steps selected for printing or saving (TimeStepSelect.f90).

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
    }
}
