//! An observation output file (ObsOutput.f90, ObsOutputList.f90).

/// An observation output file and the state of its line for the step.
pub struct ObsOutput {
    /// file name as given, without trailing blanks
    pub filename: Vec<u8>,
    pub nunit: i32,
    pub formatted: bool,
    /// whether nothing has been written for the step, so the time comes
    /// next
    pub empty_line: bool,
    pub nobs: usize,
}

impl ObsOutput {
    pub fn new(filename: &[u8], nunit: i32, formatted: bool) -> Self {
        ObsOutput {
            filename: trim_end(filename).to_vec(),
            nunit,
            formatted,
            empty_line: true,
            nobs: 0,
        }
    }
}

/// Whether `fname` names a file in `outputs`, ignoring case and trailing
/// blanks (ContainsFile).
pub fn contains_file(outputs: &[ObsOutput], fname: &[u8]) -> bool {
    let fname = trim_end(fname);
    outputs
        .iter()
        .any(|o| o.filename.eq_ignore_ascii_case(fname))
}

/// `s` without trailing blanks.
pub fn trim_end(s: &[u8]) -> &[u8] {
    let n = s.iter().rposition(|&c| c != b' ').map_or(0, |i| i + 1);
    &s[..n]
}
