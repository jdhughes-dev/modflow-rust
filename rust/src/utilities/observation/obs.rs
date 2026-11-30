//! Observations of a package and their output files (Obs.f90).

pub mod ffi;

use super::obs_output::{ObsOutput, contains_file, trim_end};
use super::obs_utility::{fmtd_time, fmtd_value, push_unfmtd};

/// Text written without ending the line.
pub const REC_TEXT: i32 = 0;
/// Text written as a line, which is then flushed.
pub const REC_LINE: i32 = 1;
/// Bytes written to a binary (stream) file.
pub const REC_BYTES: i32 = 2;

/// A record to write: output unit, kind (`REC_*`), and contents.
pub type Record = (i32, i32, Vec<u8>);

/// Length of an observation name in a binary file header.
pub const LENOBSNAME: usize = 40;

/// The observations of a package and the files they are written to.
pub struct Obs {
    /// digits written to CSV files, or 0 for G0
    pub idigits: i32,
    /// 1 for single and 2 for double precision binary files
    pub iprecision: i32,
    pub outputs: Vec<ObsOutput>,
    /// output file (0-based) of each observation
    pub obs_output: Vec<usize>,
    /// name of each observation, as given
    pub names: Vec<Vec<u8>>,
}

impl Default for Obs {
    fn default() -> Self {
        Obs {
            idigits: 0,
            iprecision: 2,
            outputs: Vec::new(),
            obs_output: Vec::new(),
            names: Vec::new(),
        }
    }
}

/// The DIGITS option: 0 for G0, a value from 2 to 16 (smaller values are
/// raised to 2 and larger ones lowered to 16), or None if it is negative
/// (read_obs_options).
pub fn digits_option(localdigits: i32) -> Option<i32> {
    match localdigits {
        0 => Some(0),
        d if d < 1 => None,
        d => Some(d.clamp(2, 16)),
    }
}

/// The value of an observation after `simval` is saved: added to it if the
/// observation is cumulative and `simval` is not `dnodata`, and replacing it
/// otherwise (SaveOneSimval).
pub fn save_simval(cumulative: bool, current: f64, simval: f64, dnodata: f64) -> f64 {
    if cumulative && simval != dnodata {
        current + simval
    } else {
        simval
    }
}

impl Obs {
    /// Whether `fname` is already an output file (ContainsFile).
    pub fn contains_file(&self, fname: &[u8]) -> bool {
        contains_file(&self.outputs, fname)
    }

    /// Add an output file and return its index, 0-based (Add).
    pub fn add_output(&mut self, fname: &[u8], nunit: i32, formatted: bool) -> usize {
        self.outputs.push(ObsOutput::new(fname, nunit, formatted));
        self.outputs.len() - 1
    }

    /// Add an observation written to output file `ioutput` (0-based).
    pub fn add_obs(&mut self, ioutput: usize, name: &[u8]) {
        self.outputs[ioutput].nobs += 1;
        self.obs_output.push(ioutput);
        self.names.push(name.to_vec());
    }

    /// The header of each output file: the column names of a CSV file, and
    /// the precision, name length, and names of a binary file
    /// (build_headers).
    pub fn headers(&self, out: &mut Vec<Record>) {
        let mut idx = 0;
        for o in &self.outputs {
            let names = &self.names[idx..idx + o.nobs];
            idx += o.nobs;
            if o.formatted {
                let mut line = b"time".to_vec();
                for n in names {
                    line.push(b',');
                    line.extend_from_slice(trim_end(n));
                }
                // the line is ended only after the last name
                let kind = if o.nobs > 0 { REC_LINE } else { REC_TEXT };
                out.push((o.nunit, kind, line));
            } else {
                let mut b = Vec::new();
                match self.iprecision {
                    1 => b.extend_from_slice(b"cont single"),
                    2 => b.extend_from_slice(b"cont double"),
                    _ => {}
                }
                b.extend_from_slice(format!("{LENOBSNAME:>4}").as_bytes());
                // blanks to fill the first 100 characters
                b.extend_from_slice(&[b' '; 85]);
                b.extend_from_slice(&(o.nobs as i32).to_ne_bytes());
                for n in names {
                    let mut name = [b' '; LENOBSNAME];
                    let k = n.len().min(LENOBSNAME);
                    name[..k].copy_from_slice(&n[..k]);
                    b.extend_from_slice(&name);
                }
                out.push((o.nunit, REC_BYTES, b));
            }
        }
    }

    /// Start a new line in each output file (obs_bd_clear).
    pub fn bd_clear(&mut self) {
        for o in &mut self.outputs {
            o.empty_line = true;
        }
    }

    /// The values of the observations at time `totim`, each preceded in its
    /// file by the time if it is the first value of the line, and the end of
    /// the line of each CSV file (write_obs_simvals, WriteAllObsLineReturns).
    pub fn ot(&mut self, values: &[f64], totim: f64, out: &mut Vec<Record>) {
        let mut bufs: Vec<Vec<u8>> = vec![Vec::new(); self.outputs.len()];
        for (&io, &value) in self.obs_output.iter().zip(values) {
            let o = &mut self.outputs[io];
            let buf = &mut bufs[io];
            let first = o.empty_line;
            o.empty_line = false;
            if o.formatted {
                if first {
                    buf.extend_from_slice(fmtd_time(totim).as_bytes());
                }
                buf.push(b',');
                buf.extend_from_slice(fmtd_value(self.idigits, value).as_bytes());
            } else {
                if first {
                    push_unfmtd(buf, self.iprecision, totim);
                }
                push_unfmtd(buf, self.iprecision, value);
            }
        }
        for (o, buf) in self.outputs.iter().zip(bufs) {
            if o.formatted {
                out.push((o.nunit, REC_LINE, buf));
            } else if !buf.is_empty() {
                out.push((o.nunit, REC_BYTES, buf));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csv_and_binary_output() {
        let mut obs = Obs {
            idigits: 4,
            ..Obs::default()
        };
        assert!(!obs.contains_file(b"a.csv"));
        let a = obs.add_output(b"a.csv  ", 30, true);
        let b = obs.add_output(b"b.bin", 31, false);
        let c = obs.add_output(b"c.csv", 32, true);
        assert!(obs.contains_file(b"A.CSV "));
        obs.add_obs(a, b"H1   ");
        obs.add_obs(a, b"H2");
        obs.add_obs(b, b"Q1");
        let mut out = Vec::new();
        obs.headers(&mut out);
        assert_eq!(out[0], (30, REC_LINE, b"time,H1,H2".to_vec()));
        assert_eq!(out[1].2.len(), 11 + 4 + 85 + 4 + 40);
        assert_eq!(out[2], (32, REC_TEXT, b"time".to_vec()));
        let _ = c;
        out.clear();
        obs.ot(&[1.5, -0.25, 2.0], 10.0, &mut out);
        assert_eq!(
            out[0],
            (30, REC_LINE, b"10.00000000000,1.500,-0.2500".to_vec())
        );
        assert_eq!(out[1].2.len(), 16);
        assert_eq!(out[2], (32, REC_LINE, Vec::new()));
        out.clear();
        obs.ot(&[1.0, 1.0, 1.0], 11.0, &mut out);
        assert_eq!(out[0].2, b",1.000,1.000");
        assert_eq!(out[1].2.len(), 8);
        assert_eq!(digits_option(1), Some(2));
        assert_eq!(digits_option(20), Some(16));
        assert_eq!(digits_option(-1), None);
        assert_eq!(save_simval(true, 1.0, 2.0, 3e30), 3.0);
        assert_eq!(save_simval(true, 1.0, 3e30, 3e30), 3e30);
    }
}
