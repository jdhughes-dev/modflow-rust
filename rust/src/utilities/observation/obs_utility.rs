//! Observation values as they are written to output files (ObsUtility.f90).

use crate::utilities::fortran_format::{g, g0};

/// A simulated value in a CSV file: G0, or G(d+8).dE3 with `idigits`
/// digits, without blanks.
pub fn fmtd_value(idigits: i32, value: f64) -> String {
    let s = if idigits == 0 {
        g0(value)
    } else {
        let d = idigits as usize;
        g(d + 8, d, Some(3), value)
    };
    s.trim_matches(' ').to_string()
}

/// The time at the start of a CSV line: G20.13 without blanks.
pub fn fmtd_time(totim: f64) -> String {
    g(20, 13, None, totim).trim_matches(' ').to_string()
}

/// Append `value` to a binary file record, in single precision if `iprec`
/// is 1 and in double precision if it is 2.
pub fn push_unfmtd(buf: &mut Vec<u8>, iprec: i32, value: f64) {
    match iprec {
        1 => buf.extend_from_slice(&(value as f32).to_ne_bytes()),
        2 => buf.extend_from_slice(&value.to_ne_bytes()),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_and_times() {
        assert_eq!(fmtd_value(0, 1.0), "1.0000000000000000");
        assert_eq!(fmtd_value(6, 9.9999995), "10.0000");
        assert_eq!(fmtd_value(6, 3e30), "0.300000E+031");
        assert_eq!(fmtd_value(6, 0.0), "0.00000");
        assert_eq!(fmtd_time(1.0), "1.000000000000");
        assert_eq!(fmtd_time(3e30), "0.3000000000000E+31");
        assert_eq!(fmtd_time(0.099999996), "0.9999999600000E-01");
        assert_eq!(fmtd_value(4, f64::NAN), "NaN");
        assert_eq!(fmtd_value(0, f64::NEG_INFINITY), "-Inf");
    }
}
