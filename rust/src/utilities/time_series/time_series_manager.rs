//! The time-series files and series names of a package, and the values and
//! listing lines of its time-series links (TimeSeriesManager.f90).
//!
//! The links themselves, which point into package arrays, stay in Fortran.

pub mod ffi;

use std::collections::HashMap;

use crate::utilities::fortran_format::g;

/// Text without trailing blanks, as Fortran compares and trims it.
fn trim_end(s: &[u8]) -> &[u8] {
    let mut n = s.len();
    while n > 0 && s[n - 1] == b' ' {
        n -= 1;
    }
    &s[..n]
}

/// The time-series files of a package and the index of each series name.
#[derive(Default)]
pub struct TsManager {
    pub files: Vec<Vec<u8>>,
    /// series index (1-based) of each name; a later series of the same name
    /// replaces an earlier one
    pub index: HashMap<Vec<u8>, i32>,
}

impl TsManager {
    /// Add a file name; false if it was already added (add_tsfile).
    pub fn add_file(&mut self, fname: &[u8]) -> bool {
        let f = trim_end(fname);
        for prev in &self.files {
            if prev.as_slice() == f {
                return false;
            }
        }
        self.files.push(f.to_vec());
        true
    }

    /// Add series `k` (1-based) under `name` (HashBndTimeSeries).
    pub fn add_series(&mut self, name: &[u8], k: i32) {
        self.index.insert(trim_end(name).to_vec(), k);
    }

    /// The index of the series `name`, or 0 (get_time_series).
    pub fn get_series(&self, name: &[u8]) -> i32 {
        self.index.get(trim_end(name)).copied().unwrap_or(0)
    }
}

/// The value of a boundary link listed and the value it stores: the series
/// value times the multiplier, if any, and the stored value then times the
/// cell area, if converting a flux to a flow (tsmgr_ad).
pub fn link_value(value: f64, rmult: Option<f64>, area: Option<f64>) -> (f64, f64) {
    let mut v = value;
    if let Some(m) = rmult {
        v *= m;
    }
    let listed = v;
    if let Some(a) = area {
        v *= a;
    }
    (listed, v)
}

/// The listing line of a link's value (formats 10, 15, 20, and 25 of
/// tsmgr_ad).
pub fn link_line(
    pkg: &[u8],
    irow: i32,
    jcol: i32,
    text: &[u8],
    tsname: &[u8],
    value: f64,
    bndname: &[u8],
) -> Vec<u8> {
    let mut s = Vec::new();
    s.push(b'"');
    s.extend_from_slice(trim_end(pkg));
    s.push(b'"');
    s.extend_from_slice(format!(" package: Boundary {irow}, ").as_bytes());
    let text = trim_end(text);
    if text.is_empty() {
        s.extend_from_slice(format!("entry {jcol}").as_bytes());
    } else {
        s.extend_from_slice(text);
    }
    s.extend_from_slice(b" value from time series \"");
    s.extend_from_slice(trim_end(tsname));
    s.extend_from_slice(b"\" = ");
    s.extend_from_slice(g(12, 5, None, value).as_bytes());
    let bndname = trim_end(bndname);
    if !bndname.is_empty() {
        s.extend_from_slice(b" (");
        s.extend_from_slice(bndname);
        s.push(b')');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn files_and_names() {
        let mut m = TsManager::default();
        assert!(m.add_file(b"a.ts  "));
        assert!(!m.add_file(b"a.ts"));
        assert!(m.add_file(b"A.ts"));
        m.add_series(b"RATE  ", 1);
        m.add_series(b"HEAD", 2);
        m.add_series(b"RATE", 3);
        assert_eq!(m.get_series(b"RATE    "), 3);
        assert_eq!(m.get_series(b"rate"), 0);
    }

    #[test]
    fn lines_and_values() {
        assert_eq!(link_value(2.0, Some(0.5), Some(10.0)), (1.0, 10.0));
        assert_eq!(link_value(2.0, None, None), (2.0, 2.0));
        assert_eq!(
            String::from_utf8(link_line(b"WEL-1 ", 3, 1, b"", b"Q ", -1.5, b"")).unwrap(),
            "\"WEL-1\" package: Boundary 3, entry 1 value from time series \"Q\" =  -1.5000    "
        );
        assert_eq!(
            String::from_utf8(link_line(b"CHD", 2, 1, b"HEAD", b"H", 10.0, b"west")).unwrap(),
            "\"CHD\" package: Boundary 2, HEAD value from time series \"H\" =   10.000     (west)"
        );
    }
}
