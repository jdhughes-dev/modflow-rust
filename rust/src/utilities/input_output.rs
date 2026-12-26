//! Line parsing and writing helpers of InputOutput.f90 used by the ported
//! code, and the binary output files Rust opens and writes (the budget and
//! dependent-variable files of output control).

pub mod ffi;

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};

use crate::utilities::block_parser::Tokens;
use crate::utilities::fortran_format::{i, pg};

/// Left-justified column.
pub const TABLEFT: i32 = 0;
/// Centered column.
pub const TABCENTER: i32 = 1;
/// Right-justified column.
pub const TABRIGHT: i32 = 2;

/// Value written by `uwword`.
pub enum Word<'a> {
    Str(&'a [u8]),
    /// a string written in upper case
    UcStr(&'a [u8]),
    Int(i32),
    Real(f64),
}

/// Words of a line (ParseLine). As URWORD does, the last character of the
/// line is taken as a blank.
pub fn parse_line(line: &[u8]) -> Vec<String> {
    let n = line.len().saturating_sub(1);
    let s = String::from_utf8_lossy(&line[..n]);
    Tokens::new(&s).map(str::to_string).collect()
}

/// The next word of `line` from the 1-based column `icol`, as its 1-based
/// first and last columns, and `icol` moved past it (URWORD). The last
/// character of the line is taken as a blank; words are separated by
/// blanks, commas, and tabs, and a word in quotes keeps its blanks.
pub fn urword(line: &[u8], icol: &mut usize) -> Option<(usize, usize)> {
    let is_sep = |c: u8| c == b' ' || c == b',' || c == b'\t';
    let linlen = line.len().saturating_sub(1);
    if *icol < 1 || *icol > linlen {
        return None;
    }
    let Some(mut i) = (*icol..=linlen).find(|&k| !is_sep(line[k - 1])) else {
        *icol = linlen + 1;
        return None;
    };
    let c = line[i - 1];
    let j = if c == b'"' || c == b'\'' {
        i += 1;
        (i..=linlen).find(|&k| line[k - 1] == c)
    } else {
        (i..=linlen).find(|&k| is_sep(line[k - 1]))
    }
    .unwrap_or(linlen + 1);
    *icol = j + 1;
    if j - 1 < i {
        return None;
    }
    Some((i, j - 1))
}

/// The next word of `line` read as an integer, or 0 at the end of the line
/// or if it is not one (URWORD with an integer and no error report).
pub fn urword_int(line: &[u8], icol: &mut usize) -> i32 {
    match urword(line, icol) {
        Some((i, j)) => std::str::from_utf8(&line[i - 1..j])
            .ok()
            .and_then(|t| t.trim().parse::<i32>().ok())
            .unwrap_or(0),
        None => 0,
    }
}

/// Write `w` into `line` in a field of `ilen` characters at the 1-based
/// column `icol`, aligned by `alignment`, followed by `sep` if given, and
/// advance `icol` past the field and separator (UWWORD). Reals are written
/// with 1PGw.(w-7), with a blank before a positive value that is centered
/// or left-justified.
pub fn uwword(
    line: &mut [u8],
    icol: &mut usize,
    ilen: usize,
    w: Word,
    alignment: i32,
    sep: Option<u8>,
) {
    let mut ipad = false;
    let mut real = false;
    let mut cval: Vec<u8> = match w {
        Word::Str(c) => c.to_vec(),
        Word::UcStr(c) => c.to_ascii_uppercase(),
        Word::Int(n) => i(ilen, n as i64).into_bytes(),
        Word::Real(r) => {
            real = true;
            ipad = r >= 0.0;
            pg(ilen, ilen - 7, r).into_bytes()
        }
    };
    cval.resize(ilen, b' ');

    // left-justify, without trailing blanks
    let start = cval.iter().position(|&c| c != b' ').unwrap_or(cval.len());
    let mut t: Vec<u8> = cval[start..].to_vec();
    while t.last() == Some(&b' ') {
        t.pop();
    }

    let mut out: Vec<u8> = if alignment == TABCENTER {
        if real {
            if ipad { [b" ", &t[..]].concat() } else { t }
        } else {
            let ispace = (ilen - t.len()) / 2;
            [vec![b' '; ispace], t].concat()
        }
    } else if alignment == TABLEFT {
        if ipad { [b" ", &t[..]].concat() } else { t }
    } else {
        let mut r = vec![b' '; ilen - t.len()];
        r.extend_from_slice(&t);
        r
    };
    out.resize(ilen, b' ');
    if matches!(w, Word::UcStr(_)) {
        out.make_ascii_uppercase();
    }

    put(line, *icol, &out);
    *icol += ilen;
    if let Some(s) = sep {
        put(line, *icol, &[s, b' ']);
        *icol += 1;
    }
}

/// Copy `s` into `line` at the 1-based column `icol`, within the line.
fn put(line: &mut [u8], icol: usize, s: &[u8]) {
    for (k, &c) in s.iter().enumerate() {
        if let Some(b) = line.get_mut(icol - 1 + k) {
            *b = c;
        }
    }
}

/// The binary output files Rust holds, by the Fortran unit number they
/// were given, each with its path. The Fortran keeps the unit number (so it
/// gives it to no other file) and passes it to the record writers.
#[derive(Default)]
pub struct BinaryUnits {
    files: HashMap<i32, (String, BufWriter<File>)>,
}

impl BinaryUnits {
    /// Create (or empty) the file at `path` for unit `unit`, as an
    /// unformatted stream file opened with status REPLACE.
    pub fn open(&mut self, unit: i32, path: &str) -> io::Result<()> {
        let file = File::create(path)?;
        self.files
            .insert(unit, (path.to_string(), BufWriter::new(file)));
        Ok(())
    }

    /// Whether Rust holds unit `unit`.
    pub fn is_open(&self, unit: i32) -> bool {
        self.files.contains_key(&unit)
    }

    /// The unit of the file at `path`, if Rust holds it.
    pub fn unit_of(&self, path: &str) -> Option<i32> {
        self.files
            .iter()
            .find(|(_, (p, _))| p == path)
            .map(|(u, _)| *u)
    }

    /// The writer of unit `unit`.
    pub fn out(&mut self, unit: i32) -> Option<&mut BufWriter<File>> {
        self.files.get_mut(&unit).map(|(_, w)| w)
    }

    /// Flush and close the file of `unit`; nothing when Rust does not hold it.
    pub fn close(&mut self, unit: i32) -> io::Result<()> {
        match self.files.remove(&unit) {
            Some((_, mut w)) => w.flush(),
            None => Ok(()),
        }
    }

    /// Flush and close every file (sim_closefiles).
    pub fn close_all(&mut self) -> io::Result<()> {
        let mut result = Ok(());
        for (_, (_, mut w)) in self.files.drain() {
            if let Err(e) = w.flush() {
                result = Err(e);
            }
        }
        result
    }
}

fn put_i32(w: &mut impl Write, v: i32) -> io::Result<()> {
    w.write_all(&v.to_ne_bytes())
}

fn put_f64(w: &mut impl Write, v: f64) -> io::Result<()> {
    w.write_all(&v.to_ne_bytes())
}

fn put_f64s(w: &mut impl Write, v: &[f64]) -> io::Result<()> {
    for &x in v {
        put_f64(w, x)?;
    }
    Ok(())
}

/// The header of a budget record (`kstp`, `kper`, the text, the grid
/// dimensions with `-nlay`) and its method line (`imeth`, `delt`,
/// `pertim`, `totim`).
#[allow(clippy::too_many_arguments)]
fn budget_header(
    w: &mut impl Write,
    kstp: i32,
    kper: i32,
    text: &[u8],
    dims: [i32; 3],
    imeth: i32,
    times: [f64; 3],
) -> io::Result<()> {
    put_i32(w, kstp)?;
    put_i32(w, kper)?;
    w.write_all(text)?;
    put_i32(w, dims[0])?;
    put_i32(w, dims[1])?;
    put_i32(w, -dims[2])?;
    put_i32(w, imeth)?;
    put_f64s(w, &times)
}

/// A layer of a dependent-variable file (ulasav): the header, with the
/// times and the layer, and the `ncol * nrow` values.
#[allow(clippy::too_many_arguments)]
pub fn write_ulasav(
    w: &mut impl Write,
    buf: &[f64],
    text: &[u8],
    kstp: i32,
    kper: i32,
    pertim: f64,
    totim: f64,
    ncol: i32,
    nrow: i32,
    ilay: i32,
) -> io::Result<()> {
    put_i32(w, kstp)?;
    put_i32(w, kper)?;
    put_f64(w, pertim)?;
    put_f64(w, totim)?;
    w.write_all(text)?;
    put_i32(w, ncol)?;
    put_i32(w, nrow)?;
    put_i32(w, ilay)?;
    put_f64s(w, buf)?;
    w.flush()
}

/// A full-grid budget record (ubdsv1, method 1): the header and the
/// values.
pub fn write_ubdsv1(
    w: &mut impl Write,
    kstp: i32,
    kper: i32,
    text: &[u8],
    dims: [i32; 3],
    times: [f64; 3],
    buff: &[f64],
) -> io::Result<()> {
    budget_header(w, kstp, kper, text, dims, 1, times)?;
    put_f64s(w, buff)?;
    w.flush()
}

/// The header of a list budget record between two models' packages
/// (ubdsv06, method 6): the names, the auxiliary names after the count of
/// the flow and auxiliary values, and the number of entries.
#[allow(clippy::too_many_arguments)]
pub fn write_ubdsv06(
    w: &mut impl Write,
    kstp: i32,
    kper: i32,
    text: &[u8],
    names: [&[u8]; 4],
    auxtxt: &[u8],
    naux: i32,
    dims: [i32; 3],
    nlist: i32,
    times: [f64; 3],
) -> io::Result<()> {
    budget_header(w, kstp, kper, text, dims, 6, times)?;
    for name in names {
        w.write_all(name)?;
    }
    put_i32(w, naux + 1)?;
    w.write_all(auxtxt)?;
    put_i32(w, nlist)
}

/// The header of a list budget record (UBDSV4, method 5): the auxiliary
/// names after the count of the flow and auxiliary values, and the number
/// of entries.
#[allow(clippy::too_many_arguments)]
pub fn write_ubdsv4(
    w: &mut impl Write,
    kstp: i32,
    kper: i32,
    text: &[u8],
    auxtxt: &[u8],
    naux: i32,
    dims: [i32; 3],
    nlist: i32,
    times: [f64; 3],
) -> io::Result<()> {
    budget_header(w, kstp, kper, text, dims, 5, times)?;
    put_i32(w, naux + 1)?;
    w.write_all(auxtxt)?;
    put_i32(w, nlist)
}

/// An entry of a list budget record (UBDSVB, ubdsvc, ubdsvd): its cell
/// numbers, flow, and auxiliary values.
pub fn write_list_entry(w: &mut impl Write, ids: &[i32], q: f64, aux: &[f64]) -> io::Result<()> {
    for &id in ids {
        put_i32(w, id)?;
    }
    put_f64(w, q)?;
    put_f64s(w, aux)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_records_follow_the_fortran_stream() {
        let mut w = Vec::new();
        write_ubdsv1(
            &mut w,
            2,
            3,
            b"FLOW-JA-FACE    ",
            [5, 1, 1],
            [1.0, 2.0, 3.0],
            &[4.0, 5.0],
        )
        .unwrap();
        // header (2 + 16 + 3 values), method line (4 + 3 * 8), values
        assert_eq!(w.len(), 8 + 16 + 12 + 4 + 24 + 16);
        assert_eq!(&w[8..24], b"FLOW-JA-FACE    ");
        assert_eq!(i32::from_ne_bytes(w[32..36].try_into().unwrap()), -1);
        assert_eq!(i32::from_ne_bytes(w[36..40].try_into().unwrap()), 1);
        let mut w = Vec::new();
        let name = [b'M'; 16];
        write_ubdsv06(
            &mut w,
            1,
            1,
            b"WEL             ",
            [&name, &name, &name, &name],
            b"AUX1            ",
            1,
            [5, 1, 1],
            2,
            [1.0, 1.0, 1.0],
        )
        .unwrap();
        assert_eq!(w.len(), 36 + 28 + 64 + 4 + 16 + 4);
        assert_eq!(i32::from_ne_bytes(w[128..132].try_into().unwrap()), 2);
        let mut w = Vec::new();
        write_list_entry(&mut w, &[3, 4], 1.5, &[2.5]).unwrap();
        assert_eq!(w.len(), 8 + 16);
    }

    #[test]
    fn units_hold_their_files() {
        let dir = std::env::temp_dir().join(format!("mf6-units-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("m.hds");
        let path = path.to_str().unwrap();
        let mut units = BinaryUnits::default();
        units.open(1001, path).unwrap();
        assert!(units.is_open(1001));
        assert_eq!(units.unit_of(path), Some(1001));
        let w = units.out(1001).unwrap();
        write_ulasav(w, &[1.0, 2.0], b"HEAD            ", 1, 1, 1.0, 1.0, 2, 1, 1).unwrap();
        units.close_all().unwrap();
        assert!(!units.is_open(1001));
        assert_eq!(std::fs::read(path).unwrap().len(), 8 + 16 + 16 + 12 + 16);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    fn word(w: Word, ilen: usize, alignment: i32) -> String {
        let mut line = vec![b' '; 20];
        let mut icol = 1;
        uwword(&mut line, &mut icol, ilen, w, alignment, Some(b'|'));
        assert_eq!(icol, ilen + 2);
        String::from_utf8(line[..ilen + 1].to_vec()).unwrap()
    }

    #[test]
    fn words() {
        assert_eq!(word(Word::Str(b"ab"), 6, TABCENTER), "  ab  |");
        assert_eq!(word(Word::UcStr(b"ab"), 6, TABRIGHT), "    AB|");
        assert_eq!(word(Word::Int(42), 6, TABLEFT), "42    |");
        assert_eq!(word(Word::Real(1.5), 15, TABCENTER), " 1.5000000     |");
        assert_eq!(word(Word::Real(-1.5), 15, TABRIGHT), "     -1.5000000|");
        assert_eq!(parse_line(b"rate 'a b',c "), ["rate", "a b", "c"]);
        assert_eq!(parse_line(b"rate"), ["rat"]);
        let line = b" print 'a b' 7x,";
        let mut icol = 1;
        assert_eq!(urword(line, &mut icol), Some((2, 6)));
        assert_eq!(urword(line, &mut icol), Some((9, 11)));
        assert_eq!(urword_int(line, &mut icol), 0);
        assert_eq!(urword(line, &mut icol), None);
    }
}
