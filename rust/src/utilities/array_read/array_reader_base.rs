//! Array input: CONSTANT, INTERNAL, and OPEN/CLOSE control records.

use std::fs;

use crate::utilities::block_parser::{LineReader, Tokens, parse_double, parse_int};
use crate::utilities::idm::error::Result;

/// Value type read by list-directed input.
pub trait Element: Copy + Default {
    const BYTES: usize;
    fn parse(tok: &str) -> Option<Self>;
    fn from_le(b: &[u8]) -> Self;
    fn scale(self, factor: Self) -> Self;
    fn is_zero(self) -> bool;
}

impl Element for f64 {
    const BYTES: usize = 8;
    fn parse(tok: &str) -> Option<f64> {
        parse_double(tok)
    }
    fn from_le(b: &[u8]) -> f64 {
        f64::from_le_bytes(b.try_into().unwrap())
    }
    fn scale(self, factor: f64) -> f64 {
        // no-data values are not scaled
        if self == crate::utilities::constants::DNODATA {
            self
        } else {
            self * factor
        }
    }
    fn is_zero(self) -> bool {
        self == 0.0
    }
}

impl Element for i32 {
    const BYTES: usize = 4;
    fn parse(tok: &str) -> Option<i32> {
        parse_int(tok)
    }
    fn from_le(b: &[u8]) -> i32 {
        i32::from_le_bytes(b.try_into().unwrap())
    }
    fn scale(self, factor: i32) -> i32 {
        self * factor
    }
    fn is_zero(self) -> bool {
        self == 0
    }
}

/// Length of the header on a binary array file.
const BINARY_HEADER: usize = 52;

/// Read an array preceded by its control record.
///
/// `rowlen` is the row length when each row is a separate record (2D
/// input); otherwise the values are read as one record.
pub fn read_array<T: Element>(
    rd: &mut LineReader,
    n: usize,
    rowlen: Option<usize>,
) -> Result<Vec<T>> {
    let line = rd
        .next_line()
        .ok_or_else(|| rd.error("expected array control record"))?;
    let mut tok = Tokens::new(&line);
    let ctrl = tok.next_upper();
    let mut data = vec![T::default(); n];
    match ctrl.as_str() {
        "CONSTANT" => {
            let s = tok.next().unwrap_or("");
            let v = T::parse(s).ok_or_else(|| rd.error(format!("invalid constant '{s}'")))?;
            data.iter_mut().for_each(|x| *x = v);
            return Ok(data);
        }
        "INTERNAL" => {
            let factor = read_options::<T>(rd, &mut tok)?;
            read_records(rd, &mut data, rowlen)?;
            apply_factor(&mut data, factor);
        }
        "OPEN/CLOSE" => {
            let fname = tok
                .next()
                .ok_or_else(|| rd.error("expected file name"))?
                .to_string();
            rd.nopened += 1;
            let mut binary = false;
            let mut factor = None;
            while let Some(t) = tok.next() {
                match t.to_ascii_uppercase().as_str() {
                    "FACTOR" => factor = tok.next().and_then(T::parse),
                    "IPRN" => {
                        tok.next();
                    }
                    "(BINARY)" => binary = true,
                    _ => {}
                }
            }
            if binary {
                let path = rd.resolve(&fname);
                let bytes = fs::read(&path)
                    .map_err(|e| crate::utilities::idm::error::Error::io(&path, e))?;
                let need = BINARY_HEADER + n * T::BYTES;
                if bytes.len() < need {
                    return Err(rd.error(format!(
                        "{fname}: expected {need} bytes, found {}",
                        bytes.len()
                    )));
                }
                for (i, x) in data.iter_mut().enumerate() {
                    let o = BINARY_HEADER + i * T::BYTES;
                    *x = T::from_le(&bytes[o..o + T::BYTES]);
                }
            } else {
                let mut sub = LineReader::open(&rd.resolve(&fname), &rd.base_dir)?;
                read_records(&mut sub, &mut data, rowlen)?;
            }
            if let Some(f) = factor {
                apply_factor(&mut data, Some(f));
            }
        }
        _ => return Err(rd.error(format!("invalid array control record '{ctrl}'"))),
    }
    Ok(data)
}

/// Read FACTOR and IPRN from an INTERNAL control record.
fn read_options<T: Element>(rd: &LineReader, tok: &mut Tokens) -> Result<Option<T>> {
    let mut factor = None;
    while let Some(t) = tok.next() {
        match t.to_ascii_uppercase().as_str() {
            "FACTOR" => {
                let s = tok.next().unwrap_or("");
                factor =
                    Some(T::parse(s).ok_or_else(|| rd.error(format!("invalid factor '{s}'")))?);
            }
            "IPRN" => {
                tok.next();
            }
            _ => {}
        }
    }
    Ok(factor)
}

fn apply_factor<T: Element>(data: &mut [T], factor: Option<T>) {
    if let Some(f) = factor
        && !f.is_zero()
    {
        data.iter_mut().for_each(|x| *x = x.scale(f));
    }
}

/// Read values as one record, or one record per row.
fn read_records<T: Element>(
    rd: &mut LineReader,
    data: &mut [T],
    rowlen: Option<usize>,
) -> Result<()> {
    match rowlen {
        Some(m) if m > 0 => {
            for row in data.chunks_mut(m) {
                read_record(rd, row)?;
            }
            Ok(())
        }
        _ => read_record(rd, data),
    }
}

/// Fortran list-directed read of one record: values may span lines, r*v
/// repeats a value, and / ends the record early. The rest of the last line
/// is discarded.
fn read_record<T: Element>(rd: &mut LineReader, data: &mut [T]) -> Result<()> {
    let n = data.len();
    let mut i = 0;
    while i < n {
        let line = rd
            .next_raw()
            .ok_or_else(|| rd.error(format!("end of file reading {n} values")))?;
        let mut tok = Tokens::new(&line);
        while i < n {
            let Some(t) = tok.next() else { break };
            if t.starts_with('/') {
                return Ok(());
            }
            let (count, v) = match t.split_once('*') {
                Some((r, v)) => {
                    let r = r
                        .parse::<usize>()
                        .map_err(|_| rd.error(format!("invalid repeat '{t}'")))?;
                    (r, v)
                }
                None => (1, t),
            };
            let value = if v.is_empty() {
                None
            } else {
                Some(T::parse(v).ok_or_else(|| rd.error(format!("invalid value '{v}'")))?)
            };
            for _ in 0..count.min(n - i) {
                if let Some(x) = value {
                    data[i] = x;
                }
                i += 1;
            }
        }
    }
    Ok(())
}
