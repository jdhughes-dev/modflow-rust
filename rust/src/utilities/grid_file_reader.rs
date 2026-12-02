//! The header and index of a binary grid file (GridFileReader.f90).
//!
//! The header names each variable with its type and shape; the index holds
//! where its values start. The values themselves are read by the Fortran.

pub mod ffi;

use crate::utilities::binary_file_reader::Unit;
use crate::utilities::input_output::urword;

/// Integer variable type.
pub const TYP_INT: i32 = 1;
/// Double precision variable type.
pub const TYP_DBL: i32 = 2;
/// Character variable type.
pub const TYP_CHR: i32 = 3;

/// Length of a header meta line.
const LENHDR: usize = 50;
/// Length of a variable name and of a type name.
const LENNAME: usize = 10;

/// Converts the integer word of `line` (`n` bytes) at the 1-based column
/// `icol`, advancing `icol` past it, and reports a bad integer (URWORD).
pub type IntWordFn = extern "C" fn(line: *const u8, n: i32, icol: *mut i32) -> i32;

/// Why a header could not be read.
#[derive(Debug, PartialEq)]
pub enum HeaderError {
    /// the file does not begin with GRID; the word found instead
    NotGrid(Vec<u8>),
}

/// The header of a binary grid file and the index of its variables.
#[derive(Default)]
pub struct GridFileReader {
    /// DIS, DISV, DISU, etc.
    pub grid_type: [u8; LENNAME],
    pub version: i32,
    pub ntxt: i32,
    pub lentxt: i32,
    pub names: Vec<[u8; LENNAME]>,
    pub ndims: Vec<i32>,
    pub typs: Vec<i32>,
    /// start (1-based) of each variable's shape in `shp`, 0 for none
    pub shp_start: Vec<i32>,
    /// position (1-based) of each variable's values
    pub pos: Vec<i64>,
    /// the shapes of the variables, one after another
    pub shp: Vec<i32>,
}

/// The next word of `line` in upper case, padded or cut to `LENNAME`
/// characters; a blank if there is none (URWORD with ncode 1).
fn word(line: &mut [u8], icol: &mut usize) -> [u8; LENNAME] {
    let mut w = [b' '; LENNAME];
    if let Some((i, j)) = urword(line, icol) {
        line[i - 1..j].make_ascii_uppercase();
        let n = (j + 1 - i).min(LENNAME);
        w[..n].copy_from_slice(&line[i - 1..i - 1 + n]);
    }
    w
}

/// `s` without trailing blanks.
pub fn trimmed(s: &[u8]) -> &[u8] {
    let n = s.iter().rposition(|&c| c != b' ').map_or(0, |k| k + 1);
    &s[..n]
}

impl GridFileReader {
    /// Read the four meta lines and the variable lines, index the
    /// variables, and rewind (read_header).
    pub fn read_header(&mut self, u: &mut Unit, int_word: IntWordFn) -> Result<(), HeaderError> {
        let int = |line: &[u8], icol: &mut usize| {
            let mut c = *icol as i32;
            let v = int_word(line.as_ptr(), line.len() as i32, &mut c);
            *icol = c as usize;
            v
        };

        // grid type
        let mut line = [b' '; LENHDR];
        u.read_all(&mut line);
        let mut icol = 1;
        match urword(&line, &mut icol) {
            Some((i, j)) => {
                line[i - 1..j].make_ascii_uppercase();
                if trimmed(&line[i - 1..j]) != b"GRID" {
                    return Err(HeaderError::NotGrid(line[i - 1..j].to_vec()));
                }
            }
            None => return Err(HeaderError::NotGrid(vec![b' '])),
        }
        self.grid_type = word(&mut line, &mut icol);

        // version, ntxt, and lentxt
        let mut meta = [0; 3];
        for v in meta.iter_mut() {
            let mut line = [b' '; LENHDR];
            u.read_all(&mut line);
            let mut icol = 1;
            urword(&line, &mut icol);
            *v = int(&line, &mut icol);
        }
        self.version = meta[0];
        self.ntxt = meta[1];
        self.lentxt = meta[2];

        // variables
        let ntxt = self.ntxt.max(0) as usize;
        let lentxt = self.lentxt.max(0) as usize;
        let mut body = vec![b' '; ntxt * lentxt];
        u.read_all(&mut body);
        let mut pos = u.pos();
        self.names = Vec::with_capacity(ntxt);
        self.ndims = Vec::with_capacity(ntxt);
        self.typs = Vec::with_capacity(ntxt);
        self.shp_start = Vec::with_capacity(ntxt);
        self.pos = Vec::with_capacity(ntxt);
        self.shp.clear();
        for ivar in 0..ntxt {
            let line = &mut body[ivar * lentxt..(ivar + 1) * lentxt];
            let mut icol = 1;
            self.names.push(word(line, &mut icol));
            let dtype = word(line, &mut icol);
            let (typ, nbytes) = match trimmed(&dtype) {
                b"INTEGER" => (TYP_INT, 4),
                b"DOUBLE" => (TYP_DBL, 8),
                b"CHARACTER" => (TYP_CHR, 1),
                _ => (0, 0),
            };
            self.typs.push(typ);
            urword(line, &mut icol);
            let ndim = int(line, &mut icol);
            self.ndims.push(ndim);
            let mut start = 0;
            if ndim > 0 {
                start = self.shp.len() as i32 + 1;
                for _ in 0..ndim {
                    let v = int(line, &mut icol);
                    self.shp.push(v);
                }
            }
            self.shp_start.push(start);
            self.pos.push(pos);
            let mut nvals: i64 = 1;
            if ndim > 0 {
                let s = start as usize - 1;
                for &d in &self.shp[s..s + ndim as usize] {
                    nvals *= d as i64;
                }
            }
            pos += nvals * nbytes;
        }
        u.rewind();
        Ok(())
    }

    /// The 1-based index of variable `name`, or 0; the last variable of
    /// that name if there are several (the hash table get).
    pub fn lookup(&self, name: &[u8]) -> i32 {
        let name = trimmed(name);
        self.names
            .iter()
            .rposition(|n| trimmed(n) == name)
            .map_or(0, |k| k as i32 + 1)
    }

    /// The number of values of the 1-based variable `ivar`: its first
    /// dimension, or 0 for a scalar.
    pub fn nvals(&self, ivar: usize) -> i32 {
        let s = self.shp_start[ivar - 1];
        if s > 0 { self.shp[s as usize - 1] } else { 0 }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utilities::binary_file_reader::tests::{Mem, put_i32, unit};

    extern "C" fn int_word(line: *const u8, n: i32, icol: *mut i32) -> i32 {
        let line = unsafe { std::slice::from_raw_parts(line, n as usize) };
        let mut c = unsafe { *icol } as usize;
        let v = crate::utilities::input_output::urword_int(line, &mut c);
        unsafe { *icol = c as i32 };
        v
    }

    fn put_line(d: &mut Vec<u8>, s: &str, n: usize) {
        let mut l = vec![b' '; n];
        l[..s.len()].copy_from_slice(s.as_bytes());
        l[n - 1] = b'\n';
        d.extend_from_slice(&l);
    }

    #[test]
    fn index() {
        let mut d = Vec::new();
        put_line(&mut d, "GRID disv1d", 50);
        put_line(&mut d, "VERSION 1", 50);
        put_line(&mut d, "NTXT 3", 50);
        put_line(&mut d, "LENTXT 40", 50);
        put_line(&mut d, "NCELLS INTEGER NDIM 0 # 2", 40);
        put_line(&mut d, "idomain INTEGER NDIM 1 2", 40);
        put_line(&mut d, "BOTM DOUBLE NDIM 2 2 3", 40);
        put_i32(&mut d, 2);
        let mut m = Mem { data: d, p: 0 };
        let mut u = unit(&mut m);
        let mut g = GridFileReader::default();
        g.read_header(&mut u, int_word).unwrap();
        assert_eq!(trimmed(&g.grid_type), b"DISV1D");
        assert_eq!((g.version, g.ntxt, g.lentxt), (1, 3, 40));
        assert_eq!(g.lookup(b"IDOMAIN  "), 2);
        assert_eq!(g.lookup(b"idomain"), 0);
        assert_eq!(g.typs, vec![TYP_INT, TYP_INT, TYP_DBL]);
        assert_eq!(g.ndims, vec![0, 1, 2]);
        assert_eq!(g.shp, vec![2, 2, 3]);
        assert_eq!(g.shp_start, vec![0, 1, 2]);
        let p0 = 4 * 50 + 3 * 40 + 1;
        assert_eq!(g.pos, vec![p0, p0 + 4, p0 + 12]);
        assert_eq!(g.nvals(3), 2);
        assert_eq!(m.p, 0);
    }

    #[test]
    fn not_grid() {
        let mut d = Vec::new();
        put_line(&mut d, "mesh DIS", 50);
        let mut m = Mem { data: d, p: 0 };
        let mut u = unit(&mut m);
        let mut g = GridFileReader::default();
        assert_eq!(
            g.read_header(&mut u, int_word),
            Err(HeaderError::NotGrid(b"MESH".to_vec()))
        );
    }
}
