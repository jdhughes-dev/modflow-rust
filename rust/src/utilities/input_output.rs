//! Line parsing and writing helpers of InputOutput.f90 used by the ported
//! code.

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

#[cfg(test)]
mod tests {
    use super::*;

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
