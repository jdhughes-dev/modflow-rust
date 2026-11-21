//! Line and token reading for MODFLOW 6 block files.

use std::fs;
use std::path::{Path, PathBuf};

use crate::utilities::idm::error::{Error, Result};

/// One open text file.
struct Source {
    path: PathBuf,
    lines: Vec<String>,
    pos: usize,
}

impl Source {
    fn open(path: &Path) -> Result<Source> {
        let text = fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
        let lines = text.lines().map(str::to_string).collect();
        Ok(Source {
            path: path.to_path_buf(),
            lines,
            pos: 0,
        })
    }
}

/// Reader over a block file and any OPEN/CLOSE file it is reading from.
pub struct LineReader {
    /// directory that relative file names are resolved against
    pub base_dir: PathBuf,
    stack: Vec<Source>,
    /// lines read that are not blank or comments, OPEN/CLOSE block bodies
    /// included
    pub nlines: usize,
    /// array files opened with OPEN/CLOSE
    pub nopened: usize,
}

/// Separators between tokens.
fn is_sep(c: char) -> bool {
    c == ' ' || c == ',' || c == '\t'
}

/// Whether a line is blank or a comment.
pub fn is_comment(line: &str) -> bool {
    let s = line.trim_start_matches(is_sep);
    s.is_empty() || s.starts_with('#') || s.starts_with('!') || s.starts_with("//")
}

impl LineReader {
    pub fn open(path: &Path, base_dir: &Path) -> Result<LineReader> {
        Ok(LineReader {
            base_dir: base_dir.to_path_buf(),
            stack: vec![Source::open(path)?],
            nlines: 0,
            nopened: 0,
        })
    }

    /// Resolve a file name from the input against the base directory.
    pub fn resolve(&self, fname: &str) -> PathBuf {
        let p = Path::new(fname);
        if p.is_absolute() {
            p.to_path_buf()
        } else {
            self.base_dir.join(p)
        }
    }

    /// Read lines from an OPEN/CLOSE file until it ends.
    pub fn push_file(&mut self, fname: &str) -> Result<()> {
        let path = self.resolve(fname);
        self.stack.push(Source::open(&path)?);
        Ok(())
    }

    /// Path and 1-based line number of the last line read.
    pub fn location(&self) -> String {
        let s = self.stack.last().expect("reader has a source");
        format!("{}:{}", s.path.display(), s.pos)
    }

    /// Next raw line, falling back to the enclosing file at the end of an
    /// OPEN/CLOSE file.
    pub fn next_raw(&mut self) -> Option<String> {
        loop {
            let s = self.stack.last_mut()?;
            if s.pos < s.lines.len() {
                s.pos += 1;
                let line = s.lines[s.pos - 1].clone();
                if !is_comment(&line) {
                    self.nlines += 1;
                }
                return Some(line);
            }
            if self.stack.len() == 1 {
                return None;
            }
            self.stack.pop();
        }
    }

    /// Next line that is not blank or a comment.
    pub fn next_line(&mut self) -> Option<String> {
        loop {
            let line = self.next_raw()?;
            if !is_comment(&line) {
                return Some(line);
            }
        }
    }

    /// Push back the last line read from the current file.
    pub fn backspace(&mut self) {
        let s = self.stack.last_mut().expect("reader has a source");
        s.pos -= 1;
        if !is_comment(&s.lines[s.pos]) {
            self.nlines -= 1;
        }
    }

    /// Error at the current location.
    pub fn error(&self, msg: impl Into<String>) -> Error {
        Error::Input {
            location: self.location(),
            msg: msg.into(),
        }
    }
}

/// Tokens of one line (URWORD rules).
#[derive(Clone)]
pub struct Tokens<'a> {
    line: &'a str,
    pos: usize,
}

impl<'a> Tokens<'a> {
    pub fn new(line: &'a str) -> Tokens<'a> {
        Tokens { line, pos: 0 }
    }

    /// Next token upper-cased, or an empty string at the end of the line.
    pub fn next_upper(&mut self) -> String {
        self.next().map(str::to_ascii_uppercase).unwrap_or_default()
    }

    /// Rest of the line after the separators, unchanged.
    pub fn rest(&self) -> &'a str {
        self.line[self.pos..].trim_start_matches(is_sep)
    }

    /// Whether any tokens remain.
    pub fn is_empty(&self) -> bool {
        self.rest().is_empty()
    }
}

impl<'a> Iterator for Tokens<'a> {
    type Item = &'a str;

    /// Next token without quotes, or None at the end of the line.
    fn next(&mut self) -> Option<&'a str> {
        let rest = &self.line[self.pos..];
        let skip = rest.len() - rest.trim_start_matches(is_sep).len();
        self.pos += skip;
        let rest = &self.line[self.pos..];
        let first = rest.chars().next()?;
        if first == '\'' || first == '"' {
            let body = &rest[1..];
            let (tok, used) = match body.find(first) {
                Some(i) => (&body[..i], i + 2),
                None => (body, rest.len()),
            };
            self.pos += used;
            Some(tok)
        } else {
            let end = rest.find(is_sep).unwrap_or(rest.len());
            self.pos += end;
            Some(&rest[..end])
        }
    }
}

/// Parse a Fortran list-directed double, e.g. 1.0d0 or .5.
pub fn parse_double(tok: &str) -> Option<f64> {
    let t = tok.replace(['d', 'D'], "e");
    t.parse::<f64>().ok().filter(|_| !tok.is_empty())
}

/// Parse a Fortran list-directed integer.
pub fn parse_int(tok: &str) -> Option<i32> {
    tok.parse::<i32>().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tokens_follow_urword() {
        let mut t = Tokens::new("  chd6, 'my file.txt'\t\"x,y\" end");
        assert_eq!(t.next(), Some("chd6"));
        assert_eq!(t.next(), Some("my file.txt"));
        assert_eq!(t.next(), Some("x,y"));
        assert_eq!(t.rest(), "end");
        assert_eq!(t.next(), Some("end"));
        assert_eq!(t.next(), None);
    }

    #[test]
    fn fortran_numbers() {
        assert_eq!(parse_double("1.0d0"), Some(1.0));
        assert_eq!(parse_double("1D-3"), Some(1.0e-3));
        assert_eq!(parse_double(".5"), Some(0.5));
        assert_eq!(parse_double("abc"), None);
        assert_eq!(parse_int("1.0"), None);
        assert_eq!(parse_int("+3"), Some(3));
    }

    #[test]
    fn comments() {
        assert!(is_comment("  # x"));
        assert!(is_comment("! x"));
        assert!(is_comment("// x"));
        assert!(is_comment(" , "));
        assert!(!is_comment("BEGIN options"));
    }
}
