//! Column header of a table (TableTerm.f90).

use crate::utilities::input_output::parse_line;

/// A table column: its width, alignment, and header lines, each `width`
/// characters.
pub struct TableTerm {
    pub width: usize,
    pub alignment: i32,
    pub header_lines: Vec<Vec<u8>>,
}

impl TableTerm {
    /// Split the words of `tag` into header lines no wider than the column,
    /// a word that does not fit ending in a period (initialize).
    pub fn new(tag: &[u8], width: usize, alignment: i32) -> TableTerm {
        let mut words = parse_line(tag);
        let nwords = words.len();
        for w in words.iter_mut() {
            if w.len() > width {
                w.truncate(width - 1);
                w.push('.');
            }
        }

        // join words while they fit
        for i in 0..nwords {
            let mut string = words[i].trim().to_string();
            let mut tstring = string.clone();
            for wj in words[i + 1..].iter_mut() {
                if !string.trim().is_empty() {
                    tstring = format!("{} {}", tstring.trim(), wj.trim());
                } else {
                    tstring = wj.trim().to_string();
                }
                let ilen = tstring.trim().len();
                if ilen == 0 {
                    continue;
                } else if ilen <= width {
                    wj.clear();
                    string = tstring.clone();
                } else {
                    break;
                }
            }
            words[i] = string;
        }

        let nlines = words.iter().filter(|w| !w.trim().is_empty()).count();
        let header_lines = words[..nlines]
            .iter()
            .map(|w| {
                let mut b = w.as_bytes().to_vec();
                b.resize(width, b' ');
                b
            })
            .collect();
        TableTerm {
            width,
            alignment,
            header_lines,
        }
    }

    /// Pad the header to `nlines` lines, blank lines first (set_header).
    pub fn set_header(&mut self, nlines: usize) {
        let mut lines = vec![vec![b' '; self.width]; nlines - self.header_lines.len()];
        lines.append(&mut self.header_lines);
        self.header_lines = lines;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_lines() {
        let mut t = TableTerm::new(b"BOUNDARY NAME OF THE CELL  ", 10, 1);
        assert_eq!(
            t.header_lines,
            [b"BOUNDARY  ", b"NAME OF   ", b"THE CELL  "]
        );
        t.set_header(4);
        assert_eq!(t.header_lines[0], b"          ");
        let t = TableTerm::new(b"CONCENTRATION ", 6, 1);
        assert_eq!(t.header_lines, [b"CONCE."]);
    }
}
