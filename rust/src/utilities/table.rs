//! Tables written to the list file and to CSV files (Table.f90).

pub mod ffi;

use crate::utilities::fortran_format::{g0, i};
use crate::utilities::input_output::{Word, parse_line, uwword};
use crate::utilities::table_term::TableTerm;

/// Length of a table line (LINELENGTH).
pub const LINELENGTH: usize = 300;
/// Value written as INACTIVE (DHNOFLO).
const DHNOFLO: f64 = 1.0e30;
/// Value written as DRY (DHDRY).
const DHDRY: f64 = -1.0e30;

/// Record written with format (1x,a).
pub const OUT_LINE: i32 = 0;
/// Record written with format (/,1x,a).
pub const OUT_TITLE: i32 = 1;
/// Two blank records, format (/).
pub const OUT_BLANK: i32 = 2;
/// Flush the unit.
pub const OUT_FLUSH: i32 = 3;

/// The options of a table (table_df).
pub struct TableOptions {
    pub maxbound: i32,
    pub ntableterm: usize,
    /// title gets the period and step
    pub transient: bool,
    /// separator lines around the header and after the last row
    pub lineseparator: bool,
    /// column separator; a comma writes CSV
    pub sep: u8,
    /// the table ends after `maxbound` rows
    pub finalize: bool,
}

/// A table filled one entry at a time; the records to write are queued in
/// `out` as (kind, text), kind one of the `OUT_*` values.
pub struct Table {
    pub title: Vec<u8>,
    pub o: TableOptions,
    pub write_csv: bool,
    pub kstp: i32,
    pub kper: i32,
    pub terms: Vec<TableTerm>,
    pub first_entry: bool,
    /// entries of the current row, or columns initialized
    pub ientry: usize,
    /// next column of the data line (1-based)
    pub iloc: usize,
    /// rows written since the header
    pub icount: i32,
    pub nlinewidth: usize,
    pub header: Vec<Vec<u8>>,
    pub linesep: Vec<u8>,
    pub dataline: Vec<u8>,
    pub out: Vec<(i32, Vec<u8>)>,
}

impl Table {
    pub fn new(title: &[u8], o: TableOptions) -> Table {
        Table {
            title: title.to_vec(),
            write_csv: o.sep == b',',
            o,
            kstp: 0,
            kper: 0,
            terms: Vec::new(),
            first_entry: true,
            ientry: 0,
            iloc: 1,
            icount: 0,
            nlinewidth: 0,
            header: Vec::new(),
            linesep: Vec::new(),
            dataline: Vec::new(),
            out: Vec::new(),
        }
    }

    /// Add the next column; after the last, build the header. Returns the
    /// 1-based column number if the table has no room for it
    /// (initialize_column).
    pub fn initialize_column(
        &mut self,
        text: &[u8],
        width: usize,
        alignment: i32,
    ) -> Result<(), usize> {
        self.ientry += 1;
        if self.ientry > self.o.ntableterm {
            return Err(self.ientry);
        }
        // columns added after the header replace the first ones
        let t = TableTerm::new(text, width, alignment);
        if self.ientry <= self.terms.len() {
            self.terms[self.ientry - 1] = t;
        } else {
            self.terms.push(t);
        }
        if self.ientry == self.o.ntableterm {
            self.set_header();
            self.ientry = 0;
        }
        Ok(())
    }

    fn set_header(&mut self) {
        let width = self.terms.iter().map(|t| t.width).sum::<usize>() + self.terms.len() - 1;
        let nlines = self
            .terms
            .iter()
            .map(|t| t.header_lines.len())
            .max()
            .unwrap_or(0);
        self.allocate_strings(width, nlines);
        for t in self.terms.iter_mut() {
            t.set_header(nlines);
        }
        let nterm = self.terms.len();
        for n in 0..nlines {
            let nn = if self.o.lineseparator { n + 1 } else { n };
            let mut iloc = 1;
            self.iloc = 1;
            for (j, t) in self.terms.iter().enumerate() {
                let cval = &t.header_lines[n];
                if self.write_csv {
                    let c = trim(cval);
                    let line = if j == 0 {
                        c.to_vec()
                    } else {
                        [trim_end(&self.header[nn]), b",", c].concat()
                    };
                    self.header[nn] = padded(&line, LINELENGTH);
                } else {
                    let sep = if j + 1 == nterm {
                        None
                    } else {
                        Some(self.o.sep)
                    };
                    uwword(
                        &mut self.header[nn],
                        &mut iloc,
                        t.width,
                        Word::UcStr(cval),
                        t.alignment,
                        sep,
                    );
                }
            }
        }
    }

    fn allocate_strings(&mut self, width: usize, nlines: usize) {
        let nheader = if self.o.lineseparator {
            nlines + 2
        } else {
            nlines
        };
        self.nlinewidth = width;
        self.linesep = vec![b'-'; width];
        self.dataline = vec![b' '; LINELENGTH];
        self.header = vec![vec![b' '; LINELENGTH]; nheader];
        if self.o.lineseparator {
            self.header[0] = padded(&self.linesep, LINELENGTH);
            self.header[nlines + 1] = padded(&self.linesep, LINELENGTH);
        }
    }

    fn write_header(&mut self) {
        if self.first_entry {
            let mut title = trim(&self.title).to_vec();
            if self.o.transient {
                title.extend_from_slice(b"   PERIOD ");
                title.extend_from_slice(i(6, self.kper as i64).as_bytes());
                title = trim(&title).to_vec();
                title.extend_from_slice(b"   STEP ");
                title.extend_from_slice(i(8, self.kstp as i64).as_bytes());
            }
            let title = trim(&title).to_vec();
            if !title.is_empty() {
                self.out.push((OUT_TITLE, title));
            }
            for h in self.header.iter() {
                self.out.push((OUT_LINE, h[..self.nlinewidth].to_vec()));
            }
        }
        self.first_entry = false;
        self.ientry = 0;
        self.icount = 0;
    }

    fn write_line(&mut self) {
        let line = padded(&self.dataline, self.nlinewidth);
        self.out.push((OUT_LINE, line));
        self.ientry = 0;
        self.iloc = 1;
        self.icount += 1;
    }

    /// End the table: the closing separator, two blank lines, and a flush
    /// (finalize_table).
    pub fn finalize_table(&mut self) {
        self.print_separator(1);
        self.out.push((OUT_FLUSH, Vec::new()));
        self.reset();
    }

    /// Write a separator line followed by `iextra` pairs of blank lines.
    pub fn print_separator(&mut self, iextra: i32) {
        if self.o.lineseparator {
            self.out.push((OUT_LINE, self.linesep.clone()));
            for _ in 0..iextra {
                self.out.push((OUT_BLANK, Vec::new()));
            }
        }
    }

    /// Set the number of rows and start a new table (set_maxbound).
    pub fn set_maxbound(&mut self, maxbound: i32) {
        self.o.maxbound = maxbound;
        self.reset();
    }

    fn reset(&mut self) {
        self.ientry = 0;
        self.icount = 0;
        self.first_entry = true;
    }

    /// Start an entry: the header if it is the first of the table, and the
    /// next column, or the 1-based column number if the row is full.
    fn begin_entry(&mut self) -> Result<(usize, usize, i32, Option<u8>), usize> {
        if self.icount == 0 && self.ientry == 0 {
            self.write_header();
        }
        self.ientry += 1;
        if self.ientry > self.o.ntableterm {
            return Err(self.ientry);
        }
        let j = self.ientry - 1;
        let t = &self.terms[j];
        let sep = if j + 1 == self.o.ntableterm {
            None
        } else {
            Some(self.o.sep)
        };
        Ok((j, t.width, t.alignment, sep))
    }

    /// Finish an entry: write the row after its last column and end the
    /// table after its last row.
    fn end_entry(&mut self, j: usize) {
        if j + 1 == self.o.ntableterm {
            self.write_line();
        }
        if self.o.finalize && self.icount == self.o.maxbound {
            self.finalize_table();
        }
    }

    /// Append `text` to the CSV data line, after a comma unless first.
    fn add_csv(&mut self, j: usize, text: &[u8]) {
        let line = if j == 0 {
            text.to_vec()
        } else {
            [trim_end(&self.dataline), b",", text].concat()
        };
        self.dataline = padded(&line, LINELENGTH);
    }

    /// Add an integer entry (add_integer).
    pub fn add_integer(&mut self, ival: i32) -> Result<(), usize> {
        let (j, width, alignment, sep) = self.begin_entry()?;
        if self.write_csv {
            self.add_csv(j, ival.to_string().as_bytes());
        } else {
            let mut iloc = self.iloc;
            uwword(
                &mut self.dataline,
                &mut iloc,
                width,
                Word::Int(ival),
                alignment,
                sep,
            );
            self.iloc = iloc;
        }
        self.end_entry(j);
        Ok(())
    }

    /// Add a long integer entry (add_long_integer).
    pub fn add_long_integer(&mut self, ival: i64) -> Result<(), usize> {
        let (j, width, alignment, sep) = self.begin_entry()?;
        let s = ival.to_string();
        if self.write_csv {
            self.add_csv(j, s.as_bytes());
        } else {
            let mut iloc = self.iloc;
            uwword(
                &mut self.dataline,
                &mut iloc,
                width,
                Word::Str(s.as_bytes()),
                alignment,
                sep,
            );
            self.iloc = iloc;
        }
        self.end_entry(j);
        Ok(())
    }

    /// Add a real entry, or INACTIVE or DRY for those markers (add_real).
    pub fn add_real(&mut self, rval: f64) -> Result<(), usize> {
        if rval == DHNOFLO {
            return self.add_string(b"INACTIVE");
        } else if rval == DHDRY {
            return self.add_string(b"DRY");
        }
        let (j, width, alignment, sep) = self.begin_entry()?;
        if self.write_csv {
            self.add_csv(j, g0(rval).as_bytes());
        } else {
            let mut iloc = self.iloc;
            uwword(
                &mut self.dataline,
                &mut iloc,
                width,
                Word::Real(rval),
                alignment,
                sep,
            );
            self.iloc = iloc;
        }
        self.end_entry(j);
        Ok(())
    }

    /// Add a string entry (add_string).
    pub fn add_string(&mut self, cval: &[u8]) -> Result<(), usize> {
        let (j, width, alignment, sep) = self.begin_entry()?;
        if self.write_csv {
            self.add_csv(j, trim(cval));
        } else {
            let mut iloc = self.iloc;
            uwword(
                &mut self.dataline,
                &mut iloc,
                width,
                Word::Str(cval),
                alignment,
                sep,
            );
            self.iloc = iloc;
        }
        self.end_entry(j);
        Ok(())
    }

    /// Add the words of a line as entries, blank entries for the columns
    /// left (line_to_columns).
    pub fn line_to_columns(&mut self, line: &[u8]) -> Result<(), usize> {
        if self.icount == 0 && self.ientry == 0 {
            self.write_header();
        }
        let words = parse_line(line);
        let icols = words.len().min(self.o.ntableterm);
        for w in words[..icols].iter() {
            self.add_string(w.as_bytes())?;
        }
        for _ in icols..self.o.ntableterm {
            self.add_string(b" ")?;
        }
        Ok(())
    }
}

/// `s` without leading or trailing blanks.
fn trim(s: &[u8]) -> &[u8] {
    let s = trim_end(s);
    let start = s.iter().position(|&c| c != b' ').unwrap_or(s.len());
    &s[start..]
}

/// `s` without trailing blanks.
fn trim_end(s: &[u8]) -> &[u8] {
    let end = s.iter().rposition(|&c| c != b' ').map_or(0, |k| k + 1);
    &s[..end]
}

/// `s` blank-padded or cut to `n` characters.
fn padded(s: &[u8], n: usize) -> Vec<u8> {
    let mut v = s.to_vec();
    v.resize(n, b' ');
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utilities::input_output::TABCENTER;

    fn text(t: &Table) -> Vec<String> {
        t.out
            .iter()
            .map(|(k, l)| format!("{k}:{}", String::from_utf8_lossy(l)))
            .collect()
    }

    #[test]
    fn list_table() {
        let o = TableOptions {
            maxbound: 1,
            ntableterm: 2,
            transient: true,
            lineseparator: true,
            sep: b' ',
            finalize: true,
        };
        let mut t = Table::new(b"WEL FLOWS", o);
        t.kper = 1;
        t.kstp = 2;
        t.initialize_column(b"NUMBER ", 6, TABCENTER).unwrap();
        t.initialize_column(b"RATE ", 15, TABCENTER).unwrap();
        t.add_integer(7).unwrap();
        t.add_real(-1.0e30).unwrap();
        assert_eq!(
            text(&t),
            [
                "1:WEL FLOWS   PERIOD      1   STEP        2",
                "0:----------------------",
                "0:NUMBER      RATE      ",
                "0:----------------------",
                "0:  7          DRY      ",
                "0:----------------------",
                "2:",
                "3:",
            ]
        );
        assert!(t.first_entry);
    }

    #[test]
    fn csv_table() {
        let o = TableOptions {
            maxbound: 2,
            ntableterm: 2,
            transient: false,
            lineseparator: false,
            sep: b',',
            finalize: false,
        };
        let mut t = Table::new(b"", o);
        t.initialize_column(b"TIME ", 10, TABCENTER).unwrap();
        t.initialize_column(b"Q ", 10, TABCENTER).unwrap();
        t.add_real(1.5).unwrap();
        t.add_string(b" a ").unwrap();
        assert_eq!(
            text(&t),
            ["0:TIME,Q               ", "0:1.5000000000000000,a "]
        );
    }
}
