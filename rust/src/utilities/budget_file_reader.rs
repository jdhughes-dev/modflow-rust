//! Records of a binary budget file (BudgetFileReader.f90).

use crate::utilities::binary_file_reader::{
    BLANK16, BinaryFileReader, Header, Unit, f64_at, i32_at, text_at,
};
use crate::utilities::fortran_format::pg;

/// What a record read: FLOW-JA-FACE, a flow for each node, or a list.
pub const READ_NONE: i32 = 0;
pub const READ_FLOWJA: i32 = 1;
pub const READ_FLOW: i32 = 2;
pub const READ_LIST: i32 = 3;

/// A record with a method code other than 1 or 6.
#[derive(Debug, PartialEq)]
pub struct InvalidMethod;

/// A budget file: the current record, kept until a record of its kind
/// replaces it, and the terms of a time step.
#[derive(Default)]
pub struct BudgetFileReader {
    pub base: BinaryFileReader,
    pub hasimeth1flowja: bool,
    pub nbudterms: i32,
    pub budtxtarray: Vec<[u8; 16]>,
    pub imetharray: Vec<i32>,
    pub nauxarray: Vec<i32>,
    /// auxiliary names, maxaux of them for each term
    pub auxtxtarray: Vec<[u8; 16]>,
    pub maxaux: i32,
    pub dstpackagenamearray: Vec<[u8; 16]>,
    pub flowja: Option<Vec<f64>>,
    pub nodesrc: Option<Vec<i32>>,
    pub nodedst: Option<Vec<i32>>,
    pub flow: Option<Vec<f64>>,
    /// auxvar_naux values for each of nlist entries
    pub auxvar: Option<Vec<f64>>,
    pub auxvar_naux: i32,
    /// auxiliary names of the current record
    pub auxtxt: Vec<[u8; 16]>,
    /// lines for the listing file
    pub lines: Vec<String>,
}

/// Text without leading or trailing blanks.
fn trimmed(t: &[u8]) -> &[u8] {
    let mut a = 0;
    let mut b = t.len();
    while a < b && t[a] == b' ' {
        a += 1;
    }
    while b > a && t[b - 1] == b' ' {
        b -= 1;
    }
    &t[a..b]
}

impl BudgetFileReader {
    pub fn rewind(&mut self, u: &mut Unit) {
        self.base.rewind(u);
    }

    /// Read the header of the next record; false if there is none
    /// (read_header).
    pub fn read_header(&mut self, u: &mut Unit) -> Result<bool, InvalidMethod> {
        let h = &mut self.base.header;
        h.kstp = 0;
        h.kper = 0;
        h.text = BLANK16;
        h.nval = 0;
        h.idum1 = 0;
        h.idum2 = 0;
        h.imeth = 0;
        h.srcmodelname = BLANK16;
        h.srcpackagename = BLANK16;
        h.dstmodelname = BLANK16;
        h.dstpackagename = BLANK16;
        h.ndat = 0;
        h.naux = 0;
        h.nlist = 0;
        self.auxtxt.clear();
        h.pos = u.pos();
        let mut b = [0u8; 36];
        let iostat = u.read(&mut b, false);
        if iostat != 0 {
            if iostat < 0 {
                self.base.endoffile = true;
            }
            return Ok(false);
        }
        h.kstp = i32_at(&b, 0);
        h.kper = i32_at(&b, 4);
        h.text = text_at(&b, 8);
        h.nval = i32_at(&b, 24);
        h.idum1 = i32_at(&b, 28);
        h.idum2 = i32_at(&b, 32);
        // a header cut off by the end of the file is not a record
        let mut b = [0u8; 28];
        let mut iostat = u.read(&mut b, false);
        if iostat == 0 {
            h.imeth = i32_at(&b, 0);
            h.delt = f64_at(&b, 4);
            h.pertim = f64_at(&b, 12);
            h.totim = f64_at(&b, 20);
        }
        if iostat == 0 && h.imeth == 6 {
            let mut b = [0u8; 68];
            iostat = u.read(&mut b, false);
            if iostat == 0 {
                h.srcmodelname = text_at(&b, 0);
                h.srcpackagename = text_at(&b, 16);
                h.dstmodelname = text_at(&b, 32);
                h.dstpackagename = text_at(&b, 48);
                h.ndat = i32_at(&b, 64);
                h.naux = h.ndat - 1;
                let naux = h.naux.max(0) as usize;
                let mut b = vec![0u8; naux * 16 + 4];
                iostat = u.read(&mut b, false);
                if iostat == 0 {
                    for i in 0..naux {
                        self.auxtxt.push(text_at(&b, i * 16));
                    }
                    h.nlist = i32_at(&b, naux * 16);
                }
            }
        }
        if iostat != 0 {
            if iostat < 0 {
                self.base.endoffile = true;
            }
            return Ok(false);
        }
        if h.imeth != 1 && h.imeth != 6 {
            return Err(InvalidMethod);
        }
        let pos = u.pos();
        let h = &mut self.base.header;
        h.size = pos - h.pos;
        Ok(true)
    }

    /// Read the next record, skipping its flows (not its lists) if not
    /// `data`, and return what it read, READ_NONE if there is none; with
    /// `iout` above zero, a line naming it is listed (read_record).
    pub fn read_record(
        &mut self,
        u: &mut Unit,
        iout: i32,
        data: bool,
    ) -> Result<i32, InvalidMethod> {
        if !self.read_header(u)? {
            return Ok(READ_NONE);
        }
        // imeth is 1 or 6 here
        let mut kind = READ_LIST;
        let h = &mut self.base.header;
        if h.imeth == 1 {
            if trimmed(&h.text) == b"FLOW-JA-FACE" {
                let v = u.read_f64s(h.nval.max(0) as usize, data);
                if data {
                    self.flowja = Some(v);
                }
                self.hasimeth1flowja = true;
                kind = READ_FLOWJA;
            } else {
                h.nval = h
                    .nval
                    .wrapping_mul(h.idum1)
                    .wrapping_mul(h.idum2.wrapping_abs());
                let n = h.nval.max(0) as usize;
                let v = u.read_f64s(n, data);
                if data {
                    self.flow = Some(v);
                }
                let mut nodes = vec![0; n];
                for (i, node) in nodes.iter_mut().enumerate() {
                    *node = i as i32 + 1;
                }
                self.nodesrc = Some(nodes);
                kind = READ_FLOW;
            }
        } else if h.imeth == 6 {
            let nlist = h.nlist.max(0) as usize;
            let naux = h.naux.max(0) as usize;
            let width = 16 + 8 * naux;
            let mut b = vec![0u8; nlist * width];
            u.read_all(&mut b);
            let mut src = vec![0; nlist];
            let mut dst = vec![0; nlist];
            let mut flow = vec![0.0; nlist];
            let mut aux = vec![0.0; naux * nlist];
            for n in 0..nlist {
                let k = n * width;
                src[n] = i32_at(&b, k);
                dst[n] = i32_at(&b, k + 4);
                flow[n] = f64_at(&b, k + 8);
                for i in 0..naux {
                    aux[n * naux + i] = f64_at(&b, k + 16 + 8 * i);
                }
            }
            self.nodesrc = Some(src);
            self.nodedst = Some(dst);
            self.flow = Some(flow);
            self.auxvar = Some(aux);
            self.auxvar_naux = naux as i32;
            kind = READ_LIST;
        }
        if iout > 0 {
            let h = &self.base.header;
            self.lines.push(format!(
                "{}{} {}",
                pg(15, 6, h.totim),
                String::from_utf8_lossy(&h.text),
                String::from_utf8_lossy(&h.dstpackagename)
            ));
        }
        self.base.peek_record(u);
        Ok(kind)
    }

    /// Find the terms of a time step, and in `ncrbud` the largest source
    /// node of the terms within the model, and rewind (initialize).
    pub fn initialize(&mut self, u: &mut Unit, iout: i32) -> Result<i32, InvalidMethod> {
        self.nbudterms = 0;
        let mut ncrbud = 0;
        let mut maxaux = 0;
        self.rewind(u);
        if iout > 0 {
            self.lines
                .push("Reading budget file to determine number of terms per time step.".into());
        }
        loop {
            if self.read_record(u, 0, false)? == READ_NONE {
                break;
            }
            self.nbudterms += 1;
            if self.base.header.naux > maxaux {
                maxaux = self.base.header.naux;
            }
            if self.base.endoffile {
                break;
            }
            let next = self.base.headernext.unwrap_or_default();
            if self.base.header.kstp != next.kstp || self.base.header.kper != next.kper {
                break;
            }
        }
        let n = self.nbudterms.max(0) as usize;
        self.maxaux = maxaux;
        self.budtxtarray = vec![BLANK16; n];
        self.imetharray = vec![0; n];
        self.dstpackagenamearray = vec![BLANK16; n];
        self.nauxarray = vec![0; n];
        self.auxtxtarray = vec![BLANK16; maxaux.max(0) as usize * n];
        self.rewind(u);
        // the values are read, as the Fortran does, so the arrays hold the
        // first time step's, e.g. the FLOW-JA-FACE the flow model interface
        // checks against the grid
        for ibudterm in 0..n {
            if self.read_record(u, iout, true)? == READ_NONE {
                break;
            }
            let h = self.base.header;
            self.budtxtarray[ibudterm] = h.text;
            self.imetharray[ibudterm] = h.imeth;
            self.dstpackagenamearray[ibudterm] = h.dstpackagename;
            self.nauxarray[ibudterm] = h.naux;
            for i in 0..h.naux.max(0) as usize {
                self.auxtxtarray[ibudterm * maxaux as usize + i] = self.auxtxt[i];
            }
            if h.srcmodelname == h.dstmodelname
                && let Some(nodes) = &self.nodesrc
            {
                let mut m = -i32::MAX;
                for &v in nodes {
                    if v > m {
                        m = v;
                    }
                }
                ncrbud = ncrbud.max(m);
            }
        }
        self.rewind(u);
        if iout > 0 {
            self.lines.push(format!(
                "Detected {} unique flow terms in budget file.",
                self.nbudterms
            ));
        }
        Ok(ncrbud)
    }

    /// Index the start of each record (build_index).
    pub fn build_index(&mut self, u: &mut Unit, fsize: i64) -> Result<(), InvalidMethod> {
        self.base.start_index(u);
        // a last record that extends past the end of the file, as from a
        // run that stopped while writing, is left out
        while self.read_record(u, 0, false)? != READ_NONE && self.base.record_end - 1 <= fsize {
            self.base.nrecords += 1;
        }
        self.base.rewind(u);
        while self.read_record(u, 0, false)? != READ_NONE && self.base.record_end - 1 <= fsize {
            let p = self.base.header.pos;
            self.base.record_positions.push(p);
        }
        self.base.rewind(u);
        self.base.indexed = true;
        Ok(())
    }

    /// The header of the current record.
    pub fn header(&self) -> &Header {
        &self.base.header
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utilities::binary_file_reader::tests::{Mem, put_f64, put_i32, put_text, unit};

    fn head(d: &mut Vec<u8>, kstp: i32, text: &str, nval: i32, imeth: i32) {
        put_i32(d, kstp);
        put_i32(d, 1);
        put_text(d, text);
        put_i32(d, nval);
        put_i32(d, 1);
        put_i32(d, -1);
        put_i32(d, imeth);
        put_f64(d, 1.0);
        put_f64(d, 1.0);
        put_f64(d, kstp as f64);
    }

    fn list(d: &mut Vec<u8>, kstp: i32) {
        head(d, kstp, "WEL", 6, 6);
        for name in ["GWF", "GWF", "GWF", "WEL-1"] {
            put_text(d, name);
        }
        put_i32(d, 2);
        put_text(d, "Q");
        put_i32(d, 2);
        for (n, q) in [(3, -1.0), (7, -2.0)] {
            put_i32(d, n);
            put_i32(d, 1);
            put_f64(d, q);
            put_f64(d, q * 10.0);
        }
    }

    fn file() -> Vec<u8> {
        let mut d = Vec::new();
        for kstp in 1..=2 {
            head(&mut d, kstp, "FLOW-JA-FACE", 3, 1);
            for v in [1.0, 2.0, 3.0] {
                put_f64(&mut d, v * kstp as f64);
            }
            head(&mut d, kstp, "STO-SS", 4, 1);
            for v in [0.5, 0.25, 0.0, 1.0] {
                put_f64(&mut d, v);
            }
            list(&mut d, kstp);
        }
        d
    }

    #[test]
    fn terms_records_and_index() {
        let mut m = Mem { data: file(), p: 0 };
        let mut u = unit(&mut m);
        let mut r = BudgetFileReader::default();
        assert_eq!(r.initialize(&mut u, 6), Ok(7));
        assert_eq!(r.nbudterms, 3);
        assert_eq!(r.maxaux, 1);
        assert!(r.hasimeth1flowja);
        assert_eq!(&r.budtxtarray[2][13..], b"WEL");
        assert_eq!(r.imetharray, [1, 1, 6]);
        assert_eq!(&r.auxtxtarray[2][15..], b"Q");
        assert_eq!(r.lines.len(), 5);
        assert_eq!(r.read_record(&mut u, 0, true), Ok(READ_FLOWJA));
        assert_eq!(r.flowja.as_deref(), Some(&[1.0, 2.0, 3.0][..]));
        assert_eq!(r.read_record(&mut u, 0, true), Ok(READ_FLOW));
        assert_eq!(r.nodesrc.as_deref(), Some(&[1, 2, 3, 4][..]));
        assert_eq!(r.read_record(&mut u, 0, true), Ok(READ_LIST));
        assert_eq!(r.nodesrc.as_deref(), Some(&[3, 7][..]));
        assert_eq!(r.auxvar.as_deref(), Some(&[-10.0, -20.0][..]));
        assert_eq!(r.base.headernext.unwrap().kstp, 2);
        r.build_index(&mut u, i64::MAX).unwrap();
        assert_eq!(r.base.nrecords, 6);
        assert_eq!(r.base.seek_to_index(&mut u, 4), Ok(()));
        assert_eq!(r.read_record(&mut u, 0, true), Ok(READ_FLOWJA));
        assert_eq!(r.flowja.as_deref(), Some(&[2.0, 4.0, 6.0][..]));
        for _ in 0..2 {
            r.read_record(&mut u, 0, true).unwrap();
        }
        assert!(r.base.endoffile);
        assert_eq!(r.read_record(&mut u, 0, true), Ok(READ_NONE));
    }

    #[test]
    fn invalid_method() {
        let mut d = Vec::new();
        head(&mut d, 1, "STO-SS", 1, 3);
        let mut m = Mem { data: d, p: 0 };
        let mut u = unit(&mut m);
        let mut r = BudgetFileReader::default();
        assert_eq!(r.read_record(&mut u, 0, true), Err(InvalidMethod));
    }
}
