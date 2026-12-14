//! Records of a binary head file (HeadFileReader.f90).

use crate::utilities::binary_file_reader::{
    BinaryFileReader, Header, Unit, f64_at, i32_at, text_at,
};

/// A head file: the current record and the layers in a time step.
#[derive(Default)]
pub struct HeadFileReader {
    pub base: BinaryFileReader,
    /// records in a time step
    pub nlay: i32,
    pub head: Vec<f64>,
    /// lines for the listing file
    pub lines: Vec<String>,
}

impl HeadFileReader {
    pub fn rewind(&mut self, u: &mut Unit) {
        self.base.rewind(u);
    }

    /// Read the header of the next record; false if there is none
    /// (read_header).
    pub fn read_header(&mut self, u: &mut Unit) -> bool {
        let h = &mut self.base.header;
        h.kstp = 0;
        h.kper = 0;
        h.text = [b' '; 16];
        h.ncol = 0;
        h.nrow = 0;
        h.ilay = 0;
        h.pos = u.pos();
        let mut b = [0u8; 52];
        let iostat = u.read(&mut b, false);
        if iostat != 0 {
            if iostat < 0 {
                self.base.endoffile = true;
            }
            return false;
        }
        let h = &mut self.base.header;
        h.kstp = i32_at(&b, 0);
        h.kper = i32_at(&b, 4);
        h.pertim = f64_at(&b, 8);
        h.totim = f64_at(&b, 16);
        h.text = text_at(&b, 24);
        h.ncol = i32_at(&b, 40);
        h.nrow = i32_at(&b, 44);
        h.ilay = i32_at(&b, 48);
        h.size = u.pos() - h.pos;
        true
    }

    /// Read the next record, skipping its values if not `data`; false if
    /// there is none (read_record).
    pub fn read_record(&mut self, u: &mut Unit, data: bool) -> bool {
        if !self.read_header(u) {
            return false;
        }
        let h = &self.base.header;
        let n = h.ncol.wrapping_mul(h.nrow).max(0) as usize;
        let v = u.read_f64s(n, data);
        if data {
            self.head = v;
        }
        self.base.peek_record(u);
        true
    }

    /// Count the records in a time step and rewind (initialize).
    pub fn initialize(&mut self, u: &mut Unit, iout: i32) {
        self.nlay = 0;
        self.rewind(u);
        self.read_record(u, false);
        let kstp_last = self.base.header.kstp;
        let kper_last = self.base.header.kper;
        self.rewind(u);
        if iout > 0 {
            self.lines
                .push("Reading binary file to determine number of records per time step.".into());
        }
        // the values are read, as the Fortran does, so the head array holds
        // a layer's values, e.g. for the flow model interface grid check
        loop {
            if !self.read_record(u, true) {
                break;
            }
            if kstp_last != self.base.header.kstp || kper_last != self.base.header.kper {
                break;
            }
            self.nlay += 1;
        }
        self.rewind(u);
        if iout > 0 {
            self.lines.push(format!(
                "Detected {} unique records in binary file.",
                self.nlay
            ));
        }
    }

    /// Index the start of each record (build_index).
    pub fn build_index(&mut self, u: &mut Unit, fsize: i64) {
        self.base.start_index(u);
        // a last record that extends past the end of the file, as from a
        // run that stopped while writing, is left out
        while self.read_record(u, false) && self.base.record_end - 1 <= fsize {
            self.base.nrecords += 1;
        }
        self.base.rewind(u);
        while self.read_record(u, false) && self.base.record_end - 1 <= fsize {
            let p = self.base.header.pos;
            self.base.record_positions.push(p);
        }
        self.base.rewind(u);
        self.base.indexed = true;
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

    fn record(d: &mut Vec<u8>, kstp: i32, ilay: i32, v: f64) {
        put_i32(d, kstp);
        put_i32(d, 1);
        put_f64(d, kstp as f64);
        put_f64(d, kstp as f64);
        put_text(d, "HEAD");
        put_i32(d, 2);
        put_i32(d, 1);
        put_i32(d, ilay);
        put_f64(d, v);
        put_f64(d, -v);
    }

    #[test]
    fn layers_records_and_index() {
        let mut d = Vec::new();
        record(&mut d, 1, 1, 1.0);
        record(&mut d, 1, 2, 2.0);
        record(&mut d, 2, 1, 3.0);
        let mut m = Mem { data: d, p: 0 };
        let mut u = unit(&mut m);
        let mut r = HeadFileReader::default();
        r.initialize(&mut u, 6);
        assert_eq!(r.nlay, 2);
        assert_eq!(r.lines.len(), 2);
        assert!(r.read_record(&mut u, true));
        assert_eq!(r.head, [1.0, -1.0]);
        assert_eq!(r.header().pos, 1);
        assert_eq!(r.header().size, 52);
        assert_eq!(r.base.headernext.unwrap().kstp, 1);
        assert!(r.read_record(&mut u, true));
        assert!(r.read_record(&mut u, true));
        assert!(r.base.endoffile);
        assert!(r.base.headernext.is_none());
        assert!(!r.read_record(&mut u, true));
        r.build_index(&mut u, i64::MAX);
        assert_eq!(r.base.nrecords, 3);
        assert_eq!(r.base.record_positions, [1, 69, 137]);
        assert_eq!(r.base.seek_to_index(&mut u, 3), Ok(()));
        assert!(r.read_record(&mut u, true));
        assert_eq!(r.head, [3.0, -3.0]);
    }
}
