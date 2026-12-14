//! Records of the binary head and budget files read back by a simulation
//! (BinaryFileReader.f90).
//!
//! The bytes come from a Fortran unit through the routines of a `Unit`, so
//! the file stays positioned where the Fortran expects it; the records are
//! decoded, scanned, and indexed here. A scan of the file (initialize,
//! build_index) skips the values of head arrays and flows rather than
//! reading them, since only the headers and lists are needed.

pub mod ffi;

use std::ffi::c_void;

/// Reads `n` bytes from unit `iu` into `buf` and returns the iostat (below
/// zero at the end of the file); with `fatal` a failed read stops the run.
pub type ReadBytesFn =
    extern "C" fn(ctx: *mut c_void, iu: i32, buf: *mut u8, n: i64, fatal: i32) -> i32;
/// The position (1-based) of the next byte of unit `iu`.
pub type PosFn = extern "C" fn(ctx: *mut c_void, iu: i32) -> i64;
/// Position unit `iu` at byte `pos` (1-based) and return the iostat.
pub type SeekFn = extern "C" fn(ctx: *mut c_void, iu: i32, pos: i64) -> i32;
/// Rewind unit `iu`.
pub type RewindFn = extern "C" fn(ctx: *mut c_void, iu: i32);

/// A file opened for stream access, read through the routines of its owner.
pub struct Unit {
    pub ctx: *mut c_void,
    pub iu: i32,
    pub read: ReadBytesFn,
    pub pos: PosFn,
    pub seek: SeekFn,
    pub rewind: RewindFn,
}

impl Unit {
    /// Read `buf.len()` bytes; the iostat.
    pub fn read(&mut self, buf: &mut [u8], fatal: bool) -> i32 {
        if buf.is_empty() {
            return 0;
        }
        (self.read)(
            self.ctx,
            self.iu,
            buf.as_mut_ptr(),
            buf.len() as i64,
            fatal as i32,
        )
    }

    /// Read bytes that must be there.
    pub fn read_all(&mut self, buf: &mut [u8]) {
        self.read(buf, true);
    }

    /// Read doubles that must be there, or skip them if not `data`.
    pub fn read_f64s(&mut self, n: usize, data: bool) -> Vec<f64> {
        if !data {
            let p = self.pos();
            self.seek(p + 8 * n as i64);
            return Vec::new();
        }
        let mut b = vec![0u8; n * 8];
        self.read_all(&mut b);
        let mut v = vec![0.0; n];
        for (i, x) in v.iter_mut().enumerate() {
            *x = f64_at(&b, i * 8);
        }
        v
    }

    pub fn pos(&mut self) -> i64 {
        (self.pos)(self.ctx, self.iu)
    }

    pub fn seek(&mut self, pos: i64) -> i32 {
        (self.seek)(self.ctx, self.iu, pos)
    }

    pub fn rewind(&mut self) {
        (self.rewind)(self.ctx, self.iu)
    }
}

pub fn i32_at(b: &[u8], k: usize) -> i32 {
    i32::from_ne_bytes([b[k], b[k + 1], b[k + 2], b[k + 3]])
}

pub fn f64_at(b: &[u8], k: usize) -> f64 {
    let mut a = [0u8; 8];
    a.copy_from_slice(&b[k..k + 8]);
    f64::from_ne_bytes(a)
}

pub fn text_at(b: &[u8], k: usize) -> [u8; 16] {
    let mut a = [0u8; 16];
    a.copy_from_slice(&b[k..k + 16]);
    a
}

pub const BLANK16: [u8; 16] = [b' '; 16];

/// The header of a head or budget file record; the head file fields and the
/// budget file fields are each set only by their own reader.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Header {
    /// position (1-based) and size in bytes
    pub pos: i64,
    pub size: i64,
    pub kper: i32,
    pub kstp: i32,
    pub pertim: f64,
    pub totim: f64,
    /// head file text, or budget term text
    pub text: [u8; 16],
    pub ncol: i32,
    pub nrow: i32,
    pub ilay: i32,
    pub nval: i32,
    pub idum1: i32,
    pub idum2: i32,
    pub imeth: i32,
    pub delt: f64,
    pub srcmodelname: [u8; 16],
    pub srcpackagename: [u8; 16],
    pub dstmodelname: [u8; 16],
    pub dstpackagename: [u8; 16],
    pub ndat: i32,
    pub naux: i32,
    pub nlist: i32,
}

impl Header {
    /// A header at the start of the file.
    pub fn new() -> Self {
        Header {
            pos: 1,
            size: 0,
            kper: 0,
            kstp: 0,
            pertim: 0.0,
            totim: 0.0,
            text: BLANK16,
            ncol: 0,
            nrow: 0,
            ilay: 0,
            nval: 0,
            idum1: 0,
            idum2: 0,
            imeth: 0,
            delt: 0.0,
            srcmodelname: BLANK16,
            srcpackagename: BLANK16,
            dstmodelname: BLANK16,
            dstpackagename: BLANK16,
            ndat: 0,
            naux: 0,
            nlist: 0,
        }
    }
}

impl Default for Header {
    fn default() -> Self {
        Header::new()
    }
}

/// Why the file could not be positioned at a record.
#[derive(Debug, PartialEq)]
pub enum SeekError {
    NotIndexed,
    Position,
}

/// The position in a binary file and its index of records.
pub struct BinaryFileReader {
    pub nrecords: i32,
    pub indexed: bool,
    pub endoffile: bool,
    /// record start positions (1-based)
    pub record_positions: Vec<i64>,
    pub header: Header,
    /// the time step of the next record, if there is one
    pub headernext: Option<Header>,
    /// position just past the last record read
    pub record_end: i64,
}

impl BinaryFileReader {
    pub fn new() -> Self {
        BinaryFileReader {
            nrecords: 0,
            indexed: false,
            endoffile: false,
            record_positions: Vec::new(),
            header: Header::new(),
            headernext: Some(Header::new()),
            record_end: 0,
        }
    }

    /// Rewind the file to the beginning (rewind).
    pub fn rewind(&mut self, u: &mut Unit) {
        u.rewind();
        self.header = Header::new();
        self.headernext = Some(Header::new());
        self.endoffile = false;
    }

    /// Read the time step of the next record, if any, and return to its
    /// start (peek_record).
    pub fn peek_record(&mut self, u: &mut Unit) {
        let pos = u.pos();
        self.record_end = pos;
        if self.endoffile {
            return;
        }
        let next = self.headernext.get_or_insert_with(Header::new);
        next.pos = pos;
        let mut b = [0u8; 8];
        let iostat = u.read(&mut b, false);
        if iostat == 0 {
            next.kstp = i32_at(&b, 0);
            next.kper = i32_at(&b, 4);
            u.seek(pos);
        } else if iostat < 0 {
            self.endoffile = true;
            self.headernext = None;
        }
    }

    /// Start indexing: forget the index and rewind.
    pub fn start_index(&mut self, u: &mut Unit) {
        self.indexed = false;
        self.nrecords = 0;
        self.rewind(u);
        self.record_positions.clear();
    }

    /// Position the file at the start of record `index` (1-based), or mark
    /// the end of the file if there is no such record (seek_to_index).
    pub fn seek_to_index(&mut self, u: &mut Unit, index: i32) -> Result<(), SeekError> {
        if !self.indexed {
            return Err(SeekError::NotIndexed);
        }
        if index < 1 || index > self.nrecords {
            self.endoffile = true;
            return Ok(());
        }
        if u.seek(self.record_positions[index as usize - 1]) != 0 {
            return Err(SeekError::Position);
        }
        if self.headernext.is_none() {
            self.headernext = Some(Header::new());
        }
        self.endoffile = false;
        Ok(())
    }
}

impl Default for BinaryFileReader {
    fn default() -> Self {
        BinaryFileReader::new()
    }
}

#[cfg(test)]
pub mod tests {
    use super::*;

    /// A file in memory and its position (0-based).
    pub struct Mem {
        pub data: Vec<u8>,
        pub p: usize,
    }

    extern "C" fn read(ctx: *mut c_void, _iu: i32, buf: *mut u8, n: i64, fatal: i32) -> i32 {
        let m = unsafe { &mut *(ctx as *mut Mem) };
        let n = n as usize;
        if m.p + n > m.data.len() {
            assert!(fatal == 0, "read past the end of the file");
            m.p = m.data.len();
            return -1;
        }
        let out = unsafe { std::slice::from_raw_parts_mut(buf, n) };
        out.copy_from_slice(&m.data[m.p..m.p + n]);
        m.p += n;
        0
    }

    extern "C" fn pos(ctx: *mut c_void, _iu: i32) -> i64 {
        let m = unsafe { &*(ctx as *mut Mem) };
        m.p as i64 + 1
    }

    extern "C" fn seek(ctx: *mut c_void, _iu: i32, pos: i64) -> i32 {
        let m = unsafe { &mut *(ctx as *mut Mem) };
        m.p = pos as usize - 1;
        0
    }

    extern "C" fn rewind(ctx: *mut c_void, _iu: i32) {
        let m = unsafe { &mut *(ctx as *mut Mem) };
        m.p = 0;
    }

    /// A unit reading `m`.
    pub fn unit(m: &mut Mem) -> Unit {
        Unit {
            ctx: m as *mut Mem as *mut c_void,
            iu: 0,
            read,
            pos,
            seek,
            rewind,
        }
    }

    pub fn put_i32(d: &mut Vec<u8>, v: i32) {
        d.extend_from_slice(&v.to_ne_bytes());
    }

    pub fn put_f64(d: &mut Vec<u8>, v: f64) {
        d.extend_from_slice(&v.to_ne_bytes());
    }

    pub fn put_text(d: &mut Vec<u8>, s: &str) {
        let mut t = [b' '; 16];
        let b = s.as_bytes();
        t[16 - b.len()..].copy_from_slice(b);
        d.extend_from_slice(&t);
    }
}
