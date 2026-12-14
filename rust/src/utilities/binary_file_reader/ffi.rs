//! C entry points for BinaryFileReaderModule, HeadFileReaderModule, and
//! BudgetFileReaderModule.
//!
//! # Safety
//! A handle comes from `bfr_rs_new` and is freed by `bfr_rs_destroy`; an
//! output array holds the length its query returned.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_void;

use super::{BinaryFileReader, Header, PosFn, ReadBytesFn, RewindFn, SeekError, SeekFn, Unit};
use crate::model::model_utilities::boundary_package::ffi::values_mut;
use crate::utilities::budget_file_reader::{BudgetFileReader, InvalidMethod};
use crate::utilities::head_file_reader::HeadFileReader;

/// Fortran routine that writes `nchar` bytes of `line` to unit `iout`.
pub type WriteLineFn = extern "C" fn(iout: i32, line: *const u8, nchar: i32);

/// Kinds of reader.
pub const HEAD: i32 = 1;
pub const BUDGET: i32 = 2;

/// Arrays copied to the Fortran.
pub const A_HEAD: i32 = 1;
pub const A_FLOWJA: i32 = 2;
pub const A_FLOW: i32 = 3;
pub const A_AUXVAR: i32 = 4;
pub const A_NODESRC: i32 = 5;
pub const A_NODEDST: i32 = 6;
pub const A_IMETH: i32 = 7;
pub const A_NAUX: i32 = 8;
pub const A_POSITIONS: i32 = 9;
pub const T_BUDTXT: i32 = 1;
pub const T_DSTPACKAGE: i32 = 2;
pub const T_AUXTXT: i32 = 3;
pub const T_HEADER_AUXTXT: i32 = 4;

/// A head or budget file reader (one for each file, so the size of the
/// larger does not matter).
#[allow(clippy::large_enum_variant)]
pub enum Kind {
    Head(HeadFileReader),
    Budget(BudgetFileReader),
}

/// A reader and the Fortran unit it reads.
pub struct Reader {
    pub unit: Unit,
    pub kind: Kind,
}

impl Reader {
    fn base(&mut self) -> &mut BinaryFileReader {
        match &mut self.kind {
            Kind::Head(r) => &mut r.base,
            Kind::Budget(r) => &mut r.base,
        }
    }

    fn lines(&mut self) -> Vec<String> {
        match &mut self.kind {
            Kind::Head(r) => std::mem::take(&mut r.lines),
            Kind::Budget(r) => std::mem::take(&mut r.lines),
        }
    }
}

fn write_lines(h: &mut Reader, iout: i32, write: WriteLineFn) {
    for l in h.lines() {
        write(iout, l.as_ptr(), l.len() as i32);
    }
}

fn status(r: Result<i32, InvalidMethod>) -> i32 {
    r.unwrap_or(-1)
}

/// A reader of kind HEAD or BUDGET, reading through the given routines.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_new(
    kind: i32,
    read: ReadBytesFn,
    pos: PosFn,
    seek: SeekFn,
    rewind: RewindFn,
) -> *mut Reader {
    let unit = Unit {
        ctx: std::ptr::null_mut::<c_void>(),
        iu: 0,
        read,
        pos,
        seek,
        rewind,
    };
    let kind = if kind == HEAD {
        Kind::Head(HeadFileReader::default())
    } else {
        Kind::Budget(BudgetFileReader::default())
    };
    Box::into_raw(Box::new(Reader { unit, kind }))
}

/// Free a reader.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bfr_rs_destroy(h: *mut Reader) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Rewind the file.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_rewind(h: &mut Reader, iu: i32) {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    match kind {
        Kind::Head(r) => r.rewind(unit),
        Kind::Budget(r) => r.rewind(unit),
    }
}

/// Read the time step of the next record.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_peek_record(h: &mut Reader, iu: i32) {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    match kind {
        Kind::Head(r) => r.base.peek_record(unit),
        Kind::Budget(r) => r.base.peek_record(unit),
    }
}

/// Read the next header: 1 if read, 0 if none, -1 for an invalid budget
/// method code.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_read_header(h: &mut Reader, iu: i32) -> i32 {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    match kind {
        Kind::Head(r) => r.read_header(unit) as i32,
        Kind::Budget(r) => status(r.read_header(unit).map(|ok| ok as i32)),
    }
}

/// Read the next record: what it read (1 for a head record, a READ_ value
/// for a budget record), 0 if none, or -1 for an invalid method code.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_read_record(
    h: &mut Reader,
    iu: i32,
    iout: i32,
    write: WriteLineFn,
) -> i32 {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    let s = match kind {
        Kind::Head(r) => r.read_record(unit, true) as i32,
        Kind::Budget(r) => status(r.read_record(unit, iout, true)),
    };
    write_lines(h, iout, write);
    s
}

/// Scan the file for the records of a time step and rewind; for a budget
/// file `ncrbud` is set (see `BudgetFileReader::initialize`). 0, or -1 for
/// an invalid method code.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_initialize(
    h: &mut Reader,
    iu: i32,
    iout: i32,
    write: WriteLineFn,
    ncrbud: &mut i32,
) -> i32 {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    let s = match kind {
        Kind::Head(r) => {
            r.initialize(unit, iout);
            0
        }
        Kind::Budget(r) => match r.initialize(unit, iout) {
            Ok(n) => {
                *ncrbud = n;
                0
            }
            Err(_) => -1,
        },
    };
    write_lines(h, iout, write);
    s
}

/// Index the start of each record: 0, or -1 for an invalid method code.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_build_index(h: &mut Reader, iu: i32, fsize: i64) -> i32 {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    match kind {
        Kind::Head(r) => {
            r.build_index(unit, fsize);
            0
        }
        Kind::Budget(r) => status(r.build_index(unit, fsize).map(|_| 0)),
    }
}

/// Position the file at record `index`: 0, 1 if not indexed, 2 if the
/// position could not be set.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_seek_to_index(h: &mut Reader, iu: i32, index: i32) -> i32 {
    h.unit.iu = iu;
    let Reader { unit, kind } = h;
    let base = match kind {
        Kind::Head(r) => &mut r.base,
        Kind::Budget(r) => &mut r.base,
    };
    match base.seek_to_index(unit, index) {
        Ok(()) => 0,
        Err(SeekError::NotIndexed) => 1,
        Err(SeekError::Position) => 2,
    }
}

/// The headers and position flags; `inext` is 0 if there is no next
/// record header.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub extern "C" fn bfr_rs_state(
    h: &mut Reader,
    header: &mut Header,
    headernext: &mut Header,
    inext: &mut i32,
    iendoffile: &mut i32,
    nrecords: &mut i32,
    iindexed: &mut i32,
) {
    let b = h.base();
    *header = b.header;
    match b.headernext {
        Some(n) => {
            *headernext = n;
            *inext = 1;
        }
        None => *inext = 0,
    }
    *iendoffile = b.endoffile as i32;
    *nrecords = b.nrecords;
    *iindexed = b.indexed as i32;
}

/// Counts of a head file (`nlay`) or a budget file (`nbudterms`, `maxaux`,
/// `hasimeth1flowja`, and the auxiliary values per entry of auxvar).
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_counts(
    h: &mut Reader,
    nlay: &mut i32,
    nbudterms: &mut i32,
    maxaux: &mut i32,
    ihasflowja: &mut i32,
    auxvar_naux: &mut i32,
) {
    match &h.kind {
        Kind::Head(r) => *nlay = r.nlay,
        Kind::Budget(r) => {
            *nbudterms = r.nbudterms;
            *maxaux = r.maxaux;
            *ihasflowja = r.hasimeth1flowja as i32;
            *auxvar_naux = r.auxvar_naux;
        }
    }
}

fn f64_array(h: &Reader, which: i32) -> Option<&Vec<f64>> {
    match (&h.kind, which) {
        (Kind::Head(r), A_HEAD) => Some(&r.head),
        (Kind::Budget(r), A_FLOWJA) => r.flowja.as_ref(),
        (Kind::Budget(r), A_FLOW) => r.flow.as_ref(),
        (Kind::Budget(r), A_AUXVAR) => r.auxvar.as_ref(),
        _ => None,
    }
}

fn i32_array(h: &Reader, which: i32) -> Option<&Vec<i32>> {
    match (&h.kind, which) {
        (Kind::Budget(r), A_NODESRC) => r.nodesrc.as_ref(),
        (Kind::Budget(r), A_NODEDST) => r.nodedst.as_ref(),
        (Kind::Budget(r), A_IMETH) => Some(&r.imetharray),
        (Kind::Budget(r), A_NAUX) => Some(&r.nauxarray),
        _ => None,
    }
}

fn text_array(h: &Reader, which: i32) -> Option<&Vec<[u8; 16]>> {
    match (&h.kind, which) {
        (Kind::Budget(r), T_BUDTXT) => Some(&r.budtxtarray),
        (Kind::Budget(r), T_DSTPACKAGE) => Some(&r.dstpackagenamearray),
        (Kind::Budget(r), T_AUXTXT) => Some(&r.auxtxtarray),
        (Kind::Budget(r), T_HEADER_AUXTXT) => Some(&r.auxtxt),
        _ => None,
    }
}

/// Length of an array (see the A_ and T_ codes), or -1 if it has not been
/// read.
#[unsafe(no_mangle)]
pub extern "C" fn bfr_rs_array_len(h: &Reader, which: i32, itext: i32) -> i64 {
    let n = if itext != 0 {
        text_array(h, which).map(|v| v.len())
    } else if which == A_POSITIONS {
        Some(match &h.kind {
            Kind::Head(r) => r.base.record_positions.len(),
            Kind::Budget(r) => r.base.record_positions.len(),
        })
    } else if let Some(v) = f64_array(h, which) {
        Some(v.len())
    } else {
        i32_array(h, which).map(|v| v.len())
    };
    n.map_or(-1, |n| n as i64)
}

/// Copy a double array into `out`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bfr_rs_copy_f64(h: &Reader, which: i32, out: *mut f64) {
    if let Some(v) = f64_array(h, which) {
        let o = unsafe { values_mut(out, v.len()) };
        o.copy_from_slice(v);
    }
}

/// Copy an integer array into `out`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bfr_rs_copy_i32(h: &Reader, which: i32, out: *mut i32) {
    if let Some(v) = i32_array(h, which) {
        let o = unsafe { values_mut(out, v.len()) };
        o.copy_from_slice(v);
    }
}

/// Copy the record positions into `out`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bfr_rs_copy_positions(h: &Reader, out: *mut i64) {
    let v = match &h.kind {
        Kind::Head(r) => &r.base.record_positions,
        Kind::Budget(r) => &r.base.record_positions,
    };
    let o = unsafe { values_mut(out, v.len()) };
    o.copy_from_slice(v);
}

/// Copy a text array, 16 characters each, into `out`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bfr_rs_copy_text(h: &Reader, which: i32, out: *mut u8) {
    if let Some(v) = text_array(h, which) {
        let o = unsafe { values_mut(out, 16 * v.len()) };
        for (i, t) in v.iter().enumerate() {
            o[16 * i..16 * i + 16].copy_from_slice(t);
        }
    }
}
