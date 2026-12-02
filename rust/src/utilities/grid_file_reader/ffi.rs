//! C entry points for GridFileReaderModule.
//!
//! # Safety
//! A handle comes from `gfr_rs_new` and is freed by `gfr_rs_destroy`; a
//! text argument holds the length its call gives.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_void;

use super::{GridFileReader, HeaderError, IntWordFn};
use crate::utilities::binary_file_reader::{PosFn, ReadBytesFn, RewindFn, SeekFn, Unit};

/// A grid file reader and the Fortran unit it reads.
pub struct Reader {
    pub unit: Unit,
    pub grid: GridFileReader,
    /// the first word of a file that does not begin with GRID
    pub found: Vec<u8>,
}

/// A reader reading through the given routines.
#[unsafe(no_mangle)]
pub extern "C" fn gfr_rs_new(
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
    Box::into_raw(Box::new(Reader {
        unit,
        grid: GridFileReader::default(),
        found: Vec::new(),
    }))
}

/// Free a reader.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gfr_rs_destroy(h: *mut Reader) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Read the header of unit `iu`: 0, or 1 if the file does not begin with
/// GRID, and the length of the word found instead in `nfound`.
#[unsafe(no_mangle)]
pub extern "C" fn gfr_rs_read_header(
    h: &mut Reader,
    iu: i32,
    int_word: IntWordFn,
    nfound: &mut i32,
) -> i32 {
    h.unit.iu = iu;
    *nfound = 0;
    match h.grid.read_header(&mut h.unit, int_word) {
        Ok(()) => 0,
        Err(HeaderError::NotGrid(w)) => {
            *nfound = w.len() as i32;
            h.found = w;
            1
        }
    }
}

/// The word found in place of GRID (`nfound` bytes).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gfr_rs_found(h: &Reader, word: *mut u8) {
    unsafe { std::ptr::copy_nonoverlapping(h.found.as_ptr(), word, h.found.len()) }
}

/// The grid type (10 bytes), version, and number of variables.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gfr_rs_meta(
    h: &Reader,
    grid_type: *mut u8,
    version: &mut i32,
    ntxt: &mut i32,
) {
    unsafe { std::ptr::copy_nonoverlapping(h.grid.grid_type.as_ptr(), grid_type, 10) }
    *version = h.grid.version;
    *ntxt = h.grid.names.len() as i32;
}

/// The name (10 bytes) of the 1-based variable `ivar`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gfr_rs_name(h: &Reader, ivar: i32, name: *mut u8) {
    let n = &h.grid.names[ivar as usize - 1];
    unsafe { std::ptr::copy_nonoverlapping(n.as_ptr(), name, 10) }
}

/// The 1-based index of the variable named by `n` bytes of `name`, or 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gfr_rs_lookup(h: &Reader, name: *const u8, n: i32) -> i32 {
    let name = unsafe { std::slice::from_raw_parts(name, n.max(0) as usize) };
    h.grid.lookup(name)
}

/// The rank, type, position (1-based), and number of values of the 1-based
/// variable `ivar`.
#[unsafe(no_mangle)]
pub extern "C" fn gfr_rs_var(
    h: &Reader,
    ivar: i32,
    ndim: &mut i32,
    typ: &mut i32,
    pos: &mut i64,
    nvals: &mut i32,
) {
    let k = ivar as usize;
    *ndim = h.grid.ndims[k - 1];
    *typ = h.grid.typs[k - 1];
    *pos = h.grid.pos[k - 1];
    *nvals = h.grid.nvals(k);
}
