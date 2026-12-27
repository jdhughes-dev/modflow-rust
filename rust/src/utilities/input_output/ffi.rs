//! C entry points for the binary output files of InputOutputModule that
//! Rust opens and writes, and the one way Rust writes a line to any output
//! file, its own or one the Fortran opened, such as a listing file
//! ([`write_line`]).
//!
//! # Safety
//! Each text is given with its length in bytes, `auxtxt` holds `naux`
//! names of 16 bytes, and each array the number of values given with it.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::os::raw::c_char;
use std::slice::from_raw_parts;
use std::sync::{LazyLock, Mutex};

use super::{
    BinaryUnits, write_list_entry, write_ubdsv1, write_ubdsv4, write_ubdsv06, write_ulasav,
};

/// The binary output files of the hybrid's single simulation.
static UNITS: LazyLock<Mutex<BinaryUnits>> = LazyLock::new(|| Mutex::new(BinaryUnits::default()));

/// The Fortran routine that writes `len` bytes of `line` as a line to a
/// unit the Fortran opened, or flushes the unit when `len` is negative.
pub type FortranWriteLine = extern "C" fn(iu: i32, line: *const u8, len: i32);

/// The Fortran's line writer, which it gives when it opens its first file.
static FORTRAN_WRITE: Mutex<Option<FortranWriteLine>> = Mutex::new(None);

/// Give Rust the Fortran's line writer.
#[unsafe(no_mangle)]
pub extern "C" fn output_rs_set_writer(f: FortranWriteLine) {
    *FORTRAN_WRITE.lock().unwrap() = Some(f);
}

/// Write `line` as a line to unit `iu`: to the file Rust holds for the
/// unit, or through the Fortran to a unit it opened, such as a listing
/// file. Nothing is written for a unit below 1 or without a writer (in the
/// Rust tests).
pub(crate) fn write_line(iu: i32, line: &[u8]) {
    if iu <= 0 || write_bytes(iu, line, true, false) == 0 {
        return;
    }
    let f = *FORTRAN_WRITE.lock().unwrap();
    if let Some(f) = f {
        f(iu, line.as_ptr(), line.len() as i32);
    }
}

/// Flush unit `iu`, as for [`write_line`].
pub(crate) fn flush_unit(iu: i32) {
    if iu <= 0 || write_bytes(iu, &[], false, true) == 0 {
        return;
    }
    let f = *FORTRAN_WRITE.lock().unwrap();
    if let Some(f) = f {
        f(iu, std::ptr::null(), -1);
    }
}

/// The bytes of a Fortran text of `n` characters at `p`.
unsafe fn text<'a>(p: *const c_char, n: i32) -> &'a [u8] {
    if p.is_null() || n <= 0 {
        &[]
    } else {
        unsafe { from_raw_parts(p as *const u8, n as usize) }
    }
}

/// `n` values at `p`.
unsafe fn reals<'a>(p: *const f64, n: i32) -> &'a [f64] {
    if p.is_null() || n <= 0 {
        &[]
    } else {
        unsafe { from_raw_parts(p, n as usize) }
    }
}

/// Run `f` with the writer of `unit`; 0 when it succeeds, 1 when the unit
/// is not Rust's or the write fails.
fn with_unit(unit: i32, f: impl FnOnce(&mut BufWriter<File>) -> io::Result<()>) -> i32 {
    let mut units = UNITS.lock().unwrap();
    match units.out(unit) {
        Some(w) => f(w).map_or(1, |_| 0),
        None => 1,
    }
}

/// Run `f` with the writer of `unit`, then flush and close the file; 0 when
/// it succeeds, 1 when the unit is not Rust's or a write fails.
pub(crate) fn write_and_close(
    unit: i32,
    f: impl FnOnce(&mut BufWriter<File>) -> io::Result<()>,
) -> i32 {
    let mut units = UNITS.lock().unwrap();
    let status = match units.out(unit) {
        Some(w) => f(w).map_or(1, |_| 0),
        None => 1,
    };
    let closed = units.close(unit).map_or(1, |_| 0);
    status.max(closed)
}

/// Write `bytes` to the file Rust holds for `unit`, then a new line when
/// `end_line`, then flush when `flush`; 0 when written, 1 when the unit is
/// not Rust's or the write fails.
pub(crate) fn write_bytes(unit: i32, bytes: &[u8], end_line: bool, flush: bool) -> i32 {
    with_unit(unit, |w| {
        w.write_all(bytes)?;
        if end_line {
            w.write_all(b"\n")?;
        }
        if flush {
            w.flush()?;
        }
        Ok(())
    })
}

/// Write the line `text` (`len` bytes) to the file Rust holds for unit
/// `iu`; 0 when written, 1 otherwise.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn output_rs_write_line(iu: i32, text: *const c_char, len: i32) -> i32 {
    write_bytes(iu, unsafe { self::text(text, len) }, true, false)
}

/// Create the file `fname` (`len` bytes) for unit `iu`; 0 when it is
/// open, otherwise 1, with the unit that holds the file already written to
/// `iuop` (-1 for none).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn output_rs_open(
    iu: i32,
    fname: *const c_char,
    len: i32,
    iuop: &mut i32,
) -> i32 {
    let path = String::from_utf8_lossy(unsafe { text(fname, len) }).into_owned();
    let mut units = UNITS.lock().unwrap();
    *iuop = units.unit_of(&path).unwrap_or(-1);
    if *iuop >= 0 {
        return 1;
    }
    units.open(iu, &path).map_or(1, |_| 0)
}

/// 1 when Rust holds unit `iu`, otherwise 0.
#[unsafe(no_mangle)]
pub extern "C" fn output_rs_is_open(iu: i32) -> i32 {
    UNITS.lock().unwrap().is_open(iu) as i32
}

/// Flush and close every file Rust holds; 0 when all were written.
#[unsafe(no_mangle)]
pub extern "C" fn output_rs_close_all() -> i32 {
    UNITS.lock().unwrap().close_all().map_or(1, |_| 0)
}

/// Write a layer of a dependent-variable file (ulasav).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn output_rs_ulasav(
    ichn: i32,
    buf: *const f64,
    txt: *const c_char,
    ltxt: i32,
    kstp: i32,
    kper: i32,
    pertim: f64,
    totim: f64,
    ncol: i32,
    nrow: i32,
    ilay: i32,
) -> i32 {
    let (buf, txt) = unsafe { (reals(buf, ncol * nrow), text(txt, ltxt)) };
    with_unit(ichn, |w| {
        write_ulasav(w, buf, txt, kstp, kper, pertim, totim, ncol, nrow, ilay)
    })
}

/// Write a full-grid budget record (ubdsv1).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn output_rs_ubdsv1(
    ibdchn: i32,
    kstp: i32,
    kper: i32,
    txt: *const c_char,
    ltxt: i32,
    ncol: i32,
    nrow: i32,
    nlay: i32,
    delt: f64,
    pertim: f64,
    totim: f64,
    buff: *const f64,
    nbuff: i32,
) -> i32 {
    let (txt, buff) = unsafe { (text(txt, ltxt), reals(buff, nbuff)) };
    with_unit(ibdchn, |w| {
        write_ubdsv1(
            w,
            kstp,
            kper,
            txt,
            [ncol, nrow, nlay],
            [delt, pertim, totim],
            buff,
        )
    })
}

/// Write the header of a list budget record between two models' packages
/// (ubdsv06); `names` holds the four names of `lnames` bytes each.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn output_rs_ubdsv06(
    ibdchn: i32,
    kstp: i32,
    kper: i32,
    txt: *const c_char,
    ltxt: i32,
    m1: *const c_char,
    lm1: i32,
    p1: *const c_char,
    lp1: i32,
    m2: *const c_char,
    lm2: i32,
    p2: *const c_char,
    lp2: i32,
    naux: i32,
    auxtxt: *const c_char,
    ncol: i32,
    nrow: i32,
    nlay: i32,
    nlist: i32,
    delt: f64,
    pertim: f64,
    totim: f64,
) -> i32 {
    unsafe {
        let names = [text(m1, lm1), text(p1, lp1), text(m2, lm2), text(p2, lp2)];
        let (txt, aux) = (text(txt, ltxt), text(auxtxt, 16 * naux));
        with_unit(ibdchn, |w| {
            write_ubdsv06(
                w,
                kstp,
                kper,
                txt,
                names,
                aux,
                naux,
                [ncol, nrow, nlay],
                nlist,
                [delt, pertim, totim],
            )
        })
    }
}

/// Write the header of a list budget record (UBDSV4).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn output_rs_ubdsv4(
    ibdchn: i32,
    kstp: i32,
    kper: i32,
    txt: *const c_char,
    ltxt: i32,
    naux: i32,
    auxtxt: *const c_char,
    ncol: i32,
    nrow: i32,
    nlay: i32,
    nlist: i32,
    delt: f64,
    pertim: f64,
    totim: f64,
) -> i32 {
    let (txt, aux) = unsafe { (text(txt, ltxt), text(auxtxt, 16 * naux)) };
    with_unit(ibdchn, |w| {
        write_ubdsv4(
            w,
            kstp,
            kper,
            txt,
            aux,
            naux,
            [ncol, nrow, nlay],
            nlist,
            [delt, pertim, totim],
        )
    })
}

/// Write an entry of a list budget record (UBDSVB, ubdsvc, ubdsvd): the
/// `nid` cell numbers `ids`, the flow, and the `naux` auxiliary values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn output_rs_list_entry(
    ibdchn: i32,
    nid: i32,
    ids: *const i32,
    q: f64,
    naux: i32,
    aux: *const f64,
) -> i32 {
    let ids = if ids.is_null() || nid <= 0 {
        &[][..]
    } else {
        unsafe { from_raw_parts(ids, nid as usize) }
    };
    let aux = unsafe { reals(aux, naux) };
    with_unit(ibdchn, |w| write_list_entry(w, ids, q, aux))
}
