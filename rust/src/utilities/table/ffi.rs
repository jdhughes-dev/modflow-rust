//! C entry points for TableModule.
//!
//! # Safety
//! A handle comes from `table_rs_new` and is freed by `table_rs_destroy`;
//! each string is `len` bytes.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{OUT_BLANK, OUT_FLUSH, OUT_LINE, OUT_TITLE, Table, TableOptions};
use crate::utilities::input_output::ffi::{flush_unit, write_line};

/// A table with the unit its records are written to.
pub struct TableHandle {
    t: Table,
    iout: i32,
}

unsafe fn text<'a>(s: *const u8, len: i32) -> &'a [u8] {
    if s.is_null() || len <= 0 {
        &[]
    } else {
        unsafe { std::slice::from_raw_parts(s, len as usize) }
    }
}

/// Write the queued records.
fn flush(h: &mut TableHandle) {
    write_records(&mut h.t, h.iout);
}

/// Write the records table `t` queued to unit `iout`.
pub(crate) fn write_records(t: &mut Table, iout: i32) {
    for (kind, line) in t.out.drain(..) {
        let indented = || [b" ".as_slice(), &line].concat();
        match kind {
            OUT_LINE => write_line(iout, &indented()),
            OUT_TITLE => {
                write_line(iout, b"");
                write_line(iout, &indented());
            }
            OUT_BLANK => {
                write_line(iout, b"");
                write_line(iout, b"");
            }
            OUT_FLUSH => flush_unit(iout),
            _ => {}
        }
    }
}

/// 0, or the column number of an entry the table has no room for.
fn status(h: &mut TableHandle, r: Result<(), usize>) -> i32 {
    flush(h);
    match r {
        Ok(()) => 0,
        Err(j) => j as i32,
    }
}

/// A table (see `Table::new` and `TableOptions`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn table_rs_new(
    title: *const u8,
    ltitle: i32,
    maxbound: i32,
    ntableterm: i32,
    iout: i32,
    transient: i32,
    lineseparator: i32,
    sep: u8,
    finalize: i32,
) -> *mut TableHandle {
    let o = TableOptions {
        maxbound,
        ntableterm: ntableterm.max(0) as usize,
        transient: transient != 0,
        lineseparator: lineseparator != 0,
        sep,
        finalize: finalize != 0,
    };
    let t = Table::new(unsafe { text(title, ltitle) }, o);
    Box::into_raw(Box::new(TableHandle { t, iout }))
}

/// Free a table.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn table_rs_destroy(h: *mut TableHandle) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Add a column (see `Table::initialize_column`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn table_rs_initialize_column(
    h: &mut TableHandle,
    s: *const u8,
    len: i32,
    width: i32,
    alignment: i32,
) -> i32 {
    let r =
        h.t.initialize_column(unsafe { text(s, len) }, width as usize, alignment);
    status(h, r)
}

/// Add an integer entry.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_add_integer(h: &mut TableHandle, ival: i32) -> i32 {
    let r = h.t.add_integer(ival);
    status(h, r)
}

/// Add a long integer entry.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_add_long_integer(h: &mut TableHandle, ival: i64) -> i32 {
    let r = h.t.add_long_integer(ival);
    status(h, r)
}

/// Add a real entry.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_add_real(h: &mut TableHandle, rval: f64) -> i32 {
    let r = h.t.add_real(rval);
    status(h, r)
}

/// Add a string entry.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn table_rs_add_string(h: &mut TableHandle, s: *const u8, len: i32) -> i32 {
    let r = h.t.add_string(unsafe { text(s, len) });
    status(h, r)
}

/// Add the words of a line as entries.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn table_rs_line_to_columns(
    h: &mut TableHandle,
    s: *const u8,
    len: i32,
) -> i32 {
    let r = h.t.line_to_columns(unsafe { text(s, len) });
    status(h, r)
}

/// End the table.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_finalize_table(h: &mut TableHandle) {
    h.t.finalize_table();
    flush(h);
}

/// Write a separator line and `iextra` pairs of blank lines.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_print_separator(h: &mut TableHandle, iextra: i32) {
    h.t.print_separator(iextra);
    flush(h);
}

/// Set the number of rows and start a new table.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_set_maxbound(h: &mut TableHandle, maxbound: i32) {
    h.t.set_maxbound(maxbound);
}

/// Set the period and step of the title.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_set_kstpkper(h: &mut TableHandle, kstp: i32, kper: i32) {
    h.t.kstp = kstp;
    h.t.kper = kper;
}

/// Set the title.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn table_rs_set_title(h: &mut TableHandle, s: *const u8, len: i32) {
    h.t.title = unsafe { text(s, len) }.to_vec();
}

/// Set the unit the table is written to.
#[unsafe(no_mangle)]
pub extern "C" fn table_rs_set_iout(h: &mut TableHandle, iout: i32) {
    h.iout = iout;
}
