//! C entry points for BudgetModule.
//!
//! # Safety
//! `vbvl` holds four values for each of the `nterms` terms, `vbnm` a
//! 16-character name and `rowlabel` a `lenrow`-character label for each
//! (labels are not read unless `labeled`), and the other strings their
//! lengths given here. A text buffer holds `cap` bytes; lines are written
//! to it separated by newlines.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Text, csv_header, csv_row, finalize_step, rate_accumulator, table};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

const LENBUDTXT: usize = 16;

/// Fortran string of `n` characters at `p`.
unsafe fn text<'a>(p: *const u8, n: usize) -> &'a str {
    unsafe { std::str::from_utf8(values(p, n)).unwrap_or("") }
}

/// Fixed-length strings stored one after another.
unsafe fn strings<'a>(p: *const u8, len: usize, n: usize) -> Vec<&'a str> {
    unsafe {
        values(p, len * n)
            .chunks(len)
            .map(|c| std::str::from_utf8(c).unwrap_or(""))
            .collect()
    }
}

/// Copy `s` to the buffer if it fits, and return its length.
unsafe fn put(s: &str, buf: *mut u8, cap: i32) -> i32 {
    let n = s.len();
    if n <= size(cap) {
        unsafe { values_mut(buf, n).copy_from_slice(s.as_bytes()) };
    }
    n as i32
}

/// Sum of the inflows and of the outflows of `n` flows.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_rate_accumulator(
    n: i32,
    flow: *const f64,
    rin: *mut f64,
    rout: *mut f64,
) {
    unsafe {
        (*rin, *rout) = rate_accumulator(values(flow, size(n)));
    }
}

/// Add this time step's volumes to the cumulative volumes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_finalize_step(nterms: i32, vbvl: *mut [f64; 4], delt: f64) {
    unsafe { finalize_step(values_mut(vbvl, size(nterms)), delt) }
}

/// Text of a budget.
unsafe fn budget_text<'a>(
    nterms: usize,
    labeled: i32,
    vbnm: *const u8,
    rowlabel: *const u8,
    lenrow: i32,
    strs: [(*const u8, i32); 4],
) -> Text<'a> {
    let labeled = labeled != 0;
    unsafe {
        Text {
            names: strings(vbnm, LENBUDTXT, nterms),
            rowlabels: if labeled {
                strings(rowlabel, size(lenrow), nterms)
            } else {
                Vec::new()
            },
            labeled,
            bdtype: text(strs[0].0, size(strs[0].1)),
            bddim: text(strs[1].0, size(strs[1].1)),
            labeltitle: text(strs[2].0, size(strs[2].1)),
            bdzone: text(strs[3].0, size(strs[3].1)),
        }
    }
}

/// Lines of the budget table and the percent discrepancy of the rates;
/// return the length of the text, which is written only if it fits.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_table(
    nterms: i32,
    labeled: i32,
    vbvl: *const [f64; 4],
    vbnm: *const u8,
    rowlabel: *const u8,
    lenrow: i32,
    bdtype: *const u8,
    lbdtype: i32,
    bddim: *const u8,
    lbddim: i32,
    labeltitle: *const u8,
    llabeltitle: i32,
    bdzone: *const u8,
    lbdzone: i32,
    kstp: i32,
    kper: i32,
    budperc: *mut f64,
    buf: *mut u8,
    cap: i32,
) -> i32 {
    let nterms = size(nterms);
    unsafe {
        let t = budget_text(
            nterms,
            labeled,
            vbnm,
            rowlabel,
            lenrow,
            [
                (bdtype, lbdtype),
                (bddim, lbddim),
                (labeltitle, llabeltitle),
                (bdzone, lbdzone),
            ],
        );
        let (lines, pdiff) = table(values(vbvl, nterms), &t, kstp, kper);
        *budperc = pdiff;
        put(&lines.join("\n"), buf, cap)
    }
}

/// Header of the budget CSV file; return its length, as budget_rs_table.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_csv_header(
    nterms: i32,
    labeled: i32,
    vbnm: *const u8,
    rowlabel: *const u8,
    lenrow: i32,
    buf: *mut u8,
    cap: i32,
) -> i32 {
    unsafe {
        let none = (std::ptr::null(), 0);
        let t = budget_text(size(nterms), labeled, vbnm, rowlabel, lenrow, [none; 4]);
        put(&csv_header(&t), buf, cap)
    }
}

/// A row of the budget CSV file; return its length, as budget_rs_table.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_csv_row(
    nterms: i32,
    totim: f64,
    vbvl: *const [f64; 4],
    buf: *mut u8,
    cap: i32,
) -> i32 {
    unsafe { put(&csv_row(totim, values(vbvl, size(nterms))), buf, cap) }
}
