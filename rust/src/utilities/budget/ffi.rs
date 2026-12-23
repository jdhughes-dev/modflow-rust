//! C entry points for BudgetModule.
//!
//! A Fortran BudgetType holds a [`Budget`] made by `budget_rs_new` and
//! freed by `budget_rs_free`.
//!
//! # Safety
//! A budget handle comes from `budget_rs_new` and is not used after
//! `budget_rs_free`. Strings are passed with their lengths. A text buffer
//! holds `cap` bytes; lines are written to it separated by newlines.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Budget, LENBUDROWLABEL, LENBUDTXT, rate_accumulator};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// Fortran string of `n` characters at `p`.
unsafe fn text<'a>(p: *const u8, n: i32) -> &'a str {
    unsafe { std::str::from_utf8(values(p, size(n))).unwrap_or("") }
}

/// Copy `s` to the buffer if it fits, and return its length.
unsafe fn put(s: &str, buf: *mut u8, cap: i32) -> i32 {
    let n = s.len();
    if n <= size(cap) {
        unsafe { values_mut(buf, n).copy_from_slice(s.as_bytes()) };
    }
    n as i32
}

/// A budget term that Rust adds (BudgetTermArgsType): the `n` rates it
/// accumulates, if any, its budget text, and its row label, when
/// `labeled` is 1.
#[repr(C)]
pub struct BudgetTermArgs {
    n: i32,
    rate: *const f64,
    labeled: i32,
    text: [u8; LENBUDTXT],
    rowlabel: [u8; LENBUDROWLABEL],
}

impl BudgetTermArgs {
    /// The budget text.
    pub fn text(&self) -> &str {
        std::str::from_utf8(&self.text).unwrap_or("")
    }

    /// The row label, if the term has one.
    pub fn rowlabel(&self) -> Option<&str> {
        (self.labeled != 0).then(|| std::str::from_utf8(&self.rowlabel).unwrap_or(""))
    }

    /// Add the term with the rates in and out of its rates to the budget.
    pub unsafe fn add_rates(&self, budget: &mut Budget) {
        let (rin, rout) = rate_accumulator(unsafe { values(self.rate, size(self.n)) });
        budget.add_entry(rin, rout, self.text(), self.rowlabel());
    }
}

/// Add each term with the rates in and out of its rates to the budget
/// (rate_accumulator, addentry); false, with none added, when their texts
/// do not match the budget's, which the Fortran reports.
pub unsafe fn add_rate_terms(budget: &mut Budget, terms: &[BudgetTermArgs]) -> bool {
    let names: Vec<&str> = terms.iter().map(|t| t.text()).collect();
    if !budget.names_match(&names) {
        return false;
    }
    for t in terms {
        unsafe { t.add_rates(budget) };
    }
    true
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

/// A new budget with no terms (budget_cr).
#[unsafe(no_mangle)]
pub extern "C" fn budget_rs_new() -> *mut Budget {
    Box::into_raw(Box::new(Budget::new()))
}

/// Free a budget (budget_da).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_free(b: *mut Budget) {
    if !b.is_null() {
        unsafe { drop(Box::from_raw(b)) }
    }
}

/// Set the size and the text of a budget (budget_df).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_define(
    b: &mut Budget,
    maxsize: i32,
    bdtype: *const u8,
    lbdtype: i32,
    bddim: *const u8,
    lbddim: i32,
    labeltitle: *const u8,
    llabeltitle: i32,
    bdzone: *const u8,
    lbdzone: i32,
) {
    unsafe {
        b.define(
            size(maxsize),
            text(bdtype, lbdtype),
            text(bddim, lbddim),
            text(labeltitle, llabeltitle),
            text(bdzone, lbdzone),
        );
    }
}

/// Clear the rates for a new set of terms (reset).
#[unsafe(no_mangle)]
pub extern "C" fn budget_rs_reset(b: &mut Budget) {
    b.reset();
}

/// Add a term (add_single_entry), with a label unless `lrowlabel` is
/// negative. Returns -1, or when the name is not the one at the same
/// position before, the length of that name, which is written to `buf`
/// if it fits.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_add_entry(
    b: &mut Budget,
    rin: f64,
    rout: f64,
    name: *const u8,
    lname: i32,
    rowlabel: *const u8,
    lrowlabel: i32,
    buf: *mut u8,
    cap: i32,
) -> i32 {
    unsafe {
        let label = if lrowlabel < 0 {
            None
        } else {
            Some(text(rowlabel, lrowlabel))
        };
        match b.add_entry(rin, rout, text(name, lname), label) {
            Some(expected) => put(&expected, buf, cap),
            None => -1,
        }
    }
}

/// Number of terms added since the last reset.
#[unsafe(no_mangle)]
pub extern "C" fn budget_rs_nterms(b: &Budget) -> i32 {
    b.nterms() as i32
}

/// Add this time step's volumes to the cumulative volumes (finalize_step).
#[unsafe(no_mangle)]
pub extern "C" fn budget_rs_finalize_step(b: &mut Budget, delt: f64) {
    b.finalize_step(delt);
}

/// Lines of the budget table (budget_ot); return the length of the text,
/// which is written only if it fits. The table counts as written only
/// when it is.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_table(
    b: &mut Budget,
    kstp: i32,
    kper: i32,
    buf: *mut u8,
    cap: i32,
) -> i32 {
    let written = b.written_once;
    let n = unsafe { put(&b.table(kstp, kper).join("\n"), buf, cap) };
    if n > cap {
        b.written_once = written;
    }
    n
}

/// Header of the budget CSV file; return its length, as budget_rs_table.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_csv_header(b: &Budget, buf: *mut u8, cap: i32) -> i32 {
    unsafe { put(&b.csv_header(), buf, cap) }
}

/// A row of the budget CSV file; return its length, as budget_rs_table.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn budget_rs_csv_row(b: &Budget, totim: f64, buf: *mut u8, cap: i32) -> i32 {
    unsafe { put(&b.csv_row(totim), buf, cap) }
}
