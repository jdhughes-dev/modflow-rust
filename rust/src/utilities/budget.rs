//! Model budget table (Budget.f90).
//!
//! Each budget term holds the cumulative volume in and out and the rate in
//! and out for this time step, in that order.

pub mod ffi;

use crate::utilities::constants::{DHUNDRED, DTWO, DZERO};
use crate::utilities::fortran_format::{es, f, g0, i};
use crate::utilities::guarded_div::guarded_div;

/// Sum of the inflows and of the outflows (rate_accumulator).
pub fn rate_accumulator(flow: &[f64]) -> (f64, f64) {
    let mut rin = DZERO;
    let mut rout = DZERO;
    for &q in flow {
        if q < DZERO {
            rout -= q;
        } else {
            rin += q;
        }
    }
    (rin, rout)
}

/// Add this time step's volumes to the cumulative volumes (finalize_step).
pub fn finalize_step(vbvl: &mut [[f64; 4]], delt: f64) {
    for t in vbvl {
        t[0] += t[2] * delt;
        t[1] += t[3] * delt;
    }
}

/// Percent difference between in and out, relative to their mean.
fn percent_difference(totin: f64, totout: f64) -> f64 {
    let avg = (totin + totout) / DTWO;
    if avg != DZERO {
        guarded_div(DHUNDRED * (totin - totout), avg, avg != DZERO)
    } else {
        DZERO
    }
}

/// A value in a 17-character field: F form when its size reads well,
/// otherwise E form (value_to_string).
pub fn value_to_string(val: f64, big: f64, small: f64) -> String {
    let absval = val.abs();
    if val != DZERO && (absval >= big || absval < small) {
        // an exponent of three digits needs ES to keep the E; the bound
        // includes values that round up to 1.0000E+100
        if !(1.0e-99..9.99995e99).contains(&absval) {
            es(17, 4, val, Some(3))
        } else {
            es(17, 4, val, None)
        }
    } else {
        f(17, 4, val)
    }
}

/// Text of a budget, as fixed-length Fortran strings.
pub struct Text<'a> {
    /// name of each term, right-justified
    pub names: Vec<&'a str>,
    /// label of each term, left-justified; none unless `labeled`
    pub rowlabels: Vec<&'a str>,
    pub labeled: bool,
    pub bdtype: &'a str,
    pub bddim: &'a str,
    pub labeltitle: &'a str,
    pub bdzone: &'a str,
}

/// Fortran trim(adjustl(s)).
fn trimmed(s: &str) -> &str {
    s.trim_matches(' ')
}

/// Lines of the budget table for a time step and the percent discrepancy
/// of the rates (budget_ot); no lines if there are no terms.
pub fn table(vbvl: &[[f64; 4]], t: &Text, kstp: i32, kper: i32) -> (Vec<String>, f64) {
    let mut lines = Vec::new();
    if vbvl.is_empty() {
        return (lines, DZERO);
    }
    let bigvl1 = 9.99999e11;
    let bigvl2 = 9.99999e10;
    let small = 0.1;
    let mut totrin = DZERO;
    let mut totrot = DZERO;
    let mut totvin = DZERO;
    let mut totvot = DZERO;
    for v in vbvl {
        totrin += v[2];
        totrot += v[3];
        totvin += v[0];
        totvot += v[1];
    }
    let dashes = |n: usize| "-".repeat(n);
    let sp = |n: usize| " ".repeat(n);
    lines.push(String::new());
    lines.push(String::new());
    lines.push(format!(
        "  {} BUDGET FOR {} AT END OF TIME STEP{}, STRESS PERIOD{}",
        trimmed(t.bdtype),
        trimmed(t.bdzone),
        i(5, kstp.into()),
        i(4, kper.into())
    ));
    lines.push(format!("  {}", dashes(if t.labeled { 99 } else { 78 })));
    lines.push(String::new());
    let bddim = trimmed(t.bddim);
    let mut head = format!(
        "{}CUMULATIVE {}{}{}{}RATES FOR THIS TIME STEP{}{}/T",
        sp(5),
        trimmed(t.bdtype),
        sp(6),
        bddim,
        sp(7),
        sp(6),
        bddim
    );
    let mut rule = format!("{}{}{}{}", sp(5), dashes(18), sp(17), dashes(24));
    if t.labeled {
        head += &format!("{}{}", sp(10), t.labeltitle);
        rule += &format!("{}{}", sp(21), dashes(16));
    }
    lines.push(head);
    lines.push(rule);
    lines.push(String::new());
    lines.push(format!("{}IN:{}IN:", sp(11), sp(38)));
    lines.push(format!("{}---{}---", sp(11), sp(38)));
    let row = |l: usize, v1: f64, v2: f64| {
        let name = t.names[l];
        let mut s = format!(
            "    {name} ={}      {name} ={}",
            value_to_string(v1, bigvl1, small),
            value_to_string(v2, bigvl1, small)
        );
        if t.labeled {
            s += &format!("     {}", t.rowlabels[l]);
        }
        s
    };
    for (l, v) in vbvl.iter().enumerate() {
        lines.push(row(l, v[0], v[2]));
    }
    lines.push(String::new());
    lines.push(format!(
        "{}TOTAL IN ={}{}TOTAL IN ={}",
        sp(12),
        value_to_string(totvin, bigvl1, small),
        sp(14),
        value_to_string(totrin, bigvl1, small)
    ));
    lines.push(String::new());
    lines.push(format!("{}OUT:{}OUT:", sp(10), sp(37)));
    lines.push(format!("{}----{}----", sp(10), sp(37)));
    for (l, v) in vbvl.iter().enumerate() {
        lines.push(row(l, v[1], v[3]));
    }
    lines.push(String::new());
    lines.push(format!(
        "{}TOTAL OUT ={}{}TOTAL OUT ={}",
        sp(11),
        value_to_string(totvot, bigvl1, small),
        sp(13),
        value_to_string(totrot, bigvl1, small)
    ));
    let pdiffr = percent_difference(totrin, totrot);
    let pdiffv = percent_difference(totvin, totvot);
    lines.push(String::new());
    lines.push(format!(
        "{}IN - OUT ={}{}IN - OUT ={}",
        sp(12),
        value_to_string(totvin - totvot, bigvl2, small),
        sp(14),
        value_to_string(totrin - totrot, bigvl2, small)
    ));
    lines.push(String::new());
    lines.push(format!(
        " PERCENT DISCREPANCY ={}     PERCENT DISCREPANCY ={}",
        f(15, 2, pdiffv),
        f(15, 2, pdiffr)
    ));
    lines.push(String::new());
    (lines, pdiffr)
}

/// Header of the budget CSV file (write_csv_header).
pub fn csv_header(t: &Text) -> String {
    let mut s = String::from("time,");
    for dir in ["IN", "OUT"] {
        for (l, name) in t.names.iter().enumerate() {
            let label = if t.labeled {
                format!("({})", trimmed(t.rowlabels[l]))
            } else {
                String::new()
            };
            s += &format!("{}{}_{dir},", trimmed(name), label);
        }
    }
    s + "TOTAL_IN,TOTAL_OUT,PERCENT_DIFFERENCE"
}

/// A row of the budget CSV file: the time, the rates in and out, their
/// totals, and their percent difference (writecsv).
pub fn csv_row(totim: f64, vbvl: &[[f64; 4]]) -> String {
    let mut totrin = DZERO;
    let mut totrout = DZERO;
    for v in vbvl {
        totrin += v[2];
        totrout += v[3];
    }
    let pdiffr = percent_difference(totrin, totrout);
    let mut vals = vec![totim];
    vals.extend(vbvl.iter().map(|v| v[2]));
    vals.extend(vbvl.iter().map(|v| v[3]));
    vals.extend([totrin, totrout, pdiffr]);
    vals.iter().map(|&v| g0(v)).collect::<Vec<_>>().join(",")
}

/// Length of the name of a budget term (LENBUDTXT).
pub const LENBUDTXT: usize = 16;
/// Length of the label of a budget term (LENBUDROWLABEL).
pub const LENBUDROWLABEL: usize = 33;

/// Fortran assignment of `s` to a character variable of length `len`:
/// truncated or padded with blanks.
fn fixed(s: &str, len: usize) -> String {
    let mut out: String = s.chars().take(len).collect();
    while out.len() < len {
        out.push(' ');
    }
    out
}

/// A model budget (BudgetType): the terms added this time step, in
/// order, each with its cumulative volumes and rates (`vbvl`), its name
/// (right-justified) and its label (left-justified), kept for each
/// position from one time step to the next.
pub struct Budget {
    /// terms added since the last reset plus one (msum); zero before
    /// the first reset
    pub msum: usize,
    pub vbvl: Vec<[f64; 4]>,
    pub names: Vec<String>,
    pub rowlabels: Vec<String>,
    pub labeled: bool,
    pub written_once: bool,
    /// percent discrepancy of the rates of the last table
    pub budperc: f64,
    pub bdtype: String,
    pub bddim: String,
    pub labeltitle: String,
    pub bdzone: String,
}

impl Default for Budget {
    fn default() -> Self {
        Self::new()
    }
}

impl Budget {
    /// A budget with no terms (budget_cr).
    pub fn new() -> Budget {
        Budget {
            msum: 0,
            vbvl: Vec::new(),
            names: Vec::new(),
            rowlabels: Vec::new(),
            labeled: false,
            written_once: false,
            budperc: DZERO,
            bdtype: String::new(),
            bddim: String::new(),
            labeltitle: String::new(),
            bdzone: String::new(),
        }
    }

    /// Set the size and the text of the budget (budget_df); the terms are
    /// cleared.
    pub fn define(
        &mut self,
        maxsize: usize,
        bdtype: &str,
        bddim: &str,
        labeltitle: &str,
        bdzone: &str,
    ) {
        self.resize(0);
        self.resize(maxsize);
        self.bdtype = fixed(bdtype, 20);
        self.bddim = fixed(bddim, 5);
        self.labeltitle = fixed(labeltitle, 16);
        self.bdzone = fixed(bdzone, 20);
    }

    /// Keep the first `maxsize` terms, adding empty ones as needed.
    fn resize(&mut self, maxsize: usize) {
        self.vbvl.resize(maxsize, [DZERO; 4]);
        self.names.resize(maxsize, fixed("", LENBUDTXT));
        self.rowlabels.resize(maxsize, fixed("", LENBUDROWLABEL));
    }

    /// Number of terms added since the last reset.
    pub fn nterms(&self) -> usize {
        self.msum.saturating_sub(1)
    }

    /// Clear the rates for a new set of terms (reset).
    pub fn reset(&mut self) {
        self.msum = 1;
        for v in self.vbvl.iter_mut() {
            v[2] = DZERO;
            v[3] = DZERO;
        }
    }

    /// Add a term with its rates in and out, its name, and its label if
    /// any (add_single_entry). Once a table was written, the name must be
    /// the one at the same position before; if it is not, the name it
    /// should have is returned (the term is added all the same).
    pub fn add_entry(
        &mut self,
        rin: f64,
        rout: f64,
        text: &str,
        rowlabel: Option<&str>,
    ) -> Option<String> {
        let l = self.msum - 1;
        if self.msum > self.vbvl.len() {
            self.resize(self.msum);
        }
        let mut mismatch = None;
        if self.written_once && trimmed(&self.names[l]) != trimmed(text) {
            mismatch = Some(trimmed(&self.names[l]).to_string());
        }
        self.vbvl[l][2] = rin;
        self.vbvl[l][3] = rout;
        // adjustr
        let t = fixed(text, LENBUDTXT);
        self.names[l] = format!("{:>LENBUDTXT$}", t.trim_end_matches(' '));
        if let Some(label) = rowlabel {
            // adjustl
            self.rowlabels[l] = fixed(label.trim_start_matches(' '), LENBUDROWLABEL);
            self.labeled = true;
        }
        self.msum += 1;
        mismatch
    }

    /// Whether terms with these names can be added next without an error:
    /// once a table was written, each must have the name of the term at
    /// its position before.
    pub fn names_match(&self, names: &[&str]) -> bool {
        if !self.written_once {
            return true;
        }
        let l = self.msum.saturating_sub(1);
        names.iter().enumerate().all(|(k, name)| {
            let before = self.names.get(l + k).map_or("", |s| trimmed(s));
            before == trimmed(name)
        })
    }

    /// The terms added since the last reset.
    fn terms(&self) -> &[[f64; 4]] {
        &self.vbvl[..self.nterms()]
    }

    fn text(&self) -> Text<'_> {
        let n = self.nterms();
        Text {
            names: self.names[..n].iter().map(|s| s.as_str()).collect(),
            rowlabels: if self.labeled {
                self.rowlabels[..n].iter().map(|s| s.as_str()).collect()
            } else {
                Vec::new()
            },
            labeled: self.labeled,
            bdtype: &self.bdtype,
            bddim: &self.bddim,
            labeltitle: &self.labeltitle,
            bdzone: &self.bdzone,
        }
    }

    /// Add this time step's volumes to the cumulative volumes
    /// (finalize_step).
    pub fn finalize_step(&mut self, delt: f64) {
        let n = self.nterms();
        finalize_step(&mut self.vbvl[..n], delt);
    }

    /// Lines of the budget table (budget_ot), none without terms; the
    /// percent discrepancy is kept and the table counts as written.
    pub fn table(&mut self, kstp: i32, kper: i32) -> Vec<String> {
        self.budperc = DZERO;
        if self.nterms() == 0 {
            return Vec::new();
        }
        let (lines, pdiff) = table(self.terms(), &self.text(), kstp, kper);
        self.budperc = pdiff;
        self.written_once = true;
        lines
    }

    /// Header of the budget CSV file (write_csv_header).
    pub fn csv_header(&self) -> String {
        csv_header(&self.text())
    }

    /// A row of the budget CSV file (writecsv).
    pub fn csv_row(&self, totim: f64) -> String {
        csv_row(totim, self.terms())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_totals_and_discrepancy() {
        let vbvl = [[10.0, 0.0, 1.0, 0.0], [0.0, 9.0, 0.0, 0.9]];
        let t = Text {
            names: vec!["         STORAGE", "             WEL"],
            rowlabels: vec![],
            labeled: false,
            bdtype: "VOLUME",
            bddim: "L**3",
            labeltitle: "",
            bdzone: "ENTIRE MODEL",
        };
        let (lines, pdiff) = table(&vbvl, &t, 1, 1);
        assert_eq!(
            lines[2],
            "  VOLUME BUDGET FOR ENTIRE MODEL AT END OF TIME STEP    1, STRESS PERIOD   1"
        );
        assert_eq!(pdiff, 100.0 * (1.0 - 0.9) / ((1.0 + 0.9) / 2.0));
        assert_eq!(lines.last().unwrap(), "");
        assert_eq!(
            csv_header(&t),
            "time,STORAGE_IN,WEL_IN,STORAGE_OUT,WEL_OUT,TOTAL_IN,TOTAL_OUT,PERCENT_DIFFERENCE"
        );
        assert_eq!(rate_accumulator(&[1.0, -2.0, 3.0]), (4.0, 2.0));
    }

    #[test]
    fn budget_terms_keep_their_names() {
        let mut b = Budget::new();
        b.define(1, "VOLUME", "L**3", "PACKAGE NAME", "ENTIRE MODEL");
        b.reset();
        assert_eq!(b.add_entry(1.0, 0.0, "STO-SS", None), None);
        assert_eq!(b.add_entry(0.0, 0.9, "WEL", Some("  WEL-1")), None);
        assert_eq!(b.names[1], "             WEL");
        assert_eq!(b.rowlabels[1].trim_end(), "WEL-1");
        assert_eq!(b.rowlabels[1].len(), LENBUDROWLABEL);
        b.finalize_step(2.0);
        assert_eq!(b.vbvl[1], [0.0, 1.8, 0.0, 0.9]);
        assert!(!b.table(1, 1).is_empty());
        b.reset();
        assert_eq!(b.vbvl[0], [2.0, 0.0, 0.0, 0.0]);
        assert!(b.names_match(&["STO-SS", "WEL"]));
        assert!(!b.names_match(&["STO-SS", "WEL", "RCH"]));
        assert_eq!(
            b.add_entry(0.0, 0.0, "RCH", None),
            Some("STO-SS".to_string())
        );
    }
}
