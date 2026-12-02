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
}
