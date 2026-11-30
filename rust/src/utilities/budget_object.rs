//! Summary of flows for each control volume of an advanced package
//! (BudgetObject.f90).

pub mod ffi;

use crate::utilities::constants::{DHALF, DHUNDRED, DZERO};
use crate::utilities::guarded_div::guarded_div;

/// A flow term of the table: its entries `id1` and `id2` (1-based) and
/// `flow`, of which the first `nlist` are set.
pub struct FlowTerm<'a> {
    pub id1: &'a [i32],
    pub id2: &'a [i32],
    pub flow: &'a [f64],
    pub nlist: usize,
    /// the entries are in order of id1
    pub ordered: bool,
    /// intercell flow, split into inflow and outflow columns
    pub fja: bool,
}

/// Number of value columns of the table: one for each term, two for an
/// intercell flow term, and the difference and percent difference.
pub fn ncol(terms: &[FlowTerm]) -> usize {
    terms
        .iter()
        .map(|t| if t.fja { 2 } else { 1 })
        .sum::<usize>()
        + 2
}

/// For each control volume, the column values of the summary of flows,
/// `ncol` values a row, and the id2 of the current entry of the 1-based
/// term `icellid`, which names the cell of the row, or 0 if it has none
/// (write_flowtable).
pub fn flow_table_rows(
    terms: &[FlowTerm],
    ncv: usize,
    icellid: usize,
    cellid: &mut [i32],
    values: &mut [f64],
) {
    let nc = ncol(terms);
    let mut istart = vec![1usize; terms.len()];
    for icv in 1..=ncv {
        let row = &mut values[(icv - 1) * nc..icv * nc];
        let mut k = 0;
        let mut qin = DZERO;
        let mut qout = DZERO;

        if !cellid.is_empty() {
            cellid[icv - 1] = match terms.get(icellid.wrapping_sub(1)) {
                Some(t) => t
                    .id2
                    .get(istart[icellid - 1] - 1)
                    .copied()
                    .unwrap_or(0)
                    .max(0),
                None => 0,
            };
        }

        for (j, t) in terms.iter().enumerate() {
            let mut q = DZERO;
            let mut qinflow = DZERO;
            let mut qoutflow = DZERO;
            for i in istart[j]..=t.nlist {
                let id1 = t.id1[i - 1] as i64;
                if t.ordered {
                    if id1 > icv as i64 {
                        istart[j] = i;
                        break;
                    }
                } else if id1 != icv as i64 {
                    continue;
                }
                let v = if id1 != icv as i64 {
                    DZERO
                } else {
                    t.flow[i - 1]
                };
                if t.fja {
                    if v < DZERO {
                        qoutflow += v;
                    } else {
                        qinflow += v;
                    }
                }
                q += v;
                if v < DZERO {
                    qout += v;
                } else {
                    qin += v;
                }
            }
            if t.fja {
                row[k] = qinflow;
                row[k + 1] = qoutflow;
                k += 2;
            } else {
                row[k] = q;
                k += 1;
            }
        }

        let qerr = qin + qout;
        let qavg = DHALF * (qin - qout);
        let mut qpd = DZERO;
        if qavg > DZERO {
            qpd = DHUNDRED * guarded_div(qerr, qavg, qavg > DZERO);
        }
        row[k] = qerr;
        row[k + 1] = qpd;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rows() {
        // two control volumes connected to each other, and a source into 1
        let fja = FlowTerm {
            id1: &[1, 2],
            id2: &[2, 1],
            flow: &[-2.0, 2.0],
            nlist: 2,
            ordered: true,
            fja: true,
        };
        let src = FlowTerm {
            id1: &[1, 9],
            id2: &[5, 9],
            flow: &[3.0, 9.0],
            nlist: 1,
            ordered: false,
            fja: false,
        };
        let terms = [fja, src];
        assert_eq!(ncol(&terms), 5);
        let mut cellid = vec![0; 2];
        let mut v = vec![0.0; 10];
        flow_table_rows(&terms, 2, 2, &mut cellid, &mut v);
        assert_eq!(v, [0.0, -2.0, 3.0, 1.0, 40.0, 2.0, 0.0, 0.0, 2.0, 200.0]);
        assert_eq!(cellid, [5, 5]);
    }
}
