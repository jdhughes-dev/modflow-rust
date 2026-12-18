//! Compressed sparse row utilities (Sparse.f90); only the diagonal sum is
//! used.

/// Add the off-diagonal values of each row of `flowja` to its diagonal
/// value (csr_diagsum); `ia` holds the 1-based row pointers, one more than
/// the rows.
pub fn csr_diagsum(ia: &[i32], flowja: &mut [f64]) {
    for n in 0..ia.len().saturating_sub(1) {
        let iposdiag = ia[n] as usize - 1;
        for ipos in ia[n] as usize..ia[n + 1] as usize - 1 {
            flowja[iposdiag] += flowja[ipos];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diagonal_holds_the_sum_of_its_row() {
        // two rows: [d0 a b], [d1 c]
        let ia = [1, 4, 6];
        let mut flowja = [0.5, 1.0, 2.0, 0.0, -3.0];
        csr_diagsum(&ia, &mut flowja);
        assert_eq!(flowja, [3.5, 1.0, 2.0, -3.0, -3.0]);
    }
}
