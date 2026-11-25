//! Linear algebra utilities (LinearAlgebraUtils.f90); only the tridiagonal
//! solve is used.

use super::constants::{DONE, DZERO};

/// Solve a tridiagonal system with the Thomas algorithm; `w` is work space.
pub fn solve_tridiagonal(
    tl: &[f64],
    td: &[f64],
    tu: &[f64],
    b: &[f64],
    x: &mut [f64],
    w: &mut [f64],
) {
    let n = td.len();
    w[0] = DZERO;
    let mut bet = td[0];
    let mut beti = DONE / bet;
    x[0] = b[0] * beti;
    for j in 1..n {
        w[j] = tu[j - 1] * beti;
        bet = td[j] - tl[j] * w[j];
        beti = DONE / bet;
        x[j] = (b[j] - tl[j] * x[j - 1]) * beti;
    }
    for j in (0..n - 1).rev() {
        x[j] -= w[j + 1] * x[j + 1];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tridiagonal_system_is_solved() {
        // [2 1 0; 1 2 1; 0 1 2] x = [3 4 3] has x = [1 1 1]
        let (tl, td, tu) = ([0.0, 1.0, 1.0], [2.0, 2.0, 2.0], [1.0, 1.0, 0.0]);
        let (mut x, mut w) = ([0.0; 3], [0.0; 3]);
        solve_tridiagonal(&tl, &td, &tu, &[3.0, 4.0, 3.0], &mut x, &mut w);
        for v in x {
            assert!((v - 1.0).abs() < 1e-14);
        }
    }
}
