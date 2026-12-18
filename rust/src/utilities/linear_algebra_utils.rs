//! Linear algebra utilities (LinearAlgebraUtils.f90): the tridiagonal
//! solve, and the small dense matrices the singular value decomposition
//! uses (`eye`, `outer_product`).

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

/// A dense matrix of `m` rows and `n` columns, stored by column as Fortran
/// stores it.
#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub m: usize,
    pub n: usize,
    pub a: Vec<f64>,
}

impl Matrix {
    /// An `m` by `n` matrix of zeros.
    pub fn zeros(m: usize, n: usize) -> Matrix {
        Matrix {
            m,
            n,
            a: vec![DZERO; m * n],
        }
    }

    /// The value at row `i` and column `j` (0-based).
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.a[i + j * self.m]
    }

    /// Set the value at row `i` and column `j` (0-based).
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.a[i + j * self.m] = v;
    }

    /// The rows `rows` and columns `cols` (0-based) as a new matrix.
    pub fn select(&self, rows: &[usize], cols: &[usize]) -> Matrix {
        let mut b = Matrix::zeros(rows.len(), cols.len());
        for (jj, &j) in cols.iter().enumerate() {
            for (ii, &i) in rows.iter().enumerate() {
                b.set(ii, jj, self.get(i, j));
            }
        }
        b
    }

    /// Put `b` at the rows `rows` and columns `cols` (0-based).
    pub fn put(&mut self, rows: &[usize], cols: &[usize], b: &Matrix) {
        for (jj, &j) in cols.iter().enumerate() {
            for (ii, &i) in rows.iter().enumerate() {
                self.set(i, j, b.get(ii, jj));
            }
        }
    }

    /// The transpose.
    pub fn transpose(&self) -> Matrix {
        let mut b = Matrix::zeros(self.n, self.m);
        for j in 0..self.n {
            for i in 0..self.m {
                b.set(j, i, self.get(i, j));
            }
        }
        b
    }

    /// The product `self * b` (Fortran matmul).
    pub fn matmul(&self, b: &Matrix) -> Matrix {
        let mut c = Matrix::zeros(self.m, b.n);
        for j in 0..b.n {
            for k in 0..self.n {
                let bkj = b.get(k, j);
                for i in 0..self.m {
                    c.a[i + j * self.m] += self.get(i, k) * bkj;
                }
            }
        }
        c
    }
}

/// The `n` by `n` identity matrix.
pub fn eye(n: usize) -> Matrix {
    let mut a = Matrix::zeros(n, n);
    for i in 0..n {
        a.set(i, i, DONE);
    }
    a
}

/// The outer product of `a` and `b`, a matrix of `a.len()` rows and
/// `b.len()` columns.
pub fn outer_product(a: &[f64], b: &[f64]) -> Matrix {
    let mut ab = Matrix::zeros(a.len(), b.len());
    for (j, &bj) in b.iter().enumerate() {
        for (i, &ai) in a.iter().enumerate() {
            ab.set(i, j, ai * bj);
        }
    }
    ab
}

/// The index range `lo..hi` as a list of indices.
pub fn range(lo: usize, hi: usize) -> Vec<usize> {
    (lo..hi).collect()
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
