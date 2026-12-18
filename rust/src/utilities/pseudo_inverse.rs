//! Moore-Penrose pseudoinverse (PseudoInverse.f90).

use super::constants::DPREC;
use super::linear_algebra_utils::Matrix;
use super::singular_value_decomposition::svd;

/// The pseudoinverse of `a` (m by n), an n by m matrix, from its singular
/// value decomposition; singular values below `DPREC` are taken as zero.
pub fn pinv(a: &Matrix) -> Matrix {
    let (u, mut sigma, vt) = svd(a);
    for pos in 0..a.m.min(a.n) {
        let s = sigma.get(pos, pos);
        sigma.set(pos, pos, if s.abs() < DPREC { 0.0 } else { 1.0 / s });
    }
    vt.transpose()
        .matmul(&sigma.transpose().matmul(&u.transpose()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pinv_of_a_square_matrix_is_its_inverse() {
        let mut a = Matrix::zeros(2, 2);
        a.set(0, 0, 4.0);
        a.set(0, 1, 7.0);
        a.set(1, 0, 2.0);
        a.set(1, 1, 6.0);
        let b = pinv(&a);
        let i = a.matmul(&b);
        for (k, v) in [1.0, 0.0, 0.0, 1.0].iter().enumerate() {
            assert!((i.a[k] - v).abs() < 1e-12);
        }
    }

    #[test]
    fn pinv_of_a_rank_deficient_matrix_satisfies_a_b_a() {
        // rows are multiples of each other
        let mut a = Matrix::zeros(2, 2);
        a.set(0, 0, 1.0);
        a.set(0, 1, 2.0);
        a.set(1, 0, 2.0);
        a.set(1, 1, 4.0);
        let aba = a.matmul(&pinv(&a)).matmul(&a);
        for k in 0..4 {
            assert!((aba.a[k] - a.a[k]).abs() < 1e-10);
        }
    }
}
