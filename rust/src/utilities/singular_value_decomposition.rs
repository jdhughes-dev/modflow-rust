//! Singular value decomposition of a small dense matrix
//! (SingularValueDecomposition.f90): a Householder reduction to a
//! bidiagonal matrix followed by implicit QR steps with Givens rotations.

use super::constants::{DEM6, DONE, DPREC, DSAME, DZERO};
use super::linear_algebra_utils::{Matrix, eye, outer_product, range};

/// Euclidean norm, scaled to avoid overflow as gfortran's `norm2` is.
fn norm2(x: &[f64]) -> f64 {
    let mut scale = DZERO;
    let mut ssq = DONE;
    for &v in x {
        if v != DZERO {
            let absx = v.abs();
            if scale < absx {
                ssq = DONE + ssq * (scale / absx) * (scale / absx);
                scale = absx;
            } else {
                ssq += (absx / scale) * (absx / scale);
            }
        }
    }
    scale * ssq.sqrt()
}

/// Householder matrix that zeroes all but the first value of `x`.
fn house_holder_matrix(x: &[f64]) -> Matrix {
    let x_norm = norm2(x);
    let y_norm = norm2(&x[1..]);
    let mut q = eye(x.len());
    if y_norm.abs() < DSAME {
        return q;
    }
    let mut v = x.to_vec();
    if x[0] > 0.0 {
        v[0] = -(y_norm * y_norm) / (x[0] + x_norm);
    } else {
        v[0] -= x_norm;
    }
    let vn = norm2(&v);
    let w: Vec<f64> = v.iter().map(|&vi| vi / vn).collect();
    let ww = outer_product(&w, &w);
    for k in 0..q.a.len() {
        q.a[k] -= 2.0 * ww.a[k];
    }
    q
}

/// Reduce `a` (m by n) to an upper bidiagonal matrix `P^T a Q`, returning
/// `P` (m by m) and `Q^T` (n by n).
pub fn bidiagonal_decomposition(a: &mut Matrix) -> (Matrix, Matrix) {
    let (m, n) = (a.m, a.n);
    let mut qt = eye(n);
    let mut p = eye(m);
    let all_rows = range(0, m);
    let all_cols = range(0, n);
    for i in 0..m.min(n) {
        // from the left
        let rows = range(i, m);
        let h: Vec<f64> = rows.iter().map(|&r| a.get(r, i)).collect();
        let pi = house_holder_matrix(&h);
        let block = pi.matmul(&a.select(&rows, &all_cols));
        a.put(&rows, &all_cols, &block);
        let block = p.select(&all_rows, &rows).matmul(&pi);
        p.put(&all_rows, &rows, &block);
        // from the right
        if i + 1 < n {
            let cols = range(i + 1, n);
            let h: Vec<f64> = cols.iter().map(|&c| a.get(i, c)).collect();
            let qi = house_holder_matrix(&h).transpose();
            let block = a.select(&all_rows, &cols).matmul(&qi);
            a.put(&all_rows, &cols, &block);
            let block = qi.matmul(&qt.select(&cols, &all_cols));
            qt.put(&cols, &all_cols, &block);
        }
    }
    (p, qt)
}

/// Givens rotation that zeroes `b` against `a`.
fn givens_rotation(a: f64, b: f64) -> Matrix {
    if b.abs() < DPREC {
        return eye(2);
    }
    let h = a.hypot(b);
    let d = 1.0 / h;
    let c = a.abs() * d;
    let s = d.abs().copysign(a) * b;
    Matrix {
        m: 2,
        n: 2,
        a: vec![c, -s, s, c],
    }
}

/// Wilkinson shift from the trailing 2 by 2 block of `A^T A`.
fn compute_shift(a: &Matrix) -> f64 {
    let k = a.m.min(a.n);
    let dn = a.get(k - 1, k - 1);
    let dm = a.get(k - 2, k - 2);
    let fm = a.get(k - 2, k - 1);
    let fmmin = if k > 2 { a.get(k - 3, k - 2) } else { 0.0 };
    let t11 = dm * dm + fmmin * fmmin;
    let t12 = dm * fm;
    let t21 = t12;
    let t22 = fm * fm + dn * dn;
    let mean = (t11 + t22) / 2.0;
    let product = t11 * t22 - t12 * t21;
    let mut mean_product = mean * mean - product;
    if mean_product.abs() < DEM6 {
        mean_product = 0.0;
    }
    let mu1 = mean - mean_product.sqrt();
    let mu2 = mean + mean_product.sqrt();
    if (t22 - mu1).abs() < (t22 - mu2).abs() {
        mu1
    } else {
        mu2
    }
}

/// Apply `g` to rows `rows` of `x` from the left.
fn rotate_rows(x: &mut Matrix, rows: &[usize], g: &Matrix) {
    let cols = range(0, x.n);
    let block = g.matmul(&x.select(rows, &cols));
    x.put(rows, &cols, &block);
}

/// Apply `g` to columns `cols` of `x` from the right.
fn rotate_cols(x: &mut Matrix, cols: &[usize], g: &Matrix) {
    let rows = range(0, x.m);
    let block = x.select(&rows, cols).matmul(g);
    x.put(&rows, cols, &block);
}

/// One implicit QR step on the bidiagonal matrix `a`, updating `u` and
/// `vt`.
pub fn bidiagonal_qr_decomposition(a: &mut Matrix, u: &mut Matrix, vt: &mut Matrix) {
    let (m, n) = (a.m, a.n);
    for i in 0..n.saturating_sub(1) {
        let j = i + 1;
        let g = if i == 0 {
            let mu = compute_shift(a);
            let t11 = a.get(0, 0) * a.get(0, 0) - mu;
            let t12 = a.get(0, 0) * a.get(0, 1);
            givens_rotation(t11, t12)
        } else {
            givens_rotation(a.get(i - 1, i), a.get(i - 1, j))
        };
        rotate_cols(a, &[i, j], &g.transpose());
        rotate_rows(vt, &[i, j], &g);
        if j >= m {
            continue;
        }
        let g = givens_rotation(a.get(i, i), a.get(j, i));
        rotate_rows(a, &[i, j], &g);
        rotate_cols(u, &[i, j], &g.transpose());
    }
}

/// Rotate away the row or column of a zero diagonal value of `a`.
fn handle_zero_diagonal(a: &mut Matrix, u: &mut Matrix, vt: &mut Matrix) {
    let (m, n) = (a.m, a.n);
    let k = m.min(n);
    let Some(zero) = (0..k).find(|&i| a.get(i, i).abs() < DPREC) else {
        return;
    };
    if zero == k - 1 {
        for i in (0..zero).rev() {
            let g = givens_rotation(a.get(i, i), a.get(i, zero));
            rotate_cols(a, &[i, zero], &g.transpose());
            rotate_rows(vt, &[i, zero], &g);
        }
    } else {
        for i in zero + 1..n {
            let g = givens_rotation(a.get(i, i), a.get(zero, i));
            rotate_rows(a, &[zero, i], &g.transpose());
            rotate_cols(u, &[zero, i], &g);
        }
    }
}

/// Largest superdiagonal value of `a`.
fn superdiagonal_norm(a: &Matrix) -> f64 {
    let mut norm = 0.0_f64;
    for i in 0..a.m.min(a.n).saturating_sub(1) {
        norm = norm.max(a.get(i, i + 1).abs());
    }
    norm
}

/// The first and last (1-based) indices of the block of `a` whose
/// superdiagonal values are not zero.
fn find_nonzero_superdiagonal(a: &Matrix) -> (usize, usize) {
    let k = a.m.min(a.n);
    let mut p = 1;
    let mut q = k;
    for j in (2..=k).rev() {
        if a.get(j - 2, j - 1).abs() > DPREC {
            q = j;
            break;
        }
    }
    for j in (2..q).rev() {
        if a.get(j - 2, j - 1).abs() < DPREC {
            p = j;
            break;
        }
    }
    (p, q)
}

/// Whether a diagonal value of `a` is zero.
fn has_zero_diagonal(a: &Matrix) -> bool {
    (0..a.m.min(a.n)).any(|i| a.get(i, i).abs() < DPREC)
}

/// Rotate away the last column of a matrix with one more column than rows.
fn make_matrix_square(a: &mut Matrix, qt: &mut Matrix) {
    let m = a.m;
    for i in (0..m).rev() {
        let g = givens_rotation(a.get(i, i), a.get(i, m));
        rotate_cols(a, &[i, m], &g.transpose());
        rotate_rows(qt, &[i, m], &g);
    }
}

/// Set to zero the superdiagonal values that are small next to their
/// diagonal values.
fn clean_superdiagonal(a: &mut Matrix) {
    for j in 0..a.m.min(a.n).saturating_sub(1) {
        if a.get(j, j + 1).abs() <= DPREC * (a.get(j, j).abs() + a.get(j + 1, j + 1).abs()) {
            a.set(j, j + 1, 0.0);
        }
    }
}

/// Singular value decomposition `a = U S V^T` of an m by n matrix:
/// returns `U` (m by m), `S` (m by n, with the singular values on its
/// diagonal), and `V^T` (n by n).
pub fn svd(a: &Matrix) -> (Matrix, Matrix, Matrix) {
    let max_itr = 100;
    let (m, n) = (a.m, a.n);
    let mut s = a.clone();
    let (mut u, mut vt) = bidiagonal_decomposition(&mut s);
    if n > m {
        make_matrix_square(&mut s, &mut vt);
    }
    let rows_u = range(0, m);
    let cols_vt = range(0, n);
    for _ in 0..max_itr {
        let (r, q) = find_nonzero_superdiagonal(&s);
        let block = range(r - 1, q);
        let mut sb = s.select(&block, &block);
        let mut ub = u.select(&rows_u, &block);
        let mut vb = vt.select(&block, &cols_vt);
        let zero = has_zero_diagonal(&sb);
        if zero {
            handle_zero_diagonal(&mut sb, &mut ub, &mut vb);
        } else {
            bidiagonal_qr_decomposition(&mut sb, &mut ub, &mut vb);
            clean_superdiagonal(&mut sb);
        }
        s.put(&block, &block, &sb);
        u.put(&rows_u, &block, &ub);
        vt.put(&block, &cols_vt, &vb);
        if !zero && superdiagonal_norm(&s) < DPREC {
            break;
        }
    }
    (u, s, vt)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(m: usize, n: usize, rows: &[f64]) -> Matrix {
        let mut a = Matrix::zeros(m, n);
        for i in 0..m {
            for j in 0..n {
                a.set(i, j, rows[i * n + j]);
            }
        }
        a
    }

    fn assert_close(a: &Matrix, b: &Matrix, tol: f64) {
        assert_eq!((a.m, a.n), (b.m, b.n));
        for k in 0..a.a.len() {
            assert!((a.a[k] - b.a[k]).abs() < tol, "{a:?} != {b:?}");
        }
    }

    #[test]
    fn svd_reproduces_the_matrix() {
        for (m, n, v) in [
            (3, 3, vec![4.0, 1.0, 2.0, 1.0, 3.0, 0.5, 2.0, 0.5, 5.0]),
            (
                4,
                3,
                vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 1.0, 0.0, 1.0],
            ),
            (2, 3, vec![3.0, 1.0, 2.0, -1.0, 4.0, 0.5]),
        ] {
            let a = matrix(m, n, &v);
            let (u, s, vt) = svd(&a);
            assert_close(&u.matmul(&s).matmul(&vt), &a, 1e-10);
            assert_close(&u.transpose().matmul(&u), &eye(m), 1e-10);
            assert_close(&vt.matmul(&vt.transpose()), &eye(n), 1e-10);
        }
    }
}
