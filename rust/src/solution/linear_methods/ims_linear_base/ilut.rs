//! Incomplete LU factorization with threshold and its application
//! (sparskit2 ilut.f90).
//!
//! Factors are in modified sparse row format: `alu` holds the inverse
//! diagonal in its first `n` values, `jlu` the row pointers and column
//! indices, and `ju` the start of each row of U, all 1-based. Indices in
//! the code are 1-based too, as in the Fortran.

use super::Csr;

/// Factor `a` (ilut): keep at most `lfil` entries in each row of L and U
/// and drop entries smaller than `droptol` relative to the row norm. With
/// `relax`, dropped entries are added to the diagonal (MILUT). `izero` is
/// set to 1 when a pivot changes sign or is zero, unless it is above 1,
/// when the pivot is replaced by a small value. Return 0, or an error code:
/// -1 a row of L or U longer than n, -2 L or -3 U overflows `alu`, -4 a
/// negative `lfil`, -5 a zero row.
#[allow(clippy::too_many_arguments)]
pub fn ilut(
    a: &Csr,
    lfil: i32,
    droptol: f64,
    alu: &mut [f64],
    jlu: &mut [i32],
    ju: &mut [i32],
    w: &mut [f64],
    jw: &mut [i32],
    relax: f64,
    izero: &mut i32,
    delta: f64,
) -> i32 {
    if lfil < 0 {
        return -4;
    }
    let lfil = lfil as usize;
    let n = a.ia.len() - 1;
    let iwk = alu.len();
    let mut ju0 = n + 2;
    jlu[0] = ju0 as i32;
    // jw[n..2n] holds, for each column, its position in the working row
    for j in 1..=n {
        jw[n + j - 1] = 0;
    }
    for ii in 1..=n {
        let j1 = a.ia[ii - 1] as usize;
        let j2 = a.ia[ii] as usize - 1;
        let mut dropsum = 0.0;
        let mut tnorm = 0.0;
        for k in j1..=j2 {
            tnorm += a.a[k - 1].abs();
        }
        if tnorm == 0.0 {
            return -5;
        }
        tnorm /= (j2 + 1 - j1) as f64;

        // unpack row ii: L in w[1..lenl], the diagonal at ii, U after it
        let mut lenu = 1;
        let mut lenl = 0;
        jw[ii - 1] = ii as i32;
        w[ii - 1] = 0.0;
        jw[n + ii - 1] = ii as i32;
        for j in j1..=j2 {
            let k = a.ja[j - 1] as usize;
            let t = a.a[j - 1];
            if k < ii {
                lenl += 1;
                jw[lenl - 1] = k as i32;
                w[lenl - 1] = t;
                jw[n + k - 1] = lenl as i32;
            } else if k == ii {
                w[ii - 1] = t;
            } else {
                lenu += 1;
                let jpos = ii + lenu - 1;
                jw[jpos - 1] = k as i32;
                w[jpos - 1] = t;
                jw[n + k - 1] = jpos as i32;
            }
        }

        // eliminate the L entries in column order
        let mut jj = 0;
        let mut ilen = 0;
        loop {
            jj += 1;
            if jj > lenl {
                break;
            }
            let mut jrow = jw[jj - 1] as usize;
            let mut k = jj;
            for j in jj + 1..=lenl {
                if (jw[j - 1] as usize) < jrow {
                    jrow = jw[j - 1] as usize;
                    k = j;
                }
            }
            if k != jj {
                let j = jw[jj - 1] as usize;
                jw[jj - 1] = jw[k - 1];
                jw[k - 1] = j as i32;
                jw[n + jrow - 1] = jj as i32;
                jw[n + j - 1] = k as i32;
                w.swap(jj - 1, k - 1);
            }
            jw[n + jrow - 1] = 0;
            let fact = w[jj - 1] * alu[jrow - 1];
            if fact.abs() <= droptol {
                dropsum += w[jj - 1];
                continue;
            }
            for k in ju[jrow - 1] as usize..jlu[jrow] as usize {
                let s = fact * alu[k - 1];
                let j = jlu[k - 1] as usize;
                let jpos = jw[n + j - 1] as usize;
                if j >= ii {
                    if jpos == 0 {
                        lenu += 1;
                        if lenu > n {
                            return -1;
                        }
                        let i = ii + lenu - 1;
                        jw[i - 1] = j as i32;
                        jw[n + j - 1] = i as i32;
                        w[i - 1] = -s;
                    } else {
                        w[jpos - 1] -= s;
                    }
                } else if jpos == 0 {
                    lenl += 1;
                    if lenl > n {
                        return -1;
                    }
                    jw[lenl - 1] = j as i32;
                    jw[n + j - 1] = lenl as i32;
                    w[lenl - 1] = -s;
                } else {
                    w[jpos - 1] -= s;
                }
            }
            ilen += 1;
            w[ilen - 1] = fact;
            jw[ilen - 1] = jrow as i32;
        }
        for k in 1..=lenu {
            let col = jw[ii + k - 2] as usize;
            jw[n + col - 1] = 0;
        }

        // keep the largest lfil entries of L
        lenl = ilen;
        ilen = lenl.min(lfil);
        qsplit(&mut w[..lenl], &mut jw[..lenl], ilen);
        for k in 1..=ilen {
            if ju0 > iwk {
                return -2;
            }
            alu[ju0 - 1] = w[k - 1];
            jlu[ju0 - 1] = jw[k - 1];
            ju0 += 1;
        }
        ju[ii - 1] = ju0 as i32;

        // drop small U entries, then keep the largest lfil
        ilen = 0;
        for k in 1..lenu {
            if w[ii + k - 1].abs() > droptol * tnorm {
                ilen += 1;
                w[ii + ilen - 1] = w[ii + k - 1];
                jw[ii + ilen - 1] = jw[ii + k - 1];
            } else {
                dropsum += w[ii + k - 1];
            }
        }
        lenu = ilen + 1;
        ilen = lenu.min(lfil);
        qsplit(&mut w[ii..ii + lenu - 1], &mut jw[ii..ii + lenu - 1], ilen);
        if ilen + ju0 > iwk {
            return -3;
        }
        for k in ii + 1..ii + ilen {
            jlu[ju0 - 1] = jw[k - 1];
            alu[ju0 - 1] = w[k - 1];
            ju0 += 1;
        }

        // diagonal; a pivot that changes sign or is zero
        let diag = w[ii - 1];
        let mut diag_working = (1.0 + delta) * diag + (relax * dropsum);
        if diag.copysign(diag_working) != diag || diag_working.abs() == 0.0 {
            if *izero > 1 {
                diag_working = 1.0f64.copysign(diag) * (1.0e-4 + droptol) * tnorm;
            } else {
                *izero = 1;
                return 0;
            }
        }
        w[ii - 1] = diag_working;
        alu[ii - 1] = 1.0 / w[ii - 1];
        jlu[ii] = ju0 as i32;
    }
    0
}

/// Apply the factors: x = (LU)^-1 y (lusol).
pub fn lusol(y: &[f64], x: &mut [f64], alu: &[f64], jlu: &[i32], ju: &[i32]) {
    let n = y.len();
    for i in 0..n {
        let mut t = y[i];
        for k in (jlu[i] - 1) as usize..(ju[i] - 1) as usize {
            t -= alu[k] * x[(jlu[k] - 1) as usize];
        }
        x[i] = t;
    }
    for i in (0..n).rev() {
        let mut t = x[i];
        for k in (ju[i] - 1) as usize..(jlu[i + 1] - 1) as usize {
            t -= alu[k] * x[(jlu[k] - 1) as usize];
        }
        x[i] = alu[i] * t;
    }
}

/// Partially sort `a` (and `ind` with it) so its first `ncut` values are
/// the largest in magnitude (qsplit).
pub fn qsplit(a: &mut [f64], ind: &mut [i32], ncut: usize) {
    let mut first = 1;
    let mut last = a.len();
    if ncut < first || ncut > last {
        return;
    }
    loop {
        let mut mid = first;
        let abskey = a[mid - 1].abs();
        for j in first + 1..=last {
            if a[j - 1].abs() > abskey {
                mid += 1;
                a.swap(mid - 1, j - 1);
                ind.swap(mid - 1, j - 1);
            }
        }
        a.swap(mid - 1, first - 1);
        ind.swap(mid - 1, first - 1);
        if mid == ncut {
            return;
        }
        if mid > ncut {
            last = mid - 1;
        } else {
            first = mid + 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qsplit_puts_the_largest_values_first() {
        let mut a = [1.0, -5.0, 3.0, 0.5];
        let mut ind = [1, 2, 3, 4];
        qsplit(&mut a, &mut ind, 2);
        let mut top = [ind[0], ind[1]];
        top.sort();
        assert_eq!(top, [2, 3]);
    }

    #[test]
    fn ilut_of_a_tridiagonal_matrix_is_exact() {
        // [[2, -1, 0], [-1, 2, -1], [0, -1, 2]]: ILUT with full fill is LU
        let m = Csr {
            ia: &[1, 3, 6, 8],
            ja: &[1, 2, 1, 2, 3, 2, 3],
            a: &[2.0, -1.0, -1.0, 2.0, -1.0, -1.0, 2.0],
        };
        let mut alu = [0.0; 20];
        let mut jlu = [0; 20];
        let mut ju = [0; 3];
        let mut w = [0.0; 4];
        let mut jw = [0; 6];
        let mut izero = 0;
        let ierr = ilut(
            &m, 3, 0.0, &mut alu, &mut jlu, &mut ju, &mut w, &mut jw, 0.0, &mut izero, 0.0,
        );
        assert_eq!((ierr, izero), (0, 0));
        // solve A x = [1, 0, 1]: x = [1, 1, 1]
        let mut x = [0.0; 3];
        lusol(&[1.0, 0.0, 1.0], &mut x, &alu, &jlu, &ju);
        for v in x {
            assert!((v - 1.0).abs() < 1.0e-14);
        }
    }
}
