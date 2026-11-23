//! Minimum degree ordering of IMS (ImsReordering.f90, from the Yale sparse
//! matrix package).
//!
//! The arrays keep the Fortran's 1-based indexing, with element 0 unused,
//! since the routines store indices into one another. `mark` shares its
//! storage with the first n entries of `v`, as in the Fortran; the element
//! lists use entries above n.

/// Minimum degree permutation of the graph of `ia` and `ja` into `p`
/// (ims_odrv). Returns 0, or an error flag when the element storage is too
/// small.
pub fn odrv(ia: &[i32], ja: &[i32], p: &mut [i32]) -> i32 {
    let n = p.len();
    let nja = ja.len();
    // storage the Fortran caller provides: nsp = 3 n + 4 nja
    let nsp = 3 * n + 4 * nja;
    let mmax = (nsp - n) / 2;
    if mmax < n {
        return 10 * n as i32 + 1;
    }
    let mut v = vec![0; mmax + 1];
    let mut l = vec![0; mmax + 1];
    let mut head = vec![0; n + 1];
    let mut last = vec![0; n + 1];
    let mut next = vec![0; n + 1];
    let flag = md(
        n, ia, ja, mmax, &mut v, &mut l, &mut head, &mut last, &mut next,
    );
    p.copy_from_slice(&last[1..]);
    flag
}

/// Minimum degree algorithm (ims_md): `last` receives the permutation and
/// `next` its inverse.
#[allow(clippy::too_many_arguments)]
fn md(
    n: usize,
    ia: &[i32],
    ja: &[i32],
    mmax: usize,
    v: &mut [i32],
    l: &mut [i32],
    head: &mut [i32],
    last: &mut [i32],
    next: &mut [i32],
) -> i32 {
    let mut tag = 0;
    let flag = mdi(n, ia, ja, mmax, v, l, head, last, next, tag);
    if flag != 0 {
        return flag;
    }
    let mut k = 0;
    let mut dmin = 1;
    let mut tail = 0;
    while k < n as i32 {
        // the next vertex of minimum degree becomes element ek
        while head[dmin] <= 0 {
            dmin += 1;
        }
        let vk = head[dmin] as usize;
        head[dmin] = next[vk];
        if head[dmin] > 0 {
            last[head[dmin] as usize] = -(dmin as i32);
        }
        k += 1;
        next[vk] = -k;
        last[vk] = dmin as i32 - 1;
        tag += last[vk];
        v[vk] = tag;
        mdm(vk, &mut tail, v, l, last, next);
        mdp(&mut k, vk, &mut tail, v, l, head, last, next);
        mdu(vk, &mut dmin, v, l, head, last, next);
    }
    for k in 1..=n {
        next[k] = -next[k];
        last[next[k] as usize] = k as i32;
    }
    0
}

/// Initialize the element lists from the matrix structure and the degree
/// lists (ims_mdi).
#[allow(clippy::too_many_arguments)]
fn mdi(
    n: usize,
    ia: &[i32],
    ja: &[i32],
    mmax: usize,
    v: &mut [i32],
    l: &mut [i32],
    head: &mut [i32],
    last: &mut [i32],
    next: &mut [i32],
    tag: i32,
) -> i32 {
    // v(1:n) is mark
    for vi in 1..=n {
        v[vi] = 1;
        l[vi] = 0;
        head[vi] = 0;
    }
    let mut sfs = n + 1;
    for vi in 1..=n {
        'entries: for j in ia[vi - 1] as usize..ia[vi] as usize {
            let vj = ja[j - 1] as usize;
            if vj == vi {
                continue;
            }
            if vj < vi {
                // skip a connection already listed from vj
                let mut lvk = vi;
                let kmax = v[vi] - 1;
                for _ in 0..kmax {
                    lvk = l[lvk] as usize;
                    if v[lvk] as usize == vj {
                        continue 'entries;
                    }
                }
            }
            if sfs >= mmax {
                return 9 * n as i32 + vi as i32;
            }
            v[vi] += 1;
            v[sfs] = vj as i32;
            l[sfs] = l[vi];
            l[vi] = sfs as i32;
            sfs += 1;
            v[vj] += 1;
            v[sfs] = vi as i32;
            l[sfs] = l[vj];
            l[vj] = sfs as i32;
            sfs += 1;
        }
    }
    for vi in 1..=n {
        let dvi = v[vi] as usize;
        next[vi] = head[dvi];
        head[dvi] = vi as i32;
        last[vi] = -(dvi as i32);
        let nextvi = next[vi];
        if nextvi > 0 {
            last[nextvi as usize] = vi as i32;
        }
        v[vi] = tag;
    }
    0
}

/// Form element ek from vertex vk and its uneliminated neighbors
/// (ims_mdm).
fn mdm(vk: usize, tail: &mut usize, v: &mut [i32], l: &mut [i32], last: &[i32], next: &[i32]) {
    let tag = v[vk];
    *tail = vk;
    let mut ls = l[vk] as usize;
    loop {
        let s = ls;
        if s == 0 {
            break;
        }
        ls = l[s] as usize;
        let vs = v[s] as usize;
        if next[vs] >= 0 {
            // an uneliminated vertex
            v[vs] = tag;
            l[*tail] = s as i32;
            *tail = s;
        } else {
            // an active element: add its unmarked vertices
            let es = vs;
            let mut lb = l[es] as usize;
            let blpmax = last[es];
            for _ in 0..blpmax {
                let b = lb;
                lb = l[b] as usize;
                let vb = v[b] as usize;
                if v[vb] >= tag {
                    continue;
                }
                v[vb] = tag;
                l[*tail] = b as i32;
                *tail = b;
            }
            v[es] = tag;
        }
    }
    l[*tail] = 0;
}

/// Purge inactive elements and do mass elimination (ims_mdp).
#[allow(clippy::too_many_arguments)]
fn mdp(
    k: &mut i32,
    ek: usize,
    tail: &mut usize,
    v: &mut [i32],
    l: &mut [i32],
    head: &mut [i32],
    last: &mut [i32],
    next: &mut [i32],
) {
    let tag = v[ek];
    let mut li = ek;
    let ilpmax = last[ek];
    let mut free = 0;
    for _ in 0..ilpmax {
        let i = li;
        li = l[i] as usize;
        let vi = v[li] as usize;
        // remove vi from its degree list
        if last[vi] != 0 {
            if last[vi] > 0 {
                next[last[vi] as usize] = next[vi];
            } else {
                head[(-last[vi]) as usize] = next[vi];
            }
            if next[vi] > 0 {
                last[next[vi] as usize] = last[vi];
            }
        }
        // remove inactive items from the element list of vi
        let mut ls = vi;
        loop {
            let s = ls;
            ls = l[s] as usize;
            if ls == 0 {
                break;
            }
            let es = v[ls] as usize;
            if v[es] >= tag {
                free = ls;
                l[s] = l[ls];
                ls = s;
            }
        }
        let lvi = l[vi] as usize;
        if lvi == 0 {
            // vi is interior to ek: eliminate it
            l[i] = l[li];
            li = i;
            *k += 1;
            next[vi] = -*k;
            last[ek] -= 1;
            continue;
        }
        if l[lvi] == 0 && next[v[lvi] as usize] < 0 {
            // vi is in one other element, evi, besides ek
            let evi = v[lvi] as usize;
            if v[evi] >= 0 {
                // the first prototype vertex of evi
                last[vi] = evi as i32;
                v[evi] = -1;
                l[*tail] = li as i32;
                *tail = li;
                l[i] = l[li];
                li = i;
            } else {
                // a duplicate vertex
                last[vi] = 0;
                v[evi] -= 1;
            }
        } else {
            last[vi] = -(ek as i32);
        }
        // put ek at the head of the element list of vi
        v[free] = ek as i32;
        l[free] = l[vi];
        l[vi] = free as i32;
    }
    l[*tail] = 0;
}

/// Update the degrees of the uneliminated vertices of ek (ims_mdu).
fn mdu(
    ek: usize,
    dmin: &mut usize,
    v: &mut [i32],
    l: &[i32],
    head: &mut [i32],
    last: &mut [i32],
    next: &mut [i32],
) {
    let mut tag = v[ek] - last[ek];
    let mut i = ek;
    let ilpmax = last[ek];
    'vertices: for _ in 0..ilpmax {
        i = l[i] as usize;
        let vi = v[i] as usize;
        if last[vi] == 0 {
            continue;
        }
        let dvi;
        if last[vi] > 0 {
            // a prototype vertex: degree from its element evi
            let evi = last[vi] as usize;
            dvi = last[ek] + last[evi] + v[evi];
            v[evi] = 0;
        } else {
            // an ordinary vertex: count its neighbors not already counted
            tag += 1;
            let mut d = last[ek];
            let mut s = l[vi] as usize;
            loop {
                s = l[s] as usize;
                if s == 0 {
                    break;
                }
                let vs = v[s] as usize;
                if next[vs] >= 0 {
                    v[vs] = tag;
                    d += 1;
                    continue;
                }
                let es = vs;
                if v[es] < 0 {
                    // an outmatched vertex: mark it and its elements
                    last[vi] = 0;
                    v[es] -= 1;
                    loop {
                        s = l[s] as usize;
                        if s == 0 {
                            continue 'vertices;
                        }
                        let es = v[s] as usize;
                        if v[es] < 0 {
                            v[es] -= 1;
                        }
                    }
                }
                let mut b = es;
                let blpmax = last[es];
                for _ in 0..blpmax {
                    b = l[b] as usize;
                    let vb = v[b] as usize;
                    if v[vb] >= tag {
                        continue;
                    }
                    v[vb] = tag;
                    d += 1;
                }
            }
            dvi = d;
        }
        // insert vi in the degree list
        next[vi] = head[dvi as usize];
        head[dvi as usize] = vi as i32;
        last[vi] = -dvi;
        if next[vi] > 0 {
            last[next[vi] as usize] = vi as i32;
        }
        if (dvi as usize) < *dmin {
            *dmin = dvi as usize;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn star_center_is_numbered_last() {
        // node 1 connected to nodes 2, 3, and 4; the degree 2 list holds
        // 4, 3, 2, so node 4 is eliminated first
        let ia = [1, 5, 7, 9, 11];
        let ja = [1, 2, 3, 4, 2, 1, 3, 1, 4, 1];
        let mut p = [0; 4];
        assert_eq!(odrv(&ia, &ja, &mut p), 0);
        let mut q = p;
        q.sort();
        assert_eq!(q, [1, 2, 3, 4]);
        assert_eq!(p[0], 4);
    }
}
