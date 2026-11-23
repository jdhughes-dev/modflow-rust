//! Reverse Cuthill-McKee ordering (rcm.f90: genrcm and the routines it
//! calls).
//!
//! The adjacency structure is the coefficient matrix structure, 1-based,
//! diagonal included. Node numbers are 1-based, as in the Fortran.

/// Reverse Cuthill-McKee permutation of the graph of `ia` and `ja`: perm(i)
/// is the node placed at position i (genrcm).
pub fn genrcm(ia: &[i32], ja: &[i32], perm: &mut [i32]) {
    let n = ia.len() - 1;
    let mut mask = vec![1; n];
    let mut level_row = vec![0; n + 1];
    let mut deg = vec![0; n];
    let mut visited = vec![false; n];
    let mut num = 1;
    for i in 1..=n {
        if mask[i - 1] != 0 {
            let mut root = i as i32;
            root_find(
                &mut root,
                ia,
                ja,
                &mut mask,
                &mut level_row,
                &mut perm[num - 1..],
            );
            let iccsze = rcm(
                root,
                ia,
                ja,
                &mut mask,
                &mut perm[num - 1..],
                &mut deg,
                &mut visited,
            );
            num += iccsze;
            if n < num {
                return;
            }
        }
    }
}

/// Number the connected component of `root` in reverse Cuthill-McKee
/// order into `perm`, unmask it, and return its size (rcm).
fn rcm(
    root: i32,
    ia: &[i32],
    ja: &[i32],
    mask: &mut [i32],
    perm: &mut [i32],
    deg: &mut [i32],
    visited: &mut [bool],
) -> usize {
    let iccsze = degree(root, ia, ja, mask, deg, perm, visited);
    mask[(root - 1) as usize] = 0;
    if iccsze == 1 {
        return 1;
    }
    let mut lvlend = 0;
    let mut lnbr = 1;
    while lvlend < lnbr {
        let lbegin = lvlend + 1;
        lvlend = lnbr;
        for i in lbegin..=lvlend {
            // unnumbered neighbors of the node, in increasing degree
            let node = perm[i - 1] as usize;
            let fnbr = lnbr + 1;
            for &nbr in &ja[(ia[node - 1] - 1) as usize..(ia[node] - 1) as usize] {
                if mask[(nbr - 1) as usize] != 0 {
                    lnbr += 1;
                    mask[(nbr - 1) as usize] = 0;
                    perm[lnbr - 1] = nbr;
                }
            }
            if lnbr <= fnbr {
                continue;
            }
            let mut k = fnbr;
            while k < lnbr {
                let mut l = k;
                k += 1;
                let nbr = perm[k - 1];
                while fnbr < l {
                    let lperm = perm[l - 1];
                    if deg[(lperm - 1) as usize] <= deg[(nbr - 1) as usize] {
                        break;
                    }
                    perm[l] = lperm;
                    l -= 1;
                }
                perm[l] = nbr;
            }
        }
    }
    perm[..iccsze].reverse();
    iccsze
}

/// Degree of each masked node in the connected component of `root`,
/// counting the node itself; the component is listed in `ls` and its size
/// returned (degree). `visited` marks nodes listed, where the Fortran
/// negates their row pointers.
fn degree(
    root: i32,
    ia: &[i32],
    ja: &[i32],
    mask: &[i32],
    deg: &mut [i32],
    ls: &mut [i32],
    visited: &mut [bool],
) -> usize {
    ls[0] = root;
    visited[(root - 1) as usize] = true;
    let mut lvlend = 0;
    let mut iccsze = 1;
    loop {
        let lbegin = lvlend + 1;
        lvlend = iccsze;
        for i in lbegin..=lvlend {
            let node = ls[i - 1] as usize;
            let mut ideg = 0;
            for &nbr in &ja[(ia[node - 1] - 1) as usize..(ia[node] - 1) as usize] {
                if mask[(nbr - 1) as usize] != 0 {
                    ideg += 1;
                    if !visited[(nbr - 1) as usize] {
                        visited[(nbr - 1) as usize] = true;
                        iccsze += 1;
                        ls[iccsze - 1] = nbr;
                    }
                }
            }
            deg[node - 1] = ideg;
        }
        if iccsze == lvlend {
            break;
        }
    }
    for i in 0..iccsze {
        visited[(ls[i] - 1) as usize] = false;
    }
    iccsze
}

/// Pseudo-peripheral node of the component of `root`, which it replaces
/// (root_find).
fn root_find(
    root: &mut i32,
    ia: &[i32],
    ja: &[i32],
    mask: &mut [i32],
    level_row: &mut [i32],
    level: &mut [i32],
) {
    let mut level_num = level_set(*root, ia, ja, mask, level_row, level);
    let iccsze = (level_row[level_num] - 1) as usize;
    if level_num == 1 || level_num == iccsze {
        return;
    }
    loop {
        // the node of the last level with the fewest masked neighbors
        let mut mindeg = iccsze;
        let jstrt = level_row[level_num - 1] as usize;
        *root = level[jstrt - 1];
        if jstrt < iccsze {
            for j in jstrt..=iccsze {
                let node = level[j - 1] as usize;
                let mut ndeg = 0;
                for &nabor in &ja[(ia[node - 1] - 1) as usize..(ia[node] - 1) as usize] {
                    if mask[(nabor - 1) as usize] > 0 {
                        ndeg += 1;
                    }
                }
                if ndeg < mindeg {
                    *root = node as i32;
                    mindeg = ndeg;
                }
            }
        }
        let level_num2 = level_set(*root, ia, ja, mask, level_row, level);
        if level_num2 <= level_num {
            break;
        }
        level_num = level_num2;
        if iccsze <= level_num {
            break;
        }
    }
}

/// Level structure rooted at `root` over masked nodes; returns the number
/// of levels, with level i in level(level_row(i):level_row(i+1)-1)
/// (level_set).
fn level_set(
    root: i32,
    ia: &[i32],
    ja: &[i32],
    mask: &mut [i32],
    level_row: &mut [i32],
    level: &mut [i32],
) -> usize {
    mask[(root - 1) as usize] = 0;
    level[0] = root;
    let mut level_num = 0;
    let mut lvlend = 0;
    let mut iccsze = 1;
    loop {
        let lbegin = lvlend + 1;
        lvlend = iccsze;
        level_num += 1;
        level_row[level_num - 1] = lbegin as i32;
        for i in lbegin..=lvlend {
            let node = level[i - 1] as usize;
            for &nbr in &ja[(ia[node - 1] - 1) as usize..(ia[node] - 1) as usize] {
                if mask[(nbr - 1) as usize] != 0 {
                    iccsze += 1;
                    level[iccsze - 1] = nbr;
                    mask[(nbr - 1) as usize] = 0;
                }
            }
        }
        if iccsze <= lvlend {
            break;
        }
    }
    level_row[level_num] = lvlend as i32 + 1;
    for i in 0..iccsze {
        mask[(level[i] - 1) as usize] = 1;
    }
    level_num
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn path_numbered_from_an_end() {
        // path 2 - 1 - 3, diagonal first in each row
        let ia = [1, 4, 6, 8];
        let ja = [1, 2, 3, 2, 1, 3, 1];
        let mut perm = [0; 3];
        genrcm(&ia, &ja, &mut perm);
        assert_eq!(perm, [3, 1, 2]);
    }

    #[test]
    fn separate_components_are_numbered_in_turn() {
        let ia = [1, 2, 3];
        let ja = [1, 2];
        let mut perm = [0; 2];
        genrcm(&ia, &ja, &mut perm);
        assert_eq!(perm, [1, 2]);
    }
}
