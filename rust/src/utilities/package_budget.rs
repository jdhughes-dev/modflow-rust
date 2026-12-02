//! Flows of a flow model's package read back from a budget file
//! (PackageBudget.f90).

pub mod ffi;

/// Copy `nodelist.len()` entries read from a budget file; `src_auxvar` and
/// `auxvar` hold `src_naux` and `naux` values for each entry (copy_values).
#[allow(clippy::too_many_arguments)]
pub fn copy_values(
    src_nodelist: &[i32],
    src_flow: &[f64],
    src_auxvar: &[f64],
    src_naux: usize,
    nodelist: &mut [i32],
    flow: &mut [f64],
    auxvar: &mut [f64],
    naux: usize,
) {
    for i in 0..nodelist.len() {
        nodelist[i] = src_nodelist[i];
        flow[i] = src_flow[i];
        for j in 0..naux {
            auxvar[i * naux + j] = src_auxvar[i * src_naux + j];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn copy() {
        let (mut n, mut q, mut a) = ([0; 2], [0.0; 2], [0.0; 4]);
        copy_values(
            &[3, 4, 5],
            &[1., 2., 3.],
            &[1., 2., 3., 4., 5., 6.],
            2,
            &mut n,
            &mut q,
            &mut a,
            2,
        );
        assert_eq!((n, q, a), ([3, 4], [1., 2.], [1., 2., 3., 4.]));
    }
}
