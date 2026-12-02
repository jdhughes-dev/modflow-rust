//! Flows and heads a transport or particle-tracking model reads from the
//! files of a flow model (FlowModelInterface.f90).
//!
//! The decisions on reading a record, the checks of its time step, and the
//! copying of its values into the reduced cells of the model; node numbers
//! are 1-based, as in the files.

pub mod ffi;

/// Kinds of budget term.
pub const TERM_PACKAGE: i32 = 0;
pub const TERM_FLOWJA: i32 = 1;
pub const TERM_SPDIS: i32 = 2;
pub const TERM_SAT: i32 = 3;
pub const TERM_STOSS: i32 = 4;
pub const TERM_STOSY: i32 = 5;

/// The file ended before a period of several time steps did.
#[derive(Debug, PartialEq)]
pub struct EndOfFile;

/// Whether to read the next record of a file for time step `kstp` of
/// period `kper` (advance_bfr, advance_hfr). The last record read is from
/// time step `hkstp`; `nextkper` is the period of the next record unless
/// `endoffile`. A record from a period of one time step is reused while the
/// model is in that period, or if it is the last; `Err` if the file ends
/// before a period of several time steps does.
pub fn read_next(
    kstp: i32,
    kper: i32,
    hkstp: i32,
    endoffile: bool,
    nextkper: i32,
) -> Result<bool, EndOfFile> {
    if kstp * kper > 1 {
        if hkstp == 1 {
            if endoffile || nextkper == kper + 1 {
                return Ok(false);
            }
        } else if endoffile {
            return Err(EndOfFile);
        }
    }
    Ok(true)
}

/// Why the time step of a record does not match the model's.
#[derive(Debug, PartialEq)]
pub enum TdisError {
    Period,
    TimeStep,
}

/// Check a record of period `hkper` and time step `hkstp` against time step
/// `kstp` of period `kper`; the time step must match when the file has more
/// than one in the period.
pub fn check_tdis(kstp: i32, kper: i32, hkstp: i32, hkper: i32) -> Result<(), TdisError> {
    if kper != hkper {
        return Err(TdisError::Period);
    }
    if hkstp > 1 && kstp != hkstp {
        return Err(TdisError::TimeStep);
    }
    Ok(())
}

/// The kind of the budget term `budtxt`.
pub fn term_kind(budtxt: &[u8]) -> i32 {
    match budtxt.trim_ascii() {
        b"FLOW-JA-FACE" => TERM_FLOWJA,
        b"DATA-SPDIS" => TERM_SPDIS,
        b"DATA-SAT" => TERM_SAT,
        b"STO-SS" => TERM_STOSS,
        b"STO-SY" => TERM_STOSY,
        _ => TERM_PACKAGE,
    }
}

/// The reduced node number of user node `nu` (get_nodenumber); `nodereduced`
/// is empty for a grid that is not reduced.
pub fn reduced(nodereduced: &[i32], nu: i32) -> i32 {
    if nodereduced.is_empty() {
        nu
    } else {
        nodereduced[nu as usize - 1]
    }
}

/// Copy the first `ncomp` auxiliary values of each list entry into the
/// reduced cell of its source node; `auxvar` and `dst` hold `naux` and
/// `ncomp` values for each entry and cell.
pub fn set_from_list(
    nodereduced: &[i32],
    nodesrc: &[i32],
    naux: usize,
    auxvar: &[f64],
    ncomp: usize,
    dst: &mut [f64],
) {
    for (i, &nu) in nodesrc.iter().enumerate() {
        let nr = reduced(nodereduced, nu);
        if nr <= 0 {
            continue;
        }
        let k = (nr as usize - 1) * ncomp;
        for j in 0..ncomp {
            dst[k + j] = auxvar[i * naux + j];
        }
    }
}

/// Copy the flow of each user node into its reduced cell.
pub fn set_from_nodes(nodereduced: &[i32], flow: &[f64], dst: &mut [f64]) {
    for (i, &q) in flow.iter().enumerate() {
        let nr = reduced(nodereduced, i as i32 + 1);
        if nr <= 0 {
            continue;
        }
        dst[nr as usize - 1] = q;
    }
}

/// Copy the heads of layer `ilay` (1-based) into the reduced cells.
pub fn set_head_layer(nodereduced: &[i32], ilay: i32, head: &[f64], dst: &mut [f64]) {
    let ncpl = head.len() as i32;
    for (i, &h) in head.iter().enumerate() {
        let nu = (ilay - 1) * ncpl + i as i32 + 1;
        let nr = reduced(nodereduced, nu);
        if nr > 0 {
            dst[nr as usize - 1] = h;
        }
    }
}

/// Replace user node numbers by reduced ones.
pub fn reduce_nodes(nodereduced: &[i32], nodes: &mut [i32]) {
    for n in nodes.iter_mut() {
        *n = reduced(nodereduced, *n);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records() {
        assert_eq!(read_next(1, 1, 0, false, 0), Ok(true));
        assert_eq!(read_next(2, 1, 1, false, 2), Ok(false));
        assert_eq!(read_next(2, 1, 1, false, 1), Ok(true));
        assert_eq!(read_next(1, 3, 1, true, 0), Ok(false));
        assert_eq!(read_next(3, 1, 2, true, 0), Err(EndOfFile));
        assert_eq!(check_tdis(2, 1, 1, 2), Err(TdisError::Period));
        assert_eq!(check_tdis(2, 1, 3, 1), Err(TdisError::TimeStep));
        assert_eq!(check_tdis(2, 1, 1, 1), Ok(()));
        assert_eq!(term_kind(b"    DATA-SPDIS  "), TERM_SPDIS);
        assert_eq!(term_kind(b"             WEL"), TERM_PACKAGE);
    }

    #[test]
    fn reduction() {
        let nr = [1, 0, 2, -1];
        let mut dst = [0.0; 6];
        set_from_list(
            &nr,
            &[3, 2, 1],
            3,
            &[1., 2., 3., 4., 5., 6., 7., 8., 9.],
            3,
            &mut dst,
        );
        assert_eq!(dst, [7., 8., 9., 1., 2., 3.]);
        let mut d2 = [0.0; 2];
        set_from_nodes(&nr, &[1., 2., 3., 4.], &mut d2);
        assert_eq!(d2, [1., 3.]);
        let mut h = [0.0; 2];
        set_head_layer(&nr, 2, &[5., 6.], &mut h);
        assert_eq!(h, [0., 5.]);
        let mut n = [4, 3];
        reduce_nodes(&nr, &mut n);
        assert_eq!(n, [-1, 2]);
        let mut d3 = [0.0; 4];
        set_from_nodes(&[], &[1., 2., 3., 4.], &mut d3);
        assert_eq!(d3, [1., 2., 3., 4.]);
    }
}
