//! Division under a test that the divisor is usable.
//!
//! MODFLOW traps floating-point division by zero and invalid operations. A
//! division the Fortran makes only when a test passes may be computed by the
//! compiled Rust before the test, with the result discarded when it fails, so
//! a zero divisor would trap. Dividing by one when the test fails gives the
//! same result without the trap. The divisor passes through `black_box`, so
//! the compiler can neither drop the test (it knows it holds inside the
//! caller's branch) nor move the division ahead of the branch.

use std::hint::black_box;

/// `num / den` when `ok`, otherwise `num` (the caller discards it).
pub fn guarded_div(num: f64, den: f64, ok: bool) -> f64 {
    num / black_box(if ok { den } else { 1.0 })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn divides_only_when_the_test_passes() {
        assert_eq!(guarded_div(1.0, 4.0, true), 0.25);
        assert_eq!(guarded_div(1.0, 0.0, false), 1.0);
    }
}
