//! Sine and cosine of an angle as gfortran computes them.
//!
//! gfortran evaluates the sine and cosine of one angle with a single call:
//! `sincos` where the C library has it (Linux), and otherwise `cexp` of the
//! imaginary angle (macOS). Apple's `cexp` does not always return the sine
//! `sin` does, so the same call is made here.

#[cfg(target_os = "macos")]
#[repr(C)]
struct Complex {
    re: f64,
    im: f64,
}

#[cfg(target_os = "macos")]
unsafe extern "C" {
    fn cexp(z: Complex) -> Complex;
}

/// Sine and cosine of `x`.
pub fn sin_cos(x: f64) -> (f64, f64) {
    #[cfg(target_os = "macos")]
    {
        // SAFETY: cexp reads its argument and returns a value
        let z = unsafe { cexp(Complex { re: 0.0, im: x }) };
        (z.im, z.re)
    }
    #[cfg(not(target_os = "macos"))]
    {
        (x.sin(), x.cos())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_sine_and_cosine_closely() {
        for i in 0..100 {
            let x = -4.0 + 0.08 * i as f64;
            let (s, c) = sin_cos(x);
            assert!((s - x.sin()).abs() <= 1.0e-15);
            assert!((c - x.cos()).abs() <= 1.0e-15);
        }
        assert_eq!(sin_cos(0.0), (0.0, 1.0));
    }
}
