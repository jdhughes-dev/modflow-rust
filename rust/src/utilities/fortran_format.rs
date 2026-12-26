//! Numbers written as gfortran writes them with the F, E, ES, G, G0, and I
//! edit descriptors.
//!
//! Values are rounded exactly, ties to even, as gfortran does; a field too
//! narrow for its value is filled with asterisks.

/// Right-justify `s` in a field of `w` characters, or fill it with
/// asterisks if it does not fit. A leading zero before the decimal point is
/// dropped first if that makes it fit.
fn field(s: String, w: usize) -> String {
    let s = if s.len() > w {
        if let Some(rest) = s.strip_prefix("0.") {
            format!(".{rest}")
        } else if let Some(rest) = s.strip_prefix("-0.") {
            format!("-.{rest}")
        } else {
            s
        }
    } else {
        s
    };
    if s.len() > w {
        "*".repeat(w)
    } else {
        format!("{s:>w$}")
    }
}

/// Fw.d
pub fn f(w: usize, d: usize, x: f64) -> String {
    let mut s = format!("{x:.d$}");
    if d == 0 {
        s.push('.');
    }
    // a negative value that rounds to zero keeps its sign
    if x.is_sign_negative() && !s.starts_with('-') {
        s.insert(0, '-');
    }
    field(s, w)
}

/// Decimal digits and exponent of x rounded to n significant digits, such
/// that x = 0.d1d2...dn * 10^exp; zero has exponent 0.
fn digits(x: f64, n: usize) -> (String, i32) {
    if x == 0.0 {
        return ("0".repeat(n), 0);
    }
    let s = format!("{:.*e}", n - 1, x.abs());
    let (mant, exp) = s.split_once('e').unwrap();
    let digits: String = mant.chars().filter(|c| *c != '.').collect();
    (digits, exp.parse::<i32>().unwrap() + 1)
}

/// The exponent part of an E or ES field: E and a sign and two digits, or a
/// sign and three digits without the E when it needs three, unless `e`
/// digits are given.
fn exponent(exp: i32, e: Option<usize>) -> String {
    let sign = if exp < 0 { '-' } else { '+' };
    let a = exp.unsigned_abs();
    match e {
        Some(e) => format!("E{sign}{a:0e$}"),
        None if a <= 99 => format!("E{sign}{a:02}"),
        None => format!("{sign}{a:03}"),
    }
}

fn sign(x: f64) -> &'static str {
    if x.is_sign_negative() { "-" } else { "" }
}

/// 1PEw.d (and ESw.d, which writes the same for these values): one digit
/// before the decimal point; `e` is the number of exponent digits if given.
pub fn es(w: usize, d: usize, x: f64, e: Option<usize>) -> String {
    let (dg, exp) = digits(x, d + 1);
    let exp = if x == 0.0 { 0 } else { exp - 1 };
    let s = format!("{}{}.{}{}", sign(x), &dg[..1], &dg[1..], exponent(exp, e));
    field(s, w)
}

/// G0 of a double precision value: 17 significant digits, in F form when
/// the value is from 0.1 to 1e17 and in E form otherwise.
pub fn g0(x: f64) -> String {
    const D: usize = 17;
    if let Some(s) = not_finite(x, false) {
        return s;
    }
    let (dg, k) = digits(x, D);
    if x == 0.0 {
        return format!("{}0.{}", sign(x), &dg[1..]);
    }
    if (0..=D as i32).contains(&k) {
        let k = k as usize;
        let int = if k == 0 { "0" } else { &dg[..k] };
        format!("{}{}.{}", sign(x), int, &dg[k..])
    } else {
        format!("{}0.{}{}", sign(x), dg, exponent(k, Some(3)))
    }
}

/// 1PGw.d: F editing with d significant digits and four trailing blanks
/// when the value rounds to 0.1 or more and less than 10^d, or zero, and
/// 1PEw.d otherwise.
pub fn pg(w: usize, d: usize, x: f64) -> String {
    pg_e(w, d, None, x)
}

/// 1PGw.dEe, or 1PGw.d when `e` is none: as `pg`, with e + 2 trailing
/// blanks and an e-digit exponent.
pub fn pg_e(w: usize, d: usize, e: Option<usize>, x: f64) -> String {
    let nb = e.map_or(4, |e| e + 2);
    let blanks = " ".repeat(nb);
    if x == 0.0 {
        return format!("{}{blanks}", f(w - nb, d - 1, x));
    }
    let (_, k) = digits(x, d);
    if (0..=d as i32).contains(&k) {
        format!("{}{blanks}", f(w - nb, d - k as usize, x))
    } else {
        es(w, d, x, e)
    }
}

/// Gw.d, or Gw.dEe if `e` is given: F editing with d significant digits
/// and four (or e + 2) trailing blanks when the value rounds to 0.1 or more
/// and less than 10^d, or zero, and Ew.d (Ew.dEe) otherwise.
pub fn g(w: usize, d: usize, e: Option<usize>, x: f64) -> String {
    if let Some(s) = not_finite(x, true) {
        return field(s, w);
    }
    let n = e.map_or(4, |e| e + 2);
    if x == 0.0 {
        return format!("{}{}", f(w - n, d - 1, x), " ".repeat(n));
    }
    let (dg, k) = digits(x, d);
    if (0..=d as i32).contains(&k) {
        format!("{}{}", f(w - n, d - k as usize, x), " ".repeat(n))
    } else {
        field(format!("{}0.{}{}", sign(x), dg, exponent(k, e)), w)
    }
}

/// NaN or an infinity as gfortran writes it, in full (Infinity) when the
/// field is given a width and abbreviated (Inf) for G0.
fn not_finite(x: f64, full: bool) -> Option<String> {
    if x.is_nan() {
        Some("NaN".to_string())
    } else if x.is_infinite() {
        let inf = if full { "Infinity" } else { "Inf" };
        Some(format!("{}{inf}", sign(x)))
    } else {
        None
    }
}

/// Iw
pub fn i(w: usize, n: i64) -> String {
    field(n.to_string(), w)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pg_e_matches_gfortran() {
        // gfortran, '(1pg25.15e3)'
        let want = [
            (0.0, "    0.00000000000000     "),
            (1.5, "    1.50000000000000     "),
            (-123456.789, "   -123456.789000000     "),
            (1.0e20, "   1.000000000000000E+020"),
            (2.5e-7, "   2.500000000000000E-007"),
        ];
        for (x, s) in want {
            assert_eq!(pg_e(25, 15, Some(3), x), s);
        }
    }

    #[test]
    fn matches_gfortran() {
        let g: Vec<String> = [
            0.0,
            -0.0,
            1.0,
            -1.5,
            0.1,
            123456.789,
            1e-5,
            1.234_567_890_123_456_8e20,
            1e100,
            1e-100,
            0.125,
            2.5,
            1e16,
        ]
        .iter()
        .map(|&x| g0(x))
        .collect();
        assert_eq!(
            g.join(","),
            "0.0000000000000000,-0.0000000000000000,1.0000000000000000,\
             -1.5000000000000000,0.10000000000000001,123456.78900000000,\
             0.10000000000000001E-004,0.12345678901234568E+021,\
             0.10000000000000000E+101,0.10000000000000000E-099,\
             0.12500000000000000,2.5000000000000000,10000000000000000."
        );
        assert_eq!(f(17, 4, 0.125), "           0.1250");
        assert_eq!(f(17, 4, -0.00005), "          -0.0001");
        assert_eq!(es(17, 4, 1.00005e5, None), "       1.0000E+05");
        assert_eq!(es(17, 4, 1e100, Some(3)), "      1.0000E+100");
        assert_eq!(es(17, 4, 0.0, Some(3)), "      0.0000E+000");
        assert_eq!(f(15, 2, 0.125), "           0.12");
        assert_eq!(f(15, 2, -0.004), "          -0.00");
        assert_eq!(f(15, 2, 1e12), "***************");
        assert_eq!(i(5, 12), "   12");
        assert_eq!(pg(15, 8, 0.0), "  0.0000000    ");
        assert_eq!(pg(15, 8, -0.0), " -0.0000000    ");
        assert_eq!(pg(15, 8, 99999999.4), "  99999999.    ");
        assert_eq!(pg(14, 7, 99999999.4), " 9.9999999E+07");
        assert_eq!(pg(15, 8, -2.345e-12), "-2.34500000E-12");
    }
}
