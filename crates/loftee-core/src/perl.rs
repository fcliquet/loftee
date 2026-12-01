//! Numbers written as Perl writes them.
//!
//! Perl turns a floating-point number into a string with `%.15g`
//! (`PERCENTILE:0.690265486725664`, `GERP_DIST:-466.968362774235`), and an
//! integer bare. LOFTEE's `LoF_info` values go through that, so loftee must
//! print the same digits.

/// A number as Perl stringifies a double (`%.15g`, Perl's `NV` format).
///
/// - 15 significant digits, trailing zeros dropped;
/// - exponent form when the exponent is below −4 or at least 15
///   (`1e-05`, `1e+15`), with at least two exponent digits as C prints them;
/// - `-0` for negative zero, `Inf`/`-Inf`/`NaN` as Perl prints them.
pub fn fmt_g15(x: f64) -> String {
    if x.is_nan() {
        return "NaN".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "Inf" } else { "-Inf" }.to_string();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    const P: i32 = 15;
    // Round to P significant digits first: the exponent is the one after
    // rounding (9.999...e2 may become 1.00e3).
    let sci = format!("{:.*e}", (P - 1) as usize, x);
    let (mantissa, exp) = sci.split_once('e').expect("Rust `e` format");
    let exp: i32 = exp.parse().expect("exponent");
    if !(-4..P).contains(&exp) {
        let mantissa = strip_zeros(mantissa);
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{mantissa}e{sign}{:02}", exp.abs())
    } else {
        let decimals = (P - 1 - exp) as usize;
        strip_zeros(&format!("{:.*}", decimals, x)).to_string()
    }
}

/// Drops trailing zeros after a decimal point, and the point if nothing is left.
fn strip_zeros(s: &str) -> &str {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.')
    } else {
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oracle_values() {
        assert_eq!(fmt_g15(218.0 / 219.0), "0.995433789954338");
        assert_eq!(fmt_g15(78.0 / 113.0), "0.690265486725664");
        assert_eq!(fmt_g15(0.289999961853027), "0.289999961853027");
        assert_eq!(fmt_g15(-1387.91), "-1387.91");
        assert_eq!(fmt_g15(-56.769), "-56.769");
    }

    #[test]
    fn integers_print_bare() {
        assert_eq!(fmt_g15(1.0), "1");
        assert_eq!(fmt_g15(-268.0), "-268");
        assert_eq!(fmt_g15(0.0), "0");
        assert_eq!(fmt_g15(100_000_000_000_000.0), "100000000000000");
    }

    #[test]
    fn exponent_form() {
        assert_eq!(fmt_g15(1e15), "1e+15");
        assert_eq!(fmt_g15(0.00001), "1e-05");
        assert_eq!(fmt_g15(0.0001), "0.0001");
        assert_eq!(fmt_g15(1.5e-7), "1.5e-07");
        assert_eq!(fmt_g15(-2.5e100), "-2.5e+100");
    }

    #[test]
    fn rounding_carries_into_the_exponent() {
        assert_eq!(fmt_g15(999_999_999_999_999.9), "1e+15");
        assert_eq!(fmt_g15(0.99999999999999999), "1");
    }
}
