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

/// The number Perl reads from a string: leading whitespace skipped, then
/// the longest decimal number (`1.5e-3`), `Inf`/`NaN`; 0 if none.
pub fn numify(s: &str) -> f64 {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = 0;
    if matches!(b.first(), Some(b'+' | b'-')) {
        i = 1;
    }
    let lower = t[i..].to_ascii_lowercase();
    let sign = if b.first() == Some(&b'-') { -1.0 } else { 1.0 };
    if lower.starts_with("inf") {
        return sign * f64::INFINITY;
    }
    if lower.starts_with("nan") {
        return f64::NAN;
    }
    let digits = |i: &mut usize| {
        let start = *i;
        while *i < b.len() && b[*i].is_ascii_digit() {
            *i += 1;
        }
        *i - start
    };
    let mut n = digits(&mut i);
    if i < b.len() && b[i] == b'.' {
        i += 1;
        n += digits(&mut i);
    }
    if n == 0 {
        return 0.0;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if matches!(b.get(j), Some(b'+' | b'-')) {
            j += 1;
        }
        if digits(&mut j) > 0 {
            i = j;
        }
    }
    t[..i].parse().unwrap_or(0.0)
}

/// Perl's `substr($s, $offset)` / `substr($s, $offset, $length)`
/// (`Perl_translate_substr_offsets`): a negative offset counts from the
/// end, a negative length leaves that many characters off the end, a range
/// partly outside the string is clipped, and an offset past the end (or a
/// range wholly before the start) gives `undef`, here `None`.
pub fn substr(s: &str, offset: i64, length: Option<i64>) -> Option<&str> {
    let cur = s.len() as i64;
    let mut p1 = offset;
    if offset < 0 && cur > 0 {
        p1 = offset + cur;
    }
    if p1 > cur {
        return None;
    }
    let mut p2 = match length {
        None => cur,
        Some(l) if l < 0 => cur + l,
        Some(l) if p1 < 0 => p1 + l,
        Some(l) => cur.min(p1 + l),
    };
    if p2 < 0 {
        if p1 < 0 {
            return None;
        }
        p2 = 0;
    } else if p1 < 0 {
        p1 = 0;
    }
    if p2 < p1 {
        p2 = p1;
    }
    if p2 > cur {
        p2 = cur;
    }
    s.get(p1 as usize..p2 as usize)
}

/// [`substr`] where Perl's `undef` reads as the empty string.
pub fn substr_or_empty(s: &str, offset: i64, length: Option<i64>) -> &str {
    substr(s, offset, length).unwrap_or("")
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
    fn numify_as_perl() {
        assert_eq!(numify("   1.4359596e-01"), 0.14359596);
        assert_eq!(numify("-1.23\n"), -1.23);
        assert_eq!(numify("NA"), 0.0);
        assert_eq!(numify("3abc"), 3.0);
        assert_eq!(numify("1e"), 1.0);
        assert_eq!(numify(".5"), 0.5);
        assert_eq!(numify(""), 0.0);
    }

    #[test]
    fn substr_as_perl() {
        // perl 5.34: substr("abc", ...) for each (offset, length)
        let cases: [(i64, Option<i64>, Option<&str>); 17] = [
            (-5, None, Some("abc")),
            (-5, Some(3), Some("a")),
            (-3, None, Some("abc")),
            (3, None, Some("")),
            (4, None, None),
            (5, None, None),
            (1, Some(-1), Some("b")),
            (1, Some(-5), Some("")),
            (-2, Some(-1), Some("b")),
            (-4, Some(2), Some("a")),
            (-4, Some(-3), Some("")),
            (0, Some(0), Some("")),
            (3, Some(0), Some("")),
            (4, Some(0), None),
            (2, Some(10), Some("c")),
            (-10, Some(8), Some("a")),
            (-10, Some(6), None),
        ];
        for (o, l, want) in cases {
            assert_eq!(substr("abc", o, l), want, "substr(abc, {o}, {l:?})");
        }
        assert_eq!(substr("", -3, None), Some(""));
        assert_eq!(substr("", 0, Some(3)), Some(""));
    }

    #[test]
    fn rounding_carries_into_the_exponent() {
        assert_eq!(fmt_g15(999_999_999_999_999.9), "1e+15");
        assert_eq!(fmt_g15(0.99999999999999999), "1");
    }
}
