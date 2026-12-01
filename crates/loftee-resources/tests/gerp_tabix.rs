//! The tabix GERP reader against a direct sum: `tests/data/gerp_mini.txt.gz`
//! holds chromosome 1 at 1..=70000 without 20001..=36000 (a run of empty
//! 16 kb windows) and chromosome 2 at 5..=9000, with the values of `val`.

use std::path::PathBuf;

use loftee_resources::GerpTabix;

fn val(c: i64, p: i64) -> f64 {
    ((p * 7919 + c * 104729) % 2001 - 1000) as f64 / 100.0
}

fn present(c: i64, p: i64) -> bool {
    match c {
        1 => (1..=70000).contains(&p) && !(20001..=36000).contains(&p),
        2 => (5..=9000).contains(&p),
        _ => false,
    }
}

#[test]
fn sums_equal_direct_sums() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/gerp_mini.txt.gz");
    let t = GerpTabix::open(&path).unwrap();
    let mut cases: Vec<(i64, i64, i64)> = vec![
        (1, 1, 1),
        (1, 16384, 16385),
        (1, 19990, 36010),
        (1, 25000, 30000),
        (1, 36001, 36001),
        (1, 69990, 80000),
        (1, 100000, 100010),
        (1, 0, 3),
        (2, 1, 10),
        (2, 8990, 9500),
    ];
    // pseudo-random intervals, some reversed
    let mut x: i64 = 12345;
    for _ in 0..300 {
        x = (x * 1103515245 + 12345) % 2147483648;
        let a = x % 72000;
        x = (x * 1103515245 + 12345) % 2147483648;
        let len = x % 700;
        let c = 1 + (x % 2);
        if x % 3 == 0 {
            cases.push((c, a + len, a));
        } else {
            cases.push((c, a, a + len));
        }
    }
    for (c, a, b) in cases {
        let (lo, hi) = (a.min(b), a.max(b));
        let want: f64 = (lo..=hi)
            .filter(|&p| present(c, p))
            .map(|p| val(c, p))
            .sum();
        let got = t.interval_sum(&c.to_string(), a, b).unwrap();
        assert!(
            (got - want).abs() < 1e-6,
            "{c}:{a}-{b}: got {got}, want {want}"
        );
    }
    assert_eq!(t.interval_sum("X", 1, 100).unwrap(), 0.0);
}

/// The real GRCh37 file against direct sums of its lines (2026-12-01);
/// skipped without `resources/grch37`. The file's index is VCF-format with
/// no REF column, so htslib 1.24's `tabix` drops the first base of every
/// query (the record is zero-length); htslib 1.9, in the oracle image, and
/// loftee sum the whole interval.
#[test]
fn real_file_equals_tabix_command() {
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../resources"));
    let path = res.join("grch37/GERP_scores.final.sorted.txt.gz");
    if !path.exists() {
        eprintln!("skipped: no {}", path.display());
        return;
    }
    let t = GerpTabix::open(&path).unwrap();
    for (chrom, a, b, want) in [
        ("21", 33031935, 33032200, -22.2682),
        ("22", 50000500, 50000000, 4.2695),
        ("1", 69091, 70008, 875.07311),
        ("X", 100000, 100100, 0.0),
        ("MT", 1, 50, 0.0),
        ("21", 48129000, 48130000, 0.0),
    ] {
        let got = t.interval_sum(chrom, a, b).unwrap();
        assert!(
            (got - want).abs() < 1e-6,
            "{chrom}:{a}-{b}: {got} vs {want}"
        );
    }
}
