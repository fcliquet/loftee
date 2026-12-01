//! `loftee_interval_gerp` against the Perl oracle (`oracle/gerp/`): 1,230
//! intervals, forward and reversed, 1 bp to 20 kb, printed as Perl prints
//! them. Needs `resources/gerp_conservation_scores.homo_sapiens.GRCh38.bw`
//! (or `LOFTEE_RESOURCES`); skipped without it, as in CI.

use std::path::PathBuf;

use loftee_core::perl::fmt_g15;
use loftee_kent::{BigWig, SummarySource};

fn resources() -> PathBuf {
    std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../resources"))
}

#[test]
fn every_oracle_interval_matches() {
    let bw_path = resources().join("gerp_conservation_scores.homo_sapiens.GRCh38.bw");
    if !bw_path.exists() {
        eprintln!("skipped: {} not found", bw_path.display());
        return;
    }
    let bw = BigWig::open(&bw_path).expect("open bigWig");
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../oracle/gerp/golden_gerp_intervals.tsv");
    let text = std::fs::read_to_string(golden).expect("golden file");
    let mut tested = 0;
    let mut wrong = Vec::new();
    for line in text.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (chrom, a, b, want) = (f[0], f[1].parse().unwrap(), f[2].parse().unwrap(), f[3]);
        let got = fmt_g15(bw.loftee_interval_gerp(chrom, a, b).expect("query"));
        tested += 1;
        if got != want {
            wrong.push(format!("{chrom}:{a}-{b} want {want} got {got}"));
        }
        // the exact base-level sum (`gerp-exact`) against the probe's own
        let exact = fmt_g15(bw.exact_interval_sum(chrom, a, b).expect("query"));
        if exact != f[10] {
            wrong.push(format!("{chrom}:{a}-{b} exact want {} got {exact}", f[10]));
        }
    }
    assert_eq!(tested, 1230, "golden rows");
    assert!(
        wrong.is_empty(),
        "{} of {tested} differ:\n{}",
        wrong.len(),
        wrong[..wrong.len().min(20)].join("\n")
    );
}
