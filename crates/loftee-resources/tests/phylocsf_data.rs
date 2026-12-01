//! `phylocsf_data` (GRCh37) has a 0-based end: loftee reads it plus one, so
//! its rows look up by the GTF CDS like `phylocsf_summary`'s. Skipped
//! without `resources/grch37`.

use std::path::PathBuf;

use loftee_resources::phylocsf::TableKind;
use loftee_resources::PhyloCsf;

#[test]
fn data_rows_hold_the_gtf_cds() {
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../resources"));
    let path = res.join("grch37/phylocsf_gerp.sql");
    if !path.exists() {
        eprintln!("skipped: no {}", path.display());
        return;
    }
    let t = PhyloCsf::open(&path).unwrap();
    assert_eq!(t.kind, TableKind::Data);
    // ENST00000400454 exon 1: table 42218544-42218586, GTF CDS 42218545-42218587 (-, frame 0)
    let row = t.by_number("ENST00000400454", "1").unwrap();
    assert_eq!((row.start, row.stop), (42218544, 42218587));
    assert!(t.by_coords("ENST00000400454", 42218545, 42218587).is_some());
    let (_, max) = t.by_region("21", 42218545, 42218587, -1, 0).unwrap();
    assert!((max - 28.2843).abs() < 1e-9);
}
