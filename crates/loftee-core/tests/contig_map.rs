//! `--contig-map`: synonyms on top of the built-in naming rule. A separate
//! test binary, as the synonyms are process-wide and set once.

use loftee_core::contig::{canonical, load_synonyms};

#[test]
fn refseq_names_resolve_through_the_map() {
    let n =
        load_synonyms("1\tNC_000001.11\nNC_000023.11 X\n# comment\n\nchrM NC_012920.1\n").unwrap();
    assert_eq!(n, 6);
    assert_eq!(canonical("NC_000001.11"), "1");
    assert_eq!(canonical("NC_000023.11"), "X");
    assert_eq!(canonical("NC_012920.1"), "MT");
    assert_eq!(canonical("chr1"), "1");
    assert_eq!(canonical("chr22"), "22");
    assert!(load_synonyms("2 NC_000002.12").is_err());
}
