//! Contig names, so that the same run works on `chr1` and on `1`.
//!
//! Every input (VCF, transcript models, reference, GERP, ancestor) is read
//! through a canonical name: no `chr` prefix, `MT` for the mitochondrion, and
//! GenBank accessions for UCSC-style unplaced, alt and decoy contigs. The
//! resolver that also checks lengths across inputs comes in roadmap phase 2;
//! this is the naming rule it builds on.

/// The canonical form of a contig name.
///
/// - `chr1` and `1` give `1`; `chrX` gives `X`.
/// - `chrM`, `M` and `MT` give `MT`.
/// - `chr1_KI270706v1_random`, `chrUn_KI270742v1` and `chr1_KI270762v1_alt`
///   give `KI270706.1`, `KI270742.1`, `KI270762.1` (Ensembl names them so).
/// - Anything else is returned unchanged.
pub fn canonical(name: &str) -> String {
    let base = name.strip_prefix("chr").unwrap_or(name);
    if base == "M" {
        return "MT".to_string();
    }
    if let Some(accession) = ucsc_accession(base) {
        return accession;
    }
    base.to_string()
}

/// Whether two names denote the same contig under [`canonical`].
pub fn same_contig(a: &str, b: &str) -> bool {
    canonical(a) == canonical(b)
}

/// `KI270706v1` in `1_KI270706v1_random` gives `KI270706.1`.
fn ucsc_accession(base: &str) -> Option<String> {
    let mut parts = base.split('_');
    parts.next()?;
    let accession = parts.next()?;
    let (id, version) = accession.rsplit_once('v')?;
    let starts_with_letter = id.chars().next()?.is_ascii_alphabetic();
    let version_is_number = !version.is_empty() && version.chars().all(|c| c.is_ascii_digit());
    if starts_with_letter && version_is_number {
        Some(format!("{id}.{version}"))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prefix_is_dropped() {
        assert_eq!(canonical("chr1"), "1");
        assert_eq!(canonical("1"), "1");
        assert_eq!(canonical("chrX"), "X");
        assert!(same_contig("chr22", "22"));
    }

    #[test]
    fn mitochondrion() {
        assert_eq!(canonical("chrM"), "MT");
        assert_eq!(canonical("M"), "MT");
        assert_eq!(canonical("MT"), "MT");
    }

    #[test]
    fn ucsc_unplaced_and_alt_contigs() {
        assert_eq!(canonical("chr1_KI270706v1_random"), "KI270706.1");
        assert_eq!(canonical("chrUn_KI270742v1"), "KI270742.1");
        assert_eq!(canonical("chr1_KI270762v1_alt"), "KI270762.1");
        assert_eq!(canonical("chrUn_JTFH01000001v1_decoy"), "JTFH01000001.1");
        assert!(same_contig("chrUn_GL000220v1", "GL000220.1"));
    }

    #[test]
    fn other_names_are_unchanged() {
        assert_eq!(canonical("GL000008.2"), "GL000008.2");
        assert_eq!(canonical("HLA-A*01:01:01:01"), "HLA-A*01:01:01:01");
        assert_eq!(canonical("chrEBV"), "EBV");
        assert!(!same_contig("chr1", "chr10"));
    }
}
