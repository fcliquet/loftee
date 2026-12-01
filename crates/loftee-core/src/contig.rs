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
    if let Some(target) = SYNONYMS.get().and_then(|m| m.get(name)) {
        return target.clone();
    }
    rule(name)
}

/// Synonyms from `--contig-map`, set once at start-up.
static SYNONYMS: std::sync::OnceLock<std::collections::HashMap<String, String>> =
    std::sync::OnceLock::new();

/// Reads a synonym file (two columns, tab or space separated, as VEP's
/// `chr_synonyms.txt`) and makes [`canonical`] use it: both names of a line
/// resolve to the shorter of their two canonical forms (`NC_000001.11` and
/// `1` both give `1`). Call once, before any lookup.
pub fn load_synonyms(text: &str) -> Result<usize, String> {
    let mut map = std::collections::HashMap::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.split_whitespace();
        let (Some(a), Some(b)) = (f.next(), f.next()) else {
            return Err(format!("contig map line {}: two names expected", n + 1));
        };
        let (ca, cb) = (rule(a), rule(b));
        let target = if cb.len() < ca.len() { cb } else { ca };
        map.insert(a.to_string(), target.clone());
        map.insert(b.to_string(), target);
    }
    let count = map.len();
    SYNONYMS
        .set(map)
        .map_err(|_| "contig synonyms were already loaded".to_string())?;
    Ok(count)
}

/// The naming rule alone, without synonyms.
fn rule(name: &str) -> String {
    let base = name.strip_prefix("chr").unwrap_or(name);
    if base == "M" {
        return "MT".to_string();
    }
    if let Some(accession) = ucsc_accession(base) {
        return accession;
    }
    base.to_string()
}

/// Contig lengths of one input, by its own names: `(input label, name → length)`.
pub type Lengths = (String, std::collections::HashMap<String, u64>);

/// Checks that the inputs agree on the length of every contig they share
/// (by [`canonical`] name). A GRCh37 VCF against GRCh38 resources fails here
/// (upstream #109).
pub fn check_lengths(inputs: &[Lengths]) -> Result<(), String> {
    let mut seen: std::collections::HashMap<String, (u64, &str, &str)> = Default::default();
    let mut problems = Vec::new();
    for (label, lengths) in inputs {
        let mut names: Vec<(&String, &u64)> = lengths.iter().collect();
        names.sort();
        for (name, &len) in names {
            match seen.get(&canonical(name)) {
                Some(&(l, other, other_name)) if l != len => problems.push(format!(
                    "{name} is {len} bp in the {label}, {other_name} is {l} bp in the {other}"
                )),
                Some(_) => {}
                None => {
                    seen.insert(canonical(name), (len, label, name));
                }
            }
        }
    }
    if problems.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "the inputs disagree on contig lengths (another assembly?): {}",
            problems.join("; ")
        ))
    }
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
    fn lengths_must_agree() {
        let input = |label: &str, pairs: &[(&str, u64)]| -> Lengths {
            (
                label.to_string(),
                pairs.iter().map(|(n, l)| (n.to_string(), *l)).collect(),
            )
        };
        let ok = [
            input("VCF", &[("chr21", 46709983)]),
            input("FASTA", &[("21", 46709983), ("22", 50818468)]),
        ];
        assert!(check_lengths(&ok).is_ok());
        let bad = [
            input("VCF", &[("chr21", 48129895)]),
            input("FASTA", &[("21", 46709983)]),
        ];
        let err = check_lengths(&bad).unwrap_err();
        assert!(
            err.contains("48129895") && err.contains("46709983"),
            "{err}"
        );
    }

    #[test]
    fn other_names_are_unchanged() {
        assert_eq!(canonical("GL000008.2"), "GL000008.2");
        assert_eq!(canonical("HLA-A*01:01:01:01"), "HLA-A*01:01:01:01");
        assert_eq!(canonical("chrEBV"), "EBV");
        assert!(!same_contig("chr1", "chr10"));
    }
}
