//! Upstream behaviours that loftee corrects by default.
//!
//! Each fix has a short name. `--compat` turns them all off and gives the
//! upstream plugin's output; `--compat-<name>` turns one off. The list of
//! fixes in force is written in the output header. See `docs/DESIGN.md`.

use std::collections::BTreeSet;
use std::fmt;
use std::str::FromStr;

/// One correction of upstream LOFTEE behaviour.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Fix {
    /// Look up the ancestral allele on resolved contig names, in-process.
    AncAllele,
    /// Check each SNV alt of a multi-allelic record for the ancestral allele.
    AncMultiallelic,
    /// Stop on a missing or unreadable resource instead of a silent result.
    MissingResources,
    /// Use the annotated allele for `GC_TO_GT_DONOR`, not the first one.
    GcToGtAllele,
    /// Use each transcript's own strand for the NAGNAG context.
    NagnagStrand,
    /// Write `PHYLOCSF_TOO_SHORT` in `LoF_flags` rather than `LoF_info`.
    PhylocsfFlag,
    /// Match PhyloCSF rows by exon coordinates before exon number.
    PhylocsfExonMatch,
    /// Apply `INCOMPLETE_CDS` when the transcript models carry the tags.
    CompleteCds,
    /// Parse plugin options as real booleans and full paths.
    Options,
    /// PERCENTILE from the variant's own position, never VEP's 3' shift.
    PercentileUnshifted,
    /// GERP_DIST as exact base-level sums, not kent's zoom approximation.
    GerpExact,
    /// GRCh37: a whole exon without a `gerp_exons` row summed from the
    /// per-base file, not counted as 0.
    GerpExonsMissing,
    /// GRCh38 splice predictions: the extended-splice GERP feature from the
    /// bigWig; upstream passes no file and the plugin dies.
    SpliceGerpGrch38,
}

impl Fix {
    /// Every fix, in the order they are listed and written.
    pub const ALL: [Fix; 13] = [
        Fix::AncAllele,
        Fix::AncMultiallelic,
        Fix::MissingResources,
        Fix::GcToGtAllele,
        Fix::NagnagStrand,
        Fix::PhylocsfFlag,
        Fix::PhylocsfExonMatch,
        Fix::CompleteCds,
        Fix::Options,
        Fix::PercentileUnshifted,
        Fix::GerpExact,
        Fix::GerpExonsMissing,
        Fix::SpliceGerpGrch38,
    ];

    /// The short name used on the command line and in the output header.
    pub fn name(self) -> &'static str {
        match self {
            Fix::AncAllele => "anc-allele",
            Fix::AncMultiallelic => "anc-multiallelic",
            Fix::MissingResources => "missing-resources",
            Fix::GcToGtAllele => "gc-to-gt-allele",
            Fix::NagnagStrand => "nagnag-strand",
            Fix::PhylocsfFlag => "phylocsf-flag",
            Fix::PhylocsfExonMatch => "phylocsf-exon-match",
            Fix::CompleteCds => "complete-cds",
            Fix::Options => "options",
            Fix::PercentileUnshifted => "percentile-unshifted",
            Fix::GerpExact => "gerp-exact",
            Fix::GerpExonsMissing => "gerp-exons-missing",
            Fix::SpliceGerpGrch38 => "splice-gerp-grch38",
        }
    }

    /// One line on what the fix changes.
    pub fn description(self) -> &'static str {
        match self {
            Fix::AncAllele => "ANC_ALLELE on resolved contig names",
            Fix::AncMultiallelic => "ANC_ALLELE checked on multi-allelic SNVs",
            Fix::MissingResources => "error on a missing or unreadable resource",
            Fix::GcToGtAllele => "GC_TO_GT_DONOR uses the annotated allele",
            Fix::NagnagStrand => "NAGNAG context on each transcript's strand",
            Fix::PhylocsfFlag => "PHYLOCSF_TOO_SHORT written as a flag",
            Fix::PhylocsfExonMatch => "PhyloCSF matched by exon coordinates",
            Fix::CompleteCds => "INCOMPLETE_CDS from transcript tags",
            Fix::Options => "plugin options parsed as booleans and paths",
            Fix::PercentileUnshifted => {
                "PERCENTILE at the indel's own position (VEP --hgvs shifts it)"
            }
            Fix::GerpExact => "GERP_DIST from exact base-level sums, not zoom levels",
            Fix::GerpExonsMissing => {
                "GRCh37: whole exons missing from gerp_exons summed from the GERP file, not 0"
            }
            Fix::SpliceGerpGrch38 => {
                "GRCh38 splice predictions: GERP per base from the bigWig (upstream dies)"
            }
        }
    }

    /// Whether the fix is on without any option (`--fix-<name>` turns on one
    /// that is off).
    pub fn default_enabled(self) -> bool {
        true
    }
}

impl fmt::Display for Fix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A fix name that does not exist.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnknownFix(pub String);

impl fmt::Display for UnknownFix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "unknown fix '{}'", self.0)
    }
}

impl std::error::Error for UnknownFix {}

impl FromStr for Fix {
    type Err = UnknownFix;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Fix::ALL
            .iter()
            .copied()
            .find(|fix| fix.name() == s)
            .ok_or_else(|| UnknownFix(s.to_string()))
    }
}

/// The fixes in force for a run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixSet(BTreeSet<Fix>);

impl FixSet {
    /// The default set: every fix whose `default_enabled` is true.
    pub fn defaults() -> Self {
        FixSet(
            Fix::ALL
                .iter()
                .copied()
                .filter(|fix| fix.default_enabled())
                .collect(),
        )
    }

    /// No fix at all: the upstream plugin's behaviour (`--compat`).
    pub fn compat() -> Self {
        FixSet(BTreeSet::new())
    }

    /// Whether `fix` is in force.
    pub fn is_enabled(&self, fix: Fix) -> bool {
        self.0.contains(&fix)
    }

    /// Turns `fix` on.
    pub fn enable(&mut self, fix: Fix) {
        self.0.insert(fix);
    }

    /// Turns `fix` off (`--compat-<name>`).
    pub fn disable(&mut self, fix: Fix) {
        self.0.remove(&fix);
    }

    /// The value written in the output header: the fix names joined by
    /// commas, or `compat` when none is in force.
    pub fn header_value(&self) -> String {
        if self.0.is_empty() {
            return "compat".to_string();
        }
        self.0
            .iter()
            .map(|fix| fix.name())
            .collect::<Vec<_>>()
            .join(",")
    }
}

impl Default for FixSet {
    fn default() -> Self {
        FixSet::defaults()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip() {
        for fix in Fix::ALL {
            assert_eq!(fix.name().parse::<Fix>(), Ok(fix));
        }
    }

    #[test]
    fn names_are_unique() {
        let names: BTreeSet<&str> = Fix::ALL.iter().map(|fix| fix.name()).collect();
        assert_eq!(names.len(), Fix::ALL.len());
    }

    #[test]
    fn unknown_name_is_an_error() {
        assert_eq!(
            "no-such-fix".parse::<Fix>(),
            Err(UnknownFix("no-such-fix".to_string()))
        );
    }

    #[test]
    fn defaults_follow_default_enabled() {
        let set = FixSet::defaults();
        assert!(Fix::ALL
            .iter()
            .all(|fix| set.is_enabled(*fix) == fix.default_enabled()));
        assert!(set.is_enabled(Fix::GerpExact));
    }

    #[test]
    fn compat_has_no_fix() {
        let set = FixSet::compat();
        assert!(Fix::ALL.iter().all(|fix| !set.is_enabled(*fix)));
        assert_eq!(set.header_value(), "compat");
    }

    #[test]
    fn disabling_one_fix() {
        let mut set = FixSet::defaults();
        set.disable(Fix::PhylocsfFlag);
        assert!(!set.is_enabled(Fix::PhylocsfFlag));
        assert!(!set.header_value().contains("phylocsf-flag"));
        set.enable(Fix::PhylocsfFlag);
        assert!(set.header_value().contains("phylocsf-flag"));
    }
}
