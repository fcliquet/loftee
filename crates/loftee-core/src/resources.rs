//! The data the rules look up, behind one trait, so that the rules stay free
//! of I/O. `loftee-resources` implements it on the original files.

use std::fmt;

/// A failed lookup in a resource file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResourceError(pub String);

impl fmt::Display for ResourceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ResourceError {}

/// The two PhyloCSF columns LOFTEE reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhyloCsfScores {
    /// `corresponding_orf_score`, written as `ANN_ORF`.
    pub corresponding_orf_score: f64,
    /// `max_score`, written as `MAX_ORF`.
    pub max_score: f64,
    /// The row's coordinates, 1-based closed (`start + 1`, `stop`).
    pub span: (i64, i64),
}

/// The data the rules read. Chromosome names are the ones VEP gives the
/// plugin; implementations resolve them to their files' own names.
pub trait Resources {
    /// Whether a GERP file is configured (`gerp_bigwig`).
    fn has_gerp(&self) -> bool;

    /// Whether a PhyloCSF table is configured (`conservation_file`).
    fn has_conservation(&self) -> bool;

    /// Whether an ancestor FASTA is configured (`human_ancestor_fa`).
    fn has_ancestor(&self) -> bool;

    /// `get_interval_gerp(chrom, a, b)`: 0 when there is no data.
    fn interval_gerp(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError>;

    /// `get_exon_gerp(transcript, exon_num)` of `master` (GRCh37): the
    /// `gerp_exons` row of an unversioned transcript and 1-based exon index,
    /// `None` without one.
    fn exon_gerp(&self, _transcript: &str, _exon_num: i64) -> Result<Option<f64>, ResourceError> {
        Ok(None)
    }

    /// `get_bp_gerp(chrom, pos)` of `master`: the GERP score of one base,
    /// `None` without a line (undef upstream).
    fn base_gerp(&self, _chrom: &str, _pos: i64) -> Result<Option<f64>, ResourceError> {
        Ok(None)
    }

    /// The splice-prediction tables, if loaded.
    fn splice_models(&self) -> Option<&crate::splice::SpliceModels> {
        None
    }

    /// The exact base-level GERP sum (`gerp-exact`), 0 without data.
    fn interval_gerp_exact(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError>;

    /// The PhyloCSF row of (unversioned transcript, exon number as text).
    fn phylocsf(
        &self,
        transcript: &str,
        exon_number: &str,
    ) -> Result<Option<PhyloCsfScores>, ResourceError>;

    /// The PhyloCSF row of a transcript whose coordinates are exactly the
    /// coding part of an exon, stop codon excluded (the table's own
    /// convention: `start` 0-based, `stop` inclusive), 1-based `lo..=hi`.
    fn phylocsf_by_coords(
        &self,
        transcript: &str,
        lo: i64,
        hi: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError>;

    /// The PhyloCSF scores of any transcript's exon with the same coding
    /// coordinates, strand (`1`/`-1`) and frame (the table's `phase`: bases
    /// before the first full codon). Rows with these keys agree on their
    /// scores in `loftee.sql`.
    fn phylocsf_by_region(
        &self,
        chrom: &str,
        lo: i64,
        hi: i64,
        strand: i8,
        frame: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError>;

    /// What `samtools faidx` prints for the region, sequence lines joined:
    /// empty when the contig is unknown.
    fn ancestral(&self, chrom: &str, start: i64, end: i64) -> Result<String, ResourceError>;

    /// Reference bases, forward strand, 1-based closed.
    fn reference(&self, chrom: &str, start: i64, end: i64) -> Result<String, ResourceError>;
}
