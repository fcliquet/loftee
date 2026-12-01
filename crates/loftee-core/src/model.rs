//! What the rules read: the transcript as the Ensembl API gives it to the
//! plugin, and one transcript × allele of a variant.
//!
//! The fields are the ones `LoF.pm`, `gerp_dist.pl` and `utr_splice.pl` read,
//! nothing more. Where upstream reads an undefined value, Perl treats it as
//! 0 or false; the rules do the same with the `Option`s here.

/// A transcript, as `Bio::EnsEMBL::Transcript` gives it to LOFTEE.
#[derive(Debug, Clone, PartialEq, Default, serde::Serialize, serde::Deserialize)]
pub struct Transcript {
    /// Stable id without version (`ENST00000334151`).
    pub stable_id: String,
    /// Sequence name as VEP passes it to plugins (`21`); every resource
    /// lookup resolves it to the file's own name.
    pub chrom: String,
    /// `1` or `-1`.
    pub strand: i8,
    /// `protein_coding`, ...
    pub biotype: String,
    /// `{coding_region_start}`: genomic start of the CDS.
    pub coding_region_start: Option<i64>,
    /// `{coding_region_end}`: genomic end of the CDS.
    pub coding_region_end: Option<i64>,
    /// `cdna_coding_start`.
    pub cdna_coding_start: Option<i64>,
    /// `cdna_coding_end`.
    pub cdna_coding_end: Option<i64>,
    /// `length(translateable_seq)`, for `fast_length_calculation` other than `fast`.
    pub translateable_len: Option<i64>,
    /// `get_all_Exons`: `(start, end)`, 1-based closed, in transcript order.
    pub exons: Vec<(i64, i64)>,
    /// `get_all_Introns`: `(start, end)`, in transcript order.
    pub introns: Vec<(i64, i64)>,
    /// `cds_start_NF` tag, `None` when the models do not say.
    pub cds_start_nf: Option<bool>,
    /// `cds_end_NF` tag, `None` when the models do not say.
    pub cds_end_nf: Option<bool>,
}

/// A variation feature: one VCF record, as VEP trims it.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct VariationFeature {
    /// Sequence name (`21`).
    pub chrom: String,
    /// `seq_region_start`. For an insertion, one more than `end`.
    pub start: i64,
    /// `seq_region_end`.
    pub end: i64,
    /// `allele_string`: `C/-`, `-/A`, `A/G/T`...
    pub allele_string: String,
}

/// One TranscriptVariationAllele: an allele of a variant on one transcript.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct TvAllele {
    /// `variation_feature_seq`: this allele on the forward strand (`-` for a deletion).
    pub allele: String,
    /// `feature_seq`: this allele on the transcript strand.
    pub feature_seq: String,
    /// `feature_seq` of every allele of the TranscriptVariation, reference
    /// first, as `get_all_TranscriptVariationAlleles` lists them.
    pub tv_feature_seqs: Vec<String>,
    /// SO terms of `get_all_OverlapConsequences`.
    pub consequences: Vec<String>,
    /// `TranscriptVariation->cds_end`.
    pub cds_end: Option<i64>,
    /// `exon_number` (`3/12`, or `2-3/12` across exons).
    pub exon_number: Option<String>,
    /// `intron_number`.
    pub intron_number: Option<String>,
}

impl TvAllele {
    /// Whether one of the consequences is `term`.
    pub fn has(&self, term: &str) -> bool {
        self.consequences.iter().any(|c| c == term)
    }
}

/// The number Perl reads from the start of a string: `2-3` gives 2, `x` 0.
pub fn perl_int(s: &str) -> i64 {
    let t = s.trim_start();
    let (sign, rest) = match t.as_bytes().first() {
        Some(b'-') => (-1, &t[1..]),
        Some(b'+') => (1, &t[1..]),
        _ => (1, t),
    };
    let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    sign * digits.parse::<i64>().unwrap_or(0)
}

/// `split /\//` of an exon or intron number: the two parts as Perl numbers.
pub fn number_parts(s: &str) -> (i64, i64) {
    let mut parts = s.split('/');
    let first = parts.next().map(perl_int).unwrap_or(0);
    let second = parts.next().map(perl_int).unwrap_or(0);
    (first, second)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perl_numbers() {
        assert_eq!(perl_int("3"), 3);
        assert_eq!(perl_int("2-3"), 2);
        assert_eq!(perl_int(""), 0);
        assert_eq!(perl_int("x"), 0);
        assert_eq!(number_parts("2-3/12"), (2, 12));
        assert_eq!(number_parts("1/1"), (1, 1));
    }
}
