//! The four LOFTEE fields of one transcript × allele, and how they are
//! written.
//!
//! Upstream builds three ordered lists (filters, flags, info) and a
//! confidence, then turns `HC`/`OS` into `LC` when any filter was added
//! (`LoF.pm:316-329`). Order matters: the lists are written in the order the
//! rules added to them.

use std::fmt;

/// The `LoF` field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Confidence {
    /// High confidence.
    Hc,
    /// Low confidence: an HC or OS call with at least one filter.
    Lc,
    /// Other splice: predicted by the splice models, not by VEP's consequence.
    Os,
}

impl Confidence {
    /// The value written in the `LoF` field.
    pub fn as_str(self) -> &'static str {
        match self {
            Confidence::Hc => "HC",
            Confidence::Lc => "LC",
            Confidence::Os => "OS",
        }
    }
}

impl fmt::Display for Confidence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// How the lists are joined: `&` inside a VCF CSQ (VEP turns the plugin's
/// commas into ampersands), `,` in tab output as the plugin writes them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Separator {
    /// `&`, for the CSQ of a VCF.
    VcfCsq,
    /// `,`, for tab output.
    Tab,
}

impl Separator {
    fn as_str(self) -> &'static str {
        match self {
            Separator::VcfCsq => "&",
            Separator::Tab => ",",
        }
    }
}

/// The result of the rules for one transcript × allele, before writing.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LofAnnotation {
    /// `None` when the variant is not a LoF candidate. With `apply_all`, such
    /// a variant can still collect filters, but is never turned into `LC`.
    pub confidence: Option<Confidence>,
    /// `LoF_filter` entries, in the order they were added.
    pub filters: Vec<String>,
    /// `LoF_flags` entries, in the order they were added.
    pub flags: Vec<String>,
    /// `LoF_info` entries, in the order they were added.
    pub info: Vec<String>,
}

impl LofAnnotation {
    /// The `LoF` value once filters are taken into account: any filter turns
    /// `HC` or `OS` into `LC` (`LoF.pm:317-318`).
    pub fn final_confidence(&self) -> Option<Confidence> {
        match self.confidence {
            Some(_) if !self.filters.is_empty() => Some(Confidence::Lc),
            other => other,
        }
    }

    /// The four fields `LoF`, `LoF_filter`, `LoF_flags`, `LoF_info`, empty
    /// strings where upstream writes nothing.
    ///
    /// `LoF_filter` is written only for a LoF candidate with filters, as
    /// upstream does (`LoF.pm:317-320`).
    pub fn fields(&self, sep: Separator) -> [String; 4] {
        let lof = self
            .final_confidence()
            .map(|c| c.as_str().to_string())
            .unwrap_or_default();
        let filter = if self.confidence.is_some() {
            self.filters.join(sep.as_str())
        } else {
            String::new()
        };
        [
            lof,
            filter,
            self.flags.join(sep.as_str()),
            self.info.join(sep.as_str()),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hc_with(filters: &[&str]) -> LofAnnotation {
        LofAnnotation {
            confidence: Some(Confidence::Hc),
            filters: filters.iter().map(|s| s.to_string()).collect(),
            ..Default::default()
        }
    }

    #[test]
    fn hc_without_filter_stays_hc() {
        assert_eq!(hc_with(&[]).final_confidence(), Some(Confidence::Hc));
    }

    #[test]
    fn any_filter_makes_lc() {
        let ann = hc_with(&["END_TRUNC"]);
        assert_eq!(ann.final_confidence(), Some(Confidence::Lc));
        assert_eq!(ann.fields(Separator::VcfCsq)[0], "LC");
    }

    #[test]
    fn os_with_filter_is_lc() {
        let ann = LofAnnotation {
            confidence: Some(Confidence::Os),
            filters: vec!["RESCUE_DONOR".to_string()],
            ..Default::default()
        };
        assert_eq!(ann.final_confidence(), Some(Confidence::Lc));
    }

    #[test]
    fn lists_keep_order_and_use_the_separator() {
        let ann = LofAnnotation {
            confidence: Some(Confidence::Hc),
            filters: vec!["END_TRUNC".to_string(), "ANC_ALLELE".to_string()],
            flags: vec!["SINGLE_EXON".to_string()],
            info: vec!["PERCENTILE:0.5".to_string(), "GERP_DIST:-60".to_string()],
        };
        let csq = ann.fields(Separator::VcfCsq);
        assert_eq!(csq[1], "END_TRUNC&ANC_ALLELE");
        assert_eq!(csq[3], "PERCENTILE:0.5&GERP_DIST:-60");
        let tab = ann.fields(Separator::Tab);
        assert_eq!(tab[1], "END_TRUNC,ANC_ALLELE");
    }

    #[test]
    fn not_a_candidate_writes_no_lof_and_no_filter() {
        let ann = LofAnnotation {
            confidence: None,
            filters: vec!["ANC_ALLELE".to_string()],
            info: vec!["INTRON_SIZE:80".to_string()],
            ..Default::default()
        };
        let fields = ann.fields(Separator::VcfCsq);
        assert_eq!(fields[0], "");
        assert_eq!(fields[1], "");
        assert_eq!(fields[3], "INTRON_SIZE:80");
    }
}
