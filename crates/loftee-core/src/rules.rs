//! The rules of `LoF.pm` `run` (grch38 branch, `a46b502`), one transcript ×
//! allele at a time. Line numbers in comments are `LoF.pm` unless named.
//!
//! The order in which filters, flags and info are pushed is upstream's, and
//! the output keeps it. With no fix in force ([`FixSet::compat`]) the result
//! is the plugin's; each fix is marked where it changes something.

use crate::annotation::{Confidence, LofAnnotation};
use crate::fixes::{Fix, FixSet};
use crate::model::{number_parts, Transcript, TvAllele, VariationFeature};
use crate::perl::fmt_g15;
use crate::resources::{ResourceError, Resources};
use crate::splice::{SpliceParams, Stop};

/// LOFTEE's parameters (`LoF.pm:73-131`), grch38 defaults.
#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    /// `min_intron_size`: SMALL_INTRON below it.
    pub min_intron_size: i64,
    /// `fast_length_calculation` = `fast`: CDS length from cDNA coordinates.
    pub fast_length_calculation: bool,
    /// `use_gerp_end_trunc`: END_TRUNC from GERP distance, not percentile.
    pub use_gerp_end_trunc: bool,
    /// `gerp_end_trunc_cutoff`.
    pub gerp_end_trunc_cutoff: f64,
    /// `filter_position`: percentile END_TRUNC (without GERP).
    pub filter_position: f64,
    /// `check_complete_cds`: upstream's INCOMPLETE_CDS (buggy) when no fix.
    pub check_complete_cds: bool,
    /// `apply_all`: filters on non-LoF variants too.
    pub apply_all: bool,
    /// Whether the input's VEP ran with `--hgvs`: the plugin then read the
    /// 3'-shifted `cds_end` of indels (see `shift.rs`).
    pub vep_hgvs: bool,
    /// The fixes in force.
    pub fixes: FixSet,
    /// Which LOFTEE: the `grch38` branch or `master` (GRCh37).
    pub assembly: Assembly,
    /// `skip_lof_info` (`master` only upstream): no `LoF_info`.
    pub skip_lof_info: bool,
    /// `run_splice_predictions`: off in `grch38`, on in `master`.
    pub run_splice_predictions: bool,
    /// The splice predictions' cutoffs.
    pub splice: SpliceParams,
}

/// The two LOFTEE code lines. `grch38` reads GERP from a bigWig and
/// PhyloCSF from `phylocsf_summary`; `master` (GRCh37) reads GERP per base
/// from a tabix file and per exon from the `gerp_exons` table, PhyloCSF from
/// `phylocsf_data`, always applies the GERP END_TRUNC with a cutoff of 180,
/// and writes PERCENTILE after GERP_DIST and BP_DIST.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Assembly {
    /// The `grch38` branch.
    #[default]
    Grch38,
    /// `master`, for GRCh37.
    Grch37,
}

impl Assembly {
    /// `GRCh38` / `GRCh37`.
    pub fn name(self) -> &'static str {
        match self {
            Assembly::Grch38 => "GRCh38",
            Assembly::Grch37 => "GRCh37",
        }
    }
}

impl std::str::FromStr for Assembly {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "grch38" | "hg38" => Ok(Assembly::Grch38),
            "grch37" | "hg19" | "b37" => Ok(Assembly::Grch37),
            _ => Err(format!("assembly: GRCh38 or GRCh37, not {s}")),
        }
    }
}

impl Default for Params {
    fn default() -> Self {
        Params {
            min_intron_size: 15,
            fast_length_calculation: true,
            use_gerp_end_trunc: true,
            gerp_end_trunc_cutoff: -58.0,
            filter_position: 0.05,
            check_complete_cds: false,
            apply_all: false,
            vep_hgvs: false,
            fixes: FixSet::defaults(),
            assembly: Assembly::Grch38,
            skip_lof_info: false,
            run_splice_predictions: false,
            splice: SpliceParams::default(),
        }
    }
}

impl Params {
    /// The defaults of an assembly's LOFTEE: `master` for GRCh37 has the
    /// END_TRUNC cutoff hard-coded at 180 (`LoF.pm:268`), no percentile
    /// END_TRUNC, and splice predictions on (`LoF.pm:98`).
    pub fn for_assembly(assembly: Assembly) -> Self {
        match assembly {
            Assembly::Grch38 => Params::default(),
            Assembly::Grch37 => Params {
                assembly,
                gerp_end_trunc_cutoff: 180.0,
                use_gerp_end_trunc: true,
                run_splice_predictions: true,
                ..Params::default()
            },
        }
    }
}

/// State shared by the transcripts of one variation feature (one record):
/// upstream caches the NAGNAG context on the variation feature
/// (`LoF.pm:489-493`).
///
/// With `trace` set (`loftee explain`), the rules also note every
/// intermediate value there.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RecordState {
    nagnag_context: Option<String>,
    /// Intermediate values, when asked for.
    pub trace: Option<Vec<String>>,
}

impl RecordState {
    /// A state that records the intermediate values.
    pub fn traced() -> Self {
        RecordState {
            trace: Some(Vec::new()),
            ..Default::default()
        }
    }

    fn note(&mut self, line: impl FnOnce() -> String) {
        if let Some(t) = &mut self.trace {
            t.push(line());
        }
    }
}

/// Runs the rules on one transcript × allele (`LoF.pm` `run`, 144-330).
///
/// `None` for a transcript that is not protein-coding (upstream returns an
/// empty hash: nothing written).
pub fn annotate(
    tr: &Transcript,
    vf: &VariationFeature,
    tva: &TvAllele,
    res: &dyn Resources,
    params: &Params,
    state: &mut RecordState,
) -> Result<Option<LofAnnotation>, ResourceError> {
    // 156-158
    if tr.biotype != "protein_coding" {
        return Ok(None);
    }
    let fixes = &params.fixes;
    let mut filters: Vec<String> = Vec::new();
    let mut flags: Vec<String> = Vec::new();
    let mut info: Vec<String> = Vec::new();

    // 162-169
    let five_utr = check_5utr(tr, vf);
    let three_utr = check_3utr(tr, vf);
    let other_lof = tva.has("stop_gained") || tva.has("frameshift_variant");
    let vep_splice_lof = tva.has("splice_acceptor_variant") || tva.has("splice_donor_variant");
    let genic = !(tva.has("upstream_gene_variant") || tva.has("downstream_gene_variant"));
    let mut loftee_splice_lof = false;
    let mut lof_position: i64 = -1;
    state.note(|| {
        format!(
            "transcript {} {} strand {}, coding region {:?}-{:?}, cDNA coding {:?}-{:?}, {} exons, cds_start_NF {:?}, cds_end_NF {:?}",
            tr.stable_id, tr.chrom, tr.strand, tr.coding_region_start, tr.coding_region_end,
            tr.cdna_coding_start, tr.cdna_coding_end, tr.exons.len(), tr.cds_start_nf, tr.cds_end_nf
        )
    });
    state.note(|| {
        format!(
            "variation feature {}:{}-{} {}, allele {} ({} on the transcript strand), consequences {}, EXON {:?}, INTRON {:?}, cds_end {:?}",
            vf.chrom, vf.start, vf.end, vf.allele_string, tva.allele, tva.feature_seq,
            tva.consequences.join("&"), tva.exon_number, tva.intron_number, tva.cds_end
        )
    });
    state.note(|| {
        format!("stop/frameshift {other_lof}, VEP splice {vep_splice_lof}, 5' UTR {five_utr}, 3' UTR {three_utr}")
    });

    // 185-234 (master; grch38 172-220): splice predictions
    if params.run_splice_predictions && genic && !(five_utr || three_utr || other_lof) {
        let Some(models) = res.splice_models() else {
            return Err(ResourceError(
                "splice predictions need LOFTEE's tables (--loftee-path, or --no-splice-predictions)"
                    .to_string(),
            ));
        };
        let ctx = crate::splice::Ctx {
            tr,
            vf,
            tva,
            res,
            models,
            params: &params.splice,
            conservation: res.has_conservation(),
            gerp_dies: params.assembly == Assembly::Grch38
                && !fixes.is_enabled(Fix::SpliceGerpGrch38),
        };
        match crate::splice::predict(&ctx, vep_splice_lof) {
            Ok(o) => {
                state.note(|| {
                    format!(
                        "splice predictions: LoF {}, filters {:?}, info {:?}",
                        o.splice_lof, o.filters, o.info
                    )
                });
                info.extend(o.info);
                filters.extend(o.filters);
                loftee_splice_lof = o.splice_lof;
                lof_position = o.lof_position;
            }
            Err(Stop::Died(msg)) => {
                state.note(|| {
                    format!("splice predictions: the plugin dies ({msg}); VEP writes nothing")
                });
                return Ok(Some(LofAnnotation::default()));
            }
            Err(Stop::Resource(e)) => return Err(e),
        }
    }

    // 236-247
    let confidence = if vep_splice_lof || other_lof {
        Some(Confidence::Hc)
    } else if loftee_splice_lof {
        Some(Confidence::Os)
    } else if !params.apply_all {
        if params.skip_lof_info {
            info.clear();
        }
        return Ok(Some(LofAnnotation {
            info,
            ..LofAnnotation::default()
        }));
    } else {
        None
    };

    // 236-259
    let cds_end = if params.vep_hgvs && !fixes.is_enabled(Fix::PercentileUnshifted) {
        crate::shift::shifted_cds_end(tr, vf, tva, res)?
    } else {
        tva.cds_end
    };
    if params.vep_hgvs {
        state.note(|| {
            format!(
                "VEP ran with --hgvs: the plugin read cds_end {cds_end:?} (3' shift of {} bases){}",
                crate::shift::shift_length(vf, tr.strand, res).unwrap_or(0),
                if fixes.is_enabled(Fix::PercentileUnshifted) {
                    "; percentile-unshifted keeps the CSQ's"
                } else {
                    ""
                }
            )
        });
    }
    let cds_end = cds_end.filter(|&c| c != 0);
    if let (true, Some(cds_end)) = (other_lof, cds_end) {
        let percentile = cds_end as f64 / cds_length(tr, params.fast_length_calculation) as f64;
        state.note(|| {
            format!(
                "PERCENTILE = cds_end {cds_end} / CDS length {}",
                cds_length(tr, params.fast_length_calculation)
            )
        });
        let master = params.assembly == Assembly::Grch37;
        if !master {
            info.push(format!("PERCENTILE:{}", fmt_g15(percentile)));
        }
        if !params.use_gerp_end_trunc && !master {
            if percentile >= 1.0 - params.filter_position {
                filters.push("END_TRUNC".into());
            }
        } else {
            let pos = if lof_position < 0 {
                vf.start
            } else {
                lof_position
            };
            let exact = fixes.is_enabled(Fix::GerpExact);
            let (gerp_dist, dist) = gerp_weighted_dist_traced(
                tr,
                pos,
                res,
                exact,
                params.assembly,
                fixes,
                &mut state.trace,
            )?;
            info.push(format!("GERP_DIST:{}", fmt_g15(gerp_dist)));
            info.push(format!("BP_DIST:{dist}"));
            if master {
                // `LoF.pm:261` (master): after the GERP distance
                info.push(format!("PERCENTILE:{}", fmt_g15(percentile)));
            }
            if let Some(exon_number) = truthy(&tva.exon_number) {
                let last_exon_length = last_exon_coding_length(tr, exon_number);
                let d = dist - last_exon_length;
                state.note(|| {
                    format!(
                        "last exon coding length {last_exon_length}; DIST_FROM_LAST_EXON = {dist} - {last_exon_length}; END_TRUNC if <= 50 and GERP {} <= {}",
                        fmt_g15(gerp_dist),
                        params.gerp_end_trunc_cutoff
                    )
                });
                info.push(format!("DIST_FROM_LAST_EXON:{d}"));
                info.push(format!(
                    "50_BP_RULE:{}",
                    if d <= 50 { "FAIL" } else { "PASS" }
                ));
                if d <= 50 && gerp_dist <= params.gerp_end_trunc_cutoff {
                    filters.push("END_TRUNC".into());
                }
            } else {
                flags.push("NO_EXON_NUMBER".into());
            }
        }
    }

    // 261-287
    if let (true, Some(exon_number)) = (other_lof, truthy(&tva.exon_number)) {
        // check_for_exon_annotation_errors (433-436) is false here: the
        // number is defined, so EXON_INTRON_UNDEF cannot fire.
        let (_, total_exons) = number_parts(exon_number);
        if total_exons == 1 {
            flags.push("SINGLE_EXON".into());
        } else if incomplete_cds(tr, params) {
            filters.push("INCOMPLETE_CDS".into());
        }

        if res.has_conservation() {
            let exon = exon_number.split('/').next().unwrap_or("");
            let scores = if fixes.is_enabled(Fix::PhylocsfExonMatch) {
                phylocsf_exon_match(tr, exon, res)?
            } else {
                res.phylocsf(&tr.stable_id, exon)?
            };
            state.note(|| {
                format!(
                    "PhyloCSF: {} exon {exon:?}{} -> {:?}",
                    tr.stable_id,
                    if fixes.is_enabled(Fix::PhylocsfExonMatch) {
                        format!(", coding part and frame {:?}", exon_coding_part(tr, exon))
                    } else {
                        String::new()
                    },
                    scores.map(|s| (s.corresponding_orf_score, s.max_score, s.span))
                )
            });
            match scores {
                None => {
                    if fixes.is_enabled(Fix::PhylocsfFlag) {
                        flags.push("PHYLOCSF_TOO_SHORT".into());
                    } else {
                        info.push("PHYLOCSF_TOO_SHORT".into());
                    }
                }
                Some(s) => {
                    info.push(format!("ANN_ORF:{}", fmt_g15(s.corresponding_orf_score)));
                    info.push(format!("MAX_ORF:{}", fmt_g15(s.max_score)));
                    if s.corresponding_orf_score < 0.0 {
                        flags.push(
                            if s.max_score > 0.0 {
                                "PHYLOCSF_UNLIKELY_ORF"
                            } else {
                                "PHYLOCSF_WEAK"
                            }
                            .into(),
                        );
                    }
                }
            }
        }
    }

    // 289-310
    if let Some(intron_number) = truthy(&tva.intron_number) {
        let idx = number_parts(intron_number).0 - 1;
        let intron = intron_at(tr, idx);
        let intron_size = intron.map(|(s, e)| e - s + 1).unwrap_or(0);
        state.note(|| format!("intron {intron_number}: {intron:?}, {intron_size} bp"));
        info.push(format!("INTRON_SIZE:{intron_size}"));
        if intron_size < params.min_intron_size {
            filters.push("SMALL_INTRON".into());
        }
        if vep_splice_lof {
            let (first2, last2) = intron_motif(tr, intron, res)?;
            state.note(|| format!("intron starts {first2}, ends {last2} (transcript strand)"));
            if tva.has("splice_donor_variant") && gc_to_gt(&first2, tva, fixes) {
                filters.push("GC_TO_GT_DONOR".into());
            }
            if first2 != "GT" || last2 != "AG" {
                flags.push("NON_CAN_SPLICE".into());
            }
            if five_utr {
                filters.push("5UTR_SPLICE".into());
            }
            if three_utr {
                filters.push("3UTR_SPLICE".into());
            }
        }
        if tva.has("splice_acceptor_variant") && nagnag(tr, vf, res, fixes, state)? {
            flags.push("NAGNAG_SITE".into());
        }
    }

    // 312-314
    if res.has_ancestor() {
        state.note(|| {
            format!(
                "ancestral base(s) at {}:{}-{}: {:?}, allele {}",
                vf.chrom,
                vf.start,
                vf.end,
                res.ancestral(&vf.chrom, vf.start, vf.end)
                    .unwrap_or_default(),
                tva.allele
            )
        });
    }
    if res.has_ancestor() && ancestral_allele(vf, tva, res, fixes)? {
        filters.push("ANC_ALLELE".into());
    }

    if params.skip_lof_info {
        info.clear();
    }
    Ok(Some(LofAnnotation {
        confidence,
        filters,
        flags,
        info,
    }))
}

/// A Perl-true exon or intron number: defined and not empty.
fn truthy(v: &Option<String>) -> Option<&str> {
    v.as_deref().filter(|s| !s.is_empty() && *s != "0")
}

/// `get_cds_length_fast` / `get_cds_length` (404-420).
fn cds_length(tr: &Transcript, fast: bool) -> i64 {
    if fast {
        tr.cdna_coding_end.unwrap_or(0) - tr.cdna_coding_start.unwrap_or(0) + 1
    } else {
        tr.translateable_len.unwrap_or(0)
    }
}

/// `check_5UTR` (`utr_splice.pl:3-18`): genomic test on the variant slice.
fn check_5utr(tr: &Transcript, vf: &VariationFeature) -> bool {
    match tr.strand {
        1 => vf.end < tr.coding_region_start.unwrap_or(0),
        -1 => vf.start > tr.coding_region_end.unwrap_or(0),
        _ => false,
    }
}

/// `check_3UTR` (`utr_splice.pl:20-35`).
fn check_3utr(tr: &Transcript, vf: &VariationFeature) -> bool {
    match tr.strand {
        1 => vf.start > tr.coding_region_end.unwrap_or(0),
        -1 => vf.end < tr.coding_region_start.unwrap_or(0),
        _ => false,
    }
}

/// `get_gerp_weighted_dist` (`gerp_dist.pl:4-68`): GERP sum and length,
/// from `pos` to the stop codon, over the exons downstream of `pos`.
pub fn gerp_weighted_dist(
    tr: &Transcript,
    pos: i64,
    res: &dyn Resources,
) -> Result<(f64, i64), ResourceError> {
    gerp_weighted_dist_traced(
        tr,
        pos,
        res,
        false,
        Assembly::Grch38,
        &FixSet::compat(),
        &mut None,
    )
}

fn gerp_weighted_dist_traced(
    tr: &Transcript,
    pos: i64,
    res: &dyn Resources,
    exact: bool,
    assembly: Assembly,
    fixes: &FixSet,
    trace: &mut Option<Vec<String>>,
) -> Result<(f64, i64), ResourceError> {
    let plus = tr.strand == 1;
    let (stop, _start_codon) = if plus {
        (tr.coding_region_end, tr.coding_region_start)
    } else if tr.strand == -1 {
        (tr.coding_region_start, tr.coding_region_end)
    } else {
        (None, None)
    };
    let stop = stop.unwrap_or(0);
    let mut weighted = 0.0f64;
    let mut dist = 0i64;
    for (i, &(ex_start, ex_end)) in tr.exons.iter().enumerate() {
        if plus {
            if pos > ex_end {
                continue;
            }
        } else if pos < ex_start {
            continue;
        }
        let last_exon = if plus {
            ex_start < stop && ex_end >= stop
        } else {
            ex_end > stop && ex_start <= stop
        };
        let in_affected = pos >= ex_start && pos <= ex_end;
        let (a, b) = if last_exon {
            let a = if in_affected {
                pos
            } else if plus {
                ex_start
            } else {
                ex_end
            };
            (a, stop)
        } else if in_affected {
            (pos, if plus { ex_end } else { ex_start })
        } else {
            (ex_start, ex_end)
        };
        let whole = !last_exon && !in_affected;
        let g = if whole && assembly == Assembly::Grch37 {
            // `get_exon_gerp(transcript, i + 1)` (`gerp_dist.pl:58-61`): the
            // `gerp_exons` row, which is the exon's per-base sum; no row is
            // undef, 0 in the sum (55 Ensembl 87 coding transcripts)
            match res.exon_gerp(&tr.stable_id, i as i64 + 1)? {
                Some(g) => g,
                None if fixes.is_enabled(Fix::GerpExonsMissing) => {
                    res.interval_gerp(&tr.chrom, a, b)?
                }
                None => 0.0,
            }
        } else if exact {
            res.interval_gerp_exact(&tr.chrom, a, b)?
        } else {
            res.interval_gerp(&tr.chrom, a, b)?
        };
        weighted += g;
        dist += (b - a).abs();
        if let Some(t) = trace {
            t.push(format!(
                "GERP exon {ex_start}-{ex_end}{}: interval {a}..{b}, GERP {}, length {} (running {}, {dist})",
                if last_exon {
                    " (stop codon)"
                } else if in_affected {
                    " (variant)"
                } else if assembly == Assembly::Grch37 {
                    " (gerp_exons)"
                } else {
                    ""
                },
                fmt_g15(g),
                (b - a).abs(),
                fmt_g15(weighted)
            ));
        }
    }
    Ok((weighted, dist))
}

/// `get_last_exon_coding_length` (563-597): coding length of the exon
/// holding the stop codon, without +1; −1000 when not found.
pub fn last_exon_coding_length(tr: &Transcript, exon_number: &str) -> i64 {
    let (idx, n) = number_parts(exon_number);
    let exon_idx = idx - 1;
    let plus = tr.strand == 1;
    let stop = if plus {
        tr.coding_region_end
    } else if tr.strand == -1 {
        tr.coding_region_start
    } else {
        Some(0)
    }
    .unwrap_or(0);
    let mut i = n - 1;
    while i >= exon_idx {
        let (start, end) = usize::try_from(i)
            .ok()
            .and_then(|i| tr.exons.get(i).copied())
            .unwrap_or((0, 0));
        if plus {
            if start > stop {
                i -= 1;
                continue;
            } else if end >= stop {
                return stop - start;
            }
        } else if tr.strand == -1 {
            if end < stop {
                i -= 1;
                continue;
            } else if start <= stop {
                return end - stop;
            }
        }
        i -= 1;
    }
    -1000
}

/// `phylocsf-exon-match`: the row of this transcript with the exon's
/// coding coordinates (a renumbered exon keeps its score), else the scores
/// of the same coding exon, strand and frame in another transcript (a
/// transcript newer than the table), else upstream's row by number, but only
/// when it overlaps the exon (an exon whose edge moved), never another exon.
fn phylocsf_exon_match(
    tr: &Transcript,
    exon: &str,
    res: &dyn Resources,
) -> Result<Option<crate::resources::PhyloCsfScores>, ResourceError> {
    let Some((lo, hi, frame)) = exon_coding_part(tr, exon) else {
        return res.phylocsf(&tr.stable_id, exon);
    };
    if let Some(s) = res.phylocsf_by_coords(&tr.stable_id, lo, hi)? {
        return Ok(Some(s));
    }
    if let Some(s) = res.phylocsf_by_region(&tr.chrom, lo, hi, tr.strand, frame)? {
        return Ok(Some(s));
    }
    Ok(res
        .phylocsf(&tr.stable_id, exon)?
        .filter(|s| s.span.0 <= hi && s.span.1 >= lo))
}

/// The coding part of exon `exon` (a plain number), stop codon excluded,
/// as the PhyloCSF table records exons, and its frame (`phylocsf-exon-match`):
/// `(lo, hi, frame)`, frame = bases before the first full codon.
fn exon_coding_part(tr: &Transcript, exon: &str) -> Option<(i64, i64, i64)> {
    if exon.is_empty() || !exon.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let idx: usize = exon.parse::<usize>().ok()?.checked_sub(1)?;
    let (mut cds_lo, mut cds_hi) = (tr.coding_region_start?, tr.coding_region_end?);
    match tr.strand {
        1 => cds_hi -= 3,
        -1 => cds_lo += 3,
        _ => return None,
    }
    let coding = |&(s, e): &(i64, i64)| {
        let (lo, hi) = (s.max(cds_lo), e.min(cds_hi));
        (lo <= hi).then_some((lo, hi))
    };
    let (lo, hi) = coding(tr.exons.get(idx)?)?;
    let before: i64 = tr.exons[..idx]
        .iter()
        .filter_map(coding)
        .map(|(lo, hi)| hi - lo + 1)
        .sum();
    Some((lo, hi, (3 - before % 3) % 3))
}

/// INCOMPLETE_CDS (268-270, 423-431). Upstream (`check_complete_cds:true`)
/// fires on every transcript: `get_all_Attributes` returns an array
/// reference, always defined. The `complete-cds` fix reads the real tags.
fn incomplete_cds(tr: &Transcript, params: &Params) -> bool {
    if params.fixes.is_enabled(Fix::CompleteCds) {
        tr.cds_start_nf.unwrap_or(false) || tr.cds_end_nf.unwrap_or(false)
    } else {
        params.check_complete_cds
    }
}

/// `$gene_introns[$idx]`, with Perl's negative indexing.
fn intron_at(tr: &Transcript, idx: i64) -> Option<(i64, i64)> {
    let len = tr.introns.len() as i64;
    let i = if idx < 0 { len + idx } else { idx };
    (0..len).contains(&i).then(|| tr.introns[i as usize])
}

/// `substr($seq, 0, 2)` and `substr($seq, length($seq) - 2, 2)` of the
/// intron on the transcript strand (372-402).
fn intron_motif(
    tr: &Transcript,
    intron: Option<(i64, i64)>,
    res: &dyn Resources,
) -> Result<(String, String), ResourceError> {
    let Some((start, end)) = intron else {
        return Ok((String::new(), String::new()));
    };
    let len = end - start + 1;
    if len <= 0 {
        return Ok((String::new(), String::new()));
    }
    let k = len.min(2);
    let (head, tail) = if tr.strand == -1 {
        (
            reverse_complement(&res.reference(&tr.chrom, end - k + 1, end)?),
            reverse_complement(&res.reference(&tr.chrom, start, start + k - 1)?),
        )
    } else {
        (
            res.reference(&tr.chrom, start, start + k - 1)?,
            res.reference(&tr.chrom, end - k + 1, end)?,
        )
    };
    Ok((head, tail))
}

/// `intron_motif_start_GC_to_GT` (349-370): the intron starts with `GC` and
/// the change is `C` to `T` on the transcript strand. Upstream takes the
/// first two alleles of the TranscriptVariation; `gc-to-gt-allele` takes
/// the reference and the allele being annotated.
fn gc_to_gt(first2: &str, tva: &TvAllele, fixes: &FixSet) -> bool {
    let reference = tva
        .tv_feature_seqs
        .first()
        .map(String::as_str)
        .unwrap_or("");
    let alt = if fixes.is_enabled(Fix::GcToGtAllele) {
        tva.feature_seq.as_str()
    } else {
        tva.tv_feature_seqs.get(1).map(String::as_str).unwrap_or("")
    };
    first2 == "GC" && reference == "C" && alt == "T"
}

/// `check_nagnag_variant` (484-502): the variant ±4 bases, on the transcript
/// strand, matches `AG.AG`. Upstream caches the context on the variation
/// feature with the strand of the first transcript that asks;
/// `nagnag-strand` uses each transcript's own strand.
fn nagnag(
    tr: &Transcript,
    vf: &VariationFeature,
    res: &dyn Resources,
    fixes: &FixSet,
    state: &mut RecordState,
) -> Result<bool, ResourceError> {
    let compute = |res: &dyn Resources| -> Result<String, ResourceError> {
        let seq = res
            .reference(&vf.chrom, vf.start - 4, vf.end + 4)?
            .to_ascii_uppercase();
        Ok(if tr.strand == -1 {
            reverse_complement(&seq)
        } else {
            seq
        })
    };
    let seq = if fixes.is_enabled(Fix::NagnagStrand) {
        compute(res)?
    } else {
        match &state.nagnag_context {
            Some(seq) => seq.clone(),
            None => {
                let seq = compute(res)?;
                state.nagnag_context = Some(seq.clone());
                seq
            }
        }
    };
    if let Some(t) = &mut state.trace {
        t.push(format!("NAGNAG context {seq} ({} bp)", seq.len()));
    }
    let b = seq.as_bytes();
    Ok(b.len() == 9 && b.windows(5).any(|w| &w[0..2] == b"AG" && &w[3..5] == b"AG"))
}

/// `check_for_ancestral_allele` (525-545): an SNV whose ancestral base
/// (uppercased) is the alt. Upstream skips any allele string that is not
/// exactly one base, slash, one base; `anc-multiallelic` checks each SNV alt
/// of a multi-allelic record.
fn ancestral_allele(
    vf: &VariationFeature,
    tva: &TvAllele,
    res: &dyn Resources,
    fixes: &FixSet,
) -> Result<bool, ResourceError> {
    let alleles = &vf.allele_string;
    if alleles.contains('-') {
        return Ok(false);
    }
    let snv = if fixes.is_enabled(Fix::AncMultiallelic) {
        alleles.split('/').all(|a| a.len() == 1)
    } else {
        alleles.len() == 3
    };
    if !snv {
        return Ok(false);
    }
    let ancestral = res
        .ancestral(&vf.chrom, vf.start, vf.end)?
        .to_ascii_uppercase();
    Ok(ancestral == tva.allele)
}

/// Reverse complement, as BioPerl does it (IUPAC codes, case kept).
pub fn reverse_complement(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| {
            (match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                b'a' => b't',
                b't' => b'a',
                b'c' => b'g',
                b'g' => b'c',
                b'U' => b'A',
                b'u' => b'a',
                b'R' => b'Y',
                b'Y' => b'R',
                b'r' => b'y',
                b'y' => b'r',
                b'K' => b'M',
                b'M' => b'K',
                b'k' => b'm',
                b'm' => b'k',
                b'B' => b'V',
                b'V' => b'B',
                b'b' => b'v',
                b'v' => b'b',
                b'D' => b'H',
                b'H' => b'D',
                b'd' => b'h',
                b'h' => b'd',
                other => other,
            }) as char
        })
        .collect()
}
