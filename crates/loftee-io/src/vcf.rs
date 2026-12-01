//! VCF text in and out: the CSQ field VEP or fastVEP wrote, read through the
//! header's `Format:` list, and the four LoF fields appended to each entry.
//!
//! What the plugin got from the Ensembl API is rebuilt from the record and
//! the CSQ entry ([`entry_input`]): VEP's trimmed variation feature, the
//! allele on each strand, `cds_end` from `CDS_position`, the exon and intron
//! numbers. The transcript itself comes from the models.

use std::io::{BufRead, Write};

use loftee_core::annotation::Separator;
use loftee_core::rules::reverse_complement;
use loftee_core::{annotate, Params, RecordState, Resources, TvAllele, VariationFeature};

use crate::transcripts::TranscriptSet;

/// The four fields loftee appends, in VEP's order.
pub const LOF_FIELDS: [&str; 4] = ["LoF", "LoF_filter", "LoF_flags", "LoF_info"];

/// The header lines VEP writes for the plugin (`LoF.pm` `get_header_info`),
/// after the CSQ line.
pub const LOF_HEADER: [&str; 4] = [
    "##LoF=Loss-of-function annotation (HC = High Confidence; LC = Low Confidence)",
    "##LoF_filter=Reason for LoF not being HC",
    "##LoF_flags=Possible warning flags for LoF",
    "##LoF_info=Info used for LoF annotation",
];

/// Whether a header line is one loftee or the plugin writes about LoF.
fn is_lof_header(line: &str) -> bool {
    [
        "##LoF=",
        "##LoF_filter=",
        "##LoF_flags=",
        "##LoF_info=",
        "##LoF_mode=",
    ]
    .iter()
    .any(|p| line.starts_with(p))
}

/// VEP's trimming of a VCF record into a variation feature: a first base
/// shared by every allele is dropped when an allele is longer than one base,
/// and an empty allele becomes `-`. An insertion ends one base before it
/// starts.
pub fn vcf_to_vf(chrom: &str, pos: i64, reference: &str, alts: &[&str]) -> VariationFeature {
    let mut alleles: Vec<String> = std::iter::once(reference)
        .chain(alts.iter().copied())
        .map(str::to_string)
        .collect();
    let mut start = pos;
    let first = alleles[0].as_bytes().first().copied();
    let shared = alleles
        .iter()
        .all(|a| a.as_bytes().first().copied() == first);
    if shared && alleles.iter().any(|a| a.len() > 1) {
        for a in &mut alleles {
            a.remove(0);
            if a.is_empty() {
                a.push('-');
            }
        }
        start += 1;
    }
    let ref_len = if alleles[0] == "-" {
        0
    } else {
        alleles[0].len() as i64
    };
    VariationFeature {
        chrom: chrom.to_string(),
        start,
        end: start + ref_len - 1,
        allele_string: alleles.join("/"),
    }
}

/// `cds_end` from a CSQ `CDS_position` (`218/219`, `218-219/219`, `?-12`).
/// VEP writes the lower number first; for an insertion (`start > end`) its
/// `cds_end` is the lower one, otherwise the higher. `x-?` has no end.
pub fn cds_end(cds_position: &str, insertion: bool) -> Option<i64> {
    let pos = cds_position.split('/').next().unwrap_or("");
    if pos.is_empty() {
        return None;
    }
    match pos.split_once('-') {
        None => pos.parse().ok(),
        Some((a, b)) => match (a.parse::<i64>().ok(), b.parse::<i64>().ok()) {
            (Some(a), Some(b)) => Some(if insertion { a.min(b) } else { a.max(b) }),
            (None, Some(b)) => Some(b),
            _ => None,
        },
    }
}

/// Positions of the CSQ fields loftee reads, from the header's `Format:`.
#[derive(Debug, Clone)]
pub struct CsqLayout {
    /// Every field name, in order.
    pub fields: Vec<String>,
    allele: usize,
    consequence: usize,
    feature: usize,
    feature_type: Option<usize>,
    exon: usize,
    intron: usize,
    cds_position: usize,
}

/// The field names of a `##INFO=<ID=CSQ,...Format: a|b|c">` line.
pub fn csq_field_names(line: &str) -> Result<Vec<String>, String> {
    let fmt = line
        .split("Format: ")
        .nth(1)
        .and_then(|r| r.split('"').next())
        .ok_or("the CSQ header line has no `Format:` list")?;
    Ok(fmt.split('|').map(str::to_string).collect())
}

impl CsqLayout {
    /// From the `##INFO=<ID=CSQ,...Format: a|b|c">` line.
    pub fn from_header_line(line: &str) -> Result<Self, String> {
        let fields = csq_field_names(line)?;
        let find = |name: &str| {
            fields
                .iter()
                .position(|f| f == name)
                .ok_or(format!("CSQ has no {name} field"))
        };
        Ok(CsqLayout {
            allele: find("Allele")?,
            consequence: find("Consequence")?,
            feature: find("Feature")?,
            feature_type: fields.iter().position(|f| f == "Feature_type"),
            exon: find("EXON")?,
            intron: find("INTRON")?,
            cds_position: find("CDS_position")?,
            fields,
        })
    }

    /// Whether the LoF fields are already there.
    pub fn has_lof(&self) -> bool {
        LOF_FIELDS
            .iter()
            .any(|f| self.fields.iter().any(|x| x == f))
    }
}

/// The plugin's view of one CSQ entry: the TranscriptVariationAllele.
pub fn entry_input(
    layout: &CsqLayout,
    entry: &[&str],
    vf: &VariationFeature,
    strand: i8,
) -> TvAllele {
    let get = |i: usize| entry.get(i).copied().unwrap_or("");
    let on_strand = |a: &str| {
        if strand == -1 && a != "-" {
            reverse_complement(a)
        } else {
            a.to_string()
        }
    };
    let allele = get(layout.allele).to_string();
    let opt = |s: &str| (!s.is_empty()).then(|| s.to_string());
    TvAllele {
        feature_seq: on_strand(&allele),
        tv_feature_seqs: vf.allele_string.split('/').map(on_strand).collect(),
        consequences: get(layout.consequence)
            .split('&')
            .filter(|c| !c.is_empty())
            .map(str::to_string)
            .collect(),
        cds_end: cds_end(get(layout.cds_position), vf.start > vf.end),
        exon_number: opt(get(layout.exon)),
        intron_number: opt(get(layout.intron)),
        allele,
    }
}

/// Counts of one run.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Stats {
    /// Records read.
    pub records: u64,
    /// CSQ entries read.
    pub entries: u64,
    /// Entries with a `LoF` value written.
    pub lof: u64,
    /// Entries on transcripts missing from the models (with `allow_missing`).
    pub missing: u64,
}

/// What `annotate` needs besides the stream.
pub struct Annotator<'a> {
    /// Transcript models.
    pub models: &'a TranscriptSet,
    /// Resource files.
    pub resources: &'a (dyn Resources + Sync),
    /// Parameters and fixes.
    pub params: Params,
    /// Warn instead of stopping on a transcript missing from the models.
    pub allow_missing: bool,
    /// Header line recording how the file was made.
    pub mode_line: String,
    /// Contig lengths of the resource files, checked against the VCF's.
    pub contig_lengths: Vec<loftee_core::contig::Lengths>,
    /// Whether the input's VEP ran with `--hgvs`; `None`: read it from the
    /// `##VEP-command-line` header.
    pub vep_hgvs: Option<bool>,
    /// Threads for the records (the output keeps the input's order).
    pub threads: usize,
}

/// Records annotated together; the output is written batch by batch, in order.
const BATCH: usize = 4096;

/// Whether a `##VEP-command-line` ran HGVSp with 3' shifting.
pub fn command_line_has_hgvs(line: &str) -> bool {
    let words: Vec<&str> = line
        .split_whitespace()
        .map(|w| w.trim_matches('\''))
        .collect();
    let hgvs = words.iter().any(|w| *w == "--hgvs" || *w == "--hgvsp");
    let no_shift = words
        .windows(2)
        .any(|w| w[0] == "--shift_hgvs" && w[1] == "0");
    hgvs && !no_shift
}

impl Annotator<'_> {
    /// Reads a VEP-annotated VCF and writes it with the LoF fields appended
    /// to every CSQ entry.
    pub fn run(&self, input: impl BufRead, mut out: impl Write) -> Result<Stats, String> {
        let mut params = self.params.clone();
        if let Some(h) = self.vep_hgvs {
            params.vep_hgvs = h;
        }
        let mut layout: Option<CsqLayout> = None;
        let mut stats = Stats::default();
        let mut vcf_lengths = std::collections::HashMap::new();
        let io = |e: std::io::Error| e.to_string();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads.max(1))
            .build()
            .map_err(|e| e.to_string())?;
        let mut batch: Vec<String> = Vec::with_capacity(BATCH);
        for line in input.lines() {
            let line = line.map_err(io)?;
            if let Some(rest) = line.strip_prefix("##") {
                if rest.starts_with("INFO=<ID=CSQ,") {
                    let l = CsqLayout::from_header_line(&line)?;
                    if l.has_lof() {
                        return Err(
                            "the CSQ already has LoF fields: remove them first (`loftee strip`)"
                                .into(),
                        );
                    }
                    let (head, tail) = line.split_once("Format: ").unwrap();
                    let (fmt, rest) = tail.split_once('"').unwrap();
                    writeln!(out, "{head}Format: {fmt}|{}\"{rest}", LOF_FIELDS.join("|"))
                        .map_err(io)?;
                    for h in LOF_HEADER {
                        writeln!(out, "{h}").map_err(io)?;
                    }
                    layout = Some(l);
                } else {
                    if self.vep_hgvs.is_none() && rest.starts_with("VEP-command-line=") {
                        params.vep_hgvs = command_line_has_hgvs(rest);
                    }
                    if let Some(c) = rest.strip_prefix("contig=<") {
                        let field = |k: &str| {
                            c.trim_end_matches('>')
                                .split(',')
                                .find_map(|kv| kv.strip_prefix(k))
                                .map(str::to_string)
                        };
                        if let (Some(id), Some(len)) = (field("ID="), field("length=")) {
                            if let Ok(len) = len.parse::<u64>() {
                                vcf_lengths.insert(id, len);
                            }
                        }
                    }
                    writeln!(out, "{line}").map_err(io)?;
                }
                continue;
            }
            if line.starts_with('#') {
                let mut inputs = vec![("VCF header".to_string(), std::mem::take(&mut vcf_lengths))];
                inputs.extend(self.contig_lengths.iter().cloned());
                loftee_core::contig::check_lengths(&inputs)?;
                writeln!(out, "{}", self.mode_line).map_err(io)?;
                writeln!(out, "{line}").map_err(io)?;
                continue;
            }
            batch.push(line);
            if batch.len() == BATCH {
                let layout = layout.as_ref().ok_or("no CSQ header line")?;
                self.flush(&pool, &mut batch, layout, &params, &mut stats, &mut out)?;
            }
        }
        if !batch.is_empty() {
            let layout = layout.as_ref().ok_or("no CSQ header line")?;
            self.flush(&pool, &mut batch, layout, &params, &mut stats, &mut out)?;
        }
        Ok(stats)
    }

    /// Annotates a batch of records on the pool and writes them in order.
    fn flush(
        &self,
        pool: &rayon::ThreadPool,
        batch: &mut Vec<String>,
        layout: &CsqLayout,
        params: &Params,
        stats: &mut Stats,
        mut out: impl Write,
    ) -> Result<(), String> {
        use rayon::prelude::*;
        let results: Vec<Result<(String, Stats), String>> = pool.install(|| {
            batch
                .par_iter()
                .map(|line| {
                    let mut st = Stats::default();
                    self.record(line, layout, params, &mut st)
                        .map(|annotated| (annotated, st))
                })
                .collect()
        });
        for r in results {
            let (annotated, st) = r?;
            stats.records += 1;
            stats.entries += st.entries;
            stats.lof += st.lof;
            stats.missing += st.missing;
            writeln!(out, "{annotated}").map_err(|e| e.to_string())?;
        }
        batch.clear();
        Ok(())
    }

    fn record(
        &self,
        line: &str,
        layout: &CsqLayout,
        params: &Params,
        stats: &mut Stats,
    ) -> Result<String, String> {
        let cols: Vec<&str> = line.splitn(9, '\t').collect();
        if cols.len() < 8 {
            return Err(format!("short VCF line: {line}"));
        }
        let pos: i64 = cols[1]
            .parse()
            .map_err(|_| format!("bad POS: {}", cols[1]))?;
        let alts: Vec<&str> = cols[4].split(',').collect();
        let vf = vcf_to_vf(cols[0], pos, cols[3], &alts);
        let mut state = RecordState::default();
        let mut info_out = Vec::new();
        for item in cols[7].split(';') {
            let Some(csq) = item.strip_prefix("CSQ=") else {
                info_out.push(item.to_string());
                continue;
            };
            let mut entries_out = Vec::new();
            for entry in csq.split(',') {
                stats.entries += 1;
                let fields: Vec<&str> = entry.split('|').collect();
                let lof = self.entry(layout, &fields, &vf, params, &mut state, stats)?;
                entries_out.push(format!("{entry}|{}", lof.join("|")));
            }
            info_out.push(format!("CSQ={}", entries_out.join(",")));
        }
        let mut out: Vec<String> = cols[..7].iter().map(|s| s.to_string()).collect();
        out.push(info_out.join(";"));
        if cols.len() == 9 {
            out.push(cols[8].to_string());
        }
        Ok(out.join("\t"))
    }

    fn entry(
        &self,
        layout: &CsqLayout,
        fields: &[&str],
        vf: &VariationFeature,
        params: &Params,
        state: &mut RecordState,
        stats: &mut Stats,
    ) -> Result<[String; 4], String> {
        let is_transcript = match layout.feature_type {
            Some(i) => fields.get(i).copied() == Some("Transcript"),
            None => true,
        };
        let feature = fields.get(layout.feature).copied().unwrap_or("");
        if !is_transcript || feature.is_empty() {
            return Ok(Default::default());
        }
        let Some(model) = self.models.get(feature) else {
            if self.allow_missing {
                stats.missing += 1;
                return Ok(Default::default());
            }
            return Err(format!(
                "transcript {feature} is not in the transcript models (use --allow-missing to skip it)"
            ));
        };
        let tr = &model.transcript;
        let tva = entry_input(layout, fields, vf, tr.strand);
        let ann =
            annotate(tr, vf, &tva, self.resources, params, state).map_err(|e| e.to_string())?;
        let fields = ann.map(|a| a.fields(Separator::VcfCsq)).unwrap_or_default();
        if !fields[0].is_empty() {
            stats.lof += 1;
        }
        Ok(fields)
    }
}

impl Annotator<'_> {
    /// `loftee explain`: every intermediate value for the records matching
    /// `CHROM:POS:REF:ALT` (contig names resolved), optionally one transcript.
    pub fn explain(
        &self,
        input: impl BufRead,
        target: &str,
        transcript: Option<&str>,
    ) -> Result<String, String> {
        let parts: Vec<&str> = target.split(':').collect();
        let [chrom, pos, reference, alt] = parts.as_slice() else {
            return Err(format!("{target}: expected CHROM:POS:REF:ALT"));
        };
        let mut params = self.params.clone();
        if let Some(h) = self.vep_hgvs {
            params.vep_hgvs = h;
        }
        let mut layout = None;
        let mut out = String::new();
        for line in input.lines() {
            let line = line.map_err(|e| e.to_string())?;
            if line.starts_with("##INFO=<ID=CSQ,") {
                layout = Some(CsqLayout::from_header_line(&line)?);
                continue;
            }
            if self.vep_hgvs.is_none() && line.starts_with("##VEP-command-line=") {
                params.vep_hgvs = command_line_has_hgvs(&line);
            }
            if line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = line.splitn(9, '\t').collect();
            if cols.len() < 8
                || loftee_core::contig::canonical(cols[0]) != loftee_core::contig::canonical(chrom)
                || cols[1] != *pos
                || cols[3] != *reference
                || cols[4] != *alt
            {
                continue;
            }
            let layout = layout.as_ref().ok_or("no CSQ header line")?;
            let alts: Vec<&str> = cols[4].split(',').collect();
            let vf = vcf_to_vf(cols[0], pos.parse().map_err(|_| "bad POS")?, cols[3], &alts);
            out.push_str(&format!(
                "{}:{}:{}:{} -> VEP variation feature {}:{}-{} {} (VEP --hgvs: {}; fixes: {})\n",
                cols[0],
                cols[1],
                cols[3],
                cols[4],
                vf.chrom,
                vf.start,
                vf.end,
                vf.allele_string,
                params.vep_hgvs,
                params.fixes.header_value()
            ));
            let mut state = RecordState::traced();
            let csq = cols[7]
                .split(';')
                .find_map(|i| i.strip_prefix("CSQ="))
                .unwrap_or("");
            for entry in csq.split(',') {
                let fields: Vec<&str> = entry.split('|').collect();
                let feature = fields.get(layout.feature).copied().unwrap_or("");
                if transcript.is_some_and(|t| !feature.starts_with(t)) {
                    continue;
                }
                let Some(model) = self.models.get(feature) else {
                    continue;
                };
                let tr = &model.transcript;
                let tva = entry_input(layout, &fields, &vf, tr.strand);
                state.trace = Some(Vec::new());
                let ann = annotate(tr, &vf, &tva, self.resources, &params, &mut state)
                    .map_err(|e| e.to_string())?;
                out.push_str(&format!("\n{feature} (allele {})\n", tva.allele));
                for t in state.trace.take().unwrap_or_default() {
                    out.push_str(&format!("  {t}\n"));
                }
                match ann {
                    None => out.push_str("  not protein-coding: nothing written\n"),
                    Some(a) => {
                        let f = a.fields(Separator::VcfCsq);
                        for (name, v) in LOF_FIELDS.iter().zip(f.iter()) {
                            out.push_str(&format!("  {name:<11}{v}\n"));
                        }
                    }
                }
            }
        }
        if out.is_empty() {
            return Err(format!("{target}: no such record in the input"));
        }
        Ok(out)
    }
}

/// `loftee strip`: removes the LoF fields from the CSQ header and entries.
pub fn strip(input: impl BufRead, mut out: impl Write) -> Result<u64, String> {
    let io = |e: std::io::Error| e.to_string();
    let mut drop: Vec<usize> = Vec::new();
    let mut records = 0;
    for line in input.lines() {
        let line = line.map_err(io)?;
        if is_lof_header(&line) {
            continue;
        }
        if line.starts_with("##INFO=<ID=CSQ,") {
            let names = csq_field_names(&line)?;
            drop = names
                .iter()
                .enumerate()
                .filter(|(_, f)| LOF_FIELDS.contains(&f.as_str()))
                .map(|(i, _)| i)
                .collect();
            let kept: Vec<&str> = names
                .iter()
                .enumerate()
                .filter(|(i, _)| !drop.contains(i))
                .map(|(_, f)| f.as_str())
                .collect();
            let (head, tail) = line.split_once("Format: ").unwrap();
            let rest = tail.split_once('"').map(|(_, r)| r).unwrap_or("");
            writeln!(out, "{head}Format: {}\"{rest}", kept.join("|")).map_err(io)?;
            continue;
        }
        if line.starts_with('#') || drop.is_empty() {
            writeln!(out, "{line}").map_err(io)?;
            continue;
        }
        records += 1;
        let cols: Vec<&str> = line.splitn(9, '\t').collect();
        let info: Vec<String> = cols
            .get(7)
            .copied()
            .unwrap_or("")
            .split(';')
            .map(|item| match item.strip_prefix("CSQ=") {
                None => item.to_string(),
                Some(csq) => {
                    let entries: Vec<String> = csq
                        .split(',')
                        .map(|e| {
                            e.split('|')
                                .enumerate()
                                .filter(|(i, _)| !drop.contains(i))
                                .map(|(_, v)| v)
                                .collect::<Vec<_>>()
                                .join("|")
                        })
                        .collect();
                    format!("CSQ={}", entries.join(","))
                }
            })
            .collect();
        let mut fields: Vec<String> = cols.iter().map(|s| s.to_string()).collect();
        if fields.len() > 7 {
            fields[7] = info.join(";");
        }
        writeln!(out, "{}", fields.join("\t")).map_err(io)?;
    }
    Ok(records)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vep_trimming() {
        let vf = vcf_to_vf("chr21", 30501872, "T", &["TA"]);
        assert_eq!(
            (vf.start, vf.end, vf.allele_string.as_str()),
            (30501873, 30501872, "-/A")
        );
        let vf = vcf_to_vf("chr21", 30501872, "TC", &["T"]);
        assert_eq!(
            (vf.start, vf.end, vf.allele_string.as_str()),
            (30501873, 30501873, "C/-")
        );
        let vf = vcf_to_vf("chr21", 100, "A", &["G"]);
        assert_eq!(
            (vf.start, vf.end, vf.allele_string.as_str()),
            (100, 100, "A/G")
        );
        let vf = vcf_to_vf("chr21", 100, "AC", &["GT"]);
        assert_eq!(
            (vf.start, vf.end, vf.allele_string.as_str()),
            (100, 101, "AC/GT")
        );
        let vf = vcf_to_vf("1", 100, "A", &["G", "AT"]);
        assert_eq!(
            (vf.start, vf.end, vf.allele_string.as_str()),
            (100, 100, "A/G/AT")
        );
    }

    #[test]
    fn hgvs_in_the_vep_command_line() {
        assert!(command_line_has_hgvs(
            "VEP-command-line='vep --af --hgvs --numbers'"
        ));
        assert!(command_line_has_hgvs("VEP-command-line='vep --hgvsp'"));
        assert!(!command_line_has_hgvs(
            "VEP-command-line='vep --hgvsc --numbers'"
        ));
        assert!(!command_line_has_hgvs(
            "VEP-command-line='vep --hgvs --shift_hgvs 0'"
        ));
    }

    #[test]
    fn cds_end_from_csq() {
        assert_eq!(cds_end("219/219", false), Some(219));
        assert_eq!(cds_end("217-218/219", false), Some(218));
        assert_eq!(cds_end("218-219/219", true), Some(218));
        assert_eq!(cds_end("?-12/300", false), Some(12));
        assert_eq!(cds_end("12-?/300", false), None);
        assert_eq!(cds_end("", false), None);
    }

    #[test]
    fn strip_then_layout() {
        let vcf = "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Feature|LoF|LoF_filter|LoF_flags|LoF_info\">\n\
                   ##LoF_filter=Reason for LoF not being HC\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   1\t5\t.\tA\tG\t.\t.\tX=1;CSQ=G|ENST1|HC|||PERCENTILE:0.5,G|ENST2||||\n";
        let mut out = Vec::new();
        assert_eq!(strip(vcf.as_bytes(), &mut out).unwrap(), 1);
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains("Format: Allele|Feature\">"));
        assert!(text.contains("X=1;CSQ=G|ENST1,G|ENST2"));
        assert!(!text.contains("##LoF_filter"));
    }
}
