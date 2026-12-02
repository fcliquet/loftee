//! Transcript models read with fastVEP's own GFF3 reader (`fastvep-cache`),
//! so loftee and fastVEP see the same transcripts, turned into what the rules
//! read ([`loftee_core::Transcript`]).
//!
//! Ensembl's GFF3 leaves out the `cds_start_NF`/`cds_end_NF` tags. fastVEP
//! reads them off the sequence once the CDS is built
//! (`Transcript::build_sequences`), as Ensembl's database records them; that
//! needs the reference FASTA. GENCODE's GFF3 carries them, and fastVEP keeps
//! them as written.
//!
//! Ensembl's GFF3 names a transcript `transcript:ENST00000334151` with its
//! version apart; GENCODE's names it `ENST00000334151.3`, and its copies in
//! chromosome Y's pseudo-autosomal regions `ENST00000381192.10_PAR_Y`. Models
//! are keyed by [`transcript_key`] (unversioned, `_PAR_Y` kept), and the rules
//! get the bare unversioned id, as the plugin gets it from VEP.

use std::collections::HashMap;
use std::fs::File;
use std::path::Path;

use fastvep_core::Strand;
use flate2::read::MultiGzDecoder;
use loftee_core::Transcript;

/// One transcript and its version.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Model {
    /// Version of the stable id, as in the CSQ `Feature` (`ENST...`.`3`).
    pub version: Option<u32>,
    /// What the rules read.
    pub transcript: Transcript,
}

/// A transcript's key: its id without version, keeping GENCODE's `_PAR_Y`
/// suffix (the chromosome Y copy of a pseudo-autosomal transcript).
pub fn transcript_key(id: &str) -> String {
    let base = id.split('.').next().unwrap_or(id);
    let base = base.strip_suffix("_PAR_Y").unwrap_or(base);
    if id.ends_with("_PAR_Y") {
        format!("{base}_PAR_Y")
    } else {
        base.to_string()
    }
}

/// The transcripts of one GFF3, by [`transcript_key`].
#[derive(Debug, Default)]
pub struct TranscriptSet {
    by_id: HashMap<String, Model>,
}

impl TranscriptSet {
    /// The model of a CSQ `Feature` (`ENST00000334151.3` or unversioned).
    pub fn get(&self, feature: &str) -> Option<&Model> {
        self.by_id.get(&transcript_key(feature))
    }

    /// Number of transcripts.
    pub fn len(&self) -> usize {
        self.by_id.len()
    }

    /// Whether the set is empty.
    pub fn is_empty(&self) -> bool {
        self.by_id.is_empty()
    }

    /// Every model, sorted by stable id (a pack stores them so).
    pub fn sorted(&self) -> Vec<(&str, &Model)> {
        let mut v: Vec<(&str, &Model)> = self.iter().collect();
        v.sort_by(|a, b| a.0.cmp(b.0));
        v
    }

    /// A set from stored models.
    pub fn from_models(models: Vec<(String, Model)>) -> Self {
        TranscriptSet {
            by_id: models.into_iter().collect(),
        }
    }

    /// Every model, in no particular order.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &Model)> {
        self.by_id.iter().map(|(k, v)| (k.as_str(), v))
    }
}

/// The `cds_start_NF` / `cds_end_NF` tags of an Ensembl GTF, by transcript.
/// Ensembl's GFF3 drops them; its GTF keeps them as VEP's cache has them.
pub type NfTags = HashMap<String, (bool, bool)>;

/// Reads the `cds_*_NF` tags of every transcript line of a GTF (plain or gzip).
pub fn load_gtf_nf_tags(path: &Path) -> Result<NfTags, String> {
    use std::io::{BufRead, BufReader, Read};
    let file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let reader: Box<dyn Read> = if path.extension().is_some_and(|e| e == "gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut tags = HashMap::new();
    for line in BufReader::new(reader).lines() {
        let line = line.map_err(|e| format!("{}: {e}", path.display()))?;
        let mut f = line.splitn(9, '\t');
        if f.nth(2) != Some("transcript") {
            continue;
        }
        let Some(attrs) = f.nth(5) else { continue };
        let Some(id) = attrs
            .split("transcript_id \"")
            .nth(1)
            .and_then(|r| r.split('"').next())
        else {
            continue;
        };
        tags.insert(
            transcript_key(id),
            (
                attrs.contains("tag \"cds_start_NF\""),
                attrs.contains("tag \"cds_end_NF\""),
            ),
        );
    }
    Ok(tags)
}

/// Reads a GFF3 (plain or gzip). `fetch` gives reference bases (contig as
/// the GFF3 names it, 1-based closed); with it, protein-coding transcripts
/// get their translateable length, and `cds_*_NF` tags read off the sequence
/// as fastVEP does. `gtf_tags`, when given, sets the tags instead: on the
/// oracle's 5,166 transcripts the GTF agrees with VEP's cache and the
/// sequence does not on 10.
pub fn load_gff3<F>(
    path: &Path,
    fetch: Option<F>,
    gtf_tags: Option<&NfTags>,
) -> Result<TranscriptSet, String>
where
    F: Fn(&str, u64, u64) -> Result<Vec<u8>, String>,
{
    let file = File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let gz = path.extension().is_some_and(|e| e == "gz");
    let parsed = if gz {
        fastvep_cache::gff::parse_gff3(OldTypes::new(MultiGzDecoder::new(file)))
    } else {
        fastvep_cache::gff::parse_gff3(OldTypes::new(file))
    }
    .map_err(|e| format!("{}: {e}", path.display()))?;
    let mut by_id = HashMap::with_capacity(parsed.len());
    for mut tr in parsed {
        let coding = &*tr.biotype == "protein_coding";
        let mut tags_known = false;
        if coding {
            if let Some(fetch) = &fetch {
                tr.build_sequences(fetch)
                    .map_err(|e| format!("{}: {e}", tr.stable_id))?;
                tags_known = true;
            }
        }
        let mut model = convert(&tr, tags_known);
        if let Some(tags) = gtf_tags {
            let (start_nf, end_nf) = tags
                .get(&transcript_key(&tr.stable_id))
                .copied()
                .unwrap_or_default();
            model.transcript.cds_start_nf = Some(start_nf);
            model.transcript.cds_end_nf = Some(end_nf);
        }
        by_id.insert(transcript_key(&tr.stable_id), model);
    }
    Ok(TranscriptSet { by_id })
}

/// A GFF3 stream with Ensembl's older transcript types renamed to the ones
/// fastVEP's parser reads: up to release 87 (GRCh37), a pseudogene's
/// transcript has type `pseudogene` (`ID=transcript:...`), later
/// `pseudogenic_transcript`. Without it, VEP's CSQ names transcripts the
/// models lack.
struct OldTypes<R: std::io::Read> {
    inner: std::io::BufReader<R>,
    line: Vec<u8>,
    pos: usize,
}

impl<R: std::io::Read> OldTypes<R> {
    fn new(inner: R) -> Self {
        OldTypes {
            inner: std::io::BufReader::with_capacity(1 << 20, inner),
            line: Vec::new(),
            pos: 0,
        }
    }
}

impl<R: std::io::Read> std::io::Read for OldTypes<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        use std::io::BufRead;
        if self.pos == self.line.len() {
            self.line.clear();
            self.pos = 0;
            if self.inner.read_until(b'\n', &mut self.line)? == 0 {
                return Ok(0);
            }
            let mut cols = self.line.splitn(9, |&b| b == b'\t');
            let renamed = match (cols.nth(2), cols.nth(5)) {
                (Some(b"pseudogene"), Some(attrs)) if attrs.starts_with(b"ID=transcript:") => {
                    let mut it = self.line.splitn(4, |&b| b == b'\t');
                    let (a, b, _, rest) = (it.next(), it.next(), it.next(), it.next());
                    Some(
                        [
                            a.unwrap(),
                            b.unwrap(),
                            b"pseudogenic_transcript",
                            rest.unwrap(),
                        ]
                        .join(&b'\t'),
                    )
                }
                _ => None,
            };
            if let Some(line) = renamed {
                self.line = line;
            }
        }
        let n = buf.len().min(self.line.len() - self.pos);
        buf[..n].copy_from_slice(&self.line[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// fastVEP's transcript as the Ensembl API gives it to LOFTEE.
fn convert(tr: &fastvep_genome::Transcript, tags_known: bool) -> Model {
    let strand: i8 = match tr.strand {
        Strand::Forward => 1,
        Strand::Reverse => -1,
    };
    let mut exons: Vec<(i64, i64)> = tr
        .exons
        .iter()
        .map(|e| (e.start as i64, e.end as i64))
        .collect();
    exons.sort_by_key(|&(s, _)| s);
    if strand == -1 {
        exons.reverse();
    }
    let introns = exons
        .windows(2)
        .map(|w| {
            if strand == 1 {
                (w[0].1 + 1, w[1].0 - 1)
            } else {
                (w[1].1 + 1, w[0].0 - 1)
            }
        })
        .collect();
    let flag = |name: &str| tags_known.then(|| tr.flags.iter().any(|f| f == name));
    // GENCODE: `ENST00000334151.3`, or `ENST00000381192.10_PAR_Y`
    let (bare, version) = match tr.stable_id.split_once('.') {
        Some((id, v)) => (
            id.to_string(),
            tr.version
                .or_else(|| v.trim_end_matches("_PAR_Y").parse().ok()),
        ),
        None => (
            tr.stable_id.trim_end_matches("_PAR_Y").to_string(),
            tr.version,
        ),
    };
    Model {
        version,
        transcript: Transcript {
            stable_id: bare,
            chrom: tr.chromosome.to_string(),
            strand,
            biotype: tr.biotype.to_string(),
            coding_region_start: tr.coding_region_start.map(|v| v as i64),
            coding_region_end: tr.coding_region_end.map(|v| v as i64),
            cdna_coding_start: tr.cdna_coding_start.map(|v| v as i64),
            cdna_coding_end: tr.cdna_coding_end.map(|v| v as i64),
            translateable_len: tr.translateable_seq.as_ref().map(|s| s.len() as i64),
            exons,
            introns,
            cds_start_nf: flag("cds_start_NF"),
            cds_end_nf: flag("cds_end_NF"),
        },
    }
}

/// Writes the GENCODE-basic part of a GFF3 (plain or gzip) to `dst`
/// (gzip): a transcript (a feature whose parent is a gene) is kept when its
/// `tag` has `basic`, with its exons, CDS and UTRs; other lines are kept.
/// What VEP's `--gencode_basic` leaves, for fastVEP, which lacks it.
/// Returns (transcripts kept, transcripts read).
pub fn filter_gencode_basic(src: &Path, dst: &Path) -> Result<(usize, usize), String> {
    use std::collections::HashSet;
    use std::io::{BufRead, BufReader, Read, Write};
    let file = File::open(src).map_err(|e| format!("{}: {e}", src.display()))?;
    let reader: Box<dyn Read> = if src.extension().is_some_and(|e| e == "gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let out = File::create(dst).map_err(|e| format!("{}: {e}", dst.display()))?;
    let mut gz =
        flate2::write::GzEncoder::new(std::io::BufWriter::new(out), flate2::Compression::default());
    let io = |e: std::io::Error| format!("{}: {e}", dst.display());
    let mut dropped: HashSet<String> = HashSet::new();
    let (mut kept, mut total) = (0usize, 0usize);
    for line in BufReader::new(reader).lines() {
        let line = line.map_err(|e| format!("{}: {e}", src.display()))?;
        let cols: Vec<&str> = line.splitn(9, '\t').collect();
        if !line.starts_with('#') && cols.len() == 9 {
            let attr = |key: &str| {
                cols[8]
                    .split(';')
                    .find_map(|kv| kv.strip_prefix(key).and_then(|v| v.strip_prefix('=')))
            };
            let parent = attr("Parent").unwrap_or("");
            let id = attr("ID").unwrap_or("");
            if parent.starts_with("gene:") && id.starts_with("transcript:") {
                total += 1;
                if !attr("tag").unwrap_or("").split(',').any(|t| t == "basic") {
                    dropped.insert(id.to_string());
                    continue;
                }
                kept += 1;
            } else if parent.split(',').any(|p| dropped.contains(p)) {
                continue;
            }
        }
        writeln!(gz, "{line}").map_err(io)?;
    }
    gz.finish().map_err(io)?.flush().map_err(io)?;
    Ok((kept, total))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keys_drop_the_version_and_keep_par_y() {
        assert_eq!(transcript_key("ENST00000334151"), "ENST00000334151");
        assert_eq!(transcript_key("ENST00000334151.3"), "ENST00000334151");
        assert_eq!(
            transcript_key("ENST00000381192.10_PAR_Y"),
            "ENST00000381192_PAR_Y"
        );
        assert_eq!(
            transcript_key("ENST00000381192_PAR_Y"),
            "ENST00000381192_PAR_Y"
        );
    }
}
