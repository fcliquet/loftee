//! Resource packs: LOFTEE's data cut down to the positions one transcript set
//! can ask for (`loftee pack`), and read back as [`Resources`].
//!
//! LOFTEE's files do not change from one Ensembl release to the next; which
//! positions are coding does. A pack therefore holds, for the protein-coding
//! transcripts of its GFF3(s):
//!
//! - **GERP**: the bigWig's own full-resolution records over the union of
//!   their exons, clipped to it, and the zoom-level records that overlap it,
//!   whole. kent's summary arithmetic ([`SummarySource`]) then gives the same
//!   bits as the file for any interval inside an exon, which is every interval
//!   LOFTEE asks for;
//! - **ancestor**: the ancestral bases of their coding sequences and of the
//!   first and last two bases of every intron (essential splice sites);
//! - **PhyloCSF**: the whole table;
//! - **transcript models**: what `annotate` would read from the GFF3 and GTF.
//!
//! The reference FASTA stays a separate input. A lookup outside the pack is an
//! error that names the position: a transcript of another release is never
//! annotated with a silently wrong value.

use std::collections::{BTreeMap, HashMap};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use loftee_core::contig::canonical;
use loftee_core::{PhyloCsfScores, ResourceError, Resources, Transcript};
use loftee_kent::{Chrom, Interval, SummarySource, ZoomRecord};
use serde::{Deserialize, Serialize};

use loftee_io::transcripts::Model;

use crate::fasta::Fasta;
use crate::phylocsf::{PhyloCsf, PhyloCsfRow};
use crate::{Error, NameMap};

/// Version of the pack layout.
pub const FORMAT: u32 = 1;

/// `manifest.json`: what a pack holds and what it was built from.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Manifest {
    /// Layout version ([`FORMAT`]).
    pub format: u32,
    /// loftee version that built it.
    pub loftee: String,
    /// GFF3 files whose protein-coding positions it covers (file names).
    pub transcript_sets: Vec<String>,
    /// GTF of the `cds_*_NF` tags, if one was given.
    pub gtf: Option<String>,
    /// Transcripts in `models.bin.zst`.
    pub transcripts: usize,
    /// sha256 of the uncompressed transcript models: two packs with the same
    /// value have the same transcript models.
    pub models_sha256: String,
    /// The data files it was cut from.
    pub sources: Vec<SourceInfo>,
    /// Bases of GERP data covered.
    pub gerp_bases: u64,
    /// Bases of ancestral sequence covered.
    pub ancestor_bases: u64,
    /// Places where the GERP file's zoom data cannot be read (as in the file).
    #[serde(default)]
    pub gerp_zoom_gaps: Vec<String>,
}

/// One data file a pack was cut from.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SourceInfo {
    /// `gerp`, `ancestor` or `phylocsf`.
    pub role: String,
    /// File name or URL.
    pub location: String,
    /// Size in bytes.
    pub size: u64,
}

/// Full-resolution GERP records of one chromosome, column by column:
/// `gap` from the previous record's end (or 0), `len` and `val`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct RecordColumns {
    gap: Vec<u32>,
    len: Vec<u32>,
    val: Vec<f32>,
}

/// A zoom record, stored.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
struct ZoomRec {
    start: u32,
    end: u32,
    valid_count: u32,
    min_val: f32,
    max_val: f32,
    sum_data: f32,
    sum_squares: f32,
}

impl From<ZoomRecord> for ZoomRec {
    fn from(z: ZoomRecord) -> Self {
        ZoomRec {
            start: z.start,
            end: z.end,
            valid_count: z.valid_count,
            min_val: z.min_val,
            max_val: z.max_val,
            sum_data: z.sum_data,
            sum_squares: z.sum_squares,
        }
    }
}

impl From<ZoomRec> for ZoomRecord {
    fn from(z: ZoomRec) -> Self {
        ZoomRecord {
            start: z.start,
            end: z.end,
            valid_count: z.valid_count,
            min_val: z.min_val,
            max_val: z.max_val,
            sum_data: z.sum_data,
            sum_squares: z.sum_squares,
        }
    }
}

/// The GERP part of a pack, as stored.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct GerpStored {
    /// The bigWig's chromosomes: name, size.
    chroms: Vec<(String, u32)>,
    zoom_reductions: Vec<u32>,
    /// Covered regions per chromosome, 0-based half-open, sorted, disjoint.
    regions: BTreeMap<String, Vec<(u32, u32)>>,
    records: BTreeMap<String, RecordColumns>,
    /// Per chromosome, per zoom level: records overlapping a region, whole.
    zooms: BTreeMap<String, Vec<Vec<ZoomRec>>>,
    /// Regions whose zoom data the bigWig itself cannot give: `(level, start,
    /// end)` per chromosome. A query there fails, as it does on the file.
    zoom_gaps: BTreeMap<String, Vec<(usize, u32, u32, String)>>,
}

/// The ancestral bases, per chromosome of the ancestor FASTA: `(start, bases)`
/// with 1-based starts, sorted, disjoint.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
struct AncestorStored {
    regions: BTreeMap<String, Vec<(u32, Vec<u8>)>>,
}

/// Full-resolution records of one chromosome: starts, ends, values.
type Records = (Vec<u32>, Vec<u32>, Vec<f32>);

/// Intervals to cover per chromosome, 0-based half-open, merged.
pub type Regions = BTreeMap<String, Vec<(u32, u32)>>;

/// The GERP part, loaded.
pub struct GerpPack {
    dir: PathBuf,
    chroms: HashMap<String, Chrom>,
    zoom_reductions: Vec<u32>,
    regions: HashMap<String, Vec<(u32, u32)>>,
    /// Per chromosome: starts, ends, values.
    records: HashMap<String, Records>,
    zooms: HashMap<String, Vec<Vec<ZoomRec>>>,
    zoom_gaps: HashMap<String, Vec<(usize, u32, u32, String)>>,
}

impl GerpPack {
    fn from_stored(dir: &Path, s: GerpStored) -> Self {
        let chroms = s
            .chroms
            .iter()
            .enumerate()
            .map(|(i, (n, size))| {
                (
                    n.clone(),
                    Chrom {
                        id: i as u32,
                        size: *size,
                    },
                )
            })
            .collect();
        let records = s
            .records
            .into_iter()
            .map(|(chrom, c)| {
                let mut starts = Vec::with_capacity(c.len.len());
                let mut ends = Vec::with_capacity(c.len.len());
                let mut prev = 0u32;
                for (gap, len) in c.gap.iter().zip(&c.len) {
                    let start = prev + gap;
                    starts.push(start);
                    prev = start + len;
                    ends.push(prev);
                }
                (chrom, (starts, ends, c.val))
            })
            .collect();
        GerpPack {
            dir: dir.to_path_buf(),
            chroms,
            zoom_reductions: s.zoom_reductions,
            regions: s.regions.into_iter().collect(),
            records,
            zooms: s.zooms.into_iter().collect(),
            zoom_gaps: s.zoom_gaps.into_iter().collect(),
        }
    }

    /// Whether `[start, end)` lies inside one covered region.
    fn covered(&self, chrom: &str, start: u32, end: u32) -> bool {
        let Some(regions) = self.regions.get(chrom) else {
            return false;
        };
        let i = regions.partition_point(|&(_, e)| e <= start);
        regions.get(i).is_some_and(|&(s, e)| s <= start && end <= e)
    }

    fn uncovered(&self, chrom: &str, start: u32, end: u32) -> loftee_kent::Error {
        loftee_kent::Error::Format(
            self.dir.clone(),
            format!(
                "GERP at {chrom}:{}-{end} is not in the pack: it was built for another transcript set",
                start + 1
            ),
        )
    }
}

impl SummarySource for GerpPack {
    fn chrom(&self, name: &str) -> Option<Chrom> {
        self.chroms.get(name).copied()
    }

    fn zoom_reductions(&self) -> Vec<u32> {
        self.zoom_reductions.clone()
    }

    fn intervals(
        &self,
        chrom: &str,
        start: u32,
        end: u32,
    ) -> Result<Vec<Interval>, loftee_kent::Error> {
        if !self.covered(chrom, start, end) {
            return Err(self.uncovered(chrom, start, end));
        }
        let Some((starts, ends, vals)) = self.records.get(chrom) else {
            return Ok(Vec::new());
        };
        let mut out = Vec::new();
        let mut i = ends.partition_point(|&e| e <= start);
        while i < starts.len() && starts[i] < end {
            let (s, e) = (starts[i].max(start), ends[i].min(end));
            if s < e {
                out.push(Interval {
                    start: s,
                    end: e,
                    val: vals[i] as f64,
                });
            }
            i += 1;
        }
        Ok(out)
    }

    fn zoom_records(
        &self,
        level: usize,
        chrom: &str,
        start: u32,
        end: u32,
    ) -> Result<Vec<ZoomRecord>, loftee_kent::Error> {
        if !self.covered(chrom, start, end) {
            return Err(self.uncovered(chrom, start, end));
        }
        if let Some((_, _, _, why)) = self.zoom_gaps.get(chrom).and_then(|gaps| {
            gaps.iter()
                .find(|&&(l, s, e, _)| l == level && s < end && start < e)
        }) {
            return Err(loftee_kent::Error::Format(
                self.dir.clone(),
                format!(
                    "zoom level {level} of {chrom}:{}-{end} is unreadable in the GERP file: {why}",
                    start + 1
                ),
            ));
        }
        let Some(levels) = self.zooms.get(chrom) else {
            return Ok(Vec::new());
        };
        let Some(list) = levels.get(level) else {
            return Err(loftee_kent::Error::Format(
                self.dir.clone(),
                format!("zoom level {level} of {chrom} was not cut into the pack"),
            ));
        };
        let mut i = list.partition_point(|z| z.end <= start);
        let mut out = Vec::new();
        while i < list.len() && list[i].start < end {
            let z = list[i];
            if z.start.max(start) < z.end.min(end) {
                out.push(z.into());
            }
            i += 1;
        }
        Ok(out)
    }
}

/// Merges 0-based half-open intervals per chromosome.
fn merge(mut v: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    v.sort_unstable();
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(v.len());
    for (s, e) in v {
        match out.last_mut() {
            Some(last) if s <= last.1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// The positions a transcript set can ask for, per canonical chromosome,
/// 0-based half-open: exons (GERP) and coding bases plus intron edges
/// (ancestor), of its protein-coding transcripts.
pub fn coverage(sets: &[&[(String, Transcript)]]) -> (Regions, Regions) {
    let mut gerp: BTreeMap<String, Vec<(u32, u32)>> = BTreeMap::new();
    let mut anc: BTreeMap<String, Vec<(u32, u32)>> = BTreeMap::new();
    for set in sets {
        for (_, t) in set.iter() {
            if t.biotype != "protein_coding" {
                continue;
            }
            let c = canonical(&t.chrom);
            for &(s, e) in &t.exons {
                gerp.entry(c.clone())
                    .or_default()
                    .push(((s - 1) as u32, e as u32));
                if let (Some(cs), Some(ce)) = (t.coding_region_start, t.coding_region_end) {
                    let (lo, hi) = (s.max(cs), e.min(ce));
                    if lo <= hi {
                        anc.entry(c.clone())
                            .or_default()
                            .push(((lo - 1) as u32, hi as u32));
                    }
                }
            }
            for &(s, e) in &t.introns {
                let a = anc.entry(c.clone()).or_default();
                a.push(((s - 1) as u32, (s + 1).min(e) as u32));
                a.push(((e - 1).max(s) as u32 - 1, e as u32));
            }
        }
    }
    let gerp = gerp.into_iter().map(|(c, v)| (c, merge(v))).collect();
    let anc = anc.into_iter().map(|(c, v)| (c, merge(v))).collect();
    (gerp, anc)
}

/// What `build` reads.
pub struct BuildInputs<'a> {
    /// The transcript models to store, by unversioned id.
    pub models: Vec<(String, Model)>,
    /// Positions to cover (from the models and any extra transcript sets).
    pub gerp_regions: BTreeMap<String, Vec<(u32, u32)>>,
    /// Ancestor positions to cover.
    pub ancestor_regions: BTreeMap<String, Vec<(u32, u32)>>,
    /// The GERP source.
    pub gerp: &'a (dyn GerpSourceFile + Sync),
    /// The ancestor FASTA.
    pub ancestor: &'a Fasta,
    /// The PhyloCSF table.
    pub phylocsf: &'a PhyloCsf,
    /// Manifest fields known to the caller.
    pub manifest: Manifest,
}

/// A GERP source a pack can be cut from: kent's summary inputs plus the list
/// of chromosomes with their sizes.
pub trait GerpSourceFile: SummarySource {
    /// Names and sizes of the chromosomes, in no particular order.
    fn chrom_list(&self) -> Vec<(String, u32)>;
}

impl GerpSourceFile for loftee_kent::BigWig {
    fn chrom_list(&self) -> Vec<(String, u32)> {
        let mut list: Vec<(String, u32)> = self
            .chrom_names()
            .filter_map(|n| self.chrom(n).map(|c| (n.to_string(), c.size)))
            .collect();
        // sorted, so that the same inputs give the same pack, byte for byte
        list.sort();
        list
    }
}

/// Cuts the GERP data down to `regions` (canonical chromosome names).
fn cut_gerp(
    src: &(dyn GerpSourceFile + Sync),
    regions: &BTreeMap<String, Vec<(u32, u32)>>,
    progress: &(dyn Fn(&str) + Sync),
) -> Result<GerpStored, Error> {
    use rayon::prelude::*;
    let chroms = src.chrom_list();
    let names = NameMap::new(chroms.iter().map(|(n, _)| n.as_str()));
    let n_levels = src.zoom_reductions().len();
    let mut out = GerpStored {
        chroms: chroms.clone(),
        zoom_reductions: src.zoom_reductions(),
        ..Default::default()
    };
    // Each chromosome in parallel; within one, regions in order.
    type Cut = (
        String,
        Vec<(u32, u32)>,
        RecordColumns,
        Vec<Vec<ZoomRec>>,
        Vec<(usize, u32, u32, String)>,
    );
    let per_chrom: Vec<Result<Option<Cut>, Error>> = regions
        .par_iter()
        .map(|(canon, regs)| {
            let Some(name) = names.get(canon) else {
                return Ok(None);
            };
            let size = src.chrom(name).map(|c| c.size).unwrap_or(0);
            let regs: Vec<(u32, u32)> = regs
                .iter()
                .map(|&(s, e)| (s.min(size), e.min(size)))
                .filter(|(s, e)| s < e)
                .collect();
            let mut cols = RecordColumns::default();
            let mut prev_end = 0u32;
            // kent reads a zoom level only for intervals at least twice its
            // reduction, and every query is inside one region: the levels no
            // region is long enough for are never read, so not cut.
            let longest = regs.iter().map(|&(s, e)| e - s).max().unwrap_or(0) as i32;
            let reachable = match loftee_kent::best_zoom(&src.zoom_reductions(), longest / 2) {
                Some(level) => level + 1,
                None => 0,
            }
            .min(n_levels);
            let mut zooms: Vec<Vec<ZoomRec>> = vec![Vec::new(); reachable];
            let mut gaps = Vec::new();
            for &(s, e) in &regs {
                for iv in src.intervals(name, s, e)? {
                    cols.gap.push(iv.start - prev_end.min(iv.start));
                    cols.len.push(iv.end - iv.start);
                    cols.val.push(iv.val as f32);
                    prev_end = iv.end;
                }
                for (level, list) in zooms.iter_mut().enumerate() {
                    let found = match src.zoom_records(level, name, s, e) {
                        Ok(found) => found,
                        Err(err) => {
                            gaps.push((level, s, e, err.to_string()));
                            continue;
                        }
                    };
                    for z in found {
                        let z = ZoomRec::from(z);
                        if !matches!(list.last(), Some(last) if last.start >= z.start) {
                            list.push(z);
                        }
                    }
                }
            }
            progress(name);
            Ok(Some((name.to_string(), regs, cols, zooms, gaps)))
        })
        .collect();
    for r in per_chrom {
        if let Some((name, regs, cols, zooms, gaps)) = r? {
            out.regions.insert(name.clone(), regs);
            out.records.insert(name.clone(), cols);
            out.zooms.insert(name.clone(), zooms);
            if !gaps.is_empty() {
                out.zoom_gaps.insert(name, gaps);
            }
        }
    }
    Ok(out)
}

/// Cuts the ancestral sequence down to `regions`.
fn cut_ancestor(
    fa: &Fasta,
    regions: &BTreeMap<String, Vec<(u32, u32)>>,
) -> Result<AncestorStored, Error> {
    let names = NameMap::new(fa.names().iter().map(String::as_str));
    let mut out = AncestorStored::default();
    for (canon, regs) in regions {
        let Some(name) = names.get(canon) else {
            continue;
        };
        let len = fa.entry(name).map(|e| e.length as u32).unwrap_or(0);
        let mut v = Vec::new();
        for &(s, e) in regs {
            let (s, e) = (s.min(len), e.min(len));
            if s >= e {
                continue;
            }
            let bases = fa.fetch(name, s as u64 + 1, e as u64)?.unwrap_or_default();
            v.push((s + 1, bases));
        }
        out.regions.insert(name.to_string(), v);
    }
    Ok(out)
}

fn write_part<T: Serialize>(dir: &Path, name: &str, value: &T) -> Result<Vec<u8>, Error> {
    let path = dir.join(name);
    let bytes = bincode::serialize(value).map_err(|e| Error::format(&path, e.to_string()))?;
    let file = std::fs::File::create(&path).map_err(|e| Error::io(&path, e))?;
    let mut enc = zstd::Encoder::new(file, 9).map_err(|e| Error::io(&path, e))?;
    enc.write_all(&bytes).map_err(|e| Error::io(&path, e))?;
    enc.finish().map_err(|e| Error::io(&path, e))?;
    Ok(bytes)
}

fn read_part<T: for<'de> Deserialize<'de>>(dir: &Path, name: &str) -> Result<(T, Vec<u8>), Error> {
    let path = dir.join(name);
    let file = std::fs::File::open(&path).map_err(|e| Error::io(&path, e))?;
    let mut bytes = Vec::new();
    zstd::Decoder::new(file)
        .map_err(|e| Error::io(&path, e))?
        .read_to_end(&mut bytes)
        .map_err(|e| Error::io(&path, e))?;
    let value = bincode::deserialize(&bytes).map_err(|e| Error::format(&path, e.to_string()))?;
    Ok((value, bytes))
}

fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// Builds a pack in `dir` (created if needed). `progress` is told each
/// chromosome as its GERP data is cut.
pub fn build(
    dir: &Path,
    inputs: BuildInputs,
    progress: &(dyn Fn(&str) + Sync),
) -> Result<Manifest, Error> {
    std::fs::create_dir_all(dir).map_err(|e| Error::io(dir, e))?;
    let gerp = cut_gerp(inputs.gerp, &inputs.gerp_regions, progress)?;
    let anc = cut_ancestor(inputs.ancestor, &inputs.ancestor_regions)?;
    let phylo_rows = inputs.phylocsf.all_rows();
    let mut manifest = inputs.manifest;
    manifest.format = FORMAT;
    manifest.transcripts = inputs.models.len();
    manifest.gerp_bases = gerp
        .regions
        .values()
        .flatten()
        .map(|&(s, e)| (e - s) as u64)
        .sum();
    manifest.ancestor_bases = anc
        .regions
        .values()
        .flatten()
        .map(|(_, b)| b.len() as u64)
        .sum();
    manifest.gerp_zoom_gaps = gerp
        .zoom_gaps
        .iter()
        .flat_map(|(chrom, gaps)| {
            gaps.iter()
                .map(move |(l, s, e, _)| format!("{chrom}:{}-{e} zoom level {l}", s + 1))
        })
        .collect();
    let models_bytes = write_part(dir, "models.bin.zst", &inputs.models)?;
    manifest.models_sha256 = sha256_hex(&models_bytes);
    write_part(dir, "gerp.bin.zst", &gerp)?;
    write_part(dir, "ancestor.bin.zst", &anc)?;
    write_part(dir, "phylocsf.bin.zst", &phylo_rows)?;
    let path = dir.join("manifest.json");
    let json =
        serde_json::to_string_pretty(&manifest).map_err(|e| Error::format(&path, e.to_string()))?;
    std::fs::write(&path, json + "\n").map_err(|e| Error::io(&path, e))?;
    Ok(manifest)
}

/// A pack, loaded: LOFTEE's data from the pack, the reference from its FASTA.
pub struct PackResources {
    /// What the pack says about itself.
    pub manifest: Manifest,
    gerp: GerpPack,
    gerp_names: NameMap,
    ancestor: HashMap<String, Vec<(u32, Vec<u8>)>>,
    ancestor_names: NameMap,
    phylocsf: PhyloCsf,
    reference: (Fasta, NameMap),
    dir: PathBuf,
}

impl PackResources {
    /// Opens a pack directory, with the reference FASTA. Returns the stored
    /// transcript models too.
    pub fn open(dir: &Path, reference: &Path) -> Result<(Self, Vec<(String, Model)>), Error> {
        let mpath = dir.join("manifest.json");
        let text = std::fs::read_to_string(&mpath).map_err(|e| Error::io(&mpath, e))?;
        let manifest: Manifest =
            serde_json::from_str(&text).map_err(|e| Error::format(&mpath, e.to_string()))?;
        if manifest.format != FORMAT {
            return Err(Error::format(
                &mpath,
                format!(
                    "pack format {} (this loftee reads {FORMAT}): rebuild it",
                    manifest.format
                ),
            ));
        }
        let ((models, gerp, anc, phylo), models_bytes) = std::thread::scope(|s| {
            let m = s.spawn(|| read_part::<Vec<(String, Model)>>(dir, "models.bin.zst"));
            let g = s.spawn(|| read_part::<GerpStored>(dir, "gerp.bin.zst"));
            let a = s.spawn(|| read_part::<AncestorStored>(dir, "ancestor.bin.zst"));
            let p = s.spawn(|| read_part::<Vec<(String, PhyloCsfRow)>>(dir, "phylocsf.bin.zst"));
            let (m, mb) = m.join().unwrap()?;
            let (g, _) = g.join().unwrap()?;
            let (a, _) = a.join().unwrap()?;
            let (p, _) = p.join().unwrap()?;
            Ok::<_, Error>(((m, g, a, p), mb))
        })?;
        if sha256_hex(&models_bytes) != manifest.models_sha256 {
            return Err(Error::format(
                &dir.join("models.bin.zst"),
                "the transcript models do not match the manifest's checksum",
            ));
        }
        let gerp = GerpPack::from_stored(dir, gerp);
        let gerp_names = NameMap::new(gerp.chroms.keys().map(String::as_str));
        let ancestor: HashMap<String, Vec<(u32, Vec<u8>)>> = anc.regions.into_iter().collect();
        let ancestor_names = NameMap::new(ancestor.keys().map(String::as_str));
        let fa = Fasta::open(reference)?;
        let names = NameMap::new(fa.names().iter().map(String::as_str));
        Ok((
            PackResources {
                manifest,
                gerp,
                gerp_names,
                ancestor,
                ancestor_names,
                phylocsf: PhyloCsf::from_rows(phylo),
                reference: (fa, names),
                dir: dir.to_path_buf(),
            },
            models,
        ))
    }

    /// Contig lengths of the pack's GERP data and of the reference.
    pub fn contig_lengths(&self) -> Vec<loftee_core::contig::Lengths> {
        let (fa, _) = &self.reference;
        vec![
            (
                "pack's GERP data".to_string(),
                self.gerp
                    .chroms
                    .iter()
                    .map(|(n, c)| (n.clone(), c.size as u64))
                    .collect(),
            ),
            (
                "reference FASTA".to_string(),
                fa.names()
                    .iter()
                    .filter_map(|n| fa.entry(n).map(|e| (n.clone(), e.length)))
                    .collect(),
            ),
        ]
    }
}

impl Resources for PackResources {
    fn has_gerp(&self) -> bool {
        true
    }

    fn has_conservation(&self) -> bool {
        true
    }

    fn has_ancestor(&self) -> bool {
        true
    }

    fn interval_gerp(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        let Some(name) = self.gerp_names.get(chrom) else {
            return Ok(0.0);
        };
        self.gerp
            .loftee_interval_gerp(name, a, b)
            .map_err(|e| ResourceError(e.to_string()))
    }

    fn interval_gerp_exact(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        let Some(name) = self.gerp_names.get(chrom) else {
            return Ok(0.0);
        };
        self.gerp
            .exact_interval_sum(name, a, b)
            .map_err(|e| ResourceError(e.to_string()))
    }

    fn phylocsf(
        &self,
        transcript: &str,
        exon_number: &str,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self
            .phylocsf
            .by_number(transcript, exon_number)
            .map(crate::scores))
    }

    fn phylocsf_by_coords(
        &self,
        transcript: &str,
        lo: i64,
        hi: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self
            .phylocsf
            .by_coords(transcript, lo, hi)
            .map(crate::scores))
    }

    fn phylocsf_by_region(
        &self,
        chrom: &str,
        lo: i64,
        hi: i64,
        strand: i8,
        frame: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self
            .phylocsf
            .by_region(chrom, lo, hi, strand, frame)
            .map(|(a, m)| PhyloCsfScores {
                corresponding_orf_score: a,
                max_score: m,
                span: (lo, hi),
            }))
    }

    fn ancestral(&self, chrom: &str, start: i64, end: i64) -> Result<String, ResourceError> {
        let Some(name) = self.ancestor_names.get(chrom) else {
            return Ok(String::new());
        };
        if start < 1 || end < start {
            return Ok(String::new());
        }
        let regions = &self.ancestor[name];
        let i = regions.partition_point(|(s, b)| (*s as i64) + (b.len() as i64) - 1 < start);
        match regions.get(i) {
            Some((s, bases)) if (*s as i64) <= start && end < (*s as i64) + bases.len() as i64 => {
                let from = (start - *s as i64) as usize;
                let to = (end - *s as i64) as usize + 1;
                Ok(String::from_utf8_lossy(&bases[from..to]).into_owned())
            }
            _ => Err(ResourceError(format!(
                "{}: the ancestral base at {chrom}:{start}-{end} is not in the pack: it was built for another transcript set",
                self.dir.display()
            ))),
        }
    }

    fn reference(&self, chrom: &str, start: i64, end: i64) -> Result<String, ResourceError> {
        let (fa, names) = &self.reference;
        let name = names
            .get(chrom)
            .ok_or_else(|| ResourceError(format!("contig {chrom} not in the reference FASTA")))?;
        if end < start {
            return Ok(String::new());
        }
        let seq = fa
            .fetch(name, start.max(1) as u64, end.max(1) as u64)
            .map_err(|e| ResourceError(e.to_string()))?
            .unwrap_or_default();
        Ok(String::from_utf8_lossy(&seq).into_owned())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merging() {
        assert_eq!(
            merge(vec![(5, 8), (0, 3), (2, 4), (8, 9)]),
            vec![(0, 4), (5, 9)]
        );
    }

    #[test]
    fn coverage_of_a_transcript() {
        let t = Transcript {
            stable_id: "T".into(),
            chrom: "chr1".into(),
            strand: 1,
            biotype: "protein_coding".into(),
            coding_region_start: Some(15),
            coding_region_end: Some(45),
            exons: vec![(11, 20), (31, 50)],
            introns: vec![(21, 30)],
            ..Default::default()
        };
        let set = vec![("T".to_string(), t)];
        let (gerp, anc) = coverage(&[&set]);
        assert_eq!(gerp["1"], vec![(10, 20), (30, 50)]);
        // CDS 15-20 and 31-45, intron edges 21-22 and 29-30 (1-based)
        assert_eq!(anc["1"], vec![(14, 22), (28, 45)]);
    }
}
