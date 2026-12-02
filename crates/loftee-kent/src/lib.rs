//! A faithful port of the kent bigWig summary path that upstream LOFTEE reaches
//! through `Bio::DB::BigWig`, so that `GERP_DIST` comes out bit for bit the same.
//!
//! Derived from the UCSC kent source, `src/lib`, Copyright (C) 2012-2014 The
//! Regents of the University of California, MIT License (see NOTICE).
//!
//! Ported from kent `v335_base` (the version the `ensembl-vep:release_115.0`
//! image builds `Bio::DB::BigWig` against): `bbiRead.c`
//! (`bbiSummaryArrayExtended`, `bbiBestZoom`, `bbiSummarySlice`,
//! `normalizeCount`), `bwgQuery.c` (`bigWigIntervalQuery`), `cirTree.c`
//! (`rFindOverlappingBlocks`) and `bPlusTree.c`. The floating-point steps are
//! kept in kent's order, since the sums are not associative.
//!
//! [`BigWig::loftee_interval_gerp`] adds the Perl layer on top
//! (`gerp_dist.pl:70-79` and `Bio::DB::BigWig::get_seq_stream`): clipping to
//! the chromosome, swapping a reversed interval, and `length × binMean`.
//! See `docs/RESOURCES.md`, section GERP, and `oracle/gerp/README.md`.

use std::collections::HashMap;
use std::fmt;
use std::fs::File;
use std::io::{self, Read};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use flate2::read::ZlibDecoder;

const BIGWIG_SIG: u32 = 0x888F_FC26;
const BPT_SIG: u32 = 0x78CA_8C91;
const CIR_TREE_SIG: u32 = 0x2468_ACE0;

/// Bytes at any offset: a local file, or a remote one read by HTTP range
/// requests (`loftee pack --download`).
pub trait RandomAccess: Send + Sync + fmt::Debug {
    /// Fills `buf` from `offset`.
    fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> io::Result<()>;
    /// What to call it in messages (a path or a URL).
    fn name(&self) -> String;
    /// Bytes read so far.
    fn bytes_read(&self) -> u64;
    /// Distinct 1 MiB pages read so far (what a remote read must fetch at least).
    fn pages_touched(&self) -> u64 {
        0
    }
}

/// A local file as a [`RandomAccess`] (positioned reads, so threads share it).
#[derive(Debug)]
pub struct FileSource {
    file: File,
    path: PathBuf,
    read: std::sync::atomic::AtomicU64,
    pages: std::sync::Mutex<std::collections::HashSet<u64>>,
}

impl FileSource {
    /// Opens a file.
    pub fn open(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        Ok(FileSource {
            file: File::open(&path)?,
            path,
            read: Default::default(),
            pages: Default::default(),
        })
    }
}

impl RandomAccess for FileSource {
    fn read_exact_at(&self, buf: &mut [u8], offset: u64) -> io::Result<()> {
        FileExt::read_exact_at(&self.file, buf, offset)?;
        self.read
            .fetch_add(buf.len() as u64, std::sync::atomic::Ordering::Relaxed);
        if !buf.is_empty() {
            let mut pages = self.pages.lock().unwrap();
            for page in (offset >> 20)..=((offset + buf.len() as u64 - 1) >> 20) {
                pages.insert(page);
            }
        }
        Ok(())
    }

    fn pages_touched(&self) -> u64 {
        self.pages.lock().unwrap().len() as u64
    }

    fn name(&self) -> String {
        self.path.display().to_string()
    }

    fn bytes_read(&self) -> u64 {
        self.read.load(std::sync::atomic::Ordering::Relaxed)
    }
}

/// An error opening or reading a bigWig file.
#[derive(Debug)]
pub enum Error {
    /// The file could not be read.
    Io(PathBuf, io::Error),
    /// The file is not a bigWig, or is damaged.
    Format(PathBuf, String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(path, e) => write!(f, "{}: {e}", path.display()),
            Error::Format(path, what) => write!(f, "{}: {what}", path.display()),
        }
    }
}

impl std::error::Error for Error {}

/// One element of a kent summary (`struct bbiSummaryElement`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SummaryElement {
    /// Number of bases with data, rounded up (`normalizeCount`).
    pub valid_count: u32,
    /// Lowest value.
    pub min_val: f64,
    /// Highest value.
    pub max_val: f64,
    /// Sum of the values, scaled to `valid_count` bases.
    pub sum_data: f64,
    /// Sum of the squared values, scaled likewise.
    pub sum_squares: f64,
}

impl SummaryElement {
    /// `binMean` of `Bio::DB::BigWig`: `None` when there is no data.
    pub fn mean(&self) -> Option<f64> {
        (self.valid_count != 0).then(|| self.sum_data / self.valid_count as f64)
    }
}

/// One full-resolution record clipped to the query (`struct bbiInterval`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// 0-based start.
    pub start: u32,
    /// End, exclusive.
    pub end: u32,
    /// The value, a `float` on disk widened to `double`.
    pub val: f64,
}

/// One zoom-level record (`struct bbiSummary`); values stay `f32` as in kent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZoomRecord {
    /// 0-based start.
    pub start: u32,
    /// End, exclusive.
    pub end: u32,
    /// Bases with data.
    pub valid_count: u32,
    /// Lowest value.
    pub min_val: f32,
    /// Highest value.
    pub max_val: f32,
    /// Sum of the values.
    pub sum_data: f32,
    /// Sum of the squared values.
    pub sum_squares: f32,
}

#[derive(Debug, Clone, Copy)]
struct ZoomLevel {
    reduction: u32,
    index_offset: u64,
}

/// A chromosome of the file: its id in the index and its size.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Chrom {
    /// Id used in the R-trees.
    pub id: u32,
    /// Length in bases.
    pub size: u32,
}

/// What kent's summary path reads, from a bigWig file or from a pack cut out
/// of one. The summary arithmetic is in the default methods, so every source
/// gives bit-identical values from the same records.
pub trait SummarySource {
    /// A chromosome, by its exact name in the source.
    fn chrom(&self, name: &str) -> Option<Chrom>;

    /// The zoom levels' reductions, in file order.
    fn zoom_reductions(&self) -> Vec<u32>;

    /// `bigWigIntervalQuery`: full-resolution records overlapping
    /// `[start, end)`, clipped to it, in file order.
    fn intervals(&self, chrom: &str, start: u32, end: u32) -> Result<Vec<Interval>, Error>;

    /// `bbiSummariesInRegion`: the records of zoom level `level` (its index
    /// in `zoom_reductions`) overlapping `[start, end)`, whole, in file order.
    fn zoom_records(
        &self,
        level: usize,
        chrom: &str,
        start: u32,
        end: u32,
    ) -> Result<Vec<ZoomRecord>, Error>;

    /// LOFTEE's `get_interval_gerp(chrom, a, b)` (`gerp_dist.pl:70-79`): the
    /// sum over the 1-based closed interval between `a` and `b`, as
    /// `length × mean` of one kent summary.
    ///
    /// Reproduces `Bio::DB::BigWig::get_seq_stream`: a start of 0 counts as 1,
    /// both ends are clipped to the chromosome, a reversed interval is swapped
    /// (`Bio::SeqFeature::Lite`), an unknown chromosome or a region without
    /// data gives 0.
    fn loftee_interval_gerp(&self, chrom: &str, a: i64, b: i64) -> Result<f64, Error> {
        let Some(c) = self.chrom(chrom) else {
            return Ok(0.0);
        };
        let size = c.size as i64;
        let mut start = if a == 0 { 1 } else { a };
        let mut end = if b == 0 { size } else { b };
        if start < 1 {
            start = 1;
        }
        if end > size {
            end = size;
        }
        if start == 0 || end == 0 {
            return Ok(0.0);
        }
        if start > end {
            std::mem::swap(&mut start, &mut end);
        }
        let length = end - start + 1;
        let Some(summary) = self.summary(chrom, (start - 1) as u32, end as u32)? else {
            return Ok(0.0);
        };
        let total = 0.0;
        Ok(match summary.mean() {
            Some(mean) => total + length as f64 * mean,
            None => total,
        })
    }

    /// The exact sum over the 1-based closed interval between `a` and `b`
    /// (swapped if reversed), base by base from the full-resolution records,
    /// bases without data counting 0. What `loftee_interval_gerp`
    /// approximates from 80 bp up.
    fn exact_interval_sum(&self, chrom: &str, a: i64, b: i64) -> Result<f64, Error> {
        let Some(c) = self.chrom(chrom) else {
            return Ok(0.0);
        };
        let (lo, hi) = (a.min(b).max(1), a.max(b).min(c.size as i64));
        if lo > hi {
            return Ok(0.0);
        }
        let mut sum = 0.0;
        for iv in self.intervals(chrom, (lo - 1) as u32, hi as u32)? {
            sum += iv.val * (iv.end - iv.start) as f64;
        }
        Ok(sum)
    }

    /// `bigWigSummaryArrayExtended` with one summary element over the
    /// 0-based half-open `[start, end)`. `None` when kent returns FALSE
    /// (no data, unknown chromosome, empty range).
    fn summary(&self, chrom: &str, start: u32, end: u32) -> Result<Option<SummaryElement>, Error> {
        if start >= end {
            return Ok(None);
        }
        let base_size = end - start;
        let full_reduction = base_size as i32; // summarySize = 1
        let zoom_level = (full_reduction / 2).max(0);
        match best_zoom(&self.zoom_reductions(), zoom_level) {
            Some(level) => self.summary_from_zoom(level, chrom, start, end),
            None => self.summary_from_full(chrom, start, end),
        }
    }

    /// `bbiSummaryArrayFromZoom` + `bbiSummarySlice` for one element.
    fn summary_from_zoom(
        &self,
        level: usize,
        chrom: &str,
        start: u32,
        end: u32,
    ) -> Result<Option<SummaryElement>, Error> {
        if self.chrom(chrom).is_none() {
            return Ok(None);
        }
        let records = self.zoom_records(level, chrom, start, end)?;
        if records.is_empty() {
            return Ok(None);
        }
        let (base_start, base_end) = (start, end);
        let mut i = 0;
        while i < records.len() && records[i].end <= base_start {
            i += 1;
        }
        let list = &records[i..];
        let Some(first) = list.first() else {
            return Ok(None);
        };
        let mut min_val = first.min_val as f64;
        let mut max_val = first.max_val as f64;
        let (mut sum_data, mut sum_squares, mut count_factor) = (0.0f64, 0.0f64, 0.0f64);
        for sum in list {
            if sum.start >= base_end {
                break;
            }
            let overlap = range_intersection(base_start, base_end, sum.start, sum.end);
            if overlap > 0 {
                let overlap_factor = overlap as f64 / (sum.end - sum.start) as f64;
                count_factor += sum.valid_count as f64 * overlap_factor;
                sum_data += sum.sum_data as f64 * overlap_factor;
                sum_squares += sum.sum_squares as f64 * overlap_factor;
                if max_val < sum.max_val as f64 {
                    max_val = sum.max_val as f64;
                }
                if min_val > sum.min_val as f64 {
                    min_val = sum.min_val as f64;
                }
            }
        }
        if count_factor > 0.0 {
            Ok(Some(normalize_count(
                count_factor,
                min_val,
                max_val,
                sum_data,
                sum_squares,
            )))
        } else {
            Ok(None)
        }
    }

    /// `bbiSummaryArrayFromFull` + `bbiIntervalSlice` for one element.
    fn summary_from_full(
        &self,
        chrom: &str,
        start: u32,
        end: u32,
    ) -> Result<Option<SummaryElement>, Error> {
        let intervals = self.intervals(chrom, start, end)?;
        if intervals.is_empty() {
            return Ok(None);
        }
        let base_start = start;
        let mut end1 = end;
        if end1 == base_start {
            end1 = base_start + 1;
        }
        let mut i = 0;
        while i < intervals.len() && intervals[i].end <= base_start {
            i += 1;
        }
        let list = &intervals[i..];
        let Some(first) = list.first() else {
            // kent's bbiIntervalSlice gets a NULL list: validCount 0, FALSE.
            return Ok(None);
        };
        let mut min_val = first.val;
        let mut max_val = first.val;
        let (mut sum_data, mut sum_squares, mut count_factor) = (0.0f64, 0.0f64, 0.0f64);
        for interval in list {
            if interval.start >= end1 {
                break;
            }
            let overlap = range_intersection(base_start, end1, interval.start, interval.end);
            if overlap > 0 {
                let interval_size = (interval.end - interval.start) as i32;
                let overlap_factor = overlap as f64 / interval_size as f64;
                let interval_weight = interval_size as f64 * overlap_factor;
                count_factor += interval_weight;
                sum_data += interval.val * interval_weight;
                sum_squares += interval.val * interval.val * interval_weight;
                if max_val < interval.val {
                    max_val = interval.val;
                }
                if min_val > interval.val {
                    min_val = interval.val;
                }
            }
        }
        let el = normalize_count(count_factor, min_val, max_val, sum_data, sum_squares);
        Ok((el.valid_count != 0).then_some(el))
    }
}

/// `bbiBestZoom`: the index of the closest zoom level whose reduction is at
/// most `desired`, or none when `desired <= 1`.
pub fn best_zoom(reductions: &[u32], desired: i32) -> Option<usize> {
    if desired <= 1 {
        return None;
    }
    let mut closest_diff = i32::MAX;
    let mut closest = None;
    for (i, &reduction) in reductions.iter().enumerate() {
        let diff = desired.wrapping_sub(reduction as i32);
        if diff >= 0 && diff < closest_diff {
            closest_diff = diff;
            closest = Some(i);
        }
    }
    closest
}

/// An open bigWig file.
#[derive(Debug)]
pub struct BigWig {
    path: PathBuf,
    file: Box<dyn RandomAccess>,
    swapped: bool,
    uncompress_buf_size: u32,
    unzoomed_index_offset: u64,
    /// Zoom levels in file order (kent keeps them in a list in that order).
    zooms: Vec<ZoomLevel>,
    chroms: HashMap<String, Chrom>,
    /// Decompressed data blocks by file offset (cleared when full).
    blocks: Mutex<HashMap<u64, Arc<Vec<u8>>>>,
}

/// Blocks kept in memory before the cache is cleared (~4 KB to ~100 KB each).
const BLOCK_CACHE: usize = 8192;

impl BigWig {
    /// Opens a bigWig file and reads its header, zoom levels and chromosomes.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref().to_path_buf();
        let file = FileSource::open(&path).map_err(|e| Error::Io(path.clone(), e))?;
        Self::open_source(Box::new(file))
    }

    /// Opens a bigWig from any [`RandomAccess`] source.
    pub fn open_source(file: Box<dyn RandomAccess>) -> Result<Self, Error> {
        let path = PathBuf::from(file.name());
        let mut bw = BigWig {
            path,
            file,
            swapped: false,
            uncompress_buf_size: 0,
            unzoomed_index_offset: 0,
            zooms: Vec::new(),
            chroms: HashMap::new(),
            blocks: Mutex::new(HashMap::new()),
        };
        let header = bw.read_at(0, 64)?;
        let magic = u32::from_le_bytes(header[0..4].try_into().unwrap());
        if magic == BIGWIG_SIG {
            bw.swapped = false;
        } else if magic.swap_bytes() == BIGWIG_SIG {
            bw.swapped = true;
        } else {
            return Err(bw.format("not a bigWig file"));
        }
        let mut r = Reader::new(&header, bw.swapped);
        r.u32(); // magic
        let _version = r.u16();
        let zoom_levels = r.u16();
        let chrom_tree_offset = r.u64();
        let _unzoomed_data_offset = r.u64();
        bw.unzoomed_index_offset = r.u64();
        let _field_count = r.u16();
        let _defined_field_count = r.u16();
        let _auto_sql_offset = r.u64();
        let _total_summary_offset = r.u64();
        bw.uncompress_buf_size = r.u32();

        let zoom_bytes = bw.read_at(64, 24 * zoom_levels as usize)?;
        let mut r = Reader::new(&zoom_bytes, bw.swapped);
        for _ in 0..zoom_levels {
            let reduction = r.u32();
            r.u32(); // reserved
            let _data_offset = r.u64();
            let index_offset = r.u64();
            bw.zooms.push(ZoomLevel {
                reduction,
                index_offset,
            });
        }
        bw.read_chrom_tree(chrom_tree_offset)?;
        Ok(bw)
    }

    /// The file's chromosome, by its exact name in the file.
    pub fn chrom(&self, name: &str) -> Option<Chrom> {
        self.chroms.get(name).copied()
    }

    /// The chromosome names of the file.
    pub fn chrom_names(&self) -> impl Iterator<Item = &str> {
        self.chroms.keys().map(String::as_str)
    }

    /// Bytes read from the source so far.
    pub fn bytes_read(&self) -> u64 {
        self.file.bytes_read()
    }

    /// Distinct 1 MiB pages of the source read so far.
    pub fn pages_touched(&self) -> u64 {
        self.file.pages_touched()
    }

    /// The zoom levels' reductions, in file order.
    pub fn zoom_reductions(&self) -> Vec<u32> {
        self.zooms.iter().map(|z| z.reduction).collect()
    }

    /// `bigWigIntervalQuery`: full-resolution records overlapping
    /// `[start, end)`, clipped to it, in file order.
    pub fn intervals(&self, chrom: &str, start: u32, end: u32) -> Result<Vec<Interval>, Error> {
        let Some(c) = self.chrom(chrom) else {
            return Ok(Vec::new());
        };
        let blocks = self.overlapping_blocks(self.unzoomed_index_offset, c.id, start, end)?;
        let mut out = Vec::new();
        for (offset, size) in blocks {
            let data = self.block(offset, size)?;
            let mut r = Reader::new(&data, self.swapped);
            let _chrom_id = r.u32();
            let head_start = r.u32();
            let _head_end = r.u32();
            let item_step = r.u32();
            let item_span = r.u32();
            let kind = r.u8();
            r.u8(); // reserved
            let item_count = r.u16();
            let mut push = |s: u32, e: u32, val: f32| {
                let s = s.max(start);
                let e = e.min(end);
                if s < e {
                    out.push(Interval {
                        start: s,
                        end: e,
                        val: val as f64,
                    });
                }
            };
            match kind {
                1 => {
                    for _ in 0..item_count {
                        let s = r.u32();
                        let e = r.u32();
                        let val = r.f32();
                        push(s, e, val);
                    }
                }
                2 => {
                    for _ in 0..item_count {
                        let s = r.u32();
                        let val = r.f32();
                        push(s, s.wrapping_add(item_span), val);
                    }
                }
                3 => {
                    let mut s = head_start;
                    let mut e = s.wrapping_add(item_span);
                    for _ in 0..item_count {
                        let val = r.f32();
                        push(s, e, val);
                        s = s.wrapping_add(item_step);
                        e = e.wrapping_add(item_step);
                    }
                }
                other => return Err(self.format(&format!("unknown section type {other}"))),
            }
            if r.pos != data.len() {
                return Err(self.format("section shorter than its block"));
            }
        }
        Ok(out)
    }

    /// `bbiSummariesInRegion`: zoom records of one chromosome overlapping
    /// `[start, end)`, in file order.
    fn zoom_records_of(
        &self,
        zoom: ZoomLevel,
        chrom_id: u32,
        start: u32,
        end: u32,
    ) -> Result<Vec<ZoomRecord>, Error> {
        let blocks = self.overlapping_blocks(zoom.index_offset, chrom_id, start, end)?;
        let mut out = Vec::new();
        for (offset, size) in blocks {
            let data = self.block(offset, size)?;
            if data.len() % 32 != 0 {
                return Err(self.format("zoom block size not a multiple of 32"));
            }
            let mut r = Reader::new(&data, self.swapped);
            for _ in 0..data.len() / 32 {
                let rec_chrom = r.u32();
                let rec = ZoomRecord {
                    start: r.u32(),
                    end: r.u32(),
                    valid_count: r.u32(),
                    min_val: r.f32(),
                    max_val: r.f32(),
                    sum_data: r.f32(),
                    sum_squares: r.f32(),
                };
                if rec_chrom == chrom_id && rec.start.max(start) < rec.end.min(end) {
                    out.push(rec);
                }
            }
        }
        Ok(out)
    }

    /// `cirTreeFindOverlappingBlocks`: data blocks, in tree order.
    fn overlapping_blocks(
        &self,
        index_offset: u64,
        chrom_id: u32,
        start: u32,
        end: u32,
    ) -> Result<Vec<(u64, u64)>, Error> {
        let header = self.read_at(index_offset, 48)?;
        let mut r = Reader::new(&header, self.swapped);
        if r.u32() != CIR_TREE_SIG {
            return Err(self.format("bad R-tree signature"));
        }
        let mut out = Vec::new();
        self.find_blocks(index_offset + 48, chrom_id, start, end, &mut out)?;
        Ok(out)
    }

    fn find_blocks(
        &self,
        offset: u64,
        chrom_id: u32,
        start: u32,
        end: u32,
        out: &mut Vec<(u64, u64)>,
    ) -> Result<(), Error> {
        let head = self.read_at(offset, 4)?;
        let mut r = Reader::new(&head, self.swapped);
        let is_leaf = r.u8();
        r.u8();
        let count = r.u16() as usize;
        if is_leaf != 0 {
            let body = self.read_at(offset + 4, 32 * count)?;
            let mut r = Reader::new(&body, self.swapped);
            for _ in 0..count {
                let (sc, sb, ec, eb) = (r.u32(), r.u32(), r.u32(), r.u32());
                let block_offset = r.u64();
                let size = r.u64();
                if cir_tree_overlaps(chrom_id, start, end, sc, sb, ec, eb) {
                    out.push((block_offset, size));
                }
            }
        } else {
            let body = self.read_at(offset + 4, 24 * count)?;
            let mut r = Reader::new(&body, self.swapped);
            let mut children = Vec::with_capacity(count);
            for _ in 0..count {
                let (sc, sb, ec, eb) = (r.u32(), r.u32(), r.u32(), r.u32());
                let child = r.u64();
                children.push((sc, sb, ec, eb, child));
            }
            for (sc, sb, ec, eb, child) in children {
                if cir_tree_overlaps(chrom_id, start, end, sc, sb, ec, eb) {
                    self.find_blocks(child, chrom_id, start, end, out)?;
                }
            }
        }
        Ok(())
    }

    /// Reads the chromosome B+ tree into the name map.
    fn read_chrom_tree(&mut self, offset: u64) -> Result<(), Error> {
        let header = self.read_at(offset, 32)?;
        let mut r = Reader::new(&header, self.swapped);
        if r.u32() != BPT_SIG {
            return Err(self.format("bad chromosome tree signature"));
        }
        let _block_size = r.u32();
        let key_size = r.u32() as usize;
        let val_size = r.u32() as usize;
        if val_size != 8 {
            return Err(self.format("chromosome tree values are not 8 bytes"));
        }
        let mut stack = vec![offset + 32];
        while let Some(node) = stack.pop() {
            let head = self.read_at(node, 4)?;
            let mut r = Reader::new(&head, self.swapped);
            let is_leaf = r.u8();
            r.u8();
            let count = r.u16() as usize;
            let item = key_size + if is_leaf != 0 { val_size } else { 8 };
            let body = self.read_at(node + 4, item * count)?;
            let mut r = Reader::new(&body, self.swapped);
            for _ in 0..count {
                let key = r.bytes(key_size);
                if is_leaf != 0 {
                    let name_len = key.iter().position(|&b| b == 0).unwrap_or(key.len());
                    let name = String::from_utf8_lossy(&key[..name_len]).into_owned();
                    let id = r.u32();
                    let size = r.u32();
                    self.chroms.insert(name, Chrom { id, size });
                } else {
                    stack.push(r.u64());
                }
            }
        }
        Ok(())
    }

    /// A data block, uncompressed if the file is compressed.
    fn block(&self, offset: u64, size: u64) -> Result<Arc<Vec<u8>>, Error> {
        if let Some(b) = self.blocks.lock().unwrap().get(&offset) {
            return Ok(Arc::clone(b));
        }
        let raw = self.read_at(offset, size as usize)?;
        let data = if self.uncompress_buf_size == 0 {
            raw
        } else {
            let mut out = Vec::with_capacity(self.uncompress_buf_size as usize);
            ZlibDecoder::new(&raw[..])
                .read_to_end(&mut out)
                .map_err(|e| Error::Io(self.path.clone(), e))?;
            out
        };
        let data = Arc::new(data);
        let mut cache = self.blocks.lock().unwrap();
        if cache.len() >= BLOCK_CACHE {
            cache.clear();
        }
        cache.insert(offset, Arc::clone(&data));
        Ok(data)
    }

    fn read_at(&self, offset: u64, len: usize) -> Result<Vec<u8>, Error> {
        // A damaged index can give any size: refuse rather than allocate it.
        if len > 1 << 30 {
            return Err(self.format(&format!("a read of {len} bytes at {offset}")));
        }
        let mut buf = vec![0u8; len];
        self.file
            .read_exact_at(&mut buf, offset)
            .map_err(|e| Error::Io(self.path.clone(), e))?;
        Ok(buf)
    }

    fn format(&self, what: &str) -> Error {
        Error::Format(self.path.clone(), what.to_string())
    }
}

impl SummarySource for BigWig {
    fn chrom(&self, name: &str) -> Option<Chrom> {
        BigWig::chrom(self, name)
    }

    fn zoom_reductions(&self) -> Vec<u32> {
        BigWig::zoom_reductions(self)
    }

    fn intervals(&self, chrom: &str, start: u32, end: u32) -> Result<Vec<Interval>, Error> {
        BigWig::intervals(self, chrom, start, end)
    }

    fn zoom_records(
        &self,
        level: usize,
        chrom: &str,
        start: u32,
        end: u32,
    ) -> Result<Vec<ZoomRecord>, Error> {
        let (Some(zoom), Some(c)) = (self.zooms.get(level).copied(), BigWig::chrom(self, chrom))
        else {
            return Ok(Vec::new());
        };
        self.zoom_records_of(zoom, c.id, start, end)
    }
}

/// `normalizeCount`: rounds the weighted count up and scales the sums.
fn normalize_count(
    count_factor: f64,
    min_val: f64,
    max_val: f64,
    sum_data: f64,
    sum_squares: f64,
) -> SummaryElement {
    let valid_count = count_factor.ceil() as u32;
    let norm_factor = valid_count as f64 / count_factor;
    SummaryElement {
        valid_count,
        min_val,
        max_val,
        sum_data: sum_data * norm_factor,
        sum_squares: sum_squares * norm_factor,
    }
}

/// kent `rangeIntersection`: overlap of two half-open ranges, negative if none.
fn range_intersection(start1: u32, end1: u32, start2: u32, end2: u32) -> i64 {
    let s = start1.max(start2) as i64;
    let e = end1.min(end2) as i64;
    e - s
}

/// kent `cmpTwoBits32`: positive when (a_hi, a_lo) < (b_hi, b_lo).
fn cmp_two_bits32(a_hi: u32, a_lo: u32, b_hi: u32, b_lo: u32) -> i32 {
    match (a_hi, a_lo).cmp(&(b_hi, b_lo)) {
        std::cmp::Ordering::Less => 1,
        std::cmp::Ordering::Greater => -1,
        std::cmp::Ordering::Equal => 0,
    }
}

/// kent `cirTreeOverlaps`.
fn cir_tree_overlaps(
    q_chrom: u32,
    q_start: u32,
    q_end: u32,
    r_start_chrom: u32,
    r_start_base: u32,
    r_end_chrom: u32,
    r_end_base: u32,
) -> bool {
    cmp_two_bits32(q_chrom, q_start, r_end_chrom, r_end_base) > 0
        && cmp_two_bits32(q_chrom, q_end, r_start_chrom, r_start_base) < 0
}

/// Reads little- or big-endian fields from a byte slice.
struct Reader<'a> {
    data: &'a [u8],
    pos: usize,
    swapped: bool,
}

impl<'a> Reader<'a> {
    fn new(data: &'a [u8], swapped: bool) -> Self {
        Reader {
            data,
            pos: 0,
            swapped,
        }
    }

    fn take<const N: usize>(&mut self) -> [u8; N] {
        let mut b: [u8; N] = self.data[self.pos..self.pos + N].try_into().unwrap();
        self.pos += N;
        if self.swapped {
            b.reverse();
        }
        b
    }

    fn bytes(&mut self, n: usize) -> &'a [u8] {
        let b = &self.data[self.pos..self.pos + n];
        self.pos += n;
        b
    }

    fn u8(&mut self) -> u8 {
        self.take::<1>()[0]
    }

    fn u16(&mut self) -> u16 {
        u16::from_le_bytes(self.take())
    }

    fn u32(&mut self) -> u32 {
        u32::from_le_bytes(self.take())
    }

    fn u64(&mut self) -> u64 {
        u64::from_le_bytes(self.take())
    }

    fn f32(&mut self) -> f32 {
        f32::from_le_bytes(self.take())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn with_zooms(reductions: &[u32]) -> BigWig {
        BigWig {
            path: PathBuf::new(),
            file: Box::new(FileSource::open("/dev/null").unwrap()),
            swapped: false,
            uncompress_buf_size: 0,
            unzoomed_index_offset: 0,
            zooms: reductions
                .iter()
                .map(|&reduction| ZoomLevel {
                    reduction,
                    index_offset: 0,
                })
                .collect(),
            chroms: HashMap::new(),
            blocks: Mutex::new(HashMap::new()),
        }
    }

    #[test]
    fn best_zoom_follows_kent() {
        let r = [40, 160, 640];
        assert!(best_zoom(&r, 1).is_none());
        assert!(best_zoom(&r, 39).is_none());
        assert_eq!(best_zoom(&r, 40), Some(0));
        assert_eq!(best_zoom(&r, 159), Some(0));
        assert_eq!(best_zoom(&r, 160), Some(1));
        assert_eq!(best_zoom(&r, 100_000), Some(2));
        let bw = with_zooms(&r);
        assert_eq!(bw.zoom_reductions(), r.to_vec());
    }

    #[test]
    fn normalize_count_rounds_up() {
        let el = normalize_count(2.5, -1.0, 1.0, 5.0, 10.0);
        assert_eq!(el.valid_count, 3);
        assert_eq!(el.sum_data, 5.0 * (3.0 / 2.5));
    }

    #[test]
    fn r_tree_overlap_is_half_open() {
        // query chrom 1 [10, 20) against a block covering 1:20-1:30
        assert!(!cir_tree_overlaps(1, 10, 20, 1, 20, 1, 30));
        assert!(cir_tree_overlaps(1, 10, 21, 1, 20, 1, 30));
        assert!(!cir_tree_overlaps(1, 30, 40, 1, 20, 1, 30));
        assert!(!cir_tree_overlaps(2, 0, 100, 1, 20, 1, 30));
    }
}
