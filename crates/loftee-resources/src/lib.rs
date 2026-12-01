//! Readers for LOFTEE's data files, behind the `loftee_core::Resources` trait:
//! the GERP bigWig (through `loftee-kent`), the PhyloCSF SQLite table, the
//! bgzip ancestor FASTA and the reference FASTA. See `docs/RESOURCES.md`.
//!
//! Every file is looked up under its own contig names: a query for `21`
//! finds `chr21` and the reverse ([`loftee_core::contig::canonical`]).
//!
//! Roadmap phase 2 (original files); phase 4 adds the packs.

pub mod fasta;
pub mod http;
pub mod pack;
pub mod phylocsf;

use std::collections::HashMap;
use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use loftee_core::contig::canonical;
use loftee_core::{PhyloCsfScores, ResourceError, Resources};
use loftee_kent::{BigWig, SummarySource};

pub use fasta::Fasta;
pub use phylocsf::PhyloCsf;

/// An error reading a resource file.
#[derive(Debug)]
pub enum Error {
    /// The file could not be opened or read.
    Io(PathBuf, std::io::Error),
    /// The file is not in the expected format.
    Format(PathBuf, String),
    /// The bigWig reader failed.
    BigWig(loftee_kent::Error),
}

impl Error {
    fn io(path: &Path, e: std::io::Error) -> Self {
        Error::Io(path.to_path_buf(), e)
    }

    fn format(path: &Path, what: impl Into<String>) -> Self {
        Error::Format(path.to_path_buf(), what.into())
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(path, e) => write!(f, "{}: {e}", path.display()),
            Error::Format(path, what) => write!(f, "{}: {what}", path.display()),
            Error::BigWig(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for Error {}

impl From<loftee_kent::Error> for Error {
    fn from(e: loftee_kent::Error) -> Self {
        Error::BigWig(e)
    }
}

/// Paths of the original resource files.
#[derive(Debug, Clone, Default)]
pub struct ResourcePaths {
    /// GERP bigWig (`gerp_conservation_scores.homo_sapiens.GRCh38.bw`).
    pub gerp_bigwig: Option<PathBuf>,
    /// PhyloCSF SQLite (`loftee.sql`).
    pub conservation: Option<PathBuf>,
    /// Ancestor FASTA (`human_ancestor.fa.gz`, with `.fai` and `.gzi`).
    pub human_ancestor: Option<PathBuf>,
    /// Reference FASTA (with `.fai`).
    pub reference: Option<PathBuf>,
}

impl ResourcePaths {
    /// The usual file names inside one directory, each kept only if present.
    pub fn in_dir(dir: impl AsRef<Path>) -> Self {
        let dir = dir.as_ref();
        let found = |name: &str| Some(dir.join(name)).filter(|p| p.exists());
        ResourcePaths {
            gerp_bigwig: found("gerp_conservation_scores.homo_sapiens.GRCh38.bw"),
            conservation: found("loftee.sql"),
            human_ancestor: found("human_ancestor.fa.gz"),
            reference: found("GRCh38.fasta"),
        }
    }
}

/// The original files, opened.
pub struct FileResources {
    gerp: Option<(BigWig, NameMap)>,
    /// `interval_gerp` results: whole-exon terms repeat for every variant
    /// upstream of the exon.
    gerp_memo: Mutex<HashMap<(String, i64, i64), f64>>,
    /// The same for exact sums (`gerp-exact`).
    gerp_exact_memo: Mutex<HashMap<(String, i64, i64), f64>>,
    phylocsf: Option<PhyloCsf>,
    ancestor: Option<(Fasta, NameMap)>,
    reference: Option<(Fasta, NameMap)>,
}

impl FileResources {
    /// Opens every file given.
    pub fn open(paths: &ResourcePaths) -> Result<Self, Error> {
        let gerp = match &paths.gerp_bigwig {
            Some(p) => {
                let bw = BigWig::open(p)?;
                let names = NameMap::new(bw.chrom_names());
                Some((bw, names))
            }
            None => None,
        };
        let phylocsf = paths
            .conservation
            .as_ref()
            .map(PhyloCsf::open)
            .transpose()?;
        let open_fasta = |p: &PathBuf| -> Result<(Fasta, NameMap), Error> {
            let fa = Fasta::open(p)?;
            let names = NameMap::new(fa.names().iter().map(String::as_str));
            Ok((fa, names))
        };
        let ancestor = paths.human_ancestor.as_ref().map(open_fasta).transpose()?;
        let reference = paths.reference.as_ref().map(open_fasta).transpose()?;
        Ok(FileResources {
            gerp,
            gerp_memo: Mutex::new(HashMap::new()),
            gerp_exact_memo: Mutex::new(HashMap::new()),
            phylocsf,
            ancestor,
            reference,
        })
    }

    /// Contig lengths of each file that has them (reference, ancestor, GERP).
    pub fn contig_lengths(&self) -> Vec<loftee_core::contig::Lengths> {
        let mut out = Vec::new();
        let fasta = |label: &str, fa: &Fasta| -> loftee_core::contig::Lengths {
            (
                label.to_string(),
                fa.names()
                    .iter()
                    .filter_map(|n| fa.entry(n).map(|e| (n.clone(), e.length)))
                    .collect(),
            )
        };
        if let Some((fa, _)) = &self.reference {
            out.push(fasta("reference FASTA", fa));
        }
        if let Some((fa, _)) = &self.ancestor {
            out.push(fasta("ancestor FASTA", fa));
        }
        if let Some((bw, _)) = &self.gerp {
            out.push((
                "GERP bigWig".to_string(),
                bw.chrom_names()
                    .filter_map(|n| bw.chrom(n).map(|c| (n.to_string(), c.size as u64)))
                    .collect(),
            ));
        }
        out
    }

    /// The PhyloCSF table, if one was given.
    pub fn phylocsf_table(&self) -> Option<&PhyloCsf> {
        self.phylocsf.as_ref()
    }
}

impl Resources for FileResources {
    fn has_gerp(&self) -> bool {
        self.gerp.is_some()
    }

    fn has_conservation(&self) -> bool {
        self.phylocsf.is_some()
    }

    fn has_ancestor(&self) -> bool {
        self.ancestor.is_some()
    }

    fn interval_gerp(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        let Some((bw, names)) = &self.gerp else {
            return Ok(0.0);
        };
        let Some(name) = names.get(chrom) else {
            return Ok(0.0);
        };
        let key = (name.to_string(), a, b);
        if let Some(v) = self.gerp_memo.lock().unwrap().get(&key) {
            return Ok(*v);
        }
        let v = bw
            .loftee_interval_gerp(name, a, b)
            .map_err(|e| ResourceError(e.to_string()))?;
        let mut memo = self.gerp_memo.lock().unwrap();
        if memo.len() >= GERP_MEMO {
            memo.clear();
        }
        memo.insert(key, v);
        Ok(v)
    }

    fn interval_gerp_exact(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        let Some((bw, names)) = &self.gerp else {
            return Ok(0.0);
        };
        let Some(name) = names.get(chrom) else {
            return Ok(0.0);
        };
        let key = (name.to_string(), a, b);
        if let Some(v) = self.gerp_exact_memo.lock().unwrap().get(&key) {
            return Ok(*v);
        }
        let v = bw
            .exact_interval_sum(name, a, b)
            .map_err(|e| ResourceError(e.to_string()))?;
        let mut memo = self.gerp_exact_memo.lock().unwrap();
        if memo.len() >= GERP_MEMO {
            memo.clear();
        }
        memo.insert(key, v);
        Ok(v)
    }

    fn phylocsf(
        &self,
        transcript: &str,
        exon_number: &str,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self.phylocsf.as_ref().and_then(|t| {
            t.by_number(transcript, exon_number)
                .map(|r| PhyloCsfScores {
                    corresponding_orf_score: r.corresponding_orf_score,
                    max_score: r.max_score,
                    span: (r.start + 1, r.stop),
                })
        }))
    }

    fn phylocsf_by_coords(
        &self,
        transcript: &str,
        lo: i64,
        hi: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self
            .phylocsf
            .as_ref()
            .and_then(|t| t.by_coords(transcript, lo, hi).map(scores)))
    }

    fn phylocsf_by_region(
        &self,
        chrom: &str,
        lo: i64,
        hi: i64,
        strand: i8,
        frame: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self.phylocsf.as_ref().and_then(|t| {
            t.by_region(chrom, lo, hi, strand, frame)
                .map(|(a, m)| PhyloCsfScores {
                    corresponding_orf_score: a,
                    max_score: m,
                    span: (lo, hi),
                })
        }))
    }

    fn ancestral(&self, chrom: &str, start: i64, end: i64) -> Result<String, ResourceError> {
        let Some((fa, names)) = &self.ancestor else {
            return Ok(String::new());
        };
        let Some(name) = names.get(chrom) else {
            return Ok(String::new());
        };
        if start < 1 || end < start {
            return Ok(String::new());
        }
        fa.fetch(name, start as u64, end as u64)
            .map(|s| String::from_utf8_lossy(&s.unwrap_or_default()).into_owned())
            .map_err(|e| ResourceError(e.to_string()))
    }

    fn reference(&self, chrom: &str, start: i64, end: i64) -> Result<String, ResourceError> {
        let Some((fa, names)) = &self.reference else {
            return Err(ResourceError("no reference FASTA".to_string()));
        };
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

/// `interval_gerp` results kept before the memo is cleared.
const GERP_MEMO: usize = 1 << 21;

/// The scores of a PhyloCSF row, as the rules take them.
fn scores(r: &phylocsf::PhyloCsfRow) -> PhyloCsfScores {
    PhyloCsfScores {
        corresponding_orf_score: r.corresponding_orf_score,
        max_score: r.max_score,
        span: (r.start + 1, r.stop),
    }
}

/// From a canonical contig name to a file's own name for it.
#[derive(Debug, Default)]
struct NameMap(HashMap<String, String>);

impl NameMap {
    fn new<'a>(names: impl Iterator<Item = &'a str>) -> Self {
        let mut map = HashMap::new();
        for name in names {
            map.entry(canonical(name))
                .or_insert_with(|| name.to_string());
        }
        NameMap(map)
    }

    fn get(&self, query: &str) -> Option<&str> {
        self.0.get(&canonical(query)).map(String::as_str)
    }
}
