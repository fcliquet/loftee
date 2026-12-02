//! Readers for LOFTEE's data files, behind the `loftee_core::Resources` trait:
//! the GERP bigWig (through `loftee-kent`), the PhyloCSF SQLite table, the
//! bgzip ancestor FASTA and the reference FASTA. See `docs/RESOURCES.md`.
//!
//! Every file is looked up under its own contig names: a query for `21`
//! finds `chr21` and the reverse ([`loftee_core::contig::canonical`]).
//!
//! Roadmap phase 2 (original files); phase 4 adds the packs.

pub mod fasta;
pub mod gerp_exons;
pub mod gerp_tabix;
pub mod http;
pub mod pack;
pub mod phylocsf;

use std::collections::HashMap;
use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use loftee_core::contig::canonical;
use loftee_core::splice::SpliceModels;
use loftee_core::{Assembly, PhyloCsfScores, ResourceError, Resources};
use loftee_kent::{BigWig, SummarySource};

pub use fasta::Fasta;
pub use gerp_exons::GerpExons;
pub use gerp_tabix::GerpTabix;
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
    /// GRCh37: per-base GERP, tabix (`GERP_scores.final.sorted.txt.gz`).
    pub gerp_tabix: Option<PathBuf>,
    /// PhyloCSF SQLite (`loftee.sql`; GRCh37 `phylocsf_gerp.sql`, which
    /// also holds `gerp_exons`).
    pub conservation: Option<PathBuf>,
    /// Ancestor FASTA (`human_ancestor.fa.gz`, with `.fai` and `.gzi`).
    pub human_ancestor: Option<PathBuf>,
    /// Reference FASTA (with `.fai`).
    pub reference: Option<PathBuf>,
    /// A LOFTEE checkout (`loftee_path`): `maxEntScan/` and `splice_data/`,
    /// for the splice predictions.
    pub loftee_path: Option<PathBuf>,
}

impl ResourcePaths {
    /// The usual file names inside one directory, each kept only if present.
    pub fn in_dir(dir: impl AsRef<Path>) -> Self {
        let dir = dir.as_ref();
        let found = |names: &[&str]| names.iter().map(|n| dir.join(n)).find(|p| p.exists());
        ResourcePaths {
            gerp_bigwig: found(&["gerp_conservation_scores.homo_sapiens.GRCh38.bw"]),
            gerp_tabix: found(&["GERP_scores.final.sorted.txt.gz"]),
            conservation: found(&["loftee.sql", "phylocsf_gerp.sql"]),
            human_ancestor: found(&["human_ancestor.fa.gz"]),
            reference: found(&["GRCh38.fasta", "hs37d5.fa"]),
            loftee_path: [dir.to_path_buf(), dir.join("loftee")]
                .into_iter()
                .find(|d| d.join("maxEntScan/me2x5").exists()),
        }
    }
}

/// A GERP file: the GRCh38 bigWig or the GRCh37 per-base tabix file.
enum Gerp {
    BigWig(BigWig),
    Tabix(GerpTabix),
}

/// The original files, opened.
pub struct FileResources {
    gerp: Option<(Gerp, NameMap)>,
    /// GRCh37: `gerp_exons` of the conservation file.
    gerp_exons: Option<GerpExons>,
    /// `interval_gerp` results: whole-exon terms repeat for every variant
    /// upstream of the exon.
    gerp_memo: Mutex<HashMap<(String, i64, i64), f64>>,
    /// The same for exact sums (`gerp-exact`).
    gerp_exact_memo: Mutex<HashMap<(String, i64, i64), f64>>,
    phylocsf: Option<PhyloCsf>,
    ancestor: Option<(Fasta, NameMap)>,
    reference: Option<(Fasta, NameMap)>,
    splice: Option<Box<SpliceModels>>,
}

impl FileResources {
    /// Opens every file given.
    pub fn open(paths: &ResourcePaths) -> Result<Self, Error> {
        let gerp = match (&paths.gerp_bigwig, &paths.gerp_tabix) {
            (Some(_), Some(_)) => {
                return Err(Error::Format(
                    paths.gerp_tabix.clone().unwrap(),
                    "two GERP files: the GRCh38 bigWig or the GRCh37 tabix file, not both".into(),
                ))
            }
            (Some(p), None) => {
                let bw = BigWig::open(p)?;
                let names = NameMap::new(bw.chrom_names());
                Some((Gerp::BigWig(bw), names))
            }
            (None, Some(p)) => {
                let t = GerpTabix::open(p)?;
                let names = NameMap::new(t.names());
                Some((Gerp::Tabix(t), names))
            }
            (None, None) => None,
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
        let gerp_exons = match (&phylocsf, &paths.conservation) {
            (Some(t), Some(p)) if t.kind == phylocsf::TableKind::Data => GerpExons::open(p)?,
            _ => None,
        };
        let splice = paths
            .loftee_path
            .as_ref()
            .map(|dir| {
                SpliceModels::load(&|rel: &str| {
                    std::fs::read_to_string(dir.join(rel))
                        .map_err(|e| format!("{}: {e}", dir.join(rel).display()))
                })
                .map(Box::new)
                .map_err(|e| Error::Format(dir.clone(), e))
            })
            .transpose()?;
        Ok(FileResources {
            splice,
            gerp,
            gerp_exons,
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
        if let Some((Gerp::BigWig(bw), _)) = &self.gerp {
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

    /// The LOFTEE the files are for: the GRCh38 bigWig and `phylocsf_summary`
    /// are the `grch38` branch's, the tabix GERP file and `phylocsf_data`
    /// `master`'s (GRCh37). `None` without either; an error if they disagree.
    pub fn assembly(&self) -> Result<Option<Assembly>, String> {
        let gerp = self.gerp.as_ref().map(|(g, _)| match g {
            Gerp::BigWig(_) => Assembly::Grch38,
            Gerp::Tabix(_) => Assembly::Grch37,
        });
        let table = self.phylocsf.as_ref().map(|t| match t.kind {
            phylocsf::TableKind::Summary => Assembly::Grch38,
            phylocsf::TableKind::Data => Assembly::Grch37,
        });
        match (gerp, table) {
            (Some(a), Some(b)) if a != b => Err(format!(
                "the GERP file is LOFTEE's {} one, the PhyloCSF table its {} one",
                a.name(),
                b.name()
            )),
            (a, b) => Ok(a.or(b)),
        }
    }
}

impl Gerp {
    fn interval(&self, name: &str, a: i64, b: i64, exact: bool) -> Result<f64, String> {
        match self {
            Gerp::BigWig(bw) if exact => {
                bw.exact_interval_sum(name, a, b).map_err(|e| e.to_string())
            }
            Gerp::BigWig(bw) => bw
                .loftee_interval_gerp(name, a, b)
                .map_err(|e| e.to_string()),
            // already exact
            Gerp::Tabix(t) => t.interval_sum(name, a, b).map_err(|e| e.to_string()),
        }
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
        let Some((gerp, names)) = &self.gerp else {
            return Ok(0.0);
        };
        let Some(name) = names.get(chrom) else {
            return Ok(0.0);
        };
        let key = (name.to_string(), a, b);
        if let Some(v) = self.gerp_memo.lock().unwrap().get(&key) {
            return Ok(*v);
        }
        let v = gerp.interval(name, a, b, false).map_err(ResourceError)?;
        let mut memo = self.gerp_memo.lock().unwrap();
        if memo.len() >= GERP_MEMO {
            memo.clear();
        }
        memo.insert(key, v);
        Ok(v)
    }

    fn interval_gerp_exact(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        let Some((gerp, names)) = &self.gerp else {
            return Ok(0.0);
        };
        let Some(name) = names.get(chrom) else {
            return Ok(0.0);
        };
        let key = (name.to_string(), a, b);
        if let Some(v) = self.gerp_exact_memo.lock().unwrap().get(&key) {
            return Ok(*v);
        }
        let v = gerp.interval(name, a, b, true).map_err(ResourceError)?;
        let mut memo = self.gerp_exact_memo.lock().unwrap();
        if memo.len() >= GERP_MEMO {
            memo.clear();
        }
        memo.insert(key, v);
        Ok(v)
    }

    fn base_gerp(&self, chrom: &str, pos: i64) -> Result<Option<f64>, ResourceError> {
        let Some((gerp, names)) = &self.gerp else {
            return Ok(None);
        };
        let Some(name) = names.get(chrom) else {
            return Ok(None);
        };
        match gerp {
            Gerp::Tabix(t) => t.base(name, pos).map_err(|e| ResourceError(e.to_string())),
            Gerp::BigWig(bw) => bw
                .exact_interval_sum(name, pos, pos)
                .map(Some)
                .map_err(|e| ResourceError(e.to_string())),
        }
    }

    fn splice_models(&self) -> Option<&SpliceModels> {
        self.splice.as_deref()
    }

    fn exon_gerp(&self, transcript: &str, exon_num: i64) -> Result<Option<f64>, ResourceError> {
        Ok(self
            .gerp_exons
            .as_ref()
            .and_then(|t| t.get(transcript, exon_num)))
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
