//! LOFTEE's splice predictions (`run_splice_predictions`, on by default in
//! `master`): `extended_splice.pl`, `splice_site_scan.pl`, `de_novo_donor.pl`,
//! `svm.pl`, `loftee_splice_utils.pl` and MaxEntScan (`maxEntScan/score5.pl`,
//! `score3.pl`). Line numbers in comments are those files'.
//!
//! MaxEntScan: Yeo & Burge, J Comput Biol 2004;11:377-394 (see NOTICE).
//!
//! The tables (MaxEntScan's, the motif lists, the logistic models and the
//! SVM) are read from a LOFTEE checkout, as upstream reads them from
//! `loftee_path`: loftee does not ship them.
//!
//! Upstream writes the features from Perl hashes, so their order in
//! `LoF_info` changes from run to run; loftee writes them in the order the
//! source lists them. Where upstream dies (a slice whose start passes its
//! end, the log of 0), VEP writes nothing for the row: [`Stop::Died`].

use std::collections::{HashMap, HashSet};

use crate::model::{perl_int, Transcript, TvAllele, VariationFeature};
use crate::perl::{fmt_g15, numify, substr, substr_or_empty};
use crate::resources::{ResourceError, Resources};
use crate::rules::reverse_complement;

/// Why a prediction stopped.
#[derive(Debug, Clone, PartialEq)]
pub enum Stop {
    /// The plugin died here; VEP catches it and writes nothing for the row.
    Died(String),
    /// A resource lookup failed.
    Resource(ResourceError),
}

impl From<ResourceError> for Stop {
    fn from(e: ResourceError) -> Self {
        Stop::Resource(e)
    }
}

type R<T> = Result<T, Stop>;

fn died<T>(msg: impl Into<String>) -> R<T> {
    Err(Stop::Died(msg.into()))
}

/// Upstream's parameters (`LoF.pm:82-116`, `master` defaults).
#[derive(Debug, Clone, PartialEq)]
pub struct SpliceParams {
    /// `weak_donor_cutoff`.
    pub weak_donor_cutoff: f64,
    /// `donor_disruption_mes_cutoff` (without GERP).
    pub donor_disruption_mes_cutoff: f64,
    /// `acceptor_disruption_mes_cutoff`.
    pub acceptor_disruption_mes_cutoff: f64,
    /// `donor_disruption_cutoff` (logistic model).
    pub donor_disruption_cutoff: f64,
    /// `acceptor_disruption_cutoff`.
    pub acceptor_disruption_cutoff: f64,
    /// `max_scan_distance`.
    pub max_scan_distance: i64,
    /// `donor_rescue_cutoff`.
    pub donor_rescue_cutoff: f64,
    /// `acceptor_rescue_cutoff`.
    pub acceptor_rescue_cutoff: f64,
    /// `exonic_denovo_only`.
    pub exonic_denovo_only: bool,
    /// `max_denovo_donor_distance`.
    pub max_denovo_donor_distance: i64,
    /// `denovo_donor_cutoff`.
    pub denovo_donor_cutoff: f64,
    /// `sre_flanksize`.
    pub sre_flanksize: i64,
}

impl Default for SpliceParams {
    fn default() -> Self {
        SpliceParams {
            weak_donor_cutoff: -4.0,
            donor_disruption_mes_cutoff: 6.0,
            acceptor_disruption_mes_cutoff: 7.0,
            donor_disruption_cutoff: 0.98,
            acceptor_disruption_cutoff: 0.99,
            max_scan_distance: 15,
            donor_rescue_cutoff: 8.5,
            acceptor_rescue_cutoff: 8.5,
            exonic_denovo_only: true,
            max_denovo_donor_distance: 200,
            denovo_donor_cutoff: 0.995,
            sre_flanksize: 100,
        }
    }
}

/// The four regulatory motif lists of a splice site type.
#[derive(Debug, Clone, Default)]
pub struct Motifs {
    ese: HashSet<String>,
    ess: HashSet<String>,
    ise: HashSet<String>,
    iss: HashSet<String>,
}

impl Motifs {
    fn get(&self, kind: &str) -> &HashSet<String> {
        match kind {
            "ese" => &self.ese,
            "ess" => &self.ess,
            "ise" => &self.ise,
            _ => &self.iss,
        }
    }
}

#[derive(Debug, Clone, Default)]
struct Svm {
    header: Vec<String>,
    rows: Vec<Vec<f64>>,
    center: HashMap<String, f64>,
    scale: HashMap<String, f64>,
    misc: HashMap<String, f64>,
}

/// The tables of a LOFTEE checkout the predictions read.
#[derive(Debug, Clone, Default)]
pub struct SpliceModels {
    /// `maxEntScan/me2x5`, by line.
    me2x5: Vec<f64>,
    /// `maxEntScan/splicemodels/splice5sequences`: 7-mer → line.
    seq5: HashMap<String, usize>,
    /// `maxEntScan/splicemodels/me2x3acc1..9`, by line.
    metables: Vec<Vec<f64>>,
    donor_motifs: Motifs,
    acceptor_motifs: Motifs,
    donor_model: Vec<(String, f64)>,
    acceptor_model: Vec<(String, f64)>,
    svm: Svm,
}

/// Lines as Perl's `chomp`ed `<$fh>` gives them.
fn lines(text: &str) -> impl Iterator<Item = &str> {
    text.split_inclusive('\n')
        .map(|l| l.strip_suffix('\n').unwrap_or(l))
}

/// `s/\s//`: the first whitespace character removed.
fn drop_first_space(l: &str) -> String {
    match l.char_indices().find(|(_, c)| c.is_whitespace()) {
        Some((i, c)) => format!("{}{}", &l[..i], &l[i + c.len_utf8()..]),
        None => l.to_string(),
    }
}

impl SpliceModels {
    /// Reads the tables; `read` gets a path relative to the LOFTEE checkout
    /// (`maxEntScan/me2x5`, `splice_data/donor_model.txt`...).
    pub fn load(read: &dyn Fn(&str) -> Result<String, String>) -> Result<Self, String> {
        let score_matrix = |path: &str| -> Result<Vec<f64>, String> {
            Ok(lines(&read(path)?)
                .map(|l| numify(&drop_first_space(l)))
                .collect())
        };
        let me2x5 = score_matrix("maxEntScan/me2x5")?;
        let seq5 = lines(&read("maxEntScan/splicemodels/splice5sequences")?)
            .enumerate()
            .map(|(n, l)| (drop_first_space(l), n))
            .collect();
        let metables = (1..=9)
            .map(|k| score_matrix(&format!("maxEntScan/splicemodels/me2x3acc{k}")))
            .collect::<Result<_, _>>()?;
        let motifs = |dir: &str| -> Result<Motifs, String> {
            let set = |kind: &str| -> Result<HashSet<String>, String> {
                Ok(lines(&read(&format!("splice_data/{dir}/{kind}.txt"))?)
                    .map(str::to_string)
                    .collect())
            };
            Ok(Motifs {
                ese: set("ese")?,
                ess: set("ess")?,
                ise: set("ise")?,
                iss: set("iss")?,
            })
        };
        let model = |path: &str| -> Result<Vec<(String, f64)>, String> {
            let mut coefs: Vec<(String, f64)> = Vec::new();
            for l in lines(&read(path)?) {
                let mut f = l.split_whitespace();
                let (Some(k), v) = (f.next(), f.next()) else {
                    continue;
                };
                let v = v.map(numify).unwrap_or(0.0);
                match coefs.iter_mut().find(|(key, _)| key == k) {
                    Some(e) => e.1 = v,
                    None => coefs.push((k.to_string(), v)),
                }
            }
            Ok(coefs)
        };
        let hash = |path: &str| -> Result<HashMap<String, f64>, String> {
            Ok(lines(&read(path)?)
                .filter_map(|l| {
                    let mut f = l.split('\t');
                    Some((f.next()?.to_string(), numify(f.next().unwrap_or(""))))
                })
                .collect())
        };
        let sv = read("splice_data/de_novo_donor_SVM/sv.txt")?;
        let mut sv_lines = lines(&sv);
        let header: Vec<String> = sv_lines
            .next()
            .unwrap_or("")
            .split_whitespace()
            .map(str::to_string)
            .collect();
        let rows = sv_lines
            .map(|l| l.split_whitespace().map(numify).collect())
            .collect();
        Ok(SpliceModels {
            me2x5,
            seq5,
            metables,
            donor_motifs: motifs("donor_motifs")?,
            acceptor_motifs: motifs("acceptor_motifs")?,
            donor_model: model("splice_data/donor_model.txt")?,
            acceptor_model: model("splice_data/acceptor_model.txt")?,
            svm: Svm {
                header,
                rows,
                center: hash("splice_data/de_novo_donor_SVM/center.txt")?,
                scale: hash("splice_data/de_novo_donor_SVM/scale.txt")?,
                misc: hash("splice_data/de_novo_donor_SVM/misc.txt")?,
            },
        })
    }

    /// `mes_donor` (`loftee_splice_utils.pl:20-27`, MaxEntScan `score5`):
    /// the score of a 9-mer, 3 exonic and 6 intronic bases.
    pub fn mes_donor(&self, s: &str) -> R<f64> {
        let b = s.as_bytes();
        let cons = score_consensus(b, 3, &DONOR_CONS1, &DONOR_CONS2)?;
        let rest: String = [0, 1, 2, 5, 6, 7, 8]
            .iter()
            .filter_map(|&i| b.get(i).map(|&c| c as char))
            .collect();
        let me = self
            .seq5
            .get(&rest)
            .and_then(|&n| self.me2x5.get(n))
            .copied()
            .unwrap_or(0.0);
        log2(cons * me)
    }

    /// `mes_acceptor` (`loftee_splice_utils.pl:42-46`, MaxEntScan `score3`):
    /// the score of a 23-mer, 20 intronic and 3 exonic bases.
    pub fn mes_acceptor(&self, s: &str) -> R<f64> {
        let cons = score_consensus(s.as_bytes(), 18, &ACCEPTOR_CONS1, &ACCEPTOR_CONS2)?;
        let rest = format!(
            "{}{}",
            substr_or_empty(s, 0, Some(18)),
            substr_or_empty(s, 20, Some(3))
        );
        let sc = |k: usize, off: i64, len: i64| -> f64 {
            self.metables
                .get(k)
                .and_then(|t| t.get(hashseq(substr_or_empty(&rest, off, Some(len)))))
                .copied()
                .unwrap_or(0.0)
        };
        let num = sc(0, 0, 7) * sc(1, 7, 7) * sc(2, 14, 7) * sc(3, 4, 7) * sc(4, 11, 7);
        let den = sc(5, 4, 3) * sc(6, 7, 4) * sc(7, 11, 3) * sc(8, 14, 4);
        if den == 0.0 {
            return died("Illegal division by zero (max_ent_score)");
        }
        log2(cons * (num / den))
    }
}

/// Background and consensus frequencies of MaxEntScan (A, C, G, T).
const BGD: [f64; 4] = [0.27, 0.23, 0.23, 0.27];
const DONOR_CONS1: [f64; 4] = [0.004, 0.0032, 0.9896, 0.0032];
const DONOR_CONS2: [f64; 4] = [0.0034, 0.0039, 0.0042, 0.9884];
const ACCEPTOR_CONS1: [f64; 4] = [0.9903, 0.0032, 0.0034, 0.0030];
const ACCEPTOR_CONS2: [f64; 4] = [0.0027, 0.0037, 0.9905, 0.0030];

fn base_index(c: Option<&u8>) -> Option<usize> {
    match c.map(u8::to_ascii_uppercase) {
        Some(b'A') => Some(0),
        Some(b'C') => Some(1),
        Some(b'G') => Some(2),
        Some(b'T') => Some(3),
        _ => None,
    }
}

/// `score_consensus_donor` / `score_consensus_acceptor`: the dinucleotide
/// at `i`, `i + 1` against the background. A base outside ACGT is undef:
/// 0 over 0, so Perl dies.
fn score_consensus(b: &[u8], i: usize, cons1: &[f64; 4], cons2: &[f64; 4]) -> R<f64> {
    let (x, y) = (base_index(b.get(i)), base_index(b.get(i + 1)));
    let at = |t: &[f64; 4], k: Option<usize>| k.map(|k| t[k]).unwrap_or(0.0);
    let num = at(cons1, x) * at(cons2, y);
    let den = at(&BGD, x) * at(&BGD, y);
    if den == 0.0 {
        return died("Illegal division by zero (score_consensus)");
    }
    Ok(num / den)
}

/// `hashseq`: the sequence read in base 4 (A0 C1 G2 T3); another letter
/// counts as 0, as Perl reads it.
fn hashseq(s: &str) -> usize {
    const FOUR: [usize; 8] = [1, 4, 16, 64, 256, 1024, 4096, 16384];
    let len = s.len();
    s.bytes()
        .enumerate()
        .map(|(i, c)| {
            base_index(Some(&c)).unwrap_or(0) * FOUR.get(len - i - 1).copied().unwrap_or(0)
        })
        .sum()
}

/// `log($val)/log(2)`; Perl dies on the log of 0 or less.
fn log2(x: f64) -> R<f64> {
    if x <= 0.0 || x.is_nan() {
        return died(format!("Can't take log of {}", fmt_g15(x)));
    }
    Ok(x.ln() / 2f64.ln())
}

/// `scan_seq` (`loftee_splice_utils.pl:157-174`): hits of 6-, 7- and 8-mers
/// along `seq`; the scan stops where only 6 bases are left.
pub fn scan_seq(motifs: &HashSet<String>, seq: &str) -> i64 {
    let n = seq.len() as i64;
    let mut hits = 0;
    for i in 0..n {
        let k6 = substr_or_empty(seq, i, Some(6));
        if k6.len() == 6 && motifs.contains(k6) {
            hits += 1;
        }
        let k7 = substr_or_empty(seq, i, Some(7));
        if k7.len() == 6 {
            break;
        }
        if k7.len() == 7 && motifs.contains(k7) {
            hits += 1;
        }
        let k8 = substr_or_empty(seq, i, Some(8));
        if k8.len() == 8 && motifs.contains(k8) {
            hits += 1;
        }
    }
    hits
}

/// A feature value: a number, `NA`, or undef (written empty).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Val {
    /// A number, written as Perl writes it.
    Num(f64),
    /// The string `NA`.
    Na,
    /// undef.
    Undef,
}

impl Val {
    fn num(self) -> f64 {
        match self {
            Val::Num(x) => x,
            _ => 0.0,
        }
    }

    fn text(self) -> String {
        match self {
            Val::Num(x) => fmt_g15(x),
            Val::Na => "NA".to_string(),
            Val::Undef => String::new(),
        }
    }
}

/// Named features, in the order loftee writes them.
type Features = Vec<(String, Val)>;

fn feature(f: &Features, key: &str) -> Val {
    f.iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| *v)
        .unwrap_or(Val::Undef)
}

/// `logreg` (`extended_splice.pl:259-271`); upstream sums in hash order,
/// loftee in the model file's.
fn logreg(features: &Features, model: &[(String, f64)]) -> f64 {
    let mut logit = 0.0;
    for (key, coef) in model {
        let x = if key == "(Intercept)" {
            1.0
        } else {
            feature(features, key).num()
        };
        logit += coef * x;
    }
    1.0 / (1.0 + (-logit).exp())
}

impl Svm {
    /// `svm` with the radial kernel, then `svm_logreg` (`svm.pl`).
    fn probability(&self, features: &HashMap<&str, f64>) -> f64 {
        let ncol = self.header.len();
        let names = &self.header[..ncol.saturating_sub(1)];
        let scaled: Vec<f64> = names
            .iter()
            .map(|n| {
                let x = features.get(n.as_str()).copied().unwrap_or(0.0);
                (x - self.center.get(n).copied().unwrap_or(0.0))
                    / self.scale.get(n).copied().unwrap_or(0.0)
            })
            .collect();
        let gamma = self.misc.get("gamma").copied().unwrap_or(0.0);
        let mut margin = 0.0;
        for row in &self.rows {
            let sv = &row[..names.len().min(row.len())];
            let alpha = row.last().copied().unwrap_or(0.0);
            let k: f64 = scaled
                .iter()
                .zip(sv)
                .map(|(a, b)| (a - b) * (a - b))
                .fold(0.0, |s, x| s + x);
            margin += alpha * (-gamma * k).exp();
        }
        margin -= self.misc.get("rho").copied().unwrap_or(0.0);
        let logit = self.misc.get("probA").copied().unwrap_or(0.0) * margin
            + self.misc.get("probB").copied().unwrap_or(0.0);
        1.0 / (1.0 + (-logit).exp())
    }
}

/// `mutate_seq` (`loftee_splice_utils.pl:49-71`): the allele (forward
/// strand, `REF/ALT`) put into `wt` (transcript strand) after `up_flank`
/// bases; returns the sequence and the change in length.
fn mutate_seq(wt: &str, allele: &str, strand: i8, up_flank: i64) -> (String, i64) {
    let mut parts = allele.split('/');
    let r = parts.next().unwrap_or("");
    let alt = parts.next().unwrap_or("");
    let start = if up_flank > 0 { up_flank } else { 0 };
    let head = substr_or_empty(wt, 0, Some(start));
    if r == "-" {
        let a = if strand == -1 {
            reverse_complement(alt)
        } else {
            alt.to_string()
        };
        let delta = a.len() as i64;
        let a = substr_or_empty(&a, if up_flank < 0 { -up_flank } else { 0 }, None);
        (
            format!("{head}{a}{}", substr_or_empty(wt, start, None)),
            delta,
        )
    } else if alt == "-" {
        (
            format!(
                "{head}{}",
                substr_or_empty(wt, up_flank + r.len() as i64, None)
            ),
            -(r.len() as i64),
        )
    } else {
        let a = if strand == -1 {
            reverse_complement(alt)
        } else {
            alt.to_string()
        };
        (
            format!("{head}{a}{}", substr_or_empty(wt, start + 1, None)),
            0,
        )
    }
}

/// `overlap` of `Bio::EnsEMBL::Variation::Utils::VariationEffect`.
fn overlap(s1: i64, e1: i64, s2: i64, e2: i64) -> bool {
    e1 >= s2 && s1 <= e2
}

/// A Perl array element: a negative index counts from the end.
fn perl_at<T: Copy>(v: &[T], i: i64) -> Option<T> {
    let n = v.len() as i64;
    let j = if i < 0 { n + i } else { i };
    if j < 0 {
        None
    } else {
        v.get(j as usize).copied()
    }
}

/// A Perl-true exon or intron number.
fn truthy(v: &Option<String>) -> Option<&str> {
    v.as_deref().filter(|s| !s.is_empty() && *s != "0")
}

/// What the predictions read of one transcript × allele.
pub struct Ctx<'a> {
    /// The transcript.
    pub tr: &'a Transcript,
    /// The variant.
    pub vf: &'a VariationFeature,
    /// The allele on the transcript.
    pub tva: &'a TvAllele,
    /// Reference, GERP.
    pub res: &'a dyn Resources,
    /// The tables.
    pub models: &'a SpliceModels,
    /// The cutoffs.
    pub params: &'a SpliceParams,
    /// `conservation_file` set: the GERP feature and the logistic models.
    pub conservation: bool,
    /// The `grch38` branch without the `splice-gerp-grch38` fix: the GERP
    /// feature's lookup gets no file and the plugin dies.
    pub gerp_dies: bool,
}

/// What the predictions add to the plugin's lists (`LoF.pm:185-234`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Outcome {
    /// `LoF_info` entries.
    pub info: Vec<String>,
    /// `LoF_filter` entries.
    pub filters: Vec<String>,
    /// `loftee_splice_lof`: an `OS` call unless VEP's consequence is LoF.
    pub splice_lof: bool,
    /// `lof_position`.
    pub lof_position: i64,
}

impl Ctx<'_> {
    /// `$transcript_variation_allele->allele_string`: `REF/ALT`, forward strand.
    fn allele(&self) -> String {
        let reference = self.vf.allele_string.split('/').next().unwrap_or("");
        format!("{reference}/{}", self.tva.allele)
    }

    /// `uc($slice->expand($left, $right)->seq())` of the variant's slice:
    /// Ensembl throws when the start passes the end, and pads with N
    /// outside the sequence.
    fn expand(&self, left: i64, right: i64) -> R<String> {
        let (s, e) = (self.vf.start - left, self.vf.end + right);
        if s > e {
            return died("Slice start cannot be greater than slice end");
        }
        Ok(self.fetch(s, e)?.to_ascii_uppercase())
    }

    /// Forward-strand bases `s..=e`, N outside the sequence.
    fn fetch(&self, s: i64, e: i64) -> R<String> {
        if e < s {
            return Ok(String::new());
        }
        let lo = s.max(1);
        let mut out = "N".repeat((lo - s) as usize);
        if e >= lo {
            let got = self.res.reference(&self.vf.chrom, lo, e)?;
            let want = (e - lo + 1) as usize;
            out.push_str(&got);
            if got.len() < want {
                out.push_str(&"N".repeat(want - got.len()));
            }
        }
        Ok(out)
    }

    /// `$exon->seq->seq`: the exon on the transcript strand, case kept.
    fn exon_seq(&self, exon: (i64, i64)) -> R<String> {
        let s = self.res.reference(&self.tr.chrom, exon.0, exon.1)?;
        Ok(if self.tr.strand == -1 {
            reverse_complement(&s)
        } else {
            s
        })
    }

    fn exon(&self, i: i64) -> R<(i64, i64)> {
        match perl_at(&self.tr.exons, i) {
            Some(e) => Ok(e),
            None => died("Can't call method on an undefined exon"),
        }
    }

    fn intron(&self, i: i64) -> R<(i64, i64)> {
        match perl_at(&self.tr.introns, i) {
            Some(e) => Ok(e),
            None => died("Can't call method on an undefined intron"),
        }
    }

    /// The variant's slice, `feature_Slice`: an insertion's start is its end + 1.
    fn slice(&self) -> (i64, i64) {
        (self.vf.start, self.vf.end)
    }
}

/// `check_extended_splice_junctions_for_intron` (`loftee_splice_utils.pl:74-91`).
fn junctions_for_intron(intron: (i64, i64), slice: (i64, i64), strand: i8) -> (i64, i64, i64) {
    let ((fs, fe), (ts, te)) = if strand > 0 {
        ((intron.0 - 3, intron.0 + 5), (intron.1 - 19, intron.1 + 3))
    } else {
        ((intron.1 - 5, intron.1 + 3), (intron.0 - 3, intron.0 + 19))
    };
    if overlap(slice.0, slice.1, fs, fe) {
        return (5, fs, fe);
    }
    if overlap(slice.0, slice.1, ts, te) {
        return (3, ts, te);
    }
    (0, 0, 0)
}

/// `check_extended_splice_junctions_for_exon` (94-112).
fn junctions_for_exon(
    exon: (i64, i64),
    slice: (i64, i64),
    strand: i8,
    exon_num: i64,
    number_of_exons: i64,
) -> (i64, i64, i64) {
    let ((fs, fe), (ts, te)) = if strand > 0 {
        ((exon.1 - 2, exon.1 + 6), (exon.0 - 20, exon.0 + 2))
    } else {
        ((exon.0 - 6, exon.0 + 2), (exon.1 - 2, exon.1 + 20))
    };
    if overlap(slice.0, slice.1, fs, fe) && exon_num < number_of_exons {
        return (5, fs, fe);
    }
    if overlap(slice.0, slice.1, ts, te) && exon_num > 1 {
        return (3, ts, te);
    }
    (0, 0, 0)
}

/// `check_extended_splice_junctions_for_all_introns` (115-127): the first
/// intron whose extended sites the slice overlaps, `(index, type, lb, rb)`.
fn junctions_for_all_introns(tr: &Transcript, slice: (i64, i64)) -> Option<(i64, i64, i64, i64)> {
    for (i, &intron) in tr.introns.iter().enumerate() {
        let (ss, s, e) = junctions_for_intron(intron, slice, tr.strand);
        if ss != 0 {
            return Some((i as i64, ss, s, e));
        }
    }
    None
}

/// `check_if_extended_splice_variant` (130-151): (intron index, site type,
/// left bound, right bound); type 0 when the variant is not at a site.
fn extended_splice_site(ctx: &Ctx) -> R<(i64, i64, i64, i64)> {
    let tr = ctx.tr;
    let slice = ctx.slice();
    if let Some(n) = truthy(&ctx.tva.intron_number) {
        let idx = perl_int(n.split('/').next().unwrap_or("")) - 1;
        let Some(intron) = perl_at(&tr.introns, idx) else {
            return died("Can't call method on an undefined intron");
        };
        let (ss, s, e) = junctions_for_intron(intron, slice, tr.strand);
        Ok((idx, ss, s, e))
    } else if let Some(n) = truthy(&ctx.tva.exon_number) {
        let mut parts = n.split('/');
        let exon_num = perl_int(parts.next().unwrap_or(""));
        let number_of_exons = perl_int(parts.next().unwrap_or(""));
        let Some(exon) = perl_at(&tr.exons, exon_num - 1) else {
            return died("Can't call method on an undefined exon");
        };
        let (ss, s, e) = junctions_for_exon(exon, slice, tr.strand, exon_num, number_of_exons);
        let idx = if ss == 5 { exon_num - 1 } else { exon_num - 2 };
        Ok((idx, ss, s, e))
    } else {
        Ok(junctions_for_all_introns(tr, slice).unwrap_or((0, 0, 0, 0)))
    }
}

/// `get_cds_dist_to_exon` (`extended_splice.pl`): coding bases before the
/// exon, from `{coding_region_start}`/`{coding_region_end}`.
fn cds_dist_to_exon(tr: &Transcript, exon_idx: i64) -> i64 {
    let strand = tr.strand;
    let cds_start = if strand == 1 {
        tr.coding_region_start
    } else {
        tr.coding_region_end
    }
    .unwrap_or(0);
    let mut dist = 0;
    for i in 0..exon_idx.max(0) {
        let Some(&(s, e)) = tr.exons.get(i as usize) else {
            continue;
        };
        if strand == 1 {
            if cds_start > e {
                continue;
            } else if cds_start > s {
                dist += e - cds_start + 1;
            } else {
                dist += e - s + 1;
            }
        } else if strand == -1 {
            if cds_start < s {
                continue;
            } else if cds_start < e {
                dist += cds_start - s + 1;
            } else {
                dist += e - s + 1;
            }
        }
    }
    dist
}

const STOPS: [&str; 3] = ["TAG", "TAA", "TGA"];

fn is_stop(codon: Option<&str>) -> bool {
    codon.is_some_and(|c| STOPS.contains(&c))
}

/// The splice site a variant touches, for the scan (`%info`).
#[derive(Debug, Clone)]
struct SiteInfo {
    donor: bool,
    intron_idx: i64,
    exon_idx: i64,
}

impl SiteInfo {
    fn kind(&self) -> &'static str {
        if self.donor {
            "DONOR"
        } else {
            "ACCEPTOR"
        }
    }
}

/// What `get_effect_on_splice` returns as its third value.
enum Effect {
    /// Not at an extended splice site, or no MES score (undef).
    None,
    /// The site.
    Site(SiteInfo),
    /// The deletion-length error: upstream returns 1 there.
    One,
}

/// `get_effect_on_splice` (`extended_splice.pl:5-184`).
fn effect_on_splice(
    ctx: &Ctx,
    allele: &str,
    splice_lof: bool,
) -> R<(bool, Option<Features>, Effect)> {
    let none = Ok((false, None, Effect::None));
    let slice = ctx.slice();
    let (intron_idx, affected, lb, rb) = extended_splice_site(ctx)?;
    if affected == 0 {
        return none;
    }
    let strand = ctx.tr.strand;
    let mut left = slice.0 - lb;
    let mut right = rb - slice.1;
    let mut wt = ctx.expand(left, right)?;
    if strand == -1 {
        wt = reverse_complement(&wt);
    }
    let donor = affected == 5;
    let ss_length = if donor { 9 } else { 23 };
    if wt.len() != ss_length || wt.contains('N') {
        return none;
    }
    let mes = |s: &str| {
        if donor {
            ctx.models.mes_donor(s)
        } else {
            ctx.models.mes_acceptor(s)
        }
    };
    let ref_mes = mes(&wt)?;
    let info = SiteInfo {
        donor,
        intron_idx,
        exon_idx: if donor { intron_idx } else { intron_idx + 1 },
    };
    let kind = info.kind();
    let exon = perl_at(&ctx.tr.exons, info.exon_idx);

    let indel = allele.contains('-');
    if indel && splice_lof {
        return Ok((true, None, Effect::Site(info)));
    }

    let up = if strand == -1 { right } else { left };
    let (mut var, nt_delta) = mutate_seq(&wt, allele, strand, up);
    if nt_delta < 0 {
        let r = allele.split('/').next().unwrap_or("");
        if slice.1 - slice.0 + 1 != r.len() as i64 {
            return Ok((false, None, Effect::One));
        }
    }
    let delta = var.len() as i64 - wt.len() as i64;
    let exonic_number = truthy(&ctx.tva.exon_number).is_some();
    let intronic_number = truthy(&ctx.tva.intron_number).is_some();
    if delta < 0 {
        let extend_left = if strand == 1 {
            (exonic_number && donor) || (intronic_number && !donor)
        } else {
            (intronic_number && donor) || (exonic_number && !donor)
        };
        if strand == 1 || strand == -1 {
            if extend_left {
                left = left - if left < 0 { left } else { 0 } - delta;
            } else {
                right = right - if right < 0 { right } else { 0 } - delta;
            }
        }
        let mut input = ctx.expand(left, right)?;
        let mut up = left;
        if strand == -1 {
            input = reverse_complement(&input);
            up = right;
        }
        var = mutate_seq(&input, allele, strand, up).0;
    } else if delta > 0 {
        let exonic = exonic_number || !intronic_number;
        if (exonic && donor) || (!exonic && !donor) {
            var = substr_or_empty(&var, delta, None).to_string();
            if strand == 1 {
                left -= delta;
            } else {
                right -= delta;
            }
        } else {
            var = substr_or_empty(&var, 0, Some(var.len() as i64 - delta)).to_string();
            if strand == 1 {
                right -= delta;
            } else {
                left -= delta;
            }
        }
    }
    if var.len() != ss_length || var.contains('N') {
        return none;
    }

    // branch point (`get_upstream_acceptor_flank`, 211-226)
    let mut bp_dist = Val::Na;
    if !donor {
        let mut d_best = 60;
        let (mut l, mut r) = (left, right);
        if strand == 1 {
            l += 43;
        } else {
            r += 43;
        }
        let mut pre = ctx.expand(l, r)?;
        let mut upf = l;
        if strand != 1 {
            pre = reverse_complement(&pre);
            upf = r;
        }
        let alt = mutate_seq(&pre, allele, strand, upf).0;
        let flank = substr_or_empty(&alt, 0, Some(alt.len() as i64 - 3)).to_string();
        for pos in branch_points(&flank) {
            let d = flank.len() as i64 - pos as i64 - 3;
            if d > 15 {
                d_best = d;
            }
        }
        bp_dist = Val::Num(d_best as f64);
    }

    let var_mes = mes(&var)?;
    let mes_diff = ref_mes - var_mes;

    let mut gerp_diff = Val::Na;
    if ctx.conservation {
        let mut sum = 0.0;
        let wb = wt.as_bytes();
        let vb = var.as_bytes();
        for x in 0..=wt.len() {
            if wb.get(x) != vb.get(x) {
                if ctx.gerp_dies {
                    // `get_interval_gerp($chrom, $_, $_, undef)` (grch38)
                    return died("-bigwig argument required at gerp_dist.pl line 72");
                }
                let pos = if strand > 0 {
                    lb + x as i64
                } else {
                    rb - x as i64
                };
                sum += ctx.res.base_gerp(&ctx.tr.chrom, pos)?.unwrap_or(0.0);
            }
        }
        gerp_diff = Val::Num(sum);
    }

    // SRE flanks (`get_sre_flanks`, 189-206)
    let motifs = if donor {
        &ctx.models.donor_motifs
    } else {
        &ctx.models.acceptor_motifs
    };
    let fs = ctx.params.sre_flanksize;
    let (ex, intr) = {
        let mut pre = ctx.expand(left + fs, right + fs)?;
        let mut upf = left + fs;
        if strand != 1 {
            pre = reverse_complement(&pre);
            upf = right + fs;
        }
        let alt = mutate_seq(&pre, allele, strand, upf).0;
        let u = substr_or_empty(&alt, 0, Some(fs)).to_string();
        let d = substr_or_empty(&alt, -fs, None).to_string();
        if donor {
            (u, d)
        } else {
            (d, u)
        }
    };

    let Some(exon) = exon else {
        return died("Can't call method \"start\" on an undefined value (exon)");
    };
    let Some(intron) = perl_at(&ctx.tr.introns, intron_idx) else {
        return died("Can't call method \"start\" on an undefined value (intron)");
    };
    let n = |x: i64| Val::Num(x as f64);
    let mut features: Features = vec![
        (format!("{kind}_ESE"), n(scan_seq(motifs.get("ese"), &ex))),
        (format!("{kind}_ESS"), n(scan_seq(motifs.get("ess"), &ex))),
        (format!("{kind}_ISE"), n(scan_seq(motifs.get("ise"), &intr))),
        (format!("{kind}_ISS"), n(scan_seq(motifs.get("iss"), &intr))),
        (format!("{kind}_MES_DIFF"), Val::Num(mes_diff)),
        (format!("{kind}_GERP_DIFF"), gerp_diff),
        ("BRANCHPOINT_DISTANCE".to_string(), bp_dist),
        ("INTRON_START".to_string(), n(intron.0)),
        ("INTRON_END".to_string(), n(intron.1)),
        ("EXON_START".to_string(), n(exon.0)),
        ("EXON_END".to_string(), n(exon.1)),
        (format!("MUTANT_{kind}_MES"), Val::Num(var_mes)),
    ];
    let p = ctx.params;
    let (cutoff, score) = match (donor, gerp_diff) {
        (true, Val::Na) => (p.donor_disruption_mes_cutoff, mes_diff),
        (false, Val::Na) => (p.acceptor_disruption_mes_cutoff, mes_diff),
        (true, _) => {
            let s = logreg(&features, &ctx.models.donor_model);
            features.push((format!("{kind}_DISRUPTION_PROB"), Val::Num(s)));
            (p.donor_disruption_cutoff, s)
        }
        (false, _) => {
            let s = logreg(&features, &ctx.models.acceptor_model);
            features.push((format!("{kind}_DISRUPTION_PROB"), Val::Num(s)));
            (p.acceptor_disruption_cutoff, s)
        }
    };
    Ok((score > cutoff, Some(features), Effect::Site(info)))
}

/// Starts of the non-overlapping matches of `/[CT]T[AGCT]A[CT]/g`.
fn branch_points(s: &str) -> Vec<usize> {
    let b = s.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i + 5 <= b.len() {
        let w = &b[i..i + 5];
        if matches!(w[0], b'C' | b'T')
            && w[1] == b'T'
            && matches!(w[2], b'A' | b'G' | b'C' | b'T')
            && w[3] == b'A'
            && matches!(w[4], b'C' | b'T')
        {
            out.push(i);
            i += 5;
        } else {
            i += 1;
        }
    }
    out
}

/// `scan_for_alternative_splice_sites` (`splice_site_scan.pl:6-126`): the
/// scan features, whether a rescue site is strong enough, and `lof_pos`.
fn scan_alternative_sites(ctx: &Ctx, info: &SiteInfo, allele: &str) -> R<(Features, bool, i64)> {
    let tr = ctx.tr;
    let exon = ctx.exon(info.exon_idx)?;
    let intron = ctx.intron(info.intron_idx)?;
    let strand = tr.strand;
    let slice = ctx.slice();
    let donor = info.donor;
    let kind = info.kind();
    let p = ctx.params;
    let (seq_lb, seq_rb, cutoff) = if donor {
        if strand == 1 {
            (exon.0 - 200, intron.1 + 200, p.donor_rescue_cutoff)
        } else {
            (intron.0 - 200, exon.1 + 200, p.donor_rescue_cutoff)
        }
    } else if strand == 1 {
        (intron.0 - 200, exon.1 + 200, p.acceptor_rescue_cutoff)
    } else {
        (exon.0 - 200, intron.1 + 200, p.acceptor_rescue_cutoff)
    };
    let left = slice.0 - seq_lb;
    let right = seq_rb - slice.1;
    let mut wt = ctx.expand(left, right)?;
    let mut up = left;
    if strand == -1 {
        wt = reverse_complement(&wt);
        up = right;
    }
    let (var, nt_delta) = mutate_seq(&wt, allele, strand, up);

    let mut exon_delta = 0;
    if truthy(&ctx.tva.exon_number).is_some() || truthy(&ctx.tva.intron_number).is_none() {
        if nt_delta < 0 {
            exon_delta = if donor {
                if strand == 1 {
                    slice.0 - intron.0 + (intron.0 - slice.1 - 1).max(0)
                } else {
                    intron.1 - slice.1 + (slice.0 - intron.1 - 1).max(0)
                }
            } else if strand == 1 {
                intron.1 - slice.1 + (slice.0 - intron.1 - 1).max(0)
            } else {
                slice.0 - intron.0 + (intron.0 - slice.1 - 1).max(0)
            };
        } else {
            exon_delta = nt_delta;
        }
    }

    let sites = scan_for_splice_sites(ctx, &var, info, exon_delta)?;
    let mut cryptic: Option<(i64, f64)> = None;
    let mut rescue: Option<(i64, f64)> = None;
    for (dist, lof, mes) in sites {
        let best = if lof { &mut cryptic } else { &mut rescue };
        if best.map_or(true, |(_, m)| mes > m) {
            *best = Some((dist, mes));
        }
    }
    let mut features = Features::new();
    let push = |f: &mut Features, name: String, v: Option<f64>| {
        if let Some(v) = v {
            f.push((name, Val::Num(v)));
        }
    };
    push(
        &mut features,
        format!("CRYPTIC_{kind}_POS"),
        cryptic.map(|c| c.0 as f64),
    );
    push(
        &mut features,
        format!("CRYPTIC_{kind}_MES"),
        cryptic.map(|c| c.1),
    );
    push(
        &mut features,
        format!("RESCUE_{kind}_POS"),
        rescue.map(|c| c.0 as f64),
    );
    push(
        &mut features,
        format!("RESCUE_{kind}_MES"),
        rescue.map(|c| c.1),
    );
    let rescued = rescue.is_some_and(|(_, m)| m > cutoff);
    let lof_pos = if (donor && strand == 1) || (!donor && strand != 1) {
        exon.1
    } else {
        exon.0
    };
    Ok((features, rescued, lof_pos))
}

/// `scan_for_splice_sites` (129-151): (distance, LoF, MES) of each candidate.
fn scan_for_splice_sites(
    ctx: &Ctx,
    seq: &str,
    info: &SiteInfo,
    exon_delta: i64,
) -> R<Vec<(i64, bool, f64)>> {
    let tr = ctx.tr;
    let exon = ctx.exon(info.exon_idx)?;
    let exon_length = exon.1 - exon.0 + 1;
    let cds_dist = cds_dist_to_exon(tr, info.exon_idx);
    let leading = (3 - cds_dist.rem_euclid(3)).rem_euclid(3);
    if info.donor {
        let tailing = (exon_length - leading).rem_euclid(3);
        let next = ctx.exon(info.exon_idx + 1)?;
        let next_seq = ctx.exon_seq(next)?;
        let cc = substr_or_empty(&next_seq, 0, Some(3 - tailing)).to_string();
        scan_for_donors(ctx, seq, &cc, exon_length, exon_delta)
    } else {
        let prev = ctx.exon(info.exon_idx - 1)?;
        let prev_seq = ctx.exon_seq(prev)?;
        let cc = substr_or_empty(&prev_seq, -(3 - leading), None).to_string();
        scan_for_acceptors(ctx, seq, &cc, exon_length, exon_delta)
    }
}

/// `scan_for_donors` (154-198).
fn scan_for_donors(
    ctx: &Ctx,
    seq: &str,
    cc: &str,
    exon_length: i64,
    exon_delta: i64,
) -> R<Vec<(i64, bool, f64)>> {
    let tailing = 3 - cc.len() as i64;
    let mut stop_introduced = false;
    let origin = 200 + exon_length + exon_delta;
    let w = ctx.params.max_scan_distance;
    let start = (origin - 3 - w).max(200);
    let end = origin - 3 + w + 1;
    let mut sites = Vec::new();
    let mut i = start;
    while i < end {
        let consensus = substr_or_empty(seq, i, Some(9));
        let junc = i + 3;
        if (seq.len() as i64 - 200 - junc) < 70 {
            break;
        }
        if consensus.len() != 9 || consensus.contains('N') {
            i += 1;
            continue;
        }
        let mes = ctx.models.mes_donor(consensus)?;
        let dist = junc - origin;
        let current_exon_length = junc - 200;
        let inframe = (exon_length - current_exon_length).abs() % 3 == 0;
        let lof = if inframe {
            if dist > 0 && !stop_introduced && is_stop(substr(seq, junc - tailing - 3, Some(3))) {
                stop_introduced = true;
            }
            let codon = format!(
                "{}{cc}",
                substr_or_empty(seq, junc - tailing, Some(tailing))
            );
            stop_introduced || is_stop(Some(&codon))
        } else {
            true
        };
        sites.push((dist, lof, mes));
        i += 1;
    }
    Ok(sites)
}

/// `scan_for_acceptors` (201-245): scans backwards.
fn scan_for_acceptors(
    ctx: &Ctx,
    seq: &str,
    cc: &str,
    exon_length: i64,
    exon_delta: i64,
) -> R<Vec<(i64, bool, f64)>> {
    let leading = 3 - cc.len() as i64;
    let mut stop_introduced = false;
    let n = seq.len() as i64;
    let origin = n - 200 - (exon_length + exon_delta);
    let w = ctx.params.max_scan_distance;
    let start = (origin - 20 - w).max(200);
    let end = origin - 20 + w;
    let mut sites = Vec::new();
    let mut i = end;
    while i >= start {
        let consensus = substr_or_empty(seq, i, Some(23));
        let junc = i + 20;
        if (junc + 1 - 200) < 70 {
            break;
        }
        if consensus.len() != 23 || consensus.contains('N') {
            i -= 1;
            continue;
        }
        let mes = ctx.models.mes_acceptor(consensus)?;
        let dist = junc - origin;
        let current_exon_length = n - 200 - junc;
        let inframe = (exon_length - current_exon_length).abs() % 3 == 0;
        let lof = if inframe {
            if dist < 0 && !stop_introduced && is_stop(substr(seq, junc + leading, Some(3))) {
                stop_introduced = true;
            }
            let codon = format!("{cc}{}", substr_or_empty(seq, junc, Some(leading)));
            stop_introduced || is_stop(Some(&codon))
        } else {
            true
        };
        sites.push((dist, lof, mes));
        i -= 1;
    }
    Ok(sites)
}

/// `check_for_denovo_donor` (`de_novo_donor.pl:5-209`): (probability,
/// features, LoF, LoF position).
fn denovo_donor(ctx: &Ctx, allele: &str) -> R<Option<(f64, Features, bool, i64)>> {
    let tr = ctx.tr;
    let strand = tr.strand;
    let slice = ctx.slice();
    let alt = allele.split('/').nth(1).unwrap_or("");
    if alt == "*" {
        return Ok(None);
    }
    let number = if let Some(n) = truthy(&ctx.tva.exon_number) {
        let mut parts = n.split('/');
        let number = perl_int(parts.next().unwrap_or(""));
        if number == perl_int(parts.next().unwrap_or("")) {
            return Ok(None);
        }
        number
    } else if let Some(n) = truthy(&ctx.tva.intron_number) {
        perl_int(n.split('/').next().unwrap_or(""))
    } else {
        // the 0-based index, used below as if 1-based (upstream)
        match junctions_for_all_introns(tr, slice) {
            Some((i, ..)) => i,
            None => return Ok(None),
        }
    };
    let intron = perl_at(&tr.introns, number - 1);
    let exon = ctx.exon(number - 1)?;
    let exon_length = (exon.0 - exon.1).abs() + 1;
    let p = ctx.params;
    if p.exonic_denovo_only {
        if strand == 1 {
            if slice.0 - 6 > exon.1 {
                return Ok(None);
            }
        } else if slice.1 + 6 < exon.0 {
            return Ok(None);
        }
    }
    let max_dist = p.max_denovo_donor_distance;
    let (lb, rb) = if strand == 1 {
        if slice.0 - exon.1 > max_dist || exon.1 - slice.1 > max_dist {
            return Ok(None);
        }
        let Some(intron) = intron else {
            return died("Can't use an undefined value as a HASH reference (intron)");
        };
        (exon.0 - 200, intron.1 + 200)
    } else {
        if exon.0 - slice.1 > max_dist || slice.0 - exon.0 > max_dist {
            return Ok(None);
        }
        let Some(intron) = intron else {
            return died("Can't use an undefined value as a HASH reference (intron)");
        };
        (intron.0 - 200, exon.1 + 200)
    };
    let intron = intron.expect("checked above");
    let left = slice.0 - lb;
    let right = rb - slice.1;
    let mut wt = ctx.expand(left, right)?;
    let mut up = left;
    if strand == -1 {
        wt = reverse_complement(&wt);
        up = right;
    }
    let (var, nt_delta) = mutate_seq(&wt, allele, strand, up);
    let exon_delta = if truthy(&ctx.tva.intron_number).is_none() {
        nt_delta
    } else {
        0
    };
    let ref_junc = 200 + exon_length + exon_delta;
    let var_pos = up;
    let reference = substr_or_empty(&var, ref_junc - 3, Some(9)).to_string();
    if reference.len() != 9 || reference.contains('N') {
        return Ok(None);
    }
    let ref_mes = ctx.models.mes_donor(&reference)?;
    if ref_mes < p.weak_donor_cutoff || substr_or_empty(&reference, 3, Some(2)) != "GT" {
        return Ok(None);
    }

    let adj = if nt_delta < 0 { -1 } else { 0 } + if nt_delta > 0 { nt_delta - 1 } else { 0 };
    let fs = p.sre_flanksize;
    let motifs = &ctx.models.donor_motifs;
    let mut best_prob = 0.0;
    let mut best_mes_abs = -500.0;
    let mut best_delta: Option<i64> = None;
    let mut best_mes_delta: Option<i64> = None;
    let vlen = var.len() as i64;
    for pos in (var_pos - 8)..=(var_pos + adj) {
        let new_junc = pos + 3;
        let intron_length = vlen - 200 - new_junc;
        let current_exon_length = new_junc - 200;
        let delta = new_junc - ref_junc;
        let invalid = current_exon_length <= 0 || new_junc == ref_junc || intron_length < 70;
        if invalid || (p.exonic_denovo_only && delta > 0) {
            continue;
        }
        let alt = substr_or_empty(&var, pos, Some(9));
        if alt.len() != 9 || alt.contains('N') {
            continue;
        }
        let alt_mes = ctx.models.mes_donor(alt)?;
        if alt_mes - ref_mes < -15.0 {
            continue;
        }
        // `sort ($ref_junc, $new_junc)`: a string sort
        let (u, d) = if ref_junc.to_string() <= new_junc.to_string() {
            (ref_junc, new_junc)
        } else {
            (new_junc, ref_junc)
        };
        let lbu = (u - 3 - fs).max(0);
        let upup = substr_or_empty(&var, lbu, Some(u - 3 - lbu));
        let downup = substr_or_empty(&var, u + 6, Some(fs));
        let lbd = (d - 3 - fs).max(0);
        let updown = substr_or_empty(&var, lbd, Some(d - 3 - lbd));
        let downdown = substr_or_empty(&var, d + 6, Some(fs));
        let hits = |s: &str, k: &str| scan_seq(motifs.get(k), s) as f64;
        let mut f: HashMap<&str, f64> = HashMap::new();
        f.insert("ese", hits(updown, "ese") - hits(upup, "ese"));
        f.insert("ess", hits(updown, "ess") - hits(upup, "ess"));
        f.insert("ise", hits(downdown, "ise") - hits(downup, "ise"));
        f.insert("iss", hits(downdown, "iss") - hits(downup, "iss"));
        f.insert(
            "MESdiff",
            if new_junc > ref_junc {
                alt_mes - ref_mes
            } else {
                ref_mes - alt_mes
            },
        );
        let mut pr = ctx.models.svm.probability(&f);
        if new_junc < ref_junc {
            pr = 1.0 - pr;
        }
        if pr > best_prob {
            best_prob = pr;
            best_delta = Some(delta);
        }
        if alt_mes > best_mes_abs {
            best_mes_abs = alt_mes;
            best_mes_delta = Some(delta);
        }
    }

    let lof = match best_delta {
        Some(bd) if bd.abs() % 3 == 0 => {
            let best_junc = ref_junc + bd;
            let cds_dist = cds_dist_to_exon(tr, number - 1);
            let leading = (3 - cds_dist.rem_euclid(3)).rem_euclid(3);
            let tailing = (exon_length - leading).rem_euclid(3);
            let next = ctx.exon(number)?;
            let next_seq = ctx.exon_seq(next)?;
            let cc = substr_or_empty(&next_seq, 0, Some(3 - tailing));
            let codon = format!(
                "{}{cc}",
                substr_or_empty(&var, best_junc - tailing, Some(tailing))
            );
            let mut stop_introduced = false;
            if best_junc > ref_junc {
                let ext = substr_or_empty(&var, ref_junc - tailing, Some(bd));
                stop_introduced = scan_for_stop_codons(ext);
            }
            stop_introduced || is_stop(Some(&codon))
        }
        _ => true,
    };
    let opt = |v: Option<i64>| v.map(|x| Val::Num(x as f64)).unwrap_or(Val::Undef);
    let n = |x: i64| Val::Num(x as f64);
    let features: Features = vec![
        ("DE_NOVO_DONOR_PROB".to_string(), Val::Num(best_prob)),
        ("DE_NOVO_DONOR_POS".to_string(), opt(best_delta)),
        ("DE_NOVO_DONOR_MES".to_string(), Val::Num(best_mes_abs)),
        ("DE_NOVO_DONOR_MES_POS".to_string(), opt(best_mes_delta)),
        ("MUTANT_DONOR_MES".to_string(), Val::Num(ref_mes)),
        ("INTRON_START".to_string(), n(intron.0)),
        ("INTRON_END".to_string(), n(intron.1)),
        ("EXON_START".to_string(), n(exon.0)),
        ("EXON_END".to_string(), n(exon.1)),
    ];
    // `$exon->end + $best_delta`: undef reads as 0
    let bd = best_delta.unwrap_or(0);
    let lof_pos = if strand == 1 {
        (exon.1 + bd).min(exon.1)
    } else {
        (exon.0 - bd).max(exon.0)
    };
    Ok(Some((best_prob, features, lof, lof_pos)))
}

/// `scan_for_stop_codons` (`de_novo_donor.pl:211-219`): in frame from 0.
fn scan_for_stop_codons(seq: &str) -> bool {
    let mut pos = 0;
    while pos < seq.len() as i64 {
        if is_stop(substr(seq, pos, Some(3))) {
            return true;
        }
        pos += 3;
    }
    false
}

/// The splice-prediction block of `LoF.pm` `run` (185-234), for a genic
/// variant that is neither UTR nor stop/frameshift.
pub fn predict(ctx: &Ctx, vep_splice_lof: bool) -> R<Outcome> {
    let allele = ctx.allele();
    let mut out = Outcome {
        lof_position: -1,
        ..Outcome::default()
    };
    let (disrupting, feats, effect) = effect_on_splice(ctx, &allele, vep_splice_lof)?;
    match effect {
        Effect::None => {}
        Effect::One => {
            out.info.push(
                "ERROR:VariationFeature slice inconsistent with allele (try splitting multi-allelic sites?)"
                    .to_string(),
            );
            if vep_splice_lof {
                return died("Can't use string (\"1\") as a HASH ref while \"strict refs\" in use");
            }
        }
        Effect::Site(info) => {
            for (k, v) in feats.into_iter().flatten() {
                out.info.push(format!("{k}:{}", v.text()));
            }
            if disrupting {
                out.splice_lof = true;
                out.info.push(format!("{}_DISRUPTING", info.kind()));
                let (scan, rescued, lof_pos) = scan_alternative_sites(ctx, &info, &allele)?;
                for (k, v) in scan {
                    out.info.push(format!("{k}:{}", v.text()));
                }
                if rescued {
                    out.filters.push(format!("RESCUE_{}", info.kind()));
                } else {
                    out.lof_position = lof_pos;
                }
            } else if vep_splice_lof {
                out.filters.push(format!("NON_{}_DISRUPTING", info.kind()));
            }
        }
    }
    if !disrupting {
        if let Some((p, feats, lof, lof_pos)) = denovo_donor(ctx, &allele)? {
            if p > ctx.params.denovo_donor_cutoff {
                out.info.push("DE_NOVO_DONOR".to_string());
                out.lof_position = lof_pos;
                out.splice_lof = lof;
            }
            if p > 0.0 {
                for (k, v) in feats {
                    let entry = format!("{k}:{}", v.text());
                    if !out.info.contains(&entry) {
                        out.info.push(entry);
                    }
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn branch_points_do_not_overlap() {
        assert_eq!(branch_points("CTTAACTTTACTCTAAC"), vec![1, 6, 12]);
    }

    #[test]
    fn mutate() {
        assert_eq!(mutate_seq("AAACCC", "A/G", 1, 2), ("AAGCCC".to_string(), 0));
        assert_eq!(
            mutate_seq("AAACCC", "-/GT", 1, 3),
            ("AAAGTCCC".to_string(), 2)
        );
        assert_eq!(
            mutate_seq("AAACCC", "-/GT", -1, 3),
            ("AAAACCCC".to_string(), 2)
        );
        assert_eq!(mutate_seq("AAACCC", "AC/-", 1, 2), ("AACC".to_string(), -2));
        assert_eq!(
            mutate_seq("AAACCC", "-/GT", 1, -1),
            ("TAAACCC".to_string(), 2)
        );
    }

    #[test]
    fn hashseq_base4() {
        assert_eq!(hashseq("CAGAAGT"), 4619);
        assert_eq!(hashseq("AAA"), 0);
        assert_eq!(hashseq("TTTT"), 255);
    }

    #[test]
    fn scan_stops_with_six_left() {
        let m: HashSet<String> = ["ACGTAC", "CGTACG", "GTACGT"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        // 6-mers at 0, 1 and 2; the scan stops at i = 2 (7-mer shorter)
        assert_eq!(scan_seq(&m, "ACGTACGT"), 3);
        assert_eq!(scan_seq(&m, "ACGTAC"), 1);
    }
}
