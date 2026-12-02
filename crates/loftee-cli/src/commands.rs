//! `loftee annotate`, `strip` and `compare`.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use loftee_core::{Assembly, Fix, FixSet, Params, Resources};
use loftee_io::transcripts::TranscriptSet;
use loftee_io::transcripts::{load_gff3, load_gtf_nf_tags};
use loftee_io::vcf::{csq_field_names, strip, Annotator, LOF_FIELDS};
use loftee_resources::pack::PackResources;
use loftee_resources::{FileResources, ResourcePaths};

use crate::replay::token_changes;

pub const ANNOTATE_USAGE: &str = "\
Usage: loftee annotate --gff3 FILE --resources DIR [options] [-i IN.vcf] [-o OUT.vcf]

Adds LoF, LoF_filter, LoF_flags, LoF_info to each CSQ entry of a VCF
annotated by VEP (without the LOFTEE plugin) or fastVEP. Input and output
are VCF text, plain or gzip/bgzip (by the .gz suffix); `-` or no option is
stdin/stdout. For BCF, pipe through `bcftools view`.

Transcripts:
  --gff3 FILE            transcript models (the GFF3 VEP's cache or fastVEP used)
  --gtf FILE             cds_start_NF/cds_end_NF tags (Ensembl GTF); without it
                         they are read off the sequence, as fastVEP does
  --allow-missing        skip CSQ transcripts absent from the models (default: stop)

Contigs:
  --contig-map FILE      contig synonyms, two columns (VEP's chr_synonyms.txt), for
                         names the built-in rule does not know (chr1 = 1, chrM = MT,
                         UCSC alt/random/Un names are built in)

Pack (instead of the files below and, unless --gff3 is given, the transcript models):
  --pack DIR             a pack built by `loftee pack`; still needs --fasta

Resources (each overrides the file of the same role in --resources DIR):
  --resources DIR        directory with the files below under their usual names
  --gerp-bigwig FILE     gerp_conservation_scores.homo_sapiens.GRCh38.bw
  --gerp-file FILE       GRCh37: GERP_scores.final.sorted.txt.gz (+ .tbi)
  --conservation FILE    loftee.sql (PhyloCSF); GRCh37: phylocsf_gerp.sql
  --human-ancestor FILE  human_ancestor.fa.gz (+ .fai, .gzi)
  --fasta FILE           reference FASTA (+ .fai), required (GRCh38.fasta or
                         hs37d5.fa in --resources)
  --loftee-path DIR      a LOFTEE checkout, for the splice predictions' tables
                         (maxEntScan/, splice_data/); found in --resources DIR
                         or DIR/loftee too

Assembly:
  --assembly GRCh38|GRCh37
                         which LOFTEE to follow: the grch38 branch, or master
                         for GRCh37 (tabix GERP, gerp_exons, END_TRUNC cutoff
                         180, phylocsf_data). Default: read off the GERP file
                         and PhyloCSF table given

Run:
  -t, --threads N        threads for the records (default 1); the output keeps the
                         input's order and is the same whatever N

Behaviour:
  --compat               the plugin's exact behaviour: no fix
  --compat-<fix>         turn one fix off (see `loftee fixes`)
  --fix-<fix>            turn one fix on (after --compat, for instance)
  --check-complete-cds   upstream's check_complete_cds:true (with --compat-complete-cds)
  --vep-hgvs auto|yes|no whether the input's VEP ran with --hgvs (default: read
                         from its ##VEP-command-line); the plugin then saw indels
                         3'-shifted for PERCENTILE (fix percentile-unshifted)
  --gerp-cutoff X        gerp_end_trunc_cutoff (default -58; GRCh37 180)
  --min-intron-size N    min_intron_size (default 15)
  --skip-lof-info        skip_lof_info: no LoF_info (master's option)
  --splice-predictions, --no-splice-predictions
                         run_splice_predictions (default: on for GRCh37, as in
                         master; off for GRCh38, as in the grch38 branch). Needs
                         --loftee-path
";

/// A reader for a path: stdin for `-`, gunzip for `.gz`.
pub fn open_input(path: Option<&str>) -> Result<Box<dyn BufRead>, String> {
    match path {
        None | Some("-") => Ok(Box::new(BufReader::new(io::stdin()))),
        Some(p) => {
            let f = File::open(p).map_err(|e| format!("{p}: {e}"))?;
            if p.ends_with(".gz") {
                Ok(Box::new(BufReader::with_capacity(
                    1 << 20,
                    MultiGzDecoder::new(f),
                )))
            } else {
                Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
            }
        }
    }
}

/// A writer for a path: stdout for `-`, bgzip for `.gz`.
pub fn open_output(path: Option<&str>) -> Result<Box<dyn Write>, String> {
    match path {
        None | Some("-") => Ok(Box::new(BufWriter::new(io::stdout()))),
        Some(p) => {
            let f = File::create(p).map_err(|e| format!("{p}: {e}"))?;
            if p.ends_with(".gz") {
                Ok(Box::new(BufWriter::new(noodles_bgzf::io::Writer::new(f))))
            } else {
                Ok(Box::new(BufWriter::with_capacity(1 << 20, f)))
            }
        }
    }
}

/// `loftee annotate`.
pub fn annotate(args: &[String]) -> Result<(), String> {
    run_annotator(args, None)
}

/// `loftee explain CHROM:POS:REF:ALT [--transcript ENST...] <annotate options>`.
pub fn explain(args: &[String]) -> Result<(), String> {
    let mut rest = Vec::new();
    let (mut target, mut transcript) = (None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--transcript" => transcript = it.next().cloned(),
            x if target.is_none() && !x.starts_with('-') && x.matches(':').count() == 3 => {
                target = Some(x.to_string())
            }
            _ => rest.push(a.clone()),
        }
    }
    let target = target.ok_or(
        "usage: loftee explain CHROM:POS:REF:ALT [--transcript ID] --gff3 ... -i IN.vcf (annotate's options)",
    )?;
    run_annotator(&rest, Some((target, transcript)))
}

fn run_annotator(args: &[String], explain: Option<(String, Option<String>)>) -> Result<(), String> {
    let mut paths = ResourcePaths::default();
    let mut dir: Option<String> = None;
    let (mut gff3, mut gtf, mut input, mut output) = (None, None, None, None);
    let mut fixes = FixSet::defaults();
    let mut params = Params::default();
    let mut gerp_cutoff: Option<f64> = None;
    let mut assembly: Option<Assembly> = None;
    let mut splice_predictions: Option<bool> = None;
    let mut allow_missing = false;
    let mut vep_hgvs: Option<bool> = None;
    let mut threads: usize = 1;
    let mut pack: Option<String> = None;
    let mut it = args.iter();
    let value = |it: &mut std::slice::Iter<String>, opt: &str| {
        it.next().cloned().ok_or(format!("{opt} needs a value"))
    };
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print!("{ANNOTATE_USAGE}");
                return Ok(());
            }
            "-i" | "--input" => input = Some(value(&mut it, arg)?),
            "-o" | "--output" => output = Some(value(&mut it, arg)?),
            "--gff3" => gff3 = Some(value(&mut it, arg)?),
            "--gtf" => gtf = Some(value(&mut it, arg)?),
            "--resources" => dir = Some(value(&mut it, arg)?),
            "--pack" => pack = Some(value(&mut it, arg)?),
            "--gerp-bigwig" => paths.gerp_bigwig = Some(value(&mut it, arg)?.into()),
            "--gerp-file" => paths.gerp_tabix = Some(value(&mut it, arg)?.into()),
            "--conservation" => paths.conservation = Some(value(&mut it, arg)?.into()),
            "--human-ancestor" => paths.human_ancestor = Some(value(&mut it, arg)?.into()),
            "--fasta" => paths.reference = Some(value(&mut it, arg)?.into()),
            "--assembly" => assembly = Some(value(&mut it, arg)?.parse()?),
            "--skip-lof-info" => params.skip_lof_info = true,
            "--loftee-path" => paths.loftee_path = Some(value(&mut it, arg)?.into()),
            "--splice-predictions" => splice_predictions = Some(true),
            "--no-splice-predictions" => splice_predictions = Some(false),
            "--allow-missing" => allow_missing = true,
            "--threads" | "-t" => {
                threads = value(&mut it, arg)?
                    .parse()
                    .map_err(|_| "--threads: not a number")?
            }
            "--contig-map" => {
                let path = value(&mut it, arg)?;
                let text = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
                loftee_core::contig::load_synonyms(&text)?;
            }
            "--vep-hgvs" => {
                vep_hgvs = match value(&mut it, arg)?.as_str() {
                    "auto" => None,
                    "yes" => Some(true),
                    "no" => Some(false),
                    v => return Err(format!("--vep-hgvs: auto, yes or no, not {v}")),
                }
            }
            "--compat" => fixes = FixSet::compat(),
            "--check-complete-cds" => params.check_complete_cds = true,
            "--gerp-cutoff" => {
                gerp_cutoff = Some(
                    value(&mut it, arg)?
                        .parse()
                        .map_err(|_| "--gerp-cutoff: not a number")?,
                )
            }
            "--min-intron-size" => {
                params.min_intron_size = value(&mut it, arg)?
                    .parse()
                    .map_err(|_| "--min-intron-size: not an integer")?
            }
            other => {
                if let Some(name) = other.strip_prefix("--compat-") {
                    fixes.disable(name.parse::<Fix>().map_err(|e| e.to_string())?)
                } else if let Some(name) = other.strip_prefix("--fix-") {
                    fixes.enable(name.parse::<Fix>().map_err(|e| e.to_string())?)
                } else {
                    return Err(format!("unknown option {other}\n\n{ANNOTATE_USAGE}"));
                }
            }
        }
    }
    // `--compat` then `--compat-x` is still compat; a later `--compat` wins.
    if args.iter().any(|a| a == "--compat") {
        fixes = FixSet::compat();
    }
    if let Some(dir) = &dir {
        let found = ResourcePaths::in_dir(dir);
        // a GERP file given on the command line replaces the directory's,
        // whichever its kind
        if paths.gerp_bigwig.is_none() && paths.gerp_tabix.is_none() {
            paths.gerp_bigwig = found.gerp_bigwig;
            paths.gerp_tabix = found.gerp_tabix;
        }
        paths.conservation = paths.conservation.or(found.conservation);
        paths.human_ancestor = paths.human_ancestor.or(found.human_ancestor);
        paths.reference = paths.reference.or(found.reference);
        paths.loftee_path = paths.loftee_path.or(found.loftee_path);
    }
    if paths.reference.is_none() {
        return Err(
            "a reference FASTA is required (--fasta, or GRCh38.fasta / hs37d5.fa in --resources)"
                .into(),
        );
    }
    if pack.is_none() && gff3.is_none() {
        return Err("--gff3 (or --pack) is required".into());
    }
    if pack.is_none() && fixes.is_enabled(Fix::MissingResources) {
        let gerp = paths.gerp_bigwig.clone().or(paths.gerp_tabix.clone());
        let missing: Vec<&str> = [
            (
                "GERP file (--gerp-bigwig, or --gerp-file for GRCh37)",
                &gerp,
            ),
            ("PhyloCSF table (--conservation)", &paths.conservation),
            ("ancestor FASTA (--human-ancestor)", &paths.human_ancestor),
        ]
        .iter()
        .filter(|(_, p)| p.is_none())
        .map(|(n, _)| *n)
        .collect();
        if !missing.is_empty() {
            return Err(format!(
                "missing resources: {}. Upstream runs without them and silently drops the rules \
                 that need them; --compat-missing-resources does the same",
                missing.join(", ")
            ));
        }
    }
    params.fixes = fixes;

    let t0 = std::time::Instant::now();
    let tags = gtf
        .as_deref()
        .map(|p| load_gtf_nf_tags(Path::new(p)))
        .transpose()?;
    let (res, stored): (Loaded, Option<Vec<(String, loftee_io::transcripts::Model)>>) = match &pack
    {
        Some(dir) => {
            let reference = paths.reference.clone().unwrap();
            let (p, models) =
                PackResources::open(Path::new(dir), &reference).map_err(|e| e.to_string())?;
            (Loaded::Pack(p), Some(models))
        }
        None => (
            Loaded::Files(FileResources::open(&paths).map_err(|e| e.to_string())?),
            None,
        ),
    };
    loftee_core::contig::check_lengths(&res.contig_lengths())?;
    let found = match &res {
        Loaded::Files(f) => f.assembly()?,
        Loaded::Pack(_) => Some(Assembly::Grch38),
    };
    let assembly = match (assembly, found) {
        (Some(a), Some(f)) if a != f => {
            return Err(format!(
                "--assembly {} but the resources are LOFTEE's {} ones",
                a.name(),
                f.name()
            ))
        }
        (a, f) => a.or(f).unwrap_or_default(),
    };
    let base = Params::for_assembly(assembly);
    let params = Params {
        gerp_end_trunc_cutoff: gerp_cutoff.unwrap_or(base.gerp_end_trunc_cutoff),
        fixes: params.fixes,
        min_intron_size: params.min_intron_size,
        check_complete_cds: params.check_complete_cds,
        skip_lof_info: params.skip_lof_info,
        run_splice_predictions: splice_predictions.unwrap_or(base.run_splice_predictions),
        ..base
    };
    let resources = res.as_resources();
    if params.run_splice_predictions && resources.splice_models().is_none() {
        return Err(format!(
            "splice predictions ({}) need LOFTEE's tables: --loftee-path DIR (a LOFTEE checkout, \
             with maxEntScan/ and splice_data/), or --no-splice-predictions",
            if splice_predictions.is_some() {
                "--splice-predictions"
            } else {
                "on by default for GRCh37, as in master"
            }
        ));
    }
    let models = match (&gff3, stored) {
        (Some(gff3), _) => {
            let fetch = |chrom: &str, s: u64, e: u64| -> Result<Vec<u8>, String> {
                resources
                    .reference(chrom, s as i64, e as i64)
                    .map(String::into_bytes)
                    .map_err(|e| e.to_string())
            };
            load_gff3(Path::new(gff3), Some(fetch), tags.as_ref())?
        }
        (None, Some(stored)) => TranscriptSet::from_models(stored),
        (None, None) => unreachable!(),
    };
    eprintln!(
        "loftee: {} transcripts, resources open, {:.1?}",
        models.len(),
        t0.elapsed()
    );
    let source = match (&gff3, &res) {
        (Some(gff3), _) => format!("gff3=\"{}\"", file_name(gff3)),
        (None, Loaded::Pack(p)) => format!(
            "pack=\"{}\",models_sha256=\"{}\"",
            pack.as_deref().map(file_name).unwrap_or_default(),
            p.manifest.models_sha256
        ),
        (None, Loaded::Files(_)) => unreachable!(),
    };
    let mode_line = format!(
        "##LoF_mode=<loftee=\"{}\",assembly=\"{}\",splice_predictions=\"{}\",fixes=\"{}\",{source}>",
        env!("CARGO_PKG_VERSION"),
        params.assembly.name(),
        if params.run_splice_predictions { "on" } else { "off" },
        params.fixes.header_value(),
    );
    let annotator = Annotator {
        models: &models,
        resources,
        params,
        allow_missing,
        mode_line,
        contig_lengths: res.contig_lengths(),
        vep_hgvs,
        threads,
    };
    if let Some((target, transcript)) = explain {
        let text = annotator.explain(
            open_input(input.as_deref())?,
            &target,
            transcript.as_deref(),
        )?;
        print!("{text}");
        return Ok(());
    }
    let mut out = open_output(output.as_deref())?;
    let stats = annotator.run(open_input(input.as_deref())?, &mut out)?;
    out.flush().map_err(|e| e.to_string())?;
    drop(out);
    eprintln!(
        "loftee: {} records, {} CSQ entries, {} with LoF{}, {:.1?}",
        stats.records,
        stats.entries,
        stats.lof,
        if stats.missing > 0 {
            format!(", {} on transcripts missing from the models", stats.missing)
        } else {
            String::new()
        },
        t0.elapsed()
    );
    Ok(())
}

fn file_name(p: &str) -> String {
    PathBuf::from(p)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// `loftee strip [-i IN] [-o OUT]`.
pub fn strip_command(args: &[String]) -> Result<(), String> {
    let (mut input, mut output) = (None, None);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "-i" | "--input" => input = it.next().cloned(),
            "-o" | "--output" => output = it.next().cloned(),
            other => return Err(format!("unknown option {other}")),
        }
    }
    let mut out = open_output(output.as_deref())?;
    strip(open_input(input.as_deref())?, &mut out)?;
    out.flush().map_err(|e| e.to_string())
}

/// `loftee compare A B [--show N] [--info-as-set]`: the LoF fields of two
/// files annotated from the same input, entry by entry. Returns whether they
/// are identical. With `--info-as-set`, `LoF_info` entries are compared in
/// any order: with splice predictions, upstream writes them in Perl's hash
/// order, which changes from run to run.
pub fn compare(args: &[String]) -> Result<bool, String> {
    let mut files = Vec::new();
    let mut show = 10usize;
    let mut keyed = false;
    let mut info_as_set = false;
    let mut tolerance: Option<f64> = None;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "--show" => show = it.next().and_then(|v| v.parse().ok()).unwrap_or(10),
            "--keyed" => keyed = true,
            "--info-as-set" => info_as_set = true,
            "--tolerance" => {
                tolerance = Some(
                    it.next()
                        .and_then(|v| v.parse().ok())
                        .ok_or("--tolerance needs a number")?,
                )
            }
            f => files.push(f.to_string()),
        }
    }
    let [a, b] = files.as_slice() else {
        return Err(
            "usage: loftee compare A.vcf B.vcf [--keyed] [--info-as-set] [--tolerance REL] [--show N]"
                .into(),
        );
    };
    let sorted_info = |s: &str| -> String {
        let mut t: Vec<&str> = s.split('&').collect();
        t.sort_unstable();
        t.join("&")
    };
    if keyed {
        return compare_keyed(a, b, show);
    }
    let mut ra = Side::open(a)?;
    let mut rb = Side::open(b)?;
    let (mut entries, mut equal, mut shown) = (0u64, 0u64, 0usize);
    let mut field_diffs = [0u64; 4];
    let mut changes: BTreeMap<String, u64> = BTreeMap::new();
    loop {
        let (la, lb) = (ra.next_record()?, rb.next_record()?);
        let (la, lb) = match (la, lb) {
            (None, None) => break,
            (Some(x), Some(y)) => (x, y),
            _ => return Err("the files have different numbers of records".into()),
        };
        if la.key != lb.key || la.entries.len() != lb.entries.len() {
            return Err(format!("records differ: {} / {}", la.key, lb.key));
        }
        for (ea, eb) in la.entries.iter().zip(&lb.entries) {
            if ea.0 != eb.0 {
                return Err(format!("{}: entries differ: {} / {}", la.key, ea.0, eb.0));
            }
            entries += 1;
            let mut same = true;
            for k in 0..4 {
                let (fa, fb) = if k == 3 && info_as_set {
                    (sorted_info(&ea.1[k]), sorted_info(&eb.1[k]))
                } else {
                    (ea.1[k].clone(), eb.1[k].clone())
                };
                let close = k == 3 && tolerance.is_some_and(|t| info_close(&ea.1[k], &eb.1[k], t));
                if fa != fb && !close {
                    same = false;
                    field_diffs[k] += 1;
                    for c in token_changes(&fa, &fb) {
                        *changes.entry(format!("{} {c}", LOF_FIELDS[k])).or_default() += 1;
                    }
                }
            }
            if same {
                equal += 1;
            } else if shown < show {
                shown += 1;
                eprintln!("{} {}\n  A {:?}\n  B {:?}", la.key, ea.0, ea.1, eb.1);
            }
        }
    }
    println!(
        "{entries} CSQ entries, {equal} equal; differ: {} LoF, {} LoF_filter, {} LoF_flags, {} LoF_info",
        field_diffs[0], field_diffs[1], field_diffs[2], field_diffs[3]
    );
    for (c, n) in &changes {
        println!("  {n:>9}  {c}");
    }
    Ok(entries == equal && entries > 0)
}

/// Whether two `LoF_info` fields hold the same entries, in any order, with
/// numbers of the same key within `rel` of each other (relative).
fn info_close(a: &str, b: &str, rel: f64) -> bool {
    let entries = |s: &str| -> Vec<(String, String)> {
        let mut v: Vec<(String, String)> = s
            .split('&')
            .map(|t| match t.split_once(':') {
                Some((k, x)) => (k.to_string(), x.to_string()),
                None => (t.to_string(), String::new()),
            })
            .collect();
        v.sort();
        v
    };
    let (ea, eb) = (entries(a), entries(b));
    ea.len() == eb.len()
        && ea.iter().zip(&eb).all(|((ka, xa), (kb, xb))| {
            ka == kb
                && (xa == xb
                    || match (xa.parse::<f64>(), xb.parse::<f64>()) {
                        (Ok(x), Ok(y)) => (x - y).abs() <= rel * x.abs().max(y.abs()),
                        _ => false,
                    })
        })
}

/// One record: `CHROM:POS:REF:ALT`, and per CSQ entry (Allele|Feature, LoF fields).
struct Rec {
    key: String,
    entries: Vec<(String, [String; 4])>,
}

struct Side {
    lines: Box<dyn BufRead>,
    idx: Option<([usize; 4], usize, usize)>,
}

impl Side {
    fn open(path: &str) -> Result<Self, String> {
        let mut lines = open_input(Some(path))?;
        let mut line = String::new();
        let mut idx = None;
        loop {
            line.clear();
            if lines.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
                break;
            }
            if line.starts_with("##INFO=<ID=CSQ,") {
                let names = csq_field_names(line.trim_end())?;
                let pos = |n: &str| names.iter().position(|f| f == n);
                let lof = LOF_FIELDS.map(|f| pos(f).unwrap_or(usize::MAX));
                if lof.contains(&usize::MAX) {
                    return Err(format!("{path}: the CSQ has no LoF fields"));
                }
                idx = Some((lof, pos("Allele").unwrap_or(0), pos("Feature").unwrap_or(0)));
            }
            if line.starts_with("#CHROM") {
                break;
            }
        }
        if idx.is_none() {
            return Err(format!("{path}: no CSQ header line"));
        }
        Ok(Side { lines, idx })
    }

    fn next_record(&mut self) -> Result<Option<Rec>, String> {
        let mut line = String::new();
        if self.lines.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            return Ok(None);
        }
        let (lof, allele, feature) = self.idx.unwrap();
        let cols: Vec<&str> = line.trim_end_matches('\n').splitn(9, '\t').collect();
        let key = format!("{}:{}:{}:{}", cols[0], cols[1], cols[3], cols[4]);
        let mut entries = Vec::new();
        if let Some(csq) = cols
            .get(7)
            .and_then(|i| i.split(';').find_map(|x| x.strip_prefix("CSQ=")))
        {
            for e in csq.split(',') {
                let f: Vec<&str> = e.split('|').collect();
                let g = |i: usize| f.get(i).copied().unwrap_or("").to_string();
                entries.push((
                    format!("{}|{}", g(allele), g(feature)),
                    [g(lof[0]), g(lof[1]), g(lof[2]), g(lof[3])],
                ));
            }
        }
        Ok(Some(Rec { key, entries }))
    }
}

/// One CSQ entry for the keyed comparison: the fields that decide LOFTEE's
/// inputs, and the LoF fields.
#[derive(Debug, Clone, PartialEq, Eq)]
struct KeyedEntry {
    inputs: [String; 4],
    lof: [String; 4],
}

/// Reads every CSQ entry of a file, keyed by CHROM:POS:REF:ALT, allele and
/// unversioned transcript.
fn read_keyed(path: &str) -> Result<HashMap<(String, String), KeyedEntry>, String> {
    let mut lines = open_input(Some(path))?;
    let mut line = String::new();
    let mut idx: Option<Vec<usize>> = None;
    let mut out = HashMap::new();
    loop {
        line.clear();
        if lines.read_line(&mut line).map_err(|e| e.to_string())? == 0 {
            break;
        }
        if line.starts_with("##INFO=<ID=CSQ,") {
            let names = csq_field_names(line.trim_end())?;
            let pos = |n: &str| {
                names
                    .iter()
                    .position(|f| f == n)
                    .ok_or(format!("{path}: CSQ has no {n}"))
            };
            idx = Some(vec![
                pos("Allele")?,
                pos("Feature")?,
                pos("Consequence")?,
                pos("EXON")?,
                pos("INTRON")?,
                pos("CDS_position")?,
                pos("LoF")?,
                pos("LoF_filter")?,
                pos("LoF_flags")?,
                pos("LoF_info")?,
            ]);
            continue;
        }
        if line.starts_with('#') {
            continue;
        }
        let idx = idx.as_ref().ok_or(format!("{path}: no CSQ header line"))?;
        let cols: Vec<&str> = line.trim_end_matches('\n').splitn(9, '\t').collect();
        let key = format!(
            "{}:{}:{}:{}",
            loftee_core::contig::canonical(cols[0]),
            cols[1],
            cols[3],
            cols[4]
        );
        let Some(csq) = cols
            .get(7)
            .and_then(|i| i.split(';').find_map(|x| x.strip_prefix("CSQ=")))
        else {
            continue;
        };
        for e in csq.split(',') {
            let f: Vec<&str> = e.split('|').collect();
            let g = |i: usize| f.get(idx[i]).copied().unwrap_or("").to_string();
            let feature = g(1);
            if !feature.starts_with("ENS") {
                continue;
            }
            let tx = feature.split('.').next().unwrap_or("").to_string();
            let entry = KeyedEntry {
                inputs: [
                    g(2),
                    g(3),
                    g(4),
                    g(5).split('/').next().unwrap_or("").to_string(),
                ],
                lof: [g(6), g(7), g(8), g(9)],
            };
            out.insert((key.clone(), format!("{}|{tx}", g(0))), entry);
        }
    }
    Ok(out)
}

/// `loftee compare --keyed A B`: two files annotated from the same variants
/// by different annotators (VEP and fastVEP), matched by variant, allele and
/// transcript. LoF differences are split by whether the annotators gave
/// LOFTEE the same inputs (consequence, exon, intron, CDS position).
fn compare_keyed(a: &str, b: &str, show: usize) -> Result<bool, String> {
    let ka = read_keyed(a)?;
    let kb = read_keyed(b)?;
    let lof = |e: &KeyedEntry| !e.lof[0].is_empty();
    let only_a = ka
        .iter()
        .filter(|(k, e)| lof(e) && !kb.contains_key(*k))
        .count();
    let only_b = kb
        .iter()
        .filter(|(k, e)| lof(e) && !ka.contains_key(*k))
        .count();
    let (mut both, mut equal, mut same_inputs, mut other_inputs, mut shown) = (0, 0, 0, 0, 0);
    let mut changes: BTreeMap<String, u64> = BTreeMap::new();
    let mut input_changes: BTreeMap<String, u64> = BTreeMap::new();
    let mut keys: Vec<&(String, String)> = ka.keys().collect();
    keys.sort();
    for k in keys {
        let ea = &ka[k];
        let Some(eb) = kb.get(k) else { continue };
        if !lof(ea) && !lof(eb) {
            continue;
        }
        both += 1;
        if ea.lof == eb.lof {
            equal += 1;
            continue;
        }
        let same = ea.inputs == eb.inputs;
        if same {
            same_inputs += 1;
            if shown < show {
                shown += 1;
                eprintln!(
                    "same inputs, LoF differs: {} {}\n  A {:?}\n  B {:?}",
                    k.0, k.1, ea, eb
                );
            }
        } else {
            other_inputs += 1;
            let names = ["Consequence", "EXON", "INTRON", "CDS_position"];
            let what: Vec<&str> = (0..4)
                .filter(|&i| ea.inputs[i] != eb.inputs[i])
                .map(|i| names[i])
                .collect();
            let detail = if ea.inputs[0] != eb.inputs[0] {
                format!(": {} -> {}", ea.inputs[0], eb.inputs[0])
            } else {
                String::new()
            };
            *input_changes
                .entry(format!("{}{detail}", what.join("+")))
                .or_default() += 1;
        }
        for (i, name) in LOF_FIELDS.iter().enumerate() {
            for c in token_changes(&ea.lof[i], &eb.lof[i]) {
                let tag = if same { "same inputs" } else { "inputs differ" };
                *changes.entry(format!("{tag}: {name} {c}")).or_default() += 1;
            }
        }
    }
    println!(
        "LoF entries: {both} in both ({equal} equal, {same_inputs} differ with the same inputs, \
         {other_inputs} differ where the annotators disagree), {only_a} only in A, {only_b} only in B"
    );
    for (c, n) in &input_changes {
        println!("  {n:>9}  inputs differ: {c}");
    }
    for (c, n) in &changes {
        println!("  {n:>9}  {c}");
    }
    Ok(same_inputs == 0)
}

/// The resources of a run: the original files, or a pack.
enum Loaded {
    Files(FileResources),
    Pack(PackResources),
}

impl Loaded {
    fn as_resources(&self) -> &(dyn Resources + Sync) {
        match self {
            Loaded::Files(f) => f,
            Loaded::Pack(p) => p,
        }
    }

    fn contig_lengths(&self) -> Vec<loftee_core::contig::Lengths> {
        match self {
            Loaded::Files(f) => f.contig_lengths(),
            Loaded::Pack(p) => p.contig_lengths(),
        }
    }
}

pub const PACK_USAGE: &str = "\
Usage: loftee pack --gff3 FILE [--gff3 FILE...] [--gtf FILE] --fasta FILE
                   (--resources DIR | --gerp-bigwig F --conservation F --human-ancestor F)
                   -o PACK_DIR [--threads N]

Cuts LOFTEE's data files down to the positions one transcript set can ask for:
GERP over the exons of its protein-coding transcripts, the ancestral bases of
their coding sequences and essential splice sites, the PhyloCSF table, and the
transcript models. `loftee annotate --pack PACK_DIR --fasta FILE` then needs
neither the 13 GB of data nor the GFF3.

LOFTEE's files are the same for every Ensembl release; which bases are coding
is not. Build a pack for each transcript set (GFF3) you annotate with; a pack
refuses a position it does not cover rather than give a wrong value. Extra
--gff3 files widen the coverage (one pack for several releases); the first one
gives the stored transcript models.

  --gff3 FILE            transcript set (Ensembl GFF3, as fastVEP reads it)
  --gtf FILE             cds_start_NF/cds_end_NF tags for the first GFF3
  --fasta FILE           reference FASTA (+ .fai): CDS lengths of the models
  --resources DIR        LOFTEE's files under their usual names, or one by one:
  --gerp-bigwig FILE     gerp_conservation_scores.homo_sapiens.GRCh38.bw
  --conservation FILE    loftee.sql
  --human-ancestor FILE  human_ancestor.fa.gz (+ .fai, .gzi)
  -o, --output DIR       the pack directory
  -t, --threads N        threads for cutting the GERP data and downloading (default 4)

Downloads (into --download-dir, default ./loftee-downloads):
  --download             fetch LOFTEE's data files from their public host into the
                         download directory once (13 GB; parallel chunks, resumable,
                         checked against known sha256 sums), then pack from them;
                         later packs reuse them
  --data-url URL         that host (default the LOFTEE README's,
                         https://personal.broadinstitute.org/konradk/loftee_data/GRCh38)
  --ensembl-release N    fetch Homo_sapiens.GRCh38.N.gff3.gz and .gtf.gz from
                         ftp.ensembl.org, as --gff3 and --gtf
  --gencode-basic        keep only the GENCODE-basic transcripts (VEP's
                         --gencode_basic) and write that GFF3 too, for fastVEP
";

/// LOFTEE's data files on its public host, with the sha256 of the copies
/// production uses (resources/SHA256SUMS); `loftee.sql` is checked after
/// decompression.
const LOFTEE_FILES: [(&str, Option<&str>); 4] = [
    (
        "gerp_conservation_scores.homo_sapiens.GRCh38.bw",
        Some("8801e57ce8effbef9248b122caee16da338bfa8319dd41392c9ce4e58ea6cfe8"),
    ),
    (
        "human_ancestor.fa.gz",
        Some("624b0e0f8e1c4e7c8639edf17df03f213621d1f56f6fa1c8025fad56082b157b"),
    ),
    (
        "human_ancestor.fa.gz.fai",
        Some("703e9a2011886f90679e99d0333ca91afc81df726db91c76d57b9e2d6f182ec5"),
    ),
    (
        "human_ancestor.fa.gz.gzi",
        Some("a31e4ee63e519a0da4a8e2750dabbca177129b7f312b2a993c17a99981e6a3bf"),
    ),
];
const LOFTEE_SQL_SHA256: &str = "22e214f1513d67682602b5915dfd220ea9d8360448f0de0b8db72c49bf03649a";

fn say(msg: &str) {
    eprintln!("loftee pack: {msg}");
}

/// Downloads a URL to a file (if not there yet), in parallel chunks.
fn download(url: &str, dst: &Path, threads: usize, sha256: Option<&str>) -> Result<(), String> {
    loftee_resources::http::download(url, dst, threads, sha256, &say)
        .map_err(|e| format!("{url}: {e}"))
}

/// `loftee pack`.
pub fn pack_command(args: &[String]) -> Result<(), String> {
    use loftee_resources::pack::{build, coverage, BuildInputs, Manifest, SourceInfo};
    use loftee_resources::{Fasta, PhyloCsf};

    let mut gff3s: Vec<String> = Vec::new();
    let (mut gtf, mut fasta, mut dir, mut output) = (None, None, None, None);
    let mut paths = ResourcePaths::default();
    let mut threads = 4usize;
    let mut remote = false;
    let mut data_url = "https://personal.broadinstitute.org/konradk/loftee_data/GRCh38".to_string();
    let mut download_dir = PathBuf::from("loftee-downloads");
    let mut release: Option<u32> = None;
    let mut basic_only = false;
    let mut it = args.iter();
    let value = |it: &mut std::slice::Iter<String>, opt: &str| {
        it.next().cloned().ok_or(format!("{opt} needs a value"))
    };
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "-h" | "--help" => {
                print!("{PACK_USAGE}");
                return Ok(());
            }
            "--gff3" => gff3s.push(value(&mut it, arg)?),
            "--gtf" => gtf = Some(value(&mut it, arg)?),
            "--fasta" => fasta = Some(value(&mut it, arg)?),
            "--resources" => dir = Some(value(&mut it, arg)?),
            "--gerp-bigwig" => paths.gerp_bigwig = Some(value(&mut it, arg)?.into()),
            "--conservation" => paths.conservation = Some(value(&mut it, arg)?.into()),
            "--human-ancestor" => paths.human_ancestor = Some(value(&mut it, arg)?.into()),
            "-o" | "--output" => output = Some(value(&mut it, arg)?),
            "-t" | "--threads" => {
                threads = value(&mut it, arg)?
                    .parse()
                    .map_err(|_| "--threads: not a number")?
            }
            "--download" => remote = true,
            "--data-url" => data_url = value(&mut it, arg)?.trim_end_matches('/').to_string(),
            "--download-dir" => download_dir = value(&mut it, arg)?.into(),
            "--ensembl-release" => {
                release = Some(
                    value(&mut it, arg)?
                        .parse()
                        .map_err(|_| "--ensembl-release: a number, e.g. 112")?,
                )
            }
            "--gencode-basic" => basic_only = true,
            other => return Err(format!("unknown option {other}\n\n{PACK_USAGE}")),
        }
    }
    if let Some(dir) = &dir {
        let found = ResourcePaths::in_dir(dir);
        paths.gerp_bigwig = paths.gerp_bigwig.or(found.gerp_bigwig);
        paths.gerp_tabix = paths.gerp_tabix.or(found.gerp_tabix);
        paths.conservation = paths.conservation.or(found.conservation);
        paths.human_ancestor = paths.human_ancestor.or(found.human_ancestor);
        if fasta.is_none() {
            fasta = found.reference.map(|p| p.to_string_lossy().into_owned());
        }
    }
    let output = output.ok_or("-o PACK_DIR is required")?;
    let fasta = fasta.ok_or("--fasta is required")?;
    if remote || release.is_some() || basic_only {
        std::fs::create_dir_all(&download_dir)
            .map_err(|e| format!("{}: {e}", download_dir.display()))?;
    }
    if let Some(n) = release {
        let base = format!("https://ftp.ensembl.org/pub/release-{n}");
        let gff = download_dir.join(format!("Homo_sapiens.GRCh38.{n}.gff3.gz"));
        let gtf_file = download_dir.join(format!("Homo_sapiens.GRCh38.{n}.gtf.gz"));
        download(
            &format!("{base}/gff3/homo_sapiens/Homo_sapiens.GRCh38.{n}.gff3.gz"),
            &gff,
            1,
            None,
        )?;
        download(
            &format!("{base}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{n}.gtf.gz"),
            &gtf_file,
            1,
            None,
        )?;
        gff3s.insert(0, gff.to_string_lossy().into_owned());
        gtf = gtf.or(Some(gtf_file.to_string_lossy().into_owned()));
    }
    if gff3s.is_empty() {
        return Err("--gff3 (or --ensembl-release) is required".into());
    }
    if basic_only {
        let src = PathBuf::from(&gff3s[0]);
        let name = file_name(&gff3s[0]).replace(".gff3", ".basic.gff3");
        let name = if name.ends_with(".gz") {
            name
        } else {
            format!("{name}.gz")
        };
        let dst = download_dir.join(name);
        let (kept, total) = loftee_io::transcripts::filter_gencode_basic(&src, &dst)?;
        eprintln!(
            "loftee pack: {kept} of {total} transcripts are GENCODE basic: {} (give it to fastVEP too)",
            dst.display()
        );
        gff3s[0] = dst.to_string_lossy().into_owned();
    }
    let need = |p: &Option<PathBuf>, what: &str| -> Result<PathBuf, String> {
        p.clone().ok_or(format!(
            "{what} is required (or --resources DIR, or --download)"
        ))
    };
    if remote {
        for (name, sha) in LOFTEE_FILES {
            download(
                &format!("{data_url}/{name}"),
                &download_dir.join(name),
                threads,
                sha,
            )?;
        }
        let sql_gz = download_dir.join("loftee.sql.gz");
        let sql = download_dir.join("loftee.sql");
        if !sql.exists() {
            download(&format!("{data_url}/loftee.sql.gz"), &sql_gz, 1, None)?;
            let mut gz = flate2::read::GzDecoder::new(
                std::fs::File::open(&sql_gz).map_err(|e| format!("{}: {e}", sql_gz.display()))?,
            );
            let tmp = sql.with_extension("part");
            let mut out =
                std::fs::File::create(&tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
            std::io::copy(&mut gz, &mut out).map_err(|e| format!("{}: {e}", sql.display()))?;
            let got = loftee_resources::http::sha256_file(&tmp).map_err(|e| e.to_string())?;
            if got != LOFTEE_SQL_SHA256 {
                return Err(format!(
                    "{}: sha256 {got}, expected {LOFTEE_SQL_SHA256}",
                    tmp.display()
                ));
            }
            std::fs::rename(&tmp, &sql).map_err(|e| format!("{}: {e}", sql.display()))?;
        }
        paths.gerp_bigwig = Some(download_dir.join(LOFTEE_FILES[0].0));
        paths.human_ancestor = Some(download_dir.join(LOFTEE_FILES[1].0));
        paths.conservation = Some(sql);
    }
    let sql_path = need(&paths.conservation, "--conservation")?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build_global()
        .map_err(|e| e.to_string())?;

    let t0 = std::time::Instant::now();
    let reference = FileResources::open(&ResourcePaths {
        reference: Some(PathBuf::from(&fasta)),
        ..Default::default()
    })
    .map_err(|e| e.to_string())?;
    let fetch = |chrom: &str, s: u64, e: u64| -> Result<Vec<u8>, String> {
        reference
            .reference(chrom, s as i64, e as i64)
            .map(String::into_bytes)
            .map_err(|e| e.to_string())
    };
    let tags = gtf
        .as_deref()
        .map(|p| load_gtf_nf_tags(Path::new(p)))
        .transpose()?;
    let models = load_gff3(Path::new(&gff3s[0]), Some(fetch), tags.as_ref())?;
    let stored: Vec<(String, loftee_io::transcripts::Model)> = models
        .sorted()
        .into_iter()
        .map(|(id, m)| (id.to_string(), m.clone()))
        .collect();
    let mut sets: Vec<Vec<(String, loftee_core::Transcript)>> = vec![stored
        .iter()
        .map(|(id, m)| (id.clone(), m.transcript.clone()))
        .collect()];
    for extra in &gff3s[1..] {
        let set = load_gff3(
            Path::new(extra),
            None::<fn(&str, u64, u64) -> Result<Vec<u8>, String>>,
            None,
        )?;
        sets.push(
            set.sorted()
                .into_iter()
                .map(|(id, m)| (id.to_string(), m.transcript.clone()))
                .collect(),
        );
    }
    let refs: Vec<&[(String, loftee_core::Transcript)]> = sets.iter().map(Vec::as_slice).collect();
    let (gerp_regions, ancestor_regions) = coverage(&refs);
    eprintln!(
        "loftee pack: {} transcripts read, {} transcript set(s), {:.1?}",
        stored.len(),
        gff3s.len(),
        t0.elapsed()
    );

    if paths.gerp_bigwig.is_none() && paths.gerp_tabix.is_some() {
        return Err("packs are GRCh38-only for now: annotate GRCh37 from the files".into());
    }
    let gerp_path = need(&paths.gerp_bigwig, "--gerp-bigwig")?;
    let anc_path = need(&paths.human_ancestor, "--human-ancestor")?;
    let bigwig = loftee_kent::BigWig::open(&gerp_path).map_err(|e| e.to_string())?;
    let ancestor = Fasta::open(&anc_path).map_err(|e| e.to_string())?;
    let fsize = |p: &Path| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0);
    let (gerp_name, anc_name) = (
        file_name(&gerp_path.to_string_lossy()),
        file_name(&anc_path.to_string_lossy()),
    );
    let (gerp_size, anc_size) = (fsize(&gerp_path), fsize(&anc_path));
    let phylocsf = PhyloCsf::open(&sql_path).map_err(|e| e.to_string())?;
    let size = |p: &Path| std::fs::metadata(p).map(|m| m.len()).unwrap_or(0);
    let manifest = Manifest {
        format: 0,
        loftee: env!("CARGO_PKG_VERSION").to_string(),
        transcript_sets: gff3s.iter().map(|g| file_name(g)).collect(),
        gtf: gtf.as_deref().map(file_name),
        transcripts: 0,
        models_sha256: String::new(),
        sources: vec![
            SourceInfo {
                role: "gerp".into(),
                location: gerp_name,
                size: gerp_size,
            },
            SourceInfo {
                role: "ancestor".into(),
                location: anc_name,
                size: anc_size,
            },
            SourceInfo {
                role: "phylocsf".into(),
                location: file_name(&sql_path.to_string_lossy()),
                size: size(&sql_path),
            },
        ],
        gerp_bases: 0,
        ancestor_bases: 0,
        gerp_zoom_gaps: Vec::new(),
    };
    let progress = |chrom: &str| eprint!(" {chrom}");
    eprint!("loftee pack: GERP");
    let manifest = build(
        Path::new(&output),
        BuildInputs {
            models: stored,
            gerp_regions,
            ancestor_regions,
            gerp: &bigwig,
            ancestor: &ancestor,
            phylocsf: &phylocsf,
            manifest,
        },
        &progress,
    )
    .map_err(|e| e.to_string())?;
    eprintln!();
    let files: Vec<String> = [
        "models.bin.zst",
        "gerp.bin.zst",
        "ancestor.bin.zst",
        "phylocsf.bin.zst",
    ]
    .iter()
    .map(|f| {
        let n = size(&Path::new(&output).join(f));
        format!("{f} {:.1} MB", n as f64 / 1e6)
    })
    .collect();
    if let Some(first) = manifest.gerp_zoom_gaps.first() {
        eprintln!(
            "loftee pack: warning: the GERP file's own zoom index cannot be read at {} exon region(s), \
             from {first} (listed in manifest.json); a query that needs it there fails, as on the file",
            manifest.gerp_zoom_gaps.len()
        );
    }
    eprintln!(
        "loftee pack: {} MiB of the GERP file ({:.1} GB) and {} MiB of the ancestor file ({:.2} GB) used",
        bigwig.pages_touched(),
        manifest.sources[0].size as f64 / 1e9,
        ancestor.pages_touched(),
        manifest.sources[1].size as f64 / 1e9
    );
    eprintln!(
        "loftee pack: {} transcripts, GERP over {:.1} Mb, ancestor over {:.1} Mb, {:.1?}\n  {}",
        manifest.transcripts,
        manifest.gerp_bases as f64 / 1e6,
        manifest.ancestor_bases as f64 / 1e6,
        t0.elapsed(),
        files.join(", ")
    );
    Ok(())
}

/// `loftee fetch URL DST [--sha256 HEX] [--threads N]`: the downloader of
/// `pack --download` on its own (parallel chunks, resumable, checked).
pub fn fetch_command(args: &[String]) -> Result<(), String> {
    let (mut pos, mut sha, mut threads) = (Vec::new(), None, 4usize);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--sha256" => sha = it.next().cloned(),
            "--threads" | "-t" => {
                threads = it
                    .next()
                    .and_then(|v| v.parse().ok())
                    .ok_or("--threads N")?
            }
            _ => pos.push(a.clone()),
        }
    }
    let [url, dst] = pos.as_slice() else {
        return Err("usage: loftee fetch URL DST [--sha256 HEX] [--threads N]".into());
    };
    download(url, Path::new(dst), threads, sha.as_deref())
}
