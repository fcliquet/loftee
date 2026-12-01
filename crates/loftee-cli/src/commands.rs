//! `loftee annotate`, `strip` and `compare`.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use loftee_core::{Fix, FixSet, Params, Resources};
use loftee_io::transcripts::{load_gff3, load_gtf_nf_tags};
use loftee_io::vcf::{csq_field_names, strip, Annotator, LOF_FIELDS};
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

Resources (each overrides the file of the same role in --resources DIR):
  --resources DIR        directory with the files below under their usual names
  --gerp-bigwig FILE     gerp_conservation_scores.homo_sapiens.GRCh38.bw
  --conservation FILE    loftee.sql (PhyloCSF)
  --human-ancestor FILE  human_ancestor.fa.gz (+ .fai, .gzi)
  --fasta FILE           reference FASTA (+ .fai), required

Behaviour:
  --compat               the plugin's exact behaviour: no fix
  --compat-<fix>         turn one fix off (see `loftee fixes`)
  --fix-<fix>            turn one fix on (after --compat, for instance)
  --check-complete-cds   upstream's check_complete_cds:true (with --compat-complete-cds)
  --vep-hgvs auto|yes|no whether the input's VEP ran with --hgvs (default: read
                         from its ##VEP-command-line); the plugin then saw indels
                         3'-shifted for PERCENTILE (fix percentile-unshifted)
  --gerp-cutoff X        gerp_end_trunc_cutoff (default -58)
  --min-intron-size N    min_intron_size (default 15)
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
    let mut allow_missing = false;
    let mut vep_hgvs: Option<bool> = None;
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
            "--gerp-bigwig" => paths.gerp_bigwig = Some(value(&mut it, arg)?.into()),
            "--conservation" => paths.conservation = Some(value(&mut it, arg)?.into()),
            "--human-ancestor" => paths.human_ancestor = Some(value(&mut it, arg)?.into()),
            "--fasta" => paths.reference = Some(value(&mut it, arg)?.into()),
            "--allow-missing" => allow_missing = true,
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
                params.gerp_end_trunc_cutoff = value(&mut it, arg)?
                    .parse()
                    .map_err(|_| "--gerp-cutoff: not a number")?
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
        paths.gerp_bigwig = paths.gerp_bigwig.or(found.gerp_bigwig);
        paths.conservation = paths.conservation.or(found.conservation);
        paths.human_ancestor = paths.human_ancestor.or(found.human_ancestor);
        paths.reference = paths.reference.or(found.reference);
    }
    let gff3 = gff3.ok_or("--gff3 is required")?;
    if paths.reference.is_none() {
        return Err(
            "a reference FASTA is required (--fasta, or GRCh38.fasta in --resources)".into(),
        );
    }
    if fixes.is_enabled(Fix::MissingResources) {
        let missing: Vec<&str> = [
            ("GERP bigWig (--gerp-bigwig)", &paths.gerp_bigwig),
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
    let res = FileResources::open(&paths).map_err(|e| e.to_string())?;
    loftee_core::contig::check_lengths(&res.contig_lengths())?;
    let fetch = |chrom: &str, s: u64, e: u64| -> Result<Vec<u8>, String> {
        res.reference(chrom, s as i64, e as i64)
            .map(String::into_bytes)
            .map_err(|e| e.to_string())
    };
    let tags = gtf
        .as_deref()
        .map(|p| load_gtf_nf_tags(Path::new(p)))
        .transpose()?;
    let models = load_gff3(Path::new(&gff3), Some(fetch), tags.as_ref())?;
    eprintln!(
        "loftee: {} transcripts, resources open, {:.1?}",
        models.len(),
        t0.elapsed()
    );
    let mode_line = format!(
        "##LoF_mode=<loftee=\"{}\",assembly=\"GRCh38\",fixes=\"{}\",gff3=\"{}\">",
        env!("CARGO_PKG_VERSION"),
        params.fixes.header_value(),
        file_name(&gff3)
    );
    let annotator = Annotator {
        models: &models,
        resources: &res,
        params,
        allow_missing,
        mode_line,
        contig_lengths: res.contig_lengths(),
        vep_hgvs,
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

/// `loftee compare A B [--show N]`: the LoF fields of two files annotated
/// from the same input, entry by entry. Returns whether they are identical.
pub fn compare(args: &[String]) -> Result<bool, String> {
    let mut files = Vec::new();
    let mut show = 10usize;
    let mut keyed = false;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "--show" => show = it.next().and_then(|v| v.parse().ok()).unwrap_or(10),
            "--keyed" => keyed = true,
            f => files.push(f.to_string()),
        }
    }
    let [a, b] = files.as_slice() else {
        return Err("usage: loftee compare A.vcf B.vcf [--keyed] [--show N]".into());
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
                if ea.1[k] != eb.1[k] {
                    same = false;
                    field_diffs[k] += 1;
                    for c in token_changes(&ea.1[k], &eb.1[k]) {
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
