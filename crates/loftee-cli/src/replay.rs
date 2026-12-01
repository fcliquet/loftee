//! `loftee oracle-replay`: the rules and resources against the oracle's own
//! inputs.
//!
//! The oracle's golden files hold, per LoF row, what the plugin read from the
//! Ensembl API (LoFProbe): the variation feature, the TranscriptVariation
//! numbers and the transcript geometry. Replaying them through the rules
//! tests the rules and the resource readers apart from transcript reading
//! and CSQ parsing (Mode A tests those). Every row must come out identical.
//!
//! It also checks the reference-derived inputs the rules compute themselves
//! (intron motifs, the 9-bp NAGNAG context) against what VEP saw.

use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use loftee_core::annotation::Separator;
use loftee_core::contig::canonical;
use loftee_core::rules::reverse_complement;
use loftee_core::{
    annotate, FixSet, Params, RecordState, Resources, Transcript, TvAllele, VariationFeature,
};
use loftee_resources::{FileResources, ResourcePaths};

/// Options of one replay.
pub struct ReplayOptions {
    /// Golden prefixes (`oracle/golden/panel_chr21_22`).
    pub prefixes: Vec<String>,
    /// Resource directory.
    pub resources: String,
    /// Fixes in force (compat for the oracle).
    pub fixes: FixSet,
    /// How many differences to print.
    pub show: usize,
    /// `min_intron_size` (canary: change it and the replay must fail).
    pub min_intron_size: i64,
    /// `gerp_end_trunc_cutoff` (canary likewise).
    pub gerp_end_trunc_cutoff: f64,
}

type Table = (HashMap<String, usize>, Vec<Vec<String>>);

fn read_table(path: &str) -> Result<Table, String> {
    let file = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let reader = BufReader::new(MultiGzDecoder::new(file));
    let mut lines = reader.lines();
    let header = lines
        .next()
        .ok_or_else(|| format!("{path}: empty"))?
        .map_err(|e| format!("{path}: {e}"))?;
    let cols = header
        .split('\t')
        .enumerate()
        .map(|(i, c)| (c.to_string(), i))
        .collect();
    let mut rows = Vec::new();
    for line in lines {
        let line = line.map_err(|e| format!("{path}: {e}"))?;
        rows.push(line.split('\t').map(str::to_string).collect());
    }
    Ok((cols, rows))
}

/// VEP's trimming of a VCF record into a variation feature: a base shared
/// by all alleles at the start is dropped (indels), an empty allele is `-`.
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
    let any_long = alleles.iter().any(|a| a.len() > 1);
    if shared && any_long {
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

fn opt_i64(s: &str) -> Option<i64> {
    if s.is_empty() {
        None
    } else {
        s.parse().ok()
    }
}

fn opt_str(s: &str) -> Option<String> {
    (!s.is_empty()).then(|| s.to_string())
}

fn parse_transcript(cols: &HashMap<String, usize>, r: &[String]) -> Transcript {
    let g = |c: &str| r[cols[c]].as_str();
    let ranges = |s: &str, sep: char| -> Vec<(i64, i64)> {
        s.split(',')
            .filter(|x| !x.is_empty())
            .map(|x| {
                let mut p = x.split(sep);
                let a = p.next().unwrap().parse().unwrap();
                let b = p.next().unwrap().parse().unwrap();
                (a, b)
            })
            .collect()
    };
    let flag = |s: &str| match s {
        "" | "undef" => None,
        n => Some(n.parse::<i64>().map(|v| v > 0).unwrap_or(true)),
    };
    Transcript {
        stable_id: g("transcript").to_string(),
        chrom: g("tr_chrom").to_string(),
        strand: g("strand").parse().unwrap(),
        biotype: g("biotype").to_string(),
        coding_region_start: opt_i64(g("coding_region_start")),
        coding_region_end: opt_i64(g("coding_region_end")),
        cdna_coding_start: opt_i64(g("cdna_coding_start")),
        cdna_coding_end: opt_i64(g("cdna_coding_end")),
        translateable_len: opt_i64(g("translateable_len")),
        exons: ranges(g("exons"), '-'),
        introns: ranges(g("introns"), ':'),
        cds_start_nf: flag(g("cds_start_NF")),
        cds_end_nf: flag(g("cds_end_NF")),
    }
}

/// Runs the replay; returns whether every row matched.
pub fn run(opts: &ReplayOptions) -> Result<bool, String> {
    let res =
        FileResources::open(&ResourcePaths::in_dir(&opts.resources)).map_err(|e| e.to_string())?;
    let params = Params {
        fixes: opts.fixes.clone(),
        min_intron_size: opts.min_intron_size,
        gerp_end_trunc_cutoff: opts.gerp_end_trunc_cutoff,
        ..Params::default()
    };
    let mut all_ok = true;
    for prefix in &opts.prefixes {
        all_ok &= replay_one(prefix, &res, &params, opts.show)?;
    }
    Ok(all_ok)
}

fn replay_one(
    prefix: &str,
    res: &FileResources,
    params: &Params,
    show: usize,
) -> Result<bool, String> {
    let name = Path::new(prefix)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let (tc, trows) = read_table(&format!("{prefix}.transcripts.tsv.gz"))?;
    let transcripts: HashMap<String, Transcript> = trows
        .iter()
        .map(|r| (r[tc["transcript"]].clone(), parse_transcript(&tc, r)))
        .collect();
    // The intron motifs VEP saw: `start:end:len:first2:last2` per intron.
    let motifs: HashMap<String, Vec<(String, String)>> = trows
        .iter()
        .map(|r| {
            let m = r[tc["introns"]]
                .split(',')
                .filter(|x| !x.is_empty())
                .map(|x| {
                    let p: Vec<&str> = x.split(':').collect();
                    (p[3].to_string(), p.get(4).unwrap_or(&"").to_string())
                })
                .collect();
            (r[tc["transcript"]].clone(), m)
        })
        .collect();

    // Golden LoF rows by (canonical chrom, vf start, vf end, alleles, transcript).
    let (lc, lrows) = read_table(&format!("{prefix}.lof.tsv.gz"))?;
    let mut golden: HashMap<(String, i64, i64, String, String), Vec<usize>> = HashMap::new();
    for (i, r) in lrows.iter().enumerate() {
        let key = &r[lc["key"]];
        let mut p = key.split(':');
        let (chrom, pos, reference, alt) = (
            p.next().unwrap(),
            p.next().unwrap().parse::<i64>().unwrap(),
            p.next().unwrap(),
            p.next().unwrap(),
        );
        let alts: Vec<&str> = alt.split(',').collect();
        let vf = vcf_to_vf(chrom, pos, reference, &alts);
        let tx = r[lc["Feature"]].split('.').next().unwrap().to_string();
        golden
            .entry((canonical(chrom), vf.start, vf.end, vf.allele_string, tx))
            .or_default()
            .push(i);
    }

    let (ic, irows) = read_table(&format!("{prefix}.inputs.tsv.gz"))?;
    let g = |r: &Vec<String>, c: &str| r[ic[c]].clone();
    let mut state = RecordState::default();
    let mut last_vf: Option<(String, String, String, String)> = None;
    let mut used = vec![false; lrows.len()];
    let (mut tested, mut equal, mut no_golden) = (0usize, 0usize, 0usize);
    let mut field_diffs = [0usize; 4];
    let mut changes: std::collections::BTreeMap<String, usize> = Default::default();
    let mut shown = 0;
    let (mut motif_checked, mut motif_bad, mut context_bad) = (0usize, 0usize, 0usize);
    for r in &irows {
        let vf_key = (
            g(r, "vf_chrom"),
            g(r, "vf_start"),
            g(r, "vf_end"),
            g(r, "allele_string"),
        );
        if last_vf.as_ref() != Some(&vf_key) {
            state = RecordState::default();
            last_vf = Some(vf_key.clone());
        }
        let vf = VariationFeature {
            chrom: vf_key.0.clone(),
            start: vf_key.1.parse().unwrap(),
            end: vf_key.2.parse().unwrap(),
            allele_string: vf_key.3.clone(),
        };
        let tx_id = g(r, "transcript");
        let Some(tr) = transcripts.get(&tx_id) else {
            return Err(format!(
                "{name}: transcript {tx_id} not in the geometry file"
            ));
        };
        let tva = TvAllele {
            allele: g(r, "vf_seq"),
            feature_seq: g(r, "tva_feature_seq"),
            tv_feature_seqs: g(r, "tv_alleles").split('/').map(str::to_string).collect(),
            consequences: g(r, "consequences")
                .split('&')
                .map(str::to_string)
                .collect(),
            cds_end: opt_i64(&g(r, "cds_end")),
            exon_number: opt_str(&g(r, "exon_number")),
            intron_number: opt_str(&g(r, "intron_number")),
        };

        // What VEP saw, against what we read from the reference.
        let context = g(r, "context9");
        let ours = res
            .reference(&vf.chrom, vf.start - 4, vf.end + 4)
            .map_err(|e| e.to_string())?
            .to_ascii_uppercase();
        if ours != context {
            context_bad += 1;
        }

        let ann = annotate(tr, &vf, &tva, res, params, &mut state).map_err(|e| e.to_string())?;
        let Some(ann) = ann else { continue };
        let fields = ann.fields(Separator::VcfCsq);
        let golden_key = (
            canonical(&vf.chrom),
            vf.start,
            vf.end,
            vf.allele_string.clone(),
            tx_id.clone(),
        );
        let Some(idx) = golden.get(&golden_key).and_then(|v| v.first().copied()) else {
            no_golden += 1;
            if shown < show {
                eprintln!("{name}: no golden row for {golden_key:?}: ours {fields:?}");
                shown += 1;
            }
            continue;
        };
        for &i in &golden[&golden_key] {
            used[i] = true;
        }
        let gr = &lrows[idx];
        let want: Vec<String> = ["LoF", "LoF_filter", "LoF_flags", "LoF_info"]
            .iter()
            .map(|c| {
                let v = &gr[lc[*c]];
                if v == "." {
                    String::new()
                } else {
                    v.clone()
                }
            })
            .collect();
        tested += 1;
        let mut same = true;
        for k in 0..4 {
            if fields[k] != want[k] {
                field_diffs[k] += 1;
                same = false;
            }
        }
        if !same {
            for (k, field) in ["LoF", "filter", "flags", "info"].iter().enumerate() {
                for change in token_changes(&want[k], &fields[k]) {
                    *changes.entry(format!("{field} {change}")).or_default() += 1;
                }
            }
        }
        if same {
            equal += 1;
        } else if shown < show {
            shown += 1;
            eprintln!(
                "{name}: {} {}\n  want {:?}\n  got  {:?}",
                gr[lc["key"]], gr[lc["Feature"]], want, fields
            );
        }

        if tva.intron_number.is_some() && !tr.introns.is_empty() {
            motif_checked += 1;
            let idx = loftee_core::model::number_parts(tva.intron_number.as_deref().unwrap()).0 - 1;
            if let Some(&(s, e)) = tr.introns.get(idx.max(0) as usize) {
                let seq = res.reference(&tr.chrom, s, e).map_err(|e| e.to_string())?;
                let seq = if tr.strand == -1 {
                    reverse_complement(&seq)
                } else {
                    seq
                };
                let k = seq.len().min(2);
                if let Some((w1, w2)) = motifs.get(&tx_id).and_then(|m| m.get(idx as usize)) {
                    // LoFProbe writes the last two bases only for introns of 2 bp or more.
                    let tail = if seq.len() >= 2 {
                        &seq[seq.len() - 2..]
                    } else {
                        ""
                    };
                    if seq[..k] != **w1 || tail != w2.as_str() {
                        motif_bad += 1;
                    }
                }
            }
        }
    }
    let unused = used.iter().filter(|u| !**u).count();
    let ok = tested == equal && no_golden == 0 && unused == 0 && tested > 0;
    println!(
        "{name}: {tested} rows tested, {equal} equal ({} LoF, {} filter, {} flags, {} info differ); \
         {no_golden} ours without golden, {unused} golden without ours; \
         reference: {context_bad} contexts and {motif_bad} of {motif_checked} intron motifs differ from VEP's: {}",
        field_diffs[0],
        field_diffs[1],
        field_diffs[2],
        field_diffs[3],
        if ok { "OK" } else { "FAIL" }
    );
    for (change, n) in &changes {
        println!("  {n:>9}  {change}");
    }
    Ok(ok && context_bad == 0 && motif_bad == 0)
}

/// What changed between two `&`-joined fields, by entry name (the part
/// before `:`): `+NAME`, `-NAME`, or `~NAME` when the value changed.
fn token_changes(want: &str, got: &str) -> Vec<String> {
    let parse = |s: &str| -> Vec<(String, String)> {
        s.split('&')
            .filter(|t| !t.is_empty())
            .map(|t| match t.split_once(':') {
                Some((k, v)) if !k.ends_with("_RULE") => (k.to_string(), v.to_string()),
                _ => (t.to_string(), String::new()),
            })
            .collect()
    };
    let (w, g) = (parse(want), parse(got));
    let mut out = Vec::new();
    for (k, v) in &w {
        match g.iter().find(|(gk, _)| gk == k) {
            None => out.push(format!("-{k}")),
            Some((_, gv)) if gv != v => out.push(format!("~{k}")),
            _ => {}
        }
    }
    for (k, _) in &g {
        if !w.iter().any(|(wk, _)| wk == k) {
            out.push(format!("+{k}"));
        }
    }
    if out.is_empty() && want != got {
        out.push("order".to_string());
    }
    out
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
    }
}
