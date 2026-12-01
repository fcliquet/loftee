//! `loftee oracle-check-models`: our transcript models (fastVEP's GFF3
//! reader) against what VEP's cache gave the plugin, field by field, from the
//! oracle's geometry files (`*.transcripts.tsv.gz`, LoFProbe).

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use loftee_core::Resources;
use loftee_io::transcripts::load_gff3;
use loftee_resources::{FileResources, ResourcePaths};

use crate::replay::read_table;

/// Runs the check; returns whether every field of every transcript agreed.
pub fn run(
    gff3: &str,
    gtf: Option<&str>,
    resources: &str,
    geometry: &[String],
    show: usize,
) -> Result<bool, String> {
    let res = FileResources::open(&ResourcePaths::in_dir(resources)).map_err(|e| e.to_string())?;
    let t0 = std::time::Instant::now();
    let fetch = |chrom: &str, s: u64, e: u64| -> Result<Vec<u8>, String> {
        res.reference(chrom, s as i64, e as i64)
            .map(String::into_bytes)
            .map_err(|e| e.to_string())
    };
    let tags = gtf
        .map(|p| loftee_io::transcripts::load_gtf_nf_tags(Path::new(p)))
        .transpose()?;
    let set = load_gff3(Path::new(gff3), Some(fetch), tags.as_ref())?;
    eprintln!("{} transcripts read in {:.1?}", set.len(), t0.elapsed());

    let mut seen: HashMap<String, Vec<String>> = HashMap::new();
    let mut cols = HashMap::new();
    for path in geometry {
        let (c, rows) = read_table(path)?;
        cols = c;
        for r in rows {
            seen.entry(r[cols["transcript"]].clone()).or_insert(r);
        }
    }
    let mut diffs: BTreeMap<&str, usize> = BTreeMap::new();
    let (mut missing, mut equal, mut shown) = (0usize, 0usize, 0usize);
    let mut ids: Vec<&String> = seen.keys().collect();
    ids.sort();
    for id in ids {
        let r = &seen[id];
        let g = |c: &str| r[cols[c]].as_str();
        let Some(m) = set.get(id) else {
            missing += 1;
            if shown < show {
                eprintln!("{id}: not in the GFF3");
                shown += 1;
            }
            continue;
        };
        let t = &m.transcript;
        let opt = |v: Option<i64>| v.map(|v| v.to_string()).unwrap_or_default();
        let nf = |v: Option<bool>| match v {
            Some(true) => "1",
            Some(false) => "0",
            None => "?",
        };
        let probe_nf = |s: &str| {
            if s.parse::<i64>().unwrap_or(0) > 0 {
                "1"
            } else {
                "0"
            }
        };
        let exons = t
            .exons
            .iter()
            .map(|(s, e)| format!("{s}-{e}"))
            .collect::<Vec<_>>()
            .join(",");
        let introns = t
            .introns
            .iter()
            .map(|(s, e)| format!("{s}:{e}"))
            .collect::<Vec<_>>()
            .join(",");
        let probe_introns = g("introns")
            .split(',')
            .filter(|x| !x.is_empty())
            .map(|x| x.split(':').take(2).collect::<Vec<_>>().join(":"))
            .collect::<Vec<_>>()
            .join(",");
        let checks: [(&str, String, String); 12] = [
            (
                "version",
                g("version").to_string(),
                m.version.map(|v| v.to_string()).unwrap_or_default(),
            ),
            ("strand", g("strand").to_string(), t.strand.to_string()),
            ("biotype", g("biotype").to_string(), t.biotype.clone()),
            (
                "coding_region_start",
                g("coding_region_start").to_string(),
                opt(t.coding_region_start),
            ),
            (
                "coding_region_end",
                g("coding_region_end").to_string(),
                opt(t.coding_region_end),
            ),
            (
                "cdna_coding_start",
                g("cdna_coding_start").to_string(),
                opt(t.cdna_coding_start),
            ),
            (
                "cdna_coding_end",
                g("cdna_coding_end").to_string(),
                opt(t.cdna_coding_end),
            ),
            ("exons", g("exons").to_string(), exons),
            ("introns", probe_introns, introns),
            (
                "cds_start_NF",
                probe_nf(g("cds_start_NF")).to_string(),
                nf(t.cds_start_nf).to_string(),
            ),
            (
                "cds_end_NF",
                probe_nf(g("cds_end_NF")).to_string(),
                nf(t.cds_end_nf).to_string(),
            ),
            (
                "translateable_len",
                g("translateable_len").to_string(),
                opt(t.translateable_len),
            ),
        ];
        let mut ok = true;
        for (field, want, got) in &checks {
            if want != got {
                ok = false;
                *diffs.entry(field).or_default() += 1;
                if shown < show {
                    let cut = |s: &str| s.chars().take(120).collect::<String>();
                    eprintln!("{id} {field}: VEP {} ours {}", cut(want), cut(got));
                    shown += 1;
                }
            }
        }
        if ok {
            equal += 1;
        }
    }
    println!(
        "{} transcripts in the geometry files: {equal} equal in every field, {missing} not in the GFF3",
        seen.len()
    );
    for (field, n) in &diffs {
        println!("  {n:>6}  {field} differs");
    }
    Ok(diffs.is_empty() && missing == 0)
}
