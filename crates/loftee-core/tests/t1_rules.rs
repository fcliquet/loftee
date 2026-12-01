//! T1: hand-built transcripts and variants, one or more per rule branch,
//! with values worked out by hand from `LoF.pm` and `gerp_dist.pl`. They run
//! in CI without data; the real-data proof is `loftee oracle-replay` on the
//! oracle's golden files (docs/VALIDATION.md).

use std::collections::HashMap;

use loftee_core::annotation::Separator;
use loftee_core::{
    annotate, Assembly, Fix, FixSet, Params, PhyloCsfScores, RecordState, ResourceError, Resources,
    Transcript, TvAllele, VariationFeature,
};

/// Chromosome `1`, 300 bases, all `C` except where a test sets them.
/// GERP is `per_base` per base of an interval.
struct Fake {
    seq: Vec<u8>,
    per_base: f64,
    phylocsf: HashMap<(String, String), (f64, f64)>,
    ancestor: HashMap<i64, char>,
    /// GRCh37 `gerp_exons`: (transcript, exon index + 1) → GERP.
    exon_gerp: HashMap<(String, i64), f64>,
}

impl Fake {
    fn new() -> Self {
        let mut seq = vec![b'C'; 300];
        let mut set =
            |pos: usize, s: &str| seq[pos - 1..pos - 1 + s.len()].copy_from_slice(s.as_bytes());
        set(30, "G");
        set(41, "GC"); // intron 1 of TP starts GC (donor)
        set(59, "AG");
        set(91, "GT");
        set(115, "TAGCAGGTC"); // acceptor of intron 2 at 119-120, NAGNAG on +
        let mut phylocsf = HashMap::new();
        phylocsf.insert(("TP".to_string(), "1".to_string()), (-5.5, 3.25));
        phylocsf.insert(("TM".to_string(), "1".to_string()), (12.0, 12.0));
        Fake {
            seq,
            per_base: -1.0,
            phylocsf,
            ancestor: HashMap::from([(30, 'a')]),
            exon_gerp: HashMap::new(),
        }
    }
}

impl Resources for Fake {
    fn has_gerp(&self) -> bool {
        true
    }
    fn has_conservation(&self) -> bool {
        true
    }
    fn has_ancestor(&self) -> bool {
        true
    }
    fn interval_gerp(&self, _chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        Ok(((b - a).abs() + 1) as f64 * self.per_base)
    }
    fn interval_gerp_exact(&self, chrom: &str, a: i64, b: i64) -> Result<f64, ResourceError> {
        self.interval_gerp(chrom, a, b)
    }
    fn exon_gerp(&self, tx: &str, exon_num: i64) -> Result<Option<f64>, ResourceError> {
        Ok(self.exon_gerp.get(&(tx.to_string(), exon_num)).copied())
    }
    fn phylocsf(&self, tx: &str, exon: &str) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(self
            .phylocsf
            .get(&(tx.to_string(), exon.to_string()))
            .map(|&(a, m)| PhyloCsfScores {
                corresponding_orf_score: a,
                max_score: m,
                span: (0, 0),
            }))
    }
    fn phylocsf_by_coords(
        &self,
        _: &str,
        _: i64,
        _: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(None)
    }
    fn phylocsf_by_region(
        &self,
        _: &str,
        _: i64,
        _: i64,
        _: i8,
        _: i64,
    ) -> Result<Option<PhyloCsfScores>, ResourceError> {
        Ok(None)
    }
    fn ancestral(&self, _chrom: &str, start: i64, end: i64) -> Result<String, ResourceError> {
        Ok((start..=end)
            .map(|p| self.ancestor.get(&p).copied().unwrap_or('N'))
            .collect())
    }
    fn reference(&self, _chrom: &str, start: i64, end: i64) -> Result<String, ResourceError> {
        if end < start {
            return Ok(String::new());
        }
        let (s, e) = (start.max(1) as usize, end.min(300) as usize);
        Ok(String::from_utf8(self.seq[s - 1..e].to_vec()).unwrap())
    }
}

/// `TP`, + strand: exons 11-40, 61-90, 121-160; CDS 21-150 (stop 148-150),
/// 80 coding bases, cDNA coding 11-90.
fn tp() -> Transcript {
    Transcript {
        stable_id: "TP".into(),
        chrom: "1".into(),
        strand: 1,
        biotype: "protein_coding".into(),
        coding_region_start: Some(21),
        coding_region_end: Some(150),
        cdna_coding_start: Some(11),
        cdna_coding_end: Some(90),
        translateable_len: Some(80),
        exons: vec![(11, 40), (61, 90), (121, 160)],
        introns: vec![(41, 60), (91, 120)],
        cds_start_nf: Some(false),
        cds_end_nf: Some(false),
    }
}

/// `TM`, − strand: exons (transcript order) 251-290, 211-240, 171-200;
/// CDS 181-280 (stop 181-183), 80 coding bases, cDNA coding 11-90.
fn tm() -> Transcript {
    Transcript {
        stable_id: "TM".into(),
        chrom: "1".into(),
        strand: -1,
        biotype: "protein_coding".into(),
        coding_region_start: Some(181),
        coding_region_end: Some(280),
        cdna_coding_start: Some(11),
        cdna_coding_end: Some(90),
        translateable_len: Some(80),
        exons: vec![(251, 290), (211, 240), (171, 200)],
        introns: vec![(241, 250), (201, 210)],
        cds_start_nf: Some(false),
        cds_end_nf: Some(false),
    }
}

fn snv(pos: i64, alleles: &str) -> VariationFeature {
    VariationFeature {
        chrom: "1".into(),
        start: pos,
        end: pos,
        allele_string: alleles.into(),
    }
}

fn tva(
    csq: &str,
    allele: &str,
    exon: Option<&str>,
    intron: Option<&str>,
    cds_end: Option<i64>,
) -> TvAllele {
    TvAllele {
        allele: allele.into(),
        feature_seq: allele.into(),
        tv_feature_seqs: vec!["G".into(), allele.into()],
        consequences: csq.split('&').map(str::to_string).collect(),
        cds_end,
        exon_number: exon.map(str::to_string),
        intron_number: intron.map(str::to_string),
    }
}

fn run(
    tr: &Transcript,
    vf: &VariationFeature,
    t: &TvAllele,
    res: &Fake,
    fixes: FixSet,
) -> [String; 4] {
    run_with(
        tr,
        vf,
        t,
        res,
        Params {
            fixes,
            ..Params::default()
        },
        &mut RecordState::default(),
    )
}

fn run_with(
    tr: &Transcript,
    vf: &VariationFeature,
    t: &TvAllele,
    res: &Fake,
    params: Params,
    state: &mut RecordState,
) -> [String; 4] {
    annotate(tr, vf, t, res, &params, state)
        .unwrap()
        .map(|a| a.fields(Separator::Tab))
        .unwrap_or_default()
}

fn compat() -> FixSet {
    FixSet::compat()
}

fn only(fix: Fix) -> FixSet {
    let mut set = FixSet::compat();
    set.enable(fix);
    set
}

#[test]
fn not_protein_coding_writes_nothing() {
    let mut tr = tp();
    tr.biotype = "nonsense_mediated_decay".into();
    let t = tva("stop_gained", "A", Some("1/3"), None, Some(10));
    let res = Fake::new();
    assert!(annotate(
        &tr,
        &snv(30, "G/A"),
        &t,
        &res,
        &Params::default(),
        &mut RecordState::default()
    )
    .unwrap()
    .is_none());
}

#[test]
fn missense_is_not_a_candidate() {
    let t = tva("missense_variant", "A", Some("1/3"), None, Some(10));
    let out = run(&tp(), &snv(30, "G/A"), &t, &Fake::new(), compat());
    assert_eq!(
        out,
        [String::new(), String::new(), String::new(), String::new()]
    );
}

#[test]
fn plus_strand_stop_near_the_end_is_end_trunc() {
    // GERP over 30-40 (11 bases), 61-90 (30), 121-150 (30): -71; BP_DIST
    // 10 + 29 + 29 = 68; last exon coding length 150 - 121 = 29; D = 39.
    let t = tva("stop_gained", "T", Some("1/3"), None, Some(10));
    let mut res = Fake::new();
    res.ancestor.clear();
    let out = run(&tp(), &snv(30, "G/T"), &t, &res, compat());
    assert_eq!(out[0], "LC");
    assert_eq!(out[1], "END_TRUNC");
    assert_eq!(out[2], "PHYLOCSF_UNLIKELY_ORF");
    assert_eq!(
        out[3],
        "PERCENTILE:0.125,GERP_DIST:-71,BP_DIST:68,DIST_FROM_LAST_EXON:39,50_BP_RULE:FAIL,ANN_ORF:-5.5,MAX_ORF:3.25"
    );
}

#[test]
fn end_trunc_needs_gerp_at_or_below_the_cutoff() {
    let t = tva("stop_gained", "T", Some("1/3"), None, Some(10));
    let mut res = Fake::new();
    res.per_base = -0.5; // -35.5 > -58
    let out = run(&tp(), &snv(30, "G/T"), &t, &res, compat());
    assert_eq!(out[0], "HC");
    assert!(out[3].contains("GERP_DIST:-35.5,BP_DIST:68,DIST_FROM_LAST_EXON:39,50_BP_RULE:FAIL"));
}

#[test]
fn percentile_end_trunc_without_gerp() {
    let t = tva("stop_gained", "T", Some("3/3"), None, Some(78));
    let params = Params {
        use_gerp_end_trunc: false,
        fixes: compat(),
        ..Params::default()
    };
    let out = run_with(
        &tp(),
        &snv(148, "C/T"),
        &t,
        &Fake::new(),
        params,
        &mut RecordState::default(),
    );
    // 78 / 80 = 0.975 >= 0.95
    assert_eq!(out[0], "LC");
    assert_eq!(out[1], "END_TRUNC");
    assert_eq!(out[3], "PERCENTILE:0.975,PHYLOCSF_TOO_SHORT");
}

#[test]
fn minus_strand_distances() {
    // 260-251 (10 bases, BP 9), 211-240 (30, BP 29), 200-181 (20, BP 19):
    // GERP -60, BP_DIST 57; last exon coding length 200 - 181 = 19; D = 38.
    let t = tva("stop_gained", "A", Some("1/3"), None, Some(21));
    let out = run(&tm(), &snv(260, "C/A"), &t, &Fake::new(), compat());
    assert_eq!(out[0], "LC");
    assert_eq!(out[1], "END_TRUNC");
    assert_eq!(out[2], "");
    assert_eq!(
        out[3],
        "PERCENTILE:0.2625,GERP_DIST:-60,BP_DIST:57,DIST_FROM_LAST_EXON:38,50_BP_RULE:FAIL,ANN_ORF:12,MAX_ORF:12"
    );
}

#[test]
fn single_exon_always_fails_the_50_bp_rule() {
    // GERP 20-70 (51 bases), BP 50; last exon length 70 - 1 = 69; D = -19.
    let tr = Transcript {
        stable_id: "TS".into(),
        chrom: "1".into(),
        strand: 1,
        biotype: "protein_coding".into(),
        coding_region_start: Some(11),
        coding_region_end: Some(70),
        cdna_coding_start: Some(11),
        cdna_coding_end: Some(70),
        translateable_len: Some(60),
        exons: vec![(1, 100)],
        introns: vec![],
        cds_start_nf: Some(false),
        cds_end_nf: Some(false),
    };
    let t = tva("stop_gained", "A", Some("1/1"), None, Some(10));
    let out = run(&tr, &snv(20, "C/A"), &t, &Fake::new(), compat());
    assert_eq!(out[0], "HC");
    assert_eq!(out[2], "SINGLE_EXON");
    assert_eq!(
        out[3],
        "PERCENTILE:0.166666666666667,GERP_DIST:-51,BP_DIST:50,DIST_FROM_LAST_EXON:-19,50_BP_RULE:FAIL,PHYLOCSF_TOO_SHORT"
    );
    let fixed = run(
        &tr,
        &snv(20, "C/A"),
        &t,
        &Fake::new(),
        only(Fix::PhylocsfFlag),
    );
    assert_eq!(fixed[2], "SINGLE_EXON,PHYLOCSF_TOO_SHORT");
    assert!(!fixed[3].contains("PHYLOCSF_TOO_SHORT"));
}

#[test]
fn no_exon_number_flag() {
    let t = tva("stop_gained", "A", None, None, Some(10));
    let out = run(&tp(), &snv(30, "G/A"), &t, &Fake::new(), compat());
    assert_eq!(out[2], "NO_EXON_NUMBER");
    assert_eq!(out[3], "PERCENTILE:0.125,GERP_DIST:-71,BP_DIST:68");
}

#[test]
fn gc_donor_changed_to_gt() {
    let mut t = tva("splice_donor_variant", "T", None, Some("1/2"), None);
    t.tv_feature_seqs = vec!["C".into(), "T".into()];
    let out = run(&tp(), &snv(42, "C/T"), &t, &Fake::new(), compat());
    assert_eq!(out[0], "LC");
    assert_eq!(out[1], "GC_TO_GT_DONOR");
    assert_eq!(out[2], "NON_CAN_SPLICE");
    assert_eq!(out[3], "INTRON_SIZE:20");
}

#[test]
fn gc_to_gt_on_a_multiallelic_record() {
    // Record C/A/T: upstream compares the first alt (A), the fix the
    // allele being annotated (T).
    let mut t = tva("splice_donor_variant", "T", None, Some("1/2"), None);
    t.tv_feature_seqs = vec!["C".into(), "A".into(), "T".into()];
    let vf = snv(42, "C/A/T");
    assert_eq!(run(&tp(), &vf, &t, &Fake::new(), compat())[1], "");
    assert_eq!(
        run(&tp(), &vf, &t, &Fake::new(), only(Fix::GcToGtAllele))[1],
        "GC_TO_GT_DONOR"
    );
}

#[test]
fn small_intron() {
    let mut tr = tp();
    tr.introns[0] = (41, 54); // 14 bp
    let t = tva("splice_acceptor_variant", "A", None, Some("1/2"), None);
    let out = run(&tr, &snv(54, "C/A"), &t, &Fake::new(), compat());
    assert_eq!(out[1], "SMALL_INTRON");
    assert!(out[3].starts_with("INTRON_SIZE:14"));
    tr.introns[0] = (41, 55); // 15 bp
    let out = run(&tr, &snv(55, "C/A"), &t, &Fake::new(), compat());
    assert_eq!(out[1], "");
}

#[test]
fn utr_splice() {
    let mut tr = tp();
    tr.coding_region_start = Some(70); // intron 1 (41-60) is 5' UTR
    let t = tva("splice_donor_variant", "A", None, Some("1/2"), None);
    let out = run(&tr, &snv(41, "G/A"), &t, &Fake::new(), compat());
    assert_eq!(out[1], "5UTR_SPLICE");
    let mut tr = tp();
    tr.coding_region_end = Some(35); // intron 2 (91-120) is 3' UTR
    let out = run(&tr, &snv(91, "G/A"), &t, &Fake::new(), compat());
    assert_eq!(out[1], "3UTR_SPLICE");
}

#[test]
fn nagnag_context_and_its_strand_cache() {
    // 115-123 is TAGCAGGTC on + (AGCAG); its reverse complement has no AG.AG.
    let t = tva("splice_acceptor_variant", "T", None, Some("2/2"), None);
    let vf = snv(119, "A/T");
    let res = Fake::new();
    assert_eq!(run(&tp(), &vf, &t, &res, compat())[2], "NAGNAG_SITE");

    // A − strand transcript annotated first fills the cache with its strand.
    let mut minus = tm();
    minus.introns = vec![(100, 119)];
    let tm_tva = tva("splice_acceptor_variant", "A", None, Some("1/1"), None);
    for (fixes, want) in [(compat(), ""), (only(Fix::NagnagStrand), "NAGNAG_SITE")] {
        let params = Params {
            fixes,
            ..Params::default()
        };
        let mut state = RecordState::default();
        run_with(&minus, &vf, &tm_tva, &res, params.clone(), &mut state);
        let out = run_with(&tp(), &vf, &t, &res, params, &mut state);
        assert_eq!(out[2], want);
    }
}

#[test]
fn ancestral_allele() {
    let t = tva("stop_gained", "A", Some("1/3"), None, Some(10));
    let out = run(&tp(), &snv(30, "G/A"), &t, &Fake::new(), compat());
    assert_eq!(out[1], "END_TRUNC,ANC_ALLELE");
    // multi-allelic: skipped upstream, checked with the fix
    let vf = snv(30, "G/A/T");
    assert_eq!(run(&tp(), &vf, &t, &Fake::new(), compat())[1], "END_TRUNC");
    assert_eq!(
        run(&tp(), &vf, &t, &Fake::new(), only(Fix::AncMultiallelic))[1],
        "END_TRUNC,ANC_ALLELE"
    );
    // an indel is never checked
    let del = VariationFeature {
        chrom: "1".into(),
        start: 30,
        end: 30,
        allele_string: "G/-".into(),
    };
    let t = tva("frameshift_variant", "-", Some("1/3"), None, Some(10));
    assert_eq!(run(&tp(), &del, &t, &Fake::new(), compat())[1], "END_TRUNC");
}

#[test]
fn incomplete_cds() {
    let t = tva("stop_gained", "T", Some("1/3"), None, Some(10));
    let mut res = Fake::new();
    res.ancestor.clear();
    res.per_base = 0.0;
    let vf = snv(30, "G/T");
    // upstream with check_complete_cds: fires without any tag
    let params = Params {
        check_complete_cds: true,
        fixes: compat(),
        ..Params::default()
    };
    let out = run_with(&tp(), &vf, &t, &res, params, &mut RecordState::default());
    assert_eq!(out[1], "INCOMPLETE_CDS");
    // the fix reads the tags
    assert_eq!(run(&tp(), &vf, &t, &res, only(Fix::CompleteCds))[1], "");
    let mut tagged = tp();
    tagged.cds_end_nf = Some(true);
    assert_eq!(
        run(&tagged, &vf, &t, &res, only(Fix::CompleteCds))[1],
        "INCOMPLETE_CDS"
    );
}

#[test]
fn exon_number_across_two_exons() {
    // `2-3/3`: Perl reads exon 2 for the last-exon walk; SQLite finds no
    // PhyloCSF row for the text `2-3`.
    let t = tva("frameshift_variant", "-", Some("2-3/3"), None, Some(30));
    let mut res = Fake::new();
    res.phylocsf
        .insert(("TP".to_string(), "2".to_string()), (1.0, 1.0));
    let tr = tp();
    let del = VariationFeature {
        chrom: "1".into(),
        start: 89,
        end: 92,
        allele_string: "CCGT/-".into(),
    };
    let out = run(&tr, &del, &t, &res, compat());
    assert!(out[3].ends_with("PHYLOCSF_TOO_SHORT"), "{}", out[3]);
}

#[test]
fn vep_hgvs_shift_moves_percentile_only() {
    // TP exon 2 (61-90) is all C up to the intron's GT at 91: deleting the C
    // at 70 shifts 20 bases 3' (VEP --hgvs). Unshifted CDS 30 of 80.
    let vf = VariationFeature {
        chrom: "1".into(),
        start: 70,
        end: 70,
        allele_string: "C/-".into(),
    };
    let t = tva("frameshift_variant", "-", Some("2/3"), None, Some(30));
    let res = Fake::new();
    let run_hgvs = |fixes: FixSet| {
        let params = Params {
            vep_hgvs: true,
            fixes,
            ..Params::default()
        };
        run_with(&tp(), &vf, &t, &res, params, &mut RecordState::default())
    };
    let shifted = run_hgvs(compat());
    assert!(
        shifted[3].starts_with("PERCENTILE:0.625,"),
        "{}",
        shifted[3]
    );
    let unshifted = run_hgvs(only(Fix::PercentileUnshifted));
    assert!(
        unshifted[3].starts_with("PERCENTILE:0.375,"),
        "{}",
        unshifted[3]
    );
    // GERP and the distances use the unshifted position either way
    let tail = |s: &str| s.split_once(',').unwrap().1.to_string();
    assert_eq!(tail(&shifted[3]), tail(&unshifted[3]));
    // without --hgvs there is no shift
    let plain = run(&tp(), &vf, &t, &res, compat());
    assert_eq!(plain, unshifted);
}

/// GRCh37 (`master`) on TP, stop at 30: the variant's exon (30-40) and the
/// last one (121-150) from the per-base GERP, 11 and 30 bases at 2 each;
/// the whole exon 2 from `gerp_exons`.
fn master(fixes: FixSet, exon2: Option<f64>, skip_lof_info: bool) -> [String; 4] {
    let t = tva("stop_gained", "T", Some("1/3"), None, Some(10));
    let mut res = Fake::new();
    res.ancestor.clear();
    res.per_base = 2.0;
    if let Some(g) = exon2 {
        res.exon_gerp.insert(("TP".into(), 2), g);
    }
    let params = Params {
        fixes,
        skip_lof_info,
        ..Params::for_assembly(Assembly::Grch37)
    };
    run_with(
        &tp(),
        &snv(30, "G/T"),
        &t,
        &res,
        params,
        &mut RecordState::default(),
    )
}

#[test]
fn grch37_end_trunc_at_180_with_gerp_exons() {
    // 22 + 50 + 60 = 132 <= 180; PERCENTILE after BP_DIST
    let out = master(compat(), Some(50.0), false);
    assert_eq!(out[1], "END_TRUNC");
    assert_eq!(
        out[3],
        "GERP_DIST:132,BP_DIST:68,PERCENTILE:0.125,DIST_FROM_LAST_EXON:39,50_BP_RULE:FAIL,ANN_ORF:-5.5,MAX_ORF:3.25"
    );
    // 22 + 100 + 60 = 182 > 180
    let out = master(compat(), Some(100.0), false);
    assert_eq!(out[0], "HC");
    assert!(out[3].starts_with("GERP_DIST:182,"), "{}", out[3]);
}

#[test]
fn grch37_exon_missing_from_gerp_exons() {
    // upstream: undef, so 0; the fix sums the exon (30 bases at 2)
    let out = master(compat(), None, false);
    assert!(out[3].starts_with("GERP_DIST:82,"), "{}", out[3]);
    let out = master(only(Fix::GerpExonsMissing), None, false);
    assert!(out[3].starts_with("GERP_DIST:142,"), "{}", out[3]);
}

#[test]
fn skip_lof_info_drops_the_info_only() {
    let out = master(compat(), Some(50.0), true);
    assert_eq!(out[0], "LC");
    assert_eq!(out[1], "END_TRUNC");
    assert_eq!(out[3], "");
}
