# Roadmap

Roadmap for loftee, written 2026-11-30 before any code. Each phase ends at a gate from [LOFTEE validation](VALIDATION.md). Phases 2–4 are what fastVEP needs in ghfc-ngs; 5–7 are options.

## Phase 0: setup

- [x] Create the GitHub repository `fcliquet/loftee` (2026-11-30; private until 2026-12-02, public since)
- [x] Rust workspace (crates in [Design](DESIGN.md)), GitHub Actions: fmt, clippy, unit tests; large test data outside git (2026-11-30)
- [x] LICENSE: Apache-2.0 (LOFTEE `grch38` is Apache-2.0, `master` MIT), upstream notices in NOTICE (2026-11-30)
- [x] MaxEntScan terms: not settled, so loftee does not ship its tables; they are read from a LOFTEE checkout (`--loftee-path`), as upstream reads them from `loftee_path` (2026-12-02)
- [x] Pin the reference: see [REFERENCE.md](REFERENCE.md) (2026-11-30)
- [x] Resources in `resources/` (not in git): GERP bigWig, `human_ancestor.fa.gz` (+fai, gzi), `loftee.sql`, production's GRCh38 FASTA, Ensembl 112 GFF3 and GTF; `SHA256SUMS` committed (2026-11-30)

## Phase 1: specification and oracle

- [x] T1 seeds: real oracle rows for each rule branch, per strand and variant class (`oracle/golden/t1_seeds.tsv`, `oracle/t1_seeds.py`); the hand-built cases for branches no real row reaches (EXON_INTRON_UNDEF) come with the code in phase 2 (2026-11-30)
- [x] Golden format: compact LoF rows, LOFTEE inputs and transcript geometry per run, gzipped in `oracle/golden/` (a few MB); full outputs stay local in `data/` (2026-11-30)
- [x] ANC_ALLELE targets: 818 genome-wide splice SNVs restoring the ancestral base, all 867 LoF rows `LC ANC_ALLELE` (2026-11-30)
- [x] `check_complete_cds:true` upstream flags every multi-exon stop/frameshift `INCOMPLETE_CDS` (170 of 170, no tag on any): upstream bug, handled by the `complete-cds` fix (2026-11-30)
- [x] Oracle container: `loftee-oracle:vep115-grch38` (VEP 115 + LOFTEE `grch38` + samtools off PATH); settings `deployed` and `corrected` (`oracle/vep/`, 2026-11-30)
- [x] Perl harness: `oracle/gerp/gerp_probe.pl` (GERP), and `oracle/vep/LoFProbe.pm`, a VEP plugin that records every Ensembl field LOFTEE reads (2026-11-30)
- [x] bigWig summary path: exact below 80 bp, zoom levels above; reversed intervals swapped; no data counts 0 (`oracle/gerp/README.md`, 2026-11-30)
- [x] Why ANC_ALLELE is off in production: no `samtools` in `ensembl-vep:release_115.0` (2026-11-30); chromosome naming still to check in the oracle
- [x] Remaining open points: `cds_end` and slice start for indels (in docs/RULES.md); VEP renames `chr21` to `21` before plugins (2026-11-30)
- [x] First T2 panel: 24 chr21/22 transcripts, 150,260 variants, 161,718 LoF transcript rows, both settings (identical but for 1 `ANC_ALLELE`) (2026-11-30)
- [x] T2 panel: 405 edge-case transcripts genome-wide (`select_t2.py`), 2,393,905 variants, 5,922,923 LoF transcript rows on 2,481 transcripts, setting `corrected`; every reachable branch now has seed rows (2026-11-30)
- [x] SMALL_INTRON: Ensembl 112's only introns < 15 bp are 1–5 bp, and VEP never gives a LoF row inside one; deletions of 2–12 bp spanning them reach it (`make_small_intron_dels.py`, 1,428 of 1,645 LoF rows) (2026-11-30)
- [x] T4: all 2,772 protein-coding transcripts of chr21–22 with a CDS, 5,466,330 variants, 7,066,543 LoF rows on the 2,008 GENCODE-basic transcripts VEP's cache has (2026-12-01)
- [x] Large golden files live as assets of the `golden-v1` GitHub release, checksums in `oracle/golden/release.sha256`, fetched by `oracle/fetch_golden.sh` (T2 and T4, 2026-12-01)
- [x] ANC_ALLELE in ghfc-ngs: VEP image with samtools, bourgeron-lab/ghfc-ngs#73 merged (2026-11-30)

## Phase 2: core GRCh38, Mode A (VEP input)

- [x] Transcript models through fastVEP's GFF3 reader (`fastvep-cache` pinned at v0.6.2, `loftee-io/src/transcripts.rs`), `cds_start_NF`/`cds_end_NF` from the Ensembl GTF: all 5,166 transcripts the oracle probed equal VEP's in every field the rules read (exons, introns, coding region, cDNA coding start/end, translateable length, tags). The sequence-inferred tags (fastVEP's way, without `--gtf`) differ on 10. The whole GFF3 loads in about 7 s (`loftee oracle-check-models`, 2026-12-01)
- [ ] The same check on every protein-coding transcript of Ensembl 112 (needs a probe run touching each one)
- [x] VCF and CSQ reading and writing (`loftee-io/src/vcf.rs`): VEP's trimming into a variation feature, alleles on each strand, `cds_end` from `CDS_position`, the four fields and the plugin's `##LoF*` header lines appended, `##LoF_mode` records version and fixes; plain or gzip/bgzip, stdin/stdout (2026-12-01)
- [x] Rules (`loftee-core/src/rules.rs`), ported line by line from `LoF.pm`, `gerp_dist.pl`, `utr_splice.pl`, with Perl's `%.15g` number format (2026-12-01):
  - PERCENTILE;
  - GERP distance (original bigWig through the kent port) and 50-bp rule, END_TRUNC;
  - SINGLE_EXON, NO_EXON_NUMBER, INCOMPLETE_CDS;
  - PhyloCSF (SQLite);
  - INTRON_SIZE, SMALL_INTRON, GC_TO_GT_DONOR, NON_CAN_SPLICE, 5UTR/3UTR_SPLICE, NAGNAG;
  - ANC_ALLELE (bgzip FASTA)
- [x] `loftee-kent`: the kent 335 summary path of `Bio::DB::BigWig` (zoom choice, overlap weighting, `normalizeCount`, sums in kent's order): all 1,230 oracle intervals equal as printed strings (2026-12-01)
- [x] `loftee-resources`: bigWig, PhyloCSF (read into memory), plain and bgzip FASTA (`.fai`/`.gzi`), all looked up through canonical contig names (2026-12-01)
- [x] `loftee oracle-replay`: the oracle's recorded inputs (LoFProbe) through the rules, in compat mode: **every golden LoF row identical**, 13,153,696 rows (panel 161,718; ANC targets 867; small-intron deletions 1,645; T2 5,922,923; T4 7,066,543; 13,157,933 replayed, as the probe recorded some rows twice), and the reference reads equal to VEP's (every 9-bp context, 693,409 intron motifs). 3 min for T2+T4 (2026-12-01)
- [x] T1: 16 hand-built cases (`loftee-core/tests/t1_rules.rs`), both strands, every branch, each fix; run in CI without data (2026-12-01)
- [x] Canary: GERP cutoff −57 or −59 fails the panel replay (18 and 27 rows). Ensembl 112 has no coding intron of 14–16 bp, so `min_intron_size` is only seen by T1 (2026-12-01)
- [x] Fix attribution on the replay (T2+T4, each fix alone over compat, then all): the defaults are exactly the union of the single-fix differences (2026-12-01):
  - `complete-cds`: 704 rows HC→LC `INCOMPLETE_CDS` (transcripts tagged `cds_start_NF`/`cds_end_NF` in VEP's cache);
  - `phylocsf-exon-match`: 2,592,766 rows that were `PHYLOCSF_TOO_SHORT` (79%) get scores from the same coding exon of another transcript, 250,924 change score, 3,131 lose a score upstream read from another exon. Flags only, never HC/LC;
  - `phylocsf-flag`: 3,262,343 rows move `PHYLOCSF_TOO_SHORT` from info to flags;
  - `nagnag-strand`, `gc-to-gt-allele`, `anc-multiallelic`: no change on these biallelic panels; T1 covers them
- [x] `loftee annotate` with `--compat` and `--compat-<fix>`; contig names resolved in every input (`chr` or not), and the run stops when inputs disagree on a contig's length (the VCF header against the reference, ancestor and GERP files) (2026-12-01)
- [x] `--contig-map FILE` (two columns, as VEP's `chr_synonyms.txt`): the panel renamed to RefSeq accessions gives byte-identical records (2026-12-01)
- [x] Fixes on by default: `anc-allele`, `anc-multiallelic`, `missing-resources` (stops when GERP, PhyloCSF or ancestor is missing), `gc-to-gt-allele`, `nagnag-strand`, `phylocsf-flag`, `phylocsf-exon-match`, `complete-cds`. `options` changes nothing in loftee (its options are typed, there is no plugin string to parse); it is kept as a name for now
- [x] `loftee compare` (entry by entry, per-token change counts) and `strip` (2026-12-01)
- [x] `loftee explain CHROM:POS:REF:ALT [--transcript ID]`: every intermediate value per transcript (geometry, GERP interval by interval, last-exon length, PhyloCSF lookup path, intron motifs, NAGNAG context, ancestral base), from a trace kept by the rules themselves (2026-12-01)
- [x] **Mode A** (VEP's own output, plugin fields stripped, re-annotated) with `--compat`: **every CSQ entry identical** on the panel in both oracle settings (491,605 entries, `corrected` and `deployed`, the latter run without the ancestor), the ANC targets (5,368), the small-intron deletions (7,223), T2 and T4 (40,243,715). Default mode on T2+T4: the same per-fix changes as the replay. 1.37 M records in 34 s on one thread (2026-12-01)
- [x] Contig names: the panel with `21` instead of `chr21` gives byte-identical records; determinism: two runs byte-identical (2026-12-01)
- [x] Mode A test in git: every 50th panel record, the ANC targets and the small-intron deletions as VEP wrote them (`oracle/golden/modeA_*.vep.vcf.gz`, 520 kB), `crates/loftee-cli/tests/mode_a.rs` (2026-12-01)
- [x] **T3 production** (36 families, `*.rare.VEP_GRCh38_112_standard.vcf.gz`, copied to git-ignored `data/t3/`): with `--compat` and no ancestor file (production as deployed), **all 25,748,840 CSQ entries identical**. Found on the way: VEP `--hgvs` (production runs it) moves PERCENTILE of 662 indel rows to the 3′-shifted position; reproduced in compat (`shift.rs`), fixed by the new `percentile-unshifted`. Confirmed on the oracle: the panel rerun with `--hgvs` moves 33,528 of 491,605 PERCENTILE values, and loftee `--compat` gives all 491,605 entries identical; every 50th record of it is in the Mode A test (2026-12-01)
- [x] Defaults against production (T3), before `gerp-exact` was on: no HC/LC change in 4,102 LoF rows (3,431 HC, 671 LC); 1,113 entries change in info/flags only: PhyloCSF (`phylocsf-exon-match`, `phylocsf-flag`) and PERCENTILE (`percentile-unshifted`). No ANC_ALLELE among the 771 LoF SNVs (2026-12-01)
- [x] **Gate**: threads (1 vs N): byte-identical (phase 4, 2026-12-01)
- [x] GERP default: exact base-level sums with the −58 cutoff kept (fix `gerp-exact`, on by default; `--compat-gerp-exact` gives the plugin's approximation). Decided 2026-12-01 from:
  - T2+T4 (13 M LoF rows): 73,501 rows lose END_TRUNC (LC→HC, 11% of END_TRUNC), 1,671 gain it;
  - T3 (4,102 LoF rows): 14 of 480 END_TRUNC lost, 1 gained;
  - re-deriving the cutoff to reproduce the plugin's calls gives back about −58 (best agreement −55.3 on T2+T4, −58.6 on T3): the approximation's error is noise, not an offset (DESIGN.md)

## Phase 3: fastVEP end to end (Mode B)

- [x] fastVEP v0.6.2 (`Huang-lab/fastVEP`, built from source) on the records of the oracle outputs, Ensembl 112 GFF3 filtered to GENCODE basic (`oracle/fastvep/gff3_basic.py`: fastVEP has no `--gencode_basic`), `--exclude-readthrough --exclude-artifact`; then `loftee annotate --compat`; compared by variant, allele and transcript (`loftee compare --keyed`, `oracle/fastvep/mode_b.sh`) (2026-12-01)
- [x] **T2+T4: 12,988,494 LoF entries in both, 12,966,760 identical, 0 differing where VEP and fastVEP give LOFTEE the same inputs** (consequence, exon, intron, CDS position). Every difference is upstream of loftee (2026-12-01):
  - 21,734 entries where fastVEP's consequence differs, all indels at a start or stop codon: fastVEP ports VEP release 116's terminator predicates and its divergences 13–14 (`VEP_DIVERGENCE.md`), production runs VEP 115. `frameshift_variant&stop_lost` → `stop_lost` (9,785) or `stop_retained_variant` (2,514), `inframe_insertion&stop_retained_variant` → `frameshift_variant` (6,668, a 1-bp insertion before the stop that VEP 115 reads as in frame), `frameshift_variant&start_lost&start_retained_variant` → `start_retained_variant` (2,278), and the same with `splice_region_variant` (489). Net for LoF: 14,965 calls lost, 6,769 gained;
  - 113,967 entries only from fastVEP: GENCODE-basic transcripts of the GFF3 that VEP's 112 cache lacks (19 transcripts in T2 a alone);
  - 7,741 entries only from VEP: two transcripts on `chr16_KI270728v1_random`, whose sequence fastVEP cannot read (the FASTA has UCSC names, the GFF3 `KI270728.1`), so it gives them no coding consequence. A fastVEP contig-naming gap.
- [x] **T3 (36 production families, `--vep-hgvs yes`, no ancestor, as deployed): 4,102 LoF entries in both, 4,093 identical, 0 differing with the same inputs**; 9 production calls lost (start/stop indels as above), 23 gained (transcripts missing from the cache), none only in production (2026-12-01)
- [x] Reported to fastVEP: UCSC names of unplaced and alt contigs, https://github.com/Huang-lab/fastVEP/issues/198 (2026-12-01)
- [ ] T5: gnomAD v4.1 `vep` field, Ensembl 105 GFF3 (needs gnomAD's exact LOFTEE parameters)
- [x] Image `fastvep-loftee` (`docker/Dockerfile`: fastVEP's official v0.6.2 release binary, sha256 checked, + loftee cross-compiled + htslib, linux/amd64, 42 MB), kept private while the repository was: an Apptainer `.sif` on the production cluster, no registry (2026-12-01); on Docker Hub since the repository is public, `fcliquet/fastvep-loftee:0.0.1` (commit 409486e, digest `sha256:b1a58bf5…`), which the production cluster pulls like the pipeline's other images (2026-12-02)
- [x] ghfc-ngs branch `fastvep-loftee`: `annotation_engine: fastvep` runs `FASTVEP_LOFTEE` in place of `VEP_ANNOTATION` (same output name and place, so `BCFTOOLS_ANNOTATE` and Wombat are unchanged), loftee defaults (`loftee_args: "--compat"` for the plugin); params validated and documented; a stub pass and three refusal tests; every existing stub list unchanged (2026-12-01)
- [x] On the production cluster, the step's commands on three production families: 54–68 s each on 8 cores, under 1 GB (production VEP: 12–16 min on 18 cores). With `--compat --vep-hgvs yes`: 0 LoF differences with the same inputs, 8 at start/stop codons, 2 gained; `CLIN_SIG` identical variant by variant (the Wombat filters read it) (2026-12-01)
- [x] ghfc-ngs: `annotation_engine: fastvep` merged (bourgeron-lab/ghfc-ngs#85, 2026-12-02), image `fcliquet/fastvep-loftee:0.0.1` from Docker Hub; default stays `vep`
- [x] Production copies of the GENCODE-basic GFF3, its compiled fastVEP cache and the GTF: `fastvep-loftee/` in the production reference cache and its mirror, with `SHA256SUMS` and a provenance `README`. The GTF and GFF3 match Ensembl 112's checksums (the GFF3 after `gff3_basic.py`); the cache is the one the image's fastVEP 0.6.2 builds from them and the production FASTA, byte for byte on two machines, and annotates the GRCh38 panel (150,260 variants) and the genome-wide ANC targets exactly as the cache of the phase 3 tests did; fastVEP + loftee from the production paths on the smoke set: 269 LoF entries, as locally (2026-12-02)
- [x] Transcript levels in the production reference cache (`fastvep-loftee/`, README there): all, basic and canonical for Ensembl 112 and 116 (116 renamed `basic` to `gencode_basic`, and holds 646,577 transcripts against 254,129); caches built with VEP's `chr_synonyms.txt` then settled by one annotate run, since `fastvep annotate --hgvs` otherwise writes the cache back on every run. GENCODE 46 GFF3s give the same CSQ and LoF as Ensembl 112's, but fastVEP reads no gene symbol from them (`gene_name`); loftee keys models by unversioned id (`transcript_key`) for GENCODE's versioned ones. One family, 8 cores: every level about a minute (2026-12-02)
- [ ] Wombat tables on a few families with the pipeline itself; MNV re-annotation (`VEP_MNV_ANNOTATION`) still runs VEP
- [ ] **Gate**: Mode B differences all explained (done on T2–T4 and T3); the Wombat `rare_high_impact`/`rare_homalt` tables equal, or differing only where fastVEP's consequences differ

## Phase 4: packs and speed

- [x] `loftee pack` (2026-12-01): LOFTEE's data cut to the positions of one transcript set (GERP over the protein-coding exon union as the bigWig's own records and reachable zoom records, ancestor over CDS and intron edges, PhyloCSF table, transcript models), checksummed manifest; `annotate --pack DIR --fasta REF` (models from the pack unless `--gff3`); a position outside the pack is an error. Ensembl 112 GENCODE basic: 230 MB against 13 GB, built in 27 s, annotate starts in about 1 s instead of 7. Repeated `--gff3` widens the coverage to several releases. Reproducible: the same inputs give the same pack, byte for byte
- [x] Pack options for new releases: `--ensembl-release N` (GFF3 and GTF from ftp.ensembl.org), `--gencode-basic` (and the filtered GFF3 for fastVEP), `--download` (LOFTEE's files fetched once into a download directory: parallel 64 MiB chunks, resumable, sha256-checked; `loftee fetch` on its own). Reading only the needed ranges remotely was measured and dropped: a pack touches 79% of the bigWig and all of the ancestor file (2026-12-01)
- [x] **Pack gate**: `annotate --pack` against the original files, byte for byte, in compat and default mode, on T2, T4, the ANC targets, the small-intron deletions and the 36 production families (92 of 92 runs identical, 19.8 M records per mode); a pack test in the suite (chr21–22 pack on the Mode A fixtures, and a refusal outside it) (2026-12-01)
- [x] The GERP bigWig's own zoom index is unreadable for 19 exon regions at the end of chromosome Y (PAR2), at zoom level 0 (a block of negative size): the pack records them and a query that needs them fails, as on the file (2026-12-01)
- [x] Threads with ordered output (`--threads N`, batches of 4,096 records on a rayon pool; positioned reads in the bgzip reader): T4 a, 1.37 M records, 24.7 s on 1 thread, 14.5 s on 4, 12.3 s on 8 or 16, of which about 7 s is reading the GFF3 and GTF (2026-12-01)
- [x] **Determinism gate**: 1, 4, 8 and 16 threads give byte-identical output, and `--compat` stays equal to the plugin on all 5,959,789 entries (2026-12-01)
- [ ] Benchmark on a whole cohort against VEP+LOFTEE
- [x] Container image (`docker/Dockerfile`, with fastVEP); resources on the production cluster (test area, phase 3)

## Phase 5: GRCh37 profile

- [x] `master` rules (`--assembly GRCh37`, read off the resources by default): tabix per-base GERP, `gerp_exons` for whole exons, cutoff +180 always applied, PERCENTILE after GERP_DIST, `phylocsf_data`, `skip_lof_info`; fix `gerp-exons-missing` (55 Ensembl 87 coding transcripts have no `gerp_exons` rows) (2026-12-01)
- [x] Resources: `GERP_scores.final.sorted.txt.gz` (+tbi, read in-process from the linear index), `phylocsf_gerp.sql` (read-only, immutable), GRCh37 `human_ancestor.fa.gz`, `hs37d5.fa`, Ensembl 87 GFF3 and GTF (its `pseudogene`-typed transcripts renamed for fastVEP's parser) (2026-12-01)
- [x] Oracle on GRCh37: VEP 115, cache 112_GRCh37 (GENCODE 19), LOFTEE `master` c7a87df with `run_splice_predictions:0`, htslib 1.9 `tabix` (1.24 drops the first base of each GERP query on this index) (2026-12-01)
- [x] ANC_ALLELE targets (825 SNVs genome-wide): Mode A 4,043 of 4,043 entries equal in compat, replay 831 of 831; defaults change one entry (`phylocsf-flag`) (2026-12-01)
- [x] Panel chr21–22 (24 transcripts, 194,155 variants, 418,272 LoF rows): replay 418,272 of 418,272 equal (0 of 19,225 intron motifs differ); Mode A 1,217,345 of 1,217,345 entries equal in compat; canary: cutoff 181 flips 72 rows to END_TRUNC, 179 flips 21 back (the `<= 180` boundary is exercised), `min_intron_size` 80 adds SMALL_INTRON to 246 rows (the panel's shortest intron is 52 bp, so 15→16 cannot bite). Defaults: 167,134 entries move PHYLOCSF_TOO_SHORT to the flags (`phylocsf-flag`); `phylocsf-exon-match` gives scores to 2,835 of them (97 become PHYLOCSF_UNLIKELY_ORF); no LoF or filter changes. Fixtures: `modeA37_panel_every50` (3,884 records), `modeA37_anc_targets`, golden `anc37_targets` (2026-12-01)
- Found on the panel: `phylocsf_data`'s `end_coordinate` is 0-based (all 630,428 rows are the GTF CDS minus one at both ends), unlike `phylocsf_summary`; read plus one, or `phylocsf-exon-match` finds no row by coordinates.
- Note: the production GRCh37 copy lacks `NO_EXON_NUMBER` (5de737f, docs/REFERENCE.md); loftee follows `master` HEAD, as the oracle does.
- [x] `master` turns splice predictions **on** by default: done in phase 6, on by default for GRCh37 too (2026-12-02)

## Phase 6: splice predictions (OS, optional)

- [x] MaxEntScan score5/score3 port (`loftee-core::splice`, `loftee oracle-mes`): on all 262,144 9-mers and 300,000 23-mers, every score equals upstream's Perl to the last bit with glibc (the Linux binary in the oracle image); macOS's libm differs by one ulp on 139 (2026-12-02)
- [x] Extended splice (logistic models, motifs, branch point, GERP per base), rescue/cryptic scan, de novo donor SVM, with upstream's Perl quirks (`substr` past the ends, a 0-based intron index used as 1-based, string sort of junctions, non-overlapping branch-point matches); tables read from a LOFTEE checkout (`--loftee-path`, or found in `--resources`); `--splice-predictions`/`--no-splice-predictions`, default as upstream (GRCh37 on, GRCh38 off) (2026-12-02)
- [x] `loftee compare --info-as-set` (upstream writes the features in Perl's hash order) and `--tolerance REL` (2026-12-02)
- [x] GRCh37 panel chr21–22 with predictions on (`SPLICE=1 oracle/vep/run_oracle_grch37.sh`, 194,155 variants): Mode A in compat, LoF, LoF_filter and LoF_flags equal on all 1,217,345 entries; `LoF_info` equal as a set except, with the Linux binary, 839 `*_DISRUPTION_PROB` values in their last digits: `logreg` sums in hash order, and upstream itself writes 316 of its 7,125 distinct feature sets with two or more probabilities. With the macOS binary, 1,887, all within 2.6e-13 (libm). No row died in the oracle. Effect on the panel: 1,826 `OS`, HC 395,511 → 395,223 and LC 22,761 → 23,053 (filters NON_DONOR_DISRUPTING 36, NON_ACCEPTOR_DISRUPTING 15, RESCUE_ACCEPTOR 238, RESCUE_DONOR 10), LoF_info on 180,209 more non-LoF entries. Defaults change nothing in the predictions (2026-12-02)
- [x] GRCh37 ANC_ALLELE targets with predictions on (825 splice SNVs, 4,043 entries): LoF, LoF_filter and LoF_flags equal on all; `LoF_info` equal as a set but for 30 last-digit probability/MES values on macOS (none beyond 1e-12) (2026-12-02)
- [x] GRCh38 (`grch38` branch with `run_splice_predictions:1`, smoke set, 1,503 records): the extended-splice GERP lookup gets no bigWig and the plugin dies (`-bigwig argument required`) on every variant whose site needs a base; VEP writes nothing for those rows. Compat reproduces it (4,921 of 4,921 entries); fix `splice-gerp-grch38` reads the base from the bigWig (269 LoF entries instead of 184) (2026-12-02)
- [x] "Slice start cannot be greater than slice end" and other deaths: the row gets no LoF fields, as VEP's `eval` leaves it (`Stop::Died`); none on the GRCh37 panel
- [x] Fixtures: `modeA37s_smoke`, `modeA37s_panel_every50` (3,884 records), `modeA38s_smoke`; `mode_a.rs` compares them with `--info-as-set --tolerance 1e-12`

## Phase 7: extras (not decided)

- [ ] LOFTEE-2 columns from the same geometry: the stop-gained rules and Pangolin thresholds of Supplementary Table 12 (Guez et al. 2026, medRxiv, doi:10.64898/2026.03.23.26349081), plus the SNV table lookup of its Supplementary Dataset 1
- [ ] Offer the core upstream to fastVEP as a `--lof` option

## Related

- [LOFTEE v1 rules](RULES.md) · [Design](DESIGN.md) · [Resources](RESOURCES.md) · [Validation](VALIDATION.md)
