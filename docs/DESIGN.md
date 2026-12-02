# Design

Proposed design for loftee (2026-11-30). Nothing is built. The rules it implements are in [LOFTEE v1 rules](RULES.md), its data in [LOFTEE resources](RESOURCES.md), the proof in [LOFTEE validation](VALIDATION.md).

## Form and language

**Proposal: a Rust workspace, with one static binary `loftee`.**

Why Rust:
- **Same transcript models as fastVEP.** LOFTEE's geometry depends on exactly how a transcript is read: exon order, `coding_region_start/end`, cDNA coding start and end, whether the stop codon is in the CDS. fastVEP has spent its effort making a GFF3 read like VEP's cache (fastVEP's `docs/VEP_DIVERGENCE.md`). Its crates `fastvep-cache` (`gff.rs`, `transcript_cache.rs`) and `fastvep-genome` (`transcript.rs`) are Apache-2.0. A Rust tool can depend on them at a pinned tag, reading the same GFF3 or the same `.cache` file fastVEP used, so the two can never disagree on a transcript.
- **Speed and deployment**: one static binary in a small container, no Perl, BioPerl, `Bio::DB::BigWig`, samtools or SQLite drivers (which cause most of the upstream issues).
- **Later integration**: the core can become a fastVEP feature (`--lof`) by upstream PR, so a single pass does both.

Alternatives considered:
- **Python** (polars/numpy, memory-mapped packs) is quicker to write, and its speed is fine for family VCFs (~100 LoF rows per family). But it would reimplement transcript reading separately from fastVEP, which is the riskiest part to get equal.
- **A fastVEP fork with LOFTEE inside**: fastest at run time, but it ties us to a fork of a project that moves daily. Better as a later upstream PR from the standalone core.

Compute is not the reason. VEP itself dominated, and LOFTEE's own cost is mostly opening the bigWig on every call (`gerp_dist.pl:72`), one `samtools` process per SNV, and SQLite queries. In-process resource access alone makes it near instant. The cases where speed matters are cohort re-annotation and the validation runs (millions of variants).

## Workspace

| Crate | Role |
|---|---|
| `loftee-core` | The rules, pure functions with no I/O: `fn annotate(&TranscriptModel, &AlleleCsq, &dyn Resources, &Params) -> LofAnnotation`. Ordered `Vec`s for filters, flags and info; number formatting that copies Perl's `%.15g` |
| `loftee-resources` | Readers for the original files (bigWig, bgzip FASTA + fai/gzi, SQLite) and for the packed formats, behind one `Resources` trait. Also the `pack` builders |
| `loftee-kent` | A faithful port of the kent `bbiSummaryArrayExtended` path used by `Bio::DB::BigWig` summaries (zoom choice, overlap weighting), tested against the original. See [GERP](RESOURCES.md) |
| `loftee-io` | VCF/BCF in and out (`noodles` or `rust-htslib`), CSQ parsing from the header's `Format:` list, CSQ writing with VEP's escaping |
| `loftee-core::splice` | MaxEntScan, the logistic and SVM models, the de novo donor and rescue scans; the tables are read from a LOFTEE checkout (`--loftee-path`) |
| `loftee-cli` | The commands below |

## Input/output contract

**Input**: a VCF or BCF annotated by fastVEP, or by VEP *without* LOFTEE. The CSQ must hold `Allele`, `Consequence`, `Feature`, `BIOTYPE`, `EXON`, `INTRON`, `CDS_position` and `STRAND`. fastVEP's 49 default fields have them all. Also needed:
- the transcript models: the same GFF3, or fastVEP's `--transcript-cache`;
- the reference FASTA;
- the resources (original files or packs).

Per CSQ entry (allele × transcript), the tool:
1. matches the entry to its transcript model by `Feature` (versioned ID). An unknown transcript is an error, or with `--allow-missing` a warning plus empty fields;
2. rebuilds what the plugin got from the Ensembl API: the variant's slice start/end on VEP's coordinates (indels trimmed as VEP does), `cds_end`, exon/intron numbers (taken from CSQ, and cross-checked against the model), the intron sequences and the 9-bp context from the FASTA;
3. runs the rules;
4. **appends `LoF|LoF_filter|LoF_flags|LoF_info` to the end of each CSQ entry** and to the header's `Format:` list. Joins use `&` as VEP writes them, so pywombat's `+split-vep` sees the same columns as today.

Options: TSV or JSON output, `--fields-only` (a separate INFO field instead of CSQ), and `--explain chr:pos:ref:alt` to print every intermediate value, like the plugin's `debug`.

**Cross-transcript state**: upstream caches the NAGNAG 9-bp context on the variation feature with the **first** transcript's strand ([Details that change the output](RULES.md)). The default uses each transcript's own strand (`nagnag-strand` fix). `--compat` reproduces upstream by processing a record's CSQ entries in their written order.

## Defaults: the best version, original behaviour on request

Decided 2026-11-30: **the defaults are the best version available.** Bugs are fixed, and filters that are silently off upstream actually work. The original behaviour stays available, all at once (`--compat`) or one item at a time (`--compat-<item>`), for the validation and for anyone who needs the plugin's exact output.
- Each fix has a short name.
- The output header records the version, the assembly profile, and the list of fixes in force (`##LoF_mode=...`), so a file says how it was made.
- Validation runs `--compat` against the plugin (it must be identical). It then turns the fixes on one at a time, so every difference between `--compat` and the default can be attributed to one named fix ([Fixes: attributing every difference](VALIDATION.md)).

Two kinds of choice are kept apart:
- **Assembly profile** (`--assembly GRCh38|GRCh37`, by default read off the GERP file and PhyloCSF table given, which must agree): which LOFTEE, resources and thresholds the original uses. For GRCh38, the `grch38` branch: bigWig GERP, cutoff −58, `loftee.sql`. For GRCh37, `master`: tabix GERP, `gerp_exons`, cutoff +180, `phylocsf_gerp.sql`, PERCENTILE written after GERP_DIST ([GRCh37](RULES.md#grch37-master)). The header's `assembly=` records it.
- **Fixes**: independent of the assembly.

### Fixed by default

| Fix | Upstream behaviour (`--compat-…`) | Default | Evidence |
|---|---|---|---|
| `anc-allele` | ANC_ALLELE shells out to `samtools faidx`; when samtools is missing (production: not in the VEP 115 image) or the name is unknown, it is silently off | in-process lookup on resolved contig names (see [Contig names](#contig-names-chr-or-not-no-option-needed)) | 0 ANC_ALLELE in 4,004 production rows; oracle: `Can't exec "samtools"`; #87, #98, #101, #116 |
| `anc-multiallelic` | skipped unless the allele string has length 3, so a multi-allelic SNV record is never checked | each SNV alt checked | `LoF.pm:531` |
| `missing-resources` | a missing or unreadable GERP, ancestor or conservation file gives `GERP_DIST:0` or no filter, silently | stop with an error naming the file | #50, #104 |
| `gc-to-gt-allele` | takes the first two TranscriptVariationAlleles as ref/alt, so the first alt on a multi-allelic record | the allele being annotated | `LoF.pm:363` |
| `nagnag-strand` | the 9-bp context is cached on the variant with the first transcript's strand, and reused for the others | each transcript's strand | `LoF.pm:489–493` |
| `phylocsf-flag` | `PHYLOCSF_TOO_SHORT` written in `LoF_info` | written in `LoF_flags`, like the other PHYLOCSF flags | #97 |
| `phylocsf-exon-match` | looked up by (unversioned transcript, exon *number*), so a transcript absent from the table gets nothing, and a renumbered one gets another exon's score | in order: the same transcript's row with the exon's coding coordinates (the table holds each exon's coding part without the stop codon, `start` 0-based); else any transcript's row with the same coordinates, strand and frame (`phase`, the GTF frame), whose scores agree in all of `loftee.sql`; else upstream's row by number, only if it overlaps the exon | 419 of 2,999 rows `PHYLOCSF_TOO_SHORT` in production; T2+T4 geometry: of 33,000 exons the table numbers, 510 are renumbered and 186 point to another exon. GRCh37 panel: scores for 2,835 of 167,134 `PHYLOCSF_TOO_SHORT` entries (97 then PHYLOCSF_UNLIKELY_ORF) |
| `complete-cds` | `INCOMPLETE_CDS` off by default; when turned on it fires on **every** multi-exon stop/frameshift, because it tests `defined` on an always-defined array reference | on, testing the real `cds_start_NF`/`cds_end_NF` tags of the transcript models (GTF tags, or fastVEP's models). If they are not available, a warning, and the filter stays off | `LoF.pm:427–430`; oracle: 170 of 170 rows flagged, no tag on any |
| `options` | `key:value` parsing drops values containing `:`, and the string `false` counts as true for `use_gerp_end_trunc` | real booleans and paths | `LoF.pm:67–72, 240` |
| `percentile-unshifted` | with VEP `--hgvs`, PERCENTILE of an indel comes from its 3′-shifted copy (the shift VEP makes for HGVSp stays cached), while GERP_DIST uses the variant itself; without `--hgvs`, from the variant. The same input gives two answers | PERCENTILE from the variant's own position, as GERP. `--compat` reads `--hgvs` from the input's `##VEP-command-line` (or `--vep-hgvs yes/no`) | 662 of 25.7 M CSQ entries in 36 production families |
| `gerp-exact` | GERP_DIST is `length × mean` of one kent summary, exact below 80 bp, read from zoom levels above: off by up to hundreds on long exons | exact base-level sums from the bigWig's base records (equal to the Perl probe's exact sums on all 1,230 oracle intervals), cutoff −58 kept. GRCh37 sums are exact already | T2+T4: 73,501 rows lose END_TRUNC, 1,671 gain it; production (36 families): 14 of 480 lose it, 1 gains it |
| `gerp-exons-missing` | GRCh37: a whole exon downstream of the variant is read from `gerp_exons`; a transcript without rows adds 0 per exon (undef in Perl) | the exon's sum from the per-base GERP file, which is what the table holds (579 of 579 exons checked) | 55 of 81,787 Ensembl 87 coding transcripts have no rows |
| `splice-gerp-grch38` | GRCh38 with `run_splice_predictions:1`: the extended-splice GERP feature calls `get_interval_gerp` with no bigWig (`$cache->{gerp_database}`, a `master` field), so the plugin dies (`-bigwig argument required`) and VEP writes nothing for the row | GERP per base from the bigWig | every GRCh38 variant at an extended splice site that changes a base of it, when splice predictions are on |

### Not changed by default (design choices, not bugs)

These are kept as upstream, with an option where an alternative makes sense:
- `BP_DIST` and the last-exon length counted without +1. Changing them would shift the 50-bp rule, and LOFTEE-2 found 50 nt optimal with this definition.
- The 50-bp rule failing for every single-exon transcript (#48).
- UTR-only exons in the GERP loop.
- The −58 cutoff.
- The frameshift position taken at the variant, not at the new stop codon (option `--frameshift-ptc`, later).
- Splice predictions as upstream: on for GRCh37 (`master`), off for GRCh38 (`grch38`); `--splice-predictions`/`--no-splice-predictions` override. Their tables are read from a LOFTEE checkout, not shipped.

**GERP default, decided 2026-12-01: exact sums, cutoff −58 kept** (`gerp-exact`). The approximation's error is no constant offset (exact minus approximate on rows failing the 50-bp rule: median +10.7, 5–95% −12.8 to +210.8 on T2+T4), so no cutoff on exact sums reproduces the plugin's calls better than −58 itself: the best-agreeing one is −55.3 on T2+T4 and −58.6 on production. Keeping −58 stays on the original calibration with the correct values. A real re-derivation would need an outcome (gnomAD frequency depletion, ClinVar), and upstream does not document how −58 was chosen.

## Contig names: chr or not, no option needed

**Goal: the same command works on a VCF with `chr1` or with `1`, with nothing to ask.**

Every input is read through one resolver, which builds a canonical name per sequence from each file's own list of names:
- the VCF header contigs (or the records);
- the transcript models' seqids;
- the reference FASTA `.fai`;
- the GERP bigWig chromosome tree;
- the ancestor FASTA `.fai`.

How the resolver matches names:
- **Rule**: strip a leading `chr`; `M` ↔ `MT`; GRCh38 alt and decoy names (`chrUn_KI270742v1` ↔ `KI270742.1`, `chr1_KI270706v1_random` ↔ `KI270706.1`), following UCSC/Ensembl conventions.
- **Length check**: when a file gives lengths (VCF header, fai, bigWig), a name is resolved only if the lengths agree. The run stops if two inputs disagree on a chromosome's length, so a GRCh37 VCF against GRCh38 resources is caught (upstream #109).
- **Output keeps the input VCF's own names.** Nothing is rewritten.

Unusual names (RefSeq `NC_000001.11`, other assemblies) can be given with `--contig-map file` (two columns, the format of VEP's `chr_synonyms.txt`), but the standard cases need nothing. A contig with no match in some resource (chrM in the ancestor file, for instance) gets one warning per contig. Rules that need that resource are skipped for it, and `LoF_info` says so (`NO_ANCESTOR`, `NO_GERP`), unless `--compat`.

## Commands

- `loftee annotate -i in.bcf -o out.bcf --gff3 genes.gff3[.gz] | --transcript-cache x.cache --fasta ref.fa --resources DIR [--assembly grch38] [--compat | --compat-<item>] [--threads N]`
- `loftee pack --gff3 … --fasta … --gerp-bigwig … --ancestor … --conservation … -o DIR`: builds the compact resources for one transcript set ([LOFTEE resources](RESOURCES.md))
- `loftee explain …`: one variant, every intermediate
- `loftee compare a.vcf b.vcf`: field-by-field diff of the LoF columns per (variant, transcript), with categories, used by the validation
- `loftee strip`: removes LoF columns from a VEP+LOFTEE file to make a test input

## Threads and memory

Records are independent, except the NAGNAG cache, which lives inside one record. So the work is split into chunks of records over a thread pool, with output order kept. Resources are memory-mapped packs, and transcript models are loaded once (fastVEP's cache loads the human gene set in seconds, about 2.8 GB peak for the whole of fastVEP).

## Pipeline use (ghfc-ngs)

A `LOFTEE` process after the fastVEP process and before `BCFTOOLS_ANNOTATE`, in the same container image as fastVEP (or its own). Its resources dir is a param. Output columns are the same as today, so the Wombat configs do not change. The default (fixed) mode adds ANC_ALLELE and INCOMPLETE_CDS filters that production never applied, so expect more LC than today: measure on a cohort before switching.
