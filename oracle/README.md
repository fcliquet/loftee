# Oracle

The reference loftee is compared with: the real VEP + LOFTEE plugin, as production runs it.

| Path | What |
|---|---|
| `gerp/` | LOFTEE's GERP lookup measured in isolation (see `gerp/README.md`) |
| `vep/Dockerfile` | `loftee-oracle:vep115-grch38`: `ensemblorg/ensembl-vep:release_115.0` + LOFTEE `grch38` at `a46b502` in `/opt/loftee` + samtools 1.13 in `/opt/samtools/bin` (off the default PATH) |
| `vep/LoFProbe.pm` | VEP plugin that records, per protein-coding transcript x allele, what LOFTEE reads from the Ensembl API |
| `vep/run_oracle.sh` | runs VEP 115 (cache 112) with LoF and LoFProbe on a VCF, in setting `deployed` (no samtools, as production) or `corrected` (samtools on PATH) |
| `make_panel.py` | exhaustive test VCF: every SNV, 1-bp deletion and 1-bp insertion over the coding and essential splice bases of chosen transcripts (random per chromosome, or a list with `@file`) |
| `select_t2.py` | the T2 transcript list: 405 GENCODE-basic protein-coding transcripts chosen by rule branch (small introns, non-canonical introns, single exon, short last exon, split stop, 3' UTR exons, 5' UTR introns, PhyloCSF cases, `cds_*_NF`, X/Y, background) |
| `make_anc_targets.py` | SNVs restoring the ancestral base at essential splice sites, genome-wide (ANC_ALLELE must fire) |
| `make_small_intron_dels.py` | deletions of 2–12 bp spanning the introns < 15 bp (all 1–5 bp in Ensembl 112): the only variants that reach SMALL_INTRON |
| `resume_chunk.py` | resume a stopped run (`split`), cut long inputs into pieces (`cut`), merge the pieces back in order (`merge`), drop half-written lines (`trim`) |
| `extract_golden.py` | compact golden files from a run: LoF rows, LOFTEE inputs, transcript geometry |
| `t1_seeds.py` | T1 seeds: real rows per rule branch, strand and variant class, and the branches not reached |
| `golden/` | the golden files (in git): `panel_chr21_22`, `anc_targets`, `smoke_complete_cds` (check_complete_cds on), `small_intron_dels`, `t1_seeds.tsv`; T2 and T4 are too big for git: they are assets of the `golden-v1` GitHub release, listed with checksums in `golden/release.sha256` |
| `golden/modeA_*.vep.vcf.gz` | VEP+LOFTEE output kept for the Mode A test: every 50th record of the chr21/22 panel, the ANC targets, the small-intron deletions (`crates/loftee-cli/tests/mode_a.rs`) |
| `fastvep/mode_b.sh`, `fastvep/gff3_basic.py` | Mode B: fastVEP then loftee on the records of a VEP+LOFTEE output, compared by variant, allele and transcript; the GFF3 filtered to GENCODE basic, as `--gencode_basic` (fastVEP lacks it) |
| `fetch_golden.sh` | downloads release golden files into `data/golden/` and checks them, e.g. `oracle/fetch_golden.sh 't2_*'` (needs `gh` with access to the repository) |

```bash
docker build --platform linux/amd64 -t loftee-oracle:vep115-grch38 oracle/vep
python3 oracle/make_panel.py resources/ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz resources/GRCh38.fasta 21,22 20 1 > data/oracle/panel_chr21_22.vcf
oracle/vep/run_oracle.sh deployed data/oracle/panel_chr21_22.vcf data/oracle/out resources/vep-cache-mini
```

GRCh37 (LOFTEE `master` in the same image, at `/opt/loftee-master`; resources in `resources/grch37`, see [docs/RESOURCES.md](../docs/RESOURCES.md)):

```bash
python3 oracle/make_panel.py resources/grch37/ensembl-87/Homo_sapiens.GRCh37.87.gff3.gz resources/grch37/hs37d5.fa 21,22 20 1 basic > data/oracle37/panel37_chr21_22.vcf
python3 oracle/resume_chunk.py cut data/oracle37/panel37_chr21_22.vcf 24300 data/oracle37/chunks/p37
ls data/oracle37/chunks/p37_00?.vcf | xargs -P 8 -I{} oracle/vep/run_oracle_grch37.sh {} data/oracle37/chunks/out
```

`SPLICE=1` runs master's default, splice predictions on (outputs `*.grch37s.*`; compare with `loftee compare --info-as-set`). `master` runs `tabix` once per GERP interval, so the GRCh37 oracle is about 10 times slower than the GRCh38 one: run it in pieces, in parallel. Ensembl 87 has no `Ensembl_canonical` tag, hence `basic` for the panel.

Outputs go to `data/` (not in git). The VEP cache (`resources/vep-cache*/homo_sapiens/112_GRCh38`) is production's, copied from its reference mirror (`references/ensembl-vep-data/`).

## Findings so far

- `samtools` is not in `ensembl-vep:release_115.0`. The plugin logs `Can't exec "samtools"` at `LoF.pm:539` for every SNV LoF and ANC_ALLELE stays empty: this is why production never sets it.
- VEP renames the input's `chr21` to `21` to match its cache, so the plugin's `samtools faidx` gets a name the ancestor FASTA has. Chromosome naming is not a second cause.
- `$tr->{coding_region_start}` / `{coding_region_end}`, which LOFTEE reads straight from the object hash (`utr_splice.pl`, `gerp_dist.pl`, `LoF.pm:572-574`), are empty until VEP has called the accessor. They were set on every LoF row of the smoke run (269), empty on 13 upstream/downstream rows; only `apply_all` could reach an empty one.
- Speed under amd64 emulation on the M-series Mac: ~1,500 variants in under 9 s; the 150,260-variant panel in about 15 min per setting.
- Panel chr21/22 (24 transcripts, 150,260 variants, 161,718 LoF transcript rows): `deployed` and `corrected` are identical except 1 row gaining `ANC_ALLELE`. Filters seen: END_TRUNC 6,303, 5UTR_SPLICE 429, 3UTR_SPLICE 32, GC_TO_GT_DONOR 9; flags: PHYLOCSF_WEAK 16,764, SINGLE_EXON 6,965, NO_EXON_NUMBER 915, NON_CAN_SPLICE 153, NAGNAG_SITE 138.
- ANC_ALLELE targets (818 SNVs genome-wide): all 867 LoF rows `LC ANC_ALLELE`.
- `check_complete_cds:true`: every multi-exon stop/frameshift gets `INCOMPLETE_CDS` (170 of 170; none has the tag): the `defined(arrayref)` bug.
- NAGNAG_SITE fires on SNVs and 1-bp deletions (9-bp context), never on insertions.
- Insertions reach the plugin with start = end + 1 and `cds_start` > `cds_end` (see docs/RULES.md, `cds_end`).
- Long runs: VEP's memory grows for as long as it runs (3 GB after 4 h with the full cache), and 8 such containers in an 8 GB Docker VM ran it out of memory and hung Docker. Run long inputs as pieces of 60,000 records (`resume_chunk.py cut`), 8 at a time with 16 GB: about 750,000 records an hour with the full cache.
- T2 (405 transcripts, 2,393,905 variants, 5,922,923 LoF rows): HC 5,661,803, LC 261,120; filters END_TRUNC 235,433, 5UTR_SPLICE 20,182, 3UTR_SPLICE 5,216, GC_TO_GT_DONOR 335, ANC_ALLELE 36; flags PHYLOCSF_WEAK 289,896, SINGLE_EXON 51,190, NO_EXON_NUMBER 36,794, PHYLOCSF_UNLIKELY_ORF 24,059, NAGNAG_SITE 8,973, NON_CAN_SPLICE 6,482.
- Introns under 15 bp (1–5 bp, reference gaps): VEP calls SNVs, 1-bp deletions and insertions inside them `coding_sequence_variant`, and calls the flanking exon bases splice_acceptor/donor with an EXON number, not an INTRON one. SMALL_INTRON only fires on longer deletions spanning the intron (frameshift with INTRON number).
- T4 (chr21–22, 5,466,330 variants, 7,066,543 LoF rows): HC 6,587,690, LC 478,853; filters END_TRUNC 451,674, 5UTR_SPLICE 24,192, 3UTR_SPLICE 2,853, GC_TO_GT_DONOR 140, ANC_ALLELE 51; flags PHYLOCSF_WEAK 576,755, SINGLE_EXON 136,127, NO_EXON_NUMBER 36,852, PHYLOCSF_UNLIKELY_ORF 21,377, NAGNAG_SITE 9,930, NON_CAN_SPLICE 2,890. It reaches no branch T2 had not.
- VEP `--hgvs` (production) leaves indels' CDS coordinates 3′-shifted when the plugin runs, so PERCENTILE differs from a run without it (662 rows in 36 production families). `VEP_EXTRA=--hgvs TAG=hgvs vep/run_oracle.sh ...` runs the oracle that way.
- GRCh37 panel chr21/22 (`master`, 194,155 variants, 418,272 LoF rows, ~3 h in 8 pieces): HC 395,511, LC 22,761; filters END_TRUNC 21,653, 5UTR_SPLICE 820, 3UTR_SPLICE 281, GC_TO_GT_DONOR 7; flags SINGLE_EXON 9,813, NO_EXON_NUMBER 2,124, NAGNAG_SITE 813, PHYLOCSF_UNLIKELY_ORF 562, NON_CAN_SPLICE 237, PHYLOCSF_WEAK 99; PHYLOCSF_TOO_SHORT (in info) 167,134, 95 transcripts: 45 of them absent from `phylocsf_data`, others numbered past the table's last exon.
- Mode B (fastVEP v0.6.2 + loftee against VEP 115 + LOFTEE): on 13 M LoF entries of T2+T4 and 4,102 of 36 production families, no difference where the two annotators give LOFTEE the same inputs. The rest: start/stop-codon indels where fastVEP follows VEP 116's rules, transcripts missing from VEP's cache, and two transcripts on an unplaced contig fastVEP cannot read (docs/ROADMAP.md, phase 3).
- VEP's 112 cache lacks 22 of the 2,030 GENCODE-basic coding transcripts of chr21–22 that the Ensembl 112 GFF3 has: readthroughs (PRR5-ARHGAP8, IFNAR2-IL10RB, CFAP298-TCP10L...), novel proteins, gene/pseudogene loci (CYP2D7, GSTT2, FAM246C). `--gencode_basic` also drops the 748 non-basic ones, as in production.
