# Validation

How loftee proves it gives the LOFTEE plugin's output (2026-11-30). The approach borrows the `code-modernization` plugin's proof rules:
- run old and new on the same inputs and compare every field;
- list every accepted difference with its reason;
- add invented edge cases;
- a deliberate break must turn the tests red;
- give a verdict per rule.

## The oracle

- **VEP 115 + LOFTEE `grch38`** at a pinned commit, in `ensembl-vep:release_115.0`, with Bio::DB::BigWig as our production has it. It uses the same cache (112), FASTA, `human_ancestor.fa.gz`, `loftee.sql` and GERP bigWig as production.
- **Two oracle settings**:
  - **`ghfc` as deployed**: our ini, which reproduces production including the silent ANC_ALLELE;
  - **`grch38` corrected**: ANC_ALLELE working, by renaming the ancestor FASTA's chromosomes to `chr*` or running VEP with `--synonyms`, and checking that `samtools` is in the image.

  The difference between the two is itself a result: how many LC calls production misses.
- **A Perl harness** next to VEP for the low-level parts:
  - calls `get_interval_gerp` on chosen intervals (forward, reversed, 1 bp, exon-long, multi-zoom);
  - calls `get_last_exon_coding_length` and `get_gerp_weighted_dist` on chosen transcripts and positions;
  - dumps the Ensembl transcript fields the plugin reads (exons in order, `coding_region_start/end`, `cdna_coding_start/end`, intron sequences).

  The last of these checks our transcript models apart from any rule.
- Runs on the production cluster (Apptainer) or locally in Docker with copies of the data (Docker on the Mac cannot see the network share).

## Test sets

| Set | Content | Purpose |
|---|---|---|
| **T1 unit** | hand-built transcripts and variants, one or more per rule and branch in [LOFTEE v1 rules](RULES.md): both strands, single exon, UTR-only exons after the stop, stop codon split across exons, introns of 14/15/16 bp, GC–AG and AT–AC introns, NAGNAG contexts, multi-allelic records, insertions at exon edges, missing PhyloCSF rows | rule coverage; runs in CI without data |
| **T2 exhaustive panel** | ~500 real transcripts chosen for edge cases (the list above, plus the transcripts behind our END_TRUNC/SINGLE_EXON/NAGNAG rows). **Every SNV** at every coding base and essential splice base; every 1-bp deletion and every 1-bp insertion (4 bases); deletions of 2–30 bp across exon–intron boundaries and the stop codon | the bulk of the proof |
| **T3 production** | our existing VEP+LOFTEE BCFs (`*.VEP_GRCh38_112_standard.annotated.bcf`), stripped of the four LoF columns and re-annotated (no VEP run needed): 4,004 LoF rows in the first 36 families, the whole cohort later | real data, the `ghfc` profile with ANC_ALLELE off |
| **T4 chromosome** | all of chr21 and chr22: every coding SNV and 1-bp indel | geometry at scale |
| **T5 gnomAD v4.1** | the `vep` INFO of the gnomAD v4.1 exome/genome sites VCFs (VEP 105, GENCODE v39, LOFTEE `grch38` with ancestor, conservation and GERP): millions of LoF annotations, indels included | an independent oracle with ANC_ALLELE working. Needs the Ensembl 105 GFF3; gnomAD's exact LOFTEE parameters are to confirm (upstream #71) |
| **T6 GRCh37** | `master` on GRCh37: the chr21–22 panel of 24 Ensembl 87 `basic` transcripts (194,155 variants) and 825 ANC_ALLELE targets, through VEP 115 with cache 112_GRCh37 | phase 5 (phase 6 adds splice predictions); passed with `run_splice_predictions:0` on 2026-12-01, and with master's default `run_splice_predictions:1` on 2026-12-02 (docs/ROADMAP.md) |

## Two comparison modes

- **Mode A: VEP input.** Our tool reads VEP's own CSQ (LOFTEE columns stripped) and the matching Ensembl GFF3. It tests the **LOFTEE logic and resources** alone. Target: **identical under `--compat`**. The default mode is then compared as below.
- **Mode B: fastVEP input.** fastVEP annotates the same VCF, then our tool runs, compared with VEP+LOFTEE. It tests the **whole replacement**. Every difference must trace to a consequence or transcript difference between fastVEP and VEP, cross-referenced with fastVEP's `VEP_DIVERGENCE.md`. A difference with the same consequence and transcript is a bug of ours.

## Comparison rules (`loftee compare`)

The key is (CHROM, POS, REF, ALT, Feature).
- `LoF`, `LoF_filter`, `LoF_flags`: exact, order included.
- `LoF_info`: exact string, entry by entry, with numeric entries parsed and reported separately if a string differs.
- `GERP_DIST` gets one documented tolerance (|Δ| ≤ 1e−9 relative) **only if** an exact match proves impossible after the kent port, and it must never flip `END_TRUNC`.
- With splice predictions: `LoF_info` compared as a set (`--info-as-set`); `*_DISRUPTION_PROB` may differ in its last digits (upstream sums the logistic model in hash order and is not stable itself), and with macOS's libm MaxEntScan and the SVM may differ by ulps (`--tolerance 1e-12`). Check exactness with the Linux binary.
- A row LOFTEE writes and we don't, or the reverse, is always a failure.

**Output**: per rule, counts of tested, equal and different rows, the accepted differences with reasons, and a verdict: PROVEN (every case equal on T1–T4 and Mode A on T5), PARTLY PROVEN (accepted differences only), or NOT PROVEN.

## Fixes: attributing every difference

The defaults fix upstream bugs ([Technical description](DESIGN.md)), so default output differs from the plugin by design. To keep that controlled:

1. `--compat` must equal the oracle (Mode A).
2. Each fix is turned on **alone** over `--compat`. Its differences are listed (rows, fields, before/after) and checked against what the fix should change, for example:
   - `anc-allele` changes only SNVs whose ancestral base equals the alt, only adding `ANC_ALLELE`;
   - `phylocsf-flag` only moves one token.
3. All fixes together must give exactly the union of the single-fix differences. Any leftover difference means two fixes interact, or there is a bug.
4. For `anc-allele`, the corrected oracle setting (VEP with ANC_ALLELE working) is a second, independent check.
5. **Contig names**: T3 is run on a `chr` copy and a non-`chr` copy (renamed with `bcftools annotate --rename-chrs`). The outputs must be identical apart from the names.

The summary gives, per cohort, what the defaults change against production: rows moving HC→LC, by fix. This is the number to look at before switching ghfc-ngs.

## Proof gates

1. **Canary**: changing one threshold (`min_intron_size` 15→16, the 50-bp rule to 51, the cutoff −58→−57) or one resource byte must make T1/T2 fail. This shows the tests can see a change.
2. **Fresh run**: counts come from the run's own result files, and a run that tested 0 rows fails.
3. **Resource packs**: every pack is compared with the original file at every position it covers, and Mode A is rerun with packs.
4. **Determinism**: two runs, 1 and N threads, produce byte-identical output.
5. **Performance**: time and memory on T3, against VEP+LOFTEE on the same input.

## Open points to settle in the oracle (phase 1)

- How `Bio::DB::BigWig` handles reversed intervals, and which zoom level kent picks for each length.
- `cds_end` and the variant slice start for insertions and for deletions that span an exon edge, as VEP gives them to the plugin. The CSQ `CDS_position` string alone may not show it.
- Whether VEP's `get_all_Exons`/`get_all_Introns` (cache 112) and fastVEP's GFF3 models agree for all protein-coding transcripts (the Perl harness dump against our model dump).
- Why ANC_ALLELE is absent in production: chromosome names or `samtools`.
