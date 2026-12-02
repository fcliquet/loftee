# LOFTEE v1 rules

The behaviour of the LOFTEE VEP plugin to reproduce in loftee, read from the source on 2026-11-30. Citations are `file:line` on the `grch38` branch (= the copy deployed in production), unless marked `master` (GRCh37). This is the specification: each rule below needs a test ([LOFTEE validation](VALIDATION.md)).

## Entry and confidence (`LoF.pm` `run`, 144–330)

Called once per transcript × alternative allele (`feature_types` = Transcript, 58–60).

1. **Not protein-coding → nothing** (156–158): `biotype ne "protein_coding"` returns `{}`, so all four fields are empty.
2. Variables (162–169):
   - `genic` = not upstream/downstream;
   - `5UTR` / `3UTR` from `utr_splice.pl` (below);
   - `other_lof` = `stop_gained` or `frameshift_variant` in the consequences;
   - `vep_splice_lof` = `splice_acceptor_variant` or `splice_donor_variant`.
3. Splice predictions (172–220) run only if `run_splice_predictions` (default **0** on `grch38`, 98; **1** on `master`), and only for genic variants that are neither UTR nor `other_lof`. They can set `loftee_splice_lof` and `lof_position` (see [Splice predictions](#splice-predictions-optional)).
4. Confidence (222–234):
   - `HC` if `vep_splice_lof` or `other_lof`;
   - else `OS` if `loftee_splice_lof`;
   - else return: nothing, or only `LoF_info` if splice predictions wrote features (unless `apply_all`).
5. End (316–329): **any filter turns `HC`/`OS` into `LC`**, and `LoF_filter` = filters joined by `,`. `LoF_flags` and `LoF_info` are written when not empty.

Note: with `apply_all` true, a non-LoF variant gets `LoF` = empty string but can still get filters; since `confidence ne ''` fails, it never becomes LC (317).

## Filters, flags and info, in output order

The order of `@filters`, `@flags` and `@info` is the order of the code, and the output must keep it.

| # | Name | Kind | Condition | Source |
|---|---|---|---|---|
| 1 | `PERCENTILE:<x>` | info | `other_lof` and `cds_end` defined. `x = cds_end / (cdna_coding_end − cdna_coding_start + 1)` (`fast`) or `/ length(translateable_seq)` (`slow`) | 237–239, 438–452, 404–420 |
| 2 | `END_TRUNC` (percentile) | filter | only if `use_gerp_end_trunc` is false: `x >= 1 − filter_position` (0.05) | 240–241 |
| 3 | `GERP_DIST:<g>`, `BP_DIST:<d>` | info | GERP mode (default): `lof_position` = splice-prediction position, else the start of the variant's slice. `(g, d) = get_gerp_weighted_dist` | 243–248 |
| 4 | `DIST_FROM_LAST_EXON:<D>`, `50_BP_RULE:PASS/FAIL` | info | if `exon_number`: `D = d − last_exon_coding_length`; FAIL if `D <= 50` | 249–253, 563–597 |
| 5 | `END_TRUNC` (GERP) | filter | `D <= 50` **and** `g <= gerp_end_trunc_cutoff` (−58) | 254 |
| 6 | `NO_EXON_NUMBER` | flag | GERP mode and no `exon_number` | 255–257 |
| 7 | `EXON_INTRON_UNDEF` | filter | `other_lof`, `exon_number` set but… `!defined(exon_number)`: unreachable inside this branch, kept for fidelity | 262–264, 433–436 |
| 8 | `SINGLE_EXON` | flag | `other_lof` and total exons == 1 | 265–266, 455–459 |
| 9 | `INCOMPLETE_CDS` | filter | `check_complete_cds` true and transcript has `cds_start_NF` or `cds_end_NF` | 268–270, 423–431. **Upstream bug**: `get_all_Attributes` returns an array reference, always defined, so with `check_complete_cds:true` every multi-exon stop-gained/frameshift row gets `INCOMPLETE_CDS` (oracle: 170 of 170 rows, none of whose transcripts has the tag; `oracle/golden/smoke_complete_cds.lof.tsv.gz`) |
| 10 | `PHYLOCSF_TOO_SHORT` | **info** (not a flag, upstream #97) | `conservation_file` set and no row for (transcript, exon) | 274–278 |
| 11 | `ANN_ORF:<s>`, `MAX_ORF:<m>` | info | row found | 279–280 |
| 12 | `PHYLOCSF_UNLIKELY_ORF` / `PHYLOCSF_WEAK` | flag | `s < 0`: UNLIKELY if `m > 0`, else WEAK | 281–284 |
| 13 | `EXON_INTRON_UNDEF` | filter | `intron_number` set but undefined (unreachable likewise) | 290–292 |
| 14 | `INTRON_SIZE:<n>` | info | any variant with `intron_number`: length of that intron | 295–296, 509–516 |
| 15 | `SMALL_INTRON` | filter | `n < min_intron_size` (15). In Ensembl 112 these introns are all 1–5 bp, and only deletions spanning one get its intron number (oracle: `make_small_intron_dels.py`) | 297 |
| 16 | `GC_TO_GT_DONOR` | filter | `splice_donor_variant`, the intron starts with `GC`, and the transcript-strand ref is `C` and alt `T` | 299–300, 349–370 |
| 17 | `NON_CAN_SPLICE` | flag | `vep_splice_lof` and the intron does not start with `GT` **or** end with `AG` | 302, 518–523, 372–402 |
| 18 | `5UTR_SPLICE` / `3UTR_SPLICE` | filter | `vep_splice_lof` and the 5′/3′ UTR test | 303–304 |
| 19 | `NAGNAG_SITE` | flag | `splice_acceptor_variant` and the 9-bp context matches `AG.AG` | 306–307, 484–502 |
| 20 | `ANC_ALLELE` | filter | `human_ancestor_fa` set, the variant is a biallelic SNV (allele string of length 3, no `-`), and the ancestral base (uppercased) == the alt allele on the forward strand | 312–314, 525–545 |

The intronic block (13–19) runs for **every** LoF with an `intron_number`, not only splice variants. A frameshift whose CSQ has an INTRON number (spanning an exon–intron boundary) gets `INTRON_SIZE` and can get `SMALL_INTRON`.

### Details that change the output

- **GERP distance** (`gerp_dist.pl:4–68`). It loops over all exons of the transcript in transcript order (Ensembl `get_all_Exons`, which includes UTR-only exons), skipping exons upstream of `pos`:
  - **last coding exon** (the exon spanning the stop codon, 37–42): interval from `pos` (if inside) or the exon start in transcript direction, to `coding_region_end` (+) / `coding_region_start` (−);
  - **exon containing `pos`**: `pos` to the exon end in transcript direction;
  - **other exons**: the whole exon, **including exons after the stop codon** (3′ UTR-only exons are not excluded).

  `BP_DIST` adds `abs(end − start)` per exon, which is **not** +1: one base short per exon. `GERP_DIST` adds `get_interval_gerp(chr, start, end)` = `Bio::DB::BigWig` summary feature: `length × binMean` (70–79).
  - On the − strand, `start > end` for the partial intervals; the library swaps them, and the value equals the forward one (measured on 314 pairs).
  - The value is span × mean of one kent summary (span = |b − a| + 1; bases with no data count in the span but not the mean; no data at all gives 0). The summary is **exact below 80 bp** and comes from **zoom levels** from 80 bp: kent picks the coarsest zoom whose reduction (40, 160, 640, …) is ≤ span / 2 and weights partly-overlapping zoom records by overlap. See `oracle/gerp/README.md`.
- **`get_last_exon_coding_length`** (563–597): walks from the last exon back to the affected exon. It finds the exon containing the stop codon and returns `stop − exon.start` (+) or `exon.end − stop` (−), again without +1. It returns **−1000** if not found.
  - So `D = d − L` with that sentinel. A single-exon transcript gives a negative `D`, so `50_BP_RULE:FAIL` always (upstream #48).
- **`lof_position` for a frameshift** is the variant's own start, not the new stop codon.
- **`cds_end` with VEP `--hgvs`** (production runs it): to write HGVSp, VEP shifts each insertion or deletion as far as it can 3′ along the transcript (`TranscriptVariationAllele::_genomic_shift`, `perform_shift`), and `_get_alternate_cds` leaves the TranscriptVariation's `cds_start`/`cds_end` cached at the shifted position. The CSQ's `CDS_position` is written before (`OutputFactory.pm:1685`), the plugin runs after (`run_plugins`, line 397). So the plugin's PERCENTILE of an indel in a repeat is that of its 3′-shifted copy; GERP_DIST still uses the unshifted slice start. When the shifted copy leaves the coding sequence, VEP's mapper finds a gap and the unshifted value stays. An insertion on an intron/exon edge that shifts into the exon takes the shifted base's own CDS number. Reproduced on 36 production families (662 rows differ without it, none with it): `loftee-core/src/shift.rs`.
- **`cds_end`** is VEP's `TranscriptVariation->cds_end` (oracle, 2026-11-30). SNVs and deletions: the higher number of the CSQ `CDS_position` (`218-218`). **Insertions**: VEP uses start = end + 1, so `cds_start` > `cds_end` and `cds_end` is the **lower** number of the CSQ pair (`218-219` gives 218; `PERCENTILE:0.995433789954338` = 218/219). The variant slice of an insertion starts at the base after the VCF anchor (`T>TA` at 30,501,872: start 30,501,873, end 30,501,872), so that is `lof_position`.
- **5′/3′ UTR test** (`utr_splice.pl:3–35`):
  - `5UTR`: variant slice `end < coding_region_start` (+) or `start > coding_region_end` (−);
  - `3UTR`: `start > coding_region_end` (+) or `end < coding_region_start` (−).

  These are genomic tests, so an intronic splice variant in a UTR intron is "UTR".
- **Intron motif** (372–402): the intron sequence from the Ensembl API (`Intron->seq`, transcript strand). It is cached on the transcript object, keyed by intron index.
- **GC_TO_GT_DONOR** compares `feature_seq` of the TranscriptVariationAlleles (transcript strand), and takes the **first two** alleles as `(ref, alt)` (363). On a multi-allelic record this picks the first alt.
- **NAGNAG** (484–502): `feature_Slice->expand(4,4)` (9 bp for an SNV), reverse-complemented on the − strand. It only fires when the context is 9 bp: SNVs and 1-bp deletions (oracle: both seen); never insertions, whose slice has start > end. The cache key is per variation feature, not per transcript: the first transcript's strand decides for all transcripts of that variant (cached at 489–493). **This is a cross-transcript side effect to reproduce.**
- **Ancestral allele** (525–545): shells out `samtools faidx <fa> <seq_region_name>:<start>-<end>`. Any failure gives an empty string, so the filter is silently off. In production the failure is that `samtools` is not in the `ensembl-vep:release_115.0` image (`Can't exec "samtools"` at line 539, confirmed in the oracle). The chromosome name is not a problem inside VEP: VEP renames the input's `chr21` to `21` before plugins see the variant.
- **PhyloCSF** (547–561): `SELECT * FROM phylocsf_summary WHERE transcript = ? AND exon = ?` with the **unversioned** stable ID and the exon *number* (1-based, transcript order). Values print as Perl stringifies the SQLite REAL (`-56.769`).
  - The exon number is VEP's text: `2-3` (a deletion across two exons) is compared as text with the INT column and finds no row, so such rows get `PHYLOCSF_TOO_SHORT`. Elsewhere Perl reads `2-3` as 2 (the last-exon walk, the intron index).
  - The table's rows are the coding part of each exon without the stop codon, `start` 0-based and `stop` inclusive, and `phase` is the GTF frame (bases before the first full codon). Checked on the 33,000 exons of the T2/T4 transcripts the table has: 31,151 equal in coordinates and frame.
- **Number formatting**: Perl stringifies numbers with `%.15g` (`PERCENTILE:0.690265486725664`, `GERP_DIST:-466.968362774235`). Integers print bare.
- **Separators**: the plugin joins with `,`. VEP's VCF writer then turns `,` into `&` inside CSQ (production shows `&`). Tab output keeps `,`.
- **Options parsing** (67–72): `key:value` only, and a value containing `:` is dropped. `'false'` is truthy in Perl: `use_gerp_end_trunc:false` does **not** turn the GERP mode off (only `0` does). `human_ancestor_fa` and `conservation_file` compare `lc(...) ne 'false'`.

## Parameters (grch38 defaults, 73–131)

| Parameter | Default | Our production ini |
|---|---|---|
| `loftee_path` | `/vep/loftee/` | the reference cache's plugins dir |
| `human_ancestor_fa` | `false` | `.../loftee/human_ancestor.fa.gz` (but see `ANC_ALLELE` above) |
| `conservation_file` | `false` | `.../loftee/loftee.sql` |
| `gerp_bigwig` | `loftee_path` + `gerp_conservation_scores.homo_sapiens.GRCh38.bw` | `.../loftee/gerp_conservation_scores.homo_sapiens.GRCh38.bw` |
| `use_gerp_end_trunc` | `'true'` | default |
| `gerp_end_trunc_cutoff` | −58 | default |
| `filter_position` | 0.05 (only without GERP) | default |
| `min_intron_size` | 15 | default |
| `fast_length_calculation` | `fast` | default |
| `check_complete_cds` | `false` | default |
| `run_splice_predictions` | 0 | default |
| `apply_all` | `false` | default |
| splice parameters | see the README (donor/acceptor cutoffs 0.98/0.99, MES 6/7, rescue 8.5, de novo 0.995…) | unused |

## GRCh37 (`master`)

`--assembly GRCh37` follows `master` at c7a87df (2026-12-01). The copy deployed in production (`tools/loftee-1.0.3_GRCh37`) is `master` without 5de737f, so without the `NO_EXON_NUMBER` flag: a frameshift or stop-gained with no exon number goes through the 50-bp rule there (upstream #35, #50). Every other file is the same. The differences from `grch38`, from `diff`:

- **GERP**:
  - partial exons: per-base sums from a tabix file (`GERP_scores.final.sorted.txt.gz`, `gerp_file`), the interval swapped if `a > b` (`master gerp_dist.pl:79–99`), so exact sums with no zoom. The index is VCF-format and the file has no REF column, so htslib 1.24's `tabix` drops the first base of every query (a zero-length record). htslib 1.9, in the oracle image, returns the whole interval, as loftee does. Upstream's sums thus depend on the installed tabix;
  - whole exons: the `gerp_exons` table of `phylocsf_gerp.sql` (`get_exon_gerp`, transcript unversioned, exon index + 1). Each row equals the exon's per-base sum (579 of 579 exons checked). 55 Ensembl 87 coding transcripts have no rows, and their whole exons count as 0 (fix `gerp-exons-missing` sums them from the file);
  - **cutoff hard-coded at +180** (`master LoF.pm:268`; upstream #105);
  - GERP is always used (no `use_gerp_end_trunc` switch).
- **Info order**: `GERP_DIST`, `BP_DIST`, then `PERCENTILE` (`grch38` writes PERCENTILE first).
- PhyloCSF: table `phylocsf_data`, column `exon_number` (630,428 rows; `chr` names, strand and phase as in `phylocsf_summary`, but `end_coordinate` is 0-based like the start: all 630,428 rows are the Ensembl 87 GTF's CDS minus one at both ends, phase equal to the GTF frame. loftee reads it plus one). `max_score` is the best frame; `corresponding_orf_score` equals it in 97% of rows, and 5,770 rows can give PHYLOCSF_UNLIKELY_ORF.
- `human_ancestor_fa` defaults to `human_ancestor.fa.rz`, so ANC_ALLELE is **on** by default.
- **`run_splice_predictions` defaults to 1**: loftee does the same for GRCh37 (phase 6; `--no-splice-predictions` turns them off). See [Splice predictions](#splice-predictions-optional).
- `skip_lof_info` option (`--skip-lof-info`, also offered for GRCh38).

## Splice predictions (optional)

`extended_splice.pl`, `splice_site_scan.pl`, `de_novo_donor.pl`, `svm.pl`, `loftee_splice_utils.pl`, MaxEntScan (`maxEntScan/score3.pl`, `score5.pl`, the `splicemodels/` tables) and `splice_data/` (logistic models, SVM support vectors, ESE/ESS/ISE/ISS motifs).
- Outputs: `DONOR_DISRUPTING`/`ACCEPTOR_DISRUPTING`, `NON_*_DISRUPTING` filters, `RESCUE_*` filters, `DE_NOVO_DONOR`, and features in `LoF_info`.
- Konrad calls these experimental (upstream #29, #72), and they are disabled on GRCh38.
- They run for a genic variant (not upstream/downstream) that is neither UTR (`check_5UTR`/`check_3UTR`, intronic included) nor stop_gained/frameshift (`LoF.pm:186`). So they never change a stop or frameshift call, and `lof_position`, which they set, is never read (the GERP distance only runs for those).
- What they change:
  - a VEP splice donor/acceptor variant gets the filter `NON_DONOR_DISRUPTING`/`NON_ACCEPTOR_DISRUPTING` when the model says the site survives, or `RESCUE_DONOR`/`RESCUE_ACCEPTOR` when it is disrupted but a site within 15 bp scores above 8.5 and keeps the frame without a stop: both make it LC;
  - any other variant (missense, synonymous, intronic...) becomes `OS` when it disrupts a site without rescue, or creates a de novo donor (`DE_NOVO_DONOR`, SVM probability above 0.995) that truncates or extends the exon out of frame or through a stop (upstream #29);
  - `LoF_info` gets the features on any entry the models looked at, LoF or not.
- The features are added by iterating a Perl hash (`LoF.pm:193, 205, 229`), whose order is random per run. Compare `LoF_info` as a set (`loftee compare --info-as-set`); loftee writes them in the order the source lists them.
- `logreg` sums the model's terms in hash order too, so `*_DISRUPTION_PROB` can change in its last digit from one run of upstream to the next (both values seen within one run).
- Numbers: MaxEntScan, the SVM and the logistic models go through `log` and `exp`. With glibc, as upstream's Perl in the VEP image, loftee's MaxEntScan scores equal upstream's to the last bit on all 262,144 9-mers and 300,000 23-mers; with macOS's libm, 139 of those 562,144 differ by one ulp (9 visible in Perl's 15 digits). Production runs on Linux.
- Perl details reproduced:
  - `substr` past either end (undef reads as empty, a negative offset or length counts from the end);
  - in `check_for_denovo_donor`, a variant at a junction without exon or intron number gets the 0-based index of the first intron it touches, then used as if 1-based (`$introns[$number - 1]`: index −1 is the last intron);
  - the two junctions are ordered by a string sort (`sort ($ref_junc, $new_junc)`: 1001 before 999);
  - the branch point regex finds non-overlapping matches (`/g`);
  - a "SNV" branch for any allele that is neither insertion nor deletion: an MNP replaces one base;
  - `mutate_seq` takes the allele on the forward strand (`$tva->allele_string`, `REF/ALT`) and reverse-complements the alt on the minus strand;
  - `$exon->seq->seq` (the next or previous exon, for the codon across the junction) is not upper-cased;
  - extended-splice GERP uses `get_bp_gerp` (one `tabix` per base, `master`) and is gated on `conservation_file`, not on the GERP file; in the `grch38` branch the same call passes an undefined database.
- Where upstream dies (Ensembl's "Slice start cannot be greater than slice end", #31, #102, #114; a log of 0; an undefined exon), VEP's `eval` around the plugin swallows it and the row gets no LoF fields. loftee does the same (`Stop::Died`).

## Upstream issues that matter for a port

From the 119 issues and PRs (59 open), read 2026-11-30. Most are installation problems: Bio::DB::BigWig, samtools, paths, SQL tables. The ones about behaviour:

| Issue | What it says | Consequence for the port |
|---|---|---|
| #105 | GERP cutoff went from +180 (GRCh37) to −58 (GRCh38), so far fewer END_TRUNC | reproduce per profile; our data still has 446 END_TRUNC |
| #48 | single-exon transcripts always FAIL the 50-bp rule; UTR/non-coding exons in the loop | reproduce; document |
| #50, #104 | `GERP_DIST:0` when the GERP file is missing or unreadable, which makes END_TRUNC impossible | our tool must fail loudly on a missing resource (opt-in compat to reproduce) |
| #35, #86 | "uninitialized value in split" when a frameshift/stop has no exon number, fixed by the `NO_EXON_NUMBER` flag | reproduce the flag |
| #97 | `PHYLOCSF_TOO_SHORT` written to info, not flags | reproduce |
| #76 | `--fasta` changes results (`GC_TO_GT_DONOR` needs sequence) | always use the reference FASTA |
| #98, #116, #101, #87, #68 | `samtools faidx` missing or failing makes ANC_ALLELE silently absent | in-process FASTA access; chromosome-name synonyms; warn |
| #93, #6 | VCF formatting of the CSQ (characters needing escape) | follow VEP's CSQ escaping |
| #61, #45 | not safe with `--fork` (SQLite) | not relevant in-process |
| #29 | missense `HC` via `DE_NOVO_DONOR` | only with splice predictions |
| #31, #102, #114 | slice start > end crashes | splice predictions only |
| #84, #88, #109 | grch38 vs master confusion | explicit `--profile` |
| #11, #10 | ancestral allele matching neither REF nor ALT | current code only compares to ALT |
