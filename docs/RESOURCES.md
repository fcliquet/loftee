# Resources

The data files LOFTEE reads, and what loftee would do with each (2026-11-30). Sizes are from the deployed copy on helix (`tools/loftee-1.0.4_GRCh38`). Download links are in the upstream README (`personal.broadinstitute.org/konradk/loftee_data/GRCh38/`). Freddy can also copy them into the project directory on request.

## Principle

Exactness first, then compaction:

1. **Phase 2 reads the original files in-process**, which is enough to prove the logic equal.
2. **Phase 4 builds packs** (`loftee pack`): each pack holds only what LoF positions can ever ask for, under one transcript set.
   - A pack records the fingerprint of its inputs (GFF3 or cache hash, assembly, source file hashes), and `annotate` refuses a mismatch.
   - Each pack has an equality test: every value read from the pack equals the value read from the original file, over every position it covers.

Positions LOFTEE can query, given a set of protein-coding transcripts:
- **coding exons** (stop-gained and frameshift);
- **the essential splice sites**: ±1–2 intronic bases;
- **for GERP**: whole exons downstream of any coding position (UTR exons included), up to the transcript end;
- **for intron motifs**: the first and last 2 bases of every intron;
- **for NAGNAG**: ±4 around acceptor-site variants.

## GERP

- **File**: `gerp_conservation_scores.homo_sapiens.GRCh38.bw`, **12 GB**, bigWig v4, 10 zoom levels, Ensembl names (`1`…`22`, `X`, `Y`, plus GL/KI contigs; 55 chromosomes).
- **Use**: `GERP_DIST` = sum over exon intervals of `length × binMean(summary)` (`gerp_dist.pl:70–79`), through `Bio::DB::BigWig` (kent library). The bigWig is reopened on every interval.
- **The catch**: a kent summary over a region can be computed from **zoom-level records**, not bases, depending on how long the region is (best zoom ≤ half the bin size). Zoom records partly overlapping the region are weighted by overlap. So `GERP_DIST` is not the exact base-level sum, and it shows in the values: `GERP_DIST:-466.968362774235`.
  - Bases with no data count in `length` but not in the mean.
  - How a reversed interval (− strand, start > end) is handled must be measured.
- **Plan**:
  1. phase 1: confirm the algorithm with an oracle harness (Perl `Bio::DB::BigWig` in the ensembl-vep 115 image, against a Python/Rust reimplementation) on ~100,000 intervals drawn from real transcripts;
  2. port `bbiSummaryArrayExtended` and the zoom selection (`loftee-kent`);
  3. **GERP pack**: the bigWig cut down to the exonic regions of protein-coding transcripts, keeping the base records and every zoom level the summaries of those intervals can reach. Zoom records overlapping exons are kept whole, since their sums enter the weighting.

  Expected size: on the order of 100–300 MB instead of 12 GB, to measure.
- **Shortcut to consider**: whole-exon terms depend only on (transcript, exon). Precomputing them per exon with the real library leaves only the two partial intervals per variant to compute.
- **GRCh37**: per-base GERP from a tabix TSV (exact sums, intervals swapped when reversed), plus per-exon sums from `gerp_exons`. The pack is a plain per-base float array over exons, plus the exon table.

## Ancestral allele

- **File**: `human_ancestor.fa.gz` (bgzip, **844 MB**, with `.fai` 736 B and `.gzi` 747 kB), Ensembl names `1`…`22`, `X`, `Y`. Helix also has `homo_sapiens_ancestor_GRCh38.fa.gz` (832 MB) and its tar.
- **Use**: SNVs only. The ancestral base at the position, uppercased, compared with the alt. FASTA symbols are `ACGT`, lowercase, `N`, `.`, `-`.
- **Plan**:
  - phase 2: in-process bgzip random access (`noodles-fasta` with fai and gzi), with a chromosome synonym map;
  - phase 4 pack: 1 byte per base over CDS ∪ essential splice positions of the transcript set (about 40 Mb, so ~40 MB raw and a few MB zstd), or 3 bits per base. Uppercase is enough, since the comparison uppercases.

## PhyloCSF

- **File**: `loftee.sql`, SQLite, **142 MB**. One table, `phylocsf_summary` (719,709 rows, 95,433 transcripts): `chrom` (`chr1`), start, stop, gene, `transcript` (**unversioned** ENST), `exon` (number), phase, strand, `corresponding_orf_score`, `max_score`, `bases`, `bases_covered`, six frame scores.
- **Use**: two columns per (transcript, exon number).
  - Transcripts absent from this table (newer than its GENCODE release) give `PHYLOCSF_TOO_SHORT`: 419 of 2,999 coding LoF rows in our production sample.
  - Exon *numbers* are matched, so a transcript whose exon structure changed between releases gets the wrong exon's score. That is upstream behaviour too, so reproduce it; it is worth a warning in `--explain`.
- **Plan**: pack as a sorted (transcript, exon) → (f64, f64) table, ~12 MB raw. Doubles are kept so the output strings match what Perl prints from SQLite.
- **GRCh37**: `phylocsf_gerp.sql`, table `phylocsf_data`, column `exon_number`, plus `gerp_exons`.

## Reference sequence

- **File**: the run's FASTA (VEP's `--fasta`). Upstream #76 shows results change without it.
- **Use**: intron sequences (first and last 2 bases; the ref/alt for GC>GT), and the ±4 context for NAGNAG.
- **Plan**: the FASTA directly (faidx), or a pack of intron-edge and acceptor-context bases for the transcript set (tiny).

## Transcript models

- **Source**: the same GFF3 that fastVEP reads, or its transcript cache, through the `fastvep-cache` crate.
- To compare against our VEP runs, use **Ensembl 112** (our VEP cache is 112). To compare against gnomAD v4, use **Ensembl 105** (GENCODE v39).
- Ensembl's GFF3 drops `cds_start_NF`/`cds_end_NF` (fastVEP `VEP_DIVERGENCE.md`). These matter only for `INCOMPLETE_CDS` (`check_complete_cds`, off), and they can be taken from the GTF if needed.

## Splice-prediction data (phase 6)

`maxEntScan/me2x5`, `splicemodels/` (me2x3acc1–9, splice5sequences: a few MB), and `splice_data/`: logistic models (`donor_model.txt`, `acceptor_model.txt`), SVM (`de_novo_donor_SVM/sv.txt` 171 kB, center, scale, misc), donor decoys, and ESE/ESS/ISE/ISS motif lists. All small, so they can be embedded in the binary once their licence is checked.
