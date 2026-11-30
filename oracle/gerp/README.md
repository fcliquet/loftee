# GERP oracle

How LOFTEE's `get_interval_gerp` (`gerp_dist.pl:70-79`, grch38) behaves, measured on
2026-11-30 in `ensemblorg/ensembl-vep:release_115.0` (Bio::DB::BigWig) against
`gerp_conservation_scores.homo_sapiens.GRCh38.bw` (sha256 in `resources/SHA256SUMS`).

## Files

- `make_intervals.py`: 300 random exons of Ensembl 112 (chromosomes 1, 2, 17, X),
  forward, reversed and partial, plus fixed spans from 1 bp to 20 kb (1,230 intervals).
- `gerp_probe.pl`: prints LOFTEE's value (its code verbatim) next to the summary
  feature, its mean and validCount, and the exact base-level sum from the raw records.
- `golden_gerp_intervals.tsv`: the probe's output, the reference for the `loftee-kent` tests.

Run:

```bash
python3 make_intervals.py ../../resources/ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz 300 > intervals.tsv
docker run --rm --platform linux/amd64 -v $PWD/../../resources:/data:ro -v $PWD:/work \
  ensemblorg/ensembl-vep:release_115.0 \
  bash -c 'perl /work/gerp_probe.pl /data/gerp_conservation_scores.homo_sapiens.GRCh38.bw < /work/intervals.tsv > /work/out.tsv'
```

## Findings

1. **Value = span x mean of one kent summary**, where span = |b - a| + 1. Bases with no
   data count in the span but not in the mean (6 of 579 forward intervals have
   validCount < span).
2. **Reversed intervals (a > b) give exactly the forward value** (314 of 314 pairs):
   the library swaps them. Nothing to fix.
3. **No data gives 0.** The bigWig is sparse; a region with no record has an undefined
   summary score, and `binMean(undef)` contributes 0 (77 of 1,230 intervals). This
   explains the `GERP_DIST:0` rows in production.
4. **Exact up to 79 bp, zoom-level approximation from 80 bp.** The file has 10 zoom
   levels, reductions 40, 160, 640, ... 10,485,760. A one-bin summary uses the coarsest
   zoom level whose reduction is <= span / 2 (integer), so 80 bp is the first span that
   reads zoom level 0. Zoom records partly inside the interval are weighted by overlap
   (kent `bbiSummaryArrayExtended`). The approximation error against the exact sum
   reaches 47 at 100 bp, 60 at 200 bp, 159 at 400 bp and ~1,000 for long exons: enough
   to move a value across the END_TRUNC cutoff (-58).
