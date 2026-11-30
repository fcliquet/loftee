# Resources (not in git)

Data files live here locally; everything in this directory except this README and `SHA256SUMS` is ignored by git. Check a copy with `cd resources && shasum -a 256 -c SHA256SUMS`.

## Current set (copied 2026-11-30)

The files production uses. Production's VEP reads them from `/pasteur/appa/scratch/ghfc/scratch-cache/`; they were copied from its mirror on helix, `/pasteur/helix/projects/ghfc_wgs/references/scratch-cache/`. The plugin code there is the LOFTEE `grch38` branch.

| File | Size | From (helix `references/scratch-cache/`) | Used for |
|---|---|---|---|
| `gerp_conservation_scores.homo_sapiens.GRCh38.bw` | 12 GB | `ensembl-vep-plugins/` | `GERP_DIST`, `END_TRUNC` |
| `human_ancestor.fa.gz` + `.fai` + `.gzi` | 844 MB | `loftee/` | `ANC_ALLELE` (Ensembl names `1`…`22`, `X`, `Y`) |
| `loftee.sql` (SQLite, `phylocsf_summary`, 719,709 rows) | 142 MB | `ensembl-vep-plugins/` | PhyloCSF flags |
| `GRCh38.fasta` + `.fai` | 2.9 GB | `fasta/` | intron motifs, NAGNAG context; production's `--fasta` (`chr` names, 218 sequences) |
| `ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz` | 44 MB | Ensembl FTP `release-112/gff3/homo_sapiens/` | transcript models matching production's VEP cache 112 |
| `ensembl-112/Homo_sapiens.GRCh38.112.gtf.gz` | 53 MB | Ensembl FTP `release-112/gtf/homo_sapiens/` | `cds_start_NF`/`cds_end_NF` tags, which the GFF3 drops |

The Ensembl files match Ensembl's `CHECKSUMS` (BSD sum). Upstream LOFTEE downloads: `https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/`.

Also, for the oracle: `vep-cache/homo_sapiens/112_GRCh38` (26 GB, production's VEP cache, from helix `references/ensembl-vep-data/`) and `vep-cache-mini/` (its chromosomes 21 and 22 only). Not in `SHA256SUMS` (1,428 entries).

See [docs/RESOURCES.md](../docs/RESOURCES.md) for how each is used and packed.
