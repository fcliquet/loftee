# Resources (not in git)

Data files go here locally; everything in this directory except this README is ignored by git. Sizes are from the Maestro copy (`/pasteur/helix/projects/ghfc_wgs/tools/loftee-1.0.4_GRCh38`). Upstream downloads: `https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/`.

| File | Size | Used for |
|---|---|---|
| `gerp_conservation_scores.homo_sapiens.GRCh38.bw` | 12 GB | `GERP_DIST`, `END_TRUNC` |
| `human_ancestor.fa.gz` + `.fai` + `.gzi` | 844 MB | `ANC_ALLELE` |
| `loftee.sql` (SQLite) | 142 MB | PhyloCSF flags |
| Ensembl 112 GRCh38 GFF3 | | transcript models matching the VEP cache 112 used in production |
| GRCh38 reference FASTA + `.fai` | | intron motifs, NAGNAG context |

See [docs/RESOURCES.md](../docs/RESOURCES.md) for how each is used and packed.
