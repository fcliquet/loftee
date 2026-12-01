# Pinned references

Checked 2026-11-30.

| What | Version | Commit | Notes |
|---|---|---|---|
| LOFTEE `grch38` (GRCh38 reference) | 1.0.4_GRCh38 | `a46b502a68c812c8ae0c5a5721c0603fe81cae8d` (2023-01-26) | byte-identical, Perl file by Perl file, to the copy deployed on Maestro (`/pasteur/helix/projects/ghfc_wgs/tools/loftee-1.0.4_GRCh38`) |
| LOFTEE `master` (GRCh37) | 1.0.3 | `c7a87dffe3b96a729d299ca3ccb1c25db7b44e30` (2023-01-26) | the GRCh37 oracle (`oracle/vep/Dockerfile`, `/opt/loftee-master`). The copy on Maestro (`tools/loftee-1.0.3_GRCh37`) is identical but for `LoF.pm`, which lacks 5de737f (the `NO_EXON_NUMBER` flag) |
| fastVEP | v0.6.2 | `cc741302e3ce4b39f55d9ff39a0440974dbb76f3` (2026-11-19) | crates `fastvep-cache`, `fastvep-genome`, `fastvep-core` for transcript models (phase 2) |
| VEP for the oracle | 115 (`ensembl-vep:release_115.0`) with cache 112 | | what production runs (`VEP_GRCh38_112_standard.ini`) |

The upstream LOFTEE repository has been quiet since 2023 (last push 2023-06-20, last release `v1.0.4_GRCh38` 2023-03-17).
