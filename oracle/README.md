# Oracle

The reference loftee is compared with: the real VEP + LOFTEE plugin, as production runs it.

| Path | What |
|---|---|
| `gerp/` | LOFTEE's GERP lookup measured in isolation (see `gerp/README.md`) |
| `vep/Dockerfile` | `loftee-oracle:vep115-grch38`: `ensemblorg/ensembl-vep:release_115.0` + LOFTEE `grch38` at `a46b502` in `/opt/loftee` + samtools 1.13 in `/opt/samtools/bin` (off the default PATH) |
| `vep/LoFProbe.pm` | VEP plugin that records, per protein-coding transcript x allele, what LOFTEE reads from the Ensembl API |
| `vep/run_oracle.sh` | runs VEP 115 (cache 112) with LoF and LoFProbe on a VCF, in setting `deployed` (no samtools, as production) or `corrected` (samtools on PATH) |
| `make_panel.py` | exhaustive test VCF: every SNV, 1-bp deletion and 1-bp insertion over the coding and essential splice bases of chosen transcripts |

```bash
docker build --platform linux/amd64 -t loftee-oracle:vep115-grch38 oracle/vep
python3 oracle/make_panel.py resources/ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz resources/GRCh38.fasta 21,22 20 1 > data/oracle/panel_chr21_22.vcf
oracle/vep/run_oracle.sh deployed data/oracle/panel_chr21_22.vcf data/oracle/out resources/vep-cache-mini
```

Outputs go to `data/` (not in git). The VEP cache (`resources/vep-cache*/homo_sapiens/112_GRCh38`) is production's, copied from helix `references/ensembl-vep-data/`.

## Findings so far

- `samtools` is not in `ensembl-vep:release_115.0`. The plugin logs `Can't exec "samtools"` at `LoF.pm:539` for every SNV LoF and ANC_ALLELE stays empty: this is why production never sets it.
- VEP renames the input's `chr21` to `21` to match its cache, so the plugin's `samtools faidx` gets a name the ancestor FASTA has. Chromosome naming is not a second cause.
- `$tr->{coding_region_start}` / `{coding_region_end}`, which LOFTEE reads straight from the object hash (`utr_splice.pl`, `gerp_dist.pl`, `LoF.pm:572-574`), are empty until VEP has called the accessor. They were set on every LoF row of the smoke run (269), empty on 13 upstream/downstream rows; only `apply_all` could reach an empty one.
- Speed under amd64 emulation on the M-series Mac: ~1,500 variants in under 9 s.
