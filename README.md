# loftee

A standalone, fast reimplementation of the [LOFTEE](https://github.com/konradjk/loftee) VEP plugin (`LoF.pm`, Konrad Karczewski), to run **after [fastVEP](https://github.com/Huang-lab/fastVEP)**, which has no plugin API, or after VEP without the plugin.

loftee is an independent reimplementation, not affiliated with or endorsed by the authors of
LOFTEE. The method is theirs: **if you use loftee, cite LOFTEE** (see [Citing](#citing)).

It reads an annotated VCF/BCF and appends `LoF`, `LoF_filter`, `LoF_flags` and `LoF_info` to each CSQ entry, as VEP writes them, so tools that read the plugin's output (`bcftools +split-vep`, pywombat) need no change.

**Status**: phase 3 under way. `loftee annotate` reproduces the plugin with `--compat` (every one of 40 M oracle CSQ entries and 25.7 M production ones). After fastVEP (Mode B), it gives the plugin's output wherever fastVEP gives the same consequence as VEP; the remaining differences are fastVEP's, at start and stop codons and in the transcript set. See [docs/ROADMAP.md](docs/ROADMAP.md).

## Citing

loftee implements the LOFTEE rules; it adds no method of its own. Results produced with it are
LOFTEE results, so please cite the original work:

- **LOFTEE** (the plugin loftee reproduces, v1):
  Karczewski KJ, Francioli LC, Tiao G, *et al.* The mutational constraint spectrum quantified from
  variation in 141,456 humans. *Nature* **581**, 434–443 (2020).
  [doi:10.1038/s41586-020-2308-7](https://doi.org/10.1038/s41586-020-2308-7) ·
  code: [github.com/konradjk/loftee](https://github.com/konradjk/loftee)
- **LOFTEE-2**, its successor, which loftee's planned extras draw on
  ([roadmap phase 7](docs/ROADMAP.md#phase-7-extras-not-decided)); cite it as well when you use them:
  Guez J, Goodrich JK, Moldovan MA, *et al.* Integrating 730,947 exome sequences with clinical
  literature improves gene discovery. *medRxiv* (2026), preprint.
  [doi:10.64898/2026.03.23.26349081](https://doi.org/10.64898/2026.03.23.26349081)

[`CITATION.cff`](CITATION.cff) holds the same references, so GitHub's "Cite this repository" gives
the LOFTEE paper. To name the tool you ran, mention loftee and its version (`loftee --version`; the
output's `##LoF_mode` header also records the fixes in force), and fastVEP if it made the
consequences.

## Behaviour

- **Reference**: LOFTEE v1, `grch38` branch for GRCh38 and `master` for GRCh37 (`--assembly`, read off the resources by default). Splice predictions follow upstream: on by default for GRCh37 (`master`), off for GRCh38; they read MaxEntScan's and LOFTEE's tables from a LOFTEE checkout (`--loftee-path`). Pinned commits are in [docs/REFERENCE.md](docs/REFERENCE.md).
- **Defaults are the best version.** Upstream bugs are fixed, and filters that are silently off upstream actually work, starting with `ANC_ALLELE`.
  - `--compat` gives the plugin's exact output, and `--compat-<fix>` turns one fix off.
  - `loftee fixes` lists the fixes and their defaults.
  - The fixes in force are written in the output header.
- **`chr1` or `1`, no option needed.** Contig names are resolved across the VCF, the transcript models and every resource, with length checks. The output keeps the input's names.
- **Same transcripts as fastVEP**: the models are read with fastVEP's own crates, from the same GFF3 or transcript cache.

## Usage

```bash
# VEP or fastVEP output, without the LOFTEE plugin
loftee annotate --gff3 Homo_sapiens.GRCh38.112.gff3.gz --gtf Homo_sapiens.GRCh38.112.gtf.gz \
    --resources resources/ -i in.vep.vcf.gz -o out.vcf.gz
# several threads (the output is the same, in the input's order)
loftee annotate --threads 8 ...
# BCF: through bcftools
bcftools view in.bcf | loftee annotate ... | bcftools view -Ob -o out.bcf
# the plugin's exact output, or with one fix off
loftee annotate --compat ...
loftee annotate --compat-phylocsf-exon-match ...
# one variant, every intermediate value
loftee explain chr21:30501872:TC:T --gff3 ... --resources resources/ -i in.vep.vcf.gz
# remove LoF fields, compare two annotated files
loftee strip -i vep_loftee.vcf.gz -o stripped.vcf
loftee compare a.vcf.gz b.vcf.gz
# two annotators on the same variants (VEP+LOFTEE against fastVEP+loftee)
loftee compare --keyed vep_loftee.vcf.gz fastvep_loftee.vcf.gz
```

With a **pack** (`loftee pack`, see [docs/RESOURCES.md](docs/RESOURCES.md#packs-loftee-pack-built-2026-12-01)), LOFTEE's 13 GB of data shrink to about 230 MB cut for one transcript set, and `annotate` needs no GFF3:

```bash
# build it once per Ensembl release, from local files or from the internet
loftee pack --gff3 Homo_sapiens.GRCh38.112.basic.gff3.gz --gtf Homo_sapiens.GRCh38.112.gtf.gz \
    --fasta GRCh38.fasta --resources resources/ -o pack_e112/
loftee pack --download --ensembl-release 112 --gencode-basic --fasta GRCh38.fasta -o pack_e112/
# then
loftee annotate --pack pack_e112/ --fasta GRCh38.fasta -i in.vep.vcf.gz -o out.vcf.gz
```

`--resources DIR` finds `gerp_conservation_scores.homo_sapiens.GRCh38.bw`, `loftee.sql`, `human_ancestor.fa.gz` and `GRCh38.fasta` by name; `--gerp-bigwig`, `--conservation`, `--human-ancestor` and `--fasta` give them one by one. By default every one is required; `--compat` runs without the missing ones, as the plugin does.

## Documentation

| File | Content |
|---|---|
| [docs/RULES.md](docs/RULES.md) | Every rule of the plugin with `file:line` citations into the Perl, parameters, output order and formatting, GRCh37 differences, behaviour-relevant upstream issues |
| [docs/DESIGN.md](docs/DESIGN.md) | Language, crates, input/output contract, the fixes and compat options, contig names, commands |
| [docs/RESOURCES.md](docs/RESOURCES.md) | The data files LOFTEE reads, and the compact packs proposed for them |
| [docs/VALIDATION.md](docs/VALIDATION.md) | How equality with the plugin is proven: oracle, test sets, comparison rules, proof gates |
| [docs/ROADMAP.md](docs/ROADMAP.md) | Phases 0–7 |
| [docs/REFERENCE.md](docs/REFERENCE.md) | Pinned upstream versions |

## Layout

| Crate | Role |
|---|---|
| `loftee-core` | The rules as pure functions; fixes, LoF fields, contig naming |
| `loftee-kent` | Port of the kent bigWig summary that upstream reaches through `Bio::DB::BigWig` |
| `loftee-resources` | GERP, ancestor, PhyloCSF and reference readers (packs in phase 4) |
| `loftee-io` | VCF/BCF and CSQ reading and writing |
| `loftee-cli` | The `loftee` binary |

## Build

```bash
cargo build --release
cargo test --workspace
```

Tests that need the data files (the GERP bigWig against the Perl oracle, the replay of the golden sets in git) look in `resources/` or `$LOFTEE_RESOURCES`, and are skipped without them. The large golden files are replayed by hand:

```bash
oracle/fetch_golden.sh 't2_*'
target/release/loftee oracle-replay data/golden/t2_a data/golden/t2_b data/golden/t2_c data/golden/t2_d
```

Data files are not in git: see [resources/README.md](resources/README.md).

A container image with fastVEP (its official release binary), loftee and htslib is on Docker Hub, tagged with loftee's version: `docker pull fcliquet/fastvep-loftee:0.0.1` (Apptainer: `docker://fcliquet/fastvep-loftee:0.0.1`). It is built from [docker/Dockerfile](docker/Dockerfile).

## Licence

Apache-2.0 ([LICENSE](LICENSE)). loftee reimplements LOFTEE, whose `grch38` branch is Apache-2.0 and `master` branch MIT. See [NOTICE](NOTICE).
