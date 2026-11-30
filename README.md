# loftee

A standalone, fast reimplementation of the [LOFTEE](https://github.com/konradjk/loftee) VEP plugin (`LoF.pm`, Konrad Karczewski), to run **after [fastVEP](https://github.com/Huang-lab/fastVEP)**, which has no plugin API, or after VEP without the plugin.

It reads an annotated VCF/BCF and appends `LoF`, `LoF_filter`, `LoF_flags` and `LoF_info` to each CSQ entry, as VEP writes them, so tools that read the plugin's output (`bcftools +split-vep`, pywombat) need no change.

**Status**: phase 0 (scaffold). Only `loftee fixes` and `loftee --version` work. See [docs/ROADMAP.md](docs/ROADMAP.md).

## Behaviour

- **Reference**: LOFTEE v1, `grch38` branch (GRCh38). The `master` branch (GRCh37) is a later option. Pinned commits are in [docs/REFERENCE.md](docs/REFERENCE.md).
- **Defaults are the best version.** Upstream bugs are fixed, and filters that are silently off upstream actually work, starting with `ANC_ALLELE`.
  - `--compat` gives the plugin's exact output, and `--compat-<fix>` turns one fix off.
  - `loftee fixes` lists the fixes and their defaults.
  - The fixes in force are written in the output header.
- **`chr1` or `1`, no option needed.** Contig names are resolved across the VCF, the transcript models and every resource, with length checks. The output keeps the input's names.
- **Same transcripts as fastVEP**: the models are read with fastVEP's own crates, from the same GFF3 or transcript cache.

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
| `loftee-resources` | GERP, ancestor and PhyloCSF readers, and the packs |
| `loftee-io` | VCF/BCF and CSQ reading and writing |
| `loftee-cli` | The `loftee` binary |

## Build

```bash
cargo build --release
cargo test --workspace
```

Data files are not in git: see [resources/README.md](resources/README.md).

## Licence

Apache-2.0 ([LICENSE](LICENSE)). loftee reimplements LOFTEE, whose `grch38` branch is Apache-2.0 and `master` branch MIT. See [NOTICE](NOTICE).
