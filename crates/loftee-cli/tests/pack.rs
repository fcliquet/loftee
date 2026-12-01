//! `loftee pack` and `annotate --pack`: a pack built for the chr21-22
//! transcripts of Ensembl 112 gives the chr21-22 Mode A fixtures
//! byte for byte what the original files give, in compat and default mode;
//! and a pack refuses a position it does not cover. Needs `resources/` (or
//! `LOFTEE_RESOURCES`); skipped without it, as in CI.

use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use flate2::read::MultiGzDecoder;

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_loftee")
}

fn run<S: AsRef<std::ffi::OsStr>>(args: &[S]) -> (bool, String) {
    let out = Command::new(bin()).args(args).output().expect("run loftee");
    (
        out.status.success(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

/// The lines of a gzipped GFF3 on the given seqids, with its header.
fn gff3_subset(src: &Path, dst: &Path, seqids: &[&str]) {
    let reader = BufReader::new(MultiGzDecoder::new(std::fs::File::open(src).unwrap()));
    let mut out = std::io::BufWriter::new(std::fs::File::create(dst).unwrap());
    for line in reader.lines() {
        let line = line.unwrap();
        let keep =
            line.starts_with('#') || seqids.iter().any(|s| line.split('\t').next() == Some(s));
        if keep {
            writeln!(out, "{line}").unwrap();
        }
    }
}

fn records(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("##LoF_mode"))
        .map(str::to_string)
        .collect()
}

#[test]
fn pack_equals_files_and_refuses_what_it_does_not_cover() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("resources"));
    let gff3 = res.join("ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz");
    let gtf = res.join("ensembl-112/Homo_sapiens.GRCh38.112.gtf.gz");
    let fasta = res.join("GRCh38.fasta");
    if !gff3.exists()
        || !res
            .join("gerp_conservation_scores.homo_sapiens.GRCh38.bw")
            .exists()
    {
        eprintln!("skipped: no resources in {}", res.display());
        return;
    }
    let tmp = std::env::temp_dir().join(format!("loftee-pack-test-{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let sub = tmp.join("chr21_22.gff3");
    gff3_subset(&gff3, &sub, &["21", "22"]);
    let pack = tmp.join("pack");
    let s = |p: &Path| p.to_string_lossy().into_owned();
    let (ok, err) = run(&[
        "pack".into(),
        "--gff3".into(),
        s(&sub),
        "--gtf".into(),
        s(&gtf),
        "--resources".into(),
        s(&res),
        "-o".into(),
        s(&pack),
    ]);
    assert!(ok, "pack: {err}");

    for name in ["modeA_panel_every50", "modeA_panel_hgvs_every50"] {
        let vep = root.join(format!("oracle/golden/{name}.vep.vcf.gz"));
        let stripped = tmp.join(format!("{name}.vcf"));
        assert!(
            run(&[
                "strip".into(),
                "-i".into(),
                s(&vep),
                "-o".into(),
                s(&stripped)
            ])
            .0
        );
        for compat in [true, false] {
            let files = tmp.join("files.vcf");
            let packed = tmp.join("pack.vcf");
            let mode: Vec<String> = if compat {
                vec!["--compat".into()]
            } else {
                vec![]
            };
            let io = |out: &Path| vec!["-i".into(), s(&stripped), "-o".into(), s(out)];
            let a: Vec<String> = [
                vec![
                    "annotate".into(),
                    "--gff3".into(),
                    s(&sub),
                    "--gtf".into(),
                    s(&gtf),
                ],
                vec!["--resources".into(), s(&res)],
                mode.clone(),
                io(&files),
            ]
            .concat();
            let b: Vec<String> = [
                vec![
                    "annotate".into(),
                    "--pack".into(),
                    s(&pack),
                    "--fasta".into(),
                    s(&fasta),
                ],
                mode,
                io(&packed),
            ]
            .concat();
            let (ok, err) = run(&a);
            assert!(ok, "{name} files: {err}");
            let (ok, err) = run(&b);
            assert!(ok, "{name} pack: {err}");
            assert_eq!(records(&files), records(&packed), "{name} compat {compat}");
        }
    }

    // A stop-gained SNV in OR4F5 on chr1, which the pack does not cover: refused, by name.
    let vcf = tmp.join("chr1.vcf");
    std::fs::write(
        &vcf,
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|Feature_type|Feature|EXON|INTRON|CDS_position\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t69100\t.\tA\tT\t.\t.\tCSQ=T|stop_gained|Transcript|ENST00000641515|3/3||100/981\n",
    )
    .unwrap();
    let (ok, err) = run(&[
        "annotate".into(),
        "--pack".into(),
        s(&pack),
        "--fasta".into(),
        s(&fasta),
        "--gff3".into(),
        s(&gff3),
        "--gtf".into(),
        s(&gtf),
        "-i".into(),
        s(&vcf),
        "-o".into(),
        s(&tmp.join("x.vcf")),
    ]);
    assert!(!ok, "a position outside the pack was annotated");
    assert!(err.contains("is not in the pack"), "{err}");
    std::fs::remove_dir_all(&tmp).unwrap();
}
