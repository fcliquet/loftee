//! Mode A on the VEP outputs kept in git (`oracle/golden/modeA_*.vep.vcf.gz`:
//! every 50th record of the chr21/22 panel, the same run with VEP `--hgvs`
//! (indels 3'-shifted for PERCENTILE), the ANC_ALLELE targets, the
//! small-intron deletions): strip the plugin's fields, run `loftee annotate
//! --compat` with the Ensembl 112 GFF3 and GTF, and every CSQ entry must come
//! back identical. Needs `resources/` (or `LOFTEE_RESOURCES`); skipped
//! without it, as in CI.

use std::path::PathBuf;
use std::process::{Command, Stdio};

#[test]
fn compat_reproduces_the_plugin() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("resources"));
    let gff3 = res.join("ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz");
    let gtf = res.join("ensembl-112/Homo_sapiens.GRCh38.112.gtf.gz");
    if !gff3.exists() || !res.join("GRCh38.fasta").exists() {
        eprintln!("skipped: no resources in {}", res.display());
        return;
    }
    let bin = env!("CARGO_BIN_EXE_loftee");
    let tmp = std::env::temp_dir().join(format!("loftee-mode-a-{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    for name in [
        "modeA_panel_every50",
        "modeA_anc_targets",
        "modeA_small_intron_dels",
    ] {
        let vep = root.join(format!("oracle/golden/{name}.vep.vcf.gz"));
        let stripped = tmp.join(format!("{name}.stripped.vcf"));
        let ours = tmp.join(format!("{name}.loftee.vcf"));
        let ok = Command::new(bin)
            .args(["strip", "-i"])
            .arg(&vep)
            .arg("-o")
            .arg(&stripped)
            .status()
            .unwrap();
        assert!(ok.success(), "strip {name}");
        let ok = Command::new(bin)
            .args(["annotate", "--compat", "--gff3"])
            .arg(&gff3)
            .arg("--gtf")
            .arg(&gtf)
            .arg("--resources")
            .arg(&res)
            .arg("-i")
            .arg(&stripped)
            .arg("-o")
            .arg(&ours)
            .stderr(Stdio::null())
            .status()
            .unwrap();
        assert!(ok.success(), "annotate {name}");
        let out = Command::new(bin)
            .arg("compare")
            .arg(&vep)
            .arg(&ours)
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "{name}: {text}");
    }
    std::fs::remove_dir_all(&tmp).unwrap();
}

/// GRCh37 (`master`): every 50th record of the GRCh37 chr21-22 panel, and
/// the 825 GRCh37 ANC_ALLELE targets, through VEP 115 (cache 112_GRCh37) +
/// LOFTEE master, reproduced in compat mode from `resources/grch37` and the
/// Ensembl 87 GFF3. Skipped without them.
#[test]
fn grch37_compat_reproduces_master() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("resources"))
        .join("grch37");
    let gff3 = res.join("ensembl-87/Homo_sapiens.GRCh37.87.gff3.gz");
    let gtf = res.join("ensembl-87/Homo_sapiens.GRCh37.87.gtf.gz");
    if !gff3.exists() || !res.join("GERP_scores.final.sorted.txt.gz").exists() {
        eprintln!("skipped: no GRCh37 resources in {}", res.display());
        return;
    }
    let bin = env!("CARGO_BIN_EXE_loftee");
    let tmp = std::env::temp_dir().join(format!("loftee-mode-a37-{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    for name in ["modeA37_panel_every50", "modeA37_anc_targets"] {
        let vep = root.join(format!("oracle/golden/{name}.vep.vcf.gz"));
        let stripped = tmp.join(format!("{name}.stripped.vcf"));
        let ours = tmp.join(format!("{name}.loftee.vcf"));
        let ok = Command::new(bin)
            .args(["strip", "-i"])
            .arg(&vep)
            .arg("-o")
            .arg(&stripped)
            .status()
            .unwrap();
        assert!(ok.success(), "strip {name}");
        let out = Command::new(bin)
            .args(["annotate", "--compat", "--no-splice-predictions", "--gff3"])
            .arg(&gff3)
            .arg("--gtf")
            .arg(&gtf)
            .arg("--resources")
            .arg(&res)
            .arg("-i")
            .arg(&stripped)
            .arg("-o")
            .arg(&ours)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "annotate {name}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let header = std::fs::read_to_string(&ours).unwrap();
        assert!(
            header.contains("assembly=\"GRCh37\""),
            "assembly not read off the files"
        );
        let out = Command::new(bin)
            .arg("compare")
            .arg(&vep)
            .arg(&ours)
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "{name}: {text}");
    }
    std::fs::remove_dir_all(&tmp).unwrap();
}

/// GRCh37 with splice predictions (`master`'s default) on VEP output kept in
/// git, against LOFTEE's tables in `resources/grch37/loftee` (a LOFTEE
/// checkout). `LoF_info` is compared as a set (upstream writes the features
/// in Perl's hash order) and numbers within 1e-12 (`logreg` sums in hash
/// order; macOS's libm differs from glibc's in the last bit).
#[test]
fn grch37_splice_predictions_reproduce_master() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("resources"))
        .join("grch37");
    let gff3 = res.join("ensembl-87/Homo_sapiens.GRCh37.87.gff3.gz");
    let gtf = res.join("ensembl-87/Homo_sapiens.GRCh37.87.gtf.gz");
    if !gff3.exists() || !res.join("loftee/maxEntScan/me2x5").exists() {
        eprintln!(
            "skipped: no GRCh37 resources or LOFTEE checkout in {}",
            res.display()
        );
        return;
    }
    let bin = env!("CARGO_BIN_EXE_loftee");
    let tmp = std::env::temp_dir().join(format!("loftee-mode-a37s-{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    for name in ["modeA37s_smoke", "modeA37s_panel_every50"] {
        let vep = root.join(format!("oracle/golden/{name}.vep.vcf.gz"));
        let stripped = tmp.join(format!("{name}.stripped.vcf"));
        let ours = tmp.join(format!("{name}.loftee.vcf"));
        let ok = Command::new(bin)
            .args(["strip", "-i"])
            .arg(&vep)
            .arg("-o")
            .arg(&stripped)
            .status()
            .unwrap();
        assert!(ok.success(), "strip {name}");
        let out = Command::new(bin)
            .args(["annotate", "--compat", "--gff3"])
            .arg(&gff3)
            .arg("--gtf")
            .arg(&gtf)
            .arg("--resources")
            .arg(&res)
            .arg("-i")
            .arg(&stripped)
            .arg("-o")
            .arg(&ours)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "annotate {name}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let header = std::fs::read_to_string(&ours).unwrap();
        assert!(header.contains("splice_predictions=\"on\""));
        let out = Command::new(bin)
            .args(["compare", "--info-as-set", "--tolerance", "1e-12"])
            .arg(&vep)
            .arg(&ours)
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "{name}: {text}");
    }
    std::fs::remove_dir_all(&tmp).unwrap();
}

/// GRCh38 with `--splice-predictions` (the `grch38` branch with
/// `run_splice_predictions:1`): upstream dies on every variant whose
/// extended-splice GERP feature needs a base, and compat reproduces it.
#[test]
fn grch38_splice_predictions_reproduce_upstream() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let res = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("resources"));
    let gff3 = res.join("ensembl-112/Homo_sapiens.GRCh38.112.gff3.gz");
    let gtf = res.join("ensembl-112/Homo_sapiens.GRCh38.112.gtf.gz");
    if !gff3.exists() || !res.join("loftee/maxEntScan/me2x5").exists() {
        eprintln!(
            "skipped: no resources or LOFTEE checkout in {}",
            res.display()
        );
        return;
    }
    let bin = env!("CARGO_BIN_EXE_loftee");
    let tmp = std::env::temp_dir().join(format!("loftee-mode-a38s-{}", std::process::id()));
    std::fs::create_dir_all(&tmp).unwrap();
    let vep = root.join("oracle/golden/modeA38s_smoke.vep.vcf.gz");
    let stripped = tmp.join("stripped.vcf");
    let ours = tmp.join("loftee.vcf");
    let ok = Command::new(bin)
        .args(["strip", "-i"])
        .arg(&vep)
        .arg("-o")
        .arg(&stripped)
        .status()
        .unwrap();
    assert!(ok.success());
    let out = Command::new(bin)
        .args(["annotate", "--compat", "--splice-predictions", "--gff3"])
        .arg(&gff3)
        .arg("--gtf")
        .arg(&gtf)
        .arg("--resources")
        .arg(&res)
        .arg("-i")
        .arg(&stripped)
        .arg("-o")
        .arg(&ours)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let out = Command::new(bin)
        .args(["compare", "--info-as-set", "--tolerance", "1e-12"])
        .arg(&vep)
        .arg(&ours)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stdout)
    );
    std::fs::remove_dir_all(&tmp).unwrap();
}
