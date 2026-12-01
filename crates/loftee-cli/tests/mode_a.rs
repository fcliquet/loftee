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
