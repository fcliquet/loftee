//! `loftee oracle-replay` in compat mode on the golden sets kept in git
//! (`oracle/golden/`): every LoF row identical to the plugin's. Needs the
//! resource files (`resources/` or `LOFTEE_RESOURCES`); skipped without
//! them, as in CI. T2 and T4 (release assets) are replayed by hand:
//! `oracle/fetch_golden.sh` then `loftee oracle-replay data/golden/t2_a ...`.

use std::path::PathBuf;
use std::process::Command;

#[test]
fn golden_sets_in_git_replay_identically() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let resources = std::env::var_os("LOFTEE_RESOURCES")
        .map(PathBuf::from)
        .unwrap_or_else(|| root.join("resources"));
    if !resources
        .join("gerp_conservation_scores.homo_sapiens.GRCh38.bw")
        .exists()
    {
        eprintln!("skipped: no resources in {}", resources.display());
        return;
    }
    let golden = root.join("oracle/golden");
    let out = Command::new(env!("CARGO_BIN_EXE_loftee"))
        .arg("oracle-replay")
        .arg("--resources")
        .arg(&resources)
        .args(
            ["panel_chr21_22", "anc_targets", "small_intron_dels"]
                .iter()
                .map(|n| golden.join(n)),
        )
        .output()
        .expect("run loftee");
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(
        out.status.success(),
        "{stdout}\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(stdout.matches(": OK").count(), 3, "{stdout}");
}
