//! The `loftee` command line.

use std::process::ExitCode;

use loftee_core::{Fix, FixSet};

mod replay;

const USAGE: &str = "\
loftee: LOFTEE loss-of-function annotation, run after fastVEP or VEP

Usage: loftee <command> [options]

Commands:
  annotate   add LoF, LoF_filter, LoF_flags, LoF_info to each CSQ entry
  pack       build compact resources for one transcript set
  explain    print every intermediate value for one variant
  compare    compare the LoF columns of two annotated files
  strip      remove the LoF columns from a VEP+LOFTEE file
  fixes      list the corrections of upstream behaviour and their defaults

Options:
  -h, --help     print this help
  -V, --version  print the version

Only `fixes` works yet: see docs/ROADMAP.md.
";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        None | Some("-h" | "--help" | "help") => {
            print!("{USAGE}");
            ExitCode::SUCCESS
        }
        Some("-V" | "--version") => {
            println!("loftee {}", env!("CARGO_PKG_VERSION"));
            ExitCode::SUCCESS
        }
        Some("fixes") => {
            print_fixes();
            ExitCode::SUCCESS
        }
        Some("oracle-replay") => oracle_replay(&args[1..]),
        Some(command @ ("annotate" | "pack" | "explain" | "compare" | "strip")) => {
            eprintln!("loftee {command}: not implemented yet (see docs/ROADMAP.md)");
            ExitCode::from(2)
        }
        Some(other) => {
            eprintln!("loftee: unknown command '{other}'\n\n{USAGE}");
            ExitCode::from(2)
        }
    }
}

/// One line per fix: name, default state, description.
fn print_fixes() {
    for fix in Fix::ALL {
        let state = if fix.default_enabled() { "on" } else { "off" };
        println!("{:<22}{:<5}{}", fix.name(), state, fix.description());
    }
}

/// `loftee oracle-replay [--resources DIR] [--fixes LIST|--defaults] [--show N]
/// [--min-intron-size N] [--gerp-cutoff X] PREFIX...`
///
/// Replays the oracle's recorded inputs through the rules (see `replay.rs`).
/// Runs in compat mode unless `--defaults` or `--fixes a,b` is given.
fn oracle_replay(args: &[String]) -> ExitCode {
    let mut opts = replay::ReplayOptions {
        prefixes: Vec::new(),
        resources: "resources".to_string(),
        fixes: FixSet::compat(),
        show: 10,
        min_intron_size: 15,
        gerp_end_trunc_cutoff: -58.0,
    };
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "--resources" => opts.resources = it.next().cloned().unwrap_or_default(),
            "--show" => opts.show = it.next().and_then(|v| v.parse().ok()).unwrap_or(10),
            "--defaults" => opts.fixes = FixSet::defaults(),
            "--min-intron-size" => {
                opts.min_intron_size = it.next().and_then(|v| v.parse().ok()).unwrap_or(15)
            }
            "--gerp-cutoff" => {
                opts.gerp_end_trunc_cutoff = it.next().and_then(|v| v.parse().ok()).unwrap_or(-58.0)
            }
            "--fixes" => {
                let mut set = FixSet::compat();
                for name in it.next().map(String::as_str).unwrap_or("").split(',') {
                    match name.parse::<Fix>() {
                        Ok(fix) => set.enable(fix),
                        Err(e) => {
                            eprintln!("loftee oracle-replay: {e}");
                            return ExitCode::from(2);
                        }
                    }
                }
                opts.fixes = set;
            }
            prefix => opts.prefixes.push(prefix.to_string()),
        }
    }
    match replay::run(&opts) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("loftee oracle-replay: {e}");
            ExitCode::from(2)
        }
    }
}
