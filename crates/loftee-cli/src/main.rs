//! The `loftee` command line.

use std::process::ExitCode;

use loftee_core::{Fix, FixSet};

mod check_models;
mod commands;
mod replay;

const USAGE: &str = "\
loftee: LOFTEE loss-of-function annotation, run after fastVEP or VEP

Usage: loftee <command> [options]

Commands:
  annotate   add LoF, LoF_filter, LoF_flags, LoF_info to each CSQ entry
  pack       build compact resources for one transcript set
  explain    print every intermediate value for one variant
             (loftee explain CHROM:POS:REF:ALT [--transcript ID] + annotate's options)
  compare    compare the LoF columns of two annotated files
  strip      remove the LoF columns from a VEP+LOFTEE file
  fixes      list the corrections of upstream behaviour and their defaults

Options:
  -h, --help     print this help
  -V, --version  print the version

`loftee annotate --help` and `loftee pack --help` list their options.
";

/// Exit code and message of a command that returns nothing.
fn report(result: Result<(), String>) -> ExitCode {
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("loftee: {e}");
            ExitCode::from(2)
        }
    }
}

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
        Some("oracle-check-models") => oracle_check_models(&args[1..]),
        Some("oracle-mes") => report(oracle_mes(&args[1..])),
        Some("annotate") => report(commands::annotate(&args[1..])),
        Some("strip") => report(commands::strip_command(&args[1..])),
        Some("explain") => report(commands::explain(&args[1..])),
        Some("compare") => match commands::compare(&args[1..]) {
            Ok(true) => ExitCode::SUCCESS,
            Ok(false) => ExitCode::FAILURE,
            Err(e) => {
                eprintln!("loftee compare: {e}");
                ExitCode::from(2)
            }
        },
        Some("pack") => report(commands::pack_command(&args[1..])),
        Some("fetch") => report(commands::fetch_command(&args[1..])),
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
        gerp_end_trunc_cutoff: None,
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
            "--gerp-cutoff" => opts.gerp_end_trunc_cutoff = it.next().and_then(|v| v.parse().ok()),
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

/// `loftee oracle-check-models --gff3 FILE [--gtf FILE] [--resources DIR] [--show N] GEOMETRY.tsv.gz...`
fn oracle_check_models(args: &[String]) -> ExitCode {
    let (mut gff3, mut resources, mut show, mut files) =
        (String::new(), "resources".to_string(), 20usize, Vec::new());
    let mut gtf = None;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "--gff3" => gff3 = it.next().cloned().unwrap_or_default(),
            "--gtf" => gtf = it.next().cloned(),
            "--resources" => resources = it.next().cloned().unwrap_or_default(),
            "--show" => show = it.next().and_then(|v| v.parse().ok()).unwrap_or(20),
            f => files.push(f.to_string()),
        }
    }
    match check_models::run(&gff3, gtf.as_deref(), &resources, &files, show) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("loftee oracle-check-models: {e}");
            ExitCode::from(2)
        }
    }
}

/// `loftee oracle-mes LOFTEE_DIR`: MaxEntScan scores of the sequences on
/// stdin (9-mers: score5, 23-mers: score3), `seq<TAB>score` with every bit
/// (`{:?}`), or `died`, to check against upstream's Perl.
fn oracle_mes(args: &[String]) -> Result<(), String> {
    use std::io::{BufRead, Write};
    let dir = std::path::PathBuf::from(
        args.first()
            .ok_or("usage: loftee oracle-mes LOFTEE_DIR < seqs")?,
    );
    let models = loftee_core::splice::SpliceModels::load(&|rel: &str| {
        std::fs::read_to_string(dir.join(rel)).map_err(|e| format!("{rel}: {e}"))
    })?;
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    for line in std::io::stdin().lock().lines() {
        let s = line.map_err(|e| e.to_string())?;
        let v = if s.len() == 9 {
            models.mes_donor(&s)
        } else {
            models.mes_acceptor(&s)
        };
        match v {
            Ok(x) => writeln!(out, "{s}\t{x:?}"),
            Err(_) => writeln!(out, "{s}\tdied"),
        }
        .map_err(|e| e.to_string())?;
    }
    Ok(())
}
