//! The `loftee` command line.

use std::process::ExitCode;

use loftee_core::Fix;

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
