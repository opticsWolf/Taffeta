//! Command line for the glass catalogue converter.

use std::path::PathBuf;
use std::process::ExitCode;

use taffeta_glasscat::{Input, convert, write};

const USAGE: &str = "usage: taffeta-glasscat --out DIR [VENDOR=]FILE...

Converts Zemax AGF catalogues and the Excel overviews of Schott, Ohara, HOYA,
CDGM, NHG, Hikari and Sumita into DIR/<vendor>/<glass>.json, one file per glass,
and writes DIR/index.json with the counts and findings.

Files of one vendor are combined, and an earlier file has priority over a later
one. Workbooks go before AGF files. List the newest AGF file first: the others
of the same vendor only add glasses that are still missing. The vendor of an AGF
file is taken from its name unless given.";

fn main() -> ExitCode {
    let mut out = None;
    let mut inputs = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--help" | "-h" => {
                println!("{USAGE}");
                return ExitCode::SUCCESS;
            }
            "--out" => out = args.next().map(PathBuf::from),
            option if option.starts_with("--") => {
                eprintln!("unknown option `{option}`\n{USAGE}");
                return ExitCode::from(2);
            }
            file => {
                let (vendor, path) = match file.split_once('=') {
                    Some((vendor, path)) => (Some(vendor.to_owned()), path),
                    None => (None, file),
                };
                inputs.push(Input {
                    vendor,
                    path: PathBuf::from(path),
                });
            }
        }
    }
    let Some(out) = out.filter(|_| !inputs.is_empty()) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let result = convert(&inputs).and_then(|conversion| write(&conversion, &out).map(|stale| (conversion, stale)));
    let (conversion, stale) = match result {
        Ok(done) => done,
        Err(error) => {
            eprintln!("error: {error}");
            return ExitCode::FAILURE;
        }
    };
    for (vendor, glasses) in &conversion.vendors {
        let conflicts = glasses.iter().filter(|glass| !glass.conflicts.is_empty()).count();
        println!(
            "{vendor}: {} glasses, {conflicts} with conflicting sources",
            glasses.len()
        );
    }
    println!(
        "{} findings, listed in {}",
        conversion.findings.len(),
        out.join("index.json").display()
    );
    for path in stale {
        println!("not written by this run: {}", path.display());
    }
    ExitCode::SUCCESS
}
