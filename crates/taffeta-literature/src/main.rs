//! Command line runner for the literature-to-Format-1 converter.

use std::path::PathBuf;
use std::process::ExitCode;

use taffeta_literature::{ConvertOptions, convert_overview};

fn usage() -> &'static str {
    "usage: taffeta-literature [--data DIR] [--out DIR]\n\n\
     Converts every design entry in DIR/overview.json using the sources under DIR/sources,\n\
     writes Format 1 documents and index.json under the output directory.\n\
     Defaults: --data literature/lens-designs, --out <data>/format1"
}

fn main() -> ExitCode {
    let mut data_root = PathBuf::from("literature/lens-designs");
    let mut out_root: Option<PathBuf> = None;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--help" | "-h" => {
                println!("{}", usage());
                return ExitCode::SUCCESS;
            }
            "--data" => {
                let Some(value) = args.next() else {
                    eprintln!("--data needs a directory\n{}", usage());
                    return ExitCode::from(2);
                };
                data_root = PathBuf::from(value);
            }
            "--out" => {
                let Some(value) = args.next() else {
                    eprintln!("--out needs a directory\n{}", usage());
                    return ExitCode::from(2);
                };
                out_root = Some(PathBuf::from(value));
            }
            other => {
                eprintln!("unknown argument `{other}`\n{}", usage());
                return ExitCode::from(2);
            }
        }
    }
    let mut options = ConvertOptions::new(data_root);
    if let Some(out_root) = out_root {
        options.out_root = out_root;
    }
    match convert_overview(&options) {
        Ok(summary) => {
            println!(
                "converted {} of {} designs ({} failed, {} skipped); wrote {} output set(s)",
                summary.counts.converted,
                summary.counts.total_designs,
                summary.counts.failed,
                summary.counts.skipped,
                summary.counts.outputs
            );
            for (generator, count) in &summary.counts.generator_counts {
                println!("  generator {generator}: {count}");
            }
            println!("index: {}", summary.index_path.display());
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("taffeta-literature: {error}");
            ExitCode::from(1)
        }
    }
}
