//! Load MODFLOW 6 simulations and report errors, or write one as JSON.
//!
//! Usage: mf6-idm [--json] DIR...

use std::path::Path;
use std::process::ExitCode;

use mf6_idm::{json, sim};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let as_json = args.iter().any(|a| a == "--json");
    let mut nfail = 0;
    for dir in args.iter().filter(|a| *a != "--json") {
        match sim::load_simulation(Path::new(dir)) {
            Ok(s) if as_json => println!("{}", json::simulation(&s)),
            Ok(s) => {
                let npkg: usize = s.models.iter().map(|m| m.packages.len()).sum();
                println!("ok    {dir} ({} models, {npkg} packages)", s.models.len());
            }
            Err(e) => {
                nfail += 1;
                println!("error {dir}: {e}");
            }
        }
    }
    if nfail > 0 {
        ExitCode::FAILURE
    } else {
        ExitCode::SUCCESS
    }
}
