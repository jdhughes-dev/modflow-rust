//! Load MODFLOW 6 simulations and report errors, or write one as JSON.
//!
//! Usage: mf6-idm [--json | --typed] DIR...
//!
//! --typed also converts every component to its typed struct.

use std::path::Path;
use std::process::ExitCode;

use mf6core_rs::idm::typed::Any;
use mf6core_rs::utilities::idm::error::Result;
use mf6core_rs::utilities::idm::input_value::ComponentInput;
use mf6core_rs::utilities::idm::{idm_load as sim, json};

/// Convert a component and the files it names to typed structs.
fn convert(c: &ComponentInput) -> Result<usize> {
    Any::from_input(c).map_err(|e| {
        mf6core_rs::utilities::idm::error::Error::Convert(format!(
            "{} ({}-{}): {e}",
            c.name, c.def.component, c.def.subcomponent
        ))
    })?;
    let mut n = 1;
    for child in &c.children {
        n += convert(child)?;
    }
    Ok(n)
}

fn convert_all(s: &sim::Simulation) -> Result<usize> {
    let mut n = convert(&s.nam)? + convert(&s.tdis)?;
    for c in s.solutions.iter().chain(&s.exchanges) {
        n += convert(c)?;
    }
    for m in &s.models {
        n += convert(&m.nam)?;
        for p in &m.packages {
            n += convert(p)?;
        }
    }
    Ok(n)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let as_json = args.iter().any(|a| a == "--json");
    let typed = args.iter().any(|a| a == "--typed");
    let mut nfail = 0;
    for dir in args.iter().filter(|a| !a.starts_with("--")) {
        let result = sim::load_simulation(Path::new(dir)).and_then(|s| {
            let n = if typed { convert_all(&s)? } else { 0 };
            Ok((s, n))
        });
        match result {
            Ok((s, _)) if as_json => println!("{}", json::simulation(&s)),
            Ok((s, n)) => {
                let npkg: usize = s.models.iter().map(|m| m.packages.len()).sum();
                let typed = if typed {
                    format!(", {n} typed")
                } else {
                    String::new()
                };
                println!(
                    "ok    {dir} ({} models, {npkg} packages{typed})",
                    s.models.len()
                );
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
