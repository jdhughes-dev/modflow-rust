//! Load each example simulation in tests/data/idm and compare a checksum of
//! what is read, as JSON, with the one listed in tests/data/idm/expected.txt.
//!
//! When a checksum differs, the JSON is written to the cargo target folder
//! so it can be inspected; `mf6-idm --json DIR` shows the same output for
//! any commit. After a change that is meant to alter what is read, rewrite
//! expected.txt with `MF6_UPDATE_EXPECTED=1 pixi run cargo-test`.

use std::fs;
use std::path::Path;

use mf6core_rs::utilities::idm::idm_load::load_simulation;
use mf6core_rs::utilities::idm::json;

/// 64-bit FNV-1a checksum of `text`, as 16 hex digits.
fn checksum(text: &str) -> String {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for byte in text.bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0100_0000_01b3);
    }
    format!("{hash:016x}")
}

#[test]
fn examples_load_as_expected() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/idm");
    let expected_path = data.join("expected.txt");
    let update = std::env::var_os("MF6_UPDATE_EXPECTED").is_some();

    // expected.txt has a line "name checksum" per example
    let expected_text = fs::read_to_string(&expected_path).unwrap_or_default();
    let mut expected = Vec::new();
    for line in expected_text.lines() {
        if let Some((name, sum)) = line.split_once(' ') {
            expected.push((name.to_string(), sum.to_string()));
        }
    }

    let mut dirs = Vec::new();
    for entry in fs::read_dir(&data).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            dirs.push(path);
        }
    }
    dirs.sort();
    assert!(!dirs.is_empty(), "no examples in {}", data.display());

    let out_dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("idm_examples");
    fs::create_dir_all(&out_dir).unwrap();
    let mut actual = Vec::new();
    let mut failures = Vec::new();
    for dir in dirs {
        let name = dir.file_name().unwrap().to_string_lossy().into_owned();
        let text = match load_simulation(&dir) {
            Ok(sim) => json::pretty(&json::simulation(&sim)),
            Err(e) => {
                failures.push(format!("{name}: {e}"));
                continue;
            }
        };
        let sum = checksum(&text);
        let listed = expected.iter().find(|(n, _)| *n == name).map(|(_, s)| s);
        if !update && listed != Some(&sum) {
            let json_path = out_dir.join(format!("{name}.json"));
            fs::write(&json_path, &text).unwrap();
            failures.push(format!(
                "{name}: checksum {sum}, expected {}; JSON in {}",
                listed.map_or("none", |s| s.as_str()),
                json_path.display()
            ));
        }
        actual.push(format!("{name} {sum}"));
    }

    if update {
        fs::write(&expected_path, actual.join("\n") + "\n").unwrap();
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
