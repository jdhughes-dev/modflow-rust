"""
Check or fix formatting of the files in this repository.

Fortran replacements in src/ use fprettify with the modflow6 settings, Rust
uses rustfmt, and Python in tools/ uses ruff.

Usage: python tools/check_format.py [--write-changes]
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(cmd: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)


def main() -> int:
    write = "--write-changes" in sys.argv
    nfail = 0
    config = str(ROOT / "modflow6" / ".fprettify.yaml")
    for f in sorted((ROOT / "src").rglob("*.[fF]90")):
        if write:
            run(["fprettify", "-c", config, str(f)])
        else:
            r = run(["fprettify", "-c", config, "--diff", str(f)])
            if r.stdout.strip():
                print(f"fprettify: {f.relative_to(ROOT)}")
                nfail += 1
    cargo = ["cargo", "fmt", "--manifest-path", "rust/Cargo.toml"]
    r = run(cargo if write else cargo + ["--check"])
    if r.returncode:
        print(r.stdout or r.stderr)
        nfail += 1
    for cmd in (["ruff", "check", "tools"], ["ruff", "format", "tools"]):
        r = run(cmd + ([] if write or cmd[1] == "check" else ["--check"]))
        if r.returncode:
            print(r.stdout or r.stderr)
            nfail += 1
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
