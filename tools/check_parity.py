"""
Compare simulation outputs with a reference build byte for byte.

Each simulation workspace kept by an autotest run (pytest --keep DIR) is
copied, rerun with the reference mf6, and every file the reference run writes
is compared with the file the tested build wrote. Listing files (.lst, and
any named by LIST in a model name file) are skipped.

Usage: python tools/check_parity.py KEEP_DIR [REFERENCE_MF6]

REFERENCE_MF6 defaults to bin/rebuilt/mf6 (pixi run build-reference).
"""

import filecmp
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP_DIRS = {"mf6_regression"}


def workspaces(keep: Path) -> list[Path]:
    out = []
    for nam in sorted(keep.rglob("mfsim.nam")):
        parts = nam.relative_to(keep).parts
        if any(p in SKIP_DIRS or p.endswith("_ref") for p in parts):
            continue
        # written by a test but never run
        if not (nam.parent / "mfsim.lst").exists():
            continue
        out.append(nam.parent)
    return out


def block_lines(path: Path, name: str) -> list[list[str]]:
    """Words of each line in a block of an input file, comments removed."""
    lines, inside = [], False
    for line in path.read_text(errors="ignore").splitlines():
        words = line.split("#")[0].split("!")[0].replace("'", " ").split()
        if not words:
            continue
        key = words[0].upper()
        if key == "BEGIN" and len(words) > 1 and words[1].upper() == name:
            inside = True
        elif key == "END":
            inside = False
        elif inside:
            lines.append(words)
    return lines


def listing_files(ws: Path) -> set[str]:
    """Names of the model listing files set by LIST in the model name files."""
    names = set()
    for words in block_lines(ws / "mfsim.nam", "MODELS"):
        nam = ws / words[1] if len(words) > 1 else None
        if nam is None or not nam.is_file():
            continue
        for opt in block_lines(nam, "OPTIONS"):
            if opt[0].upper() == "LIST" and len(opt) > 1:
                names.add(Path(opt[1]).name)
    return names


def compare(ws: Path, ref: Path) -> list[str]:
    """Names of files that differ, or a failure message."""
    rws = ws.with_name(ws.name + "_ref")
    shutil.rmtree(rws, ignore_errors=True)
    shutil.copytree(ws, rws, ignore=shutil.ignore_patterns(*SKIP_DIRS))
    before = {p: p.stat().st_mtime_ns for p in rws.iterdir() if p.is_file()}
    r = subprocess.run([str(ref)], cwd=rws, capture_output=True, check=False)
    if r.returncode != 0 and not (rws / "mfsim.lst").exists():
        return ["reference run failed"]
    # listing files hold the version, build, paths, and run times
    skip = listing_files(ws)
    diffs = []
    for p in sorted(rws.iterdir()):
        if not p.is_file() or p.suffix in (".lst", ".stdout") or p.name in skip:
            continue
        if p in before and p.stat().st_mtime_ns == before[p]:
            continue
        q = ws / p.name
        if not q.exists() or not filecmp.cmp(p, q, shallow=False):
            diffs.append(p.name)
    shutil.rmtree(rws, ignore_errors=True)
    return diffs


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    keep = Path(sys.argv[1]).resolve()
    ref = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "bin" / "rebuilt" / "mf6"
    if not ref.exists():
        print(f"reference mf6 not found: {ref} (pixi run build-reference)")
        return 2
    wss = workspaces(keep)
    nbad = 0
    for ws in wss:
        diffs = compare(ws, ref.resolve())
        if diffs:
            nbad += 1
            print(f"{ws.relative_to(keep)}: {', '.join(diffs)}")
    print(f"{len(wss) - nbad} of {len(wss)} simulations identical to the reference")
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
