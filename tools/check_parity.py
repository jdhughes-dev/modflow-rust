"""
Compare simulation outputs with a reference build byte for byte.

Each simulation workspace kept by an autotest run (pytest --keep DIR) is
copied, rerun with the reference mf6, and every file the reference run writes
is compared with the file the tested build wrote. Listing files (.lst, and
any named by LIST in a model name file) are skipped.

The reference results are cached as hashes in .parity-cache/, one file per
reference build. A workspace whose input files hash as they did when it was
cached is compared with the cached output hashes without running the
reference; any other workspace is rerun and cached. Workspaces are checked in
parallel.

Usage: python tools/check_parity.py KEEP_DIR [REFERENCE_MF6] [--jobs N]
       [--no-cache]

REFERENCE_MF6 defaults to bin/rebuilt/mf6 (pixi run build-reference).
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE_DIR = ROOT / ".parity-cache"
SKIP_DIRS = {"mf6_regression"}
# a copy for the reference run, next to the workspace
REF_SUFFIX = "_ref"


def workspaces(keep: Path) -> list[Path]:
    out = []
    for nam in sorted(keep.rglob("mfsim.nam")):
        parts = nam.relative_to(keep).parts
        if any(p in SKIP_DIRS or p.endswith(REF_SUFFIX) for p in parts):
            continue
        # written by a test but never run
        if not (nam.parent / "mfsim.lst").exists():
            continue
        out.append(nam.parent)
    return out


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def all_files(ws: Path) -> list[Path]:
    """Files of a workspace and its subdirectories, without reference copies."""
    out = []
    for p in ws.rglob("*"):
        rel = p.relative_to(ws).parts
        if any(q in SKIP_DIRS or q.endswith(REF_SUFFIX) for q in rel[:-1]):
            continue
        if p.is_file():
            out.append(p)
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


def reference_run(ws: Path, ref: Path) -> dict | None:
    """Hashes of the input files and of the outputs the reference writes,
    or none if the reference run failed."""
    rws = ws.with_name(ws.name + REF_SUFFIX)
    shutil.rmtree(rws, ignore_errors=True)
    shutil.copytree(
        ws, rws, ignore=shutil.ignore_patterns(*SKIP_DIRS, "*" + REF_SUFFIX)
    )
    before = {p: p.stat().st_mtime_ns for p in all_files(rws)}
    r = subprocess.run([str(ref)], cwd=rws, capture_output=True, check=False)
    if r.returncode != 0 and not (rws / "mfsim.lst").exists():
        shutil.rmtree(rws, ignore_errors=True)
        return None
    # listing files hold the version, build, paths, and run times
    skip = listing_files(ws)
    inputs, outputs = {}, {}
    for p in all_files(rws):
        name = p.relative_to(rws).as_posix()
        if p in before and p.stat().st_mtime_ns == before[p]:
            inputs[name] = sha256(p)
        elif p.parent == rws and not (
            p.suffix in (".lst", ".stdout") or p.name in skip
        ):
            outputs[name] = sha256(p)
    shutil.rmtree(rws, ignore_errors=True)
    return {"inputs": inputs, "outputs": outputs}


def inputs_match(ws: Path, entry: dict) -> bool:
    for name, h in entry["inputs"].items():
        p = ws / name
        if not p.is_file() or sha256(p) != h:
            return False
    return True


def check(
    ws: Path, ref: Path, entry: dict | None
) -> tuple[list[str], dict | None, bool]:
    """Files that differ, the reference entry, and whether it was cached."""
    cached = entry is not None and inputs_match(ws, entry)
    if not cached:
        entry = reference_run(ws, ref)
        if entry is None:
            return ["reference run failed"], None, False
    diffs = []
    for name, h in sorted(entry["outputs"].items()):
        p = ws / name
        if not p.is_file() or sha256(p) != h:
            diffs.append(name)
    return diffs, entry, cached


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.strip().splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("keep", type=Path)
    parser.add_argument(
        "ref", type=Path, nargs="?", default=ROOT / "bin" / "rebuilt" / "mf6"
    )
    parser.add_argument("--jobs", "-j", type=int, default=os.cpu_count())
    parser.add_argument("--no-cache", action="store_true")
    args = parser.parse_args()

    keep = args.keep.resolve()
    ref = args.ref.resolve()
    if not ref.exists():
        print(f"reference mf6 not found: {ref} (pixi run build-reference)")
        return 2

    # one cache per reference build
    cache_file = CACHE_DIR / f"{sha256(ref)[:16]}.json"
    cache = {}
    if cache_file.exists() and not args.no_cache:
        cache = json.loads(cache_file.read_text())

    wss = workspaces(keep)
    keys = [ws.relative_to(keep).as_posix() for ws in wss]
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        results = list(pool.map(lambda ws, k: check(ws, ref, cache.get(k)), wss, keys))

    nbad = 0
    ncached = 0
    for key, (diffs, entry, cached) in zip(keys, results):
        if entry is not None:
            cache[key] = entry
        ncached += cached
        if diffs:
            nbad += 1
            print(f"{key}: {', '.join(diffs)}")
    CACHE_DIR.mkdir(exist_ok=True)
    cache_file.write_text(json.dumps(cache, indent=0, sort_keys=True))
    print(f"{len(wss) - nbad} of {len(wss)} simulations identical to the reference")
    print(
        f"{ncached} compared with cached reference results, {len(wss) - ncached} rerun"
    )
    return 1 if nbad else 0


if __name__ == "__main__":
    raise SystemExit(main())
