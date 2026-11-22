"""
Compare the Rust and Fortran input loaders on the same build.

Each simulation workspace kept by an autotest run (pytest --keep DIR) is
copied twice and run with bin/mf6, once with MF6_IDM_LOADER=FORTRAN and once
with MF6_IDM_LOADER=RUST, which makes a file the Rust loader rejects an error.
Every file either run writes is compared; list files are compared without the
run dates and times, since they log each value the loader stores, and NetCDF
files by content, without the creation time in their history. A file both
loaders reject is reported apart, since only the error messages differ.

Usage: python tools/check_loader.py KEEP_DIR [MF6]
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP_DIRS = {"mf6_regression"}
# run dates, times, and timers in list files and stdout
TIMING = re.compile(
    r"(date and time|elapsed run time|time: .* seconds|\d{4}/\d\d/\d\d \d\d?:\d\d:\d\d|"
    r"\d\d?/\d\d?/\d{4} +\d\d?:\d\d:\d\d)",
    re.IGNORECASE,
)


def workspaces(keep: Path) -> list[Path]:
    out = []
    for nam in sorted(keep.rglob("mfsim.nam")):
        parts = nam.relative_to(keep).parts
        if any(p in SKIP_DIRS or p.endswith(("_ref", "_ftn", "_rs")) for p in parts):
            continue
        if not (nam.parent / "mfsim.lst").exists():
            continue
        out.append(nam.parent)
    return out


def run(ws: Path, suffix: str, mode: str, mf6: Path) -> tuple[Path, int, dict]:
    rws = ws.with_name(ws.name + suffix)
    shutil.rmtree(rws, ignore_errors=True)
    shutil.copytree(ws, rws, ignore=shutil.ignore_patterns(*SKIP_DIRS))
    before = {p: p.stat().st_mtime_ns for p in rws.iterdir() if p.is_file()}
    env = dict(os.environ, MF6_IDM_LOADER=mode)
    r = subprocess.run([str(mf6)], cwd=rws, env=env, capture_output=True, check=False)
    written = {
        p.name: p
        for p in rws.iterdir()
        if p.is_file() and (p not in before or p.stat().st_mtime_ns != before[p])
    }
    return rws, r.returncode, written


def text_lines(p: Path) -> list[str]:
    lines = p.read_text(errors="replace").splitlines()
    return [ln for ln in lines if not TIMING.search(ln)]


def same_netcdf(a: Path, b: Path) -> bool:
    """Whether two NetCDF files hold the same data and attributes."""
    import netCDF4
    import numpy as np

    def attrs(x) -> dict:
        return {k: str(x.getncattr(k)) for k in x.ncattrs() if k != "history"}

    with netCDF4.Dataset(a) as da, netCDF4.Dataset(b) as db:
        if attrs(da) != attrs(db) or set(da.variables) != set(db.variables):
            return False
        for name, va in da.variables.items():
            vb = db.variables[name]
            if attrs(va) != attrs(vb):
                return False
            x, y = va[...], vb[...]
            if not np.array_equal(
                np.ma.getdata(x), np.ma.getdata(y)
            ) or not np.array_equal(np.ma.getmaskarray(x), np.ma.getmaskarray(y)):
                return False
    return True


def rust_error(ws: Path) -> str:
    """The Rust loader's error message in a run, if any."""
    lst = ws / "mfsim.lst"
    if lst.exists():
        for ln in lst.read_text(errors="replace").splitlines():
            if "Rust input loader:" in ln:
                return ln.strip()
    return ""


def compare(ws: Path, mf6: Path) -> list[str]:
    """Names of files that differ, or a failure message."""
    fws, fcode, fout = run(ws, "_ftn", "FORTRAN", mf6)
    rws, rcode, rout = run(ws, "_rs", "RUST", mf6)
    if fcode != 0 and rcode == fcode and (msg := rust_error(rws)):
        shutil.rmtree(fws, ignore_errors=True)
        shutil.rmtree(rws, ignore_errors=True)
        return [f"REJECTED {msg}"]
    diffs = []
    if rcode != fcode:
        lst = rws / "mfsim.lst"
        tail = lst.read_text(errors="replace").splitlines()[-6:] if lst.exists() else []
        diffs.append(f"exit {fcode} (fortran) vs {rcode} (rust): " + " | ".join(tail))
    for name in sorted(set(fout) | set(rout)):
        if name not in fout or name not in rout:
            diffs.append(f"{name} written by one run only")
            continue
        a, b = fout[name], rout[name]
        if a.suffix in (".lst", ".stdout", ".txt"):
            same = text_lines(a) == text_lines(b)
        elif a.suffix == ".nc":
            same = a.read_bytes() == b.read_bytes() or same_netcdf(a, b)
        else:
            same = a.read_bytes() == b.read_bytes()
        if not same:
            diffs.append(name)
    if not diffs:
        shutil.rmtree(fws, ignore_errors=True)
        shutil.rmtree(rws, ignore_errors=True)
    return diffs


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    keep = Path(sys.argv[1]).resolve()
    mf6 = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "bin" / "mf6"
    nfail = nrej = 0
    wss = workspaces(keep)
    for ws in wss:
        diffs = compare(ws, mf6.resolve())
        if diffs and diffs[0].startswith("REJECTED"):
            nrej += 1
            print(f"BOTH FAIL {ws.relative_to(keep)}: {diffs[0][9:]}", flush=True)
        elif diffs:
            nfail += 1
            print(f"DIFF {ws.relative_to(keep)}: {', '.join(diffs)}", flush=True)
    nagree = len(wss) - nfail - nrej
    print(f"{nagree} of {len(wss)} simulations agree, {nrej} fail with both loaders")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
