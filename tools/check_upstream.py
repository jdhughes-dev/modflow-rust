"""
Report upstream changes to files this repository has replaced or adapted.

tools/ported.txt lists each upstream path (relative to the modflow6 submodule)
with the git blob it was ported from. After the submodule is moved to a new
commit, any listed file whose blob differs needs the upstream change carried
over; once that is done, record the new blob with --record.

Usage:
  python tools/check_upstream.py                 report changed files
  python tools/check_upstream.py --record PATH   mark PATH as up to date
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SUB = ROOT / "modflow6"
MANIFEST = ROOT / "tools" / "ported.txt"
HEADER = (
    "# upstream path (in modflow6/), blob it was ported from, file here\n"
    "# update a blob with: pixi run check-upstream --record <upstream path>\n"
)


def blob(path: str) -> str | None:
    """Blob of an upstream path at the submodule HEAD."""
    r = subprocess.run(
        ["git", "-C", str(SUB), "rev-parse", f"HEAD:{path}"],
        capture_output=True,
        text=True,
    )
    return r.stdout.strip() if r.returncode == 0 else None


def read() -> list[list[str]]:
    rows = []
    for line in MANIFEST.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            rows.append(line.split())
    return rows


def write(rows: list[list[str]]):
    w = max(len(r[0]) for r in rows)
    lines = [f"{r[0]:<{w}}  {r[1]}  {r[2]}" for r in sorted(rows)]
    MANIFEST.write_text(HEADER + "\n".join(lines) + "\n", encoding="utf-8")


def check() -> int:
    rows = read()
    listed = {r[2] for r in rows}
    nfail = 0
    # every Fortran replacement must be listed
    for f in sorted((ROOT / "src").rglob("*")):
        rel = f.relative_to(ROOT).as_posix()
        if f.is_file() and f.name != "meson.build" and rel not in listed:
            print(f"unlisted replacement: {rel}")
            nfail += 1
    for path, old, ours in rows:
        new = blob(path)
        if new is None:
            print(f"removed upstream: {path} (ours: {ours})")
            nfail += 1
        elif new != old:
            print(f"changed upstream: {path} (ours: {ours})")
            print(f"  git -C modflow6 diff {old[:12]} {new[:12]}")
            nfail += 1
    if nfail == 0:
        print(f"{len(rows)} ported files are up to date with modflow6 HEAD")
    return 1 if nfail else 0


def record(paths: list[str]) -> int:
    rows = read()
    for path in paths:
        new = blob(path)
        if new is None:
            print(f"not in modflow6 HEAD: {path}")
            return 1
        # update every file that follows this upstream file, and list a
        # replacement in src/ that is not listed yet
        found = [r for r in rows if r[0] == path]
        for r in found:
            r[1] = new
        if (ROOT / path).exists() and path not in [r[2] for r in found]:
            rows.append([path, new, path])
        elif not found:
            rows.append([path, new, "?"])
    write(rows)
    return 0


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--record":
        sys.exit(record(args[1:]))
    sys.exit(check())
