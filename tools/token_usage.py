"""
Sum the tokens Claude Code sessions in this repository have used.

Reads the session transcripts Claude Code keeps under
~/.claude/projects/<repository path with / replaced by ->/, counting each
API response once, and prints the totals by day and overall. Sessions run
elsewhere, or transcripts that were deleted, are not counted.
"""

import argparse
import json
from collections import defaultdict
from pathlib import Path

FIELDS = (
    "input_tokens",
    "cache_creation_input_tokens",
    "cache_read_input_tokens",
    "output_tokens",
)
LABELS = ("input", "cache write", "cache read", "output")


def transcript_dir(root):
    name = str(root.resolve()).replace("/", "-")
    return Path.home() / ".claude" / "projects" / name


def usage(paths):
    """Usage of each response, keyed by message id, with its date."""
    seen = {}
    for path in paths:
        for line in path.open():
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            msg = rec.get("message")
            if not isinstance(msg, dict) or "usage" not in msg:
                continue
            # a response is written once per content block; keep the last
            day = rec.get("timestamp", "")[:10]
            seen[msg.get("id") or id(rec)] = (day, msg["usage"])
    return seen.values()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--root", type=Path, default=Path(__file__).parents[1])
    args = parser.parse_args()

    tdir = transcript_dir(args.root)
    paths = sorted(tdir.rglob("*.jsonl"))
    by_day = defaultdict(lambda: [0] * len(FIELDS))
    for day, u in usage(paths):
        for k, f in enumerate(FIELDS):
            by_day[day][k] += u.get(f) or 0

    width = 14
    print(f"{'date':<12}" + "".join(f"{s:>{width}}" for s in LABELS + ("total",)))
    total = [0] * len(FIELDS)
    for day in sorted(by_day):
        row = by_day[day]
        total = [a + b for a, b in zip(total, row)]
        cells = row + [sum(row)]
        print(f"{day:<12}" + "".join(f"{v:>{width},}" for v in cells))
    cells = total + [sum(total)]
    print(f"{'all':<12}" + "".join(f"{v:>{width},}" for v in cells))
    print(f"{len(paths)} transcripts in {tdir}")


if __name__ == "__main__":
    main()
