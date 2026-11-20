"""
Build the Rust static library with cargo for Meson.

Usage: meson_cargo.py CARGO MANIFEST TARGET_DIR PROFILE OUTPUT
"""

import shutil
import subprocess
import sys
from pathlib import Path


def main():
    cargo, manifest, target_dir, profile, output = sys.argv[1:6]
    subprocess.run(
        [
            cargo,
            "build",
            "--manifest-path",
            manifest,
            "--target-dir",
            target_dir,
            "--profile",
            profile,
            "--package",
            "mf6-core",
            "--lib",
        ],
        check=True,
    )
    # cargo puts the dev profile in debug/
    subdir = "debug" if profile == "dev" else profile
    built = Path(target_dir) / subdir / Path(output).name
    shutil.copy2(built, output)


if __name__ == "__main__":
    main()
