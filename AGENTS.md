# AGENTS.md

Guidance for AI agents working in the MODFLOW 6 Rust port.

## Layout

- `modflow6/` is a git submodule of MODFLOW-ORG/modflow6, pinned to a commit.
  Do not edit it. Fortran conventions, the test suite, and the DFN files
  live there; see `modflow6/AGENTS.md` and `modflow6/DEVELOPER.md`.
- `src/` holds only Fortran files that replace upstream files of the same
  path under `modflow6/src/`, plus `src/meson.build`, which is generated.
- `rust/` is the Cargo package. `rust/src/` mirrors `modflow6/src/`: a
  Fortran file `Utilities/Idm/IdmLoad.f90` corresponds to
  `rust/src/utilities/idm/idm_load.rs` (snake_case names). Code with no
  Fortran counterpart sits in the directory of the code it serves.
  `rust/src/idm/` (like `modflow6/src/Idm/`) is generated.
- `tools/` holds the generators and checks. `tools/ported.txt` lists every
  upstream file this repository replaces or follows.

See README.md for the design and the order of work.

## Common tasks

- Build: `pixi run setup builddir` then `pixi run build builddir`
- Fortran unit tests: `pixi run test builddir`
- Rust tests and lint: `pixi run cargo-test`, `pixi run cargo-clippy`
- Input examples: `rust/tests/data/idm` holds small simulations and a
  checksum of what the Rust loader reads from each (`expected.txt`). After a
  change meant to alter what is read, rewrite it with
  `MF6_UPDATE_EXPECTED=1 pixi run cargo-test`, after checking the JSON the
  failing test writes. Keep large or often-changing files out of the
  repository.
- Integration tests (upstream suite against `bin/`): `pixi run autotest`,
  scoped to the affected test files
- Rust input loader against the Fortran one, on kept autotest workspaces:
  `pixi run check-loader KEEP_DIR`
- Style: `pixi run check-format` (fprettify, rustfmt, ruff) and
  `pixi run check-spelling`
- Regenerate: `pixi run sync-build` (after the submodule moves or a file is
  added to `src/`), `pixi run update-rust-definitions` (after DFN changes)

## Keeping up with upstream

The Fortran in `modflow6/` keeps changing, and the Rust port must carry those
changes. Check for upstream changes periodically: at the start of a work
session, before porting a new module, and at least weekly while the port is
active.

1. Move the submodule to the latest upstream `develop`:
   `git -C modflow6 fetch origin develop` then
   `git -C modflow6 checkout FETCH_HEAD`.
2. `pixi run check-upstream` lists every ported file whose upstream version
   changed, with the `git -C modflow6 diff` command that shows the change.
3. `pixi run sync-build` and `pixi run update-rust-definitions` pick up new or
   removed sources and DFN changes.
4. Carry each reported change into the Rust (or the Fortran replacement in
   `src/`), then `pixi run check-upstream --record <upstream path>`.
5. Rebuild, run the unit tests, `pixi run cargo-test`, and the autotests that
   cover the changed files.
6. Commit the submodule move with its follow-up changes, naming the upstream
   commit range in the message (e.g. `chore: update modflow6 to abc1234`).

An upstream change that cannot be carried over yet is not recorded; it stays
in the `check-upstream` report until it is.

## Rules

- Do not hand-edit generated files: `src/meson.build`, `rust/src/idm/`.
- When a Fortran file is replaced in `src/`, or Rust code follows the
  behavior of an upstream file, add the upstream path to `tools/ported.txt`
  with `pixi run check-upstream --record <path>`.
- After moving the submodule, run `pixi run check-upstream` and carry over
  each reported upstream change before recording the new blob.
- Ported numerical code must match the Fortran results; compare outputs
  against a build of the same upstream commit (see README.md).
- Write Rust that is easy to read: plain functions, loops, and concrete
  types rather than generic layers, trait hierarchies, or macros. Use an
  abstraction only where it is needed for performance.
- Keep Rust state in structs passed explicitly, not in globals or static
  variables, so each simulation instance can later own its memory (README
  step 9). The only exception is the FFI wrapper that holds the hybrid's
  single instance.
- Input is 1-based and becomes 0-based when read by the Rust input data
  model; values passed back to Fortran, written to output files, or exposed
  through BMI stay 1-based.
