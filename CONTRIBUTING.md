# Contributing to hydrocal

hydrocal is maintained by Stefan Schippers
(<stefan.schippers@uni-giessen.de>). Contributions are welcome as pull
requests on GitHub.

## Support

Please report bugs and request features through the GitHub issue
tracker. A good report includes:

- the version and revision printed in the start-up banner (or window
  title of `hydrocalGUI`) — this identifies the exact build,
- for a reproducible report, the input file (`.hcin` or equivalent) if
  possible,
- the compiler used (the test suite is expected to pass with warnings as
  errors on GCC and on the mingw-w64 cross build).

## Building and testing

```bash
git clone https://github.com/sschippe/hydrocal hydrocal
cd hydrocal
git config core.hooksPath .githooks   # activate the REVISION hook (once per clone)
cmake -B build -S .
cmake --build build -j
ctest --test-dir build --output-on-failure
```

All 17 reference tests should pass on your machine before you submit a
pull request. The same build-and-test cycle (plus the Windows
cross-build) runs automatically on GitHub Actions for every push and PR.

## Code style

- C++17, formatted with the repository's `.clang-format` — run
  `make -C build format` (or `clang-format -i` on the files you touch)
  before submitting.
- Warnings are errors by default (`ENABLE_WARNINGS`,
  `WARNINGS_AS_ERRORS`); keep the build clean on GCC and MSVC.
- **Output files**: every new or changed program output must start with
  the canonical header from `src/outputheader.h` — 100-`#` banner,
  description, then `hydrocal version`, `hydrocal revision`, `git id`,
  `filename`, `start date & time`, then file-specific metadata lines.
  Labels are right-justified to a 27-character column (keep the colon
  alignment); a meta entry with an empty value yields a bare section
  line. Files that are consumed by other programs keep their native
  format (`.fnl` for autostructure, `.pid` for CST, `RADRATES`, `.hcin`
  batch inputs); append-only files get the header only when created.

## Revision counter

The pre-commit hook in `.githooks/` bumps `REVISION` once per push; see
the [Version numbering](README.md#version-numbering) section of the
README. Do not edit `REVISION` by hand except to mark a release.

## Adding a test case

1. Add `doc/examples/<Name>.hcin` (the scripted input) plus any support
   files it reads.
2. Run the program and save the output as the reference
   `doc/examples/<Name>.<ext>` (headers included — they document the
   format).
3. Add a case to `run_test.sh` — compare *data lines* (strip leading
   `#` lines) unless the format is fully deterministic and stable
   across compilers — and an `add_test(...)` entry plus the test name
   in `HYDROCAL_TEST_NAMES` in `CMakeLists.txt`.

## Releasing

1. Make sure the tree is green locally and in CI.
2. Bump the version in `CMakeLists.txt` and move the "Unreleased"
   section of `CHANGELOG.md` under the new version.
3. Tag `vX.Y.Z` and create a GitHub release with notes. The Zenodo
   integration archives the tag and mints the version DOI.
4. After the DOI exists, align the citation files (`CITATION.bib`,
   `CITATION.cff`, the README bibtex block) with the new release —
   version, DOI, revision and date.
5. Update `codemeta.json` (`version`, `dateModified`; CI checks the
   version against `CMakeLists.txt`).

## Third-party content

- `autostructure/` contains the AUTO code, which is **not licensed**
  (see `autostructure/README.md`); do not add AUTO files beyond what is
  needed for the examples.
- `JAC/` holds input files written by the hydrocal authors for the
  external [JAC](https://github.com/OpenJAC/JAC.jl) code — JAC itself is
  not part of this repository.
