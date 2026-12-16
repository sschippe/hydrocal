# Changelog

All notable changes to hydrocal are documented in this file. Releases are
tagged (`vX.Y.Z`) and archived on Zenodo through the Zenodo GitHub
integration (the "revision" values are the `REVISION` counter at the tag,
see [README](README.md#version-numbering)).

## [Unreleased]

### Added
- CI: code-format check (clang-format 19 over the whole tree), a
  test-coverage baseline job (lcov, CLI and library), and a container
  image published to `ghcr.io/sschippe/hydrocal` on every push and
  release (test suite runs inside the image build).
- `doc/misc/CoolerDeconvolution.tex`: short LaTeX note on the cooler
  deconvolution (measurement model, Lampert iteration, direct solve,
  covariance-based uncertainties).

### Changed
- The whole source tree is formatted per the repository `.clang-format`
  (120-column limit).

## [1.0.5] — 2026-12-15 (revision 2166)

### Added
- GitHub Actions CI: Linux build (warnings as errors) + full test suite on
  push and pull request, mingw-w64 Windows cross-build producing
  `hydrocal_win.zip`, and test logs uploaded as an artifact on failure.
- Unified output-file headers: all program outputs now start with the same
  canonical header (program version, revision, git id, filename, start
  date & time, then file-specific metadata) written by
  [`src/outputheader.h`](src/outputheader.h). Files consumed by other
  programs keep their native format (e.g. `.fnl` for autostructure).
- Cooler deconvolution: exact covariance-based uncertainty propagation
  and a direct-solve solution of the linear system underlying the
  Lampert et al. (PRA 53, 1413, Sec. II.B) iteration, which is now
  performed only on request as a cross-check (the direct solve is
  ~10× faster when it is skipped). In drift-tube scan mode the local CM
  energy now includes the position-dependent electron energy, as in the
  paper.
- `CHANGELOG.md` and `CONTRIBUTING.md`; `.gitattributes` (LF line
  endings, binary markers); `codemeta.json` (W3C CodeMeta, validated in
  CI together with the version sync to `CMakeLists.txt`); Dependabot for
  GitHub Actions.
- The start-up banner (CLI and GUI) now also prints the program version.

### Changed
- The Ne2 deconvolution test case runs with the cathode scan (as in the
  experiment) and is compared with a numerical tolerance instead of an
  exact diff; the deconvolved uncertainty column no longer depends on the
  iteration count.
- `autostructure/README.md` documents the provenance and licence status
  of the AUTO code (no licence stated upstream); `JAC/` is documented as
  author-written input files for the external JAC code, not JAC itself.

### Fixed
- The test suite now runs the binary of the build tree under test
  (previously it could silently fall back to a stale `build/hydrocal` in
  the source tree).
- `readadas`: the "Tmin (K)" header line printed `Tmax`.
- Output-header typos ("hydcrocal", "acccounting", "Atoms 14, 89 (2006)"
  → (2026), ...).
- GCC 15 portability: `std::numeric_limits` qualification in
  `FranckCondon`, `chdir()` result check in the GUI child process.
- Repository size: removed the 5.5 MB JAC user-guide PDF (now linked to
  github.com/OpenJAC) and the 13.8 MB `O2DN1DR/RADRATES` cache file.

## [1.0.4] — 2026-11-13 (revision 2139)

- Convergence check for Dirac RR cross sections (calculation choice 15).
- Cleanup of notations; rate coefficients from relativistic cross sections.
- Input-handling bugs fixed while building the web interface.
- Removed stale SVN `$Id` keywords; normalised SPDX headers.
- Wang et al. (2024) added to the citation files.
- The REVISION counter is bumped once per push instead of per commit.

## [1.0.3] — 2026-10-02 (revision 2133)

- Aligned the project version, the citation metadata and the release tag
  on 1.0.3 (the tag had been `v1.0.2` while `CMakeLists.txt` and
  `CITATION.cff` reported 1.0.1); the Windows package reports
  `1.0.3, revision 2133`.
- `CITATION.cff` declares `type: software` explicitly.

## [1.0.2] — 2026-10-02 (revision 2132)

- Citation metadata (`CITATION.cff`, `CITATION.bib`, README section).
- Commit authorship consolidated under the current address.

## [1.0.1] — 2026-10-02 (revision 2130)

- mingw-w64 cross build and Windows release packaging
  (`hydrocal_win.zip`, VS project files).
- Documentation updates (README, doxygen).

## [1.0.0] — 2026-10-02 (revision 2124)

- First public release on GitHub (import of the Subversion repository;
  the REVISION counter continues the SVN numbering from r2122).
- REVISION counter file bumped by the `.githooks/` pre-commit hook.
