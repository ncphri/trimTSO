# Changelog

Notable changes to the published `trimTSO` build. The repository did not ship
a CHANGELOG before v1.1.0; this file was introduced with v1.1.0 and
back-fills the v1.0.0 entry.

## [v1.1.0] — 2026-12-28

### Changed

- **Default minimum adapter match length `-m` raised from 10 to 13**,
  matching the adapter-overlap window used in the manuscript's benchmark.
  The previous default tolerated adapter matches that were too short, so
  reads without a TSO adapter could be cut by mistake; raising the default
  reduces that tolerance and makes such accidental cuts rare. The trade-off:
  adapter remnants shorter than the new default may survive trimming where
  the old default would have removed them. An explicit `-m 10` still
  reproduces the v1.0.0 behaviour exactly; the trimming behaviour is
  otherwise unchanged.

### Verification of this release

- The published source was rebuilt with the recorded recipe and the release
  was re-verified: the trimming output is bit-exact against the reference
  outputs both with the new default and with an explicit `-m 10`, and the
  bundled test suite passes with the expected `-l` pair semantics.

## [v1.0.0] — 2026-12-13

- Initial published release of the adopted build: single-file `trimTSO.cpp`
  (default `-m 10`), pairfix read-name normalization, and documented
  internal-trimming options (`-x`/`-R`/`-F`).
