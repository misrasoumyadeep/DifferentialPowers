# Validation checkpoint — December 27, 2026

- 38 targeted reference checks passed; 39 independent finite-dimensional commutator comparisons passed (unchanged reference implementation).
- All eight native test groups passed on the owner's Mac, Macaulay2 1.26.06, according to the owner-provided terminal output. See logs/mac-native-validation.log.
- Initial native loader failure: endPackage() does not accept an empty argument list. The user deleted that one line and reran the test suite successfully.
- The archived source reproduces exactly that one-line deletion. SOURCE.sha256 records the expected corrected hash. The owner subsequently reported a successful SHA-256 check and permanent installation, followed by a successful cusp computation from /tmp.
- Earlier logs/native.log records the development environment's lack of M2, not the owner-reported test outcome.
- Original toric package remains unchanged.
- Scope: representative cases over QQ and prime fields; arbitrary effective affine presentations in scope subject to resource limits; not exhaustive testing, not a promise for literally arbitrary rings.
- Remaining: independent tester, performance and broader edge cases, and formal Macaulay2 documentation. No public release yet.
