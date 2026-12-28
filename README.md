# DifferentialPowers

A Macaulay2 package for computing differential powers of arbitrary ideals in supported polynomial quotient rings, including singular rings.

**Version 0.1 — native-tested preview.** Maintainer and author: Soumyadeep Misra. License: GPL-3.0-or-later. Development involved substantial AI assistance; independent review is pending.

## Quick start

With Macaulay2 installed, clone or download this repository, enter its directory, and run `M2`. Then enter:

```macaulay2
needsPackage("DifferentialPowers",FileName=>"DifferentialPowers.m2");
R = QQ[x,y]/ideal(y^2-x^3);
I = ideal(x,y);
dpPower(I,2)
dpPower(I,3)
dpPower(I,4)
```

The results are respectively `(x,y)`, `(y,x^2)` and `(x^2,xy)` (possibly with redundant generators).

On macOS, to install permanently, copy the source into the Macaulay2 application directory's `code` subdirectory (inspect `applicationDirectory()` in M2). Do not overwrite a different existing version without backing it up. Then use `needsPackage "DifferentialPowers"` in a fresh M2 session.

## Scope

Polynomial rings and affine quotients over QQ and prime finite fields; arbitrary ideals, including nonmonomial and nonhomogeneous ideals. Singular, nonnormal, reducible and nonreduced examples are supported. Not arbitrary base rings, general local rings or power series rings. Principal-parts basis size is capped at 160. Resource errors do not certify membership.

## Documentation and verification

- [User manual](docs/USER_MANUAL.md)
- [Mathematical algorithm](docs/MATHEMATICS.md)
- [Validation record](VALIDATION.md)
- [Examples](examples/singular.m2)
- [Benchmark protocol](benchmarks/README.md)

Run `bash scripts/run-tests.sh native` (M2 required). For the Python reference, install `requirements.txt` and run `bash scripts/run-tests.sh reference`. Eight native test groups passed on Macaulay2 1.26.06; 38 reference checks and 39 independent finite-dimensional comparisons passed. These are finite tests, not independent human review or exhaustive verification.

## Citation and license

See [CITATION.cff](CITATION.cff). The software is distributed under GPL-3.0-or-later; see [LICENSE](LICENSE) and [COPYRIGHT.md](COPYRIGHT.md). No journal acceptance, DOI or official Macaulay2 inclusion is claimed. Please report reproducible issues with the ring, ideal, index, M2 version and complete error output.
