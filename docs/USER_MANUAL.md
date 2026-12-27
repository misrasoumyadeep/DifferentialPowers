# DifferentialPowers 0.1 — native-tested checkpoint

A new, independent Macaulay2 package for intrinsic **relative** differential powers of arbitrary ideals in commutative affine algebras. No monomial, normality, reducedness, domain, or homogeneity hypothesis in the algorithm.

**Status:** exact Python reference passed 38 targeted assertions and 39 independent finite-dimensional commutator comparisons (SymPy 1.14.0). The owner ran all eight native test groups on macOS with M2 1.26.06, successfully, after deleting the invalid final endPackage() call. No other source changes were made in this archive. The log records the user-reported test outcome; the owner subsequently verified the source checksum and permanent installation. The previously verified ToricDifferentialPowers 0.2 remains untouched.

## Target input class

For native v0.1, R is a commutative polynomial ring or affine quotient over QQ or a prime finite field, with an exact polynomial presentation. The ideal can have arbitrary polynomial generators. Relative differential operators are linear over the coefficient field k, not necessarily the absolute prime field. The package constructs a fresh ungraded presentation so graded/nonhomogeneous algebra can be treated uniformly. Repeated quotient and affine presentations of finite localizations are included in the successful native test run. Arbitrary local or complete rings, general coefficient rings (e.g. ZZ), noncommutative rings, arbitrary finite field extensions, and arbitrary rings with no effective presentation are not claimed. A finitely generated field extension may be treated via an explicit presentation when in scope; direct general field APIs are not implemented. Trivial power cases I=0, I=R, n=1 return immediately, independently of presentation.

## Run on Mac

Unzip into Downloads, then:
```bash
cd ~/Downloads/DifferentialPowers
bash scripts/run-tests.sh native
```
Do not install or replace ToricDifferentialPowers. This package uses a separate name. If an assertion/error occurs, retain the complete output and stop. On success, the last line is ALL GENERAL NATIVE TESTS PASSED.

For an interactive session from this project directory, launch M2 and run:
```macaulay2
needsPackage("DifferentialPowers",FileName=>"DifferentialPowers.m2");
S = QQ[x,y];
R = S/ideal(y^2-x^3);
use R;
I = ideal(R_0+R_1);
dpPower(I,2)
```
The return value is an ideal of the exact original ring R.

Permanent installation was confirmed on macOS. For a new installation, Verify the source against SOURCE.sha256 and copy it into the user's Macaulay2 code directory without overwriting any existing different file.

## Interface

- dpPower(I,n): full intrinsic differential ideal. This is the primary interface; the ring is inferred from I.
- dpMember(f,I,n): membership.
- dpWitness(f,I,n): a detecting intrinsic functional if nonmember, null after a completed membership test. Bound to the ring, query, ideal and index.
- dpVerifyWitness(W,f,I,n): check witness well-definedness and nonmembership.
- dpOperators(R,n): return truncated principal parts basis, relations and generating dual matrix over an ungraded presentation (order at most n-1, n>=1).

Use positive integer n. The principal-parts free module has size binomial(s+n-1,n-1), capped at 160 for this candidate. Other exact algebraic operations can also consume significant resources. An error or interruption is NOT a membership assertion. Field-only, zero-ring and exotic presentation behavior requires further native validation. Witness operations require an actual supported positive-variable presentation. Native verifier reconstructs the presentation, but shares the Taylor code; the Python verifier uses an independent direct expansion.

## Python independent executable reference

Requires Python 3 and SymPy 1.14.0:
```bash
python3 -m pip install -r requirements.txt
bash scripts/run-tests.sh reference
```
Reference API:
```python
from reference.general_dp import AffineAlgebra
import sympy as sp
x,y=sp.symbols("x y")
A=AffineAlgebra((x,y),[y**2-x**3])
print(A.power([x+y],2))
```
Results are polynomial preimage generators including defining relations J; interpret as ideals of R. Prime characteristic via p=2 (etc.). Reference executes exact quotient syzygies and lex contraction, with arbitrary polynomial ideal generators. The finite oracle independently builds the differential-operator space as the kernel of iterated multiplication commutators and compares full vector-space dimensions and inclusions over QQ, GF(2), GF(3). See logs.

## Preservation and publication

The toric version is an independent, previously verified package, source SHA-256:
923bf42058ab8fc6f5f28c692deb97a34fe03a69a4b564fe3c18d1a5aa8cc7ea.
No files in its tree were edited. The owner approved sole authorship and GPL-3.0-or-later. This is a native-tested preview, not an independently reviewed v1.0 release.
