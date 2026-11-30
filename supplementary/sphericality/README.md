# Exact arithmetic for sphericality

**General rank-four classification · 30 November 2026.**

[Manuscript](../../manuscript.pdf) · [Verification guide](../README.md) ·
[Repository](https://github.com/sebastienpalcoux/fusion-categories-rank-four)

These programs verify the finite arithmetic in Section 3 of the manuscript.
The categorical arguments reduce the case with no pseudo-unitary Galois
conjugate to quadratic or quartic dimension data. No bounded fusion-ring census,
classification certificate, or external list of number fields is an input
to these calculations.

The source programs are [quadratic_descent.py](quadratic_descent.py) and
[quartic_descent.py](quartic_descent.py). The [runner](verify.py) records the
complete profiles and source hashes in [results.json](results.json), with the
optimized replay in [results_optimized.json](results_optimized.json).

Run from the package root:

```sh
python3 supplementary/sphericality/verify.py
python3 -O supplementary/sphericality/verify.py --output supplementary/sphericality/results_optimized.json
```

Python 3.10 or later and SymPy are required; the package-wide requirements in
`supplementary/classification/requirements.txt` cover both programs.
The full `supplementary/check.py` command includes both replays automatically.
The arithmetic programs can also be run individually:

```sh
python3 supplementary/sphericality/quadratic_descent.py
python3 supplementary/sphericality/quartic_descent.py
```

## Quadratic calculation

`quadratic_descent.py` generates seven possible signed dimensions, four
signed-codegree profiles, and one remaining ordinary/signed dimension tuple.
It represents an element as `(c, (a,b))` for `(a+b*sqrt(c))/2` and uses integer
and rational arithmetic for every sign, norm, divisibility, and Fourier test.
The remaining tuple is

```text
(c, E, G, D) = (5, (10,0), (15,5), (15,5)).
```

Thus `E=5` and `G=D=(15+5*sqrt(5))/2`. The manuscript identifies the ordinary
ring as the Fibonacci product and normalizes its lifted fusion rules to
obtain a spherical structure.

## Quartic calculation

`quartic_descent.py` generates the minimal-polynomial and moment candidates
from the explicit bounds in the manuscript, including `5 <= A <= 13`.
It retains **131** polynomials, then **433** norm-and-moment tuples,
and finally **6** candidates with `q` minimal at the least root of `P`.
The cubic-resolvent test is only a necessary condition for an abelian
quartic field, so some extra nonabelian cases are deliberately retained.

For `P=X^4-A*X^3+B*X^2-C*X+H` and the moment polynomial `W`, the resultant
`Res(P,W)` must be a positive integer square. This is the index identity
`Res(P,W)=[T:Z[alpha]]^2`, where `T` is the signed order and `alpha=E/D`.
The quotient `disc(P)/Res(P,W)` must be an integer divisible by `H`.

Root isolation and interval arithmetic use exact rational numbers. A
candidate is rejected by an interval test only when a necessary inequality
fails throughout its certified enclosure. Unresolved cases are retained.
The positivity and minimum condition need only be checked for `q`: since
`alpha` is positive and minimal at the same root, `p=alpha*q` automatically
has those properties. For every retained case, quotient-ring arithmetic
and Newton's identities compute

```text
Tr(q^2),  q=1/E.
```

The least value is **69/109**, strictly exceeding the signed Fourier upper
bound **5/8** by **7/872**. All six tuples and exact values are printed and
recorded in `results.json` by the runner.

## Reports and scope

The runner writes `results.json` with source hashes, the complete remaining
quadratic profiles, all six quartic profiles, and the exact obstruction.
It marks the report `running` before computation and `passed` only when both
programs finish successfully. Every critical check raises an explicit error;
Python `-O` does not disable any mathematical check.

These calculations verify the finite arithmetic specified by the manuscript.
The sphericalization, Fourier estimates, field reductions, and interpretation
of the remaining quadratic tuple are proved in the manuscript itself.
