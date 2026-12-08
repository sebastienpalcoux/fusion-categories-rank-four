# Fusion categories of rank four

Jingcheng Dong, Sébastien Palcoux and Arnaud Plessis,
*Classifying Grothendieck rings of rank-four fusion categories*.

**General rank-four classification · 8 December 2026.**

Repository: <https://github.com/sebastienpalcoux/fusion-categories-rank-four>

[Read the manuscript](manuscript.pdf) · [LaTeX source](manuscript.tex) ·
[Verification guide](supplementary/README.md)

This dedicated repository is the authoritative source for the rank-four
manuscript and supplementary computations. The
matching series edition for [Hexagon](https://hexagonmath.org/2611.00645), titled
*Grothendieck rings of complex fusion categories: rank 4*, has the same
mathematical content and authors, with the series title. The
[Grothendieck-ring classification repository](https://github.com/sebastienpalcoux/grothendieck-ring-classification)
provides the series index and publication snapshots.

The manuscript proves that every complex fusion category of rank four admits
a spherical structure. It consequently classifies the Grothendieck rings
without a pivotality assumption: there are **15**, each with a unitary
realization. Its bound FPdim < 3,600 reduces the classification to a complete
census of **8,977 rings**, with **8,962 exclusions and 15 models**. The final
sharp bounds are FPdim ≤ 24 + 12√3 and multiplicity ≤ 6.
The unitary-realization statement concerns the rings; it does not assert that
every categorification of a surviving ring is unitary.

## Manuscript, code and data

| Material | Files and guide |
| --- | --- |
| Manuscript | [PDF](manuscript.pdf) · [Self-contained LaTeX source](manuscript.tex) |
| Complete verification | [Guide](supplementary/README.md) · [Runner](supplementary/check.py) · [Requirements](supplementary/classification/requirements.txt) · [Report](supplementary/verification_report.json) |
| Section 3 arithmetic | [Guide](supplementary/sphericality/README.md) · [Quadratic calculation](supplementary/sphericality/quadratic_descent.py) · [Quartic calculation](supplementary/sphericality/quartic_descent.py) · [Exact results](supplementary/sphericality/results.json) |
| Census of 8,977 rings | [Guide and generator](supplementary/census/README.md) · [JSONL data](supplementary/census/data/rings.jsonl) · [Compressed data](supplementary/census/data/rings.jsonl.gz) · [Counts by multiplicity](supplementary/census/data/counts.csv) |
| Classification and certificates | [Code guide](supplementary/classification/README.md) · [Certificate ledger](supplementary/classification/results/certificates.jsonl) · [Stage summary](supplementary/classification/results/summary.json) |
| Fifteen model rings | [Fusion data](supplementary/classification/models.json) · [Manuscript table data](supplementary/model_table.json) · [Independent reconstruction](supplementary/independent/independent_models.py) |
| Additional checks | [Independent audits](supplementary/independent/README.md) · [Regression tests](supplementary/tests/README.md) |

## Organization

1. Introduction and the fifteen-ring classification statement.
2. Preliminaries on fusion rings and fusion categories.
3. Existence of spherical structures.
4. Central induction and indicator inequalities.
5. A uniform dimension bound.
6. Finite classification.

Section 3 follows the preliminaries and is organized around a sharper
dichotomy: a rank-four category has a pseudo-unitary Galois conjugate, or
has global dimension 5 and the Fibonacci-product fusion ring. It reuses
the existing character identities, d-number criterion and rank-two input.
Corollary 3.2 consequently gives a pseudo-unitary model of every
categorifiable rank-four fusion ring. The family restrictions, exclusion
examples and dimension bound are applied to that model.

Section 4 derives the second- and third-indicator bounds from one
nonnegative polynomial, then gives the fourth-indicator and induction-row
criteria. Its weighted sums feed Section 5: the fusion matrix of the simple
object of largest dimension becomes singular. Section 5.2 then uses the
structural character lemmas for vanishing fusion rings of rank four and
the formal-codegree bounds to obtain a contradiction from a negative eigenvalue.

Section 6 separates the six non-self-dual rings and makes the remaining
self-dual route explicit: **8883 → 7207 → 6768 → 270 → 68 → 9**.
This order applies the EIP family restriction before the arithmetic tests
and is recomputed by the [self-dual workflow verifier](supplementary/merge_verify.py).
The original complete-census workflow remains available for both duality types.

All theoretical arguments are in the manuscript. The supplement contains
executable arithmetic, data and certificates.

## Reproduce the checks

Use Python 3.10 or later. From this directory:

```sh
python3 -m pip install -r supplementary/classification/requirements.txt
python3 supplementary/check.py --verify-only --workers 4
python3 supplementary/merge_verify.py
```

The common runner checks the Section 3 arithmetic, the bounded census,
all exclusion certificates, stage counts, independent audits, model tensors
and displayed manuscript data. The additional verifier checks the self-dual
route, the duality-stage table and the equivalence of FP-only and all-character
arithmetic survivors. To run only the Section 3 arithmetic:

```sh
python3 supplementary/sphericality/verify.py
```

The quadratic calculation gives 7 initial possibilities, 4 signed profiles
and 1 surviving dimension tuple. The quartic calculation gives
131 polynomials, 433 norm-and-moment tuples and 6 candidates. Every
quartic candidate violates the signed conductor estimate: the exact minimum
of `Tr(q^2)` is 69/109, strictly greater than 5/8 by 7/872. All six profiles
are displayed in the manuscript. These programs do not import the fusion-ring
census or its classification certificates.

To regenerate the census and classification certificates as well, omit
`--verify-only`. Add `--deep` for the unpruned census comparison, exhaustive
small parameter boxes and strict dimension-boundary checks. Regeneration
and the additional deep checks require a C++17 compiler. The full scope,
formats and commands are documented in the verification guide.

Keep `manuscript.tex` beside `supplementary/`: the common runner checks its
numbers and table against the verified structured data. The delivered
reports record the actual Python version, inputs, arithmetic results and
verification status. These checks establish the stated finite calculations;
they do not formally certify the categorical arguments.

## Build the manuscript

With a standard LaTeX installation, run this command twice:

```sh
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The bibliography is included in `manuscript.tex`; BibTeX is not required.
The manuscript uses the supplied 11-point AMS article format and standard
one-inch margins on all four sides. The supplied PDF has 22 pages; pagination
can vary with the TeX engine.

## Provenance

This release, dated **8 December 2026**, extends the authors' revised
DPP manuscript of 9 November 2026 from pivotal categorifications to all
complex fusion categories of rank four.

The manuscript retains the general research-assistance disclosure.

