# Classification software

**General rank-four classification · 7 December 2026.**

[Manuscript](../../manuscript.pdf) · [Verification guide](../README.md) ·
[Repository](https://github.com/sebastienpalcoux/fusion-categories-rank-four)

This directory contains the [producer](classify.py), [certificate replay](verify.py),
[reference model fusion data](models.json) and exact arithmetic routines.
The [certificate ledger](results/certificates.jsonl) and [stage summary](results/summary.json)
record the exclusions and the fifteen surviving model identifications.
The principal guide is [../README.md](../README.md). The certificate schema is 5.
The table records the complete-census order used by the producer and stage commands.

| Stage | Excluded | Remaining |
| --- | ---: | ---: |
| Complete bounded census | --- | 8,977 |
| Rank-two fusion subrings | 1,676 | 7,301 |
| Formal-codegree d-number condition | 6,541 | 760 |
| Spherical-character arithmetic | 595 | 165 |
| Published rank-four families | 90 | 75 |
| Central induction | 60 | 15 |

All 8,962 exclusions have computational certificates. The central stage uses
the second-, third- and fourth-indicator bounds and the involution
proposition in Section 4. The S(2) and R2 examples there illustrate two of
these exclusions by hand.

Run from the package root:

```sh
python3 supplementary/classification/classify.py --workers 4
python3 supplementary/classification/verify.py --workers 4
```

`supplementary/stages.py` freshly recomputes and exactly verifies any selected
prefix: `rank-two`, `d-number`, `spherical`, `families`, `central`, then `models`.
The final command also replays all fifteen model certificates:

```sh
python3 supplementary/stages.py models --workers 4
```

The manuscript also gives an early-family self-dual route with nine survivors.
The separate [merge_verify.py](../merge_verify.py) check recomputes that route
and compares it with the full-census result; see the
[self-dual verification guide](../README.md#self-dual-route-and-duality-checks).

The arithmetic stage checks every character orbit. Its cyclotomicity test
uses exact Galois groups of degree-three or degree-four irreducible Casimir
factors. The independent audit instead tests splitting in a root field.
Formal-codegree field containment and prime-ideal witness search
are not used. An unresolved calculation or null local witness never
constitutes an exclusion. Replay checks the stated witness rather than
requiring the producer's first discoverable witness.

Use `supplementary/check.py` for the full sequence, regressions and separate
audits. SymPy is required; `python-flint` acceleration is optional.
