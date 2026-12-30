# The coefficient 24 in adjacent NK landscapes

**Finite checks for the coefficient 24 in adjacent NK landscapes with log-concave entries**, version 1.0.0.

Companion software for [Anton Standrik](https://orcid.org/0009-0004-3091-4951), *A universal coefficient of 24 for peak counts in adjacent NK landscapes with log-concave entries*.

[Preprint](https://www.alphaxiv.org/abs/2612.nk-coefficient-24) · [Article DOI](https://doi.org/10.83249/q379-f863) · [Software DOI](https://doi.org/10.5281/zenodo.25789822) · [Reproduction](REPRODUCE.md) · [Contributions and rights](NOTICE.md) · [MIT license](LICENSE)

## What the coefficient measures

Consider a binary ring of N sites with independent entries in overlapping tables on windows of r = K + 1 consecutive bits. Let M count words whose fitness decreases under every single-bit flip. For a common log-concave input density and log₂ N = r + o(r), the paper proves

$$
\log\!\left(1+\frac{\operatorname{Var}M}{(\mathbb E M)^2}\right)
\sim 24 N 2^{-r}\frac{(\log r)^2}{r^3}.
$$

The natural logarithm is used unless a base is shown. The coefficient decomposes into 8 from one table and 16 from all positive spans in a local second-moment increment. The paper explains why asymmetry of the entry law does not change this leading term. A negative gamma family outside the log-concave class gives coefficient 6.

## Quick start

Extract the versioned release and run this command with Python 3.12 and NumPy.

```sh
python3 -IB verify.py
```

All 19 suites are local. For the 17 standard-library suites use `python3 -IB verify.py --stdlib`. To explore the two limiting profiles and the span weights, open `profile.html` in a browser. Its sliders and plots work offline.

## Included material

- [Exact integration on overlapping tables](finite-check.md) gives a rational check at width two.
- [Checks of marked derivatives and the box comparison](proof-checks.md) explain the width-three calculation, the six-site polynomial and the role of the Neumann condition.
- [Programs](checks/) and [reference values](results/) cover the geometry of overlaps, the two orientations of a pair, tilted derivatives, finite comparisons and the limits of several tempting shortcuts.
- [Vector figure generator](figures.py) recreates the three figures with ReportLab.

The proofs are analytic. These computations test specific identities, estimates and finite examples. They cannot establish the asymptotic theorem by themselves. The earlier paper on the [logarithmic transition](https://doi.org/10.83249/14g9-5p56) and its [software](https://doi.org/10.5281/zenodo.25748667) are separate works.
