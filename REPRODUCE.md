# Reproducing the finite checks and figures

Use a fresh directory. The main driver checks the SHA-256 manifest, then runs the suites without a network or any external input files. Run with assertions enabled. The clean release was prepared with Python 3.12 and NumPy 2.3.5.

## Running the checks

Use Python 3.10 or later. From the directory containing this file, with NumPy available, run

```sh
python3 -IB verify.py
```

Nineteen suites cover the items below. The driver verifies the manifest and uses a fresh subprocess for each suite. It was tested with Python 3.12 and NumPy 2.3.5. For the seventeen standard-library suites use

```sh
python3 -IB verify.py --stdlib
```

For an integrity check alone use `python3 -IB verify.py --hash-only`. No part of the driver requires network access. Work in a copy if editing the inputs. The manifest detects accidental changes relative to the bundled hashes and has no external signature.

| Suite | Scope |
|---|---|
| `check_board` | Rational integration of the four-cycle probability for uniform entries, the orientation identity and the covariance cross term |
| `check_shape` | Shared-cell conflicts, maximal packing, wrapped intervals and an exact three-edge comparison with product-law domination |
| `gap_check` | Signed gap expansion through eight gaps, finite examples of projection and replica cancellation, and cuts for alternating operator chains |
| `check_gamma` | Counts of adjacent, aligned and distance-two pairs, including coincident supports, and the finite geometric correction |
| `check_uniform` | Cutoff direction, the effect of a cubic term and exact full-window uniform convolutions for widths 5 through 12 |
| `check_skew` | Exact calculations on seven ring lengths for both signs of a gamma variable of shape four. This is a log-concave family |
| `check_strong` | Block-error exponents, half-tilted normal integrals and loss of relative accuracy under parameter substitution |
| `check_schur` | Normalized integral bounds in Appendix B, 1,809 rectangle intersections and the rank calculation for Section 9 |
| `check_span` | Leading span weights checked against pair enumeration and the finite-sum error for 127 widths. Includes 8,255 tail comparisons within the leading model |
| `check_exp` | Exact tensor contraction at width two. Recomputes all 42 pieces and the 18 unsplit integrals. Detects a transposition, an overlapping interval and a misplaced bit. Seven ring sizes, including 128 |
| `check_tails` | Perturbations of a lognormal density, including the even perturbation in Remark 5.1. This is a diagnostic for general likelihood ratios |
| `check_limits` | Failure of two invalid extensions, beyond one circuit of a ring and to different cell laws at different addresses. Includes orthogonality controls |
| `check_marked` | Exact width-three ring calculations for 12 cases. Checks every position and rejects all twelve exchanges that preserve the sum. At six sites compares all three derivatives with a full polynomial expansion and the values in Section 10 |
| `check_bounds` | Compact support edge conditions, gamma scores with both signs, cubic terms, index displacements and 193,830 restrictions of moving-sum rows |
| `check_normalization` | Conditional density ratios in Appendix A.3 with an additive shift of the potential. Both omitted-normalization controls fail as expected |
| `check_trace` | Mixed cosine frequencies in the box proof, the decomposition of the third-order error and a counterexample to renormalizing a restricted row |
| `check_box` | Exact bivariate integrations for 48 Neumann tests under 12 coupled convex potentials. Separate controls change the drift, remove curvature or mixed derivatives, and violate the boundary condition |
| `check_normal` | NumPy required. Two Gaussian quadrature orders at seven ring lengths. Exact additional projection checks |
| `check_direct` | NumPy required. A direct count of all words for 262,144 independent sets of paired four-site landscapes. Checks the conditional moments without using the rank-two transfer code |

The numerical suites include explicit tolerances or fixed random seeds. The direct enumeration uses NumPy's PCG64 generator and exponential transformation. Its integer totals were replayed exactly on the tested systems. If they change with a future NumPy implementation, use the tested version for comparison and check the generator before drawing a mathematical conclusion.

## Optional browser validation

The interactive figure needs only a current browser with JavaScript. The separate test `node checks/plot.cjs` uses a local installation of Playwright with Chromium. If needed, set `CHROME_BIN` to an existing browser executable and `PYTHON` to the Python interpreter. An optional output directory as the first argument receives screenshots. The test compares 3,202 values with Python's erfc, checks the two-bit shift and all six span selections, and tests the page at five widths in a fresh offline context.


## Vector figures

The three original plots in the paper are generated by `figures.py`. The generator uses ReportLab 4.4.9. If that package is available, copy the script alone to an empty working directory and run `python3 -IB figures.py` there. It creates the files `figures/profiles.pdf`, `figures/localization.pdf` and `figures/cell-pairs.pdf`. The figures are optional for running the verification suites.

## Interpreting results

The exact width-two calculation is derived in [finite-check.md](finite-check.md). The width-three example and the controls for the projection, boundary terms and conditional comparisons are described in [proof-checks.md](proof-checks.md). The analytic result allows an entry density to change with the size of the ring, with the same density for every cell at each size. No finite test here proves uniformity of that asymptotic statement.
