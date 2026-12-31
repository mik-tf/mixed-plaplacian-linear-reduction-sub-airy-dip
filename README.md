# All-p Linear-Potential Reduction and Strict Finite-Slope Sub-Airy Dip for Mixed Dirichlet-Neumann Convex Potentials

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31. (DOI: [10.5281/zenodo.25823440](https://doi.org/10.5281/zenodo.25823440))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25823440.svg)](https://doi.org/10.5281/zenodo.25823440)

For every exponent $1 < p < \infty$, the ratio $R_p(V) = \lambda_{2,p}(V)/\lambda_{1,p}(V)$ of the first two eigenvalues of the one-dimensional $p$-Laplacian on $[0, 1]$ with mixed Dirichlet-Neumann boundary conditions $u(0) = 0, u'(1) = 0$ and any continuous nonnegative increasing convex potential $V$ with $V(0) = 0$ is bounded below by $C_p := \inf_{c \ge 0} R_p(cx)$, with strict inequality for every nonlinear $V$. At $p = 2$, $C_2$ is attained at a finite positive slope strictly below the Dirichlet half-line Airy limit $a_2/a_1$.

## Main results

- **All-p linear-potential reduction.** For every $1 < p < \infty$ and every continuous nonnegative increasing convex $V$ on $[0, 1]$ with $V(0) = 0$, $R_p(V) \ge C_p := \inf_{c \ge 0} R_p(cx)$, with strict inequality whenever $V$ is nonlinear (requiring no uniqueness assumption on the scalar minimization).
- **Finite-slope sub-Airy dip for p = 2.** At $p = 2$, $C_2$ is attained at a finite positive slope $c_* > 0$ (numerically a stationary candidate occurs at $c_{\mathrm{stat}} \approx 63.87462485$, $R_2(c_{\mathrm{stat}} x) \approx 1.654198555352$) strictly below the half-line Airy ratio $a_2/a_1 \approx 1.748401046865$, with equality among admissible convex potentials if and only if $V(x) = cx$ for a minimizing slope $c$.
- **Certified dip and formal core.** A zero-libm IEEE-754 C99 interval certifier proves $R_2(64x) < 1.680822 < 1.747327 < a_2/a_1$ with zero FMA instructions and byte-identical output across `-O0`, `-O2`, and `UBSan` on both GCC 15.2.0 and GCC 13.3.0, while Lean 4 formalizes the six algebraic and sign-order assembly theorems in `MixedPlapAiry.Basic` on Mathlib v4.36.0 with zero `sorry` and standard axioms only (mirrored in the `lean/Challenge.lean` statement template).

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `mixed-plaplacian-linear-reduction-sub-airy-dip.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 project on Mathlib v4.36.0 plus `Challenge.lean` |
| `code/` | zero-libm C99 interval certifier, pure-Python checks, and figure script |
| `figures/` | the three figures, as PDF and PNG |
| `results/` | archived outputs of checks, Lean build, C99 parity, and checksums |
| `PROVENANCE.md` | how the paper was made and what has not been done |

## Verification

```
pip install -r code/requirements.txt
make check      # pure NumPy + mpmath Airy and p-Laplacian shooting checks
make c99        # zero-libm C99 interval certifier (-O0 == -O2 == UBSan)
make figures    # redraws the figures
make pdf        # needs pandoc and xelatex
make lean       # needs elan; builds MixedPlapAiry and runs leanchecker
```

The Lean 4 project builds with zero `sorry` and standard axioms only, verifying the algebraic and sign-order core (`secant_sign`, `strict_secant_integral`, `right_lobe_forced`, `nonlinear_excluded`, `escape_bound`, and `airy_dip`). The unit $p$-sine Prüfer implicit-function differentiability, lobe Riccati asymptotics, convex secant comparison, and Airy determinant asymptotics are proved analytically in the paper. The C99 and Python checks verify finite cases and the $c = 64$ enclosure and do not replace the analytic proofs of Theorem 1.

## Cite as

Michaël Perreault, *All-p Linear-Potential Reduction and Strict Finite-Slope Sub-Airy Dip for Mixed Dirichlet-Neumann Convex Potentials*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and the Lean project are licensed under the MIT License (`LICENSE`).
