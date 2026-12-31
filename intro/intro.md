---
title: "Why a Straight Ramp Beats Every Curve: Eigenvalue Ratios on a Mixed Rod"
description: "A plain-language introduction to the paper: when a vibrating string or rod is clamped at one end and free at the other under a convex stiffening potential, the smallest ratio of its second to first tone occurs for a straight linear ramp, and at a finite slope strictly below the infinite-ramp limit."
author: "Michaël Perreault"
date: "2026-12-31"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
header_title: "Why a straight ramp beats every curve"
---

**Abstract.** Clamp a vibrating string at its left end, leave its right end free to slide, and add a nonnegative increasing convex stiffening profile starting from zero at the clamped end. Which profile minimizes the ratio between the second and first resonant energies? We show that no curved convex profile can beat a straight linear ramp, for every nonlinear exponent $p$ strictly between $1$ and infinity. For the classical linear string ($p = 2$), attainment occurs at a finite positive slope $c_* > 0$ (numerically a stationary candidate occurs around $63.87$, with ratio $\approx 1.6542$), noticeably below the limiting half-line Airy ratio reached when the ramp grows without bound. This companion introduction explains the geometry behind both results without technical prerequisites.

**Keywords.** eigenvalue ratio; vibrating string; mixed boundary conditions; convex potentials; Airy functions.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25823440](https://doi.org/10.5281/zenodo.25823440). Preprint. CC BY 4.0.*

# One end clamped, one end free {#sec.mixed}

Consider a string of unit length stretched from $x = 0$ to $x = 1$. Suppose the left end is pinned at height zero ($u(0) = 0$) while the right end is free to slide vertically without slope ($u'(1) = 0$). Without any external restoring spring ($V(x) = 0$), the fundamental mode is a quarter sine wave with energy $(\pi/2)^2$, and the second mode is three quarters of a sine wave with energy $(3\pi/2)^2$. Their energy ratio is exactly $9$ (corresponding to a frequency ratio of $3$).

Now imagine placing a stiffening bed $V(x)$ under the string that pulls harder toward the free end: $V(0) = 0$, $V$ increases toward $x = 1$, and its curve bends upward (it is convex). At small slopes, the nodeless fundamental mode weights the soft right region more heavily than the oscillatory second mode ($\langle x\rangle_1 > \langle x\rangle_2$ at zero potential), so stiffening near $x = 1$ raises $\lambda_1$ in greater proportion than $\lambda_2$ and lowers the ratio $\lambda_2(V)/\lambda_1(V)$ below $9$; as stiffness grows very large, both modes compress away from the free end toward the clamped left wall.

When both ends of a string are clamped ($u(0) = u(1) = 0$), symmetric endpoint conditions permit reflection arguments across the midpoint for symmetric potentials [AB89]. Here the left end is clamped and the right end is free, breaking left-right boundary symmetry and producing a richer interplay between the two modes.

# Why a straight ramp beats every curve {#sec.ramp}

Suppose we test all nonnegative increasing convex profiles $V(x)$ with $V(0) = 0$ in the general nonlinear $p$-Laplacian problem ($1 < p < \infty$). One might guess that a sharply rising wall concentrated near the free end, or a curved power like $x^2$, could squeeze the first two energies closer together than a straight line $c x$.

The companion research paper proves the opposite: **every nonlinear convex profile gives a strictly larger ratio than the infimum over straight ramps $c x$ ($c \ge 0$)**.

Why? Imagine morphing a straight line $c x$ toward a nonlinear convex curve $V(x)$ when testing whether $R_p(V)$ could fall below the infimum over straight ramps $c x$. At any putative minimum, nudging the linear slope up cannot decrease the ratio, while nudging the nonlinear curve down cannot decrease it either. Tracking how the first two normalized waves $u$ and $v$ respond produces a signed weight $D(x) = \lvert v(x)\rvert^p - R_p \lvert u(x)\rvert^p$. Because the eigenfunction ratio $v/u$ decreases strictly across the entire interval, $D(x)$ is negative around the interior node and positive only at the ends, and the balance conditions force a positive lobe at the free right end. Drawing the secant line through the sign crossings of $D(x)$ puts the convex curve $V$ below the secant on the negative middle lobe and above the secant on the positive outer lobes, making their weighted difference strictly positive and ruling out any nonlinear minimizer, as shown in Figure \ref{fig:intro_secant}.

![Left (a): Perturbation density $D(x)$ for $p = 3$ and $V(x) = 50 x^2$, showing the negative middle lobe $[a, b]$ and positive outer lobes. Right (b): Convex profile $V(x)$ compared with its secant line through $a$ and $b$, forcing $(V - sx - d) D \ge 0$ everywhere.\label{fig:intro_secant}](../figures/fig2_eigenmodes_secant.png){width=88%}

<!-- audio-description
Figure 1 shows two side-by-side panels for p = 3 and V(x) = 50 x^2. Panel (a) plots the signed density D(x) with positive left and right lobes shaded green and the middle negative lobe [a, b] shaded vermilion. Panel (b) plots the convex parabola V(x) and its dashed vermilion secant line passing through (a, V(a)) and (b, V(b)), showing V below the secant on [a, b] and above the secant outside.
-->

This nodal secant mechanism governs all exponents $1 < p < \infty$ uniformly, focusing attention on the straight-ramp family $c x$ alone. Next we examine what happens along that one-parameter family for the classical string $p = 2$.

# The dip below the infinite-ramp limit {#sec.dip}

For the classical linear string ($p = 2$), the straight ramp equation $-u'' + c x u = \lambda u$ reduces by rescaling to the Airy differential equation on a finite interval of length $T = c^{1/3}$. As the slope $c$ grows without bound, the free right boundary recedes to infinity and the rescaled eigenvalues $E_j = \lambda_j/T^2$ approach the Dirichlet half-line Airy zeros $a_1 \approx 2.3381$ and $a_2 \approx 4.0879$, whose ratio is $a_2/a_1 \approx 1.7484$.

Does the ratio $R_2(c x)$ drop monotonically all the way down to $1.7484$ as $c \to \infty$? No! At large finite $T$, the Neumann condition $u'(T) = 0$ relaxes both rescaled eigenvalues slightly *below* the half-line Airy values, and the second mode feels the distant boundary exponentially more strongly than the first. Because the numerator drops faster than the denominator, $R_2(c x)$ approaches $a_2/a_1$ **from below**, forcing attainment of a global infimum $C_2 < a_2/a_1$ at at least one finite positive slope $c_* > 0$ (numerically a stationary candidate occurs at $c_{\mathrm{stat}} \approx 63.87$, $R_2(c_{\mathrm{stat}} x) \approx 1.6542$), as shown in Figure \ref{fig:intro_dip}.

![Left (a): Ratio $R_2(cx)$ versus linear slope $c$, dipping strictly below the dashed half-line Airy limit $a_2/a_1 \approx 1.7484$ to reach the numerical stationary candidate $c_{\mathrm{stat}} \approx 63.87$, $R_2 \approx 1.6542$ before rising back toward the limit. Right (b): Log-scale decay of the boundary shifts $\lvert E_j(T) - a_j\rvert$, confirming exponential dominance of the second mode ($j = 2$).\label{fig:intro_dip}](../figures/fig1_airy_dip.png){width=98%}

<!-- audio-description
Figure 2 has two panels. Panel (a) shows R_2(c x) (vertical axis clipped at 5.2) dropping below the dashed grey Airy limit line at 1.7484 to pass through the marked vermilion stationary candidate at c_stat = 63.87 and R_2 = 1.6542 before rising back toward the limit. Panel (b) plots the log-scale shift magnitudes |E_j(T) - a_j| against T = c^(1/3), showing the j = 2 curve well above the j = 1 curve.
-->

Because the curve dips strictly below $a_2/a_1$ at finite slope and approaches the limit from below as $c \to \infty$, the infimum is necessarily attained at a finite positive slope rather than escaping to infinity.

# Scope {#sec.scope}

The linear reduction covers $1 < p < \infty$ on $[0, 1]$ with mixed Dirichlet-Neumann boundary conditions and nonnegative increasing convex potentials satisfying $V(0) = 0$, while the finite-slope sub-Airy dip theorem establishes attainment and strict sub-Airy separation for $p = 2$ without claiming uniqueness of the minimizing slope. Pure Dirichlet or pure Neumann boundary conditions, nonconvex potentials, potentials with $V(0) \neq 0$, and higher-dimensional domains lie outside the scope of this work.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to M. S. Ashbaugh and R. D. Benguria, whose analysis of Schrödinger eigenvalue ratios in *Optimal bounds for ratios of eigenvalues of one-dimensional Schrödinger operators with Dirichlet boundary conditions and positive potentials* [AB89], introduced the ratio framework on which the comparison studied here is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.paper .unnumbered}

For complete proofs, the Lean 4 formalization, the zero-libm IEEE-754 C99 interval certifier, and pure-Python shooting checks, see the accompanying research paper, *All-p Linear-Potential Reduction and Strict Finite-Slope Sub-Airy Dip for Mixed Dirichlet-Neumann Convex Potentials*, archived in the same repository.

# References {#sec.refs .unnumbered}

- **[AB89]** M. S. Ashbaugh, R. D. Benguria, *Optimal bounds for ratios of eigenvalues of one-dimensional Schrödinger operators with Dirichlet boundary conditions and positive potentials*, Comm. Math. Phys. **124** (1989), no. 3, 403-415, doi:10.1007/BF01219657.
- **[CH10]** D.-Y. Chen, M.-J. Huang, *Dirichlet operators with convex potentials on the half-line*, Acta Math. Hungar. **130** (2011), no. 1-2, 195-201, doi:10.1007/s10474-010-0009-7.
