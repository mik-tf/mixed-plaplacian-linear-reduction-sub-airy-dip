---
title: "All-p Linear-Potential Reduction and Strict Finite-Slope Sub-Airy Dip for Mixed Dirichlet-Neumann Convex Potentials"
description: "For every p strictly between 1 and infinity, the mixed Dirichlet-Neumann p-Laplacian ratio R_p(V) on the unit interval for any nonnegative increasing convex V with V(0) = 0 is bounded below by inf R_p(cx) over c at least 0, strictly for nonlinear V. For p = 2, attainment occurs at a finite positive slope strictly below the half-line Airy limit a_2/a_1."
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
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
header_title: "Mixed p-Laplacian linear reduction and sub-Airy dip"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** For $1 < p < \infty$, consider the one-dimensional $p$-Laplacian eigenvalue problem $-(\lvert u'\rvert^{p-2} u')' + V(x)\lvert u\rvert^{p-2} u = \lambda \lvert u\rvert^{p-2} u$ on $[0, 1]$ with mixed Dirichlet-Neumann boundary conditions $u(0) = 0$ and $u'(1) = 0$, where $V \in C([0, 1])$ is nonnegative, increasing, and convex with $V(0) = 0$. We prove that the eigenvalue ratio $R_p(V) := \lambda_{2,p}(V)/\lambda_{1,p}(V)$ satisfies $R_p(V) \ge C_p := \inf_{c \ge 0} R_p(cx)$, with strict inequality for every nonlinear $V$ and without requiring uniqueness of a minimizing linear slope. The proof combines a regular unit $p$-sine Prüfer variational formula, strict monotonicity of $v/u$ derived from lobe-wise Riccati comparison, a convex homotopy with a uniform large-slope escape bound, a forced right positive lobe of the perturbation density, and a secant sign contradiction. For $p = 2$, exact Airy determinant asymptotics show that $C_2$ is attained at a finite positive slope $c_* > 0$ (numerically $c_{\mathrm{stat}} \approx 63.87462485$, $R_2(c_{\mathrm{stat}} x) \approx 1.654198555352$) strictly below the Dirichlet half-line Airy ratio $a_2/a_1 \approx 1.748401046865$, with equality if and only if $V(x) = cx$ for a minimizing slope $c$. The algebraic and sign-order assembly steps are formalized in Lean 4 on Mathlib v4.36.0 (`MixedPlapAiry.Basic`, zero `sorry`, standard axioms only), alongside a zero-libm IEEE-754 C99 interval certifier for the sub-Airy dip and high-precision shooting checks.

**Keywords.** $p$-Laplacian eigenvalues, eigenvalue ratio, mixed Dirichlet-Neumann boundary conditions, convex potentials, Airy functions, Prüfer coordinates.

**MSC 2020.** 34L15 (primary); 34B24, 35P15, 35J92 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25823440](https://doi.org/10.5281/zenodo.25823440). Preprint. CC BY 4.0.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## The mixed eigenvalue problem {#sec.question}

For a real exponent $1 < p < \infty$ and a continuous potential $V \in C([0, 1])$, consider the one-dimensional $p$-Laplacian eigenvalue problem on the unit interval $[0, 1]$:
$$-\big(\phi_p(u')\big)' + V(x)\,\phi_p(u) = \lambda\,\phi_p(u), \qquad u(0) = 0, \quad u'(1) = 0, \tag{1}$$
where $\phi_p(s) := \lvert s\rvert^{p-2} s$ for $s \neq 0$ and $\phi_p(0) = 0$. Let $W^{1,p}_{\{0\}}(0, 1) := \{u \in W^{1,p}(0, 1) : u(0) = 0\}$, and define the Rayleigh quotient
$$\mathcal{Q}_{p, V}[u] := \frac{\int_0^1 \big(\lvert u'\rvert^p + V(x)\lvert u\rvert^p\big)\,dx}{\int_0^1 \lvert u\rvert^p\,dx}, \qquad u \in W^{1,p}_{\{0\}}(0, 1) \setminus \{0\}.$$
The first two variational eigenvalues $\lambda_{1,p}(V) < \lambda_{2,p}(V)$ of (1) are simple and well-defined: $\lambda_{1,p}(V) = \inf_{u \neq 0} \mathcal{Q}_{p,V}[u]$ is attained by a unique positive $L^p$-normalized eigenfunction $u > 0$ on $(0, 1]$ with $u'(0) > 0$ (studied in the mixed setting in [CWZ15]), while $\lambda_{2,p}(V)$ is characterized by the Ljusternik-Schnirelmann min-max principle over symmetric compact subsets of the unit sphere in $W^{1,p}_{\{0\}}(0, 1)$ of Krasnoselskii genus at least $2$ and equals the unique eigenvalue whose eigenfunction $v$ has exactly one interior zero $x_0 \in (0, 1)$ (matching the one-dimensional $p$-Laplacian nodal and variational framework of [DEM89; YZ11]). Indeed, for any shooting eigenfunction $v$ at eigenvalue $\lambda_2$ with single interior zero $x_0$, the restrictions $v_1 := v\mathbf{1}_{[0, x_0]}$ and $v_2 := v\mathbf{1}_{[x_0, 1]}$ span a two-dimensional cone whose intersection with the $W^{1,p}_{\{0\}}(0, 1)$ unit sphere, $\{(\alpha v_1 + \beta v_2)/\|\alpha v_1 + \beta v_2\|_{W^{1,p}} : \lvert\alpha\rvert^p + \lvert\beta\rvert^p = 1\}$, is a compact symmetric $S^1$-manifold of genus $2$ on which homogeneity gives $\mathcal{Q}_{p,V} \equiv \lambda_2$; conversely, by Borsuk-Ulam, any compact symmetric set of genus at least $2$ contains a nonzero $w$ with $w(x_0) = 0$, and domain monotonicity against the positive nodal ground states on $(0, x_0)$ (Dirichlet) and $(x_0, 1)$ (mixed Dirichlet-Neumann) yields $\mathcal{Q}_{p,V}[w] \ge \lambda_2$. For $V \ge 0$, $\lambda_{1,p}(V) > 0$ because $u(0) = 0$ excludes constant modes. We study the eigenvalue ratio
$$R_p(V) := \frac{\lambda_{2,p}(V)}{\lambda_{1,p}(V)} > 1.$$

At $V \equiv 0$, the exact eigenfunctions are shifted $p$-sine functions $S_p(\frac{\pi_p}{2} x)$ and $S_p(\frac{3\pi_p}{2} x)$, where $\pi_p := 2\pi / (p \sin(\pi/p))$, giving $\lambda_{1,p}(0) = (p - 1)(\pi_p/2)^p$, $\lambda_{2,p}(0) = (p - 1)(3\pi_p/2)^p$, and $R_p(0) = 3^p$. In particular, $R_2(0) = 9$.

We restrict attention to the convex cone of admissible potentials
$$\mathcal{K} := \big\{V \in C([0, 1]) : V \ge 0,\; V \text{ is nondecreasing and convex on } [0, 1],\; V(0) = 0\big\}.$$
Notice that nonnegativity, convexity, and $V(0) = 0$ already imply that $V$ is nondecreasing (for $0 < x < y \le 1$, $V(x)/x \le V(y)/y$ gives $V(x) \le (x/y)V(y) \le V(y)$).

## Main results {#sec.results}

Our first theorem reduces the global minimization of $R_p(V)$ over the infinite-dimensional cone $\mathcal{K}$ to the one-parameter linear family $V_c(x) = c x$ ($c \ge 0$) for every $1 < p < \infty$, and proves strict inequality for every nonlinear potential in $\mathcal{K}$.

```{=latex}
\begin{theorem}[All-$p$ linear-potential reduction]\label{thm:reduction}
```

Let $1 < p < \infty$ and let $V \in \mathcal{K}$. Then
$$R_p(V) \ge C_p := \inf_{c \ge 0} R_p(cx),$$
and $R_p(V) > C_p$ strictly whenever $V$ is not linear on $[0, 1]$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.reduction
label: PROVED
-->

Notice that Theorem \ref{thm:reduction} requires no uniqueness assertion about the scalar minimization $C_p = \inf_{c \ge 0} R_p(cx)$: even if $R_p(cx)$ had multiple minimizing slopes, no nonlinear potential in $\mathcal{K}$ can attain or fall below $C_p$.

Our second theorem resolves the linear family at $p = 2$ via the exact Airy determinant, showing that the infimum $C_2$ is not pushed to the large-slope half-line limit $c \to \infty$ (unlike symmetric single-well gaps or full Dirichlet problems) and is instead attained at a finite positive slope $c_* > 0$ strictly below the half-line Dirichlet Airy ratio. Let $0 < a_1 < a_2 < \dots$ denote the positive zeros of $\mathrm{Ai}(-z) = 0$, so that $a_j > 0$ are the Dirichlet eigenvalues of $-y'' + z y = E y$ on $[0, \infty)$ with $y(0) = 0$.

```{=latex}
\begin{theorem}[Finite-slope sub-Airy dip for $p = 2$]\label{thm:airy_dip}
```

For $p = 2$, the infimum $C_2 = \inf_{c \ge 0} R_2(cx)$ is attained at a finite positive slope $c_* > 0$ and satisfies the strict sub-Airy inequality
$$C_2 < \frac{a_2}{a_1} \approx 1.748401046865$$
(numerically, a stationary candidate at $c_{\mathrm{stat}} \approx 63.87462485$ gives $R_2(c_{\mathrm{stat}} x) \approx 1.654198555352$, while rigorous C99 intervals certify $R_2(64x) < 1.680822 < 1.747327 < a_2/a_1$). Consequently, for every $V \in \mathcal{K}$, $R_2(V) \ge C_2$, with equality if and only if $V(x) = cx$ for a minimizing slope $c > 0$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.airy_dip
label: PROVED
-->

Figure \ref{fig:airy_dip} illustrates the finite-slope sub-Airy dip of $R_2(cx)$ in Theorem \ref{thm:airy_dip} alongside the Airy asymptotic mechanism driving it from below.

![Left (a): Exact Airy-determinant ratio $R_2(cx)$ as a function of linear slope $c$, descending from $R_2(0) = 9$ (vertical axis clipped at $5.2$ for resolution) through the numerical stationary candidate $R_2(c_{\mathrm{stat}} x) \approx 1.6542$ at $c_{\mathrm{stat}} \approx 63.87$ inside the shaded sub-Airy regime below the half-line limit $a_2/a_1 \approx 1.7484$. Right (b): Log-scale comparison of exact eigenvalue shifts $\lvert E_j(T) - a_j\rvert$ ($T = c^{1/3}$) against the asymptotic formula (14), showing rapid exponential dominance of the second shift ($j = 2$) over the first ($j = 1$) as $T$ increases.\label{fig:airy_dip}](figures/fig1_airy_dip.png){width=98%}

<!-- audio-description
Figure 1 has two side-by-side panels. Panel (a) plots R_2(c x) against slope c from 0 to 300 (vertical axis clipped at 5.2) as a solid blue curve that drops steeply, dips below the horizontal dashed grey line at a_2/a_1 = 1.7484 across a shaded green sub-Airy region, passes through the marked vermilion stationary candidate at c_stat = 63.87 and R_2 = 1.6542, and rises monotonically back toward the dashed line from below. Panel (b) plots |E_j(T) - a_j| on a logarithmic vertical scale against T = c^(1/3) from 3.5 to 7.0, showing the j = 2 exact points and solid vermilion asymptotic curve lying strictly above the j = 1 exact points and dashed blue asymptotic curve with widening exponential separation as T increases.
-->

Both mechanisms illustrated in Figure \ref{fig:airy_dip} depend essentially on the asymmetry between the left Dirichlet wall and the right Neumann endpoint. Turning next to the classical literature clarifies how mixed boundary conditions diverge from Dirichlet and symmetric single-well comparisons.

## Relation to prior work {#sec.prior}

Classical eigenvalue ratio bounds for one-dimensional Schrödinger operators originate with Ashbaugh and Benguria [AB89; AB93], who established optimal upper bounds $R_2 \le 4$ for nonnegative Dirichlet potentials and ratio inequalities for Sturm-Liouville operators, alongside their lower bound for symmetric single-well gaps [AB89b]. Subsequent extensions cover single-well Schrödinger ratios [HK05], monotonicity of half-line Dirichlet eigenvalue gaps under boundary translation for convex potentials [CH10], Robin fundamental gaps [ACH20], $p$-Laplacian nodal theory and weak-topology potential differentiability [DEM89; YZ11], and variational characterizations of mixed principal $p$-Laplacian eigenvalues [CWZ15]. For symmetric potentials under full Dirichlet ($u(0) = u(1) = 0$) or symmetric single-well conditions, reflection commutes with the operator and constrains the extremal profile. Under mixed boundary conditions $u(0) = 0$ and $u'(1) = 0$, reflection symmetry is broken: pushing mass toward the Neumann boundary $x = 1$ alters the two modes asymmetrically, generating both the all-$p$ convex linear reduction of Theorem \ref{thm:reduction} and the strict finite-slope sub-Airy dip of Theorem \ref{thm:airy_dip}.

# Unit $p$-sine Prüfer differentiability {#sec.prufer}

## Regular angle flow {#sec.angle}

Fix $1 < p < \infty$ and let $S = S_p \in C^1(\mathbb{R})$ be the unit $p$-sine solving
$$-\big(\phi_p(S')\big)' = (p - 1)\phi_p(S), \qquad S(0) = 0, \quad S'(0) = 1, \qquad \lvert S(\theta)\rvert^p + \lvert S'(\theta)\rvert^p = 1. \tag{2}$$
Notice that $S$ is periodic with half-period $\pi_p = 2\pi / (p \sin(\pi/p))$, vanishes at integer multiples of $\pi_p$, and satisfies $S'(\theta) = 0$ at odd multiples of $\pi_p/2$. For any continuous potential $V \in C([0, 1])$ and eigenfunction $w$ of (1) with eigenvalue $\lambda$ ($w(0) = 0$, $w'(0) > 0$), consider the map $\Psi(r, \theta) := (r S(\theta), r^{p-1}\phi_p(S'(\theta)))$ from $(0, \infty) \times \mathbb{R}$ onto $\mathbb{R}^2 \setminus \{(0, 0)\}$. Because $S \in C^1(\mathbb{R})$ and $\partial_\theta(\phi_p(S'(\theta))) = -(p - 1)\phi_p(S(\theta))$ by (2), $\Psi$ is $C^1$ everywhere with nonvanishing Jacobian determinant
$$\det D\Psi(r, \theta) = -(p - 1)r^{p-1}\big(\lvert S(\theta)\rvert^p + \lvert S'(\theta)\rvert^p\big) = -(p - 1)r^{p-1} < 0.$$
Since $(w, \phi_p(w')) \in C^1([0, 1]; \mathbb{R}^2 \setminus \{(0, 0)\})$ (no nontrivial solution can vanish together with its derivative at a point, as Gronwall/ODE uniqueness forces $r(x) = (\lvert w(x)\rvert^p + \lvert w'(x)\rvert^p)^{1/p} > 0$), lifting $(w(x), \phi_p(w'(x))) = \Psi(r(x), \theta(x))$ continuously from $\theta(0) = 0$, $r(0) = w'(0) > 0$ yields globally defined functions $r, \theta \in C^1([0, 1])$ satisfying
$$w(x) = r(x)\, S(\theta(x)), \qquad w'(x) = r(x)\, S'(\theta(x)). \tag{3}$$

```{=latex}
\begin{lemma}[Regular Prüfer system and variational derivative]\label{lem:prufer}
```

Let $1 < p < \infty$ and let $V, W \in C([0, 1])$ satisfy $\lambda_{1,p}(V) > 0$. On $[0, 1]$, the Prüfer variables (3) for potential $V$ satisfy
$$\theta'(x) = 1 + (b(x) - 1)\lvert S(\theta(x))\rvert^p, \qquad \frac{r'(x)}{r(x)} = (1 - b(x))\phi_p(S(\theta(x))) S'(\theta(x)), \tag{4}$$
where $b(x) := (\lambda - V(x))/(p - 1)$. The right-hand side of the angle equation is $C^1$ in $\theta$ on $\mathbb{R}$. Consequently, along $V_t := V + t W$ (for $\lvert t\rvert$ sufficiently small so that $\lambda_{1,p}(V_t) > 0$), each simple eigenvalue branch $\lambda_{k,p}(V_t)$ ($k \in \{1, 2\}$) is $C^1$ in $t$, and for the $L^p$-normalized modes $u > 0$ and $v$ of $V$ ($\|u\|_p = \|v\|_p = 1$),
$$\lambda_{1,p}(V)\,\frac{d}{dt} R_p(V + t W)\Big|_{t=0} = \int_0^1 W(x) D(x)\,dx, \qquad D(x) := \lvert v(x)\rvert^p - R_p(V)\lvert u(x)\rvert^p, \tag{5}$$
with total mass $\int_0^1 D(x)\,dx = 1 - R_p(V) < 0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.prufer
label: PROVED
-->

*Proof.* Differentiating $w = r S(\theta)$ and setting the result equal to $r S'(\theta)$ gives $r' S(\theta) + r S'(\theta)(\theta' - 1) = 0$. Differentiating $\phi_p(w') = r^{p-1}\phi_p(S'(\theta))$ and substituting (1) and (2) gives $(p - 1) r^{p-2} r' \phi_p(S'(\theta)) - (p - 1) r^{p-1} \phi_p(S(\theta))\theta' = -(p - 1) b(x) r^{p-1} \phi_p(S(\theta))$. Dividing the two equations by $r$ and $(p - 1) r^{p-1}$ yields
$$\frac{r'}{r} S + S'(\theta' - 1) = 0, \qquad \frac{r'}{r}\phi_p(S') + (b - \theta')\phi_p(S) = 0.$$
Multiplying the first by $\phi_p(S')$, multiplying the second by $S$, subtracting, and using $\lvert S\rvert^p + \lvert S'\rvert^p = 1$ yields $\theta' = 1 + (b - 1)\lvert S(\theta)\rvert^p$. Substituting back into the first equation yields $r'/r = (1 - b)\phi_p(S)S'$. Because $S \in C^1(\mathbb{R})$ and $p > 1$, the derivative $\frac{d}{d\theta}\lvert S(\theta)\rvert^p = p\phi_p(S(\theta))S'(\theta)$ is continuous on $\mathbb{R}$ even at turning points where $S'(\theta) = 0$, so the $\theta$-equation has a $C^1$ right-hand side in $\theta$ and depends smoothly on $(\lambda, t)$ along $b_t(x) := (\lambda - V_t(x))/(p - 1)$ (note $b_0 = b$).

Let $\theta(x; \lambda, t)$ solve (4) (with $b_t$ replacing $b$) and $\theta(0; \lambda, t) = 0$ for potential $V_t = V + t W$. An eigenvalue $\lambda_{k,p}(V_t)$ ($k \in \{1, 2\}$) is characterized by $\theta(1; \lambda, t) = (k - \frac{1}{2})\pi_p$. Differentiating with respect to $\lambda$ at fixed $t$ gives $(\partial_\lambda \theta)' = \frac{1}{p-1}\lvert S(\theta)\rvert^p + (b_t - 1)p\phi_p(S(\theta))S'(\theta)\partial_\lambda \theta = \frac{1}{p-1}\lvert S(\theta)\rvert^p - p \frac{r'}{r}\partial_\lambda \theta$. Multiplying by the integrating factor $r^p$ produces
$$\big(r^p \partial_\lambda \theta\big)' = \frac{1}{p - 1}\lvert w\rvert^p, \qquad r(1)^p \partial_\lambda \theta(1; \lambda, t) = \frac{1}{p - 1}\int_0^1 \lvert w(x)\rvert^p\,dx > 0.$$
By the implicit function theorem, $\lambda_{k,p}(V_t)$ is $C^1$ in $t$. Differentiating (4) with respect to $t$ along $\lambda = \lambda_{k,p}(V_t)$ gives $\big(r^p \dot{\theta}\big)' = \frac{\dot{\lambda}_{k,p} - W}{p - 1}\lvert w_k\rvert^p$. Since $\theta(0) = 0$ and $\theta(1) = (k - \frac{1}{2})\pi_p$ are fixed for all $t$, $\dot{\theta}(0) = \dot{\theta}(1) = 0$. Integrating over $[0, 1]$ gives
$$\dot{\lambda}_{k,p}(V) = \frac{\int_0^1 W(x)\lvert w_k(x)\rvert^p\,dx}{\int_0^1 \lvert w_k(x)\rvert^p\,dx}.$$
Applying the quotient rule to $R_p = \lambda_{2,p}/\lambda_{1,p}$ with $L^p$-normalized modes $u, v$ and $\lambda_{1,p}(V) > 0$ yields (5), and $\int_0^1 D(x)\,dx = \int_0^1 \lvert v\rvert^p\,dx - R_p(V)\int_0^1 \lvert u\rvert^p\,dx = 1 - R_p(V) < 0$. $\square$

# Lobe Riccati monotonicity and nodal structure of $D$ {#sec.riccati}

To determine the sign structure of $D = \lvert v\rvert^p - R_p\lvert u\rvert^p$, we study the ratio $f := v / u$ on $(0, 1]$ via the Riccati logarithmic variable
$$z_w(x) := \phi_p\!\left(\frac{w'(x)}{w(x)}\right) = \frac{\phi_p(w'(x))}{\phi_p(w(x))}$$
on each open lobe where $w \neq 0$.

```{=latex}
\begin{lemma}[Strict monotonicity of $v/u$ and nodal structure of $D$]\label{lem:riccati}
```

Let $1 < p < \infty$, let $W \in C([0, 1])$ satisfy $\lambda_{1,p}(W) > 0$, and let $u > 0$ and $v$ be the first two $L^p$-normalized eigenfunctions of (1) with potential $W$, oriented so that $u'(0) > 0$ and $v'(0) > 0$, with $v$ having a unique interior zero $x_0 \in (0, 1)$ ($v > 0$ on $(0, x_0)$ and $v < 0$ on $(x_0, 1]$). Then:
1. $f := v / u$ is strictly decreasing on $(0, 1]$, with finite positive right limit $f(0^+) = v'(0)/u'(0) > 0$, $f(x_0) = 0$, and $f(1) < 0$.
2. There exist $0 \le a \le x_0 < b \le 1$ with $a < b$ such that $D(x) \le 0$ on $[a, b]$ (strictly negative on $(a, b)$) and $D(x) \ge 0$ on $[0, a) \cup (b, 1]$ (strictly positive on $(0, a)$ when $a > 0$, and on $(b, 1]$ when $b < 1$).

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.riccati
label: PROVED
-->

*Proof of Lemma \ref{lem:riccati}.* On any open subinterval where an eigenfunction $w$ (with eigenvalue $\lambda$) is nonzero, $z_w = \phi_p(w')/\phi_p(w)$ is $C^1$ and obeys
$$z_w' = \frac{(\phi_p(w'))'}{\phi_p(w)} - \frac{\phi_p(w')(p-1)\lvert w\rvert^{p-2} w'}{\phi_p(w)^2} = W(x) - \lambda - (p - 1)\lvert z_w\rvert^{p/(p-1)}. \tag{6}$$
Near $x = 0^+$, put $\alpha := w'(0) > 0$, so $w(x) = \alpha x(1 + o(1))$. Integrating $(\phi_p(w'))' = (W - \lambda)\phi_p(w)$ from $0$ to $x$ gives $\phi_p(w'(x)) = \alpha^{p-1}\big(1 + \frac{W(0) - \lambda}{p} x^p + o(x^p)\big)$, hence $w'(x)/\alpha = 1 + \frac{W(0) - \lambda}{p(p-1)} x^p + o(x^p)$. Integrating once more yields $w(x) = \alpha x\big(1 + \frac{W(0) - \lambda}{p(p-1)(p+1)} x^p + o(x^p)\big)$, so $\phi_p(w(x)) = \alpha^{p-1} x^{p-1}\big(1 + \frac{W(0) - \lambda}{p(p+1)} x^p + o(x^p)\big)$. Dividing gives the uniform left-lobe expansion
$$z_w(x) = x^{1-p} + \frac{W(0) - \lambda}{p + 1} x + o(x) \qquad (x \to 0^+). \tag{7}$$
Because $\lambda_2 > \lambda_1$, (7) implies $z_v(x) - z_u(x) = -\frac{\lambda_2 - \lambda_1}{p+1} x + o(x) < 0$ for all sufficiently small $x > 0$. By (6), at any crossing $x_* \in (0, x_0)$ where $z_v(x_*) = z_u(x_*)$, one would have $(z_v - z_u)'(x_*) = -(\lambda_2 - \lambda_1) < 0$, which forbids an upward crossing from $z_v < z_u$ to $z_v \ge z_u$. Therefore $z_v < z_u$ throughout $(0, x_0)$. Since $\phi_p$ is strictly increasing, $v'/v < u'/u$ on $(0, x_0)$, so $(v/u)' = \frac{v}{u}(\frac{v'}{v} - \frac{u'}{u}) < 0$ on $(0, x_0)$.

On the right lobe $(x_0, 1]$, both $u'(1) = 0$ and $v'(1) = 0$, so $z_v(1) = z_u(1) = 0$. By (6), $(z_v - z_u)'(1) = -(\lambda_2 - \lambda_1) < 0$, so $z_v(x) > z_u(x)$ for $x < 1$ sufficiently close to $1$. At the largest $x_* \in (x_0, 1)$ where $z_v(x_*) = z_u(x_*)$, if any existed, $z_v > z_u$ on $(x_*, 1)$ would force $(z_v - z_u)'(x_*) \ge 0$, contradicting $(z_v - z_u)'(x_*) = -(\lambda_2 - \lambda_1) < 0$. Hence $z_v > z_u$ on all of $(x_0, 1)$, so $v'/v > u'/u$ there. Because $v < 0 < u$ on $(x_0, 1)$, the prefactor $v/u$ is negative and therefore $(v/u)' = \frac{v}{u}(\frac{v'}{v} - \frac{u'}{u}) < 0$ on $(x_0, 1)$ as well. At $x = x_0$, $f(x_0) = 0$ and $v'(x_0) < 0$ (since $v > 0$ on $(0, x_0)$ and $v < 0$ on $(x_0, 1]$, while the Prüfer amplitude satisfies $r(x_0) = \lvert v'(x_0)\rvert > 0$), so $f$ is continuous and strictly decreasing on $(0, 1]$, with $f(0^+) = v'(0)/u'(0) > 0$.

For part 2, write $D(x) = (\lvert f(x)\rvert^p - R_p(W))\lvert u(x)\rvert^p$ on $(0, 1]$. Since $f$ is strictly decreasing from $f(0^+) > 0$ through $f(x_0) = 0$ to $f(1) < 0$, the function $\lvert f(x)\rvert^p$ is strictly decreasing on $(0, x_0]$ and strictly increasing on $[x_0, 1]$. In particular $D < 0$ on an open neighborhood of $x_0$, and $\lvert f\rvert^p - R_p(W)$ has at most one zero $a \in (0, x_0)$ (set $a := 0$ if $f(0^+)^p \le R_p(W)$) and at most one zero $b \in (x_0, 1]$ (set $b := 1$ if $\lvert f(1)\rvert^p \le R_p(W)$). This yields $0 \le a \le x_0 < b \le 1$ with the claimed signs. $\square$

# Linear-potential reduction for all $p$ {#sec.reduction}

## Convex homotopy and uniform escape bound {#sec.homotopy}

Fix $1 < p < \infty$ and an admissible nonlinear potential $V \in \mathcal{K}$. To compare $R_p(V)$ against $C_p = \inf_{c \ge 0} R_p(cx)$, introduce the two-parameter continuous family
$$\Phi(c, t) := R_p(c x + t V), \qquad (c, t) \in [0, \infty) \times [0, 1]. \tag{8}$$
The key obstacle in minimizing $\Phi$ on the unbounded strip $[0, \infty) \times [0, 1]$ is potential escape $c \to \infty$. The next lemma blocks any escape strictly below $C_p$ uniformly in $t \in [0, 1]$.

```{=latex}
\begin{lemma}[Uniform escape bound]\label{lem:escape}
```

For every $V \in \mathcal{K}$, $c > 0$, and $t \in [0, 1]$,
$$R_p(c x + t V) \ge \frac{C_p}{1 + V(1)/c}. \tag{9}$$
Consequently, if $\inf_{c \ge 0,\, t \in [0, 1]} \Phi(c, t) < C_p$, then $\Phi$ attains its global minimum at some $(c_0, t_0) \in [0, \infty) \times (0, 1]$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.escape
label: PROVED
-->

*Proof.* Because $V \in \mathcal{K}$ is convex with $V(0) = 0$, $0 \le V(x) \le V(1) x$ for all $x \in [0, 1]$. Thus $c x \le c x + t V(x) \le (c + V(1)) x = (1 + V(1)/c) c x$ pointwise on $[0, 1]$. By monotonicity of the Rayleigh quotient $\mathcal{Q}_{p, W}[w]$ with respect to $W$ and the Ljusternik-Schnirelmann min-max characterization of $\lambda_{1,p}$ and $\lambda_{2,p}$,
$$\lambda_{1,p}(c x + t V) \le \lambda_{1,p}\big((1 + V(1)/c) c x\big) \le \left(1 + \frac{V(1)}{c}\right)\lambda_{1,p}(c x),$$
since $\mathcal{Q}_{p, K W}[w] \le K \mathcal{Q}_{p, W}[w]$ for $K := 1 + V(1)/c \ge 1$ (as $\lvert w'\rvert^p \ge 0$), and similarly $\lambda_{2,p}(c x) \le \lambda_{2,p}(c x + t V)$. Since $C_p \lambda_{1,p}(cx) \le \lambda_{2,p}(cx)$, the algebraic implication `escape_bound` (verified in Lean 4, Section \ref{sec.lean}) gives
$$\frac{C_p}{1 + V(1)/c} \le \frac{\lambda_{2,p}(cx + tV)}{\lambda_{1,p}(cx + tV)} = R_p(cx + tV).$$
If $\mu := \inf \Phi < C_p$, choose $M > 0$ so large that $C_p / (1 + V(1)/c) > (\mu + C_p)/2$ for all $c > M$. Continuity of $(c, t) \mapsto R_p(cx + tV)$ on the compact rectangle $[0, M] \times [0, 1]$ (by implicit-function continuity from Lemma \ref{lem:prufer}) then guarantees attainment at some $(c_0, t_0) \in [0, M] \times [0, 1]$. Here $t_0 > 0$ because $\Phi(c_0, 0) = R_p(c_0 x) \ge C_p > \mu$. $\square$

## Forced right lobe and secant contradiction {#sec.secant}

We now complete the proof of Theorem \ref{thm:reduction}.

*Proof of Theorem \ref{thm:reduction}.* Suppose for contradiction that there exists a nonlinear $V \in \mathcal{K}$ with $R_p(V) \le C_p$. Set $\mu := \inf_{c \ge 0,\, t \in [0, 1]} \Phi(c, t)$, so $\mu \le \Phi(0, 1) = R_p(V) \le C_p$. If $\mu < C_p$, Lemma \ref{lem:escape} yields a minimizer $(c_0, t_0) \in [0, \infty) \times (0, 1]$ of $\Phi$. If instead $\mu = C_p$, then $\Phi(0, 1) = R_p(V) = C_p = \mu$, so $(c_0, t_0) := (0, 1)$ already attains the global minimum $\mu$ on $[0, \infty) \times [0, 1]$ with $t_0 = 1 > 0$.

In either case, at the minimizer $(c_0, t_0)$ with $c_0 \ge 0$ and $t_0 \in (0, 1]$, perturbations increasing $c$ ($c_0 + \varepsilon$, $\varepsilon > 0$) and decreasing $t$ ($t_0 - \varepsilon$, $\varepsilon > 0$) are admissible in $[0, \infty) \times [0, 1]$. Applying Lemma \ref{lem:prufer} to $W_0 := c_0 x + t_0 V$ gives
$$\begin{aligned}
X &:= \int_0^1 x\,D(x)\,dx \ge 0, \qquad Y := \int_0^1 V(x)\,D(x)\,dx \le 0,\\
M &:= \int_0^1 D(x)\,dx = 1 - R_p(W_0) < 0.
\end{aligned} \tag{10}$$
By Lemma \ref{lem:riccati}, $D$ has crossings $0 \le a \le x_0 < b \le 1$ with $D \le 0$ on $[a, b]$ (strictly negative on $(a, b)$) and $D \ge 0$ on $[0, a) \cup (b, 1]$.

First, we claim $b < 1$, i.e. there is a nontrivial right positive lobe. Indeed, if $b = 1$, then $D(x) \ge 0$ on $[0, a]$ and $D(x) \le 0$ on $[a, 1]$ (strictly negative on $(a, 1)$), so $(x - a) D(x) \le 0$ everywhere on $[0, 1]$ and strictly negative on $(a, 1)$. Integrating gives $X - a M = \int_0^1 (x - a) D(x)\,dx < 0$, so $X < a M$, contradicting $a \ge 0, M < 0, X \ge 0$ (Lean 4 theorem `right_lobe_forced`). Thus $0 \le a < b < 1$.

Now let $\ell(x) := s x + d$ be the secant line of $V$ passing through $(a, V(a))$ and $(b, V(b))$:
$$s := \frac{V(b) - V(a)}{b - a}, \qquad d := V(a) - s a.$$
Because $V \in \mathcal{K}$ is nondecreasing, convex, and satisfies $V(0) = 0$:
1. $s \ge 0$ since $V(b) \ge V(a)$ and $b > a$;
2. $d \le 0$: if $a = 0$ then $d = V(0) = 0$, while if $a > 0$, convexity on $0 < a < b$ implies $\frac{V(a) - V(0)}{a - 0} \le \frac{V(b) - V(a)}{b - a} = s$, hence $d = V(a) - s a \le 0$;
3. By convexity of $V$, $V(x) \le s x + d$ for $x \in [a, b]$ and $V(x) \ge s x + d$ for $x \in [0, a] \cup [b, 1]$.

Combining these inequalities with the signs of $D$ gives $(V(x) - s x - d) D(x) \ge 0$ for every $x \in [0, 1]$ (Lean 4 theorem `secant_sign`). Furthermore, by Lemma \ref{lem:riccati}, the zero set of $D$ on $[0, 1]$ is contained in $\{0, a, b\}$ (in fact $D(x) \neq 0$ for every $x \in (0, 1) \setminus \{a, b\}$: $D > 0$ on $(0, a)$ when $a > 0$, $D < 0$ on $(a, b)$, and $D > 0$ on $(b, 1]$). Because $V$ is nonlinear and continuous on $[0, 1]$, $V - s x - d$ is not identically zero on $[0, 1]$, so by continuity there is a nonempty open subinterval $I \subset (0, 1) \setminus \{a, b\}$ on which $V(x) - s x - d \neq 0$ and $D(x) \neq 0$, whence $(V(x) - s x - d)D(x) > 0$ on $I$ (Lean 4 theorem `strict_secant_integral`), so
$$E := \int_0^1 \big(V(x) - s x - d\big) D(x)\,dx > 0.$$
Rearranging gives the identity
$$Y = \int_0^1 V(x) D(x)\,dx = E + s X + d M. \tag{11}$$
Since $X \ge 0$, $M < 0$, $E > 0$, $s \ge 0$, $d \le 0$, and $Y \le 0$, Lean 4 theorem `nonlinear_excluded` gives a contradiction. This proves $R_p(V) > C_p$ for every nonlinear $V \in \mathcal{K}$, and $R_p(V) \ge C_p$ for all $V \in \mathcal{K}$. $\square$

Figure \ref{fig:secant} illustrates the nodal lobe geometry of $D(x)$ and the secant sign product $(V - s x - d) D \ge 0$ for $p = 3$ and $V(x) = 50 x^2$.

![Left (a): Perturbation density $D(x) = \lvert v(x)\rvert^3 - R_3 \lvert u(x)\rvert^3$ for $p = 3$ and $V(x) = 50 x^2$, showing the interior negative lobe $[a, b]$ ($a \approx 0.312$, $b \approx 0.935$) flanked by positive left and right lobes. Right (b): Convex potential $V(x) = 50 x^2$ versus its secant $s x + d$ through $(a, V(a))$ and $(b, V(b))$ ($d \approx -14.59 < 0$), showing $V \le s x + d$ where $D \le 0$ and $V \ge s x + d$ where $D \ge 0$.\label{fig:secant}](figures/fig2_eigenmodes_secant.png){width=98%}

<!-- audio-description
Figure 2 displays two side-by-side panels for p = 3 and V(x) = 50 x^2. Panel (a) plots the signed perturbation density D(x) across x in [0, 1] as a solid blue curve that starts positive on [0, a) with a = 0.312, dips negative across the shaded vermilion lobe [a, b], and turns positive again on the shaded green right lobe (b, 1] with b = 0.935. Panel (b) plots V(x) = 50 x^2 as a solid blue parabola intersected at x = a and x = b by the dashed vermilion secant line s x + d with negative intercept d = -14.59, shading the interior region where V <= s x + d in vermilion and the outer regions where V >= s x + d in green.
-->

Figure \ref{fig:secant} completes the geometric picture behind Theorem \ref{thm:reduction}: no matter where a nonlinear convex potential concentrates its curvature, the secant through the two nodal transitions of $D$ produces a strictly positive integral deficit. Having reduced the minimization problem to the linear family $V_c(x) = c x$ for every $1 < p < \infty$, we now establish finite-slope attainment and a strict sub-Airy upper bound for the linear infimum at $p = 2$.

# Finite-slope sub-Airy dip for $p = 2$ {#sec.airy}

## Exact Airy determinant and large-slope asymptotics {#sec.airy_asym}

Consider now $p = 2$ and linear potentials $V_c(x) = c x$ with $c > 0$. Setting $T := c^{1/3} > 0$, $y := T x \in [0, T]$, $E := \lambda / T^2$, and $\tilde{u}(y) := u(y/T)$, problem (1) transforms to
$$-\tilde{u}''(y) + (y - E)\tilde{u}(y) = 0, \qquad \tilde{u}(0) = 0, \quad \tilde{u}'(T) = 0. \tag{12}$$
Every solution has the form $\tilde{u}(y) = \alpha\,\mathrm{Ai}(y - E) + \beta\,\mathrm{Bi}(y - E)$. Eliminating $(\alpha, \beta) \neq (0, 0)$ via $\tilde{u}(0) = 0$ and $\tilde{u}'(T) = 0$ yields the exact Airy characteristic determinant
$$\Delta(E, T) := \mathrm{Ai}(-E)\,\mathrm{Bi}'(T - E) - \mathrm{Bi}(-E)\,\mathrm{Ai}'(T - E) = 0. \tag{13}$$

```{=latex}
\begin{lemma}[Exponential sub-Airy approach]\label{lem:airy_asym}
```

Let $0 < a_1 < a_2$ be the first two zeros of $\mathrm{Ai}(-z) = 0$, and let $E_1(T) < E_2(T)$ be the first two positive roots of $\Delta(E, T) = 0$ for $T > 0$. As $T \to \infty$, for each fixed $j \in \{1, 2\}$,
$$E_j(T) - a_j \sim \frac{\mathrm{Ai}'(T - a_j)}{\mathrm{Bi}'(T - a_j)\,\pi\,\mathrm{Ai}'(-a_j)^2} < 0. \tag{14}$$
Consequently, $E_2(T)/E_1(T) \to a_2/a_1$ strictly from below as $T \to \infty$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.airy_asym
label: PROVED
-->

*Proof.* Choose $K \in (a_2, a_3)$ where $a_3$ is the third positive zero of $\mathrm{Ai}(-z) = 0$. Any root $E \in \mathbb{C}$ of $\Delta(E, T) = 0$ corresponds to a nontrivial solution $\tilde{u}$ of (12); multiplying (12) by $\overline{\tilde{u}}$ and integrating over $[0, T]$ gives $\int_0^T (\lvert\tilde{u}'\rvert^2 + y\lvert\tilde{u}\rvert^2)\,dy = E \int_0^T \lvert\tilde{u}\rvert^2\,dy$, so every eigenvalue is real and positive ($E > 0$). For $T > K + 1$ and $E \in [0, K]$, we have $T - E > 1$, hence $\mathrm{Bi}'(T - E) > 0$ and $\mathrm{Ai}'(T - E) < 0$. Setting $q(z) := \mathrm{Ai}'(z)/\mathrm{Bi}'(z)$ and dividing (13) by $\mathrm{Bi}'(T - E)$ gives
$$\mathrm{Ai}(-E) = \mathrm{Bi}(-E)\,q(T - E). \tag{15}$$
By the Airy differential equation $f''(z) = z f(z)$ and Wronskian $\mathrm{Ai}(z)\mathrm{Bi}'(z) - \mathrm{Ai}'(z)\mathrm{Bi}(z) = 1/\pi$, we have the exact derivative identity
$$q'(z) = \frac{\mathrm{Ai}''(z)\mathrm{Bi}'(z) - \mathrm{Ai}'(z)\mathrm{Bi}''(z)}{\mathrm{Bi}'(z)^2} = \frac{z}{\pi\,\mathrm{Bi}'(z)^2} > 0.$$
Together with standard Airy asymptotics [DLMF24, Section 9.7], $q(z) = -\frac{1}{2} e^{-\frac{4}{3} z^{3/2}}(1 + O(z^{-3/2}))$ and $q'(z) = O(z^{1/2} e^{-\frac{4}{3} z^{3/2}})$ as $z \to +\infty$, so $\mathrm{Bi}(-E) q(T - E)$ tends uniformly to $0$ in $C^1([0, K])$ as $T \to \infty$. Because $\mathrm{Ai}(-z)$ has exactly two zeros $a_1, a_2$ in $[0, K]$, both simple, for all sufficiently large $T$, equation (15) has no roots in $[0, K]$ outside small neighborhoods of $a_1, a_2$ and a unique simple root $E_j(T)$ near each $a_j$ ($j = 1, 2$); since all roots of $\Delta(\cdot, T)$ are positive, these are the first two eigenvalues $E_1(T) < E_2(T)$ of (12).

For each $j \in \{1, 2\}$, equation (15) immediately implies $\lvert E_j(T) - a_j\rvert = O(\lvert q(T - E_j)\rvert) = O(e^{-\frac{4}{3}(T - K)^{3/2}})$, whence $\sqrt{T}\,\lvert E_j(T) - a_j\rvert \to 0$. Since $(\ln\lvert q\rvert)'(z) = q'(z)/q(z) = O(z^{1/2})$ uniformly on $[T - K, T]$, integrating between $T - a_j$ and $T - E_j(T)$ yields $q(T - E_j(T)) = q(T - a_j)(1 + o(1))$. Expanding $\mathrm{Ai}(-E)$ at $a_j$ gives $\mathrm{Ai}(-E_j) = -\mathrm{Ai}'(-a_j)(E_j - a_j)(1 + o(1))$, while the Wronskian at $-a_j$ yields $\mathrm{Bi}(-a_j) = -1/(\pi \mathrm{Ai}'(-a_j))$. Substituting into (15) gives
$$-\mathrm{Ai}'(-a_j)(E_j(T) - a_j)(1 + o(1)) = -\frac{1}{\pi \mathrm{Ai}'(-a_j)}\,q(T - a_j)\,(1 + o(1)),$$
which simplifies to (14). Since $\mathrm{Ai}'(z) < 0$ and $\mathrm{Bi}'(z) > 0$ for $z > 0$, both shifts $e_j(T) := a_j - E_j(T)$ are positive for large $T$. Moreover, because $a_1 < a_2$, we have $(T - a_1)^{3/2} - (T - a_2)^{3/2} \sim \frac{3}{2}(a_2 - a_1) T^{1/2} \to +\infty$, so $e_2(T)/e_1(T) \sim \frac{\mathrm{Ai}'(-a_1)^2}{\mathrm{Ai}'(-a_2)^2} e^{\frac{4}{3}((T-a_1)^{3/2} - (T-a_2)^{3/2})} \to +\infty$. Thus $a_2 e_1(T) < a_1 e_2(T)$ for all sufficiently large $T$, and Lean 4 theorem `airy_dip` yields
$$R_2(T^3 x) = \frac{E_2(T)}{E_1(T)} = \frac{a_2 - e_2(T)}{a_1 - e_1(T)} < \frac{a_2}{a_1}. \quad \square$$

## Proof of Theorem \ref{thm:airy_dip} {#sec.proof_thm2}

*Proof of Theorem \ref{thm:airy_dip}.* By Lemma \ref{lem:prufer}, $c \mapsto R_2(c x)$ is continuous on $[0, \infty)$. At $c = 0$, $R_2(0) = 9 > a_2/a_1$. As $c \to \infty$, Lemma \ref{lem:airy_asym} shows that $R_2(c x) \to a_2/a_1$ strictly from below (so for $c$ sufficiently large, $R_2(c x) < a_2/a_1$). Independently, Section \ref{sec.c99} provides a zero-libm IEEE-754 interval certificate at $c = 64$ proving $R_2(64 x) < 1.680822 < 1.747327 < a_2/a_1$. Since $R_2(0) = 9$, $R_2(64 x) < a_2/a_1$, and $\lim_{c \to \infty} R_2(c x) = a_2/a_1$, the continuous function $c \mapsto R_2(cx)$ attains its infimum $C_2$ at at least one finite positive slope $c_* \in (0, \infty)$, with $C_2 \le R_2(64 x) < a_2/a_1$. By 50-digit `mpmath` root refinement of (13), a numerical stationary candidate occurs at $c_{\mathrm{stat}} \approx 63.87462485$ with $R_2(c_{\mathrm{stat}} x) \approx 1.654198555352 < 1.748401046865 \approx a_2/a_1$.

Finally, by Theorem \ref{thm:reduction}, every $V \in \mathcal{K}$ satisfies $R_2(V) \ge C_2$ with strict inequality whenever $V$ is nonlinear; for linear $V(x) = c x$ ($c \ge 0$), $R_2(cx) = C_2$ holds if and only if $c$ minimizes $R_2(cx)$ (necessarily $c > 0$ since $R_2(0) = 9 > C_2$). $\square$

# Formal verification and numerical checks {#sec.checks}

## Lean 4 formalization {#sec.lean}

The directory `lean/` contains a standalone Lean 4 project (`leanprover/lean4:v4.36.0`, Mathlib `v4.36.0`) whose proof module `MixedPlapAiry.Basic` passes `lake build`, `lake env lean AxiomsCheck.lean`, and `lake env leanchecker MixedPlapAiry.Basic` with zero `sorry`, zero `native_decide`, and standard axioms `propext`, `Classical.choice`, and `Quot.sound` only, together with the 48-line statement-audit template `lean/Challenge.lean` verified by `lean-challenge-check` (whose six statement stubs retain `sorry` intentionally for challenge-check signature matching). Table \ref{tab:lean} summarizes the six formalized theorems.

| Theorem | Mathematical role in paper | Axioms |
|:--|:--|:--|
| `secant_sign` | Pointwise nonnegativity $(V - sx - d)D \ge 0$ from lobe signs | Standard only |
| `strict_secant_integral` | Positivity of $\int (V - sx - d)D$ given positivity hypothesis `hJ` | Standard only |
| `right_lobe_forced` | Exclusion of $b = 1$ ($X < a M$ contradicts $a \ge 0, X \ge 0, M < 0$) | Standard only |
| `nonlinear_excluded` | Contradiction $Y = E + sX + dM \le 0$ for nonlinear $V \in \mathcal{K}$ | Standard only |
| `escape_bound` | Uniform lower bound $C/K \le B/A$ blocking $c \to \infty$ escape | Standard only |
| `airy_dip` | Sub-Airy inequality $(b - f)/(a - e) < b/a$ given $b e < a f$ | Standard only |

: Formalized theorems in `lean/MixedPlapAiry/Basic.lean` (0 `sorry`) with types mirrored in `lean/Challenge.lean`. All six pass `leanchecker MixedPlapAiry.Basic` and `lean-challenge-check` with standard axioms (`propext`, `Classical.choice`, `Quot.sound`) only.\label{tab:lean}

The unit $p$-sine Prüfer implicit-function differentiability, lobe Riccati asymptotics, continuity-based integral positivity, and Airy determinant asymptotics are proved analytically in Sections \ref{sec.prufer} through \ref{sec.airy}; Lean 4 certifies the algebraic, sign-order, and assembly steps in `MixedPlapAiry.Basic`.

## Zero-libm C99 interval certifier {#sec.c99}

To certify the $p = 2$ sub-Airy dip independently of Python and `libm`, `code/airy_dip_cert.c` implements a zero-libm IEEE-754 binary64 outward-rounded interval certifier (`uint64_t` ULP stepping, zero `<math.h>` or `libm.so` links, zero FMA instructions, `code/verify_c99.sh`). It verifies byte-identical output across `-O0`, `-O2`, and `-O2 -fsanitize=undefined` on both GCC 15.2.0 and GCC 13.3.0 (digest prefix `89daf87779cd`, archived in `results/c99_cert.txt`), establishing:
1. **Barta lower bound at $c = 64$:** an explicit degree-10 integer polynomial $w_0(x)$ satisfying $w_0(0) = w_0''(0) = w_0'(1) = 0$ (verified in exact `int64_t` arithmetic) obeys $w_0(x)/x \ge 517732.88 > 0$ (`0x1.f99938d105e54p+18`) and $(-w_0''(x) + (64x - 36.5)w_0(x))/x \ge 208815.72 > 0$ (`0x1.97d7dc4667854p+17`) across 4096 second-order centered Taylor boxes on $[0, 1]$, proving $\lambda_{1,2}(64x) > 36.5$.
2. **2-mode Ritz upper bound at $c = 64$:** exact integer polynomials $w_0, w_1$ obeying $w_j(0) = w_j'(1) = 0$ satisfy Sylvester's criterion for $\mu_2 M - H \succ 0$ across an interval enclosing the exact rational $\mu_2 = 1227/20 = 61.35$ (`A00_lo` $\ge 5.148 \times 10^{13}$, `det_lo` $\ge 3.310 \times 10^{23}$), proving $\lambda_{2,2}(64x) < 1227/20 = 61.35$.
3. **Zero-libm Airy zeros:** bracketing $\rho := -\mathrm{Ai}'(0)/\mathrm{Ai}(0) \in [0.729011132923, 0.729011132971]$ at $t = 7$ via $f'(7)/g'(7) < \rho < f(7)/g(7)$ with direct interval-enclosed geometric series remainders on $f, g, f', g'$, enclosing the rational endpoints $2338/1000, 2339/1000, 4087/1000, 4088/1000$ outward by integer interval division, verifying $\mathrm{Ai}(-y) > 0$ on $[0, 2338/1000]$, $\mathrm{Ai}(-y) < 0$ on $[2339/1000, 4087/1000]$, and $\mathrm{Ai}(-4088/1000) > 0$, and certifying strict derivative signs $\frac{d}{dy}\mathrm{Ai}(-y) < 0$ and $\frac{d}{dy}\mathrm{Ai}(-y) > 0$ across the enclosed intervals proves unique first zeros $a_1 \in (2.338, 2.339)$ and $a_2 \in (4.087, 4.088)$, hence the safe outward-rounded separation $R_2(64x) < 1.680822 < 1.747327 < a_2/a_1$.
4. **Sabotage controls:** `--selftest` confirms that the intact control passes (`rc=0`) and rejects 4/4 boundary-preserving adversarial sabotage mutants (`mu1 = 38.0`, `mu2 = 61.0`, corrupted Airy recurrence, and global sign inversion `-w0`).

Together, these four outward-rounded checks complete the computer-assisted separation required in Theorem \ref{thm:airy_dip}.

## High-precision Airy and $p$-Laplacian shooting checks {#sec.numerics}

Independently, `code/check_mixed_plap.py` (pure NumPy and `mpmath` at 50 digits, zero SciPy) verifies the continuum Airy determinant (13), the golden-section stationary candidate $c_{\mathrm{stat}} \approx 63.87462485$ ($R_2(c_{\mathrm{stat}} x) \approx 1.654198555352$), the asymptotic shift formula (14) ($T = 7.0$ ratios $0.999998$ for $j = 1$ and $0.998822$ for $j = 2$), the unit $p$-sine Prüfer variational identity (5) at $p = 1.5$ (finite-difference relative error $3.14 \times 10^{-5}$), and RK4 shooting comparisons across $p \in \{1.5, 2.0, 3.0\}$ summarized in Table \ref{tab:numerics}.

| Potential $V(x)$ | $R_{1.5}(V)$ | $R_2(V)$ | $R_3(V)$ |
|:--|--:|--:|--:|
| $0$ (free) | $5.196152$ | $9.000000$ | $27.000000$ |
| Best linear on grid | $1.513709^*$ | $1.654199^*$ | $1.876934^*$ |
| $50 x^2$ | $1.953662$ | $2.164628$ | $3.977850$ |
| $200(x - 0.4)_+$ | $2.604880$ | $3.132800$ | $3.436364$ |
| $20(e^{2x} - 1 - 2x)$ | $2.087459$ | $2.446206$ | $3.662561$ |

: Mixed Dirichlet-Neumann $p$-Laplacian eigenvalue ratios $R_p(V)$ computed by RK4 shooting (`code/check_mixed_plap.py`). Asterisks mark the grid minima over $c \in \{0, 10, 30, 63.87, 100, 200, 400\}$ ($c = 30$ for $p = 1.5$, $c = 63.87$ for $p = 2$, and $c = 400$ for $p = 3$); all tested nonlinear convex potentials stay strictly above the linear minimum.\label{tab:numerics}

Figure \ref{fig:all_p} displays the linear-slope curves $R_p(cx)$ and the strict elevation of nonlinear convex potentials across $p \in \{1.5, 2.0, 3.0\}$ (note that Figure \ref{fig:all_p} uses the eight-point plotting grid $c \in \{0, 10, 25, 45, 63.87, 90, 140, 220\}$ with $p = 3$ grid minimum at $c = 220$, whereas Table \ref{tab:numerics} extends to $c = 400$).

![Left (a): Linear-potential ratio $R_p(cx)$ versus slope $c \in [0, 220]$ for $p = 1.5, 2.0, 3.0$ on a logarithmic vertical scale. Right (b): Normalized ratios $R_p(V)/\min_{c \in \mathrm{grid}} R_p(cx)$ over the Figure 3 slope grid for three nonlinear convex potentials ($50 x^2$, $200(x - 0.4)_+$, and $20(e^{2x} - 1 - 2x)$), all lying strictly above the horizontal threshold $1$.\label{fig:all_p}](figures/fig3_all_p_reduction.png){width=98%}

<!-- audio-description
Figure 3 shows two side-by-side panels across p = 1.5, 2.0, and 3.0. Panel (a) plots R_p(c x) on a logarithmic vertical axis against slope c from 0 to 220 for p = 1.5 (solid blue), p = 2.0 (dashed vermilion), and p = 3.0 (dash-dotted green), illustrating rapid decay from 3^p and finite-slope dips for p = 1.5 and p = 2.0. Panel (b) presents grouped bars for each p comparing R_p(V) divided by the grid minimum of R_p(c x) across V = 50 x^2, 200(x - 0.4)_+, and 20(e^(2x) - 1 - 2x), with every bar strictly exceeding the horizontal dashed baseline at height 1.
-->

# Scope and consequences {#sec.scope}

Theorems \ref{thm:reduction} and \ref{thm:airy_dip} apply on $[0, 1]$ with mixed Dirichlet-Neumann boundary conditions $u(0) = 0, u'(1) = 0$, $1 < p < \infty$, and continuous nonnegative increasing convex potentials $V \in C([0, 1])$ satisfying $V(0) = 0$. The boundary exponents $p = 1$ and $p = \infty$, pure Dirichlet ($u(0) = u(1) = 0$) or pure Neumann ($u'(0) = u'(1) = 0$) problems, nonconvex potentials, potentials with $V(0) \neq 0$, and higher-dimensional domains lie outside the scope of this paper. Furthermore, Theorem \ref{thm:reduction} and Theorem \ref{thm:airy_dip} do not claim uniqueness of the minimizing linear slope $c_*$ for general $1 < p < \infty$ or for $p = 2$.

# Concluding remarks {#sec.concluding}

Reducing the mixed Dirichlet-Neumann $p$-Laplacian eigenvalue ratio over increasing convex potentials with $V(0) = 0$ to the one-parameter linear family $V_c(x) = cx$ relies on the unit $p$-sine Prüfer variational identity, lobe-wise Riccati monotonicity of $v/u$, a uniform large-slope escape bound, and the secant sign contradiction across the forced right positive lobe. For $p = 2$, the broken left-right parity symmetry lowers $R_2(cx)$ exponentially below the half-line Dirichlet Airy ratio $a_2/a_1$ as $c \to \infty$ and produces a global minimum $C_2$ at a finite positive slope $c_* > 0$ (numerically $c_{\mathrm{stat}} \approx 63.8746$, $R_2(c_{\mathrm{stat}}x) \approx 1.654199$).

# Code and data {#sec.code}

This archive contains the Lean 4 project in `lean/`, the zero-libm C99 interval certifier, pure-Python verification script, and figure generator in `code/`, archived verification logs in `results/`, the figures in `figures/`, and an introduction for non-specialists in `intro/`. The code and data are archived at https://github.com/mik-tf/mixed-plaplacian-linear-reduction-sub-airy-dip (DOI: 10.5281/zenodo.25823440).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to M. S. Ashbaugh and R. D. Benguria, whose foundational analysis of Schrödinger eigenvalue ratios in *Optimal bounds for ratios of eigenvalues of one-dimensional Schrödinger operators with Dirichlet boundary conditions and positive potentials* [AB89], motivated the Sturm-Liouville ratio comparison studied here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, Lean formalisation, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AB89]** M. S. Ashbaugh, R. D. Benguria, *Optimal bounds for ratios of eigenvalues of one-dimensional Schrödinger operators with Dirichlet boundary conditions and positive potentials*, Comm. Math. Phys. **124** (1989), no. 3, 403-415, doi:10.1007/BF01219657.
- **[AB89b]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), no. 2, 419-424, doi:10.1090/S0002-9939-1989-0942630-X.
- **[AB93]** M. S. Ashbaugh, R. D. Benguria, *Eigenvalue ratios for Sturm-Liouville operators*, J. Differential Equations **103** (1993), no. 1, 205-219, doi:10.1006/jdeq.1993.1047.
- **[ACH20]** B. Andrews, J. Clutterbuck, D. Hauer, *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions*, arXiv:2002.06900 (2020).
- **[CH10]** D.-Y. Chen, M.-J. Huang, *Dirichlet operators with convex potentials on the half-line*, Acta Math. Hungar. **130** (2011), no. 1-2, 195-201, doi:10.1007/s10474-010-0009-7.
- **[CWZ15]** M.-F. Chen, L.-D. Wang, Y.-H. Zhang, *Mixed eigenvalues of p-Laplacian*, arXiv:1501.03228 (2015).
- **[DEM89]** M. del Pino, M. Elgueta, R. Manásevich, *A homotopic deformation along p of a Leray-Schauder degree result and existence for $(|u'|^{p-2}u')' + f(t, u) = 0, u(0) = u(T) = 0, p > 1$*, J. Differential Equations **80** (1989), no. 1, 1-13, doi:10.1016/0022-0396(89)90093-4.
- **[DLMF24]** F. W. J. Olver, A. B. Olde Daalhuis, D. W. Lozier, B. I. Schneider, R. F. Boisvert, C. W. Clark, B. R. Miller, B. V. Saunders, H. S. Cohl, M. A. McClain (eds.), *NIST Digital Library of Mathematical Functions*, https://dlmf.nist.gov/, Release 1.2.0 (2024).
- **[HK05]** M. Horváth, M. Kiss, *A bound for ratios of eigenvalues of Schrödinger operators with single-well potentials*, Proc. Amer. Math. Soc. **134** (2006), no. 5, 1425-1434, doi:10.1090/S0002-9939-05-08100-1.
- **[YZ11]** P. Yan, M. Zhang, *Continuity in weak topology and extremal problems of eigenvalues of the p-Laplacian*, Trans. Amer. Math. Soc. **363** (2011), no. 4, 2003-2028, doi:10.1090/S0002-9947-2010-05051-2.
