#!/usr/bin/env python3
"""Generate publication-quality figures (PNG + PDF) using pure NumPy + mpmath + Matplotlib."""
import math
from pathlib import Path
import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from check_mixed_plap import dn_airy_eigs, dn_airy_det_at_dps, shoot_plap_uw, plap_eigs, bisect_root, trapz_compat

FIG_DIR = Path(__file__).resolve().parent.parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

BLUE = "#0072B2"
VERM = "#D55E00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
AMBER = "#E69F00"
GRAY = "#555555"


def make_fig1():
    """Figure 1: (a) R_2(c x) vs c showing finite sub-Airy dip; (b) Airy shift asymptotics."""
    mp.mp.dps = 30
    a1 = float(-mp.airyaizero(1))
    a2 = float(-mp.airyaizero(2))
    airy_lim = a2 / a1

    cs = np.concatenate([
        np.linspace(0.0, 20.0, 20, endpoint=False),
        np.linspace(20.0, 110.0, 45, endpoint=False),
        np.linspace(110.0, 300.0, 30),
    ])
    rs = []
    for c in cs:
        _, _, r = dn_airy_eigs(float(c), dps=18)
        rs.append(float(r))
    rs = np.array(rs)

    c_stat = 63.87462485
    R2_stat = 1.654198555352

    Ts = np.linspace(3.5, 7.0, 22)
    err1_act, err1_pred = [], []
    err2_act, err2_pred = [], []
    aip1 = float(mp.airyai(-mp.mpf(a1), derivative=1))
    aip2 = float(mp.airyai(-mp.mpf(a2), derivative=1))
    for T in Ts:
        l1, l2, _ = dn_airy_eigs(float(T ** 3), dps=30)
        E1 = float(l1) / (T ** 2)
        E2 = float(l2) / (T ** 2)
        err1_act.append(abs(E1 - a1))
        err2_act.append(abs(E2 - a2))
        p1 = abs(float(mp.airyai(mp.mpf(T - a1), derivative=1) / (mp.airybi(mp.mpf(T - a1), derivative=1) * mp.pi * (aip1 ** 2))))
        p2 = abs(float(mp.airyai(mp.mpf(T - a2), derivative=1) / (mp.airybi(mp.mpf(T - a2), derivative=1) * mp.pi * (aip2 ** 2))))
        err1_pred.append(p1)
        err2_pred.append(p2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))

    # Panel (a)
    ax1.plot(cs, rs, color=BLUE, lw=2.0, label=r"$R_2(c x) = \lambda_2(c x)/\lambda_1(c x)$")
    ax1.axhline(airy_lim, color=GRAY, ls="--", lw=1.3, label=rf"Airy limit $a_2/a_1 \approx {airy_lim:.4f}$")
    mask_sub = rs < airy_lim
    ax1.fill_between(cs, rs, airy_lim, where=mask_sub, color=GREEN, alpha=0.16, label="Sub-Airy dip regime")
    ax1.plot([c_stat], [R2_stat], "o", color=VERM, ms=6.5, zorder=5)
    ax1.annotate(
        rf"$c_{{\mathrm{{stat}}}} \approx 63.87,\; R_2 \approx 1.6542$",
        xy=(c_stat, R2_stat), xytext=(c_stat + 48, R2_stat + 0.85),
        arrowprops=dict(arrowstyle="->", color=VERM, lw=1.2),
        fontsize=8.5, color=VERM, fontweight="bold",
    )
    ax1.set_xlim(0, 300)
    ax1.set_ylim(1.4, 5.2)
    ax1.set_xlabel(r"Linear slope $c$")
    ax1.set_ylabel(r"Eigenvalue ratio $R_2(c x)$")
    ax1.set_title(r"(a) Finite-slope sub-Airy dip ($p = 2$)")
    ax1.legend(loc="upper right", frameon=False)
    ax1.grid(alpha=0.22, lw=0.6)

    # Panel (b)
    ax2.semilogy(Ts, err2_pred, "-", color=VERM, lw=1.8, label=r"$j=2$ asymptotic formula")
    ax2.semilogy(Ts, err2_act, "o", color=VERM, ms=4.5, alpha=0.85, label=r"$j=2$ exact $|E_2(T)-a_2|$")
    ax2.semilogy(Ts, err1_pred, "--", color=BLUE, lw=1.8, label=r"$j=1$ asymptotic formula")
    ax2.semilogy(Ts, err1_act, "s", color=BLUE, ms=4.0, alpha=0.85, label=r"$j=1$ exact $|E_1(T)-a_1|$")
    ax2.fill_between(Ts, err1_pred, err2_pred, color=AMBER, alpha=0.14)
    ax2.set_xlim(3.5, 7.0)
    ax2.set_xlabel(r"Scaled length $T = c^{1/3}$")
    ax2.set_ylabel(r"Shift magnitude $|E_j(T) - a_j|$")
    ax2.set_title(r"(b) Exponential dominance of second shift")
    ax2.legend(loc="lower left", frameon=False)
    ax2.grid(alpha=0.22, lw=0.6, which="both")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_airy_dip.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_airy_dip.pdf")
    plt.close(fig)


def make_fig2():
    """Figure 2: Proof geometry for p = 3, V(x) = 50 x^2: three-lobe D(x) and secant comparison."""
    p = 3.0
    Vf = lambda x: 50.0 * x * x
    l1, l2, R = plap_eigs(p, Vf, N_coarse=140, N_fine=360)
    N = 360
    xs_f = np.linspace(0.0, 1.0, 2 * N + 1)
    V_f = np.array([Vf(float(x)) for x in xs_f])
    xs, u_r, _ = shoot_plap_uw(p, l1, V_f, return_traj=True)
    _, v_r, _ = shoot_plap_uw(p, l2, V_f, return_traj=True)
    u = u_r / (trapz_compat(np.abs(u_r) ** p, xs) ** (1.0 / p))
    v = v_r / (trapz_compat(np.abs(v_r) ** p, xs) ** (1.0 / p))
    D = np.abs(v) ** p - R * (np.abs(u) ** p)

    crossings = []
    for i in range(1, len(xs) - 1):
        if D[i] * D[i + 1] <= 0:
            t = -D[i] / (D[i + 1] - D[i]) if D[i + 1] != D[i] else 0.0
            crossings.append(float(xs[i] + t * (xs[i + 1] - xs[i])))
    a, b = crossings[0], crossings[-1]
    Va, Vb = Vf(a), Vf(b)
    s = (Vb - Va) / (b - a)
    d = Va - s * a
    Vs = np.array([Vf(float(x)) for x in xs])
    secant = s * xs + d

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))

    # Panel (a): Signed perturbation density D(x)
    ax1.plot(xs, D, color=BLUE, lw=2.0, label=r"$D(x) = |v(x)|^3 - R_3 |u(x)|^3$")
    ax1.axhline(0.0, color=GRAY, ls=":", lw=1.0)
    ax1.fill_between(xs, D, 0.0, where=(D <= 0), color=VERM, alpha=0.16, label=r"Negative lobe ($a \leq x \leq b$)")
    ax1.fill_between(xs, D, 0.0, where=(D >= 0), color=GREEN, alpha=0.16, label=r"Positive end lobes")
    ax1.plot([a, b], [0.0, 0.0], "o", color=VERM, ms=6.0, zorder=5)
    ax1.annotate(rf"$a \approx {a:.3f}$", xy=(a, 0.0), xytext=(a - 0.17, -1.6),
                 arrowprops=dict(arrowstyle="->", color=VERM, lw=1.0), fontsize=8.5, color=VERM)
    ax1.annotate(rf"$b \approx {b:.3f}$", xy=(b, 0.0), xytext=(b - 0.24, 1.35),
                 arrowprops=dict(arrowstyle="->", color=VERM, lw=1.0), fontsize=8.5, color=VERM)
    ax1.set_xlim(0, 1)
    ax1.set_xlabel(r"Position $x$")
    ax1.set_ylabel(r"Density $D(x)$")
    ax1.set_title(r"(a) Three-lobe structure of $D(x)$ ($p = 3,\; V = 50x^2$)")
    ax1.legend(loc="lower left", frameon=False)
    ax1.grid(alpha=0.22, lw=0.6)

    # Panel (b): Potential V(x) vs secant s x + d
    ax2.plot(xs, Vs, color=BLUE, lw=2.0, label=r"Convex $V(x) = 50 x^2$")
    ax2.plot(xs, secant, "--", color=VERM, lw=1.8, label=rf"Secant $s x + d$ ($d \approx {d:.2f} < 0$)")
    ax2.fill_between(xs, Vs, secant, where=((xs >= a) & (xs <= b)), color=VERM, alpha=0.14,
                     label=r"$V \leq sx+d$ on $[a,b]$ ($D \leq 0$)")
    ax2.fill_between(xs, Vs, secant, where=((xs < a) | (xs > b)), color=GREEN, alpha=0.14,
                     label=r"$V \geq sx+d$ outside ($D \geq 0$)")
    ax2.plot([a, b], [Va, Vb], "o", color=VERM, ms=6.0, zorder=5)
    ax2.axhline(0.0, color=GRAY, ls=":", lw=0.9)
    ax2.set_xlim(0, 1)
    ax2.set_xlabel(r"Position $x$")
    ax2.set_ylabel(r"Potential / secant")
    ax2.set_title(r"(b) Pointwise secant sign $(V - s x - d) D \geq 0$")
    ax2.legend(loc="upper left", frameon=False)
    ax2.grid(alpha=0.22, lw=0.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_eigenmodes_secant.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_eigenmodes_secant.pdf")
    plt.close(fig)


def make_fig3():
    """Figure 3: All-p linear reduction (p = 1.5, 2.0, 3.0) vs nonlinear convex potentials."""
    cs = [0.0, 10.0, 25.0, 45.0, 63.87, 90.0, 140.0, 220.0]
    curves = {}
    for p in [1.5, 2.0, 3.0]:
        rs = []
        for c in cs:
            _, _, r = plap_eigs(p, lambda x, c=c: c * x, N_coarse=120, N_fine=260)
            rs.append(r)
        curves[p] = rs

    p_vals = [1.5, 2.0, 3.0]
    nonlin = {
        r"$50 x^2$": lambda x: 50.0 * x * x,
        r"$200 (x - 0.4)_+$": lambda x: 200.0 * max(0.0, x - 0.4),
        r"$20(e^{2x}-1-2x)$": lambda x: 20.0 * (math.exp(2.0 * x) - 1.0 - 2.0 * x),
    }
    ratios_rel = {name: [] for name in nonlin}
    lin_mins = {p: min(curves[p]) for p in p_vals}
    for p in p_vals:
        for name, Vf in nonlin.items():
            _, _, r = plap_eigs(p, Vf, N_coarse=120, N_fine=260)
            ratios_rel[name].append(r / lin_mins[p])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))

    # Panel (a)
    styles = [(1.5, BLUE, "-"), (2.0, VERM, "--"), (3.0, GREEN, "-.")]
    for p, col, ls in styles:
        ax1.plot(cs, curves[p], ls=ls, color=col, lw=1.9, marker="o", ms=3.5, label=rf"$p = {p:.1f}$ linear $c x$")
    ax1.set_yscale("log")
    ax1.set_xlim(0, 220)
    ax1.set_xlabel(r"Linear slope $c$")
    ax1.set_ylabel(r"Eigenvalue ratio $R_p(c x)$")
    ax1.set_title(r"(a) Linear-slope profiles across $p \in \{1.5, 2.0, 3.0\}$")
    ax1.legend(loc="upper right", frameon=False)
    ax1.grid(alpha=0.22, lw=0.6, which="both")

    # Panel (b)
    x_pos = np.arange(len(p_vals))
    w = 0.24
    cols_b = [BLUE, VERM, PURPLE]
    for idx, (name, col) in enumerate(zip(nonlin.keys(), cols_b)):
        vals = ratios_rel[name]
        ax2.bar(x_pos + (idx - 1) * w, vals, width=w, color=col, alpha=0.82, label=name)
    ax2.axhline(1.0, color=GRAY, ls="--", lw=1.3, label=r"Linear minimum ($R_p/C_p^{\mathrm{grid}} = 1$)")
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([rf"$p = {p:.1f}$" for p in p_vals])
    ax2.set_ylim(0.0, 2.6)
    ax2.set_ylabel(r"Normalized ratio $R_p(V) / \min_c R_p(cx)$")
    ax2.set_title(r"(b) Strict nonlinear elevation above linear minimum")
    ax2.legend(loc="upper left", frameon=False, fontsize=8.0)
    ax2.grid(alpha=0.22, lw=0.6, axis="y")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_all_p_reduction.png", dpi=300)
    fig.savefig(FIG_DIR / "fig3_all_p_reduction.pdf")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("FIGURES_GENERATED_OK")
