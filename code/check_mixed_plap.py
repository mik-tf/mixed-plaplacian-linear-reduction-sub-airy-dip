#!/usr/bin/env python3
"""Independent pure-Python (NumPy + mpmath, zero SciPy) verification suite for:
  All-p Linear-Potential Reduction and Strict Finite-Slope Sub-Airy Dip
  for Mixed Dirichlet-Neumann Convex Potentials.
"""
import math
import numpy as np
import mpmath as mp


def dn_airy_det_at_dps(E, T, dps=50):
    with mp.workdps(dps):
        E_mp = mp.mpf(E)
        T_mp = mp.mpf(T)
        return (
            mp.airyai(-E_mp) * mp.airybi(T_mp - E_mp, derivative=1)
            - mp.airybi(-E_mp) * mp.airyai(T_mp - E_mp, derivative=1)
        )


def dn_airy_eigs(c, dps=50):
    """Return (lam1, lam2, R2) for -u'' + c x u = lam u, u(0)=0, u'(1)=0."""
    with mp.workdps(dps):
        if c == 0.0:
            l1 = (mp.pi / 2) ** 2
            l2 = (3 * mp.pi / 2) ** 2
            return l1, l2, l2 / l1
        T = mp.mpf(c) ** (mp.mpf(1) / 3)
        # Bracket rapidly at dps=18
        with mp.workdps(18):
            Tf = mp.mpf(float(T))
            E_max = min(mp.mpf(60), mp.mpf(25) / (Tf ** 2) + 15)
            n_grid = 180
            Es = [E_max * i / n_grid for i in range(1, n_grid + 1)]
            vals = [dn_airy_det_at_dps(e, Tf, dps=18) for e in Es]
            brackets = []
            for i in range(len(Es) - 1):
                if vals[i] * vals[i + 1] <= 0:
                    brackets.append((mp.mpf(str(Es[i])), mp.mpf(str(Es[i + 1]))))
                    if len(brackets) == 2:
                        break
        assert len(brackets) == 2, f"Failed to bracket 2 roots for c={c}"
        roots = []
        root_tol = mp.mpf(10) ** (-max(10, dps - 6))
        for lo_b, hi_b in brackets:
            rt = mp.findroot(
                lambda e: dn_airy_det_at_dps(e, T, dps=dps),
                (lo_b, hi_b),
                solver="anderson",
                tol=root_tol,
            )
            roots.append(rt)
        l1 = roots[0] * T ** 2
        l2 = roots[1] * T ** 2
        return l1, l2, l2 / l1


def golden_min_airy(lo, hi, tol=1e-11):
    """Pure-mpmath golden-section minimization of R_2(c x) on [lo, hi]."""
    with mp.workdps(50):
        gr = (mp.sqrt(5) - 1) / 2
        a, b = mp.mpf(lo), mp.mpf(hi)
        c_pt = b - gr * (b - a)
        d_pt = a + gr * (b - a)
        fc = dn_airy_eigs(c_pt, dps=35)[2]
        fd = dn_airy_eigs(d_pt, dps=35)[2]
        while abs(b - a) > mp.mpf(tol):
            if fc < fd:
                b = d_pt
                d_pt = c_pt
                fd = fc
                c_pt = b - gr * (b - a)
                fc = dn_airy_eigs(c_pt, dps=35)[2]
            else:
                a = c_pt
                c_pt = d_pt
                fc = fd
                d_pt = a + gr * (b - a)
                fd = dn_airy_eigs(d_pt, dps=35)[2]
        x_best = (a + b) / 2
        l1, l2, r = dn_airy_eigs(x_best, dps=50)
        return x_best, l1, l2, r


# ------------------------------------------------------------------------------
# Pure-NumPy RK4 p-Laplacian shooting + unit p-sine Prufer verifier
# ------------------------------------------------------------------------------

def sign_pow(val, alpha):
    if val == 0.0:
        return 0.0
    return (1.0 if val > 0.0 else -1.0) * (abs(val) ** alpha)


def shoot_plap_uw(p, lam, V_nodes, return_traj=False):
    """Integrate (u, w = phi_p(u')) from x=0 to x=1 via RK4 on precomputed V(x) nodes.
    V_nodes has length 2*N + 1 (at half-steps x = k/(2N)).
    """
    q_m1 = p / (p - 1.0) - 1.0
    p_m1 = p - 1.0
    N = (len(V_nodes) - 1) // 2
    h = 1.0 / N
    u, w = 0.0, 1.0
    if return_traj:
        us = np.zeros(N + 1)
        ws = np.zeros(N + 1)
        us[0], ws[0] = u, w
    for k in range(N):
        v0 = lam - V_nodes[2 * k]
        vm = lam - V_nodes[2 * k + 1]
        v1 = lam - V_nodes[2 * k + 2]

        k1u = sign_pow(w, q_m1)
        k1w = -v0 * sign_pow(u, p_m1)

        u2 = u + 0.5 * h * k1u
        w2 = w + 0.5 * h * k1w
        k2u = sign_pow(w2, q_m1)
        k2w = -vm * sign_pow(u2, p_m1)

        u3 = u + 0.5 * h * k2u
        w3 = w + 0.5 * h * k2w
        k3u = sign_pow(w3, q_m1)
        k3w = -vm * sign_pow(u3, p_m1)

        u4 = u + h * k3u
        w4 = w + h * k3w
        k4u = sign_pow(w4, q_m1)
        k4w = -v1 * sign_pow(u4, p_m1)

        u += (h / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
        w += (h / 6.0) * (k1w + 2.0 * k2w + 2.0 * k3w + k4w)
        if return_traj:
            us[k + 1], ws[k + 1] = u, w
    if return_traj:
        return np.linspace(0.0, 1.0, N + 1), us, ws
    return w


def bisect_root(fn, a, b, tol=1e-9, maxiter=60):
    fa = fn(a)
    fb = fn(b)
    assert fa * fb <= 0, f"No sign change on [{a}, {b}]: {fa}, {fb}"
    for _ in range(maxiter):
        m = 0.5 * (a + b)
        fm = fn(m)
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
        if b - a < tol:
            break
    return 0.5 * (a + b)


def plap_eigs(p, Vfunc, N_coarse=160, N_fine=400):
    pi_p = 2.0 * math.pi / (p * math.sin(math.pi / p))
    l1_0 = (p - 1.0) * (pi_p / 2.0) ** p
    l2_0 = (p - 1.0) * (3.0 * pi_p / 2.0) ** p
    xs_c = np.linspace(0.0, 1.0, 2 * N_coarse + 1)
    V_c = np.array([Vfunc(float(x)) for x in xs_c])
    xs_f = np.linspace(0.0, 1.0, 2 * N_fine + 1)
    V_f = np.array([Vfunc(float(x)) for x in xs_f])
    Vmax = float(np.max(V_c))
    lo = max(0.05, l1_0 * 0.5)
    hi = l2_0 + Vmax + 25.0
    grid = np.linspace(lo, hi, 80)
    vals = [shoot_plap_uw(p, float(l), V_c) for l in grid]
    roots = []
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0:
            # Expand slightly around bracket to avoid coarse/fine boundary drift
            a_b = float(grid[max(0, i - 1)]) if i > 0 and shoot_plap_uw(p, float(grid[i]), V_f) * shoot_plap_uw(p, float(grid[i + 1]), V_f) > 0 else float(grid[i])
            b_b = float(grid[min(len(grid) - 1, i + 2)]) if a_b != float(grid[i]) else float(grid[i + 1])
            rt = bisect_root(lambda l: shoot_plap_uw(p, l, V_f), a_b, b_b)
            if not roots or abs(rt - roots[-1]) > 1e-3:
                roots.append(rt)
                if len(roots) == 2:
                    break
    assert len(roots) == 2, f"Expected 2 eigenvalues for p={p}, got {roots}"
    return roots[0], roots[1], roots[1] / roots[0]


def trapz_compat(y, x):
    return float(np.trapezoid(y, x)) if hasattr(np, "trapezoid") else float(np.trapz(y, x))


def verify_prufer_variation(p=1.5):
    """Verify unit p-sine Prufer variational formula lam1 * dR/dt = int W*(|v|^p - R*|u|^p)."""
    V0 = lambda x: 20.0 * x
    Wfunc = lambda x: x * x
    eps = 1e-4
    _, _, R_m = plap_eigs(p, lambda x: V0(x) - eps * Wfunc(x), N_coarse=200, N_fine=500)
    l1_0, l2_0, R_0 = plap_eigs(p, V0, N_coarse=200, N_fine=500)
    _, _, R_p = plap_eigs(p, lambda x: V0(x) + eps * Wfunc(x), N_coarse=200, N_fine=500)
    dR_fd = (R_p - R_m) / (2.0 * eps)

    N_f = 500
    xs_f = np.linspace(0.0, 1.0, 2 * N_f + 1)
    V_f = np.array([V0(float(x)) for x in xs_f])
    xs, u_raw, _ = shoot_plap_uw(p, l1_0, V_f, return_traj=True)
    _, v_raw, _ = shoot_plap_uw(p, l2_0, V_f, return_traj=True)
    u_norm = trapz_compat(np.abs(u_raw) ** p, xs) ** (1.0 / p)
    v_norm = trapz_compat(np.abs(v_raw) ** p, xs) ** (1.0 / p)
    u = u_raw / u_norm
    v = v_raw / v_norm
    D = np.abs(v) ** p - R_0 * (np.abs(u) ** p)
    Ws = np.array([Wfunc(float(x)) for x in xs])
    dR_formula = trapz_compat(Ws * D, xs) / l1_0
    mass_D = trapz_compat(D, xs)
    rel_err = abs(dR_fd - dR_formula) / max(1e-12, abs(dR_formula))
    return dR_fd, dR_formula, rel_err, mass_D, 1.0 - R_0


def main():
    mp.mp.dps = 50
    print("=== 1. Exact Continuum Airy Determinant & Finite-Slope Dip (p = 2) ===")
    a1 = -mp.airyaizero(1)
    a2 = -mp.airyaizero(2)
    airy_lim = a2 / a1
    print(f"a1 = {mp.nstr(a1, 15)}, a2 = {mp.nstr(a2, 15)}, a2/a1 = {mp.nstr(airy_lim, 15)}")

    for c in [0.0, 5.0, 20.0, 50.0, 64.0, 80.0, 150.0, 300.0]:
        l1, l2, r = dn_airy_eigs(c, dps=50)
        print(f"  c={c:6.1f}  lam1={mp.nstr(l1, 12)}  lam2={mp.nstr(l2, 12)}  R2={mp.nstr(r, 14)}")

    c_stat, l1_stat, l2_stat, r_stat = golden_min_airy(60.0, 68.0, tol=1e-11)
    print(f"Golden-section candidate: c_stat = {mp.nstr(c_stat, 14)}, lam1_stat = {mp.nstr(l1_stat, 14)}, lam2_stat = {mp.nstr(l2_stat, 14)}, R2_stat = {mp.nstr(r_stat, 15)}")
    assert r_stat < airy_lim, "Expected R2_stat < a2/a1"
    print(f"Sub-Airy dip margin: a2/a1 - R2_stat = {mp.nstr(airy_lim - r_stat, 12)} > 0 [PASS]")

    print("\n=== 2. Airy Asymptotic Shift E_j(T) - a_j ===")
    for T_val in [4.0, 5.0, 6.0, 7.0]:
        c_val = T_val ** 3
        l1, l2, _ = dn_airy_eigs(c_val, dps=50)
        T_mp = mp.mpf(T_val)
        for j, (Ej, aj) in enumerate([(l1 / T_mp ** 2, a1), (l2 / T_mp ** 2, a2)], 1):
            actual = Ej - aj
            aip = mp.airyai(-aj, derivative=1)
            pred = mp.airyai(T_mp - aj, derivative=1) / (mp.airybi(T_mp - aj, derivative=1) * mp.pi * (aip ** 2))
            assert actual < 0 and pred < 0
            print(f"  T={T_val:.1f}, j={j}: actual={mp.nstr(actual, 7)}, pred={mp.nstr(pred, 7)}, ratio={mp.nstr(actual/pred, 7)}")

    print("\n=== 3. Unit p-Sine Prufer Variational Identity Check (p = 1.5) ===")
    dR_fd, dR_form, rel_err, mass_D, want_mass = verify_prufer_variation(1.5)
    print(f"  dR/dt (FD)={dR_fd:.10f}, formula={dR_form:.10f}, rel_err={rel_err:.3e}")
    print(f"  int D = {mass_D:.10f}, 1 - R_p = {want_mass:.10f}")
    assert rel_err < 1e-4, f"Prufer variation mismatch: {rel_err}"

    print("\n=== 4. All-p Linear Reduction vs Nonlinear Convex Potentials ===")
    for p in [1.5, 2.0, 3.0]:
        lin_scans = []
        for c in [0.0, 10.0, 30.0, 63.87, 100.0, 200.0, 400.0]:
            _, _, r = plap_eigs(p, lambda x, c=c: c * x)
            lin_scans.append((c, r))
        c_min, r_min = min(lin_scans, key=lambda kv: kv[1])
        print(f"  p={p:.1f} linear scan min on grid: c={c_min:.2f}, R={r_min:.6f}")
        for name, Vf in [
            ("50*x^2", lambda x: 50.0 * x * x),
            ("200*max(0,x-0.4)", lambda x: 200.0 * max(0.0, x - 0.4)),
            ("20*(exp(2x)-1-2x)", lambda x: 20.0 * (math.exp(2.0 * x) - 1.0 - 2.0 * x)),
        ]:
            l1, l2, r = plap_eigs(p, Vf)
            assert r > r_min, f"Expected nonlinear {name} ratio {r} > linear min {r_min}"
            print(f"    {name:20s}: lam1={l1:9.5f}, lam2={l2:9.5f}, R={r:.6f} > {r_min:.6f} [PASS]")

    print("\nALL_CHECKS_PASS")


if __name__ == "__main__":
    main()
