/*
 * Zero-libm IEEE-754 binary64 outward-rounded interval certifier for the
 * p = 2 finite-slope sub-Airy dip:
 *   R_2(64 x) = lambda_2(64 x) / lambda_1(64 x) < a_2 / a_1.
 *
 * Proves:
 *   1. Barta supersolution lower bound lambda_1(64 x) > 36.5 via exact
 *      degree-10 integer polynomial w0(x) with w0(0)=0, w0''(0)=0, w0'(1)=0,
 *      w0(x)/x > 0 and (-w0''(x) + (64x - 36.5) w0(x))/x > 0 on [0, 1].
 *   2. Courant-Fischer 2x2 Ritz upper bound lambda_2(64 x) < 1227/20 = 61.35 via
 *      exact integer polynomials w0, w1 satisfying wj(0)=0, wj'(1)=0 and
 *      Sylvester inertia of (1227/20)*M - H > 0.
 *   3. Zero-libm Airy ODE series enclosure of rho = -Ai'(0)/Ai(0) at t = 7,
 *      plus interval sign-exclusion covering [0, 2.338] (> 0) and
 *      [2.339, 4.087] (< 0) and 4.088 (> 0), plus derivative monotonicity
 *      inside [2.338, 2.339] and [4.087, 4.088], proving unique zeros
 *      a1 in (2.338, 2.339) and a2 in (4.087, 4.088).
 *   4. Strict sub-Airy dip enclosure R_2(64 x) < 1.680822 < 1.747327 < a_2 / a_1.
 *   5. Paired --selftest control and 4 adversarial sabotage mutants.
 *
 * No <math.h>, no <fenv.h>, no libm linkage. Outward rounding uses IEEE-754
 * binary64 ULP stepping on finite round-to-nearest operations with
 * -ffp-contract=off -mno-fma.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double lo;
    double hi;
} iv_t;

static double next_dn(double x) {
    uint64_t u;
    if (x != x) return x;
    if (x == 0.0) return -0x1.0p-1022;
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) u -= 1ULL;
    else u += 1ULL;
    memcpy(&x, &u, sizeof(x));
    return x;
}

static double next_up(double x) {
    uint64_t u;
    if (x != x) return x;
    if (x == 0.0) return 0x1.0p-1022;
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) u += 1ULL;
    else u -= 1ULL;
    memcpy(&x, &u, sizeof(x));
    return x;
}

static iv_t iv_pt(double x) {
    iv_t r = { x, x };
    return r;
}

static iv_t iv_neg(iv_t a) {
    iv_t r = { -a.hi, -a.lo };
    return r;
}

static iv_t iv_add(iv_t a, iv_t b) {
    volatile double s_lo = a.lo + b.lo;
    volatile double s_hi = a.hi + b.hi;
    iv_t r = { next_dn(s_lo), next_up(s_hi) };
    return r;
}

static iv_t iv_sub(iv_t a, iv_t b) {
    return iv_add(a, iv_neg(b));
}

static double min4(double a, double b, double c, double d) {
    double m = a < b ? a : b;
    double n = c < d ? c : d;
    return m < n ? m : n;
}

static double max4(double a, double b, double c, double d) {
    double m = a > b ? a : b;
    double n = c > d ? c : d;
    return m > n ? m : n;
}

static iv_t iv_mul(iv_t a, iv_t b) {
    volatile double p1 = a.lo * b.lo;
    volatile double p2 = a.lo * b.hi;
    volatile double p3 = a.hi * b.lo;
    volatile double p4 = a.hi * b.hi;
    iv_t r = { next_dn(min4(p1, p2, p3, p4)), next_up(max4(p1, p2, p3, p4)) };
    return r;
}

static int g_iv_div_zero = 0;

static iv_t iv_div(iv_t a, iv_t b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        g_iv_div_zero = 1;
        iv_t bad = { -1.0e300, 1.0e300 };
        return bad;
    }
    volatile double inv_lo = 1.0 / b.hi;
    volatile double inv_hi = 1.0 / b.lo;
    iv_t inv = { next_dn(inv_lo), next_up(inv_hi) };
    return iv_mul(a, inv);
}

static iv_t iv_poly(const double *coeffs, int deg, iv_t x) {
    iv_t acc = iv_pt(coeffs[deg]);
    for (int k = deg - 1; k >= 0; --k) {
        acc = iv_add(iv_mul(acc, x), iv_pt(coeffs[k]));
    }
    return acc;
}

#define DEG 10

static const int64_t W0_BASE[DEG + 1] = {
    0LL, 11337480LL, 0LL, -69485640LL, 52102260LL,
    182236320LL, -405745200LL, 350071560LL, -138279015LL,
    15068480LL, 3211488LL
};

static const int64_t W1_BASE[DEG + 1] = {
    0LL, 5599440LL, 0LL, -56200200LL, 15416730LL,
    260634528LL, -452306400LL, 260561160LL, 23353785LL,
    -82608400LL, 24471720LL
};

typedef struct {
    int64_t w0[DEG + 1];
    int64_t w1[DEG + 1];
    iv_t mu1;
    iv_t mu2;
    int corrupt_airy;
} cert_cfg_t;

static cert_cfg_t default_cfg(void) {
    cert_cfg_t cfg;
    memcpy(cfg.w0, W0_BASE, sizeof(W0_BASE));
    memcpy(cfg.w1, W1_BASE, sizeof(W1_BASE));
    cfg.mu1 = iv_pt(36.5);                         /* exact dyadic rational 73/2 = 36.5 */
    cfg.mu2 = iv_div(iv_pt(1227.0), iv_pt(20.0));  /* interval enclosing rational 1227/20 = 61.35 */
    cfg.corrupt_airy = 0;
    return cfg;
}

static int check_poly_bc_int64(const int64_t *w) {
    if (w[0] != 0 || w[2] != 0) return -1;
    int64_t deriv1 = 0;
    for (int m = 1; m <= DEG; ++m) {
        deriv1 += (int64_t)m * w[m];
    }
    if (deriv1 != 0) return -2;
    return 0;
}

/* Second-order centered Taylor enclosure of polynomial on [a, b] <= [0, 1] */
static iv_t iv_poly_taylor2(const double *c, int deg, double a, double b) {
    iv_t x_box = { a, b };
    double m_lo = next_dn(0.5 * (a + b));
    double m_hi = next_up(0.5 * (a + b));
    iv_t m_iv = { m_lo, m_hi };
    double h_val = next_up(next_up(b - a) * 0.5);
    iv_t d_iv = { -h_val, h_val };

    double dc[DEG + 1], ddc[DEG + 1];
    for (int k = 0; k < deg; ++k) dc[k] = (double)(k + 1) * c[k + 1];
    for (int k = 0; k < deg - 1; ++k) ddc[k] = (double)(k + 1) * dc[k + 1];

    iv_t fm = iv_poly(c, deg, m_iv);
    iv_t dfm = (deg >= 1) ? iv_poly(dc, deg - 1, m_iv) : iv_pt(0.0);
    iv_t ddf_box = (deg >= 2) ? iv_poly(ddc, deg - 2, x_box) : iv_pt(0.0);

    iv_t lin = iv_mul(dfm, d_iv);
    iv_t d2 = { 0.0, next_up(0.5 * next_up(h_val * h_val)) };
    iv_t quad = iv_mul(ddf_box, d2);
    return iv_add(fm, iv_add(lin, quad));
}

static int check_barta(const cert_cfg_t *cfg, iv_t *out_min_w_over_x, iv_t *out_min_r_tilde) {
    if (check_poly_bc_int64(cfg->w0) != 0) return -1;
    /* p(x) = w0(x) / x has degree DEG - 1 */
    double p_coeffs[DEG];
    for (int m = 0; m < DEG; ++m) {
        p_coeffs[m] = (double)cfg->w0[m + 1];
    }
    /*
     * R(x) = -w0''(x) + (64 x - mu1) w0(x).
     * Since w0(0)=0 and w0''(0)=0, R(0)=0, so R(x) = x * r_tilde(x),
     * where r_tilde has degree DEG.
     */
    /* Since w0(0)=0 and w0''(0)=0 in int64, R(0) = -2*w0[2] == 0 identically. */
    if (-2LL * cfg->w0[2] != 0LL) return -2;
    iv_t r_full[DEG + 2];
    for (int k = 0; k <= DEG + 1; ++k) r_full[k] = iv_pt(0.0);
    for (int m = 2; m <= DEG; ++m) {
        iv_t term = iv_pt((double)m * (double)(m - 1) * (double)cfg->w0[m]);
        r_full[m - 2] = iv_sub(r_full[m - 2], term);
    }
    for (int m = 1; m <= DEG; ++m) {
        iv_t wm = iv_pt((double)cfg->w0[m]);
        r_full[m] = iv_sub(r_full[m], iv_mul(cfg->mu1, wm));
        r_full[m + 1] = iv_add(r_full[m + 1], iv_mul(iv_pt(64.0), wm));
    }
    iv_t r_tilde[DEG + 1];
    for (int m = 0; m <= DEG; ++m) {
        r_tilde[m] = r_full[m + 1];
    }

    const int n_boxes = 4096;
    double min_p = 1.0e300;
    double min_r = 1.0e300;
    for (int i = 0; i < n_boxes; ++i) {
        double a = (double)i / (double)n_boxes;
        double b = (double)(i + 1) / (double)n_boxes;
        iv_t pv = iv_poly_taylor2(p_coeffs, DEG - 1, a, b);
        /* Evaluate interval-coefficient r_tilde on [a, b] via 2nd-order Taylor */
        iv_t x_box = { a, b };
        double m_lo = next_dn(0.5 * (a + b));
        double m_hi = next_up(0.5 * (a + b));
        iv_t m_iv = { m_lo, m_hi };
        double h_val = next_up(0.5 * next_up(b - a));
        iv_t d_iv = { -h_val, h_val };
        iv_t dr_c[DEG + 1], ddr_c[DEG + 1];
        for (int k = 0; k < DEG; ++k) dr_c[k] = iv_mul(iv_pt((double)(k + 1)), r_tilde[k + 1]);
        for (int k = 0; k < DEG - 1; ++k) ddr_c[k] = iv_mul(iv_pt((double)(k + 1)), dr_c[k + 1]);
        iv_t fm = r_tilde[DEG];
        for (int k = DEG - 1; k >= 0; --k) fm = iv_add(iv_mul(fm, m_iv), r_tilde[k]);
        iv_t dfm = dr_c[DEG - 1];
        for (int k = DEG - 2; k >= 0; --k) dfm = iv_add(iv_mul(dfm, m_iv), dr_c[k]);
        iv_t ddf_b = ddr_c[DEG - 2];
        for (int k = DEG - 3; k >= 0; --k) ddf_b = iv_add(iv_mul(ddf_b, x_box), ddr_c[k]);
        iv_t d2 = { 0.0, next_up(0.5 * next_up(h_val * h_val)) };
        iv_t rv = iv_add(fm, iv_add(iv_mul(dfm, d_iv), iv_mul(ddf_b, d2)));
        if (pv.lo <= 0.0) return -3;
        if (rv.lo <= 0.0) return -4;
        if (pv.lo < min_p) min_p = pv.lo;
        if (rv.lo < min_r) min_r = rv.lo;
    }
    *out_min_w_over_x = iv_pt(min_p);
    *out_min_r_tilde = iv_pt(min_r);
    return 0;
}

static void poly_mul_iv(const iv_t *a, int da, const iv_t *b, int db, iv_t *out) {
    for (int i = 0; i <= da + db; ++i) out[i] = iv_pt(0.0);
    for (int i = 0; i <= da; ++i) {
        for (int j = 0; j <= db; ++j) {
            out[i + j] = iv_add(out[i + j], iv_mul(a[i], b[j]));
        }
    }
}

static iv_t poly_int01_iv(const iv_t *p, int deg) {
    iv_t sum = iv_pt(0.0);
    for (int m = 0; m <= deg; ++m) {
        iv_t term = iv_div(p[m], iv_pt((double)(m + 1)));
        sum = iv_add(sum, term);
    }
    return sum;
}

static int check_ritz_2x2(const cert_cfg_t *cfg, iv_t *out_a00, iv_t *out_det) {
    if (check_poly_bc_int64(cfg->w0) != 0) return -1;
    if (check_poly_bc_int64(cfg->w1) != 0) return -2;

    iv_t P[2][DEG + 1];
    iv_t dP[2][DEG];
    for (int m = 0; m <= DEG; ++m) {
        P[0][m] = iv_pt((double)cfg->w0[m]);
        P[1][m] = iv_pt((double)cfg->w1[m]);
    }
    for (int m = 0; m < DEG; ++m) {
        dP[0][m] = iv_pt((double)(m + 1) * (double)cfg->w0[m + 1]);
        dP[1][m] = iv_pt((double)(m + 1) * (double)cfg->w1[m + 1]);
    }

    iv_t M[2][2], H[2][2];
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            iv_t prod[2 * DEG + 1];
            iv_t xprod[2 * DEG + 2];
            iv_t dprod[2 * DEG - 1];
            poly_mul_iv(P[a], DEG, P[b], DEG, prod);
            xprod[0] = iv_pt(0.0);
            for (int k = 0; k <= 2 * DEG; ++k) xprod[k + 1] = prod[k];
            poly_mul_iv(dP[a], DEG - 1, dP[b], DEG - 1, dprod);
            M[a][b] = poly_int01_iv(prod, 2 * DEG);
            H[a][b] = iv_add(
                poly_int01_iv(dprod, 2 * DEG - 2),
                iv_mul(iv_pt(64.0), poly_int01_iv(xprod, 2 * DEG + 1))
            );
        }
    }

    /* Certify mu2 * M - H is strictly positive definite via Sylvester's criterion */
    iv_t mu2_iv = cfg->mu2;
    iv_t A[2][2];
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            A[a][b] = iv_sub(iv_mul(mu2_iv, M[a][b]), H[a][b]);
        }
    }
    iv_t det = iv_sub(iv_mul(A[0][0], A[1][1]), iv_mul(A[0][1], A[1][0]));
    *out_a00 = A[0][0];
    *out_det = det;
    if (A[0][0].lo <= 0.0 || det.lo <= 0.0) return -3;
    return 0;
}

static void eval_airy_basis(iv_t t, int corrupt, iv_t *out_f, iv_t *out_g, iv_t *out_fp, iv_t *out_gp) {
    const int K = 35;
    iv_t t3 = iv_mul(iv_mul(t, t), t);
    double abs_t = (-t.lo > t.hi) ? -t.lo : t.hi;
    iv_t abs_t_iv = iv_pt(abs_t);
    iv_t abs_t2_iv = iv_mul(abs_t_iv, abs_t_iv);
    iv_t abs_t3_iv = iv_mul(abs_t2_iv, abs_t_iv);

    /* f(t) = sum fk t^(3k), f'(t) = sum_{k>=1} 3k fk t^(3k-1) */
    iv_t f_sum = iv_pt(1.0);
    iv_t fp_sum = iv_pt(0.0);
    iv_t fk = iv_pt(1.0);
    iv_t t_pow = iv_pt(1.0); /* t^(3k) */
    iv_t abs_tp = iv_pt(1.0); /* |t|^(3k) */
    for (int k = 1; k <= K; ++k) {
        double denom = (double)(3 * k - 1) * (double)(3 * k);
        if (corrupt && k == 2) denom += 1.0;
        fk = iv_div(fk, iv_pt(denom));
        iv_t t_pow_m1 = iv_mul(t_pow, iv_mul(t, t)); /* t^(3k-1) */
        fp_sum = iv_add(fp_sum, iv_mul(iv_pt((double)(3 * k)), iv_mul(fk, t_pow_m1)));
        t_pow = iv_mul(t_pow, t3);
        abs_tp = iv_mul(abs_tp, abs_t3_iv);
        f_sum = iv_add(f_sum, iv_mul(fk, t_pow));
    }
    /* Direct interval-enclosed remainder bounds for k >= K+1 on f and f' */
    iv_t denom_f1 = iv_pt((double)(3 * (K + 1) - 1) * (double)(3 * (K + 1)));
    iv_t fk1 = iv_div(fk, denom_f1);
    iv_t ratio_f = iv_div(abs_t3_iv, iv_pt((double)(3 * K + 5) * (double)(3 * K + 6)));
    iv_t one_minus_rf = iv_sub(iv_pt(1.0), ratio_f);
    iv_t first_f = iv_mul(fk1, iv_mul(abs_tp, abs_t3_iv));
    iv_t rem_f_iv = iv_div(first_f, one_minus_rf);
    iv_t first_fp = iv_mul(iv_pt((double)(3 * (K + 1))), iv_mul(fk1, iv_mul(abs_tp, abs_t2_iv)));
    iv_t ratio_fp = iv_mul(
        iv_div(iv_pt((double)(K + 2)), iv_pt((double)(K + 1))),
        ratio_f
    );
    iv_t rem_fp_iv = iv_div(first_fp, iv_sub(iv_pt(1.0), ratio_fp));
    f_sum = iv_add(f_sum, (iv_t){ -rem_f_iv.hi, rem_f_iv.hi });
    fp_sum = iv_add(fp_sum, (iv_t){ -rem_fp_iv.hi, rem_fp_iv.hi });

    /* g(t) = sum gk t^(3k+1), g'(t) = sum (3k+1) gk t^(3k) */
    iv_t g_sum = t;
    iv_t gp_sum = iv_pt(1.0);
    iv_t gk = iv_pt(1.0);
    t_pow = iv_pt(1.0);
    abs_tp = iv_pt(1.0);
    for (int k = 1; k <= K; ++k) {
        double denom = (double)(3 * k) * (double)(3 * k + 1);
        gk = iv_div(gk, iv_pt(denom));
        t_pow = iv_mul(t_pow, t3); /* t^(3k) */
        abs_tp = iv_mul(abs_tp, abs_t3_iv);
        gp_sum = iv_add(gp_sum, iv_mul(iv_pt((double)(3 * k + 1)), iv_mul(gk, t_pow)));
        g_sum = iv_add(g_sum, iv_mul(gk, iv_mul(t_pow, t)));
    }
    /* Direct interval-enclosed remainder bounds for k >= K+1 on g and g' */
    iv_t denom_g1 = iv_pt((double)(3 * (K + 1)) * (double)(3 * (K + 1) + 1));
    iv_t gk1 = iv_div(gk, denom_g1);
    iv_t ratio_g = iv_div(abs_t3_iv, iv_pt((double)(3 * K + 6) * (double)(3 * K + 7)));
    iv_t abs_tp_next = iv_mul(abs_tp, abs_t3_iv); /* |t|^(3K+3) */
    iv_t first_g = iv_mul(gk1, iv_mul(abs_tp_next, abs_t_iv));
    iv_t rem_g_iv = iv_div(first_g, iv_sub(iv_pt(1.0), ratio_g));
    iv_t first_gp = iv_mul(iv_pt((double)(3 * (K + 1) + 1)), iv_mul(gk1, abs_tp_next));
    iv_t ratio_gp = iv_mul(
        iv_div(iv_pt((double)(3 * K + 7)), iv_pt((double)(3 * K + 4))),
        ratio_g
    );
    iv_t rem_gp_iv = iv_div(first_gp, iv_sub(iv_pt(1.0), ratio_gp));
    g_sum = iv_add(g_sum, (iv_t){ -rem_g_iv.hi, rem_g_iv.hi });
    gp_sum = iv_add(gp_sum, (iv_t){ -rem_gp_iv.hi, rem_gp_iv.hi });

    *out_f = f_sum;
    *out_g = g_sum;
    *out_fp = fp_sum;
    *out_gp = gp_sum;
}

static iv_t eval_ai_scaled(iv_t y, iv_t rho, int corrupt) {
    iv_t f, g, fp, gp;
    eval_airy_basis(iv_neg(y), corrupt, &f, &g, &fp, &gp);
    return iv_sub(f, iv_mul(rho, g));
}

static iv_t eval_ai_scaled_taylor1(double a, double b, iv_t rho, int corrupt) {
    double m_lo = next_dn(0.5 * (a + b));
    double m_hi = next_up(0.5 * (a + b));
    iv_t m_iv = { m_lo, m_hi };
    double h_val = next_up(0.5 * next_up(b - a));
    iv_t d_iv = { -h_val, h_val };

    iv_t fm, gm, fpm, gpm;
    eval_airy_basis(iv_neg(m_iv), corrupt, &fm, &gm, &fpm, &gpm);
    iv_t val_m = iv_sub(fm, iv_mul(rho, gm));

    iv_t f_box, g_box, fp_box, gp_box;
    iv_t box = { a, b };
    eval_airy_basis(iv_neg(box), corrupt, &f_box, &g_box, &fp_box, &gp_box);
    /* d/dy [f(-y) - rho g(-y)] = -(f'(-y) - rho g'(-y)) */
    iv_t deriv_box = iv_neg(iv_sub(fp_box, iv_mul(rho, gp_box)));
    return iv_add(val_m, iv_mul(deriv_box, d_iv));
}

static int prove_ai_pos(double a, double b, iv_t rho, int corrupt, int depth) {
    iv_t val = eval_ai_scaled_taylor1(a, b, rho, corrupt);
    if (val.lo > 0.0) return 0;
    if (val.hi <= 0.0 || depth >= 18) return -1;
    double m = 0.5 * (a + b);
    if (prove_ai_pos(a, m, rho, corrupt, depth + 1) != 0) return -1;
    return prove_ai_pos(m, b, rho, corrupt, depth + 1);
}

static int prove_ai_neg(double a, double b, iv_t rho, int corrupt, int depth) {
    iv_t val = eval_ai_scaled_taylor1(a, b, rho, corrupt);
    if (val.hi < 0.0) return 0;
    if (val.lo >= 0.0 || depth >= 18) return -1;
    double m = 0.5 * (a + b);
    if (prove_ai_neg(a, m, rho, corrupt, depth + 1) != 0) return -1;
    return prove_ai_neg(m, b, rho, corrupt, depth + 1);
}

static int check_airy_zeros(int corrupt, iv_t *out_rho, iv_t *out_a1, iv_t *out_a2) {
    /* Bracket rho = -Ai'(0)/Ai(0) in [f'(7)/g'(7), f(7)/g(7)] */
    iv_t f7, g7, fp7, gp7;
    eval_airy_basis(iv_pt(7.0), corrupt, &f7, &g7, &fp7, &gp7);
    iv_t lo_q = iv_div(fp7, gp7);
    iv_t hi_q = iv_div(f7, g7);
    if (lo_q.lo <= 0.0 || lo_q.lo > hi_q.hi) return -1;
    iv_t rho = { lo_q.lo, hi_q.hi };

    /* Enclose rational decimal brackets 2338/1000, 2339/1000, 4087/1000, 4088/1000 outward. */
    iv_t a1_lo_iv = iv_div(iv_pt(2338.0), iv_pt(1000.0));
    iv_t a1_hi_iv = iv_div(iv_pt(2339.0), iv_pt(1000.0));
    iv_t a2_lo_iv = iv_div(iv_pt(4087.0), iv_pt(1000.0));
    iv_t a2_hi_iv = iv_div(iv_pt(4088.0), iv_pt(1000.0));
    if (a1_lo_iv.hi >= a1_hi_iv.lo || a1_hi_iv.hi >= a2_lo_iv.lo || a2_lo_iv.hi >= a2_hi_iv.lo) return -2;

    /* Verify Ai(-y) > 0 on [0, 2338/1000] <= [0, a1_lo_iv.hi] and < 0 on [2339/1000, 4087/1000] <= [a1_hi_iv.lo, a2_lo_iv.hi] */
    for (int i = 0; i < 64; ++i) {
        double x0 = a1_lo_iv.hi * (double)i / 64.0;
        double x1 = a1_lo_iv.hi * (double)(i + 1) / 64.0;
        if (prove_ai_pos(x0, x1, rho, corrupt, 0) != 0) return -2;
    }
    for (int i = 0; i < 64; ++i) {
        double x0 = a1_hi_iv.lo + (a2_lo_iv.hi - a1_hi_iv.lo) * (double)i / 64.0;
        double x1 = a1_hi_iv.lo + (a2_lo_iv.hi - a1_hi_iv.lo) * (double)(i + 1) / 64.0;
        if (prove_ai_neg(x0, x1, rho, corrupt, 0) != 0) return -3;
    }
    /* Verify Ai(-4088/1000) > 0 across entire enclosure a2_hi_iv */
    iv_t v_end = eval_ai_scaled(a2_hi_iv, rho, corrupt);
    if (v_end.lo <= 0.0) return -4;

    /* Certify strict monotonicity across full rational intervals [2338/1000, 2339/1000] and [4087/1000, 4088/1000] */
    iv_t b1 = { a1_lo_iv.lo, a1_hi_iv.hi };
    iv_t b2 = { a2_lo_iv.lo, a2_hi_iv.hi };
    {
        iv_t f1, g1, fp1, gp1;
        eval_airy_basis(iv_neg(b1), corrupt, &f1, &g1, &fp1, &gp1);
        iv_t df1 = iv_neg(iv_sub(fp1, iv_mul(rho, gp1)));
        if (df1.hi >= 0.0) return -5;
    }
    {
        iv_t f2, g2, fp2, gp2;
        eval_airy_basis(iv_neg(b2), corrupt, &f2, &g2, &fp2, &gp2);
        iv_t df2 = iv_neg(iv_sub(fp2, iv_mul(rho, gp2)));
        if (df2.lo <= 0.0) return -6;
    }

    *out_rho = rho;
    *out_a1 = b1;
    *out_a2 = b2;
    return 0;
}

static int run_cert(const cert_cfg_t *cfg, int quiet) {
    iv_t min_wx, min_rt, a00, det, rho, a1, a2;
    int rc;
    g_iv_div_zero = 0;

    rc = check_barta(cfg, &min_wx, &min_rt);
    if (rc != 0) {
        if (!quiet) fprintf(stderr, "FAIL barta check rc=%d\n", rc);
        return 1;
    }
    rc = check_ritz_2x2(cfg, &a00, &det);
    if (rc != 0) {
        if (!quiet) fprintf(stderr, "FAIL ritz 2x2 check rc=%d\n", rc);
        return 2;
    }
    rc = check_airy_zeros(cfg->corrupt_airy, &rho, &a1, &a2);
    if (rc != 0) {
        if (!quiet) fprintf(stderr, "FAIL airy zero bracket rc=%d\n", rc);
        return 3;
    }

    iv_t r_64_up = iv_div(cfg->mu2, cfg->mu1);
    iv_t airy_ratio = iv_div(a2, a1);
    if (r_64_up.hi >= airy_ratio.lo) {
        if (!quiet) fprintf(stderr, "FAIL dip separation: %a >= %a\n", r_64_up.hi, airy_ratio.lo);
        return 4;
    }

    if (g_iv_div_zero) {
        if (!quiet) fprintf(stderr, "FAIL interval division by zero\n");
        return 5;
    }
    if (!quiet) {
        printf("BARTA_MIN_W_OVER_X_LO=%a (%.6f)\n", min_wx.lo, min_wx.lo);
        printf("BARTA_MIN_RTILDE_LO=%a (%.6f)\n", min_rt.lo, min_rt.lo);
        printf("BARTA_LAM1_LOWER_BOUND=%a (%.6f)\n", cfg->mu1.lo, cfg->mu1.lo);
        printf("RITZ_A00_LO=%a (%.6e)\n", a00.lo, a00.lo);
        printf("RITZ_SYLVESTER_DET_LO=%a (%.6e)\n", det.lo, det.lo);
        printf("RITZ_LAM2_UPPER_BOUND=%a (%.6f)\n", cfg->mu2.hi, cfg->mu2.hi);
        printf("AIRY_RHO_ENCLOSURE=[%a, %a] ([%.12f, %.12f])\n", rho.lo, rho.hi, rho.lo, rho.hi);
        printf("AIRY_A1_BRACKET=[%a, %a] ([%.6f, %.6f])\n", a1.lo, a1.hi, a1.lo, a1.hi);
        printf("AIRY_A2_BRACKET=[%a, %a] ([%.6f, %.6f])\n", a2.lo, a2.hi, a2.lo, a2.hi);
        printf("R2_64_UPPER=%a (%.12f)\n", r_64_up.hi, r_64_up.hi);
        printf("AIRY_LIMIT_LOWER=%a (%.12f)\n", airy_ratio.lo, airy_ratio.lo);
        printf("SUB_AIRY_DIP_CERTIFIED=PASS\n");
    }
    return 0;
}

static int run_selftest(void) {
    cert_cfg_t control_cfg = default_cfg();
    int rc_control = run_cert(&control_cfg, 1);
    if (rc_control != 0) return 1;
    printf("SELFTEST control_intact: PASS (rc=0)\n");

    cert_cfg_t mut1 = default_cfg();
    mut1.mu1 = iv_pt(38.0); /* invalid lower bound above true lambda_1 */
    int rc1 = run_cert(&mut1, 1);
    if (rc1 == 0) return 1;
    printf("SELFTEST sabotage_barta_mu1_high: REJECTED (rc=%d != 0)\n", rc1);

    cert_cfg_t mut2 = default_cfg();
    mut2.mu2 = iv_pt(61.0); /* invalid upper bound below true lambda_2 */
    int rc2 = run_cert(&mut2, 1);
    if (rc2 == 0) return 1;
    printf("SELFTEST sabotage_ritz_mu2_low: REJECTED (rc=%d != 0)\n", rc2);

    cert_cfg_t mut3 = default_cfg();
    mut3.corrupt_airy = 1; /* corrupt Airy series recurrence */
    int rc3 = run_cert(&mut3, 1);
    if (rc3 == 0) return 1;
    printf("SELFTEST sabotage_airy_recurrence: REJECTED (rc=%d != 0)\n", rc3);

    cert_cfg_t mut4 = default_cfg();
    for (int m = 0; m <= DEG; ++m) mut4.w0[m] = -mut4.w0[m]; /* preserve BCs, flip global sign of w0 */
    int rc4 = run_cert(&mut4, 1);
    if (rc4 == 0) return 1;
    printf("SELFTEST sabotage_barta_sign: REJECTED (rc=%d != 0)\n", rc4);

    printf("SELFTEST_ALL_PASS (1 control passed, 4/4 sabotage mutants rejected)\n");
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) {
        return run_selftest();
    }
    cert_cfg_t cfg = default_cfg();
    return run_cert(&cfg, 0);
}
