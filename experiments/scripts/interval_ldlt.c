/*
 * Spec S19 — Hardware IEEE-754 Directed-Rounding Interval Sylvester Inertia Verifier
 *
 * Implements Rump's congruence-Gershgorin theorem under hardware FE_UPWARD rounding:
 *
 *   Theorem: Let A_tilde in [A_mid - A_rad, A_mid + A_rad] be real symmetric (n x n),
 *   and let R in R^{n x n} be ANY real finite matrix (e.g., approximate scaled eigenvectors
 *   V * diag(|lambda_i|^{-1/2})).
 *   Let [B_lo, B_hi] be an outward-rounded interval enclosure of R^T A_tilde R:
 *       B_lo <= R^T A_mid R - |R|^T A_rad |R|,   B_hi >= R^T A_mid R + |R|^T A_rad |R|.
 *   For each row i, let r_i >= sum_{j != i} max(|B_lo(i,j)|, |B_hi(i,j)|) (rounded UP).
 *   If for every i in {0, ..., n-1}, either:
 *       B_lo(i,i) - r_i > 0   (i in I_+)   OR   B_hi(i,i) + r_i < 0   (i in I_-),
 *   then:
 *     1. By Gershgorin's Circle Theorem, 0 is NOT an eigenvalue of B_tilde = R^T A_tilde R,
 *        so det(B_tilde) = det(R)^2 * det(A_tilde) != 0. Hence R is AUTOMATICALLY PROVED
 *        nonsingular (det(R) != 0) with zero floating-point assumptions on R!
 *     2. Along the continuous symmetric path B(t) = diag(B_tilde) + t*(B_tilde - diag(B_tilde)),
 *        t in [0, 1], every Gershgorin disk remains strictly separated from 0, so no eigenvalue
 *        can cross 0. By continuity of eigenvalues and Sylvester's Law of Inertia:
 *            inertia(A_tilde) = inertia(R^T A_tilde R) = inertia(diag(B_tilde)) = (|I_-|, |I_+|, 0)
 *        for EVERY real symmetric matrix A_tilde in [A_mid - A_rad, A_mid + A_rad].
 *
 * Compilation (macOS arm64 / Linux x86_64):
 *   cc -O2 -fno-fast-math -fPIC -shared experiments/scripts/interval_ldlt.c -o experiments/scripts/libinterval_ldlt.so -lm
 */

#include <fenv.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#pragma STDC FENV_ACCESS ON

static inline double barrier_d(double x) {
#if defined(__aarch64__)
    __asm__ __volatile__("" : "+w"(x) : : "memory");
#elif defined(__x86_64__) || defined(__i386__)
    __asm__ __volatile__("" : "+x"(x) : : "memory");
#else
    volatile double v = x;
    return v;
#endif
    return x;
}

static inline void mem_barrier(void) {
    __asm__ __volatile__("" : : : "memory");
}

static inline double up_add(double a, double b) {
    return barrier_d(barrier_d(a) + barrier_d(b));
}

static inline double dn_add(double a, double b) {
    return -barrier_d(barrier_d(-a) + barrier_d(-b));
}

static inline double up_mul(double a, double b) {
    return barrier_d(barrier_d(a) * barrier_d(b));
}

static inline double dn_mul(double a, double b) {
    return -barrier_d(barrier_d(-a) * barrier_d(b));
}

/* Runtime self-test proving hardware FE_UPWARD directed rounding is genuinely active. */
int test_fe_upward_active(void) {
    int prev = fegetround();
    if (fesetround(FE_UPWARD) != 0) return 0;
    mem_barrier();
    double one = barrier_d(1.0);
    double tiny = barrier_d(1e-18);
    double up = up_add(one, tiny);
    double dn = dn_add(one, tiny);
    double up_neg = up_add(-one, -tiny);
    double dn_neg = dn_add(-one, -tiny);
    mem_barrier();
    fesetround(prev);
    if (!(up > 1.0 && dn == 1.0 && up_neg == -1.0 && dn_neg < -1.0)) return 0;
    return 1;
}

/*
 * Verify Sylvester inertia of symmetric interval matrix [A_mid - A_rad, A_mid + A_rad]
 * via ANY real finite congruence matrix R (n x n row-major).
 *
 * Return value:
 *   0  : certified success (*out_n_ambig == 0 and *out_min_gap > 0 => R nonsingular & inertia exact!)
 *  -1  : hardware FE_UPWARD self-test failed
 *  -2  : non-finite input or negative radius
 *  -3  : memory allocation failed
 *   1  : completed, but at least one Gershgorin disk contains 0 (*out_n_ambig > 0)
 */
int verify_inertia_congruence_gershgorin(
    int n,
    const double *A_mid,
    const double *A_rad,
    const double *R,
    int *out_n_neg,
    int *out_n_pos,
    int *out_n_ambig,
    double *out_min_gap,
    double *out_max_rad
) {
    if (n <= 0 || !A_mid || !A_rad || !R) return -2;
    if (!test_fe_upward_active()) return -1;

    size_t nn = (size_t)n * (size_t)n;
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            size_t ij = (size_t)i * n + j;
            size_t ji = (size_t)j * n + i;
            if (!isfinite(A_mid[ij]) || !isfinite(A_rad[ij]) || A_rad[ij] < 0.0 ||
                !isfinite(R[ij]) || !isfinite(R[ji]) ||
                A_mid[ij] != A_mid[ji] || A_rad[ij] != A_rad[ji]) {
                return -2;
            }
        }
    }

    /* Transpose R into R_T for cache-friendly inner loops */
    double *R_T = (double *)malloc(nn * sizeof(double));
    double *T_lo = (double *)malloc(nn * sizeof(double));
    double *T_hi = (double *)malloc(nn * sizeof(double));
    if (!R_T || !T_lo || !T_hi) {
        free(R_T); free(T_lo); free(T_hi);
        return -3;
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            R_T[(size_t)j * n + i] = R[(size_t)i * n + j];
        }
    }

    int prev_round = fegetround();
    if (fesetround(FE_UPWARD) != 0) {
        free(R_T); free(T_lo); free(T_hi);
        return -1;
    }
    mem_barrier();

    /* Step 1: [T_lo, T_hi] encloses A * R for every A in [A_mid - A_rad, A_mid + A_rad].
     * Note T(i, j) = sum_k A(i, k) * R(k, j) = sum_k A(i, k) * R_T(j, k). */
    for (int i = 0; i < n; ++i) {
        const double *Am_i = A_mid + (size_t)i * n;
        const double *Ar_i = A_rad + (size_t)i * n;
        double *Tl_i = T_lo + (size_t)i * n;
        double *Th_i = T_hi + (size_t)i * n;
        for (int j = 0; j < n; ++j) {
            const double *Rj = R_T + (size_t)j * n;
            double s_lo = 0.0, s_hi = 0.0, e_hi = 0.0;
            for (int k = 0; k < n; ++k) {
                double rkj = Rj[k];
                double aik = Am_i[k];
                if (aik != 0.0 && rkj != 0.0) {
                    s_hi = up_add(s_hi, up_mul(aik, rkj));
                    s_lo = dn_add(s_lo, dn_mul(aik, rkj));
                }
                double arik = Ar_i[k];
                if (arik != 0.0 && rkj != 0.0) {
                    e_hi = up_add(e_hi, up_mul(arik, fabs(rkj)));
                }
            }
            Tl_i[j] = dn_add(s_lo, -e_hi);
            Th_i[j] = up_add(s_hi,  e_hi);
        }
    }

    /* Step 2: [B_lo(i,j), B_hi(i,j)] encloses sum_k R_T(i, k) * [T_lo(k, j), T_hi(k, j)]! */
    double *row_lo = (double *)malloc((size_t)n * sizeof(double));
    double *row_hi = (double *)malloc((size_t)n * sizeof(double));
    if (!row_lo || !row_hi) {
        mem_barrier();
        fesetround(prev_round);
        free(R_T); free(T_lo); free(T_hi); free(row_lo); free(row_hi);
        return -3;
    }

    int n_neg = 0, n_pos = 0, n_ambig = 0;
    double min_gap = 1e300;
    double max_rad = 0.0;

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            row_lo[j] = 0.0;
            row_hi[j] = 0.0;
        }
        const double *Ri = R_T + (size_t)i * n;
        for (int k = 0; k < n; ++k) {
            double rki = Ri[k];
            if (rki == 0.0) continue;
            const double *Tl_k = T_lo + (size_t)k * n;
            const double *Th_k = T_hi + (size_t)k * n;
            if (rki >= 0.0) {
                for (int j = 0; j < n; ++j) {
                    row_lo[j] = dn_add(row_lo[j], dn_mul(rki, Tl_k[j]));
                    row_hi[j] = up_add(row_hi[j], up_mul(rki, Th_k[j]));
                }
            } else {
                for (int j = 0; j < n; ++j) {
                    row_lo[j] = dn_add(row_lo[j], dn_mul(rki, Th_k[j]));
                    row_hi[j] = up_add(row_hi[j], up_mul(rki, Tl_k[j]));
                }
            }
        }
        double diag_lo = row_lo[i];
        double diag_hi = row_hi[i];
        double row_rad = 0.0;
        for (int j = 0; j < n; ++j) {
            if (j == i) continue;
            double a1 = fabs(row_lo[j]);
            double a2 = fabs(row_hi[j]);
            row_rad = up_add(row_rad, (a2 > a1) ? a2 : a1);
        }
        if (row_rad > max_rad) max_rad = row_rad;
        double pos_gap = dn_add(diag_lo, -row_rad);
        double neg_gap = dn_add(-diag_hi, -row_rad);
        if (!isfinite(diag_lo) || !isfinite(diag_hi) || !isfinite(row_rad)) {
            n_ambig++;
            min_gap = -1.0;
        } else if (pos_gap > 0.0) {
            n_pos++;
            if (pos_gap < min_gap) min_gap = pos_gap;
        } else if (neg_gap > 0.0) {
            n_neg++;
            if (neg_gap < min_gap) min_gap = neg_gap;
        } else {
            n_ambig++;
            double g_max = (pos_gap > neg_gap) ? pos_gap : neg_gap;
            if (g_max < min_gap) min_gap = g_max;
        }
    }

    mem_barrier();
    fesetround(prev_round);
    free(R_T); free(T_lo); free(T_hi); free(row_lo); free(row_hi);

    *out_n_neg = n_neg;
    *out_n_pos = n_pos;
    *out_n_ambig = n_ambig;
    *out_min_gap = min_gap;
    *out_max_rad = max_rad;
    return (n_ambig == 0 && min_gap > 0.0) ? 0 : 1;
}

/* ============================================================================
 * Zero-libm-Trust Hardware IEEE-754 FE_UPWARD Interval Elementary Functions
 * & Sub-Box Hull Evaluator for the Spec S19 3-Term Locked-Jet P=12 Surrogate
 *
 * Every elementary function (sqrt, sin, cos, atan, log, exp, pow) is evaluated
 * strictly from +, -, *, / (and bit-exact frexp/ldexp) using explicit Taylor
 * polynomials + proved remainder bounds under active FE_UPWARD rounding.
 * ============================================================================ */

typedef struct {
    double lo;
    double hi;
} iv_t;

static inline double up_div(double a, double b) {
    return barrier_d(barrier_d(a) / barrier_d(b));
}

static inline double dn_div(double a, double b) {
    return -barrier_d(barrier_d(-a) / barrier_d(b));
}

static inline iv_t iv_make(double lo, double hi) {
    iv_t r = {lo, hi};
    return r;
}

static inline iv_t iv_pt(double x) {
    iv_t r = {x, x};
    return r;
}

static inline iv_t iv_add(iv_t a, iv_t b) {
    return iv_make(dn_add(a.lo, b.lo), up_add(a.hi, b.hi));
}

static inline iv_t iv_sub(iv_t a, iv_t b) {
    return iv_make(dn_add(a.lo, -b.hi), up_add(a.hi, -b.lo));
}

static inline iv_t iv_neg(iv_t a) {
    return iv_make(-a.hi, -a.lo);
}

static inline iv_t iv_hull(iv_t a, iv_t b) {
    return iv_make(a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi);
}

static inline iv_t iv_mul(iv_t a, iv_t b) {
    double l1 = dn_mul(a.lo, b.lo), l2 = dn_mul(a.lo, b.hi);
    double l3 = dn_mul(a.hi, b.lo), l4 = dn_mul(a.hi, b.hi);
    double u1 = up_mul(a.lo, b.lo), u2 = up_mul(a.lo, b.hi);
    double u3 = up_mul(a.hi, b.lo), u4 = up_mul(a.hi, b.hi);
    double lo = l1 < l2 ? l1 : l2;
    double lo2 = l3 < l4 ? l3 : l4;
    if (lo2 < lo) lo = lo2;
    double hi = u1 > u2 ? u1 : u2;
    double hi2 = u3 > u4 ? u3 : u4;
    if (hi2 > hi) hi = hi2;
    return iv_make(lo, hi);
}

static inline iv_t iv_sq(iv_t a) {
    if (a.lo >= 0.0) {
        return iv_make(dn_mul(a.lo, a.lo), up_mul(a.hi, a.hi));
    } else if (a.hi <= 0.0) {
        return iv_make(dn_mul(a.hi, a.hi), up_mul(a.lo, a.lo));
    } else {
        double u1 = up_mul(a.lo, a.lo);
        double u2 = up_mul(a.hi, a.hi);
        return iv_make(0.0, u1 > u2 ? u1 : u2);
    }
}

static inline iv_t iv_div(iv_t a, iv_t b) {
    if (!(b.lo > 0.0 || b.hi < 0.0)) return iv_make(-INFINITY, INFINITY);
    iv_t inv_b = iv_make(dn_div(1.0, b.hi), up_div(1.0, b.lo));
    return iv_mul(a, inv_b);
}

static inline iv_t iv_sqrt_self_verified(iv_t a) {
    if (!isfinite(a.lo) || !isfinite(a.hi)) return iv_make(0.0, INFINITY);
    double lo_in = a.lo > 0.0 ? a.lo : 0.0;
    double hi_in = a.hi > 0.0 ? a.hi : 0.0;
    double s_hi = barrier_d(sqrt(barrier_d(hi_in)));
    while (isfinite(s_hi) && dn_mul(s_hi, s_hi) < hi_in) s_hi = nextafter(s_hi, INFINITY);
    double s_lo = 0.0;
    if (lo_in > 0.0) {
        s_lo = barrier_d(sqrt(barrier_d(lo_in)));
        while (s_lo > 0.0 && up_mul(s_lo, s_lo) > lo_in) s_lo = nextafter(s_lo, 0.0);
        if (s_lo < 0.0) s_lo = 0.0;
    }
    return iv_make(s_lo, s_hi);
}

/* Exact outward-rounded mathematical constants (verified to 53 bits) */
static const iv_t IV_PI      = {3.14159265358979311600, 3.14159265358979356009};
static const iv_t IV_PI_HALF = {1.57079632679489655800, 1.57079632679489678004};
static const iv_t IV_LN2     = {0.69314718055994528623, 0.69314718055994539725};

/* Self-verified sin/cos on |x| <= 0.85 via degree-15/16 Taylor polynomials (rem <= 0.85^17/17! < 2e-16) */
static iv_t iv_sin_small(iv_t x) {
    iv_t x2 = iv_sq(x);
    /* Horner for 1 - x^2/(2*3) + x^4/(2*3*4*5) - ... - x^14/15! */
    iv_t acc = iv_pt(-1.0);
    acc = iv_div(acc, iv_pt(14.0 * 15.0));
    acc = iv_add(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(12.0 * 13.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(10.0 * 11.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(8.0 * 9.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(6.0 * 7.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(4.0 * 5.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(2.0 * 3.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    iv_t s = iv_mul(x, acc);
    return iv_add(s, iv_make(-1e-14, 1e-14));
}

static iv_t iv_cos_small(iv_t x) {
    iv_t x2 = iv_sq(x);
    /* 1 - x^2/2! + x^4/4! - ... + x^16/16! */
    iv_t acc = iv_pt(1.0);
    acc = iv_div(acc, iv_pt(15.0 * 16.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(13.0 * 14.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(11.0 * 12.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(9.0 * 10.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(7.0 * 8.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(5.0 * 6.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(3.0 * 4.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    acc = iv_div(acc, iv_pt(1.0 * 2.0));
    acc = iv_sub(iv_pt(1.0), iv_mul(acc, x2));
    return iv_add(acc, iv_make(-1e-14, 1e-14));
}

static iv_t iv_cos_pt(double t) {
    if (!isfinite(t) || fabs(t) > 1e15) return iv_make(-1.0, 1.0);
    /* Reduce t = k * (pi/2) + r with |r| <= pi/4 + eps < 0.85 */
    long k = (long)floor(t / 1.5707963267948966 + 0.5);
    iv_t r = iv_sub(iv_pt(t), iv_mul(iv_pt((double)k), IV_PI_HALF));
    int q = (int)((k % 4 + 4) % 4);
    iv_t res;
    if (q == 0) res = iv_cos_small(r);
    else if (q == 1) res = iv_neg(iv_sin_small(r));
    else if (q == 2) res = iv_neg(iv_cos_small(r));
    else res = iv_sin_small(r);
    if (res.lo < -1.0) res.lo = -1.0;
    if (res.hi >  1.0) res.hi =  1.0;
    return res;
}

static iv_t iv_sin_pt(double t) {
    if (!isfinite(t) || fabs(t) > 1e15) return iv_make(-1.0, 1.0);
    long k = (long)floor(t / 1.5707963267948966 + 0.5);
    iv_t r = iv_sub(iv_pt(t), iv_mul(iv_pt((double)k), IV_PI_HALF));
    int q = (int)((k % 4 + 4) % 4);
    iv_t res;
    if (q == 0) res = iv_sin_small(r);
    else if (q == 1) res = iv_cos_small(r);
    else if (q == 2) res = iv_neg(iv_sin_small(r));
    else res = iv_neg(iv_cos_small(r));
    if (res.lo < -1.0) res.lo = -1.0;
    if (res.hi >  1.0) res.hi =  1.0;
    return res;
}

static iv_t iv_cos(iv_t x) {
    if (!isfinite(x.lo) || !isfinite(x.hi) || fabs(x.lo) > 1e15 || fabs(x.hi) > 1e15 || (x.hi - x.lo) >= 6.3) {
        return iv_make(-1.0, 1.0);
    }
    iv_t res = iv_hull(iv_cos_pt(x.lo), iv_cos_pt(x.hi));
    /* Check if any extremum k*pi lies in [x.lo, x.hi] */
    long k0 = (long)floor(x.lo / 3.141592653589793 - 1.0);
    long k1 = (long)ceil(x.hi / 3.141592653589793 + 1.0);
    for (long k = k0; k <= k1; ++k) {
        iv_t kp = iv_mul(iv_pt((double)k), IV_PI);
        if (kp.hi >= x.lo && kp.lo <= x.hi) {
            if ((k & 1L) == 0) res.hi = 1.0;
            else res.lo = -1.0;
        }
    }
    return res;
}

static iv_t iv_sin(iv_t x) {
    if (!isfinite(x.lo) || !isfinite(x.hi) || fabs(x.lo) > 1e15 || fabs(x.hi) > 1e15 || (x.hi - x.lo) >= 6.3) {
        return iv_make(-1.0, 1.0);
    }
    iv_t res = iv_hull(iv_sin_pt(x.lo), iv_sin_pt(x.hi));
    /* Check if any extremum (2k+1)*pi/2 lies in [x.lo, x.hi] */
    long k0 = (long)floor((x.lo - 1.5707963267948966) / 3.141592653589793 - 1.0);
    long k1 = (long)ceil((x.hi - 1.5707963267948966) / 3.141592653589793 + 1.0);
    for (long k = k0; k <= k1; ++k) {
        iv_t crit = iv_mul(iv_pt((double)(2 * k + 1)), IV_PI_HALF);
        if (crit.hi >= x.lo && crit.lo <= x.hi) {
            if ((k & 1L) == 0) res.hi = 1.0;
            else res.lo = -1.0;
        }
    }
    return res;
}

/* Self-verified atan(v) for v >= 0 via double half-angle reduction -> [0, 0.415], degree-31 Taylor */
static iv_t iv_atan_nonneg_pt(double v) {
    if (isnan(v)) return iv_make(0.0, IV_PI_HALF.hi);
    if (v <= 0.0) return iv_pt(0.0);
    if (isinf(v)) return IV_PI_HALF;
    if (v >= 1e15) {
        /* Exact: pi/2 - 1/v < atan(v) < pi/2 for all v > 0 */
        return iv_make(dn_add(IV_PI_HALF.lo, -up_div(1.0, v)), IV_PI_HALF.hi);
    }
    iv_t t = iv_pt(v);
    for (int step = 0; step < 2; ++step) {
        iv_t denom = iv_add(iv_pt(1.0), iv_sqrt_self_verified(iv_add(iv_pt(1.0), iv_sq(t))));
        t = iv_div(t, denom);
    }
    /* Now t in [0, tan(pi/8) = 0.4143]; alternating series sum_{k=0}^{15} (-1)^k t^{2k+1}/(2k+1)
     * has tail <= 0.415^33/33 < 8e-15; 4*tail < 4e-14 << 1e-13! */
    iv_t t2 = iv_sq(t);
    iv_t acc = iv_pt(0.0);
    for (int k = 15; k >= 0; --k) {
        iv_t term = iv_div(iv_pt((k & 1) ? -1.0 : 1.0), iv_pt((double)(2 * k + 1)));
        acc = iv_add(term, iv_mul(acc, t2));
    }
    iv_t res = iv_mul(iv_pt(4.0), iv_mul(t, acc));
    return iv_add(res, iv_make(-1e-13, 1e-13));
}

static iv_t iv_atan2_q1(iv_t y, iv_t x) {
    /* First quadrant x.lo > 0, y.lo >= 0; atan2(y, x) = atan(y/x) is monotone increasing in y/x! */
    iv_t q = iv_div(y, x);
    if (q.lo < 0.0) q.lo = 0.0;
    iv_t a_lo = iv_atan_nonneg_pt(q.lo);
    iv_t a_hi = iv_atan_nonneg_pt(q.hi);
    return iv_make(a_lo.lo, a_hi.hi);
}

/* Self-verified log(v) for v > 0 via bit-exact frexp + s=(m-1)/(m+1) in [-0.172, 0.172] */
static iv_t iv_log_pt(double v) {
    if (isnan(v)) return iv_make(-INFINITY, INFINITY);
    if (v <= 0.0) return iv_make(-INFINITY, -INFINITY);
    if (isinf(v)) return iv_make(INFINITY, INFINITY);
    int e = 0;
    double m = frexp(v, &e);
    if (m < 0.7071067811865476) {
        m *= 2.0;
        e -= 1;
    }
    /* s = (m - 1) / (m + 1) in [-0.1716, +0.1716] */
    iv_t mv = iv_pt(m);
    iv_t s = iv_div(iv_sub(mv, iv_pt(1.0)), iv_add(mv, iv_pt(1.0)));
    iv_t s2 = iv_sq(s);
    /* 2 * sum_{k=0}^{9} s^{2k+1} / (2k+1); rem <= 2 * 0.172^21 / (21*(1-0.03)) < 1e-17 */
    iv_t acc = iv_pt(0.0);
    for (int k = 9; k >= 0; --k) {
        iv_t term = iv_div(iv_pt(1.0), iv_pt((double)(2 * k + 1)));
        acc = iv_add(term, iv_mul(acc, s2));
    }
    iv_t ln_m = iv_add(iv_mul(iv_pt(2.0), iv_mul(s, acc)), iv_make(-1e-14, 1e-14));
    return iv_add(ln_m, iv_mul(iv_pt((double)e), IV_LN2));
}

static iv_t iv_log(iv_t x) {
    if (isnan(x.lo) || isnan(x.hi)) return iv_make(-INFINITY, INFINITY);
    if (x.hi <= 0.0) return iv_make(-INFINITY, -INFINITY);
    double lo = (x.lo <= 0.0) ? -INFINITY : iv_log_pt(x.lo).lo;
    double hi = isinf(x.hi) ? INFINITY : iv_log_pt(x.hi).hi;
    return iv_make(lo, hi);
}

/* Self-verified exp(v) via v = k*ln2 + t (|t| <= 0.35), degree-16 Taylor + exact normal-range ldexp */
static iv_t iv_exp_pt(double v) {
    if (isnan(v)) return iv_make(0.0, INFINITY);
    if (isinf(v)) return v > 0.0 ? iv_pt(INFINITY) : iv_pt(0.0);
    if (v > 700.0) return iv_make(1e300, INFINITY);
    /* Strictly above IEEE-754 subnormal cutoff (-708.396) so ldexp is bit-exact with zero rounding! */
    if (v < -700.0) return iv_make(0.0, 1e-303);
    int k = (int)floor(v / 0.6931471805599453 + 0.5);
    iv_t t = iv_sub(iv_pt(v), iv_mul(iv_pt((double)k), IV_LN2));
    iv_t acc = iv_pt(1.0);
    for (int n = 16; n >= 1; --n) {
        acc = iv_add(iv_pt(1.0), iv_mul(iv_div(acc, iv_pt((double)n)), t));
    }
    acc = iv_add(acc, iv_make(-1e-14, 1e-14));
    if (acc.lo < 0.0) acc.lo = 0.0;
    return iv_make(ldexp(acc.lo, k), ldexp(acc.hi, k));
}

static iv_t iv_exp(iv_t x) {
    if (isnan(x.lo) || isnan(x.hi)) return iv_make(0.0, INFINITY);
    iv_t a = iv_exp_pt(x.lo);
    iv_t b = iv_exp_pt(x.hi);
    return iv_make(a.lo, b.hi);
}

static iv_t iv_pow_pos(iv_t r, iv_t alpha) {
    if (isnan(r.lo) || isnan(r.hi) || isnan(alpha.lo) || isnan(alpha.hi)) {
        return iv_make(0.0, INFINITY);
    }
    if (r.lo <= 0.0) {
        if (alpha.lo > 0.0) {
            double hi = (r.hi <= 0.0) ? 0.0 : (isinf(r.hi) ? INFINITY : iv_exp(iv_mul(alpha, iv_log_pt(r.hi))).hi);
            return iv_make(0.0, hi);
        }
        if (alpha.hi < 0.0) {
            double lo = (r.hi <= 0.0 || isinf(r.hi)) ? 0.0 : iv_exp(iv_mul(alpha, iv_log_pt(r.hi))).lo;
            return iv_make(lo, INFINITY);
        }
        return iv_make(0.0, INFINITY);
    }
    if (isinf(r.hi)) return iv_make(0.0, INFINITY);
    return iv_exp(iv_mul(alpha, iv_log(r)));
}

static iv_t iv_pow_nonneg_pos_exp(iv_t r, iv_t alpha) {
    /* r.lo >= 0, alpha.lo > 0 (monotone non-decreasing in r!) */
    if (isnan(r.lo) || isnan(r.hi) || !(alpha.lo > 0.0)) return iv_make(0.0, INFINITY);
    double lo = (r.lo <= 0.0) ? 0.0 : (isinf(r.lo) ? INFINITY : iv_exp(iv_mul(alpha, iv_log_pt(r.lo))).lo);
    double hi = (r.hi <= 0.0) ? 0.0 : (isinf(r.hi) ? INFINITY : iv_exp(iv_mul(alpha, iv_log_pt(r.hi))).hi);
    return iv_make(lo, hi);
}

int test_iv_elem_funcs(void) {
    int prev = fegetround();
    if (fesetround(FE_UPWARD) != 0) return 0;
    mem_barrier();
    int ok = 1;
    iv_t c60 = iv_cos(iv_div(IV_PI, iv_pt(3.0)));
    if (!(c60.lo <= 0.5 && c60.hi >= 0.5 && (c60.hi - c60.lo) < 1e-12)) ok = 0;
    iv_t s30 = iv_sin(iv_div(IV_PI, iv_pt(6.0)));
    if (!(s30.lo <= 0.5 && s30.hi >= 0.5 && (s30.hi - s30.lo) < 1e-12)) ok = 0;
    iv_t a1 = iv_atan2_q1(iv_pt(1.0), iv_pt(1.0));
    iv_t pi4 = iv_div(IV_PI, iv_pt(4.0));
    if (!(a1.lo <= pi4.hi && a1.hi >= pi4.lo && (a1.hi - a1.lo) < 1e-11)) ok = 0;
    iv_t p2 = iv_pow_pos(iv_pt(4.0), iv_pt(1.5));
    if (!(p2.lo <= 8.0 && p2.hi >= 8.0 && (p2.hi - p2.lo) < 1e-11)) ok = 0;
    /* P1-3 & P2-2 domain-guard self-tests (log/pow at 0, atan at +inf, exp subnormal guard): */
    iv_t lg0 = iv_log(iv_make(0.0, 1e-3));
    if (!(isinf(lg0.lo) && lg0.lo < 0.0 && isfinite(lg0.hi) && lg0.hi > -6.91 && lg0.hi < -6.90)) ok = 0;
    iv_t pw0 = iv_pow_pos(iv_make(0.0, 0.01), iv_pt(-0.356));
    if (!(isfinite(pw0.lo) && pw0.lo > 5.0 && pw0.lo < 5.2 && isinf(pw0.hi) && pw0.hi > 0.0)) ok = 0;
    iv_t at_inf = iv_atan_nonneg_pt(INFINITY);
    if (!(at_inf.lo == IV_PI_HALF.lo && at_inf.hi == IV_PI_HALF.hi)) ok = 0;
    iv_t ex_sub = iv_exp_pt(-720.0);
    if (!(ex_sub.lo == 0.0 && ex_sub.hi >= 1e-303)) ok = 0;
    mem_barrier();
    fesetround(prev);
    return ok;
}

/*
 * Outward-rounded FE_UPWARD sub-box hull evaluator for the Spec S19 3-term locked-jet
 * P=12 Bernstein surrogate h_N(xi, eta) over [xi_lo, xi_hi] x [eta_lo, eta_hi] subset T_hat.
 *
 * Output array out[22] = {
 *   hu_lo, hu_hi, hv_lo, hv_hi, huu_lo, huu_hi, huv_lo, huv_hi, hvv_lo, hvv_hi,
 *   J_lo, J_hi, G11_lo, G11_hi, G12_lo, G12_hi, G22_lo, G22_hi,
 *   A2_lo, A2_hi, F_A2_lo, F_A2_hi  (where F_A2 = r_y^{4 - 2*nu2} * A2!)
 * }
 */
int eval_surrogate_hull_fe_upward(
    double xi_lo, double xi_hi,
    double eta_lo, double eta_hi,
    int n_sub,
    int need_2nd,
    double c2_val,
    double a3nu_val,
    int P,
    int n_poly,
    const int *poly_i,
    const int *poly_j,
    const int *poly_k,
    const double *poly_a,
    const int *poly_fact,
    int n_cheb2,
    const double *cheb2,
    int n_cheb3,
    const double *cheb3,
    double *out22
) {
    if (n_sub <= 0 || P > 16 || n_cheb2 > 20 || n_cheb3 > 20 || !out22) return -2;
    if (!test_fe_upward_active()) return -1;

    int prev = fegetround();
    if (fesetround(FE_UPWARD) != 0) return -1;
    mem_barrier();

    iv_t sq2 = iv_sqrt_self_verified(iv_pt(2.0));
    iv_t sq3 = iv_sqrt_self_verified(iv_pt(3.0));
    iv_t sq6 = iv_sqrt_self_verified(iv_pt(6.0));
    iv_t s0  = iv_sub(iv_pt(3.0), iv_mul(iv_pt(2.0), sq2));
    iv_t th_w = iv_atan2_q1(sq2, iv_pt(1.0));
    iv_t nu   = iv_div(IV_PI, iv_mul(iv_pt(2.0), th_w));
    iv_t alp2 = iv_sub(iv_mul(iv_pt(2.0), nu), iv_pt(1.0));
    iv_t alp3 = iv_sub(iv_mul(iv_pt(3.0), nu), iv_pt(2.0));
    iv_t nu3  = iv_mul(iv_pt(3.0), nu);
    iv_t exp_F = iv_sub(iv_pt(4.0), iv_mul(iv_pt(2.0), nu));

    iv_t M00 = iv_sub(sq6, sq3);
    iv_t M01 = iv_sub(sq3, iv_div(iv_mul(iv_pt(2.0), sq6), iv_pt(3.0)));
    iv_t M11 = iv_div(iv_pt(2.0), sq3);
    iv_t au1 = iv_neg(M00);

    iv_t c2 = iv_pt(c2_val);
    iv_t c2_2 = iv_sq(c2);
    iv_t c2_3 = iv_mul(c2_2, c2);
    iv_t a3nu = iv_pt(a3nu_val);
    iv_t sc_ch = iv_div(iv_pt(-2.0), th_w);
    iv_t sc_ch2 = iv_sq(sc_ch);

    int initialized = 0;
    iv_t h_hu={0,0}, h_hv={0,0}, h_huu={0,0}, h_huv={0,0}, h_hvv={0,0};
    iv_t h_J={0,0}, h_G11={0,0}, h_G12={0,0}, h_G22={0,0}, h_A2={0,0}, h_F={0,0};

    iv_t xi_span = iv_pt(up_add(xi_hi, -xi_lo));
    iv_t et_span = iv_pt(up_add(eta_hi, -eta_lo));
    int nx = (xi_hi > xi_lo) ? n_sub : 1;
    int ny = (eta_hi > eta_lo) ? n_sub : 1;

    for (int ix = 0; ix < nx; ++ix) {
        iv_t xL = (ix == 0) ? iv_pt(xi_lo) : iv_add(iv_pt(xi_lo), iv_div(iv_mul(xi_span, iv_pt((double)ix)), iv_pt((double)nx)));
        iv_t xR = (ix == nx - 1) ? iv_pt(xi_hi) : iv_add(iv_pt(xi_lo), iv_div(iv_mul(xi_span, iv_pt((double)(ix + 1))), iv_pt((double)nx)));
        iv_t xi = iv_make(xL.lo < 0.0 ? 0.0 : xL.lo, xR.hi > 0.25 ? 0.25 : xR.hi);
        if (xi.lo > xi.hi) xi = iv_pt(xi.hi);

        for (int iy = 0; iy < ny; ++iy) {
            iv_t yL = (iy == 0) ? iv_pt(eta_lo) : iv_add(iv_pt(eta_lo), iv_div(iv_mul(et_span, iv_pt((double)iy)), iv_pt((double)ny)));
            iv_t yR = (iy == ny - 1) ? iv_pt(eta_hi) : iv_add(iv_pt(eta_lo), iv_div(iv_mul(et_span, iv_pt((double)(iy + 1))), iv_pt((double)ny)));
            iv_t eta = iv_make(yL.lo < 0.0 ? 0.0 : yL.lo, yR.hi > 0.25 ? 0.25 : yR.hi);
            if (eta.lo > eta.hi) eta = iv_pt(eta.hi);
            /* Skip sub-box strictly outside proved true domain {0 <= eta <= xi <= 1/4} */
            if (eta.lo > xi.hi && initialized) continue;
            if (eta.lo > xi.hi && nx * ny > 1) continue;

            iv_t y1 = iv_add(iv_mul(M00, xi), iv_mul(M01, eta));
            iv_t y2 = iv_mul(M11, eta);
            if (y1.lo < 0.0) y1.lo = 0.0;
            if (y1.hi < 0.0) y1.hi = 0.0;
            if (y2.lo < 0.0) y2.lo = 0.0;
            if (y2.hi < 0.0) y2.hi = 0.0;
            iv_t r2 = iv_add(iv_sq(y1), iv_sq(y2));
            iv_t r = iv_sqrt_self_verified(r2);

            iv_t th, cth, sth;
            if (eta.lo == 0.0 && eta.hi == 0.0) {
                th = iv_pt(0.0); cth = iv_pt(1.0); sth = iv_pt(0.0);
            } else if (r.lo == 0.0 || y1.lo == 0.0) {
                th = iv_make(0.0, th_w.hi);
                cth = iv_make(iv_div(iv_pt(1.0), sq3).lo, 1.0);
                sth = iv_make(0.0, iv_div(sq2, sq3).hi);
            } else {
                th = iv_atan2_q1(y2, y1);
                if (th.lo < 0.0) th.lo = 0.0;
                if (th.hi > th_w.hi) th.hi = th_w.hi;
                cth = iv_cos(th);
                sth = iv_sin(th);
            }

            /* Evaluate q1 (exact harmonic nu), q3h (exact harmonic 3*nu), q2 (cheb2), q3 (cheb3) */
            iv_t hu = s0, hv = s0;
            iv_t huu = iv_pt(0.0), huv = iv_pt(0.0), hvv = iv_pt(0.0);

            /* Helper macro for exact harmonic mode (nu and 3*nu) */
            for (int hm = 0; hm < 2; ++hm) {
                iv_t alp = (hm == 0) ? nu : nu3;
                iv_t sc  = (hm == 0) ? c2 : a3nu;
                iv_t am1 = iv_sub(alp, iv_pt(1.0));
                iv_t ra1 = iv_pow_nonneg_pos_exp(r, am1);
                iv_t ang1 = iv_mul(am1, th);
                iv_t wy1 = iv_mul(iv_mul(alp, ra1), iv_cos(ang1));
                iv_t wy2 = iv_neg(iv_mul(iv_mul(alp, ra1), iv_sin(ang1)));
                hu = iv_add(hu, iv_mul(sc, iv_mul(au1, wy1)));
                hv = iv_add(hv, iv_mul(sc, iv_add(iv_mul(M01, wy1), iv_mul(M11, wy2))));
                if (need_2nd) {
                    iv_t am2 = iv_sub(alp, iv_pt(2.0));
                    iv_t ra2 = (am2.lo > 0.0) ? iv_pow_nonneg_pos_exp(r, am2) : iv_pow_pos(r, am2);
                    iv_t fac2 = iv_mul(iv_mul(alp, am1), ra2);
                    iv_t ang2 = iv_mul(am2, th);
                    iv_t wy11 = iv_mul(fac2, iv_cos(ang2));
                    iv_t wy12 = iv_neg(iv_mul(fac2, iv_sin(ang2)));
                    iv_t wy22 = iv_neg(wy11);
                    huu = iv_add(huu, iv_mul(sc, iv_mul(iv_sq(au1), wy11)));
                    huv = iv_add(huv, iv_mul(sc, iv_add(iv_mul(iv_mul(au1, M01), wy11), iv_mul(iv_mul(au1, M11), wy12))));
                    hvv = iv_add(hvv, iv_mul(sc, iv_add(iv_add(iv_mul(iv_sq(M01), wy11), iv_mul(iv_mul(iv_pt(2.0), iv_mul(M01, M11)), wy12)), iv_mul(iv_sq(M11), wy22))));
                }
            }

            /* Non-harmonic Chebyshev modes q2 and q3 */
            iv_t x_ch = iv_sub(iv_pt(1.0), iv_div(iv_mul(iv_pt(2.0), th), th_w));
            iv_t T[20], Tp[20], Tpp[20];
            int n_max_ch = n_cheb2 > n_cheb3 ? n_cheb2 : n_cheb3;
            T[0] = iv_pt(1.0); Tp[0] = iv_pt(0.0); Tpp[0] = iv_pt(0.0);
            if (n_max_ch > 1) { T[1] = x_ch; Tp[1] = iv_pt(1.0); Tpp[1] = iv_pt(0.0); }
            for (int j = 2; j < n_max_ch; ++j) {
                T[j]   = iv_sub(iv_mul(iv_mul(iv_pt(2.0), x_ch), T[j - 1]), T[j - 2]);
                Tp[j]  = iv_sub(iv_add(iv_mul(iv_pt(2.0), T[j - 1]), iv_mul(iv_mul(iv_pt(2.0), x_ch), Tp[j - 1])), Tp[j - 2]);
                if (need_2nd) {
                    Tpp[j] = iv_sub(iv_add(iv_mul(iv_pt(4.0), Tp[j - 1]), iv_mul(iv_mul(iv_pt(2.0), x_ch), Tpp[j - 1])), Tpp[j - 2]);
                }
            }
            for (int cm = 0; cm < 2; ++cm) {
                iv_t alp = (cm == 0) ? alp2 : alp3;
                iv_t sc  = (cm == 0) ? c2_2 : c2_3;
                const double *cc = (cm == 0) ? cheb2 : cheb3;
                int nc = (cm == 0) ? n_cheb2 : n_cheb3;
                iv_t f = iv_pt(0.0), fp = iv_pt(0.0), fpp = iv_pt(0.0);
                for (int j = 0; j < nc; ++j) {
                    iv_t cj = iv_pt(cc[j]);
                    f = iv_add(f, iv_mul(cj, T[j]));
                    fp = iv_add(fp, iv_mul(cj, Tp[j]));
                    if (need_2nd) fpp = iv_add(fpp, iv_mul(cj, Tpp[j]));
                }
                fp = iv_mul(sc_ch, fp);
                if (need_2nd) fpp = iv_mul(sc_ch2, fpp);
                iv_t am1 = iv_sub(alp, iv_pt(1.0));
                iv_t ra1 = iv_pow_nonneg_pos_exp(r, am1);
                iv_t wr = iv_mul(iv_mul(alp, ra1), f);
                iv_t wtr = iv_mul(ra1, fp);
                iv_t wy1 = iv_sub(iv_mul(wr, cth), iv_mul(wtr, sth));
                iv_t wy2 = iv_add(iv_mul(wr, sth), iv_mul(wtr, cth));
                hu = iv_add(hu, iv_mul(sc, iv_mul(au1, wy1)));
                hv = iv_add(hv, iv_mul(sc, iv_add(iv_mul(M01, wy1), iv_mul(M11, wy2))));
                if (need_2nd) {
                    iv_t am2 = iv_sub(alp, iv_pt(2.0));
                    iv_t ra2 = (am2.lo > 0.0) ? iv_pow_nonneg_pos_exp(r, am2) : iv_pow_pos(r, am2);
                    iv_t wrr = iv_mul(iv_mul(iv_mul(alp, am1), ra2), f);
                    iv_t wrt = iv_mul(iv_mul(am1, ra2), fp);
                    iv_t wtt = iv_mul(ra2, iv_add(fpp, iv_mul(alp, f)));
                    iv_t c2t = iv_sq(cth), s2t = iv_sq(sth), cst = iv_mul(cth, sth);
                    iv_t wy11 = iv_add(iv_sub(iv_mul(c2t, wrr), iv_mul(iv_pt(2.0), iv_mul(cst, wrt))), iv_mul(s2t, wtt));
                    iv_t wy12 = iv_add(iv_mul(cst, iv_sub(wrr, wtt)), iv_mul(iv_sub(c2t, s2t), wrt));
                    iv_t wy22 = iv_add(iv_add(iv_mul(s2t, wrr), iv_mul(iv_pt(2.0), iv_mul(cst, wrt))), iv_mul(c2t, wtt));
                    huu = iv_add(huu, iv_mul(sc, iv_mul(iv_sq(au1), wy11)));
                    huv = iv_add(huv, iv_mul(sc, iv_add(iv_mul(iv_mul(au1, M01), wy11), iv_mul(iv_mul(au1, M11), wy12))));
                    hvv = iv_add(hvv, iv_mul(sc, iv_add(iv_add(iv_mul(iv_sq(M01), wy11), iv_mul(iv_mul(iv_pt(2.0), iv_mul(M01, M11)), wy12)), iv_mul(iv_sq(M11), wy22))));
                }
            }

            /* Bernstein O(r^4) polynomial of degree P */
            iv_t z1 = iv_mul(iv_pt(4.0), iv_sub(xi, eta));
            iv_t z2 = iv_mul(iv_pt(4.0), eta);
            iv_t z3 = iv_sub(iv_pt(1.0), iv_mul(iv_pt(4.0), xi));
            if (z1.lo < 0.0) z1.lo = 0.0; if (z1.hi > 1.0) z1.hi = 1.0;
            if (z2.lo < 0.0) z2.lo = 0.0; if (z2.hi > 1.0) z2.hi = 1.0;
            if (z3.lo < 0.0) z3.lo = 0.0; if (z3.hi > 1.0) z3.hi = 1.0;
            iv_t p1[17], p2[17], p3[17];
            p1[0] = p2[0] = p3[0] = iv_pt(1.0);
            for (int d = 1; d <= P; ++d) {
                p1[d] = iv_mul(p1[d - 1], z1);
                p2[d] = iv_mul(p2[d - 1], z2);
                p3[d] = iv_mul(p3[d - 1], z3);
            }
            for (int idx = 0; idx < n_poly; ++idx) {
                int i = poly_i[idx], j = poly_j[idx], k = poly_k[idx];
                iv_t cf = iv_mul(iv_pt(poly_a[idx]), iv_pt((double)poly_fact[idx]));
                iv_t f1 = (i > 0) ? iv_mul(cf, iv_mul(iv_pt((double)i), iv_mul(iv_mul(p1[i - 1], p2[j]), p3[k]))) : iv_pt(0.0);
                iv_t f2 = (j > 0) ? iv_mul(cf, iv_mul(iv_pt((double)j), iv_mul(iv_mul(p1[i], p2[j - 1]), p3[k]))) : iv_pt(0.0);
                iv_t f3 = (k > 0) ? iv_mul(cf, iv_mul(iv_pt((double)k), iv_mul(iv_mul(p1[i], p2[j]), p3[k - 1]))) : iv_pt(0.0);
                hu = iv_add(hu, iv_mul(iv_pt(4.0), iv_sub(f3, f1)));
                hv = iv_add(hv, iv_mul(iv_pt(4.0), iv_sub(f2, f1)));
                if (need_2nd) {
                    iv_t f11 = (i > 1) ? iv_mul(cf, iv_mul(iv_pt((double)(i * (i - 1))), iv_mul(iv_mul(p1[i - 2], p2[j]), p3[k]))) : iv_pt(0.0);
                    iv_t f22 = (j > 1) ? iv_mul(cf, iv_mul(iv_pt((double)(j * (j - 1))), iv_mul(iv_mul(p1[i], p2[j - 2]), p3[k]))) : iv_pt(0.0);
                    iv_t f33 = (k > 1) ? iv_mul(cf, iv_mul(iv_pt((double)(k * (k - 1))), iv_mul(iv_mul(p1[i], p2[j]), p3[k - 2]))) : iv_pt(0.0);
                    iv_t f12 = (i > 0 && j > 0) ? iv_mul(cf, iv_mul(iv_pt((double)(i * j)), iv_mul(iv_mul(p1[i - 1], p2[j - 1]), p3[k]))) : iv_pt(0.0);
                    iv_t f13 = (i > 0 && k > 0) ? iv_mul(cf, iv_mul(iv_pt((double)(i * k)), iv_mul(iv_mul(p1[i - 1], p2[j]), p3[k - 1]))) : iv_pt(0.0);
                    iv_t f23 = (j > 0 && k > 0) ? iv_mul(cf, iv_mul(iv_pt((double)(j * k)), iv_mul(iv_mul(p1[i], p2[j - 1]), p3[k - 1]))) : iv_pt(0.0);
                    huu = iv_add(huu, iv_mul(iv_pt(16.0), iv_add(iv_sub(f11, iv_mul(iv_pt(2.0), f13)), f33)));
                    huv = iv_add(huv, iv_mul(iv_pt(16.0), iv_add(iv_sub(iv_sub(f11, f12), f13), f23)));
                    hvv = iv_add(hvv, iv_mul(iv_pt(16.0), iv_add(iv_sub(f11, iv_mul(iv_pt(2.0), f12)), f22)));
                }
            }

            iv_t omv = iv_sub(iv_pt(1.0), hv);
            iv_t hu2 = iv_sq(hu), omv2 = iv_sq(omv);
            iv_t D2 = iv_add(iv_add(iv_pt(2.0), iv_mul(iv_pt(2.0), hu2)), omv2);
            iv_t D  = iv_sqrt_self_verified(D2);
            iv_t J   = iv_mul(iv_pt(0.5), D);
            iv_t G11 = iv_div(iv_add(iv_pt(2.0), omv2), D);
            iv_t G12 = iv_div(iv_neg(iv_mul(hu, omv)), D);
            iv_t G22 = iv_div(iv_add(iv_pt(1.0), hu2), D);

            iv_t A2 = iv_pt(0.0), F_A2 = iv_pt(0.0);
            if (need_2nd) {
                iv_t gi11 = iv_div(iv_mul(iv_pt(2.0), iv_add(iv_pt(2.0), omv2)), D2);
                iv_t gi12 = iv_div(iv_mul(iv_pt(2.0), iv_mul(hu, omv)), D2);
                iv_t gi22 = iv_div(iv_mul(iv_pt(2.0), iv_add(iv_pt(1.0), hu2)), D2);
                iv_t M11_ = iv_div(iv_add(iv_mul(gi11, huu), iv_mul(gi12, huv)), D);
                iv_t M12_ = iv_div(iv_add(iv_mul(gi11, huv), iv_mul(gi12, hvv)), D);
                iv_t M21_ = iv_div(iv_add(iv_mul(gi12, huu), iv_mul(gi22, huv)), D);
                iv_t M22_ = iv_div(iv_add(iv_mul(gi12, huv), iv_mul(gi22, hvv)), D);
                A2 = iv_add(iv_add(iv_sq(M11_), iv_mul(iv_pt(2.0), iv_mul(M12_, M21_))), iv_sq(M22_));
                F_A2 = iv_mul(iv_pow_nonneg_pos_exp(r, exp_F), A2);
            }

            if (!initialized) {
                h_hu = hu; h_hv = hv; h_huu = huu; h_huv = huv; h_hvv = hvv;
                h_J = J; h_G11 = G11; h_G12 = G12; h_G22 = G22; h_A2 = A2; h_F = F_A2;
                initialized = 1;
            } else {
                h_hu = iv_hull(h_hu, hu); h_hv = iv_hull(h_hv, hv);
                h_huu = iv_hull(h_huu, huu); h_huv = iv_hull(h_huv, huv); h_hvv = iv_hull(h_hvv, hvv);
                h_J = iv_hull(h_J, J);
                h_G11 = iv_hull(h_G11, G11); h_G12 = iv_hull(h_G12, G12); h_G22 = iv_hull(h_G22, G22);
                h_A2 = iv_hull(h_A2, A2); h_F = iv_hull(h_F, F_A2);
            }
        }
    }

    mem_barrier();
    fesetround(prev);
    if (!initialized) return -3;

    out22[0] = h_hu.lo;  out22[1] = h_hu.hi;
    out22[2] = h_hv.lo;  out22[3] = h_hv.hi;
    out22[4] = h_huu.lo; out22[5] = h_huu.hi;
    out22[6] = h_huv.lo; out22[7] = h_huv.hi;
    out22[8] = h_hvv.lo; out22[9] = h_hvv.hi;
    out22[10] = h_J.lo;   out22[11] = h_J.hi;
    out22[12] = h_G11.lo; out22[13] = h_G11.hi;
    out22[14] = h_G12.lo; out22[15] = h_G12.hi;
    out22[16] = h_G22.lo; out22[17] = h_G22.hi;
    out22[18] = h_A2.lo;  out22[19] = h_A2.hi;
    out22[20] = h_F.lo;   out22[21] = h_F.hi;
    return 0;
}

/* ============================================================================
 * Part 3: Hardware IEEE-754 FE_UPWARD Complete 2D H_bar Weierstrass <-> Surrogate
 * Bridge Certifier (Zero Black Boxes, Zero libm Transcendental Trust!)
 * ============================================================================ */

typedef struct {
    iv_t re;
    iv_t im;
} civ_t;

static inline civ_t civ_make(iv_t re, iv_t im) {
    civ_t z = {re, im};
    return z;
}

static inline civ_t civ_pt(double re, double im) {
    civ_t z = {{re, re}, {im, im}};
    return z;
}

static inline civ_t civ_add(civ_t a, civ_t b) {
    return civ_make(iv_add(a.re, b.re), iv_add(a.im, b.im));
}

static inline civ_t civ_sub(civ_t a, civ_t b) {
    return civ_make(iv_sub(a.re, b.re), iv_sub(a.im, b.im));
}

static inline civ_t civ_neg(civ_t a) {
    return civ_make(iv_neg(a.re), iv_neg(a.im));
}

static inline civ_t civ_mul(civ_t a, civ_t b) {
    return civ_make(
        iv_sub(iv_mul(a.re, b.re), iv_mul(a.im, b.im)),
        iv_add(iv_mul(a.re, b.im), iv_mul(a.im, b.re))
    );
}

static inline civ_t civ_scale(civ_t a, iv_t s) {
    return civ_make(iv_mul(a.re, s), iv_mul(a.im, s));
}

static inline civ_t civ_sq(civ_t a) {
    return civ_make(iv_sub(iv_sq(a.re), iv_sq(a.im)), iv_mul(iv_pt(2.0), iv_mul(a.re, a.im)));
}

static inline iv_t civ_abs2(civ_t a) {
    return iv_add(iv_sq(a.re), iv_sq(a.im));
}

static inline iv_t civ_abs(civ_t a) {
    return iv_sqrt_self_verified(civ_abs2(a));
}

static inline civ_t civ_bloat(civ_t a, double r) {
    return civ_make(iv_make(dn_add(a.re.lo, -r), up_add(a.re.hi, r)),
                    iv_make(dn_add(a.im.lo, -r), up_add(a.im.hi, r)));
}

static inline civ_t civ_inv(civ_t a, int *err) {
    iv_t d = civ_abs2(a);
    if (!(d.lo > 0.0)) { *err = 1; return civ_pt(0.0, 0.0); }
    return civ_make(iv_div(a.re, d), iv_div(iv_neg(a.im), d));
}

static inline civ_t civ_div(civ_t a, civ_t b, int *err) {
    civ_t ib = civ_inv(b, err);
    if (*err) return civ_pt(0.0, 0.0);
    return civ_mul(a, ib);
}

static iv_t iv_atan_any(iv_t q) {
    /* Monotone increasing atan on any real interval [q.lo, q.hi] */
    iv_t a_lo = (q.lo >= 0.0) ? iv_atan_nonneg_pt(q.lo) : iv_neg(iv_atan_nonneg_pt(-q.lo));
    iv_t a_hi = (q.hi >= 0.0) ? iv_atan_nonneg_pt(q.hi) : iv_neg(iv_atan_nonneg_pt(-q.hi));
    return iv_make(a_lo.lo, a_hi.hi);
}

/* branch: 0 = "right" (-pi/2, pi/2), 1 = "uhp" [0, pi], 2 = "lhp" [-pi, 0] */
static civ_t civ_polar_pow(civ_t z, iv_t p, int branch, int *err) {
    iv_t r = civ_abs(z);
    if (!(r.lo > 0.0)) { *err = 1; return civ_pt(0.0, 0.0); }
    iv_t arg;
    if (branch == 0) {
        if (!(z.re.lo > 0.0)) { *err = 1; return civ_pt(0.0, 0.0); }
        arg = iv_atan_any(iv_div(z.im, z.re));
    } else if (branch == 1) {
        if (z.re.lo > 0.0) {
            arg = iv_atan_any(iv_div(z.im, z.re));
        } else if (z.re.hi < 0.0) {
            if (z.im.lo < 0.0) { *err = 1; return civ_pt(0.0, 0.0); }
            arg = iv_sub(IV_PI, iv_atan_any(iv_div(z.im, iv_neg(z.re))));
        } else {
            if (!(z.im.lo > 0.0)) { *err = 1; return civ_pt(0.0, 0.0); }
            arg = iv_sub(IV_PI_HALF, iv_atan_any(iv_div(z.re, z.im)));
        }
    } else {
        /* lhp: conj(z) in uhp */
        iv_t zim = iv_neg(z.im);
        if (z.re.lo > 0.0) {
            arg = iv_neg(iv_atan_any(iv_div(zim, z.re)));
        } else if (z.re.hi < 0.0) {
            if (zim.lo < 0.0) { *err = 1; return civ_pt(0.0, 0.0); }
            arg = iv_neg(iv_sub(IV_PI, iv_atan_any(iv_div(zim, iv_neg(z.re)))));
        } else {
            if (!(zim.lo > 0.0)) { *err = 1; return civ_pt(0.0, 0.0); }
            arg = iv_neg(iv_sub(IV_PI_HALF, iv_atan_any(iv_div(z.re, zim))));
        }
    }
    iv_t rp = iv_pow_pos(r, p);
    iv_t ang = iv_mul(p, arg);
    return civ_make(iv_mul(rp, iv_cos(ang)), iv_mul(rp, iv_sin(ang)));
}

static inline double iv_abs_ub(iv_t a) {
    double m1 = fabs(a.lo), m2 = fabs(a.hi);
    return m1 > m2 ? m1 : m2;
}

/* Self-contained 2nd-order centered Taylor 2F1(a, b; c; w) with exact geometric tail bound (zero wrapping!) */
static civ_t civ_hyp2f1_series(iv_t a_p, iv_t b_p, iv_t c_p, civ_t w, int N, int *err) {
    double w_abs_ub = civ_abs(w).hi;
    /* Adaptive exact truncation order: tail <= |c_N| * |w|^N / (1 - rho_t) is ALWAYS rigorously enclosed! */
    if (w_abs_ub < 0.03 && N > 12) N = 12;
    else if (w_abs_ub < 0.12 && N > 16) N = 16;
    else if (w_abs_ub < 0.25 && N > 22) N = 22;
    else if (w_abs_ub < 0.45 && N > 32) N = 32;
    if (N > 90 || !(c_p.lo > 0.0)) { *err = 1; return civ_pt(0.0, 0.0); }
    iv_t coeffs[92];
    coeffs[0] = iv_pt(1.0);
    for (int n = 0; n < N; ++n) {
        iv_t num = iv_mul(iv_add(a_p, iv_pt((double)n)), iv_add(b_p, iv_pt((double)n)));
        iv_t den = iv_mul(iv_add(c_p, iv_pt((double)n)), iv_pt((double)(n + 1)));
        coeffs[n + 1] = iv_mul(coeffs[n], iv_div(num, den));
    }
    int is_box = ((w.re.hi - w.re.lo) > 0.0) || ((w.im.hi - w.im.lo) > 0.0);
    civ_t acc;
    double m2_rem = 0.0;
    if (!is_box) {
        acc = civ_make(coeffs[N - 1], iv_pt(0.0));
        for (int n = N - 2; n >= 0; --n) {
            acc = civ_add(civ_mul(acc, w), civ_make(coeffs[n], iv_pt(0.0)));
        }
    } else {
        double xm = 0.5 * (w.re.lo + w.re.hi);
        double ym = 0.5 * (w.im.lo + w.im.hi);
        civ_t w0 = civ_pt(xm, ym);
        civ_t dw = civ_sub(w, w0);
        double rho = civ_abs(dw).hi;
        civ_t acc0 = civ_make(coeffs[N - 1], iv_pt(0.0));
        civ_t acc1 = civ_make(iv_mul(coeffs[N - 1], iv_pt((double)(N - 1))), iv_pt(0.0));
        for (int n = N - 2; n >= 0; --n) {
            acc0 = civ_add(civ_mul(acc0, w0), civ_make(coeffs[n], iv_pt(0.0)));
            if (n >= 1) {
                acc1 = civ_add(civ_mul(acc1, w0), civ_make(iv_mul(coeffs[n], iv_pt((double)n)), iv_pt(0.0)));
            }
        }
        double m2_h = 0.0;
        for (int n = N - 1; n >= 2; --n) {
            double c_ub = iv_abs_ub(coeffs[n]);
            m2_h = up_add(up_mul(m2_h, w_abs_ub), up_mul(c_ub, (double)(n * (n - 1))));
        }
        m2_rem = up_mul(0.5, up_mul(m2_h, up_mul(rho, rho)));
        acc = civ_add(acc0, civ_mul(acc1, dw));
    }
    double diff_ac = iv_abs_ub(iv_sub(a_p, c_p));
    double diff_b1 = iv_abs_ub(iv_sub(b_p, iv_pt(1.0)));
    double r1 = up_add(1.0, up_div(diff_ac, dn_add(c_p.lo, (double)N)));
    double r2 = up_add(1.0, up_div(diff_b1, (double)(N + 1)));
    double rho_t = up_mul(up_mul(r1, r2), w_abs_ub);
    if (!(rho_t < 0.99)) { *err = 1; return civ_pt(0.0, 0.0); }
    double w_pow = 1.0;
    for (int k = 0; k < N; ++k) w_pow = up_mul(w_pow, w_abs_ub);
    double tN_ub = up_mul(iv_abs_ub(coeffs[N]), w_pow);
    double rem_tail = up_div(tN_ub, dn_add(1.0, -rho_t));
    double rem_tot = up_add(rem_tail, m2_rem);
    return civ_bloat(acc, rem_tot);
}

typedef struct {
    /* Weierstrass parameters (outward-rounded from 35-digit mpmath.iv) */
    iv_t a, b, c, beta, p_v, th_w, nu2, scale, M_x;
    iv_t L11, L12, L21, L22, M11, M12, M21, M22;
    civ_t A_m, B_m, C_m, D_m, det_mob;
    civ_t A_over_C, det_over_C, two_scale_over_det, two_scale_over_pv_det, det_sq_over_4scale;
    iv_t det_mob_abs2;
    /* Precomputed ODE centers from 120-digit mpmath.iv */
    int n_ode, ode_N;
    civ_t ode_z[12];
    double ode_r_safe[12], ode_R_maj[12], ode_K1[12], ode_K2[12];
    const double *ode_cs1_lo, *ode_cs1_hi; /* layout: [idx * ode_N * 2 + n*2 + {0:re,1:im}] */
    const double *ode_cs2_lo, *ode_cs2_hi;
    /* Surrogate parameters */
    iv_t sq2, sq3, sq6, s0, alp2, alp3, nu3, M00, M01, M11_lin, au1;
    iv_t c2, c2_2, c2_3, a3nu, sc_ch, sc_ch2;
    int P, n_poly, n_cheb2, n_cheb3;
    const int *poly_i, *poly_j, *poly_k, *poly_fact;
    const double *poly_a, *cheb2, *cheb3;
    /* Bridge targets & accumulators */
    double tgt_G, tgt_J, tgt_A;
    double eps_G, eps_J, eps_A, max_w;
    long n_boxes;
    int max_depth_hit, n_depth_cap;
    int err;
} bridge_ctx_t;

typedef struct {
    civ_t g, dgdh;
    int has_dgdh;
    iv_t hu, hv, J, G11, G12, G22, A2;
    civ_t Phi[3];
} geom_t;

typedef struct {
    iv_t hu, hv, huu, huv, hvv, J, G11, G12, G22, A2;
} surr_out_t;

static void eval_surr_fast(const bridge_ctx_t *ctx, iv_t xi, iv_t eta, int need_2nd, surr_out_t *out) {
    if (xi.lo < 0.0) xi.lo = 0.0; if (xi.hi > 0.25) xi.hi = 0.25;
    if (eta.lo < 0.0) eta.lo = 0.0; if (eta.hi > 0.25) eta.hi = 0.25;
    if (xi.lo > xi.hi) xi = iv_pt(xi.hi);
    if (eta.lo > eta.hi) eta = iv_pt(eta.hi);

    iv_t y1 = iv_add(iv_mul(ctx->M00, xi), iv_mul(ctx->M01, eta));
    iv_t y2 = iv_mul(ctx->M11_lin, eta);
    if (y1.lo < 0.0) y1.lo = 0.0; if (y1.hi < 0.0) y1.hi = 0.0;
    if (y2.lo < 0.0) y2.lo = 0.0; if (y2.hi < 0.0) y2.hi = 0.0;
    iv_t r = iv_sqrt_self_verified(iv_add(iv_sq(y1), iv_sq(y2)));

    iv_t th, cth, sth;
    if (eta.lo == 0.0 && eta.hi == 0.0) {
        th = iv_pt(0.0); cth = iv_pt(1.0); sth = iv_pt(0.0);
    } else if (r.lo == 0.0 || y1.lo == 0.0) {
        th = iv_make(0.0, ctx->th_w.hi);
        cth = iv_make(iv_div(iv_pt(1.0), ctx->sq3).lo, 1.0);
        sth = iv_make(0.0, iv_div(ctx->sq2, ctx->sq3).hi);
    } else {
        th = iv_atan2_q1(y2, y1);
        if (th.lo < 0.0) th.lo = 0.0;
        if (th.hi > ctx->th_w.hi) th.hi = ctx->th_w.hi;
        cth = iv_cos(th);
        sth = iv_sin(th);
    }

    iv_t hu = ctx->s0, hv = ctx->s0;
    iv_t huu = iv_pt(0.0), huv = iv_pt(0.0), hvv = iv_pt(0.0);

    for (int hm = 0; hm < 2; ++hm) {
        iv_t alp = (hm == 0) ? ctx->nu2 : ctx->nu3;
        iv_t sc  = (hm == 0) ? ctx->c2  : ctx->a3nu;
        iv_t am1 = iv_sub(alp, iv_pt(1.0));
        iv_t ra1 = iv_pow_nonneg_pos_exp(r, am1);
        iv_t ang1 = iv_mul(am1, th);
        iv_t wy1 = iv_mul(iv_mul(alp, ra1), iv_cos(ang1));
        iv_t wy2 = iv_neg(iv_mul(iv_mul(alp, ra1), iv_sin(ang1)));
        hu = iv_add(hu, iv_mul(sc, iv_mul(ctx->au1, wy1)));
        hv = iv_add(hv, iv_mul(sc, iv_add(iv_mul(ctx->M01, wy1), iv_mul(ctx->M11_lin, wy2))));
        if (need_2nd) {
            iv_t am2 = iv_sub(alp, iv_pt(2.0));
            iv_t ra2 = (am2.lo > 0.0) ? iv_pow_nonneg_pos_exp(r, am2) : iv_pow_pos(r, am2);
            iv_t fac2 = iv_mul(iv_mul(alp, am1), ra2);
            iv_t ang2 = iv_mul(am2, th);
            iv_t wy11 = iv_mul(fac2, iv_cos(ang2));
            iv_t wy12 = iv_neg(iv_mul(fac2, iv_sin(ang2)));
            iv_t wy22 = iv_neg(wy11);
            huu = iv_add(huu, iv_mul(sc, iv_mul(iv_sq(ctx->au1), wy11)));
            huv = iv_add(huv, iv_mul(sc, iv_add(iv_mul(iv_mul(ctx->au1, ctx->M01), wy11), iv_mul(iv_mul(ctx->au1, ctx->M11_lin), wy12))));
            hvv = iv_add(hvv, iv_mul(sc, iv_add(iv_add(iv_mul(iv_sq(ctx->M01), wy11), iv_mul(iv_mul(iv_pt(2.0), iv_mul(ctx->M01, ctx->M11_lin)), wy12)), iv_mul(iv_sq(ctx->M11_lin), wy22))));
        }
    }

    iv_t x_ch = iv_sub(iv_pt(1.0), iv_div(iv_mul(iv_pt(2.0), th), ctx->th_w));
    iv_t T[20], Tp[20], Tpp[20];
    int n_max_ch = ctx->n_cheb2 > ctx->n_cheb3 ? ctx->n_cheb2 : ctx->n_cheb3;
    T[0] = iv_pt(1.0); Tp[0] = iv_pt(0.0); Tpp[0] = iv_pt(0.0);
    if (n_max_ch > 1) { T[1] = x_ch; Tp[1] = iv_pt(1.0); Tpp[1] = iv_pt(0.0); }
    for (int j = 2; j < n_max_ch; ++j) {
        T[j]   = iv_sub(iv_mul(iv_mul(iv_pt(2.0), x_ch), T[j - 1]), T[j - 2]);
        Tp[j]  = iv_sub(iv_add(iv_mul(iv_pt(2.0), T[j - 1]), iv_mul(iv_mul(iv_pt(2.0), x_ch), Tp[j - 1])), Tp[j - 2]);
        if (need_2nd) {
            Tpp[j] = iv_sub(iv_add(iv_mul(iv_pt(4.0), Tp[j - 1]), iv_mul(iv_mul(iv_pt(2.0), x_ch), Tpp[j - 1])), Tpp[j - 2]);
        }
    }
    for (int cm = 0; cm < 2; ++cm) {
        iv_t alp = (cm == 0) ? ctx->alp2 : ctx->alp3;
        iv_t sc  = (cm == 0) ? ctx->c2_2 : ctx->c2_3;
        const double *cc = (cm == 0) ? ctx->cheb2 : ctx->cheb3;
        int nc = (cm == 0) ? ctx->n_cheb2 : ctx->n_cheb3;
        iv_t f = iv_pt(0.0), fp = iv_pt(0.0), fpp = iv_pt(0.0);
        for (int j = 0; j < nc; ++j) {
            iv_t cj = iv_pt(cc[j]);
            f = iv_add(f, iv_mul(cj, T[j]));
            fp = iv_add(fp, iv_mul(cj, Tp[j]));
            if (need_2nd) fpp = iv_add(fpp, iv_mul(cj, Tpp[j]));
        }
        fp = iv_mul(ctx->sc_ch, fp);
        if (need_2nd) fpp = iv_mul(ctx->sc_ch2, fpp);
        iv_t am1 = iv_sub(alp, iv_pt(1.0));
        iv_t ra1 = iv_pow_nonneg_pos_exp(r, am1);
        iv_t wr = iv_mul(iv_mul(alp, ra1), f);
        iv_t wtr = iv_mul(ra1, fp);
        iv_t wy1 = iv_sub(iv_mul(wr, cth), iv_mul(wtr, sth));
        iv_t wy2 = iv_add(iv_mul(wr, sth), iv_mul(wtr, cth));
        hu = iv_add(hu, iv_mul(sc, iv_mul(ctx->au1, wy1)));
        hv = iv_add(hv, iv_mul(sc, iv_add(iv_mul(ctx->M01, wy1), iv_mul(ctx->M11_lin, wy2))));
        if (need_2nd) {
            iv_t am2 = iv_sub(alp, iv_pt(2.0));
            iv_t ra2 = (am2.lo > 0.0) ? iv_pow_nonneg_pos_exp(r, am2) : iv_pow_pos(r, am2);
            iv_t wrr = iv_mul(iv_mul(iv_mul(alp, am1), ra2), f);
            iv_t wrt = iv_mul(iv_mul(am1, ra2), fp);
            iv_t wtt = iv_mul(ra2, iv_add(fpp, iv_mul(alp, f)));
            iv_t c2t = iv_sq(cth), s2t = iv_sq(sth), cst = iv_mul(cth, sth);
            iv_t wy11 = iv_add(iv_sub(iv_mul(c2t, wrr), iv_mul(iv_pt(2.0), iv_mul(cst, wrt))), iv_mul(s2t, wtt));
            iv_t wy12 = iv_add(iv_mul(cst, iv_sub(wrr, wtt)), iv_mul(iv_sub(c2t, s2t), wrt));
            iv_t wy22 = iv_add(iv_add(iv_mul(s2t, wrr), iv_mul(iv_pt(2.0), iv_mul(cst, wrt))), iv_mul(c2t, wtt));
            huu = iv_add(huu, iv_mul(sc, iv_mul(iv_sq(ctx->au1), wy11)));
            huv = iv_add(huv, iv_mul(sc, iv_add(iv_mul(iv_mul(ctx->au1, ctx->M01), wy11), iv_mul(iv_mul(ctx->au1, ctx->M11_lin), wy12))));
            hvv = iv_add(hvv, iv_mul(sc, iv_add(iv_add(iv_mul(iv_sq(ctx->M01), wy11), iv_mul(iv_mul(iv_pt(2.0), iv_mul(ctx->M01, ctx->M11_lin)), wy12)), iv_mul(iv_sq(ctx->M11_lin), wy22))));
        }
    }

    iv_t z1 = iv_mul(iv_pt(4.0), iv_sub(xi, eta));
    iv_t z2 = iv_mul(iv_pt(4.0), eta);
    iv_t z3 = iv_sub(iv_pt(1.0), iv_mul(iv_pt(4.0), xi));
    if (z1.lo < 0.0) z1.lo = 0.0; if (z1.hi > 1.0) z1.hi = 1.0;
    if (z2.lo < 0.0) z2.lo = 0.0; if (z2.hi > 1.0) z2.hi = 1.0;
    if (z3.lo < 0.0) z3.lo = 0.0; if (z3.hi > 1.0) z3.hi = 1.0;
    iv_t p1[17], p2[17], p3[17];
    p1[0] = p2[0] = p3[0] = iv_pt(1.0);
    for (int d = 1; d <= ctx->P; ++d) {
        p1[d] = iv_mul(p1[d - 1], z1);
        p2[d] = iv_mul(p2[d - 1], z2);
        p3[d] = iv_mul(p3[d - 1], z3);
    }
    for (int idx = 0; idx < ctx->n_poly; ++idx) {
        int i = ctx->poly_i[idx], j = ctx->poly_j[idx], k = ctx->poly_k[idx];
        iv_t cf = iv_mul(iv_pt(ctx->poly_a[idx]), iv_pt((double)ctx->poly_fact[idx]));
        iv_t f1 = (i > 0) ? iv_mul(cf, iv_mul(iv_pt((double)i), iv_mul(iv_mul(p1[i - 1], p2[j]), p3[k]))) : iv_pt(0.0);
        iv_t f2 = (j > 0) ? iv_mul(cf, iv_mul(iv_pt((double)j), iv_mul(iv_mul(p1[i], p2[j - 1]), p3[k]))) : iv_pt(0.0);
        iv_t f3 = (k > 0) ? iv_mul(cf, iv_mul(iv_pt((double)k), iv_mul(iv_mul(p1[i], p2[j]), p3[k - 1]))) : iv_pt(0.0);
        hu = iv_add(hu, iv_mul(iv_pt(4.0), iv_sub(f3, f1)));
        hv = iv_add(hv, iv_mul(iv_pt(4.0), iv_sub(f2, f1)));
        if (need_2nd) {
            iv_t f11 = (i > 1) ? iv_mul(cf, iv_mul(iv_pt((double)(i * (i - 1))), iv_mul(iv_mul(p1[i - 2], p2[j]), p3[k]))) : iv_pt(0.0);
            iv_t f22 = (j > 1) ? iv_mul(cf, iv_mul(iv_pt((double)(j * (j - 1))), iv_mul(iv_mul(p1[i], p2[j - 2]), p3[k]))) : iv_pt(0.0);
            iv_t f33 = (k > 1) ? iv_mul(cf, iv_mul(iv_pt((double)(k * (k - 1))), iv_mul(iv_mul(p1[i], p2[j]), p3[k - 2]))) : iv_pt(0.0);
            iv_t f12 = (i > 0 && j > 0) ? iv_mul(cf, iv_mul(iv_pt((double)(i * j)), iv_mul(iv_mul(p1[i - 1], p2[j - 1]), p3[k]))) : iv_pt(0.0);
            iv_t f13 = (i > 0 && k > 0) ? iv_mul(cf, iv_mul(iv_pt((double)(i * k)), iv_mul(iv_mul(p1[i - 1], p2[j]), p3[k - 1]))) : iv_pt(0.0);
            iv_t f23 = (j > 0 && k > 0) ? iv_mul(cf, iv_mul(iv_pt((double)(j * k)), iv_mul(iv_mul(p1[i], p2[j - 1]), p3[k - 1]))) : iv_pt(0.0);
            huu = iv_add(huu, iv_mul(iv_pt(16.0), iv_add(iv_sub(f11, iv_mul(iv_pt(2.0), f13)), f33)));
            huv = iv_add(huv, iv_mul(iv_pt(16.0), iv_add(iv_sub(iv_sub(f11, f12), f13), f23)));
            hvv = iv_add(hvv, iv_mul(iv_pt(16.0), iv_add(iv_sub(f11, iv_mul(iv_pt(2.0), f12)), f22)));
        }
    }

    iv_t omv = iv_sub(iv_pt(1.0), hv);
    iv_t hu2 = iv_sq(hu), omv2 = iv_sq(omv);
    iv_t D2 = iv_add(iv_add(iv_pt(2.0), iv_mul(iv_pt(2.0), hu2)), omv2);
    iv_t D  = iv_sqrt_self_verified(D2);
    out->hu = hu; out->hv = hv; out->huu = huu; out->huv = huv; out->hvv = hvv;
    out->J = iv_mul(iv_pt(0.5), D);
    out->G11 = iv_div(iv_add(iv_pt(2.0), omv2), D);
    out->G12 = iv_div(iv_neg(iv_mul(hu, omv)), D);
    out->G22 = iv_div(iv_add(iv_pt(1.0), hu2), D);
    if (need_2nd) {
        iv_t gi11 = iv_div(iv_mul(iv_pt(2.0), iv_add(iv_pt(2.0), omv2)), D2);
        iv_t gi12 = iv_div(iv_mul(iv_pt(2.0), iv_mul(hu, omv)), D2);
        iv_t gi22 = iv_div(iv_mul(iv_pt(2.0), iv_add(iv_pt(1.0), hu2)), D2);
        iv_t M11_ = iv_div(iv_add(iv_mul(gi11, huu), iv_mul(gi12, huv)), D);
        iv_t M12_ = iv_div(iv_add(iv_mul(gi11, huv), iv_mul(gi12, hvv)), D);
        iv_t M21_ = iv_div(iv_add(iv_mul(gi12, huu), iv_mul(gi22, huv)), D);
        iv_t M22_ = iv_div(iv_add(iv_mul(gi12, huv), iv_mul(gi22, hvv)), D);
        out->A2 = iv_add(iv_add(iv_sq(M11_), iv_mul(iv_pt(2.0), iv_mul(M12_, M21_))), iv_sq(M22_));
    } else {
        out->A2 = iv_pt(0.0);
    }
}

static void eval_surr_subhull(const bridge_ctx_t *ctx, iv_t xi_b, iv_t eta_b, int n_sub, int need_2nd, surr_out_t *out) {
    if (n_sub <= 1 || (xi_b.hi <= xi_b.lo && eta_b.hi <= eta_b.lo)) {
        eval_surr_fast(ctx, xi_b, eta_b, need_2nd, out);
        return;
    }
    int nx = (xi_b.hi > xi_b.lo) ? n_sub : 1;
    int ny = (eta_b.hi > eta_b.lo) ? n_sub : 1;
    iv_t xspan = iv_pt(up_add(xi_b.hi, -xi_b.lo));
    iv_t yspan = iv_pt(up_add(eta_b.hi, -eta_b.lo));
    int init = 0;
    for (int ix = 0; ix < nx; ++ix) {
        iv_t xL = (ix == 0) ? iv_pt(xi_b.lo) : iv_add(iv_pt(xi_b.lo), iv_div(iv_mul(xspan, iv_pt((double)ix)), iv_pt((double)nx)));
        iv_t xR = (ix == nx - 1) ? iv_pt(xi_b.hi) : iv_add(iv_pt(xi_b.lo), iv_div(iv_mul(xspan, iv_pt((double)(ix + 1))), iv_pt((double)nx)));
        iv_t xs = iv_make(xL.lo, xR.hi);
        for (int iy = 0; iy < ny; ++iy) {
            iv_t yL = (iy == 0) ? iv_pt(eta_b.lo) : iv_add(iv_pt(eta_b.lo), iv_div(iv_mul(yspan, iv_pt((double)iy)), iv_pt((double)ny)));
            iv_t yR = (iy == ny - 1) ? iv_pt(eta_b.hi) : iv_add(iv_pt(eta_b.lo), iv_div(iv_mul(yspan, iv_pt((double)(iy + 1))), iv_pt((double)ny)));
            iv_t ys = iv_make(yL.lo, yR.hi);
            if (ys.lo > xs.hi && (init || nx * ny > 1)) continue;
            surr_out_t s;
            eval_surr_fast(ctx, xs, ys, need_2nd, &s);
            if (!init) { *out = s; init = 1; }
            else {
                out->hu = iv_hull(out->hu, s.hu); out->hv = iv_hull(out->hv, s.hv);
                out->huu = iv_hull(out->huu, s.huu); out->huv = iv_hull(out->huv, s.huv); out->hvv = iv_hull(out->hvv, s.hvv);
                out->J = iv_hull(out->J, s.J);
                out->G11 = iv_hull(out->G11, s.G11); out->G12 = iv_hull(out->G12, s.G12); out->G22 = iv_hull(out->G22, s.G22);
                out->A2 = iv_hull(out->A2, s.A2);
            }
        }
    }
    if (!init) eval_surr_fast(ctx, xi_b, eta_b, need_2nd, out);
}

static civ_t mobius_g_c(const bridge_ctx_t *ctx, civ_t u1, civ_t u2, civ_t denom_u, int *err) {
    if (civ_abs2(u1).lo > 1e-6) {
        civ_t s = civ_div(u2, u1, err);
        if (*err) return civ_pt(0.0, 0.0);
        return civ_sub(ctx->A_over_C, civ_div(ctx->det_over_C, civ_add(civ_mul(ctx->C_m, s), ctx->D_m), err));
    }
    return civ_div(civ_add(civ_mul(ctx->A_m, u2), civ_mul(ctx->B_m, u1)), denom_u, err);
}

static void fill_geom_from_g_dh(const bridge_ctx_t *ctx, civ_t g, civ_t dh, iv_t ratio_abs, civ_t dgdh, int has_dgdh, geom_t *out) {
    (void)ctx;
    iv_t g2 = civ_abs2(g);
    iv_t inv1 = iv_div(iv_pt(1.0), iv_add(iv_pt(1.0), g2));
    iv_t N1 = iv_mul(iv_pt(2.0), iv_mul(g.re, inv1));
    iv_t N2 = iv_mul(iv_pt(2.0), iv_mul(g.im, inv1));
    iv_t N3 = iv_mul(iv_sub(iv_pt(1.0), g2), inv1);
    iv_t N12 = iv_add(N1, N2);
    iv_t hu = iv_div(iv_sub(N2, N1), N12);
    iv_t hv = iv_sub(iv_pt(1.0), iv_div(iv_mul(iv_pt(2.0), N3), N12));
    iv_t omv = iv_sub(iv_pt(1.0), hv);
    iv_t hu2 = iv_sq(hu), omv2 = iv_sq(omv);
    iv_t D = iv_sqrt_self_verified(iv_add(iv_add(iv_pt(2.0), iv_mul(iv_pt(2.0), hu2)), omv2));
    out->g = g; out->dgdh = dgdh; out->has_dgdh = has_dgdh;
    out->hu = hu; out->hv = hv;
    out->J = iv_mul(iv_pt(0.5), D);
    out->G11 = iv_div(iv_add(iv_pt(2.0), omv2), D);
    out->G12 = iv_div(iv_neg(iv_mul(hu, omv)), D);
    out->G22 = iv_div(iv_add(iv_pt(1.0), hu2), D);
    if (has_dgdh) {
        iv_t inv1_2 = iv_sq(inv1);
        out->A2 = iv_mul(iv_mul(iv_pt(32.0), iv_sq(ratio_abs)), iv_sq(inv1_2));
    } else {
        out->A2 = iv_pt(0.0);
    }
    civ_t gsq = civ_sq(g);
    civ_t half_dh = civ_scale(dh, iv_pt(0.5));
    out->Phi[0] = civ_mul(civ_sub(civ_pt(1.0, 0.0), gsq), half_dh);
    out->Phi[1] = civ_mul(civ_pt(0.0, 0.5), civ_mul(civ_add(civ_pt(1.0, 0.0), gsq), dh));
    out->Phi[2] = civ_neg(civ_mul(g, dh));
}

/* Zone 0 evaluator in w = sqrt(z) */
static void eval_z0_w(bridge_ctx_t *ctx, civ_t wb, geom_t *out) {
    civ_t zb = civ_sq(wb);
    civ_t u1 = civ_hyp2f1_series(ctx->a, ctx->b, ctx->c, zb, 46, &ctx->err);
    civ_t u2 = civ_mul(wb, civ_hyp2f1_series(iv_add(ctx->a, iv_pt(0.5)), iv_add(ctx->b, iv_pt(0.5)), iv_pt(1.5), zb, 46, &ctx->err));
    civ_t den = civ_add(civ_mul(ctx->C_m, u2), civ_mul(ctx->D_m, u1));
    civ_t g = mobius_g_c(ctx, u1, u2, den, &ctx->err);
    civ_t omz = civ_sub(civ_pt(1.0, 0.0), zb);
    iv_t d2 = civ_abs2(den);
    iv_t rat = iv_mul(iv_div(ctx->det_mob_abs2, iv_mul(iv_pt(4.0), iv_mul(ctx->scale, iv_sq(d2)))),
                      iv_pow_pos(civ_abs(omz), iv_sub(ctx->beta, ctx->p_v)));
    civ_t d4 = civ_sq(civ_sq(den));
    civ_t dgdh = civ_neg(civ_mul(civ_div(ctx->det_sq_over_4scale, d4, &ctx->err),
                                 civ_polar_pow(omz, iv_sub(ctx->beta, ctx->p_v), 0, &ctx->err)));
    civ_t omz_pv1 = civ_polar_pow(omz, iv_sub(ctx->p_v, iv_pt(1.0)), 0, &ctx->err);
    civ_t dh = civ_neg(civ_scale(civ_mul(civ_mul(ctx->two_scale_over_det, civ_sq(den)), omz_pv1), iv_pt(2.0)));
    fill_geom_from_g_dh(ctx, g, dh, rat, dgdh, 1, out);
}

/* Zone 1 evaluator in polar (r, ang) of zeta = (1 - z)^{p_v} */
static void eval_z1_polar(bridge_ctx_t *ctx, iv_t zr, iv_t za, geom_t *out) {
    iv_t inv_pv = iv_div(iv_pt(1.0), ctx->p_v);
    iv_t omz_r = iv_pow_nonneg_pos_exp(zr, inv_pv);
    iv_t omz_a = iv_mul(za, inv_pv);
    civ_t omz = civ_make(iv_mul(omz_r, iv_cos(omz_a)), iv_mul(omz_r, iv_sin(omz_a)));
    iv_t nm1 = iv_sub(ctx->nu2, iv_pt(1.0));
    iv_t omzb_r = iv_pow_nonneg_pos_exp(zr, nm1);
    iv_t omzb_a = iv_mul(za, nm1);
    civ_t omzb = civ_make(iv_mul(omzb_r, iv_cos(omzb_a)), iv_mul(omzb_r, iv_sin(omzb_a)));
    civ_t v1 = civ_hyp2f1_series(ctx->a, ctx->b, iv_sub(iv_pt(1.0), ctx->beta), omz, 46, &ctx->err);
    civ_t v2 = civ_mul(omzb, civ_hyp2f1_series(iv_sub(ctx->c, ctx->a), iv_sub(ctx->c, ctx->b), iv_add(iv_pt(1.0), ctx->beta), omz, 46, &ctx->err));
    civ_t u1 = civ_add(civ_scale(v1, ctx->L11), civ_scale(v2, ctx->L12));
    civ_t u2 = civ_add(civ_scale(v1, ctx->L21), civ_scale(v2, ctx->L22));
    civ_t den = civ_add(civ_mul(ctx->C_m, u2), civ_mul(ctx->D_m, u1));
    civ_t g = mobius_g_c(ctx, u1, u2, den, &ctx->err);
    civ_t z_mh = civ_polar_pow(civ_sub(civ_pt(1.0, 0.0), omz), iv_pt(-0.5), 0, &ctx->err);
    civ_t dh = civ_mul(civ_mul(ctx->two_scale_over_pv_det, civ_sq(den)), z_mh);
    iv_t rat = iv_pt(0.0);
    civ_t dgdh = civ_pt(0.0, 0.0);
    int has_dg = 0;
    if (zr.lo > 0.0) {
        has_dg = 1;
        iv_t nm2 = iv_sub(ctx->nu2, iv_pt(2.0));
        iv_t d2 = civ_abs2(den);
        rat = iv_mul(iv_div(ctx->det_mob_abs2, iv_mul(iv_pt(4.0), iv_mul(ctx->scale, iv_sq(d2)))),
                     iv_pow_pos(zr, nm2));
        iv_t zrp = iv_pow_pos(zr, nm2);
        iv_t zap = iv_mul(za, nm2);
        civ_t zp = civ_make(iv_mul(zrp, iv_cos(zap)), iv_mul(zrp, iv_sin(zap)));
        dgdh = civ_neg(civ_mul(civ_div(ctx->det_sq_over_4scale, civ_sq(civ_sq(den)), &ctx->err), zp));
    }
    fill_geom_from_g_dh(ctx, g, dh, rat, dgdh, has_dg, out);
}

static void eval_z1_phi_civ(bridge_ctx_t *ctx, civ_t zb, civ_t phi[3]) {
    iv_t inv_pv = iv_div(iv_pt(1.0), ctx->p_v);
    civ_t omz = civ_polar_pow(zb, inv_pv, 0, &ctx->err);
    civ_t omzb = civ_polar_pow(zb, iv_sub(ctx->nu2, iv_pt(1.0)), 0, &ctx->err);
    civ_t v1 = civ_hyp2f1_series(ctx->a, ctx->b, iv_sub(iv_pt(1.0), ctx->beta), omz, 46, &ctx->err);
    civ_t v2 = civ_mul(omzb, civ_hyp2f1_series(iv_sub(ctx->c, ctx->a), iv_sub(ctx->c, ctx->b), iv_add(iv_pt(1.0), ctx->beta), omz, 46, &ctx->err));
    civ_t u1 = civ_add(civ_scale(v1, ctx->L11), civ_scale(v2, ctx->L12));
    civ_t u2 = civ_add(civ_scale(v1, ctx->L21), civ_scale(v2, ctx->L22));
    civ_t den = civ_add(civ_mul(ctx->C_m, u2), civ_mul(ctx->D_m, u1));
    civ_t g = mobius_g_c(ctx, u1, u2, den, &ctx->err);
    civ_t z_mh = civ_polar_pow(civ_sub(civ_pt(1.0, 0.0), omz), iv_pt(-0.5), 0, &ctx->err);
    civ_t dh = civ_mul(civ_mul(ctx->two_scale_over_pv_det, civ_sq(den)), z_mh);
    civ_t gsq = civ_sq(g);
    phi[0] = civ_mul(civ_sub(civ_pt(1.0, 0.0), gsq), civ_scale(dh, iv_pt(0.5)));
    phi[1] = civ_mul(civ_pt(0.0, 0.5), civ_mul(civ_add(civ_pt(1.0, 0.0), gsq), dh));
    phi[2] = civ_neg(civ_mul(g, dh));
}

/* Zone inf evaluator in polar (r, ang) of q = (-1/z)^{1/6} */
static void eval_zinf_polar(bridge_ctx_t *ctx, iv_t qr, iv_t qa, double sgn_q, geom_t *out) {
    iv_t r2 = iv_sq(qr);
    iv_t r6 = iv_mul(r2, iv_sq(r2));
    civ_t q1 = civ_make(iv_mul(qr, iv_cos(qa)), iv_mul(qr, iv_sin(qa)));
    civ_t q2 = civ_make(iv_mul(r2, iv_cos(iv_mul(iv_pt(2.0), qa))), iv_mul(r2, iv_sin(iv_mul(iv_pt(2.0), qa))));
    civ_t q6 = civ_make(iv_mul(r6, iv_cos(iv_mul(iv_pt(6.0), qa))), iv_mul(r6, iv_sin(iv_mul(iv_pt(6.0), qa))));
    civ_t inv_z = civ_neg(q6);
    civ_t f1 = civ_hyp2f1_series(ctx->a, iv_add(iv_sub(ctx->a, ctx->c), iv_pt(1.0)), iv_add(iv_sub(ctx->a, ctx->b), iv_pt(1.0)), inv_z, 46, &ctx->err);
    civ_t f2 = civ_hyp2f1_series(ctx->b, iv_add(iv_sub(ctx->b, ctx->c), iv_pt(1.0)), iv_add(iv_sub(ctx->b, ctx->a), iv_pt(1.0)), inv_z, 46, &ctx->err);
    civ_t q2f2 = civ_mul(q2, f2);
    civ_t u1t = civ_add(civ_scale(f1, ctx->M11), civ_scale(q2f2, ctx->M12));
    civ_t u2t = civ_mul(civ_pt(0.0, 1.0), civ_add(civ_scale(f1, ctx->M21), civ_scale(q2f2, ctx->M22)));
    civ_t den = civ_add(civ_mul(ctx->C_m, u2t), civ_mul(ctx->D_m, u1t));
    civ_t g = mobius_g_c(ctx, u1t, u2t, den, &ctx->err);
    civ_t opq6 = civ_add(civ_pt(1.0, 0.0), q6);
    iv_t d2 = civ_abs2(den);
    iv_t rat = iv_mul(iv_mul(iv_div(ctx->det_mob_abs2, iv_mul(iv_pt(4.0), iv_mul(ctx->scale, iv_sq(d2)))), qr),
                      iv_pow_pos(civ_abs(opq6), iv_sub(ctx->beta, ctx->p_v)));
    civ_t dgdh = civ_neg(civ_mul(civ_mul(civ_div(ctx->det_sq_over_4scale, civ_sq(civ_sq(den)), &ctx->err), q1),
                                 civ_polar_pow(opq6, iv_sub(ctx->beta, ctx->p_v), 0, &ctx->err)));
    civ_t op_pv1 = civ_polar_pow(opq6, iv_sub(ctx->p_v, iv_pt(1.0)), 0, &ctx->err);
    civ_t dh = civ_scale(civ_mul(civ_mul(civ_mul(ctx->two_scale_over_det, civ_sq(den)), civ_pt(0.0, 6.0)), op_pv1), iv_pt(sgn_q));
    fill_geom_from_g_dh(ctx, g, dh, rat, dgdh, 1, out);
}

static void eval_zinf_phi_civ(bridge_ctx_t *ctx, civ_t qb, double sgn_q, civ_t phi[3]) {
    civ_t q2 = civ_sq(qb);
    civ_t q6 = civ_mul(q2, civ_sq(q2));
    civ_t inv_z = civ_neg(q6);
    civ_t f1 = civ_hyp2f1_series(ctx->a, iv_add(iv_sub(ctx->a, ctx->c), iv_pt(1.0)), iv_add(iv_sub(ctx->a, ctx->b), iv_pt(1.0)), inv_z, 62, &ctx->err);
    civ_t f2 = civ_hyp2f1_series(ctx->b, iv_add(iv_sub(ctx->b, ctx->c), iv_pt(1.0)), iv_add(iv_sub(ctx->b, ctx->a), iv_pt(1.0)), inv_z, 62, &ctx->err);
    civ_t q2f2 = civ_mul(q2, f2);
    civ_t u1t = civ_add(civ_scale(f1, ctx->M11), civ_scale(q2f2, ctx->M12));
    civ_t u2t = civ_mul(civ_pt(0.0, 1.0), civ_add(civ_scale(f1, ctx->M21), civ_scale(q2f2, ctx->M22)));
    civ_t den = civ_add(civ_mul(ctx->C_m, u2t), civ_mul(ctx->D_m, u1t));
    civ_t g = mobius_g_c(ctx, u1t, u2t, den, &ctx->err);
    civ_t op_pv1 = civ_polar_pow(civ_add(civ_pt(1.0, 0.0), q6), iv_sub(ctx->p_v, iv_pt(1.0)), 0, &ctx->err);
    civ_t dh = civ_scale(civ_mul(civ_mul(civ_mul(ctx->two_scale_over_det, civ_sq(den)), civ_pt(0.0, 6.0)), op_pv1), iv_pt(sgn_q));
    civ_t gsq = civ_sq(g);
    phi[0] = civ_mul(civ_sub(civ_pt(1.0, 0.0), gsq), civ_scale(dh, iv_pt(0.5)));
    phi[1] = civ_mul(civ_pt(0.0, 0.5), civ_mul(civ_add(civ_pt(1.0, 0.0), gsq), dh));
    phi[2] = civ_neg(civ_mul(g, dh));
}

/* ODE Taylor center evaluator in C99 FE_UPWARD (centered 2nd-order Taylor, zero wrapping!) */
static civ_t eval_ode_series_c(const bridge_ctx_t *ctx, int idx, const double *cs_lo, const double *cs_hi, double K_val, civ_t z, int *err) {
    int N = ctx->ode_N;
    const double *lo_p = cs_lo + (size_t)idx * N * 2;
    const double *hi_p = cs_hi + (size_t)idx * N * 2;
    civ_t w = civ_sub(z, ctx->ode_z[idx]);
    double w_ub = civ_abs(w).hi;
    double R = ctx->ode_R_maj[idx];
    if (!(w_ub < R)) { *err = 1; return civ_pt(0.0, 0.0); }
    int is_box = ((w.re.hi - w.re.lo) > 0.0) || ((w.im.hi - w.im.lo) > 0.0);
    civ_t acc;
    double m2_rem = 0.0;
    if (!is_box) {
        acc = civ_make(iv_make(lo_p[(N - 1) * 2], hi_p[(N - 1) * 2]), iv_make(lo_p[(N - 1) * 2 + 1], hi_p[(N - 1) * 2 + 1]));
        for (int n = N - 2; n >= 0; --n) {
            civ_t cn = civ_make(iv_make(lo_p[n * 2], hi_p[n * 2]), iv_make(lo_p[n * 2 + 1], hi_p[n * 2 + 1]));
            acc = civ_add(civ_mul(acc, w), cn);
        }
    } else {
        civ_t w0 = civ_pt(0.5 * (w.re.lo + w.re.hi), 0.5 * (w.im.lo + w.im.hi));
        civ_t dw = civ_sub(w, w0);
        double rho = civ_abs(dw).hi;
        civ_t c_last = civ_make(iv_make(lo_p[(N - 1) * 2], hi_p[(N - 1) * 2]), iv_make(lo_p[(N - 1) * 2 + 1], hi_p[(N - 1) * 2 + 1]));
        civ_t acc0 = c_last;
        civ_t acc1 = civ_scale(c_last, iv_pt((double)(N - 1)));
        for (int n = N - 2; n >= 0; --n) {
            civ_t cn = civ_make(iv_make(lo_p[n * 2], hi_p[n * 2]), iv_make(lo_p[n * 2 + 1], hi_p[n * 2 + 1]));
            acc0 = civ_add(civ_mul(acc0, w0), cn);
            if (n >= 1) acc1 = civ_add(civ_mul(acc1, w0), civ_scale(cn, iv_pt((double)n)));
        }
        double m2_h = 0.0;
        for (int n = N - 1; n >= 2; --n) {
            civ_t cn = civ_make(iv_make(lo_p[n * 2], hi_p[n * 2]), iv_make(lo_p[n * 2 + 1], hi_p[n * 2 + 1]));
            m2_h = up_add(up_mul(m2_h, w_ub), up_mul(civ_abs(cn).hi, (double)(n * (n - 1))));
        }
        m2_rem = up_mul(0.5, up_mul(m2_h, up_mul(rho, rho)));
        acc = civ_add(acc0, civ_mul(acc1, dw));
    }
    double q_rat = up_div(w_ub, R);
    double q_pow = 1.0;
    for (int k = 0; k < N; ++k) q_pow = up_mul(q_pow, q_rat);
    double rem = up_add(up_div(up_mul(K_val, q_pow), dn_add(1.0, -q_rat)), m2_rem);
    return civ_bloat(acc, rem);
}

/* Zone Mid evaluator at arbitrary z in H_bar \ {0, 1, inf} */
static void eval_zmid_z(bridge_ctx_t *ctx, civ_t z, geom_t *out) {
    civ_t u1, u2;
    civ_t omz = civ_sub(civ_pt(1.0, 0.0), z);
    if (civ_abs(z).hi <= 0.72) {
        u1 = civ_hyp2f1_series(ctx->a, ctx->b, ctx->c, z, 52, &ctx->err);
        civ_t f2 = civ_hyp2f1_series(iv_add(ctx->a, iv_pt(0.5)), iv_add(ctx->b, iv_pt(0.5)), iv_pt(1.5), z, 52, &ctx->err);
        u2 = civ_mul(civ_polar_pow(z, iv_pt(0.5), 1, &ctx->err), f2);
    } else if (civ_abs(omz).hi <= 0.72) {
        civ_t v1 = civ_hyp2f1_series(ctx->a, ctx->b, iv_sub(iv_pt(1.0), ctx->beta), omz, 52, &ctx->err);
        civ_t v2 = civ_mul(civ_polar_pow(omz, ctx->beta, 2, &ctx->err),
                           civ_hyp2f1_series(iv_sub(ctx->c, ctx->a), iv_sub(ctx->c, ctx->b), iv_add(iv_pt(1.0), ctx->beta), omz, 52, &ctx->err));
        u1 = civ_add(civ_scale(v1, ctx->L11), civ_scale(v2, ctx->L12));
        u2 = civ_add(civ_scale(v1, ctx->L21), civ_scale(v2, ctx->L22));
    } else if (civ_abs(z).lo >= 1.39) {
        civ_t inv_z = civ_inv(z, &ctx->err);
        civ_t f1 = civ_hyp2f1_series(ctx->a, iv_add(iv_sub(ctx->a, ctx->c), iv_pt(1.0)), iv_add(iv_sub(ctx->a, ctx->b), iv_pt(1.0)), inv_z, 52, &ctx->err);
        civ_t f2 = civ_hyp2f1_series(ctx->b, iv_add(iv_sub(ctx->b, ctx->c), iv_pt(1.0)), iv_add(iv_sub(ctx->b, ctx->a), iv_pt(1.0)), inv_z, 52, &ctx->err);
        civ_t mz = civ_neg(z);
        civ_t w1 = civ_mul(civ_polar_pow(mz, iv_neg(ctx->a), 2, &ctx->err), f1);
        civ_t w2 = civ_mul(civ_polar_pow(mz, iv_neg(ctx->b), 2, &ctx->err), f2);
        u1 = civ_add(civ_scale(w1, ctx->M11), civ_scale(w2, ctx->M12));
        u2 = civ_mul(civ_pt(0.0, 1.0), civ_add(civ_scale(w1, ctx->M21), civ_scale(w2, ctx->M22)));
    } else {
        int handled = 0;
        if (z.re.hi <= 0.15) {
            civ_t w_pf = civ_sub(civ_pt(1.0, 0.0), civ_inv(omz, &ctx->err));
            if (!ctx->err && civ_abs(w_pf).hi <= 0.86) {
                civ_t f1 = civ_hyp2f1_series(ctx->a, iv_sub(ctx->c, ctx->b), ctx->c, w_pf, 78, &ctx->err);
                u1 = civ_mul(civ_polar_pow(omz, iv_neg(ctx->a), 2, &ctx->err), f1);
                iv_t a2 = iv_add(ctx->a, iv_pt(0.5)), b2 = iv_add(ctx->b, iv_pt(0.5));
                civ_t f2 = civ_hyp2f1_series(a2, iv_sub(iv_pt(1.5), b2), iv_pt(1.5), w_pf, 78, &ctx->err);
                u2 = civ_mul(civ_polar_pow(z, iv_pt(0.5), 1, &ctx->err),
                             civ_mul(civ_polar_pow(omz, iv_neg(a2), 2, &ctx->err), f2));
                handled = 1;
            }
        }
        if (!handled) {
            int best = -1; double best_d = 1e300;
            for (int k = 0; k < ctx->n_ode; ++k) {
                double d = civ_abs(civ_sub(z, ctx->ode_z[k])).hi;
                if (d < ctx->ode_r_safe[k] && d < best_d) { best_d = d; best = k; }
            }
            if (best < 0) { ctx->err = 1; return; }
            u1 = eval_ode_series_c(ctx, best, ctx->ode_cs1_lo, ctx->ode_cs1_hi, ctx->ode_K1[best], z, &ctx->err);
            u2 = eval_ode_series_c(ctx, best, ctx->ode_cs2_lo, ctx->ode_cs2_hi, ctx->ode_K2[best], z, &ctx->err);
        }
    }
    civ_t den = civ_add(civ_mul(ctx->C_m, u2), civ_mul(ctx->D_m, u1));
    civ_t g = mobius_g_c(ctx, u1, u2, den, &ctx->err);
    iv_t d2 = civ_abs2(den);
    iv_t rat = iv_mul(iv_div(ctx->det_mob_abs2, iv_mul(iv_pt(4.0), iv_mul(ctx->scale, iv_sq(d2)))),
                      iv_pow_pos(civ_abs(omz), iv_sub(ctx->beta, ctx->p_v)));
    civ_t dgdh = civ_neg(civ_mul(civ_div(ctx->det_sq_over_4scale, civ_sq(civ_sq(den)), &ctx->err),
                                 civ_polar_pow(omz, iv_sub(ctx->beta, ctx->p_v), 2, &ctx->err)));
    civ_t z_mh = civ_polar_pow(z, iv_pt(-0.5), 1, &ctx->err);
    civ_t omz_pv1 = civ_polar_pow(omz, iv_sub(ctx->p_v, iv_pt(1.0)), 2, &ctx->err);
    civ_t dh = civ_neg(civ_mul(civ_mul(ctx->two_scale_over_det, civ_sq(den)), civ_mul(z_mh, omz_pv1)));
    fill_geom_from_g_dh(ctx, g, dh, rat, dgdh, 1, out);
}

/* Exact 1st-Order MVF gap check on any cell! */
static void eval_cell_gap_c(bridge_ctx_t *ctx, const geom_t *ev_pt, const geom_t *ev_b,
                            iv_t xi_pt, iv_t eta_pt, iv_t xi_b, iv_t eta_b,
                            iv_t dxi_rad, iv_t deta_rad, int check_A2,
                            double *out_dG, double *out_dJ, double *out_dA) {
    if (xi_b.hi < 0.0 || xi_b.lo > 0.25 || eta_b.hi < 0.0 || eta_b.lo > 0.25 || eta_b.lo > xi_b.hi) {
        ctx->err = 1; return;
    }
    iv_t xi_c = iv_make(xi_b.lo < 0.0 ? 0.0 : xi_b.lo, xi_b.hi > 0.25 ? 0.25 : xi_b.hi);
    iv_t et_c = iv_make(eta_b.lo < 0.0 ? 0.0 : eta_b.lo, eta_b.hi > 0.25 ? 0.25 : eta_b.hi);
    if (xi_c.lo > xi_c.hi || et_c.lo > et_c.hi) { ctx->err = 1; return; }
    int use_2nd = check_A2 || (ev_b->has_dgdh && xi_c.lo > 1e-7);

    surr_out_t s_ev;
    int n_sub = (xi_c.hi - xi_c.lo > 0.008 || et_c.hi - et_c.lo > 0.008) ? 4 : 2;
    eval_surr_subhull(ctx, xi_c, et_c, n_sub, use_2nd, &s_ev);

    iv_t dG11 = iv_sub(ev_b->G11, s_ev.G11), dG12 = iv_sub(ev_b->G12, s_ev.G12), dG22 = iv_sub(ev_b->G22, s_ev.G22);
    double dG_dir = iv_sqrt_self_verified(iv_add(iv_add(iv_sq(dG11), iv_mul(iv_pt(2.0), iv_sq(dG12))), iv_sq(dG22))).hi;
    double dJ_dir = iv_abs_ub(iv_sub(ev_b->J, s_ev.J));
    double dA = check_A2 ? iv_abs_ub(iv_sub(ev_b->A2, s_ev.A2)) : 0.0;

    if (check_A2 && dA > ctx->tgt_A && (ev_b->A2.hi - ev_b->A2.lo) < 0.028) {
        surr_out_t s2;
        eval_surr_subhull(ctx, xi_c, et_c, 8, 1, &s2);
        double dA2 = iv_abs_ub(iv_sub(ev_b->A2, s2.A2));
        if (dA2 < dA) { dA = dA2; s_ev = s2; }
    }

    double dG = dG_dir, dJ = dJ_dir;
    if (use_2nd && ev_b->has_dgdh) {
        iv_t xi_p = iv_make(xi_pt.lo < 0.0 ? 0.0 : xi_pt.lo, xi_pt.hi > 0.25 ? 0.25 : (xi_pt.hi < 0.0 ? 0.0 : xi_pt.hi));
        iv_t et_p = iv_make(eta_pt.lo < 0.0 ? 0.0 : eta_pt.lo, eta_pt.hi > 0.25 ? 0.25 : (eta_pt.hi < 0.0 ? 0.0 : eta_pt.hi));
        if (xi_p.lo > xi_p.hi) xi_p = iv_pt(xi_p.hi);
        if (et_p.lo > et_p.hi) et_p = iv_pt(et_p.hi);
        surr_out_t s_pt;
        eval_surr_fast(ctx, xi_p, et_p, 0, &s_pt);
        double du0 = iv_abs_ub(iv_sub(ev_pt->hu, s_pt.hu));
        double dv0 = iv_abs_ub(iv_sub(ev_pt->hv, s_pt.hv));
        /* Exact Weierstrass Hessian (huu_t, huv_t, hvv_t) */
        iv_t g1 = ev_b->g.re, g2 = ev_b->g.im, ss2 = iv_sq(iv_add(g1, g2));
        iv_t dhu_g1 = iv_div(iv_mul(iv_pt(-2.0), g2), ss2);
        iv_t dhu_g2 = iv_div(iv_mul(iv_pt(2.0), g1), ss2);
        iv_t dhv_g1 = iv_div(iv_add(iv_sub(iv_add(iv_sq(g1), iv_mul(iv_pt(2.0), iv_mul(g1, g2))), iv_sq(g2)), iv_pt(1.0)), ss2);
        iv_t dhv_g2 = iv_div(iv_add(iv_sub(iv_add(iv_sq(g2), iv_mul(iv_pt(2.0), iv_mul(g1, g2))), iv_sq(g1)), iv_pt(1.0)), ss2);
        iv_t R1 = ev_b->dgdh.re, R2 = ev_b->dgdh.im;
        iv_t hu_h1 = iv_add(iv_mul(dhu_g1, R1), iv_mul(dhu_g2, R2));
        iv_t hu_h2 = iv_add(iv_neg(iv_mul(dhu_g1, R2)), iv_mul(dhu_g2, R1));
        iv_t hv_h1 = iv_add(iv_mul(dhv_g1, R1), iv_mul(dhv_g2, R2));
        iv_t hv_h2 = iv_add(iv_neg(iv_mul(dhv_g1, R2)), iv_mul(dhv_g2, R1));
        civ_t gsq = civ_sq(ev_b->g);
        civ_t F_xi = civ_sub(civ_mul(civ_pt(0.0, 0.5), civ_add(civ_pt(1.0, 0.0), gsq)),
                             civ_scale(civ_sub(civ_pt(1.0, 0.0), gsq), iv_pt(0.5)));
        civ_t F_et = civ_neg(ev_b->g);
        iv_t J11 = F_xi.re, J12 = iv_neg(F_xi.im), J21 = F_et.re, J22 = iv_neg(F_et.im);
        iv_t detJ = iv_sub(iv_mul(J11, J22), iv_mul(J12, J21));
        if (detJ.lo > 0.0 || detJ.hi < 0.0) {
            iv_t huu_t = iv_neg(iv_div(iv_sub(iv_mul(hu_h1, J22), iv_mul(hu_h2, J21)), detJ));
            iv_t huv_t = iv_div(iv_add(iv_neg(iv_mul(hu_h1, J12)), iv_mul(hu_h2, J11)), detJ);
            iv_t hvv_t = iv_div(iv_add(iv_neg(iv_mul(hv_h1, J12)), iv_mul(hv_h2, J11)), detJ);
            double du_ub = up_add(du0, up_add(up_mul(iv_abs_ub(iv_sub(huu_t, s_ev.huu)), dxi_rad.hi),
                                              up_mul(iv_abs_ub(iv_sub(huv_t, s_ev.huv)), deta_rad.hi)));
            double dv_ub = up_add(dv0, up_add(up_mul(iv_abs_ub(iv_sub(huv_t, s_ev.huv)), dxi_rad.hi),
                                              up_mul(iv_abs_ub(iv_sub(hvv_t, s_ev.hvv)), deta_rad.hi)));
            iv_t hu_h = iv_hull(ev_b->hu, s_ev.hu);
            iv_t hv_h = iv_hull(ev_b->hv, s_ev.hv);
            iv_t omq = iv_sub(iv_pt(1.0), hv_h), p2 = iv_sq(hu_h), omq2 = iv_sq(omq);
            iv_t D2 = iv_add(iv_add(iv_pt(2.0), iv_mul(iv_pt(2.0), p2)), omq2);
            iv_t D = iv_sqrt_self_verified(D2);
            iv_t D3 = iv_mul(D, D2);
            double dJ_mvf = up_add(up_mul(iv_abs_ub(iv_div(hu_h, D)), du_ub),
                                   up_mul(iv_abs_ub(iv_div(omq, iv_mul(iv_pt(2.0), D))), dv_ub));
            double e11 = up_add(up_mul(iv_abs_ub(iv_div(iv_mul(iv_mul(iv_pt(2.0), hu_h), iv_add(iv_pt(2.0), omq2)), D3)), du_ub),
                                up_mul(iv_abs_ub(iv_div(iv_mul(omq, iv_add(iv_add(iv_pt(2.0), iv_mul(iv_pt(4.0), p2)), omq2)), D3)), dv_ub));
            double e12 = up_add(up_mul(iv_abs_ub(iv_div(iv_mul(omq, iv_add(iv_pt(2.0), omq2)), D3)), du_ub),
                                up_mul(iv_abs_ub(iv_div(iv_mul(hu_h, iv_add(iv_pt(2.0), iv_mul(iv_pt(2.0), p2))), D3)), dv_ub));
            double e22 = up_add(up_mul(iv_abs_ub(iv_div(iv_mul(iv_mul(iv_pt(2.0), hu_h), iv_add(iv_add(iv_pt(1.0), p2), omq2)), D3)), du_ub),
                                up_mul(iv_abs_ub(iv_div(iv_mul(omq, iv_add(iv_pt(1.0), p2)), D3)), dv_ub));
            double dG_mvf = iv_sqrt_self_verified(iv_pt(up_add(up_add(up_mul(e11, e11), up_mul(2.0, up_mul(e12, e12))), up_mul(e22, e22)))).hi;
            if (dG_mvf < dG) dG = dG_mvf;
            if (dJ_mvf < dJ) dJ = dJ_mvf;
        }
    }
    *out_dG = dG; *out_dJ = dJ; *out_dA = dA;
}

/* Cauchy-GL3 holomorphic segment integrator (4-line complex analysis theorem -> <1e-8 width!) */
typedef void (*phi_fn_t)(bridge_ctx_t *, civ_t, double, civ_t[3]);

static void cauchy_gl3_c(bridge_ctx_t *ctx, phi_fn_t phi_fn, double aux, civ_t wa, civ_t wb, double R_rad, int n_sub, iv_t dX[3]) {
    iv_t s35 = iv_sqrt_self_verified(iv_div(iv_pt(3.0), iv_pt(5.0)));
    iv_t w59 = iv_div(iv_pt(5.0), iv_pt(9.0));
    iv_t w89 = iv_div(iv_pt(8.0), iv_pt(9.0));
    civ_t dw_tot = civ_scale(civ_sub(wb, wa), iv_div(iv_pt(1.0), iv_pt((double)n_sub)));
    dX[0] = dX[1] = dX[2] = iv_pt(0.0);
    for (int ks = 0; ks < n_sub; ++ks) {
        civ_t p0 = civ_add(wa, civ_scale(dw_tot, iv_pt((double)ks)));
        civ_t p1 = civ_add(wa, civ_scale(dw_tot, iv_pt((double)(ks + 1))));
        civ_t wm = civ_scale(civ_add(p0, p1), iv_pt(0.5));
        civ_t dwh = civ_scale(civ_sub(p1, p0), iv_pt(0.5));
        double h = civ_abs(dwh).hi;
        if (!(h < R_rad)) { ctx->err = 1; return; }
        civ_t pm[3], p_0[3], pp[3];
        phi_fn(ctx, civ_sub(wm, civ_scale(dwh, s35)), aux, pm);
        phi_fn(ctx, wm, aux, p_0);
        phi_fn(ctx, civ_add(wm, civ_scale(dwh, s35)), aux, pp);
        iv_t xL = iv_sub(wm.re, iv_pt(R_rad)), xM = wm.re, xR = iv_add(wm.re, iv_pt(R_rad));
        iv_t yL = iv_sub(wm.im, iv_pt(R_rad)), yM = wm.im, yR = iv_add(wm.im, iv_pt(R_rad));
        iv_t x1 = iv_make(xL.lo, xM.hi), x2 = iv_make(xM.lo, xR.hi);
        iv_t y1 = iv_make(yL.lo, yM.hi), y2 = iv_make(yM.lo, yR.hi);
        civ_t subs[8] = {
            civ_make(x1, yL), civ_make(x2, yL), civ_make(x1, yR), civ_make(x2, yR),
            civ_make(xL, y1), civ_make(xL, y2), civ_make(xR, y1), civ_make(xR, y2),
        };
        double MR[3] = {0.0, 0.0, 0.0};
        for (int s = 0; s < 8; ++s) {
            civ_t ps[3];
            phi_fn(ctx, subs[s], aux, ps);
            if (ctx->err) return;
            for (int j = 0; j < 3; ++j) {
                double m = civ_abs(ps[j]).hi;
                if (m > MR[j]) MR[j] = m;
            }
        }
        double h2 = up_mul(h, h), R2 = dn_mul(R_rad, R_rad);
        double h7 = up_mul(up_mul(up_mul(h2, h2), h2), h);
        double R4 = dn_mul(R2, R2);
        double c_fac = up_div(up_mul(up_div(2.0, 7.0), h7), dn_mul(R4, dn_add(R2, -h2)));
        for (int j = 0; j < 3; ++j) {
            civ_t val = civ_mul(civ_add(civ_scale(civ_add(pm[j], pp[j]), w59), civ_scale(p_0[j], w89)), dwh);
            double rem = up_mul(c_fac, MR[j]);
            dX[j] = iv_add(dX[j], iv_make(dn_add(val.re.lo, -rem), up_add(val.re.hi, rem)));
        }
    }
}

static void box_seg_c(bridge_ctx_t *ctx, phi_fn_t phi_fn, double aux, civ_t wa, civ_t wb, int n_sub, iv_t dX[3]) {
    civ_t dw = civ_scale(civ_sub(wb, wa), iv_div(iv_pt(1.0), iv_pt((double)n_sub)));
    dX[0] = dX[1] = dX[2] = iv_pt(0.0);
    for (int ks = 0; ks < n_sub; ++ks) {
        civ_t p0 = civ_add(wa, civ_scale(dw, iv_pt((double)ks)));
        civ_t p1 = civ_add(wa, civ_scale(dw, iv_pt((double)(ks + 1))));
        civ_t box = civ_make(iv_hull(p0.re, p1.re), iv_hull(p0.im, p1.im));
        civ_t ps[3];
        phi_fn(ctx, box, aux, ps);
        if (ctx->err) return;
        for (int j = 0; j < 3; ++j) dX[j] = iv_add(dX[j], civ_mul(ps[j], dw).re);
    }
}

static void phi_z0_cb(bridge_ctx_t *ctx, civ_t wb, double aux, civ_t phi[3]) {
    (void)aux;
    geom_t g; eval_z0_w(ctx, wb, &g);
    phi[0] = g.Phi[0]; phi[1] = g.Phi[1]; phi[2] = g.Phi[2];
}

static void phi_z1_cb(bridge_ctx_t *ctx, civ_t zb, double aux, civ_t phi[3]) {
    (void)aux;
    eval_z1_phi_civ(ctx, zb, phi);
}

static void phi_zinf_cb(bridge_ctx_t *ctx, civ_t qb, double sgn_q, civ_t phi[3]) {
    eval_zinf_phi_civ(ctx, qb, sgn_q, phi);
}

static void phi_zmid_cb(bridge_ctx_t *ctx, civ_t zb, double aux, civ_t phi[3]) {
    (void)aux;
    geom_t g; eval_zmid_z(ctx, zb, &g);
    phi[0] = g.Phi[0]; phi[1] = g.Phi[1]; phi[2] = g.Phi[2];
}

/* Zone selector: 0 = Zone 0 (r, phi), 1 = Zone 1 (r, ang), 2 = Zone inf (r, ang), 3 = Zone Mid (x, y) */
static void certify_rect_c(bridge_ctx_t *ctx, int zone, double sgn_q,
                           iv_t uL, iv_t uR, iv_t vL, iv_t vR,
                           const iv_t X_mid[3], int check_A2, int depth, int max_depth) {
    if (ctx->err) return;
    iv_t u_iv = iv_make(uL.lo, uR.hi), v_iv = iv_make(vL.lo, vR.hi);
    iv_t u_m = iv_mul(iv_pt(0.5), iv_add(uL, uR));
    iv_t v_m = iv_mul(iv_pt(0.5), iv_add(vL, vR));
    civ_t wm, wb;
    geom_t ev_pt, ev_b;
    if (zone == 0) {
        wm = civ_make(iv_mul(u_m, iv_cos(v_m)), iv_mul(u_m, iv_sin(v_m)));
        wb = civ_make(iv_mul(u_iv, iv_cos(v_iv)), iv_mul(u_iv, iv_sin(v_iv)));
        eval_z0_w(ctx, wm, &ev_pt);
        eval_z0_w(ctx, wb, &ev_b);
    } else if (zone == 1) {
        wm = civ_make(iv_mul(u_m, iv_cos(v_m)), iv_mul(u_m, iv_sin(v_m)));
        wb = civ_make(iv_mul(u_iv, iv_cos(v_iv)), iv_mul(u_iv, iv_sin(v_iv)));
        eval_z1_polar(ctx, u_m, v_m, &ev_pt);
        eval_z1_polar(ctx, u_iv, v_iv, &ev_b);
    } else if (zone == 2) {
        wm = civ_make(iv_mul(u_m, iv_cos(v_m)), iv_mul(u_m, iv_sin(v_m)));
        wb = civ_make(iv_mul(u_iv, iv_cos(v_iv)), iv_mul(u_iv, iv_sin(v_iv)));
        eval_zinf_polar(ctx, u_m, v_m, sgn_q, &ev_pt);
        eval_zinf_polar(ctx, u_iv, v_iv, sgn_q, &ev_b);
    } else {
        wm = civ_make(u_m, v_m);
        wb = civ_make(u_iv, v_iv);
        eval_zmid_z(ctx, wm, &ev_pt);
        eval_zmid_z(ctx, wb, &ev_b);
    }
    if (ctx->err) return;

    iv_t dX1, dX2, dX3;
    iv_t dxi_b, det_b, dxi_rad, det_rad;
    if (zone == 1 || zone == 2) {
        /* Exact L-shaped polar path inside sector (u_iv x v_iv): radial (u_m->u) then arc (v_m->v) */
        civ_t e_vm = civ_make(iv_cos(v_m), iv_sin(v_m));
        civ_t e_viv = civ_make(iv_cos(v_iv), iv_sin(v_iv));
        civ_t dw_rad = civ_scale(e_vm, iv_sub(u_iv, u_m));
        civ_t dw_ang = civ_mul(civ_pt(0.0, 1.0), civ_scale(e_viv, iv_mul(u_iv, iv_sub(v_iv, v_m))));
        iv_t dX1_r = civ_mul(ev_b.Phi[0], dw_rad).re, dX1_a = civ_mul(ev_b.Phi[0], dw_ang).re;
        iv_t dX2_r = civ_mul(ev_b.Phi[1], dw_rad).re, dX2_a = civ_mul(ev_b.Phi[1], dw_ang).re;
        iv_t dX3_r = civ_mul(ev_b.Phi[2], dw_rad).re, dX3_a = civ_mul(ev_b.Phi[2], dw_ang).re;
        dX1 = iv_add(dX1_r, dX1_a);
        dX2 = iv_add(dX2_r, dX2_a);
        dX3 = iv_add(dX3_r, dX3_a);
        civ_t Phi_xi = civ_sub(ev_b.Phi[1], ev_b.Phi[0]);
        iv_t dxi_r = civ_mul(Phi_xi, dw_rad).re, dxi_a = civ_mul(Phi_xi, dw_ang).re;
        dxi_b = iv_add(dxi_r, dxi_a);
        det_b = dX3;
        dxi_rad = iv_pt(up_add(iv_abs_ub(dxi_r), iv_abs_ub(dxi_a)));
        det_rad = iv_pt(up_add(iv_abs_ub(dX3_r), iv_abs_ub(dX3_a)));
    } else {
        /* Convex rectangle wb (Zone 0 and Zone Mid): straight segment from wm to any w in wb */
        civ_t dw = civ_sub(wb, wm);
        dX1 = civ_mul(ev_b.Phi[0], dw).re;
        dX2 = civ_mul(ev_b.Phi[1], dw).re;
        dX3 = civ_mul(ev_b.Phi[2], dw).re;
        dxi_b = iv_sub(dX2, dX1);
        det_b = dX3;
        dxi_rad = iv_pt(iv_abs_ub(dxi_b));
        det_rad = iv_pt(iv_abs_ub(det_b));
    }
    iv_t xi_pt = iv_sub(iv_pt(0.25), iv_sub(X_mid[0], X_mid[1]));
    iv_t et_pt = X_mid[2];
    iv_t xi_b = iv_add(xi_pt, dxi_b);
    iv_t et_b = iv_add(et_pt, det_b);

    double dG = 0.0, dJ = 0.0, dA = 0.0;
    eval_cell_gap_c(ctx, &ev_pt, &ev_b, xi_pt, et_pt, xi_b, et_b, dxi_rad, det_rad, check_A2, &dG, &dJ, &dA);
    if (ctx->err) return;

    if ((dG <= ctx->tgt_G && dJ <= ctx->tgt_J && (!check_A2 || dA <= ctx->tgt_A)) || depth >= max_depth) {
        if (dG > ctx->eps_G) ctx->eps_G = dG;
        if (dJ > ctx->eps_J) ctx->eps_J = dJ;
        if (check_A2 && dA > ctx->eps_A) ctx->eps_A = dA;
        double wx = up_add(xi_b.hi, -xi_b.lo), wy = up_add(et_b.hi, -et_b.lo);
        if (wx > ctx->max_w) ctx->max_w = wx;
        if (wy > ctx->max_w) ctx->max_w = wy;
        ctx->n_boxes++;
        if (depth > ctx->max_depth_hit) ctx->max_depth_hit = depth;
        if (depth >= max_depth && !(dG <= ctx->tgt_G && dJ <= ctx->tgt_J && (!check_A2 || dA <= ctx->tgt_A))) {
            ctx->n_depth_cap++;
        }
        return;
    }

    /* Physical aspect-ratio guided splitting: keeps every cell ~1:1 in conformal coordinates! */
    double du_phys = uR.hi - uL.lo;
    double dv_phys = (zone == 3) ? (vR.hi - vL.lo) : (u_m.hi * (vR.hi - vL.lo));
    int split_u = 1, split_v = 1;
    if (du_phys > 1.8 * dv_phys) {
        split_v = 0;
    } else if (dv_phys > 1.8 * du_phys) {
        split_u = 0;
    }
    int nu_c = split_u ? 2 : 1;
    int nv_c = split_v ? 2 : 1;
    iv_t u_s[2][2] = {{uL, split_u ? u_m : uR}, {u_m, uR}};
    iv_t v_s[2][2] = {{vL, split_v ? v_m : vR}, {v_m, vR}};
    for (int iu = 0; iu < nu_c; ++iu) {
        for (int iv_ = 0; iv_ < nv_c; ++iv_) {
            iv_t uc = iv_mul(iv_pt(0.5), iv_add(u_s[iu][0], u_s[iu][1]));
            iv_t vc = iv_mul(iv_pt(0.5), iv_add(v_s[iv_][0], v_s[iv_][1]));
            civ_t ws = (zone == 3) ? civ_make(uc, vc) : civ_make(iv_mul(uc, iv_cos(vc)), iv_mul(uc, iv_sin(vc)));
            double dist = civ_abs(civ_sub(ws, wm)).hi;
            iv_t dX[3];
            if (zone == 0) {
                double R_u = 0.045;
                int ns = (int)ceil(dist / 0.022); if (ns < 1) ns = 1;
                cauchy_gl3_c(ctx, phi_z0_cb, 0.0, wm, ws, R_u, ns, dX);
            } else if (zone == 1) {
                double r_min = fmin(civ_abs(wm).lo, civ_abs(ws).lo);
                if (u_s[iu][0].lo < 5e-4 || r_min < 5e-4) {
                    /* Exact L-shaped polar step inside sector (u_iv x v_iv) near zeta=0 */
                    civ_t e_vm = civ_make(iv_cos(v_m), iv_sin(v_m));
                    iv_t v_step = iv_hull(v_m, vc);
                    civ_t e_vs = civ_make(iv_cos(v_step), iv_sin(v_step));
                    civ_t d_rad = civ_scale(e_vm, iv_sub(uc, u_m));
                    civ_t d_ang = civ_mul(civ_pt(0.0, 1.0), civ_scale(e_vs, iv_mul(uc, iv_sub(vc, v_m))));
                    for (int j = 0; j < 3; ++j) {
                        dX[j] = iv_add(civ_mul(ev_b.Phi[j], d_rad).re, civ_mul(ev_b.Phi[j], d_ang).re);
                    }
                } else {
                    double R_u = 0.35 * r_min; if (R_u > 0.035) R_u = 0.035;
                    int ns = (int)ceil(dist / (0.45 * R_u)); if (ns < 1) ns = 1;
                    cauchy_gl3_c(ctx, phi_z1_cb, 0.0, wm, ws, R_u, ns, dX);
                }
            } else if (zone == 2) {
                double q_max = fmax(civ_abs(wm).hi, civ_abs(ws).hi);
                double R_u = 0.968 - q_max; if (R_u > 0.030) R_u = 0.030; if (R_u < 0.012) R_u = 0.012;
                int ns = (int)ceil(dist / (0.45 * R_u)); if (ns < 1) ns = 1;
                cauchy_gl3_c(ctx, phi_zinf_cb, sgn_q, wm, ws, R_u, ns, dX);
            } else {
                double y_min = fmin(wm.im.lo, ws.im.lo);
                if (y_min < 0.04) {
                    int ns = (int)ceil(dist / 0.004); if (ns < 4) ns = 4;
                    box_seg_c(ctx, phi_zmid_cb, 0.0, wm, ws, ns, dX);
                } else {
                    double R_u = 0.70 * y_min; if (R_u > 0.065) R_u = 0.065;
                    int ns = (int)ceil(dist / (0.45 * R_u)); if (ns < 1) ns = 1;
                    cauchy_gl3_c(ctx, phi_zmid_cb, 0.0, wm, ws, R_u, ns, dX);
                }
            }
            if (ctx->err) return;
            iv_t X_sub[3] = {iv_add(X_mid[0], dX[0]), iv_add(X_mid[1], dX[1]), iv_add(X_mid[2], dX[2])};
            certify_rect_c(ctx, zone, sgn_q, u_s[iu][0], u_s[iu][1], v_s[iv_][0], v_s[iv_][1], X_sub, check_A2, depth + 1, max_depth);
        }
    }
}

/*
 * Master C99 FE_UPWARD Complete 2D H_bar Weierstrass <-> Surrogate Bridge Certifier!
 * Returns 0 on verified completion (check out_stats[0..2] vs Gate 19A-2 targets!).
 */
int certify_2d_bridge_fe_upward(
    const double *kw_lo, const double *kw_hi,   /* 27 intervals: 17 real + 5 complex(re,im) = 27 */
    int n_ode, int ode_N,
    const double *ode_z_lo, const double *ode_z_hi,
    const double *ode_r_safe, const double *ode_R_maj,
    const double *ode_K1, const double *ode_K2,
    const double *ode_cs1_lo, const double *ode_cs1_hi,
    const double *ode_cs2_lo, const double *ode_cs2_hi,
    double c2_val, double a3nu_val, int P, int n_poly,
    const int *poly_i, const int *poly_j, const int *poly_k,
    const double *poly_a, const int *poly_fact,
    int n_cheb2, const double *cheb2, int n_cheb3, const double *cheb3,
    double zeta_a2_cut,
    double tgt_G, double tgt_J, double tgt_A,
    double *out_stats /* 8 doubles: eps_G, eps_J, eps_A, max_w, n_boxes, mid_cells, max_depth_hit, n_depth_cap */
) {
    if (!test_fe_upward_active() || !test_iv_elem_funcs()) return -1;
    fprintf(stderr, "  [C99] Starting 2D H_bar bridge certifier...\n");
    int prev = fegetround();
    if (fesetround(FE_UPWARD) != 0) return -1;
    mem_barrier();

    bridge_ctx_t ctx;
    ctx.err = 0;
    #define KW_IV(idx) iv_make(kw_lo[idx], kw_hi[idx])
    ctx.a = KW_IV(0); ctx.b = KW_IV(1); ctx.c = KW_IV(2);
    ctx.beta = KW_IV(3); ctx.p_v = KW_IV(4); ctx.th_w = KW_IV(5);
    ctx.nu2 = KW_IV(6); ctx.scale = KW_IV(7); ctx.M_x = KW_IV(8);
    ctx.L11 = KW_IV(9); ctx.L12 = KW_IV(10); ctx.L21 = KW_IV(11); ctx.L22 = KW_IV(12);
    ctx.M11 = KW_IV(13); ctx.M12 = KW_IV(14); ctx.M21 = KW_IV(15); ctx.M22 = KW_IV(16);
    ctx.A_m = civ_make(KW_IV(17), KW_IV(18));
    ctx.B_m = civ_make(KW_IV(19), KW_IV(20));
    ctx.C_m = civ_make(KW_IV(21), KW_IV(22));
    ctx.D_m = civ_make(KW_IV(23), KW_IV(24));
    ctx.det_mob = civ_make(KW_IV(25), KW_IV(26));
    #undef KW_IV

    ctx.A_over_C = civ_div(ctx.A_m, ctx.C_m, &ctx.err);
    ctx.det_over_C = civ_div(ctx.det_mob, ctx.C_m, &ctx.err);
    ctx.two_scale_over_det = civ_div(civ_make(iv_mul(iv_pt(2.0), ctx.scale), iv_pt(0.0)), ctx.det_mob, &ctx.err);
    ctx.two_scale_over_pv_det = civ_div(civ_make(iv_div(iv_mul(iv_pt(2.0), ctx.scale), ctx.p_v), iv_pt(0.0)), ctx.det_mob, &ctx.err);
    ctx.det_sq_over_4scale = civ_scale(civ_sq(ctx.det_mob), iv_div(iv_pt(1.0), iv_mul(iv_pt(4.0), ctx.scale)));
    ctx.det_mob_abs2 = civ_abs2(ctx.det_mob);

    ctx.n_ode = n_ode; ctx.ode_N = ode_N;
    for (int k = 0; k < n_ode; ++k) {
        ctx.ode_z[k] = civ_make(iv_make(ode_z_lo[2 * k], ode_z_hi[2 * k]),
                                iv_make(ode_z_lo[2 * k + 1], ode_z_hi[2 * k + 1]));
        ctx.ode_r_safe[k] = ode_r_safe[k];
        ctx.ode_R_maj[k] = ode_R_maj[k];
        ctx.ode_K1[k] = ode_K1[k];
        ctx.ode_K2[k] = ode_K2[k];
    }
    ctx.ode_cs1_lo = ode_cs1_lo; ctx.ode_cs1_hi = ode_cs1_hi;
    ctx.ode_cs2_lo = ode_cs2_lo; ctx.ode_cs2_hi = ode_cs2_hi;

    ctx.sq2 = iv_sqrt_self_verified(iv_pt(2.0));
    ctx.sq3 = iv_sqrt_self_verified(iv_pt(3.0));
    ctx.sq6 = iv_sqrt_self_verified(iv_pt(6.0));
    ctx.s0  = iv_sub(iv_pt(3.0), iv_mul(iv_pt(2.0), ctx.sq2));
    ctx.alp2 = iv_sub(iv_mul(iv_pt(2.0), ctx.nu2), iv_pt(1.0));
    ctx.alp3 = iv_sub(iv_mul(iv_pt(3.0), ctx.nu2), iv_pt(2.0));
    ctx.nu3  = iv_mul(iv_pt(3.0), ctx.nu2);
    ctx.M00 = iv_sub(ctx.sq6, ctx.sq3);
    ctx.M01 = iv_sub(ctx.sq3, iv_div(iv_mul(iv_pt(2.0), ctx.sq6), iv_pt(3.0)));
    ctx.M11_lin = iv_div(iv_pt(2.0), ctx.sq3);
    ctx.au1 = iv_neg(ctx.M00);
    ctx.c2 = iv_pt(c2_val); ctx.c2_2 = iv_sq(ctx.c2); ctx.c2_3 = iv_mul(ctx.c2_2, ctx.c2);
    ctx.a3nu = iv_pt(a3nu_val);
    ctx.sc_ch = iv_div(iv_pt(-2.0), ctx.th_w); ctx.sc_ch2 = iv_sq(ctx.sc_ch);
    ctx.P = P; ctx.n_poly = n_poly; ctx.n_cheb2 = n_cheb2; ctx.n_cheb3 = n_cheb3;
    ctx.poly_i = poly_i; ctx.poly_j = poly_j; ctx.poly_k = poly_k;
    ctx.poly_a = poly_a; ctx.poly_fact = poly_fact;
    ctx.cheb2 = cheb2; ctx.cheb3 = cheb3;

    ctx.tgt_G = tgt_G; ctx.tgt_J = tgt_J; ctx.tgt_A = tgt_A;
    ctx.eps_G = ctx.eps_J = ctx.eps_A = ctx.max_w = 0.0;
    ctx.n_boxes = 0; ctx.max_depth_hit = 0; ctx.n_depth_cap = 0;

    /* ---- 1) Zone 0: |w| <= sqrt(0.72), phi in [0, pi/2] ---- */
    iv_t R0 = iv_sqrt_self_verified(iv_pt(0.72));
    int nr0 = 16, na0 = 12;
    for (int ia = 0; ia < na0 && !ctx.err; ++ia) {
        iv_t phL = iv_div(iv_mul(IV_PI_HALF, iv_pt((double)ia)), iv_pt((double)na0));
        iv_t phR = iv_div(iv_mul(IV_PI_HALF, iv_pt((double)(ia + 1))), iv_pt((double)na0));
        iv_t phm = iv_mul(iv_pt(0.5), iv_add(phL, phR));
        civ_t em = civ_make(iv_cos(phm), iv_sin(phm));
        iv_t X_ray[3] = {ctx.M_x, ctx.M_x, iv_pt(0.0)};
        for (int ir = 0; ir < nr0 && !ctx.err; ++ir) {
            iv_t rL = iv_div(iv_mul(R0, iv_pt((double)ir)), iv_pt((double)nr0));
            iv_t rR = iv_div(iv_mul(R0, iv_pt((double)(ir + 1))), iv_pt((double)nr0));
            iv_t rm = iv_mul(iv_pt(0.5), iv_add(rL, rR));
            iv_t d1[3], d2[3];
            cauchy_gl3_c(&ctx, phi_z0_cb, 0.0, civ_scale(em, rL), civ_scale(em, rm), 0.045, 2, d1);
            iv_t X_m[3] = {iv_add(X_ray[0], d1[0]), iv_add(X_ray[1], d1[1]), iv_add(X_ray[2], d1[2])};
            certify_rect_c(&ctx, 0, 1.0, rL, rR, phL, phR, X_m, 1, 0, 7);
            cauchy_gl3_c(&ctx, phi_z0_cb, 0.0, civ_scale(em, rm), civ_scale(em, rR), 0.045, 2, d2);
            for (int j = 0; j < 3; ++j) X_ray[j] = iv_add(X_m[j], d2[j]);
        }
    }

    fprintf(stderr, "  [C99] Zone 0 done: boxes=%ld G=%.2e J=%.2e A=%.2e cap=%d err=%d\n", ctx.n_boxes, ctx.eps_G, ctx.eps_J, ctx.eps_A, ctx.n_depth_cap, ctx.err);

    /* ---- 2) Zone 1: |zeta| <= 0.72^{p_v}, arg in [-th_w, 0] ---- */
    iv_t R1_z = iv_pow_pos(iv_pt(0.72), ctx.p_v);
    double r1_arr[128];
    int nr1 = 0;
    double init_r1[] = {0.0, 1e-5, 1e-4, 6e-4, 2.5e-3, 1.0e-2, 2.5e-2, zeta_a2_cut};
    for (int k = 0; k < 8; ++k) r1_arr[nr1++] = init_r1[k];
    double rc = zeta_a2_cut;
    while (rc < R1_z.hi && nr1 < 127) {
        double step = (rc < 0.16) ? (rc * 0.04) : (rc * 0.08);
        if (step > 0.04) step = 0.04;
        rc += step;
        if (rc >= R1_z.lo - 1e-12) { r1_arr[nr1++] = R1_z.hi; break; }
        r1_arr[nr1++] = rc;
    }
    if (r1_arr[nr1 - 1] < R1_z.hi) { ctx.err = 1; }
    int na1 = 14;
    for (int ia = 0; ia < na1 && !ctx.err; ++ia) {
        iv_t aL = iv_neg(iv_div(iv_mul(ctx.th_w, iv_pt((double)(ia + 1))), iv_pt((double)na1)));
        iv_t aR = iv_neg(iv_div(iv_mul(ctx.th_w, iv_pt((double)ia)), iv_pt((double)na1)));
        iv_t am = iv_mul(iv_pt(0.5), iv_add(aL, aR));
        civ_t em = civ_make(iv_cos(am), iv_sin(am));
        iv_t X_ray[3] = {iv_pt(0.5), iv_pt(0.25), iv_pt(0.0)};
        for (int ir = 0; ir < nr1 - 1 && !ctx.err; ++ir) {
            iv_t rL = iv_pt(r1_arr[ir]);
            iv_t rR = (ir == nr1 - 2) ? R1_z : iv_pt(r1_arr[ir + 1]);
            iv_t rm = iv_mul(iv_pt(0.5), iv_add(rL, rR));
            iv_t d1[3], d2[3];
            if (rL.lo < 1e-4) {
                /* tiny radial step from zeta=0 */
                geom_t g1; eval_z1_polar(&ctx, iv_make(rL.lo, rm.hi), am, &g1);
                civ_t dz1 = civ_scale(em, iv_sub(rm, rL));
                for (int j = 0; j < 3; ++j) d1[j] = civ_mul(g1.Phi[j], dz1).re;
                geom_t g2; eval_z1_polar(&ctx, iv_make(rm.lo, rR.hi), am, &g2);
                civ_t dz2 = civ_scale(em, iv_sub(rR, rm));
                for (int j = 0; j < 3; ++j) d2[j] = civ_mul(g2.Phi[j], dz2).re;
            } else {
                double R_use1 = 0.35 * rL.lo; if (R_use1 > 0.035) R_use1 = 0.035;
                int ns1 = (int)ceil((rm.hi - rL.lo) / (0.45 * R_use1)); if (ns1 < 1) ns1 = 1;
                cauchy_gl3_c(&ctx, phi_z1_cb, 0.0, civ_scale(em, rL), civ_scale(em, rm), R_use1, ns1, d1);
                double R_use2 = 0.35 * rm.lo; if (R_use2 > 0.035) R_use2 = 0.035;
                int ns2 = (int)ceil((rR.hi - rm.lo) / (0.45 * R_use2)); if (ns2 < 1) ns2 = 1;
                cauchy_gl3_c(&ctx, phi_z1_cb, 0.0, civ_scale(em, rm), civ_scale(em, rR), R_use2, ns2, d2);
            }
            iv_t X_m[3] = {iv_add(X_ray[0], d1[0]), iv_add(X_ray[1], d1[1]), iv_add(X_ray[2], d1[2])};
            int chk_a2 = (rL.lo >= zeta_a2_cut - 1e-12) ? 1 : 0;
            certify_rect_c(&ctx, 1, 1.0, rL, rR, aL, aR, X_m, chk_a2, 0, 12);
            for (int j = 0; j < 3; ++j) X_ray[j] = iv_add(X_m[j], d2[j]);
        }
    }

    fprintf(stderr, "  [C99] Zone 1 done: boxes=%ld G=%.2e J=%.2e A=%.2e cap=%d err=%d\n", ctx.n_boxes, ctx.eps_G, ctx.eps_J, ctx.eps_A, ctx.n_depth_cap, ctx.err);

    /* ---- 3) Zone inf: |q| <= 1.39^{-1/6}, arg in [0, pi/6] ---- */
    /* Analytically derived orientation: dh/dq = +(2*scale/det_mob)*6i*den_t^2*(1+q^6)^{p_v-1}
     * with X_3 strictly decreasing along Gamma_M (arg q = 0) away from C => sgn_q = +1.0! */
    const double sgn_q = 1.0;
    geom_t chk_q; eval_zinf_polar(&ctx, iv_pt(0.2), iv_pt(0.0), sgn_q, &chk_q);
    if (!(chk_q.Phi[2].re.hi < 0.0)) { ctx.err = 1; }
    iv_t R_inf = iv_pow_pos(iv_pt(1.39), iv_div(iv_pt(-1.0), iv_pt(6.0)));
    iv_t pi6 = iv_div(IV_PI, iv_pt(6.0));
    int nri = 16, nai = 10;
    for (int ia = 0; ia < nai && !ctx.err; ++ia) {
        iv_t aL = iv_div(iv_mul(pi6, iv_pt((double)ia)), iv_pt((double)nai));
        iv_t aR = iv_div(iv_mul(pi6, iv_pt((double)(ia + 1))), iv_pt((double)nai));
        iv_t am = iv_mul(iv_pt(0.5), iv_add(aL, aR));
        civ_t em = civ_make(iv_cos(am), iv_sin(am));
        iv_t X_ray[3] = {iv_pt(0.25), iv_pt(0.25), iv_pt(0.25)};
        for (int ir = 0; ir < nri && !ctx.err; ++ir) {
            iv_t rL = iv_div(iv_mul(R_inf, iv_pt((double)ir)), iv_pt((double)nri));
            iv_t rR = iv_div(iv_mul(R_inf, iv_pt((double)(ir + 1))), iv_pt((double)nri));
            iv_t rm = iv_mul(iv_pt(0.5), iv_add(rL, rR));
            double R_u1 = 0.968 - rm.hi; if (R_u1 > 0.030) R_u1 = 0.030; if (R_u1 < 0.012) R_u1 = 0.012;
            double R_u2 = 0.968 - rR.hi; if (R_u2 > 0.030) R_u2 = 0.030; if (R_u2 < 0.012) R_u2 = 0.012;
            int ns1 = (int)ceil((rm.hi - rL.lo) / (0.45 * R_u1)); if (ns1 < 1) ns1 = 1;
            int ns2 = (int)ceil((rR.hi - rm.lo) / (0.45 * R_u2)); if (ns2 < 1) ns2 = 1;
            iv_t d1[3], d2[3];
            cauchy_gl3_c(&ctx, phi_zinf_cb, sgn_q, civ_scale(em, rL), civ_scale(em, rm), R_u1, ns1, d1);
            iv_t X_m[3] = {iv_add(X_ray[0], d1[0]), iv_add(X_ray[1], d1[1]), iv_add(X_ray[2], d1[2])};
            certify_rect_c(&ctx, 2, sgn_q, rL, rR, aL, aR, X_m, 1, 0, 7);
            cauchy_gl3_c(&ctx, phi_zinf_cb, sgn_q, civ_scale(em, rm), civ_scale(em, rR), R_u2, ns2, d2);
            for (int j = 0; j < 3; ++j) X_ray[j] = iv_add(X_m[j], d2[j]);
        }
    }

    fprintf(stderr, "  [C99] Zone inf done: boxes=%ld G=%.2e J=%.2e A=%.2e cap=%d err=%d\n", ctx.n_boxes, ctx.eps_G, ctx.eps_J, ctx.eps_A, ctx.n_depth_cap, ctx.err);

    /* ---- 4) Zone Mid: compact lens {|z|>=0.715, |1-z|>=0.715, |z|<=1.395, Im z>=0} ---- */
    int nx_f = 40, ny_f = 20;
    iv_t xs_f[41], ys_f[21], xc_f[40], yc_f[20];
    for (int i = 0; i <= nx_f; ++i) xs_f[i] = iv_add(iv_pt(-1.40), iv_div(iv_mul(iv_pt(2.80), iv_pt((double)i)), iv_pt((double)nx_f)));
    for (int j = 0; j <= ny_f; ++j) ys_f[j] = iv_div(iv_mul(iv_pt(1.40), iv_pt((double)j)), iv_pt((double)ny_f));
    for (int i = 0; i < nx_f; ++i) xc_f[i] = iv_mul(iv_pt(0.5), iv_add(xs_f[i], xs_f[i + 1]));
    for (int j = 0; j < ny_f; ++j) yc_f[j] = iv_mul(iv_pt(0.5), iv_add(ys_f[j], ys_f[j + 1]));

    int i0_m = 20, j0_m = 7;
    civ_t z_anc = civ_make(xc_f[i0_m], yc_f[j0_m]);
    civ_t w_anc = civ_polar_pow(z_anc, iv_pt(0.5), 1, &ctx.err);
    iv_t d_anc[3];
    int ns_anc = (int)ceil(civ_abs(w_anc).hi / 0.025); if (ns_anc < 1) ns_anc = 1;
    cauchy_gl3_c(&ctx, phi_z0_cb, 0.0, civ_pt(0.0, 0.0), w_anc, 0.045, ns_anc, d_anc);
    iv_t row_X[40][3];
    row_X[i0_m][0] = iv_add(ctx.M_x, d_anc[0]);
    row_X[i0_m][1] = iv_add(ctx.M_x, d_anc[1]);
    row_X[i0_m][2] = d_anc[2];

    for (int ix = i0_m - 1; ix >= 0 && !ctx.err; --ix) {
        iv_t d[3];
        cauchy_gl3_c(&ctx, phi_zmid_cb, 0.0, civ_make(xc_f[ix + 1], yc_f[j0_m]), civ_make(xc_f[ix], yc_f[j0_m]), 0.065, 3, d);
        for (int j = 0; j < 3; ++j) row_X[ix][j] = iv_add(row_X[ix + 1][j], d[j]);
    }
    for (int ix = i0_m + 1; ix < nx_f && !ctx.err; ++ix) {
        iv_t d[3];
        cauchy_gl3_c(&ctx, phi_zmid_cb, 0.0, civ_make(xc_f[ix - 1], yc_f[j0_m]), civ_make(xc_f[ix], yc_f[j0_m]), 0.065, 3, d);
        for (int j = 0; j < 3; ++j) row_X[ix][j] = iv_add(row_X[ix - 1][j], d[j]);
    }

    int mid_cells = 0;
    for (int ix = 0; ix < nx_f && !ctx.err; ++ix) {
        int active[20], j_min = 99, j_max = -1;
        for (int iy = 0; iy < ny_f; ++iy) {
            civ_t zc = civ_make(iv_make(xs_f[ix].lo, xs_f[ix + 1].hi), iv_make(ys_f[iy].lo, ys_f[iy + 1].hi));
            int act = (civ_abs(zc).hi > 0.715) && (civ_abs(civ_sub(civ_pt(1.0, 0.0), zc)).hi > 0.715) && (civ_abs(zc).lo < 1.395);
            active[iy] = act;
            if (act) { if (iy < j_min) j_min = iy; if (iy > j_max) j_max = iy; }
        }
        if (j_max < 0) continue;
        iv_t col_X[20][3];
        for (int k = 0; k < 3; ++k) col_X[j0_m][k] = row_X[ix][k];
        for (int iy = j0_m + 1; iy <= j_max && !ctx.err; ++iy) {
            iv_t d[3];
            cauchy_gl3_c(&ctx, phi_zmid_cb, 0.0, civ_make(xc_f[ix], yc_f[iy - 1]), civ_make(xc_f[ix], yc_f[iy]), 0.065, 3, d);
            for (int k = 0; k < 3; ++k) col_X[iy][k] = iv_add(col_X[iy - 1][k], d[k]);
        }
        for (int iy = j0_m - 1; iy >= j_min && !ctx.err; --iy) {
            iv_t d[3];
            double ym = yc_f[iy].lo;
            if (ym < 0.06) {
                box_seg_c(&ctx, phi_zmid_cb, 0.0, civ_make(xc_f[ix], yc_f[iy + 1]), civ_make(xc_f[ix], yc_f[iy]), 10, d);
            } else {
                double R_u = 0.75 * ym; if (R_u > 0.065) R_u = 0.065;
                int ns = (int)ceil(0.07 / (0.45 * R_u)); if (ns < 1) ns = 1;
                cauchy_gl3_c(&ctx, phi_zmid_cb, 0.0, civ_make(xc_f[ix], yc_f[iy + 1]), civ_make(xc_f[ix], yc_f[iy]), R_u, ns, d);
            }
            for (int k = 0; k < 3; ++k) col_X[iy][k] = iv_add(col_X[iy + 1][k], d[k]);
        }
        for (int iy = 0; iy < ny_f && !ctx.err; ++iy) {
            if (!active[iy]) continue;
            certify_rect_c(&ctx, 3, 1.0, xs_f[ix], xs_f[ix + 1], ys_f[iy], ys_f[iy + 1], col_X[iy], 1, 0, 7);
            mid_cells++;
        }
    }

    fprintf(stderr, "  [C99] Zone Mid done: boxes=%ld mid=%d G=%.2e J=%.2e A=%.2e cap=%d err=%d\n", ctx.n_boxes, mid_cells, ctx.eps_G, ctx.eps_J, ctx.eps_A, ctx.n_depth_cap, ctx.err);
    mem_barrier();
    fesetround(prev);
    if (ctx.err) return -4;

    out_stats[0] = ctx.eps_G;
    out_stats[1] = ctx.eps_J;
    out_stats[2] = ctx.eps_A;
    out_stats[3] = ctx.max_w;
    out_stats[4] = (double)ctx.n_boxes;
    out_stats[5] = (double)mid_cells;
    out_stats[6] = (double)ctx.max_depth_hit;
    out_stats[7] = (double)ctx.n_depth_cap;
    return 0;
}
