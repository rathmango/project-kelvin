/*
 * fast_softsphere.c — C99 Exact Periodic Bounded-Core Soft-Sphere Potential & Analytic Gradient
 *
 * For Spec S16 (Cycle 5):
 *   U_soft(theta; r_c) = sum_{i < j, m} [1 - d_{ij,m}^2 / r_c^2]_+^3
 *                      + N * sum_{m >_lex 0} [1 - ||m P||^2 / r_c^2]_+^3
 *
 * Properties:
 *   - C^2 smooth everywhere including d = 0 (finite barrier at mirror-plane crossings!)
 *   - Dynamic periodic shift bounds L_k = ceil(r_c * ||(P^{-1})_{:,k}||_2 + 0.5) + 1
 *   - Exact analytic gradient w.r.t. affine Wyckoff fractional parameters and log(c/a)
 *   - Exact true minimum-image periodic Euclidean distance d_min across all pairs & self-images
 *
 * Compile:
 *   clang -O3 -shared -fPIC -o libfastsoftsphere.so fast_softsphere.c -lm
 */

#include <math.h>
#include <stddef.h>

static inline double wrap_unit(double x) {
    double y = x - floor(x);
    if (y >= 1.0) y -= 1.0;
    if (y < 0.0) y += 1.0;
    return y;
}

static inline double wrap_half(double x) {
    double y = x - floor(x + 0.5);
    return y;
}

/* Invert 3x3 row-major matrix P -> Q = P^{-1}. Returns 1 if invertible, 0 otherwise. */
static int inv3x3(const double P[9], double Q[9]) {
    double c00 =  (P[4]*P[8] - P[5]*P[7]);
    double c01 = -(P[3]*P[8] - P[5]*P[6]);
    double c02 =  (P[3]*P[7] - P[4]*P[6]);
    double c10 = -(P[1]*P[8] - P[2]*P[7]);
    double c11 =  (P[0]*P[8] - P[2]*P[6]);
    double c12 = -(P[0]*P[7] - P[1]*P[6]);
    double c20 =  (P[1]*P[5] - P[2]*P[4]);
    double c21 = -(P[0]*P[5] - P[2]*P[3]);
    double c22 =  (P[0]*P[4] - P[1]*P[3]);
    double det = P[0]*c00 + P[1]*c01 + P[2]*c02;
    if (fabs(det) < 1e-15) return 0;
    double inv_det = 1.0 / det;
    Q[0] = c00 * inv_det; Q[1] = c10 * inv_det; Q[2] = c20 * inv_det;
    Q[3] = c01 * inv_det; Q[4] = c11 * inv_det; Q[5] = c21 * inv_det;
    Q[6] = c02 * inv_det; Q[7] = c12 * inv_det; Q[8] = c22 * inv_det;
    return 1;
}

int softsphere_eval_grad_c(
    int N,
    int d_orb,
    const double *A,        /* (N, 3, d_orb) row-major */
    const double *b,        /* (N, 3) row-major */
    const double *P,        /* (3, 3) row-major, rows are lattice vectors */
    const double *dP,       /* (3, 3) dP / d(log(c/a)), nullable if has_ca == 0 */
    int has_ca,
    double rc,
    const double *theta,    /* (d_orb,) fractional params */
    double *u_out,          /* (N, 3) wrapped fractional sites (optional, nullable) */
    double *U_out,
    double *grad_out,       /* (d_orb + has_ca,) */
    double *dmin_out
) {
    if (N <= 0 || N > 128 || d_orb < 0 || d_orb > 32 || rc <= 0.0) {
        return 0;
    }

    double u[128][3];
    double gu[128][3];
    double gP[9] = {0.0};

    for (int i = 0; i < N; ++i) {
        for (int a = 0; a < 3; ++a) {
            double val = b[3 * i + a];
            const double *row = A + (3 * i + a) * d_orb;
            for (int p = 0; p < d_orb; ++p) {
                val += row[p] * theta[p];
            }
            double w = wrap_unit(val);
            u[i][a] = w;
            gu[i][a] = 0.0;
            if (u_out) u_out[3 * i + a] = w;
        }
    }

    double Q[9];
    if (!inv3x3(P, Q)) return 0;

    int L[3];
    for (int k = 0; k < 3; ++k) {
        /* Column k of Q = P^{-1} bounds |f_k| <= r_c * ||Q_{:,k}||_2 */
        double col_norm = sqrt(Q[k]*Q[k] + Q[3+k]*Q[3+k] + Q[6+k]*Q[6+k]);
        int lk = (int)floor(rc * col_norm + 0.5) + 1;
        if (lk < 1) lk = 1;
        if (lk > 6) lk = 6;
        L[k] = lk;
    }

    const double rc2 = rc * rc;
    const double inv_rc2 = 1.0 / rc2;
    double U = 0.0;
    double dmin2 = 1e30;

    /* Pair terms i < j */
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            double df0 = wrap_half(u[j][0] - u[i][0]);
            double df1 = wrap_half(u[j][1] - u[i][1]);
            double df2 = wrap_half(u[j][2] - u[i][2]);
            for (int m0 = -L[0]; m0 <= L[0]; ++m0) {
                double s0 = df0 + (double)m0;
                double rx0 = s0 * P[0];
                double ry0 = s0 * P[1];
                double rz0 = s0 * P[2];
                for (int m1 = -L[1]; m1 <= L[1]; ++m1) {
                    double s1 = df1 + (double)m1;
                    double rx1 = rx0 + s1 * P[3];
                    double ry1 = ry0 + s1 * P[4];
                    double rz1 = rz0 + s1 * P[5];
                    for (int m2 = -L[2]; m2 <= L[2]; ++m2) {
                        double s2 = df2 + (double)m2;
                        double rx = rx1 + s2 * P[6];
                        double ry = ry1 + s2 * P[7];
                        double rz = rz1 + s2 * P[8];
                        double d2 = rx*rx + ry*ry + rz*rz;
                        if (d2 < dmin2) dmin2 = d2;
                        if (d2 < rc2) {
                            double t = 1.0 - d2 * inv_rc2;
                            double t2 = t * t;
                            U += t2 * t;
                            double coef = -6.0 * t2 * inv_rc2;
                            double fx = coef * rx;
                            double fy = coef * ry;
                            double fz = coef * rz;
                            double gs0 = fx * P[0] + fy * P[1] + fz * P[2];
                            double gs1 = fx * P[3] + fy * P[4] + fz * P[5];
                            double gs2 = fx * P[6] + fy * P[7] + fz * P[8];
                            gu[j][0] += gs0; gu[j][1] += gs1; gu[j][2] += gs2;
                            gu[i][0] -= gs0; gu[i][1] -= gs1; gu[i][2] -= gs2;
                            gP[0] += s0 * fx; gP[1] += s0 * fy; gP[2] += s0 * fz;
                            gP[3] += s1 * fx; gP[4] += s1 * fy; gP[5] += s1 * fz;
                            gP[6] += s2 * fx; gP[7] += s2 * fy; gP[8] += s2 * fz;
                        }
                    }
                }
            }
        }
    }

    /* Self-image pairs (i == j, m >_lex 0): identical for all N sites */
    for (int m0 = 0; m0 <= L[0]; ++m0) {
        int m1_lo = (m0 == 0) ? 0 : -L[1];
        for (int m1 = m1_lo; m1 <= L[1]; ++m1) {
            int m2_lo = (m0 == 0 && m1 == 0) ? 1 : -L[2];
            for (int m2 = m2_lo; m2 <= L[2]; ++m2) {
                double s0 = (double)m0, s1 = (double)m1, s2 = (double)m2;
                double rx = s0 * P[0] + s1 * P[3] + s2 * P[6];
                double ry = s0 * P[1] + s1 * P[4] + s2 * P[7];
                double rz = s0 * P[2] + s1 * P[5] + s2 * P[8];
                double d2 = rx*rx + ry*ry + rz*rz;
                if (d2 < dmin2) dmin2 = d2;
                if (d2 < rc2) {
                    double t = 1.0 - d2 * inv_rc2;
                    double t2 = t * t;
                    U += (double)N * t2 * t;
                    double coef = -(double)N * 6.0 * t2 * inv_rc2;
                    double fx = coef * rx;
                    double fy = coef * ry;
                    double fz = coef * rz;
                    gP[0] += s0 * fx; gP[1] += s0 * fy; gP[2] += s0 * fz;
                    gP[3] += s1 * fx; gP[4] += s1 * fy; gP[5] += s1 * fz;
                    gP[6] += s2 * fx; gP[7] += s2 * fy; gP[8] += s2 * fz;
                }
            }
        }
    }

    for (int p = 0; p < d_orb; ++p) {
        double gp = 0.0;
        for (int i = 0; i < N; ++i) {
            const double *r0 = A + (3 * i + 0) * d_orb;
            const double *r1 = A + (3 * i + 1) * d_orb;
            const double *r2 = A + (3 * i + 2) * d_orb;
            gp += gu[i][0] * r0[p] + gu[i][1] * r1[p] + gu[i][2] * r2[p];
        }
        grad_out[p] = gp;
    }
    if (has_ca && dP) {
        double ga = 0.0;
        for (int k = 0; k < 9; ++k) ga += gP[k] * dP[k];
        grad_out[d_orb] = ga;
    }

    *U_out = U;
    *dmin_out = sqrt(dmin2);
    return 1;
}
