/*
 * fast_laguerre.c
 * Blazing-fast exact 3D periodic equal-volume Laguerre (power diagram) solver
 * for Project Kelvin (Spec S3).
 *
 * Exact C99 port of experiments/scripts/laguerre_periodic.py:
 * - Arbitrary triclinic periodic lattice P (rows a0, a1, a2).
 * - Exact 3D convex polyhedron halfspace clipping with sorted-h early exit.
 * - Exact analytical volume Jacobian J_ij = -A_ij / (2 d_ij) + damped Newton
 *   semi-discrete optimal transport solver enforcing V_i = V_torus / N to < 1e-12.
 *
 * Build on macOS Apple Silicon:
 *   clang -O3 -march=native -shared -fPIC -o experiments/scripts/libfastlaguerre.so experiments/scripts/fast_laguerre.c -lm
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define MAX_FACES 96
#define MAX_VERTS 40
#define MAX_N 256

typedef struct {
    int n_verts;
    int neighbor;  /* -1 for bounding box, 0..N-1 for site */
    double dist;
    double n[3];
    double v[MAX_VERTS][3];
} PolyFace;

typedef struct {
    int n_faces;
    PolyFace faces[MAX_FACES];
} PolyCell;

typedef struct {
    double h;
    double dist;
    int j;
    int s_idx;
} CandPlane;

static inline double dot3(const double a[3], const double b[3]) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

static inline void cross3(const double a[3], const double b[3], double out[3]) {
    out[0] = a[1]*b[2] - a[2]*b[1];
    out[1] = a[2]*b[0] - a[0]*b[2];
    out[2] = a[0]*b[1] - a[1]*b[0];
}

static inline double dist2_3(const double a[3], const double b[3]) {
    double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
    return dx*dx + dy*dy + dz*dz;
}

static int cmp_cand(const void *a, const void *b) {
    double ha = ((const CandPlane *)a)->h;
    double hb = ((const CandPlane *)b)->h;
    return (ha < hb) ? -1 : (ha > hb ? 1 : 0);
}

static void init_cube(PolyCell *cell, double c) {
    static const double coords[6][4][3] = {
        {{ 1,-1,-1}, { 1, 1,-1}, { 1, 1, 1}, { 1,-1, 1}},
        {{-1,-1,-1}, {-1,-1, 1}, {-1, 1, 1}, {-1, 1,-1}},
        {{-1, 1,-1}, {-1, 1, 1}, { 1, 1, 1}, { 1, 1,-1}},
        {{-1,-1,-1}, { 1,-1,-1}, { 1,-1, 1}, {-1,-1, 1}},
        {{-1,-1, 1}, { 1,-1, 1}, { 1, 1, 1}, {-1, 1, 1}},
        {{-1,-1,-1}, {-1, 1,-1}, { 1, 1,-1}, { 1,-1,-1}}
    };
    static const double norms[6][3] = {
        {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}
    };
    cell->n_faces = 6;
    for (int f = 0; f < 6; f++) {
        PolyFace *pf = &cell->faces[f];
        pf->n_verts = 4;
        pf->neighbor = -1;
        pf->dist = c;
        pf->n[0] = norms[f][0]; pf->n[1] = norms[f][1]; pf->n[2] = norms[f][2];
        for (int k = 0; k < 4; k++) {
            pf->v[k][0] = coords[f][k][0] * c;
            pf->v[k][1] = coords[f][k][1] * c;
            pf->v[k][2] = coords[f][k][2] * c;
        }
    }
}

/* Clip polygon pf against halfspace n . z <= h.
 * Appends cut points into cap_pts (deduplicated with tol 1e-9).
 * Returns 1 if clipped face still has >= 3 verts, 0 if eliminated. */
static int clip_face(
    PolyFace *pf,
    const double n[3],
    double h,
    double cap_pts[][3],
    int *n_cap,
    int max_cap
) {
    const double eps = 1e-12;
    int m = pf->n_verts;
    double dists[MAX_VERTS];
    int all_in = 1, all_out = 1;
    for (int k = 0; k < m; k++) {
        double d = dot3(pf->v[k], n) - h;
        dists[k] = d;
        if (d > eps) all_in = 0;
        if (d < -eps) all_out = 0;
    }
    if (all_in) return 1;
    if (all_out) return 0;

    double out[MAX_VERTS][3];
    int n_out = 0;
    for (int k = 0; k < m; k++) {
        int kn = (k + 1 == m) ? 0 : k + 1;
        const double *p1 = pf->v[k];
        const double *p2 = pf->v[kn];
        double d1 = dists[k], d2 = dists[kn];
        if (d1 <= eps && n_out < MAX_VERTS) {
            out[n_out][0] = p1[0]; out[n_out][1] = p1[1]; out[n_out][2] = p1[2];
            n_out++;
        }
        double cut[3];
        int has_cut = 0;
        if ((d1 < -eps && d2 > eps) || (d1 > eps && d2 < -eps)) {
            double t = d1 / (d1 - d2);
            cut[0] = p1[0] + t * (p2[0] - p1[0]);
            cut[1] = p1[1] + t * (p2[1] - p1[1]);
            cut[2] = p1[2] + t * (p2[2] - p1[2]);
            if (n_out < MAX_VERTS) {
                out[n_out][0] = cut[0]; out[n_out][1] = cut[1]; out[n_out][2] = cut[2];
                n_out++;
            }
            has_cut = 1;
        } else if (fabs(d1) <= eps && d2 > eps) {
            cut[0] = p1[0]; cut[1] = p1[1]; cut[2] = p1[2];
            has_cut = 1;
        } else if (d1 > eps && fabs(d2) <= eps) {
            cut[0] = p2[0]; cut[1] = p2[1]; cut[2] = p2[2];
            has_cut = 1;
        }
        if (has_cut && *n_cap < max_cap) {
            int dup = 0;
            for (int u = 0; u < *n_cap; u++) {
                if (dist2_3(cut, cap_pts[u]) <= 1e-18) { dup = 1; break; }
            }
            if (!dup) {
                cap_pts[*n_cap][0] = cut[0];
                cap_pts[*n_cap][1] = cut[1];
                cap_pts[*n_cap][2] = cut[2];
                (*n_cap)++;
            }
        }
    }
    if (n_out < 3) return 0;

    /* Deduplicate consecutive vertices */
    int n_clean = 0;
    for (int k = 0; k < n_out; k++) {
        if (n_clean == 0 || dist2_3(out[k], pf->v[n_clean - 1]) > 1e-22) {
            pf->v[n_clean][0] = out[k][0];
            pf->v[n_clean][1] = out[k][1];
            pf->v[n_clean][2] = out[k][2];
            n_clean++;
        }
    }
    if (n_clean >= 2 && dist2_3(pf->v[0], pf->v[n_clean - 1]) <= 1e-22) {
        n_clean--;
    }
    if (n_clean < 3) return 0;
    pf->n_verts = n_clean;
    return 1;
}

static void order_ccw_and_store(PolyFace *dst, double pts[][3], int n_pts, const double n[3], int neighbor, double d_ij) {
    double cen[3] = {0, 0, 0};
    for (int k = 0; k < n_pts; k++) {
        cen[0] += pts[k][0]; cen[1] += pts[k][1]; cen[2] += pts[k][2];
    }
    cen[0] /= n_pts; cen[1] /= n_pts; cen[2] /= n_pts;

    double tmp[3] = {1.0, 0.0, 0.0};
    if (fabs(n[0]) >= 0.9) { tmp[0] = 0.0; tmp[1] = 1.0; tmp[2] = 0.0; }
    double u[3], v[3];
    cross3(n, tmp, u);
    double un = sqrt(dot3(u, u));
    u[0] /= un; u[1] /= un; u[2] /= un;
    cross3(n, u, v);

    double ang[MAX_VERTS];
    int idx[MAX_VERTS];
    for (int k = 0; k < n_pts; k++) {
        double rel[3] = {pts[k][0] - cen[0], pts[k][1] - cen[1], pts[k][2] - cen[2]};
        ang[k] = atan2(dot3(rel, v), dot3(rel, u));
        idx[k] = k;
    }
    /* Simple insertion sort (n_pts <= 12 typically) */
    for (int i = 1; i < n_pts; i++) {
        int key = idx[i];
        double ka = ang[key];
        int j = i - 1;
        while (j >= 0 && ang[idx[j]] > ka) {
            idx[j + 1] = idx[j];
            j--;
        }
        idx[j + 1] = key;
    }
    dst->n_verts = n_pts;
    dst->neighbor = neighbor;
    dst->dist = d_ij;
    dst->n[0] = n[0]; dst->n[1] = n[1]; dst->n[2] = n[2];
    for (int k = 0; k < n_pts; k++) {
        int id = idx[k];
        dst->v[k][0] = pts[id][0];
        dst->v[k][1] = pts[id][1];
        dst->v[k][2] = pts[id][2];
    }
}

/* Build single power cell i and compute volume, area, face_count, Jacobian row, gon counts */
static int build_power_cell_c(
    int i,
    int N,
    const double *sites,       /* N x 3 */
    const double *weights,     /* N */
    const double *shift_vecs,  /* S x 3 */
    int S,
    int zero_shift_idx,
    double init_radius,
    CandPlane *cands,          /* scratch buffer size N*S */
    double *vol_out,
    double *area_out,
    int *fcount_out,
    double *J_row,             /* length N, zero-initialized by caller */
    int *gon_hist16,           /* length 16, accumulated by caller */
    int *box_touched_out
) {
    const double *xi = &sites[3 * i];
    double wi = weights[i];

    int n_cands = 0;
    for (int j = 0; j < N; j++) {
        const double *xj = &sites[3 * j];
        double dw = wi - weights[j];
        for (int s = 0; s < S; s++) {
            if (j == i && s == zero_shift_idx) continue;
            const double *sv = &shift_vecs[3 * s];
            double dx = (xj[0] + sv[0]) - xi[0];
            double dy = (xj[1] + sv[1]) - xi[1];
            double dz = (xj[2] + sv[2]) - xi[2];
            double d2 = dx*dx + dy*dy + dz*dz;
            if (d2 < 1e-24) continue;
            double d = sqrt(d2);
            double h = (d2 + dw) / (2.0 * d);
            cands[n_cands].h = h;
            cands[n_cands].dist = d;
            cands[n_cands].j = j;
            cands[n_cands].s_idx = s;
            n_cands++;
        }
    }
    qsort(cands, (size_t)n_cands, sizeof(CandPlane), cmp_cand);

    PolyCell cell;
    init_cube(&cell, init_radius);
    double max_r = init_radius * 1.7320508075688772;

    for (int c = 0; c < n_cands; c++) {
        double h = cands[c].h;
        if (h > max_r + 1e-10) break;
        int j = cands[c].j;
        int s = cands[c].s_idx;
        double d_ij = cands[c].dist;
        const double *xj = &sites[3 * j];
        const double *sv = &shift_vecs[3 * s];
        double nvec[3] = {
            ((xj[0] + sv[0]) - xi[0]) / d_ij,
            ((xj[1] + sv[1]) - xi[1]) / d_ij,
            ((xj[2] + sv[2]) - xi[2]) / d_ij
        };

        /* Fast violation check */
        int violated = 0;
        for (int f = 0; f < cell.n_faces && !violated; f++) {
            const PolyFace *pf = &cell.faces[f];
            for (int k = 0; k < pf->n_verts; k++) {
                if (dot3(pf->v[k], nvec) > h + 1e-12) {
                    violated = 1;
                    break;
                }
            }
        }
        if (!violated) continue;

        double cap_pts[MAX_VERTS][3];
        int n_cap = 0;
        int out_f = 0;
        for (int f = 0; f < cell.n_faces; f++) {
            if (clip_face(&cell.faces[f], nvec, h, cap_pts, &n_cap, MAX_VERTS)) {
                if (out_f != f) cell.faces[out_f] = cell.faces[f];
                out_f++;
            }
        }
        cell.n_faces = out_f;

        if (n_cap >= 3 && cell.n_faces < MAX_FACES) {
            PolyFace tmp_cap;
            order_ccw_and_store(&tmp_cap, cap_pts, n_cap, nvec, j, d_ij);
            /* Check area > 1e-13 */
            double csum[3] = {0, 0, 0};
            const double *v0 = tmp_cap.v[0];
            for (int k = 1; k < tmp_cap.n_verts - 1; k++) {
                double e1[3] = {tmp_cap.v[k][0]-v0[0], tmp_cap.v[k][1]-v0[1], tmp_cap.v[k][2]-v0[2]};
                double e2[3] = {tmp_cap.v[k+1][0]-v0[0], tmp_cap.v[k+1][1]-v0[1], tmp_cap.v[k+1][2]-v0[2]};
                double cr[3];
                cross3(e1, e2, cr);
                csum[0] += cr[0]; csum[1] += cr[1]; csum[2] += cr[2];
            }
            if (0.5 * sqrt(dot3(csum, csum)) > 1e-13) {
                cell.faces[cell.n_faces++] = tmp_cap;
            }
        }

        if (cell.n_faces == 0) {
            *vol_out = 0.0;
            *area_out = 0.0;
            *fcount_out = 0;
            *box_touched_out = 0;
            return 1; /* empty */
        }

        double max_r2 = 0.0;
        for (int f = 0; f < cell.n_faces; f++) {
            const PolyFace *pf = &cell.faces[f];
            for (int k = 0; k < pf->n_verts; k++) {
                double r2 = dot3(pf->v[k], pf->v[k]);
                if (r2 > max_r2) max_r2 = r2;
            }
        }
        max_r = sqrt(max_r2);
    }

    double vol = 0.0, area = 0.0;
    int fcount = 0;
    int box_touched = 0;
    for (int f = 0; f < cell.n_faces; f++) {
        const PolyFace *pf = &cell.faces[f];
        if (pf->neighbor < 0) box_touched = 1;
        const double *v0 = pf->v[0];
        double f_area = 0.0, f_vol6 = 0.0;
        for (int k = 1; k < pf->n_verts - 1; k++) {
            const double *p1 = pf->v[k];
            const double *p2 = pf->v[k + 1];
            double e1[3] = {p1[0]-v0[0], p1[1]-v0[1], p1[2]-v0[2]};
            double e2[3] = {p2[0]-v0[0], p2[1]-v0[1], p2[2]-v0[2]};
            double cr[3], cr12[3];
            cross3(e1, e2, cr);
            f_area += 0.5 * sqrt(dot3(cr, cr));
            cross3(p1, p2, cr12);
            f_vol6 += dot3(v0, cr12);
        }
        if (f_area < 1e-13) continue;
        area += f_area;
        vol += f_vol6 / 6.0;
        fcount++;
        if (pf->n_verts < 16) gon_hist16[pf->n_verts]++;
        int nb = pf->neighbor;
        if (nb >= 0 && nb != i && pf->dist > 0.0) {
            double val = f_area / (2.0 * pf->dist);
            J_row[i] += val;
            J_row[nb] -= val;
        }
    }

    *vol_out = vol;
    *area_out = area;
    *fcount_out = fcount;
    *box_touched_out = box_touched;
    return 0; /* non-empty */
}

/* Gaussian elimination with partial pivoting for small N x N system A x = b */
static int solve_linear_system(int N, double *A, double *b, double *x) {
    for (int k = 0; k < N; k++) {
        int piv = k;
        double maxv = fabs(A[k*N + k]);
        for (int r = k + 1; r < N; r++) {
            double v = fabs(A[r*N + k]);
            if (v > maxv) { maxv = v; piv = r; }
        }
        if (maxv < 1e-15) return 0;
        if (piv != k) {
            for (int c = k; c < N; c++) {
                double tmp = A[k*N + c];
                A[k*N + c] = A[piv*N + c];
                A[piv*N + c] = tmp;
            }
            double tb = b[k]; b[k] = b[piv]; b[piv] = tb;
        }
        double diag = A[k*N + k];
        for (int r = k + 1; r < N; r++) {
            double fac = A[r*N + k] / diag;
            A[r*N + k] = 0.0;
            for (int c = k + 1; c < N; c++) {
                A[r*N + c] -= fac * A[k*N + c];
            }
            b[r] -= fac * b[k];
        }
    }
    for (int k = N - 1; k >= 0; k--) {
        double sum = b[k];
        for (int c = k + 1; c < N; c++) sum -= A[k*N + c] * x[c];
        x[k] = sum / A[k*N + k];
    }
    return 1;
}

static int invert_3x3(const double P[9], double Pinv[9]) {
    double a = P[0], b = P[1], c = P[2];
    double d = P[3], e = P[4], f = P[5];
    double g = P[6], h = P[7], i = P[8];
    double det = a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g);
    if (fabs(det) < 1e-15) return 0;
    double invd = 1.0 / det;
    Pinv[0] = (e*i - f*h) * invd;
    Pinv[1] = (c*h - b*i) * invd;
    Pinv[2] = (b*f - c*e) * invd;
    Pinv[3] = (f*g - d*i) * invd;
    Pinv[4] = (a*i - c*g) * invd;
    Pinv[5] = (c*d - a*f) * invd;
    Pinv[6] = (d*h - e*g) * invd;
    Pinv[7] = (b*g - a*h) * invd;
    Pinv[8] = (a*e - b*d) * invd;
    return 1;
}

static int generate_shifts(const double P[9], double r_cut, double **shift_vecs_out, int *zero_idx_out) {
    double Pinv[9];
    if (!invert_3x3(P, Pinv)) return 0;
    int b[3];
    for (int k = 0; k < 3; k++) {
        double col_norm = sqrt(Pinv[k]*Pinv[k] + Pinv[3+k]*Pinv[3+k] + Pinv[6+k]*Pinv[6+k]);
        int bk = (int)ceil(r_cut * col_norm) + 1;
        if (bk < 2) bk = 2;
        if (bk > 12) bk = 12;
        b[k] = bk;
    }
    int max_s = (2*b[0]+1) * (2*b[1]+1) * (2*b[2]+1);
    double *sv = (double *)malloc((size_t)max_s * 3 * sizeof(double));
    int count = 0;
    int zidx = -1;
    double r2_cut = (r_cut + 1e-9) * (r_cut + 1e-9);
    for (int n0 = -b[0]; n0 <= b[0]; n0++) {
        for (int n1 = -b[1]; n1 <= b[1]; n1++) {
            for (int n2 = -b[2]; n2 <= b[2]; n2++) {
                double vx = n0*P[0] + n1*P[3] + n2*P[6];
                double vy = n0*P[1] + n1*P[4] + n2*P[7];
                double vz = n0*P[2] + n1*P[5] + n2*P[8];
                if (vx*vx + vy*vy + vz*vz <= r2_cut) {
                    if (n0 == 0 && n1 == 0 && n2 == 0) zidx = count;
                    sv[3*count + 0] = vx;
                    sv[3*count + 1] = vy;
                    sv[3*count + 2] = vz;
                    count++;
                }
            }
        }
    }
    *shift_vecs_out = sv;
    *zero_idx_out = zidx;
    return count;
}

static int eval_diagram_internal(
    int N,
    const double *sites,
    const double *P,
    const double *w,
    double v_cell,
    double *vols,
    double *areas,
    int *fcounts,
    double *J,
    int *gon_hist16,
    int *any_empty_out,
    int *any_box_out
) {
    double char_len = cbrt(v_cell);
    double diag_len = sqrt(P[0]*P[0]+P[1]*P[1]+P[2]*P[2])
                    + sqrt(P[3]*P[3]+P[4]*P[4]+P[5]*P[5])
                    + sqrt(P[6]*P[6]+P[7]*P[7]+P[8]*P[8]);
    double wmin = w[0], wmax = w[0];
    for (int i = 1; i < N; i++) {
        if (w[i] < wmin) wmin = w[i];
        if (w[i] > wmax) wmax = w[i];
    }
    double w_span = wmax - wmin;
    double r1 = 3.6 * char_len;
    double r2 = diag_len + 1.5 * char_len;
    double r3 = 2.5 * sqrt((w_span > 0 ? w_span : 0.0) + 4.0 * char_len * char_len);
    double shell_r = r1;
    if (r2 > shell_r) shell_r = r2;
    if (r3 > shell_r) shell_r = r3;
    double init_r = (2.2 * char_len > 0.55 * shell_r) ? (2.2 * char_len) : (0.55 * shell_r);

    for (int attempt = 0; attempt < 2; attempt++) {
        double *shift_vecs = NULL;
        int zidx = -1;
        int S = generate_shifts(P, shell_r, &shift_vecs, &zidx);
        if (S <= 0 || zidx < 0) { free(shift_vecs); return 0; }
        CandPlane *cands = (CandPlane *)malloc((size_t)(N * S) * sizeof(CandPlane));
        memset(J, 0, (size_t)(N * N) * sizeof(double));
        memset(gon_hist16, 0, 16 * sizeof(int));
        int any_empty = 0, any_box = 0;
        for (int i = 0; i < N; i++) {
            int bt = 0;
            int emp = build_power_cell_c(
                i, N, sites, w, shift_vecs, S, zidx, init_r, cands,
                &vols[i], &areas[i], &fcounts[i], &J[i*N], gon_hist16, &bt
            );
            if (emp) any_empty = 1;
            if (bt) any_box = 1;
        }
        free(cands);
        free(shift_vecs);
        *any_empty_out = any_empty;
        *any_box_out = any_box;
        if (!any_box || any_empty) return 1;
        shell_r *= 1.6;
        init_r *= 1.6;
    }
    return 1;
}

/*
 * Public C API callable from Python ctypes.
 * Returns 1 if converged (max_vol_rel_err < tol and no empty/box cells), 0 otherwise.
 */
int solve_equal_volume_laguerre_c(
    int N,
    const double *frac_sites,   /* N x 3 */
    const double *P,            /* 3 x 3 row-major */
    double *weights_inout,      /* N (initial guess on entry, converged on exit) */
    double tol,
    int max_iter,
    double *S_cell_out,
    double *max_vol_rel_err_out,
    int *newton_iters_out,
    double *vols_out,           /* N */
    double *areas_out,          /* N */
    int *fcounts_out,           /* N */
    int *gon_hist16_out         /* 16 (unique shared faces, already halved) */
) {
    if (N <= 0 || N > MAX_N) return 0;
    double det = P[0]*(P[4]*P[8] - P[5]*P[7])
               - P[1]*(P[3]*P[8] - P[5]*P[6])
               + P[2]*(P[3]*P[7] - P[4]*P[6]);
    double v_torus = fabs(det);
    if (v_torus < 1e-12) return 0;
    double v_target = v_torus / (double)N;

    double sites[MAX_N * 3];
    double w[MAX_N];
    double w_mean = 0.0;
    for (int i = 0; i < N; i++) {
        double u0 = frac_sites[3*i + 0] - floor(frac_sites[3*i + 0]);
        double u1 = frac_sites[3*i + 1] - floor(frac_sites[3*i + 1]);
        double u2 = frac_sites[3*i + 2] - floor(frac_sites[3*i + 2]);
        sites[3*i + 0] = u0*P[0] + u1*P[3] + u2*P[6];
        sites[3*i + 1] = u0*P[1] + u1*P[4] + u2*P[7];
        sites[3*i + 2] = u0*P[2] + u1*P[5] + u2*P[8];
        w[i] = weights_inout[i];
        w_mean += w[i];
    }
    w_mean /= (double)N;
    for (int i = 0; i < N; i++) w[i] -= w_mean;

    double *J = (double *)malloc((size_t)(N * N) * sizeof(double));
    double *J_try = (double *)malloc((size_t)(N * N) * sizeof(double));
    double *A = (double *)malloc((size_t)(N * N) * sizeof(double));
    if (!J || !J_try || !A) {
        free(J); free(J_try); free(A);
        return 0;
    }
    int gon[16];
    int any_empty = 0, any_box = 0;
    if (!eval_diagram_internal(N, sites, P, w, v_target, vols_out, areas_out, fcounts_out, J, gon, &any_empty, &any_box)) {
        free(J); free(J_try); free(A);
        return 0;
    }

    int it = 0;
    double max_rel = 1e9;
    double vols_try[MAX_N], areas_try[MAX_N];
    int fc_try[MAX_N], gon_try[16];

    for (it = 0; it < max_iter; it++) {
        double err[MAX_N];
        max_rel = 0.0;
        double norm2 = 0.0;
        for (int i = 0; i < N; i++) {
            err[i] = vols_out[i] - v_target;
            double rel = fabs(err[i]) / v_target;
            if (rel > max_rel) max_rel = rel;
            norm2 += err[i] * err[i];
        }
        if (max_rel < tol && !any_empty && !any_box) break;
        if (N == 1) break;

        double norm0 = sqrt(norm2);
        double rhs[MAX_N], dw[MAX_N];
        double reg = 1.0 / (double)N;
        for (int r = 0; r < N; r++) {
            rhs[r] = -err[r];
            for (int c = 0; c < N; c++) {
                A[r*N + c] = J[r*N + c] + reg;
            }
        }
        if (!solve_linear_system(N, A, rhs, dw)) break;
        double dw_mean = 0.0;
        for (int i = 0; i < N; i++) dw_mean += dw[i];
        dw_mean /= (double)N;
        for (int i = 0; i < N; i++) dw[i] -= dw_mean;

        double alpha = 1.0;
        int accepted = 0;
        for (int ls = 0; ls < 25; ls++) {
            double w_try[MAX_N];
            for (int i = 0; i < N; i++) w_try[i] = w[i] + alpha * dw[i];
            int emp_t = 0, box_t = 0;
            if (eval_diagram_internal(N, sites, P, w_try, v_target, vols_try, areas_try, fc_try, J_try, gon_try, &emp_t, &box_t)) {
                int all_pos = !emp_t;
                double nt2 = 0.0;
                for (int i = 0; i < N; i++) {
                    if (vols_try[i] <= 1e-6 * v_target) all_pos = 0;
                    double e = vols_try[i] - v_target;
                    nt2 += e * e;
                }
                double norm_try = sqrt(nt2);
                if (all_pos && (norm_try < norm0 * (1.0 - 1e-4 * alpha) || norm_try < tol * v_target)) {
                    memcpy(w, w_try, (size_t)N * sizeof(double));
                    memcpy(vols_out, vols_try, (size_t)N * sizeof(double));
                    memcpy(areas_out, areas_try, (size_t)N * sizeof(double));
                    memcpy(fcounts_out, fc_try, (size_t)N * sizeof(int));
                    memcpy(J, J_try, (size_t)(N * N) * sizeof(double));
                    memcpy(gon, gon_try, 16 * sizeof(int));
                    any_empty = emp_t;
                    any_box = box_t;
                    accepted = 1;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!accepted) break;
    }

    max_rel = 0.0;
    double sum_area = 0.0;
    for (int i = 0; i < N; i++) {
        double rel = fabs(vols_out[i] - v_target) / v_target;
        if (rel > max_rel) max_rel = rel;
        sum_area += areas_out[i];
        weights_inout[i] = w[i];
    }
    double s_cell = (sum_area / (double)N) / pow(v_target, 2.0 / 3.0);
    *S_cell_out = s_cell;
    *max_vol_rel_err_out = max_rel;
    *newton_iters_out = it;
    for (int k = 0; k < 16; k++) gon_hist16_out[k] = gon[k] / 2;
    free(J);
    free(J_try);
    free(A);

    return (max_rel < tol && !any_empty && !any_box) ? 1 : 0;
}
