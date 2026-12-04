/*
 * fast_foam_zipper.c — Exact 3-Cycle Zipper & K4-Link Periodic 3-Manifold Solver
 * for Spec S8-B (Pure {Z12(0,12,0), Z13_iso_0, Z14(0,12,2)} Periodic-Torus Search).
 *
 * Searches closed orientable 3-manifold face-gluings of N combinatorial polyhedra
 * with exact:
 *   1. Face-to-face opposite-orientation pairing (sigma^2 = id, no fixed points)
 *   2. Exact valence-3 foam edges: (tau o sigma)^3 = id (with full zipper propagation)
 *   3. Exact K4 vertex-link verification (4 distinct cell-corners per foam vertex)
 *   4. Connectivity across all N cells
 *   5. Exact dual first Betti number b1 = (F - (N - 1)) - rank(d2) over GF(p)
 *      (p = 1000000007, verified exactly over Z in Python on every returned witness!)
 *
 * Orbit symmetry breaking:
 *   - For unused cells of each polyhedron type, only 1 representative dart per
 *     orientation-preserving automorphism orbit is branched on, and only the
 *     lowest-index unused cell of each type is eligible.
 *   - For n13 >= 2 (cells 0, 1 = Z13_iso_0), cell 0's unique quad (face 0) is
 *     anchored to cell 1's unique quad across all 4 rotations (100% exhaustive up
 *     to labeling of cells).
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define MAX_N    40
#define MAX_HF   640
#define MAX_D    3200
#define MAX_DEG  6
#define MAX_TYPES 3
#define MAX_ORBS 40
#define MOD_P    1000000007LL

typedef struct {
    int n_faces;
    int n_darts;
    int face_deg[16];
    int face_dart_off[16];
    int dart_face[80];
    int dart_idx[80];
    int tau[80];
    int next_d[80];
    int n_orbs_by_deg[8];
    int orbs_by_deg[8][MAX_ORBS];
} PolyProto;

typedef struct {
    int N;
    int n_hf;
    int n_d;
    int cell_type[MAX_N];
    int cell_d_off[MAX_N];
    int cell_hf_off[MAX_N];
    int cell_hf_cnt[MAX_N];

    int hf_cell[MAX_HF];
    int hf_deg[MAX_HF];
    int hf_dart_off[MAX_HF];

    int d_hf[MAX_D];
    int d_idx[MAX_D];
    int d_cell[MAX_D];
    int tau[MAX_D];
    int next_d[MAX_D];
    int d_twin_deg[MAX_D];

    /* Mutable search state */
    int sigma_d[MAX_D];
    int mate_hf[MAX_HF];
    int hf_used_cnt[MAX_N];

    /* Trail for fast O(1) undo */
    int trail_ha[MAX_HF];
    int trail_hb[MAX_HF];
    int trail_top;

    /* Options & accounting */
    int forbid_z12_z12;
    int require_cell_simple;
    int min_b1;
    int max_sols;
    int64_t max_nodes;
    int64_t nodes;
    int64_t n_manifolds_found;
    int64_t n_b1_0;
    int64_t n_b1_1;
    int64_t n_b1_2;
    int64_t n_b1_ge3;

    int adj_cnt[MAX_N][MAX_N];

    /* Solutions buffer (mate_hf arrays + optional sigma_d arrays + b1) */
    int n_sols;
    int *sol_mates;   /* size max_sols * n_hf */
    int *sol_sigma;   /* optional, size max_sols * n_d */
    int *sol_b1;      /* size max_sols */

    const PolyProto *protos;
} ZipperState;

static inline int64_t mod_pow(int64_t a, int64_t e) {
    int64_t r = 1;
    a %= MOD_P;
    if (a < 0) a += MOD_P;
    while (e > 0) {
        if (e & 1) r = (r * a) % MOD_P;
        a = (a * a) % MOD_P;
        e >>= 1;
    }
    return r;
}

static int glue_and_prop(ZipperState *S, int d1, int d2, int *saved_top) {
    *saved_top = S->trail_top;
    int qa[MAX_D * 2], qb[MAX_D * 2];
    int qh = 0, qt = 0;
    qa[qt] = d1; qb[qt] = d2; qt++;

    while (qh < qt) {
        int a = qa[qh], b = qb[qh];
        qh++;
        int sa = S->sigma_d[a];
        if (sa != -1) {
            if (sa != b) return 0;
            continue;
        }
        if (S->sigma_d[b] != -1) return 0;
        int ha = S->d_hf[a], hb = S->d_hf[b];
        if (ha == hb || S->mate_hf[ha] != -1 || S->mate_hf[hb] != -1) return 0;
        int ka = S->hf_deg[ha];
        if (ka != S->hf_deg[hb]) return 0;
        int ca = S->hf_cell[ha], cb = S->hf_cell[hb];
        /* type 0 = Z12 */
        if (S->forbid_z12_z12 && S->cell_type[ca] == 0 && S->cell_type[cb] == 0) return 0;
        if (S->require_cell_simple && (ca == cb || S->adj_cnt[ca][cb] > 0)) return 0;

        int ia = S->d_idx[a], ib = S->d_idx[b];
        int offa = S->hf_dart_off[ha], offb = S->hf_dart_off[hb];
        int xs[MAX_DEG], ys[MAX_DEG];
        for (int t = 0; t < ka; t++) {
            int x = offa + ((ia + t) % ka);
            int jb = (ib - t) % ka;
            if (jb < 0) jb += ka;
            int y = offb + jb;
            if (x == y || S->tau[x] == y) return 0;
            int z1 = S->sigma_d[S->tau[x]];
            if (z1 != -1 && S->d_twin_deg[y] != S->d_twin_deg[z1]) return 0;
            int z2 = S->sigma_d[S->tau[y]];
            if (z2 != -1 && S->d_twin_deg[x] != S->d_twin_deg[z2]) return 0;
            xs[t] = x;
            ys[t] = y;
        }

        /* Commit half-face gluing */
        S->mate_hf[ha] = hb;
        S->mate_hf[hb] = ha;
        S->hf_used_cnt[ca]++;
        S->hf_used_cnt[cb]++;
        if (S->require_cell_simple) {
            S->adj_cnt[ca][cb]++;
            S->adj_cnt[cb][ca]++;
        }
        S->trail_ha[S->trail_top] = ha;
        S->trail_hb[S->trail_top] = hb;
        S->trail_top++;

        for (int t = 0; t < ka; t++) {
            S->sigma_d[xs[t]] = ys[t];
            S->sigma_d[ys[t]] = xs[t];
        }

        /* Enqueue forced 3-cycle closures */
        for (int t = 0; t < ka; t++) {
            int tx = S->tau[xs[t]];
            int ty = S->tau[ys[t]];
            int z1 = S->sigma_d[tx];
            if (z1 != -1) {
                if (qt >= MAX_D * 2) return 0; /* guard against overflow (V4B B4) */
                qa[qt] = ty; qb[qt] = S->tau[z1]; qt++;
            }
            int z2 = S->sigma_d[ty];
            if (z2 != -1) {
                if (qt >= MAX_D * 2) return 0; /* guard against overflow (V4B B4) */
                qa[qt] = tx; qb[qt] = S->tau[z2]; qt++;
            }
        }
    }
    return 1;
}

static void undo_to(ZipperState *S, int saved_top) {
    while (S->trail_top > saved_top) {
        S->trail_top--;
        int ha = S->trail_ha[S->trail_top];
        int hb = S->trail_hb[S->trail_top];
        S->mate_hf[ha] = -1;
        S->mate_hf[hb] = -1;
        int ca = S->hf_cell[ha], cb = S->hf_cell[hb];
        S->hf_used_cnt[ca]--;
        S->hf_used_cnt[cb]--;
        if (S->require_cell_simple) {
            S->adj_cnt[ca][cb]--;
            S->adj_cnt[cb][ca]--;
        }
        int ka = S->hf_deg[ha], offa = S->hf_dart_off[ha];
        for (int t = 0; t < ka; t++) {
            int x = offa + t;
            int y = S->sigma_d[x];
            if (y != -1) S->sigma_d[y] = -1;
            S->sigma_d[x] = -1;
        }
    }
}

/* Verify connected closed 3-manifold with K4 vertex links and compute b1 mod MOD_P */
static int check_manifold_and_b1(ZipperState *S) {
    /* 1. Connectivity across all N cells */
    int vis[MAX_N];
    memset(vis, 0, sizeof(int) * S->N);
    int q[MAX_N], qh = 0, qt = 0;
    vis[0] = 1; q[qt++] = 0;
    while (qh < qt) {
        int c = q[qh++];
        int h0 = S->cell_hf_off[c], hc = S->cell_hf_cnt[c];
        for (int i = 0; i < hc; i++) {
            int c2 = S->hf_cell[S->mate_hf[h0 + i]];
            if (!vis[c2]) { vis[c2] = 1; q[qt++] = c2; }
        }
    }
    if (qt != S->N) return -1;

    /* 2. Exact valence-3 edge verification & assign foam face IDs */
    int n_f = S->n_hf / 2;
    int hf_fid[MAX_HF], hf_ori[MAX_HF];
    int fid = 0;
    for (int h = 0; h < S->n_hf; h++) {
        int hb = S->mate_hf[h];
        if (h < hb) {
            hf_fid[h] = fid;  hf_ori[h] = 1;
            hf_fid[hb] = fid; hf_ori[hb] = -1;
            fid++;
        }
    }
    if (fid != n_f) return -1;

    /* 3. Verify every vertex link is K4 (4 distinct cell-corners around each vertex, V = E/2) */
    /* Map each dart d to its cell-corner ID (3 darts per cell-corner via tau o next_d) */
    int dart_corner[MAX_D];
    for (int d = 0; d < S->n_d; d++) dart_corner[d] = -1;
    int n_corners = 0;
    for (int d = 0; d < S->n_d; d++) {
        if (dart_corner[d] != -1) continue;
        int cur = d;
        for (int s = 0; s < 3; s++) {
            dart_corner[cur] = n_corners;
            cur = S->tau[S->next_d[cur]];
        }
        if (cur != d) return -1;
        n_corners++;
    }
    /* Two cell-corners are identified at a foam vertex whenever dart d (leaving corner)
       is glued to sigma[d] (entering corner -> next_d[sigma[d]] leaves the glued corner!).
       In a valid K4 vertex link, each connected component of cell-corners has size EXACTLY 4! */
    int vis_c[MAX_D];
    memset(vis_c, 0, sizeof(int) * n_corners);
    int c_darts[MAX_D][3], c_dcnt[MAX_D];
    memset(c_dcnt, 0, sizeof(int) * n_corners);
    for (int d = 0; d < S->n_d; d++) {
        int cid = dart_corner[d];
        c_darts[cid][c_dcnt[cid]++] = d;
    }
    int n_verts = 0;
    int cq[16];
    for (int cid = 0; cid < n_corners; cid++) {
        if (vis_c[cid]) continue;
        int ch = 0, ct = 0;
        vis_c[cid] = 1; cq[ct++] = cid;
        int cells_here[8];
        while (ch < ct) {
            int cur_c = cq[ch++];
            if (ct > 4) return -1;
            cells_here[ch - 1] = S->d_cell[c_darts[cur_c][0]];
            for (int k = 0; k < 3; k++) {
                int d = c_darts[cur_c][k];
                /* dart_corner[d] = head(d); sigma[d] is opposite on glued face (tail = head(d));
                   tau[sigma[d]] points back into head(d) on the adjacent cell! */
                int d_other = S->tau[S->sigma_d[d]];
                int nc = dart_corner[d_other];
                if (nc == cur_c) return -1; /* self-pinch at vertex! */
                if (!vis_c[nc]) {
                    if (ct >= 8) return -1;
                    vis_c[nc] = 1;
                    cq[ct++] = nc;
                }
            }
        }
        if (ct != 4) return -1;
        n_verts++;
    }

    /* 4. Build dual d2 matrix (E rows x F cols) and compute exact rank mod MOD_P! */
    int seen_d[MAX_D];
    memset(seen_d, 0, sizeof(int) * S->n_d);
    int n_edges = 0;

    /* Sparse Gaussian elimination mod MOD_P: basis[col] stores normalized row with pivot at col */
    int64_t *basis = (int64_t *)calloc((size_t)n_f * (size_t)n_f, sizeof(int64_t));
    int *has_piv = (int *)calloc((size_t)n_f, sizeof(int));
    int64_t *row = (int64_t *)malloc((size_t)n_f * sizeof(int64_t));
    int rank = 0;

    for (int d0 = 0; d0 < S->n_d; d0++) {
        if (seen_d[d0]) continue;
        memset(row, 0, (size_t)n_f * sizeof(int64_t));
        int cur = d0;
        for (int s = 0; s < 3; s++) {
            seen_d[cur] = 1;
            seen_d[S->tau[cur]] = 1;
            int h = S->d_hf[cur];
            int f = hf_fid[h];
            int o = hf_ori[h];
            row[f] = (row[f] + o + MOD_P) % MOD_P;
            cur = S->tau[S->sigma_d[cur]];
        }
        if (cur != d0) { free(basis); free(has_piv); free(row); return -1; }
        n_edges++;
        /* Reduce row against basis */
        for (int c = 0; c < n_f; c++) {
            int64_t v = row[c];
            if (v == 0) continue;
            if (has_piv[c]) {
                int64_t *brow = basis + (size_t)c * n_f;
                for (int j = c; j < n_f; j++) {
                    if (brow[j]) {
                        row[j] = (row[j] - (v * brow[j]) % MOD_P + MOD_P) % MOD_P;
                    }
                }
            } else {
                int64_t inv = mod_pow(v, MOD_P - 2);
                int64_t *brow = basis + (size_t)c * n_f;
                for (int j = c; j < n_f; j++) {
                    brow[j] = (row[j] * inv) % MOD_P;
                }
                has_piv[c] = 1;
                rank++;
                break;
            }
        }
    }
    free(basis);
    free(has_piv);
    free(row);

    if (n_verts * 2 != n_edges) return -1;
    int b1 = (n_f - (S->N - 1)) - rank;
    return b1;
}

static int collect_cands(ZipperState *S, int h, const int first_unused[MAX_TYPES], int *out_d2) {
    int k = S->hf_deg[h];
    int offa = S->hf_dart_off[h];
    int req_twin[MAX_DEG];
    for (int t = 0; t < k; t++) {
        int z = S->sigma_d[S->tau[offa + t]];
        req_twin[t] = (z != -1) ? S->d_twin_deg[z] : 0;
    }
    int ca = S->hf_cell[h];
    int cta = S->cell_type[ca];
    int cnt = 0;

    /* 1. Unused cells: ONLY first unused of each type (skipping source cell ca if unanchored, V4B B4), ONLY orbit reps */
    for (int tp = 0; tp < MAX_TYPES; tp++) {
        int c2 = first_unused[tp];
        if (c2 == ca && S->hf_used_cnt[ca] == 0) {
            /* Find second unused cell of same type so unanchored same-type pairings are not missed */
            c2 = -1;
            for (int cc = ca + 1; cc < S->N; cc++) {
                if (S->hf_used_cnt[cc] == 0 && S->cell_type[cc] == tp) { c2 = cc; break; }
            }
        }
        if (c2 == -1) continue;
        if (S->forbid_z12_z12 && cta == 0 && tp == 0) continue;
        if (S->require_cell_simple && ca == c2) continue;
        const PolyProto *pr = &S->protos[tp];
        int n_orb = pr->n_orbs_by_deg[k];
        int doff = S->cell_d_off[c2];
        for (int o = 0; o < n_orb; o++) {
            int d2 = doff + pr->orbs_by_deg[k][o];
            int h2 = S->d_hf[d2];
            int r = S->d_idx[d2];
            int offb = S->hf_dart_off[h2];
            int ok = 1;
            for (int t = 0; t < k; t++) {
                int rt = req_twin[t];
                if (rt) {
                    int jb = (r - t) % k;
                    if (jb < 0) jb += k;
                    if (S->d_twin_deg[offb + jb] != rt) { ok = 0; break; }
                }
            }
            if (ok) out_d2[cnt++] = d2;
        }
    }

    /* 2. Already-used cells (AND source cell ca itself if unanchored root & !require_cell_simple):
       all unglued half-faces of degree k */
    for (int c2 = 0; c2 < S->N; c2++) {
        if (S->hf_used_cnt[c2] == 0 && !(c2 == ca && !S->require_cell_simple)) continue;
        if (S->forbid_z12_z12 && cta == 0 && S->cell_type[c2] == 0) continue;
        if (S->require_cell_simple && (ca == c2 || S->adj_cnt[ca][c2] > 0)) continue;
        int h0 = S->cell_hf_off[c2], hc = S->cell_hf_cnt[c2];
        for (int i = 0; i < hc; i++) {
            int h2 = h0 + i;
            if (h2 == h || S->mate_hf[h2] != -1 || S->hf_deg[h2] != k) continue;
            int offb = S->hf_dart_off[h2];
            for (int r = 0; r < k; r++) {
                int ok = 1;
                for (int t = 0; t < k; t++) {
                    int rt = req_twin[t];
                    if (rt) {
                        int jb = (r - t) % k;
                        if (jb < 0) jb += k;
                        if (S->d_twin_deg[offb + jb] != rt) { ok = 0; break; }
                    }
                }
                if (ok) out_d2[cnt++] = offb + r;
            }
        }
    }
    return cnt;
}

static void dfs(ZipperState *S) {
    if (S->n_sols >= S->max_sols || S->nodes >= S->max_nodes) return;
    S->nodes++;

    int first_unused[MAX_TYPES] = {-1, -1, -1};
    for (int c = 0; c < S->N; c++) {
        if (S->hf_used_cnt[c] == 0) {
            int tp = S->cell_type[c];
            if (first_unused[tp] == -1) first_unused[tp] = c;
        }
    }

    int best_h = -1;
    int best_cnt = 1000000;
    int best_cands[MAX_D];
    int tmp_cands[MAX_D];
    int any_unglued = 0;

    for (int h = 0; h < S->n_hf; h++) {
        if (S->mate_hf[h] != -1) continue;
        any_unglued = 1;
        if (S->hf_used_cnt[S->hf_cell[h]] == 0) continue;
        int cnt = collect_cands(S, h, first_unused, tmp_cands);
        if (cnt == 0) return; /* Dead-end prune! */
        if (cnt < best_cnt) {
            best_cnt = cnt;
            best_h = h;
            memcpy(best_cands, tmp_cands, (size_t)cnt * sizeof(int));
            if (cnt == 1) break;
        }
    }

    if (!any_unglued) {
        int b1 = check_manifold_and_b1(S);
        if (b1 >= 0) {
            S->n_manifolds_found++;
            if (b1 == 0) S->n_b1_0++;
            else if (b1 == 1) S->n_b1_1++;
            else if (b1 == 2) S->n_b1_2++;
            else S->n_b1_ge3++;
            if (b1 >= S->min_b1 && S->n_sols < S->max_sols) {
                memcpy(S->sol_mates + (size_t)S->n_sols * S->n_hf, S->mate_hf, (size_t)S->n_hf * sizeof(int));
                if (S->sol_sigma) {
                    memcpy(S->sol_sigma + (size_t)S->n_sols * S->n_d, S->sigma_d, (size_t)S->n_d * sizeof(int));
                }
                S->sol_b1[S->n_sols] = b1;
                S->n_sols++;
            }
        }
        return;
    }

    if (best_h == -1) {
        /* If touched cells closed a disconnected component early before using all N cells, PRUNE! */
        int any_used = 0;
        for (int c = 0; c < S->N; c++) if (S->hf_used_cnt[c] > 0) { any_used = 1; break; }
        if (any_used) return; /* Disconnected component -> cannot be connected N-cell manifold! */
        for (int h = 0; h < S->n_hf; h++) {
            if (S->mate_hf[h] == -1) {
                best_h = h;
                best_cnt = collect_cands(S, h, first_unused, best_cands);
                break;
            }
        }
    }

    int d1 = S->hf_dart_off[best_h];
    for (int i = 0; i < best_cnt; i++) {
        int saved_top = 0;
        if (glue_and_prop(S, d1, best_cands[i], &saved_top)) {
            dfs(S);
        }
        undo_to(S, saved_top);
        if (S->n_sols >= S->max_sols || S->nodes >= S->max_nodes) return;
    }
}

/* External ctypes entry point (v2: full sigma export + explicit capacity guards) */
int run_zipper_search_v2(
    const PolyProto *protos,
    int N,
    const int *cell_types,
    int forbid_z12_z12,
    int require_cell_simple,
    int min_b1,
    int max_sols,
    int64_t max_nodes,
    int *out_sol_mates,
    int *out_sol_sigma,
    int *out_sol_b1,
    int64_t *out_stats /* [nodes, n_manifolds, b1_0, b1_1, b1_2, b1_ge3, n_sols, n_hf] */
) {
    if (N <= 0 || N > MAX_N) return -2;
    ZipperState *S = (ZipperState *)calloc(1, sizeof(ZipperState));
    if (!S) return -1;
    S->protos = protos;
    S->N = N;
    S->forbid_z12_z12 = forbid_z12_z12;
    S->require_cell_simple = require_cell_simple;
    S->min_b1 = min_b1;
    S->max_sols = max_sols;
    S->max_nodes = max_nodes;
    S->sol_mates = out_sol_mates;
    S->sol_sigma = out_sol_sigma;
    S->sol_b1 = out_sol_b1;

    int hf_off = 0, d_off = 0;
    for (int c = 0; c < N; c++) {
        int tp = cell_types[c];
        if (tp < 0 || tp >= MAX_TYPES) { free(S); return -2; }
        if (hf_off + protos[tp].n_faces > MAX_HF || d_off + protos[tp].n_darts > MAX_D) {
            free(S); return -2;
        }
        S->cell_type[c] = tp;
        S->cell_hf_off[c] = hf_off;
        S->cell_hf_cnt[c] = protos[tp].n_faces;
        S->cell_d_off[c] = d_off;
        for (int f = 0; f < protos[tp].n_faces; f++) {
            S->hf_cell[hf_off + f] = c;
            S->hf_deg[hf_off + f] = protos[tp].face_deg[f];
            S->hf_dart_off[hf_off + f] = d_off + protos[tp].face_dart_off[f];
        }
        for (int d = 0; d < protos[tp].n_darts; d++) {
            S->d_hf[d_off + d] = hf_off + protos[tp].dart_face[d];
            S->d_idx[d_off + d] = protos[tp].dart_idx[d];
            S->d_cell[d_off + d] = c;
            S->tau[d_off + d] = d_off + protos[tp].tau[d];
            S->next_d[d_off + d] = d_off + protos[tp].next_d[d];
        }
        hf_off += protos[tp].n_faces;
        d_off += protos[tp].n_darts;
    }
    S->n_hf = hf_off;
    S->n_d = d_off;
    for (int d = 0; d < S->n_d; d++) {
        S->d_twin_deg[d] = S->hf_deg[S->d_hf[S->tau[d]]];
        S->sigma_d[d] = -1;
    }
    for (int h = 0; h < S->n_hf; h++) S->mate_hf[h] = -1;

    /* Symmetry anchor:
     * If cell 0 is Z13_iso_0 (type 1) and cell 1 is Z13_iso_0 (type 1):
     * Cell 0's unique quad (face 0) MUST glue to some Z13_iso_0's unique quad (WLOG cell 1, face 0!).
     * Test all 4 rotations (note: 0-deg immediately prunes in 1 step!). */
    if (N >= 2 && cell_types[0] == 1 && cell_types[1] == 1) {
        int q0 = S->hf_dart_off[S->cell_hf_off[0]];
        int q1_off = S->hf_dart_off[S->cell_hf_off[1]];
        for (int r = 0; r < 4; r++) {
            int saved = 0;
            if (glue_and_prop(S, q0, q1_off + r, &saved)) {
                dfs(S);
            }
            undo_to(S, saved);
            if (S->n_sols >= S->max_sols || S->nodes >= S->max_nodes) break;
        }
    } else {
        dfs(S);
    }

    out_stats[0] = S->nodes;
    out_stats[1] = S->n_manifolds_found;
    out_stats[2] = S->n_b1_0;
    out_stats[3] = S->n_b1_1;
    out_stats[4] = S->n_b1_2;
    out_stats[5] = S->n_b1_ge3;
    out_stats[6] = S->n_sols;
    out_stats[7] = S->n_hf;
    int res = S->n_sols;
    free(S);
    return res;
}

/* Backward-compatible v1 wrapper */
int run_zipper_search(
    const PolyProto *protos,
    int N,
    const int *cell_types,
    int forbid_z12_z12,
    int require_cell_simple,
    int min_b1,
    int max_sols,
    int64_t max_nodes,
    int *out_sol_mates,
    int *out_sol_b1,
    int64_t *out_stats
) {
    return run_zipper_search_v2(
        protos, N, cell_types, forbid_z12_z12, require_cell_simple,
        min_b1, max_sols, max_nodes, out_sol_mates, NULL, out_sol_b1, out_stats
    );
}
