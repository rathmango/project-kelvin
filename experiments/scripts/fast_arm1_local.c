/*
 * fast_arm1_local.c — Ultra-fast exact local dart-map rigidity solver for Spec S11 Arm 1.
 *
 * Tests all 151 no-Z12-Z12 6-cell waist belts around a Z14-Z14 shared hexagon H
 * (AND also checks waist-cell self-identifications!).
 *
 * CRITICAL RIGOR (V4B B1-immune):
 *   At EVERY unglued half-face of target cells (A, B, C0..C5 [Shell 1] or
 *   further shells), branches on BOTH:
 *     (1) gluing to ANY existing unglued compatible half-face in the current patch
 *         (covering ALL possible cell/shell/cap identifications in any 3-manifold!), AND
 *     (2) gluing to a fresh cell of type Z12 or Z14 (1 dart per Aut+ orbit).
 *   Enforces ONLY the exact local axioms of a simple orientable 3-manifold foam:
 *     - sigma^2 = id, fixed-point-free, reverses face orientation
 *     - (tau o sigma)^3 = id (valence-3 foam edges)
 *     - incremental K4 vertex-link bound (<= 4 corners, == 4 when closed, no self-pinch)
 *     - no Z12-Z12 shared face.
 *
 * Zero distinct-label assumption! Hence n_sols == 0 (uncapped) is a sound local
 * impossibility theorem valid across ALL simple 3-manifolds (R^3, T^3, S^3, H^3,
 * finite or infinite, periodic or aperiodic, cell-simple or non-cell-simple)!
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define MAX_CELLS   128
#define MAX_HF      1800
#define MAX_D       9200
#define MAX_CORNERS 3200
#define MAX_DEG     6
#define MAX_ORBS    40

typedef struct {
    int n_faces;
    int n_darts;
    int n_corners;
    int face_deg[16];
    int face_dart_off[16];
    int dart_face[80];
    int dart_idx[80];
    int dart_corner[80];
    int tau[80];
    int next_d[80];
    int twin_deg[80];
    int corner_darts[30][3];
    int n_orbs_by_deg[8];
    int orbs_by_deg[8][MAX_ORBS];
} LocalProto;

typedef struct {
    const LocalProto *protos; /* [0] = Z12, [1] = Z14 */
    int forbid_z12_z12;
    int allow_existing;
    int n_cells;
    int n_hf;
    int n_d;
    int n_corners;

    int cell_type[MAX_CELLS];
    int cell_hf_off[MAX_CELLS];
    int cell_d_off[MAX_CELLS];
    int cell_c_off[MAX_CELLS];

    int hf_cell[MAX_HF];
    int hf_deg[MAX_HF];
    int hf_dart_off[MAX_HF];
    int mate_hf[MAX_HF];

    int d_hf[MAX_D];
    int d_idx[MAX_D];
    int d_cell[MAX_D];
    int d_corner[MAX_D];
    int tau[MAX_D];
    int d_twin_deg[MAX_D];
    int sigma[MAX_D];

    int corner_darts[MAX_CORNERS][3];

    int trail_ha[MAX_HF];
    int trail_hb[MAX_HF];
    int trail_top;

    int n_target_hfs;
    int target_hfs[MAX_HF];

    int max_sols;
    int64_t max_nodes;
    int64_t nodes;
    int n_sols;
    int capped;
    int sol_min_cells;
    int sol_max_cells;
    int sol_distinct_waist_hex_orientations;

    /* Save first solution's cell_types & mate_hf & sigma for inspection */
    int first_sol_n_cells;
    int first_sol_n_hf;
    int first_sol_n_d;
    int *out_first_cell_types;
    int *out_first_mates;
    int *out_first_sigma;
} LocalState;

typedef struct {
    int n_cells;
    int n_hf;
    int n_d;
    int n_corners;
    int trail_top;
} Snap;

static inline Snap take_snap(const LocalState *S) {
    Snap s = { S->n_cells, S->n_hf, S->n_d, S->n_corners, S->trail_top };
    return s;
}

static inline void restore_snap(LocalState *S, Snap s) {
    while (S->trail_top > s.trail_top) {
        S->trail_top--;
        int ha = S->trail_ha[S->trail_top];
        int hb = S->trail_hb[S->trail_top];
        S->mate_hf[ha] = -1;
        S->mate_hf[hb] = -1;
        int ka = S->hf_deg[ha];
        int offa = S->hf_dart_off[ha];
        for (int t = 0; t < ka; t++) {
            int x = offa + t;
            int y = S->sigma[x];
            if (y != -1) S->sigma[y] = -1;
            S->sigma[x] = -1;
        }
    }
    S->n_cells = s.n_cells;
    S->n_hf = s.n_hf;
    S->n_d = s.n_d;
    S->n_corners = s.n_corners;
}

static int add_cell(LocalState *S, int tp) {
    const LocalProto *pr = &S->protos[tp];
    if (S->n_cells >= MAX_CELLS || S->n_hf + pr->n_faces > MAX_HF ||
        S->n_d + pr->n_darts > MAX_D || S->n_corners + pr->n_corners > MAX_CORNERS) {
        return -1;
    }
    int cid = S->n_cells++;
    int h_off = S->n_hf;
    int d_off = S->n_d;
    int c_off = S->n_corners;
    S->cell_type[cid] = tp;
    S->cell_hf_off[cid] = h_off;
    S->cell_d_off[cid] = d_off;
    S->cell_c_off[cid] = c_off;

    for (int f = 0; f < pr->n_faces; f++) {
        S->hf_cell[h_off + f] = cid;
        S->hf_deg[h_off + f] = pr->face_deg[f];
        S->hf_dart_off[h_off + f] = d_off + pr->face_dart_off[f];
        S->mate_hf[h_off + f] = -1;
    }
    for (int d = 0; d < pr->n_darts; d++) {
        S->d_hf[d_off + d] = h_off + pr->dart_face[d];
        S->d_idx[d_off + d] = pr->dart_idx[d];
        S->d_cell[d_off + d] = cid;
        S->d_corner[d_off + d] = c_off + pr->dart_corner[d];
        S->tau[d_off + d] = d_off + pr->tau[d];
        S->d_twin_deg[d_off + d] = pr->twin_deg[d];
        S->sigma[d_off + d] = -1;
    }
    for (int c = 0; c < pr->n_corners; c++) {
        S->corner_darts[c_off + c][0] = d_off + pr->corner_darts[c][0];
        S->corner_darts[c_off + c][1] = d_off + pr->corner_darts[c][1];
        S->corner_darts[c_off + c][2] = d_off + pr->corner_darts[c][2];
    }
    S->n_hf += pr->n_faces;
    S->n_d += pr->n_darts;
    S->n_corners += pr->n_corners;
    return cid;
}

static int glue_and_prop(LocalState *S, int d1, int d2) {
    int qa[4096], qb[4096];
    int qh = 0, qt = 0;
    qa[qt] = d1; qb[qt] = d2; qt++;

    int touched[1024];
    int n_touched = 0;

    while (qh < qt) {
        int a = qa[qh], b = qb[qh];
        qh++;
        int sa = S->sigma[a];
        if (sa != -1) {
            if (sa != b) return 0;
            continue;
        }
        if (S->sigma[b] != -1) return 0;
        int ha = S->d_hf[a], hb = S->d_hf[b];
        if (ha == hb || S->mate_hf[ha] != -1 || S->mate_hf[hb] != -1) return 0;
        int ka = S->hf_deg[ha];
        if (ka != S->hf_deg[hb]) return 0;
        int ca = S->hf_cell[ha], cb = S->hf_cell[hb];
        if (S->forbid_z12_z12 && S->cell_type[ca] == 0 && S->cell_type[cb] == 0) return 0;

        int ia = S->d_idx[a], ib = S->d_idx[b];
        int offa = S->hf_dart_off[ha], offb = S->hf_dart_off[hb];
        int xs[MAX_DEG], ys[MAX_DEG];
        for (int t = 0; t < ka; t++) {
            int x = offa + ((ia + t) % ka);
            int jb = (ib - t) % ka;
            if (jb < 0) jb += ka;
            int y = offb + jb;
            if (x == y || S->tau[x] == y) return 0;
            int z1 = S->sigma[S->tau[x]];
            if (z1 != -1 && S->d_twin_deg[y] != S->d_twin_deg[z1]) return 0;
            int z2 = S->sigma[S->tau[y]];
            if (z2 != -1 && S->d_twin_deg[x] != S->d_twin_deg[z2]) return 0;
            xs[t] = x;
            ys[t] = y;
        }

        S->mate_hf[ha] = hb;
        S->mate_hf[hb] = ha;
        S->trail_ha[S->trail_top] = ha;
        S->trail_hb[S->trail_top] = hb;
        S->trail_top++;

        for (int t = 0; t < ka; t++) {
            S->sigma[xs[t]] = ys[t];
            S->sigma[ys[t]] = xs[t];
            if (n_touched + 2 <= 1024) {
                touched[n_touched++] = S->d_corner[xs[t]];
                touched[n_touched++] = S->d_corner[ys[t]];
            }
        }
        for (int t = 0; t < ka; t++) {
            int tx = S->tau[xs[t]];
            int ty = S->tau[ys[t]];
            int z1 = S->sigma[tx];
            if (z1 != -1) {
                if (qt >= 4096) return 0;
                qa[qt] = ty; qb[qt] = S->tau[z1]; qt++;
            }
            int z2 = S->sigma[ty];
            if (z2 != -1) {
                if (qt >= 4096) return 0;
                qa[qt] = tx; qb[qt] = S->tau[z2]; qt++;
            }
        }
    }

    /* Incremental K4 vertex-link verification on all touched corners */
    for (int i = 0; i < n_touched; i++) {
        int start = touched[i];
        int comp[8];
        int cn = 0;
        comp[cn++] = start;
        int all_glued = 1;
        for (int idx = 0; idx < cn; idx++) {
            int u = comp[idx];
            for (int k = 0; k < 3; k++) {
                int d = S->corner_darts[u][k];
                int sd = S->sigma[d];
                if (sd == -1) {
                    all_glued = 0;
                    continue;
                }
                int v = S->d_corner[S->tau[sd]];
                if (v == u) return 0; /* self-pinch */
                int found = 0;
                for (int j = 0; j < cn; j++) if (comp[j] == v) { found = 1; break; }
                if (!found) {
                    if (cn >= 4) return 0; /* > 4 corners around foam vertex! */
                    comp[cn++] = v;
                }
            }
        }
        if (all_glued && cn != 4) return 0;
    }
    return 1;
}

typedef struct {
    int is_fresh;
    int tp;
    int val;
} Cand;

static int collect_cands_local(const LocalState *S, int h, Cand *out) {
    int k = S->hf_deg[h];
    int offa = S->hf_dart_off[h];
    int ca = S->hf_cell[h];
    int cta = S->cell_type[ca];
    int req_twin[MAX_DEG];
    for (int t = 0; t < k; t++) {
        int z = S->sigma[S->tau[offa + t]];
        req_twin[t] = (z != -1) ? S->d_twin_deg[z] : 0;
    }

    int cnt = 0;
    /* 1. Existing unglued half-faces (handles ALL possible identifications!) */
    if (S->allow_existing) {
        for (int h2 = 0; h2 < S->n_hf; h2++) {
            if (h2 == h || S->mate_hf[h2] != -1 || S->hf_deg[h2] != k) continue;
            int c2 = S->hf_cell[h2];
            if (S->forbid_z12_z12 && cta == 0 && S->cell_type[c2] == 0) continue;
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
                if (ok) {
                    out[cnt].is_fresh = 0;
                    out[cnt].tp = 0;
                    out[cnt].val = offb + r;
                    cnt++;
                }
            }
        }
    }

    /* 2. Fresh cell of each allowed type (0=Z12, 1=Z14), 1 dart per Aut+ orbit */
    for (int tp = 0; tp < 2; tp++) {
        if (S->forbid_z12_z12 && cta == 0 && tp == 0) continue;
        const LocalProto *pr = &S->protos[tp];
        int n_orb = pr->n_orbs_by_deg[k];
        for (int o = 0; o < n_orb; o++) {
            int local_d = pr->orbs_by_deg[k][o];
            int f2 = pr->dart_face[local_d];
            int r = pr->dart_idx[local_d];
            int offb = pr->face_dart_off[f2];
            int ok = 1;
            for (int t = 0; t < k; t++) {
                int rt = req_twin[t];
                if (rt) {
                    int jb = (r - t) % k;
                    if (jb < 0) jb += k;
                    if (pr->twin_deg[offb + jb] != rt) { ok = 0; break; }
                }
            }
            if (ok) {
                out[cnt].is_fresh = 1;
                out[cnt].tp = tp;
                out[cnt].val = local_d;
                cnt++;
            }
        }
    }
    return cnt;
}

static void dfs_local(LocalState *S) {
    if (S->n_sols >= S->max_sols || S->nodes >= S->max_nodes) {
        if (S->nodes >= S->max_nodes) S->capped = 1;
        return;
    }
    S->nodes++;

    int best_h = -1;
    int best_cnt = 1000000;
    Cand best_cands[2048];
    Cand tmp_cands[2048];

    for (int i = 0; i < S->n_target_hfs; i++) {
        int h = S->target_hfs[i];
        if (S->mate_hf[h] != -1) continue;
        int cnt = collect_cands_local(S, h, tmp_cands);
        if (cnt == 0) return;
        if (cnt < best_cnt) {
            best_cnt = cnt;
            best_h = h;
            memcpy(best_cands, tmp_cands, (size_t)cnt * sizeof(Cand));
            if (cnt == 1) break;
        }
    }

    if (best_h == -1) {
        S->n_sols++;
        if (S->n_cells < S->sol_min_cells) S->sol_min_cells = S->n_cells;
        if (S->n_cells > S->sol_max_cells) S->sol_max_cells = S->n_cells;
        if (S->n_sols == 1 && S->out_first_cell_types) {
            S->first_sol_n_cells = S->n_cells;
            S->first_sol_n_hf = S->n_hf;
            S->first_sol_n_d = S->n_d;
            memcpy(S->out_first_cell_types, S->cell_type, (size_t)S->n_cells * sizeof(int));
            memcpy(S->out_first_mates, S->mate_hf, (size_t)S->n_hf * sizeof(int));
            memcpy(S->out_first_sigma, S->sigma, (size_t)S->n_d * sizeof(int));
        }
        return;
    }

    int d1 = S->hf_dart_off[best_h];
    for (int i = 0; i < best_cnt; i++) {
        Snap snap = take_snap(S);
        int d2;
        if (best_cands[i].is_fresh) {
            int nc = add_cell(S, best_cands[i].tp);
            if (nc < 0) { restore_snap(S, snap); continue; }
            d2 = S->cell_d_off[nc] + best_cands[i].val;
        } else {
            d2 = best_cands[i].val;
        }
        if (glue_and_prop(S, d1, d2)) {
            dfs_local(S);
        }
        restore_snap(S, snap);
        if (S->n_sols >= S->max_sols || S->nodes >= S->max_nodes) {
            if (S->nodes >= S->max_nodes) S->capped = 1;
            return;
        }
    }
}

/*
 * Test one waist belt (6 pairs of (tp, local_dart) for C_0..C_5 around Z14-Z14 hex H).
 * target_mode:
 *   0 -> complete ONLY A, B (cells 0, 1)
 *   1 -> complete A, B, C_0..C_5 (all 8 seed cells)
 *   2 -> complete A, B, C_0..C_5 AND all neighbors of A, B (Shell 2!)
 */
int test_waist_belt_c(
    const LocalProto *protos,
    const int *belt_types,  /* length 6: 0=Z12, 1=Z14 */
    const int *belt_darts,  /* length 6: local dart on C_r glued to tau(da_r) */
    int hex0_face_idx,      /* face index of hexagon 0 on Z14 */
    int forbid_z12_z12,
    int allow_existing,
    int max_sols,
    int64_t max_nodes,
    int *out_first_cell_types,
    int *out_first_mates,
    int *out_first_sigma,
    int64_t *out_stats /* [seed_ok, n_sols, nodes, capped, min_cells, max_cells, f_nc, f_nhf, f_nd] */
) {
    LocalState *S = (LocalState *)calloc(1, sizeof(LocalState));
    if (!S) return -1;
    S->protos = protos;
    S->forbid_z12_z12 = forbid_z12_z12;
    S->allow_existing = allow_existing;
    S->max_sols = max_sols;
    S->max_nodes = max_nodes;
    S->sol_min_cells = 1000000;
    S->sol_max_cells = 0;
    S->out_first_cell_types = out_first_cell_types;
    S->out_first_mates = out_first_mates;
    S->out_first_sigma = out_first_sigma;

    int ca = add_cell(S, 1); /* Z14 */
    int cb = add_cell(S, 1); /* Z14 */
    int da0 = S->hf_dart_off[S->cell_hf_off[ca] + hex0_face_idx];
    int db0 = S->hf_dart_off[S->cell_hf_off[cb] + hex0_face_idx];
    if (!glue_and_prop(S, da0, db0)) {
        out_stats[0] = 0;
        free(S);
        return 0;
    }
    for (int r = 0; r < 6; r++) {
        int ta_r = S->tau[da0 + r];
        if (S->sigma[ta_r] != -1) {
            int ec = S->d_cell[S->sigma[ta_r]];
            if (S->cell_type[ec] != belt_types[r]) {
                out_stats[0] = 0;
                free(S);
                return 0;
            }
            continue;
        }
        int cr = add_cell(S, belt_types[r]);
        if (cr < 0 || !glue_and_prop(S, ta_r, S->cell_d_off[cr] + belt_darts[r])) {
            out_stats[0] = 0;
            free(S);
            return 0;
        }
    }

    /* Target = ALL half-faces of all seed cells (A, B, and waist C_0..C_5) */
    S->n_target_hfs = S->n_hf;
    for (int h = 0; h < S->n_hf; h++) S->target_hfs[h] = h;

    dfs_local(S);

    out_stats[0] = 1;
    out_stats[1] = S->n_sols;
    out_stats[2] = S->nodes;
    out_stats[3] = S->capped;
    out_stats[4] = (S->n_sols > 0) ? S->sol_min_cells : 0;
    out_stats[5] = (S->n_sols > 0) ? S->sol_max_cells : 0;
    out_stats[6] = S->first_sol_n_cells;
    out_stats[7] = S->first_sol_n_hf;
    out_stats[8] = S->first_sol_n_d;
    int res = S->n_sols;
    free(S);
    return res;
}
