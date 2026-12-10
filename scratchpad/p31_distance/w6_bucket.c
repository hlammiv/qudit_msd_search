/* Exact weight-6 circuit search for a q-ary parity-check matrix H (R x n) over F_p, p <= 31, R <= 15.
 *
 * A weight-6 codeword of ker(H) with every 5-subset of its support independent is a "circuit" T,
 * |T| = 6, rank H[:,T] = 5.  For any split T = A u B (|A| = |B| = 3) the spans <A>, <B> meet in a
 * line <v>, v = sum_A e_i h_i = -sum_B e_j h_j with all e nonzero.  We enumerate every such v for
 * every triple and look for two triples producing the same projective point.
 *
 * Bucketing (exact, no memory blow-up): pi = first 3 coordinates.  For each projective point beta of
 * P^2 (p^2+p+1 buckets) let W_beta = { v : pi(v) in <beta> } (codim 2).  Every v != 0 lies in at
 * least one W_beta (beta = [pi v], or all of them when pi v = 0), so a circuit's line <v> is found
 * inside some bucket by both of its triples.  For a triple, <A> n W_beta is solved via the cross
 * product of the two linear forms vanishing on beta; when that system degenerates (rank <= 1) every
 * projective point of the (2- or 3-dim) intersection is emitted.  Only v with all three triple
 * coefficients nonzero are stored.  The key is the canonical normalized coordinate vector of v in
 * W_beta (s = beta-coefficient, then coordinates 3..R-1), packed exactly (5 bits/coord) -> no hash
 * collisions: equal keys <=> equal projective points.
 *
 * Keys are radix-sorted; duplicates are re-generated with their triples and printed as
 *   HIT bucket a b c ea eb ec key
 * (0-indexed columns).  Collisions between triples sharing points correspond to dependencies of
 * weight <= 5 and are reported too (they must not occur when d >= 6).
 *
 * usage: w6_bucket MATRIX.txt B0 B1 K OUT.log      (buckets [B0,B1), K memory passes)
 * Resumable: buckets already logged as "DONE b ..." in OUT.log are skipped.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static int p, R, n;
static uint8_t H[16][2048];
static int inv[64];
static uint8_t hv[2048][16];   /* per-bucket gathered coords: [0] = beta_j0 coord, [1..R-3] = coords 3..R-1 */
static int U[2048], Wf[2048];

static uint64_t *keys, *tmp; static size_t cap, nk;
static int K, pass;
static uint64_t *dups; static size_t ndups;
static FILE *out; static int cur_bucket;

static inline uint64_t mix(uint64_t k) { k ^= k >> 31; k *= 0x9E3779B97F4A7C15ULL; return k >> 40; }

/* compute key of v = ea h_a + eb h_b + ec h_c (in W_beta); return 0 if v == 0 */
static inline uint64_t keyof(int a, int b, int c, int ea, int eb, int ec) {
    int m = R - 2; int v[16];
    for (int t = 0; t < m; t++) v[t] = (ea * hv[a][t] + eb * hv[b][t] + ec * hv[c][t]) % p;
    uint64_t key = 0; int s = v[0];
    if (s) {
        int si = inv[s];
        for (int t = 1; t < m; t++) key = (key << 5) | (uint64_t)((v[t] * si) % p);
    } else {
        int f = 0; for (int t = 1; t < m; t++) if (v[t]) { f = t; break; }
        if (!f) return 0;
        int si = inv[v[f]];
        for (int t = 1; t < m; t++) key = (key << 5) | (uint64_t)((v[t] * si) % p);
        key |= 1ULL << 62;
    }
    return key | (1ULL << 63);   /* never 0 */
}

static int cmpu(const void *x, const void *y) { uint64_t a = *(const uint64_t *)x, b = *(const uint64_t *)y; return a < b ? -1 : a > b; }

static void emit(int a, int b, int c, int ea, int eb, int ec, int mode) {
    if (!ea || !eb || !ec) return;
    uint64_t key = keyof(a, b, c, ea, eb, ec); if (!key) return;
    if (mode == 0) {
        if (K > 1 && (int)(mix(key) % K) != pass) return;
        if (nk == cap) { cap = cap * 3 / 2; keys = realloc(keys, cap * 8); tmp = realloc(tmp, cap * 8);
                         if (!keys || !tmp) { fprintf(stderr, "oom\n"); exit(2); } }
        keys[nk++] = key;
    } else {
        if (bsearch(&key, dups, ndups, 8, cmpu))
            fprintf(out, "HIT %d %d %d %d %d %d %d %llu\n", cur_bucket, a, b, c, ea, eb, ec, (unsigned long long)key);
    }
}

static void gen(int mode) {
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) {
        int ua = U[a], wa = Wf[a], ub = U[b], wb = Wf[b];
        int ec0 = ((ua * wb - ub * wa) % p + p) % p;
        for (int c = b + 1; c < n; c++) {
            int uc = U[c], wc = Wf[c];
            int ea = ((ub * wc - uc * wb) % p + p) % p, eb = ((uc * wa - ua * wc) % p + p) % p;
            if (ea | eb | ec0) { emit(a, b, c, ea, eb, ec0, mode); continue; }
            /* degenerate: forms restricted to <A> have rank <= 1 -> enumerate projective e = (1,x,y) */
            int qa = ua, qb = ub, qc = uc;
            if (!(qa | qb | qc)) { qa = wa; qb = wb; qc = wc; }
            for (int x = 1; x < p; x++) for (int y = 1; y < p; y++)
                if ((qa + qb * x + qc * y) % p == 0) emit(a, b, c, 1, x, y, mode);
        }
    }
}

static void radix(void) {
    for (int sh = 0; sh < 64; sh += 16) {
        static size_t cnt[65537];
        memset(cnt, 0, sizeof cnt);
        for (size_t i = 0; i < nk; i++) cnt[((keys[i] >> sh) & 0xFFFF) + 1]++;
        for (int i = 0; i < 65536; i++) cnt[i + 1] += cnt[i];
        for (size_t i = 0; i < nk; i++) tmp[cnt[(keys[i] >> sh) & 0xFFFF]++] = keys[i];
        uint64_t *t = keys; keys = tmp; tmp = t;
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: %s MATRIX B0 B1 K OUT\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "r"); if (fscanf(f, "%d %d %d", &p, &R, &n) != 3) return 1;
    if (R > 15 || R < 4 || n > 2048 || p > 31) { fprintf(stderr, "size\n"); return 1; }
    for (int i = 0; i < R; i++) for (int j = 0; j < n; j++) { int x; if (fscanf(f, "%d", &x) != 1) return 1; H[i][j] = (uint8_t)(x % p); }
    fclose(f);
    for (int x = 1; x < p; x++) for (int y = 1; y < p; y++) if (x * y % p == 1) inv[x] = y;
    int B0 = atoi(argv[2]), B1 = atoi(argv[3]); K = atoi(argv[4]);
    int NB = p * p + p + 1; if (B1 > NB) B1 = NB;
    /* resume */
    char *done = calloc(NB, 1);
    FILE *g = fopen(argv[5], "r");
    if (g) { char line[512]; while (fgets(line, sizeof line, g)) { int b; if (sscanf(line, "DONE %d", &b) == 1 && b >= 0 && b < NB) done[b] = 1; } fclose(g); }
    out = fopen(argv[5], "a"); setvbuf(out, NULL, _IOLBF, 0);
    double ntrip = (double)n * (n - 1) * (n - 2) / 6;
    cap = (size_t)(ntrip / K * 1.02) + 1000000; keys = malloc(cap * 8); tmp = malloc(cap * 8);
    if (!keys || !tmp) { fprintf(stderr, "oom\n"); return 2; }
    for (int bi = B0; bi < B1; bi++) {
        if (done[bi]) continue;
        cur_bucket = bi; time_t t0 = time(NULL);
        int beta[3], l1[3], l2[3];
        if (bi < p * p) { beta[0] = 1; beta[1] = bi % p; beta[2] = bi / p; }
        else if (bi < p * p + p) { beta[0] = 0; beta[1] = 1; beta[2] = bi - p * p; }
        else { beta[0] = 0; beta[1] = 0; beta[2] = 1; }
        int j0 = beta[0] ? 0 : (beta[1] ? 1 : 2);
        if (j0 == 0) { l1[0] = p - beta[1]; l1[1] = 1; l1[2] = 0; l2[0] = p - beta[2]; l2[1] = 0; l2[2] = 1; }
        else if (j0 == 1) { l1[0] = 1; l1[1] = 0; l1[2] = 0; l2[0] = 0; l2[1] = p - beta[2]; l2[2] = 1; }
        else { l1[0] = 1; l1[1] = 0; l1[2] = 0; l2[0] = 0; l2[1] = 1; l2[2] = 0; }
        for (int i = 0; i < n; i++) {
            U[i] = (l1[0] * H[0][i] + l1[1] * H[1][i] + l1[2] * H[2][i]) % p;
            Wf[i] = (l2[0] * H[0][i] + l2[1] * H[1][i] + l2[2] * H[2][i]) % p;
            hv[i][0] = H[j0][i];
            for (int t = 3; t < R; t++) hv[i][t - 2] = H[t][i];
        }
        size_t tot = 0, totd = 0;
        for (pass = 0; pass < K; pass++) {
            nk = 0; gen(0); tot += nk;
            radix();
            ndups = 0;
            for (size_t i = 1; i < nk; i++) if (keys[i] == keys[i - 1] && (ndups == 0 || dups[ndups - 1] != keys[i])) {
                dups = realloc(dups, (ndups + 1) * 8); dups[ndups++] = keys[i]; }
            totd += ndups;
            if (ndups) { if (ndups > 100000) ndups = 100000; gen(1); }
        }
        fprintf(out, "DONE %d entries %zu dupkeys %zu sec %ld\n", bi, tot, totd, (long)(time(NULL) - t0));
    }
    return 0;
}
