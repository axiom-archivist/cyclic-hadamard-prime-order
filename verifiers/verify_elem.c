
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <errno.h>
#include <ctype.h>

typedef __int128 i128;

#define MAX_V 800000
#define MAX_WORDS 4200
#define MAX_COSETS 25
#define MAX_NODES 50000000LL

static uint8_t seen[MAX_V];
static int coset_map[MAX_V];
static uint64_t bs_buf[MAX_COSETS][MAX_WORDS];
static int cands[260000];

static long long gcd64(long long a, long long b) {
    while (b) { long long t = a % b; a = b; b = t; }
    return a < 0 ? -a : a;
}

static int is_prime64(long long n) {
    if (n < 2) return 0;
    if (n % 2 == 0) return n == 2;
    if (n % 3 == 0) return n == 3;
    for (long long d = 5; d <= n / d; d += 6) {
        if (n % d == 0 || n % (d + 2) == 0) return 0;
    }
    return 1;
}

static long long pow_mod(long long a, long long e, long long m) {
    long long r = 1 % m;
    a %= m; if (a < 0) a += m;
    while (e > 0) {
        if (e & 1) r = (long long)((i128)r * a % m);
        a = (long long)((i128)a * a % m);
        e >>= 1;
    }
    return r;
}

static long long isqrt64(long long x) {
    if (x <= 0) return 0;
    long long r = (long long)sqrt((double)x);
    while ((i128)(r + 1) * (r + 1) <= x) r++;
    while ((i128)r * r > x) r--;
    return r;
}

static long long mult_order_prime(long long a, long long q) {
    long long phi = q - 1, d = phi, tmp = phi;
    for (long long p = 2; p * p <= tmp; p++) {
        if (tmp % p == 0) {
            while (tmp % p == 0) tmp /= p;
            while (d % p == 0 && pow_mod(a, d / p, q) == 1) d /= p;
        }
    }
    if (tmp > 1 && pow_mod(a, d / tmp, q) == 1) d /= tmp;
    return d;
}

static long long prim_root(long long q) {
    long long phi = q - 1, pf[64]; int np = 0;
    long long tmp = phi;
    for (long long p = 2; p * p <= tmp; p++) {
        if (tmp % p == 0) {
            pf[np++] = p;
            while (tmp % p == 0) tmp /= p;
        }
    }
    if (tmp > 1) pf[np++] = tmp;
    for (long long g = 2; g < q; g++) {
        int ok = 1;
        for (int i = 0; i < np; i++) {
            if (pow_mod(g, phi / pf[i], q) == 1) { ok = 0; break; }
        }
        if (ok) return g;
    }
    return -1;
}

static inline void bs_init(uint64_t *bs, int limit) {
    int nw = (limit >> 6) + 1;
    assert(nw <= MAX_WORDS);
    memset(bs, 0, (size_t)nw * sizeof(uint64_t));
    bs[0] = 1ULL;
}

static inline void bs_add(uint64_t *bs, int limit, int sh) {
    if (sh <= 0 || sh > limit) return;
    int nw = (limit >> 6) + 1;
    int wsh = sh >> 6;
    int bsh = sh & 63;
    if (bsh == 0) {
        for (int i = nw - 1; i >= wsh; i--) bs[i] |= bs[i - wsh];
    } else {
        int rsh = 64 - bsh;
        for (int i = nw - 1; i > wsh; i--) {
            bs[i] |= (bs[i - wsh] << bsh) | (bs[i - wsh - 1] >> rsh);
        }
        bs[wsh] |= (bs[0] << bsh);
    }
    int extra = (nw << 6) - 1 - limit;
    if (extra > 0) bs[nw - 1] &= (~0ULL >> extra);
}

static inline int bs_test(const uint64_t *bs, int x) {
    assert(x >= 0 && (x >> 6) < MAX_WORDS);
    return (bs[x >> 6] >> (x & 63)) & 1;
}

static int next_perm(int *a, int n) {
    int i = n - 2;
    while (i >= 0 && a[i] >= a[i + 1]) i--;
    if (i < 0) return 0;
    int j = n - 1;
    while (a[j] <= a[i]) j--;
    int t = a[i]; a[i] = a[j]; a[j] = t;
    for (int l = i + 1, r = n - 1; l < r; l++, r--) {
        t = a[l]; a[l] = a[r]; a[r] = t;
    }
    return 1;
}

/* ---- 3-coset test ---- */
static const char* run_3coset(long long v, long long t, long long q) {
    if (v <= 0 || v >= MAX_V || v % 4 != 3 || t <= 0 || t >= v || gcd64(t, v) != 1) return "ERR_PARAM";
    if (q < 3 || q > v || !is_prime64(q) || q % 4 != 3 || v % q != 0) return "ERR_Q";
    long long k = (v - 1) / 2, lam = (v - 3) / 4, n = (v + 1) / 4;
    long long m = (q - 1) / 2, U = v / q;
    if (mult_order_prime(t, q) != m) return "ERR_ORD";

    long long sols_u[512][3], sols_B[512];
    int nsol = 0;
    long long Q = k + (U - 1) * lam;
    for (long long B = 0; q * B * B <= 4 * n; B++) {
        long long rem = 4 * n - q * B * B;
        long long A = isqrt64(rem);
        if (A * A != rem) continue;
        for (int sg = 0; sg < 2; sg++) {
            long long sA = sg == 0 ? A : -A;
            if (sg == 1 && A == 0) continue;
            if ((sA + 1) % q != 0 && (sA + 1) % q != -q) continue;
            if ((sA + 1) % q != 0) continue;
            long long u0_num = k + m * sA;
            assert(u0_num % q == 0);
            long long u0 = u0_num / q;
            long long us = 2 * u0 - sA;
            if (us + B < 0 || ((us + B) & 1)) continue;
            long long u1 = (us + B) / 2, u2 = (us - B) / 2;
            if (0 <= u0 && u0 <= U && 0 <= u2 && u2 <= u1 && u1 <= U) {
                assert(u0 + m * (u1 + u2) == k);
                assert(u0 * u0 + m * (u1 * u1 + u2 * u2) == Q);
                assert(nsol < 512);
                sols_u[nsol][0] = u0; sols_u[nsol][1] = u1; sols_u[nsol][2] = u2;
                sols_B[nsol] = B;
                nsol++;
            }
        }
    }
    if (nsol == 0) return "KILLED_NORM";

    int lim = 0;
    for (int i = 0; i < nsol; i++) {
        if (sols_u[i][0] > lim) lim = (int)sols_u[i][0];
        if (sols_u[i][1] > lim) lim = (int)sols_u[i][1];
    }
    memset(seen, 0, (size_t)v);
    for (int c = 0; c < 3; c++) bs_init(bs_buf[c], lim);
    long long csum[3] = {0, 0, 0};
    for (long long a = 0; a < v; a++) {
        if (seen[a]) continue;
        long long b = a, L = 0;
        do {
            seen[b] = 1;
            L++;
            b = (t * b) % v;
        } while (!seen[b]);
        assert(b == a);
        long long r = a % q;
        if (r == 0) {
            bs_add(bs_buf[0], lim, (int)L);
            csum[0] += L;
        } else {
            long long leg = pow_mod(r, m, q);
            assert(leg == 1 || leg == q - 1);
            int idx = (leg == 1) ? 1 : 2;
            assert(L % m == 0);
            int step = (int)(L / m);
            bs_add(bs_buf[idx], lim, step);
            csum[idx] += step;
        }
    }
    assert(csum[0] == U && csum[1] == U && csum[2] == U);
    int nw = (lim >> 6) + 1;
    assert(memcmp(bs_buf[1], bs_buf[2], (size_t)nw * sizeof(uint64_t)) == 0);

    int surv_any = 0, surv_strict = 0;
    for (int i = 0; i < nsol; i++) {
        int u0 = (int)sols_u[i][0], u1 = (int)sols_u[i][1], u2 = (int)sols_u[i][2];
        if (bs_test(bs_buf[0], u0) && bs_test(bs_buf[1], u1) && bs_test(bs_buf[2], u2)) {
            surv_any = 1;
            if (!(q == 3 && sols_B[i] % 3 != 0)) surv_strict = 1;
        }
    }
    if (!surv_any) return "KILLED_ORBIT";
    if (!surv_strict) return "UNRESOLVED_BMOD3"; /* do not certify B%3 alone */
    return "SURVIVED";
}

/* ---- f-coset moment + optional f=6 cyclotomic autocorrelation ---- */
static int dfs_f, dfs_nC, dfs_use_cyclo, dfs_found, dfs_budget;
static long long dfs_nodes, dfs_u0, dfs_target_Ulam;
static int dfs_cur[32];
static int cyclo_N[6][6];

static int check_f6_perms(void) {
    int p[6];
    p[0] = dfs_cur[0];
    for (int i = 1; i < 6; i++) p[i] = dfs_cur[i];
    do {
        int ok = 1;
        for (int s = 0; s < 6; s++) {
            i128 tot = (i128)dfs_u0 * (p[s] + p[(s + 3) % 6]);
            for (int a = 0; a < 6; a++) {
                long long wa = p[(s + a) % 6];
                if (!wa) continue;
                for (int b = 0; b < 6; b++) {
                    int nb = cyclo_N[a][b];
                    if (nb) tot += (i128)wa * p[(s + b) % 6] * nb;
                }
            }
            if (tot != (i128)dfs_target_Ulam) { ok = 0; break; }
        }
        if (ok) return 1;
    } while (next_perm(p + 1, 5));
    return 0;
}

static void dfs_ms(int idx, int rem, long long rs, long long rsq) {
    if (dfs_found || dfs_budget) return;
    if (++dfs_nodes > MAX_NODES) { dfs_budget = 1; return; }
    if (rem == 0) {
        if (rs == 0 && rsq == 0) {
            if (!dfs_use_cyclo || check_f6_perms()) dfs_found = 1;
        }
        return;
    }
    if (idx >= dfs_nC) return;
    long long cmin = cands[idx], cmax = cands[dfs_nC - 1];
    if (rs < rem * cmin || rs > rem * cmax) return;
    if ((i128)rsq < (i128)rem * cmin * cmin || (i128)rsq > (i128)rem * cmax * cmax) return;
    if ((i128)rs * rs > (i128)rem * rsq) return;
    if ((i128)rsq > (i128)(cmin + cmax) * rs - (i128)rem * cmin * cmax) return;
    if (rem == 1) {
        if (cmin <= rs && rs <= cmax && (i128)rs * rs == (i128)rsq) {
            int lo = idx, hi = dfs_nC - 1;
            while (lo <= hi) {
                int mid = (lo + hi) >> 1;
                if (cands[mid] == rs) {
                    dfs_cur[dfs_f - 1] = (int)rs;
                    if (!dfs_use_cyclo || check_f6_perms()) dfs_found = 1;
                    return;
                } else if (cands[mid] < rs) lo = mid + 1;
                else hi = mid - 1;
            }
        }
        return;
    }
    dfs_cur[dfs_f - rem] = (int)cmin;
    dfs_ms(idx, rem - 1, rs - cmin, rsq - cmin * cmin);
    if (!dfs_found && !dfs_budget) dfs_ms(idx + 1, rem, rs, rsq);
}

static const char* run_fcoset(long long v, long long t, long long q, int use_cyclo) {
    if (v <= 0 || v >= MAX_V || v % 4 != 3 || t <= 0 || t >= v || gcd64(t, v) != 1) return "ERR_PARAM";
    if (q < 3 || q > v || !is_prime64(q) || q % 2 == 0 || v % q != 0) return "ERR_Q";
    long long k = (v - 1) / 2, lam = (v - 3) / 4, n = (v + 1) / 4;
    long long dq = mult_order_prime(t, q);
    if (dq % 2 == 0) return "ERR_EVEN_ORD";
    long long f = (q - 1) / dq;
    if (f % 2 != 0 || f < 4 || f > 24) return "ERR_F";
    if (use_cyclo && f != 6) return "ERR_CYCLO_F";
    long long U = v / q, Q = k + (U - 1) * lam;
    assert((i128)q * Q - (i128)k * k == (i128)(q - 1) * n);

    long long g = prim_root(q);
    assert(g >= 2);
    coset_map[0] = -1;
    long long val = 1;
    for (long long e = 0; e < q - 1; e++) {
        coset_map[val] = (int)(e % f);
        val = (val * g) % q;
    }
    assert(coset_map[q - 1] == f / 2);

    if (use_cyclo) {
        memset(cyclo_N, 0, sizeof(cyclo_N));
        for (long long y = 1; y < q; y++) {
            long long x = (y + 1 == q) ? 0 : y + 1;
            if (x != 0) cyclo_N[coset_map[x]][coset_map[y]]++;
        }
    }

    long long rad = (q - 1) * (isqrt64(n) + 1);
    long long lo_u0 = (k - rad) / q - 1; if (lo_u0 < 0) lo_u0 = 0;
    long long hi_u0 = (k + rad) / q + 1; if (hi_u0 > U) hi_u0 = U;
    int max_u0 = 0, nu0 = 0;
    long long u0_list[2048], M1_list[2048], M2_list[2048];
    for (long long u0 = lo_u0; u0 <= hi_u0; u0++) {
        i128 diff = (i128)q * u0 - k;
        if (diff * diff > (i128)(q - 1) * (q - 1) * n) continue;
        if ((k - u0) % dq != 0 || (Q - u0 * u0) % dq != 0) continue;
        long long M1 = (k - u0) / dq, M2 = (Q - u0 * u0) / dq;
        if ((i128)f * M2 < (i128)M1 * M1) continue;
        assert(nu0 < 2048);
        u0_list[nu0] = u0; M1_list[nu0] = M1; M2_list[nu0] = M2;
        if (u0 > max_u0) max_u0 = (int)u0;
        nu0++;
    }
    if (nu0 == 0) return "KILLED_MOMENT_NORM";

    int lim1 = 0;
    for (int i = 0; i < nu0; i++) {
        i128 D2 = (i128)f * M2_list[i] - (i128)M1_list[i] * M1_list[i];
        long long bd = isqrt64((long long)((f - 1) * D2)) + 1;
        long long hi_w = (M1_list[i] + bd) / f + 1;
        if (hi_w > U) hi_w = U;
        if (hi_w > lim1) lim1 = (int)hi_w;
    }

    memset(seen, 0, (size_t)v);
    bs_init(bs_buf[0], max_u0);
    for (int c = 1; c <= f; c++) bs_init(bs_buf[c], lim1);
    long long csum[MAX_COSETS] = {0};
    for (long long a = 0; a < v; a++) {
        if (seen[a]) continue;
        long long b = a, L = 0;
        do {
            seen[b] = 1;
            L++;
            b = (t * b) % v;
        } while (!seen[b]);
        assert(b == a);
        long long r = a % q;
        if (r == 0) {
            bs_add(bs_buf[0], max_u0, (int)L);
            csum[0] += L;
        } else {
            int c = coset_map[r];
            assert(L % dq == 0);
            int step = (int)(L / dq);
            bs_add(bs_buf[c + 1], lim1, step);
            csum[c + 1] += step;
        }
    }
    for (int c = 0; c <= f; c++) assert(csum[c] == U);
    int nw1 = (lim1 >> 6) + 1;
    for (int c = 2; c <= f; c++) {
        assert(memcmp(bs_buf[1], bs_buf[c], (size_t)nw1 * sizeof(uint64_t)) == 0);
    }

    int any_u0 = 0, any_budget = 0;
    dfs_nodes = 0;
    dfs_f = (int)f;
    dfs_use_cyclo = use_cyclo;
    dfs_target_Ulam = U * lam;
    for (int i = 0; i < nu0; i++) {
        long long u0 = u0_list[i];
        if (!bs_test(bs_buf[0], (int)u0)) continue;
        any_u0 = 1;
        long long M1 = M1_list[i], M2 = M2_list[i];
        i128 D2 = (i128)f * M2 - (i128)M1 * M1;
        long long bd = isqrt64((long long)((f - 1) * D2)) + 1;
        long long lo_w = (M1 - bd) / f - 1; if (lo_w < 0) lo_w = 0;
        long long hi_w = (M1 + bd) / f + 1; if (hi_w > U) hi_w = U;
        int nC = 0;
        for (long long w = lo_w; w <= hi_w; w++) {
            i128 df = (i128)f * w - M1;
            if (df * df <= (i128)(f - 1) * D2 && bs_test(bs_buf[1], (int)w)) {
                assert(nC < (int)(sizeof(cands) / sizeof(cands[0])));
                cands[nC++] = (int)w;
            }
        }
        if (nC == 0) continue;
        dfs_nC = nC; dfs_u0 = u0; dfs_found = 0; dfs_budget = 0;
        dfs_ms(0, (int)f, M1, M2);
        if (dfs_found) return "SURVIVED";
        if (dfs_budget) { any_budget = 1; break; }
    }
    if (any_budget) return "BUDGET";
    if (!any_u0) return "KILLED_U0_ORBIT";
    return use_cyclo ? "KILLED_CYCLO" : "KILLED_MOMENT_ORBIT";
}

/* ---- Joint 2-prime 3-coset test ---- */
static long long j_q1, j_q2, j_m1, j_m2, j_U12;
static long long j_xs[3], j_ys[3], j_Ay, j_By;
static int j_any_int, j_surv;

static void check_quad(long long X, long long Y, long long Z, long long W) {
    if (j_surv) return;
    if ((j_By + j_m1 * Z) % j_q1 != 0 || (j_Ay + j_m1 * X) % j_q1 != 0) return;
    long long B0 = (j_By + j_m1 * Z) / j_q1;
    long long A0 = (j_Ay + j_m1 * X) / j_q1;
    if (((2 * B0 - Z + W) & 1) || ((2 * A0 - X + Y) & 1)) return;
    long long Bs[3] = {B0, (2 * B0 - Z + W) / 2, (2 * B0 - Z - W) / 2};
    long long As[3] = {A0, (2 * A0 - X + Y) / 2, (2 * A0 - X - Y) / 2};
    long long b[3][3];
    for (int i = 0; i < 3; i++) {
        if ((j_xs[i] + j_m2 * As[i]) % j_q2 != 0) return;
        b[i][0] = (j_xs[i] + j_m2 * As[i]) / j_q2;
        if ((2 * b[i][0] - As[i] + Bs[i]) & 1) return;
        b[i][1] = (2 * b[i][0] - As[i] + Bs[i]) / 2;
        b[i][2] = (2 * b[i][0] - As[i] - Bs[i]) / 2;
        for (int j = 0; j < 3; j++) {
            if (b[i][j] < 0 || b[i][j] > j_U12) return;
        }
    }
    for (int i = 0; i < 3; i++) assert(b[i][0] + j_m2 * (b[i][1] + b[i][2]) == j_xs[i]);
    for (int j = 0; j < 3; j++) assert(b[0][j] + j_m1 * (b[1][j] + b[2][j]) == j_ys[j]);
    j_any_int = 1;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            if (!bs_test(bs_buf[i * 3 + j], (int)b[i][j])) return;
        }
    }
    j_surv = 1;
}

static int enum_3sols(long long k, long long lam, long long n, long long v, long long q, int bmod3,
                      long long out[512][5]) {
    long long m = (q - 1) / 2, U = v / q, Q = k + (U - 1) * lam;
    int ns = 0;
    for (long long B = 0; q * B * B <= 4 * n; B++) {
        if (q == 3 && bmod3 && B % 3 != 0) continue;
        long long rem = 4 * n - q * B * B;
        long long A = isqrt64(rem);
        if (A * A != rem) continue;
        for (int sg = 0; sg < 2; sg++) {
            long long sA = sg == 0 ? A : -A;
            if (sg == 1 && A == 0) continue;
            if ((sA + 1) % q != 0) continue;
            long long u0 = (k + m * sA) / q;
            long long us = 2 * u0 - sA;
            if (us + B < 0 || ((us + B) & 1)) continue;
            long long u1 = (us + B) / 2, u2 = (us - B) / 2;
            if (0 <= u0 && u0 <= U && 0 <= u2 && u2 <= u1 && u1 <= U) {
                assert(u0 + m * (u1 + u2) == k);
                assert(u0 * u0 + m * (u1 * u1 + u2 * u2) == Q);
                assert(ns < 512);
                out[ns][0] = u0; out[ns][1] = u1; out[ns][2] = u2; out[ns][3] = sA; out[ns][4] = B;
                ns++;
            }
        }
    }
    return ns;
}

static const char* run_joint_core(long long v, long long t, long long q1, long long q2, int bmod3) {
    if (v <= 0 || v >= MAX_V || v % 4 != 3 || t <= 0 || t >= v || gcd64(t, v) != 1) return "ERR_PARAM";
    if (q1 < 3 || q2 > v || q1 >= q2 || !is_prime64(q1) || !is_prime64(q2) || q1 % 4 != 3 || q2 % 4 != 3) return "ERR_Q";
    if (v % (q1 * q2) != 0) return "ERR_DIV";
    long long m1 = (q1 - 1) / 2, m2 = (q2 - 1) / 2;
    if (mult_order_prime(t, q1) != m1 || mult_order_prime(t, q2) != m2 || gcd64(m1, m2) != 1) return "ERR_ORD";
    long long k = (v - 1) / 2, lam = (v - 3) / 4, n = (v + 1) / 4;
    long long U12 = v / (q1 * q2);
    long long s1[512][5], s2[512][5];
    int n1 = enum_3sols(k, lam, n, v, q1, bmod3, s1);
    int n2 = enum_3sols(k, lam, n, v, q2, bmod3, s2);
    if (n1 == 0 || n2 == 0) return "KILLED_MARGINAL";

    memset(seen, 0, (size_t)v);
    for (int c = 0; c < 9; c++) bs_init(bs_buf[c], (int)U12);
    long long csum[9] = {0};
    for (long long a = 0; a < v; a++) {
        if (seen[a]) continue;
        long long b = a, L = 0;
        do {
            seen[b] = 1;
            L++;
            b = (t * b) % v;
        } while (!seen[b]);
        assert(b == a);
        long long r1 = a % q1, r2 = a % q2;
        int i = (r1 == 0) ? 0 : (pow_mod(r1, m1, q1) == 1 ? 1 : 2);
        int j = (r2 == 0) ? 0 : (pow_mod(r2, m2, q2) == 1 ? 1 : 2);
        long long den = (i == 0 ? 1 : m1) * (j == 0 ? 1 : m2);
        assert(L % den == 0);
        int step = (int)(L / den);
        bs_add(bs_buf[i * 3 + j], (int)U12, step);
        csum[i * 3 + j] += step;
    }
    for (int c = 0; c < 9; c++) assert(csum[c] == U12);

    j_q1 = q1; j_q2 = q2; j_m1 = m1; j_m2 = m2; j_U12 = U12;
    j_any_int = 0; j_surv = 0;
    long long T16 = 16 * n;

    for (int a = 0; a < n1 && !j_surv; a++) {
        j_xs[0] = s1[a][0]; j_xs[1] = s1[a][1]; j_xs[2] = s1[a][2];
        for (int b = 0; b < n2 && !j_surv; b++) {
            for (int sy = 1; sy >= -1 && !j_surv; sy -= 2) {
                if (sy == -1 && s2[b][4] == 0) continue;
                j_ys[0] = s2[b][0];
                j_ys[1] = sy == 1 ? s2[b][1] : s2[b][2];
                j_ys[2] = sy == 1 ? s2[b][2] : s2[b][1];
                j_Ay = s2[b][3];
                j_By = sy * s2[b][4];

                for (long long Y = 0; q1 * Y * Y <= T16 && !j_surv; Y++) {
                    long long rem = T16 - q1 * Y * Y;
                    long long X = isqrt64(rem);
                    if (X * X != rem) continue;
                    for (int sx = 0; sx < 2; sx++) {
                        if (sx == 1 && X == 0) continue;
                        long long sX = sx ? -X : X;
                        for (int sgY = 0; sgY < 2; sgY++) {
                            if (sgY == 1 && Y == 0) continue;
                            check_quad(sX, sgY ? -Y : Y, 0, 0);
                        }
                    }
                }
                for (long long Z = 1; q2 * Z * Z <= T16 && !j_surv; Z++) {
                    long long rem = T16 - q2 * Z * Z;
                    long long X = isqrt64(rem);
                    if (X * X != rem) continue;
                    for (int sx = 0; sx < 2; sx++) {
                        if (sx == 1 && X == 0) continue;
                        long long sX = sx ? -X : X;
                        check_quad(sX, 0, Z, 0);
                        check_quad(sX, 0, -Z, 0);
                    }
                }
                for (long long W = 1; q1 * q2 * W * W <= T16 && !j_surv; W++) {
                    long long W2 = W * W;
                    long long zmax = isqrt64((T16 - q1 * q2 * W2) / q2);
                    i128 num = (i128)T16 * W2;
                    long long q1W2 = q1 * W2, q2W2 = q2 * W2;
                    for (long long Z = -zmax; Z <= zmax && !j_surv; Z++) {
                        long long R = Z * Z + q1W2;
                        if (num % R != 0) continue;
                        long long Y2 = (long long)(num / R) - q2W2;
                        if (Y2 < 0) continue;
                        long long Y = isqrt64(Y2);
                        if (Y * Y != Y2) continue;
                        for (int sW = 0; sW < 2; sW++) {
                            long long Wv = sW ? -W : W;
                            for (int sY = 0; sY < 2; sY++) {
                                if (sY == 1 && Y == 0) continue;
                                long long Yv = sY ? -Y : Y;
                                if ((Yv * Z) % Wv == 0) {
                                    check_quad((Yv * Z) / Wv, Yv, Z, Wv);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if (j_surv) return "SURVIVED";
    return j_any_int ? "KILLED_JOINT_ORBIT" : "KILLED_JOINT_NORM";
}

/* Retain the original strict check, then independently replay without relying
   on the q=3 B%3 pruning rule; a kill is certified only on the larger set. */
static const char* run_joint(long long v, long long t, long long q1, long long q2) {
    const char *strict = run_joint_core(v, t, q1, q2, 1);
    if (strncmp(strict, "KILLED_", 7) != 0 || q1 != 3) return strict;
    const char *wide = run_joint_core(v, t, q1, q2, 0);
    if (strcmp(wide, "SURVIVED") == 0) return "UNRESOLVED_BMOD3";
    return wide;
}

static int parse_integer(char **cursor, long long *out) {
    char *s = *cursor, *end;
    while (isspace((unsigned char)*s)) s++;
    errno = 0;
    long long v = strtoll(s, &end, 10);
    if (end == s || errno == ERANGE || (*end != '\0' && !isspace((unsigned char)*end))) return 0;
    *out = v; *cursor = end;
    return 1;
}

int main(void) {
    char line[512];
    int line_number = 0, failed = 0;
    while (fgets(line, sizeof(line), stdin)) {
        line_number++;
        if (!strchr(line, '\n') && !feof(stdin)) {
            fprintf(stderr, "Input line %d too long\n", line_number);
            return 2;
        }
        char *s = line;
        while (isspace((unsigned char)*s)) s++;
        if (!*s) continue;
        char mode = *s++;
        long long v, t, q1, q2;
        if (!isspace((unsigned char)*s) || !parse_integer(&s, &v) || !parse_integer(&s, &t)
            || !parse_integer(&s, &q1) || !parse_integer(&s, &q2)) {
            fprintf(stderr, "Malformed input at line %d\n", line_number);
            return 2;
        }
        while (isspace((unsigned char)*s)) s++;
        if (*s) {
            fprintf(stderr, "Extra tokens at line %d\n", line_number);
            return 2;
        }
        const char *res = "ERR_MODE";
        if (mode == '3') res = run_3coset(v, t, q1);
        else if (mode == 'F') res = run_fcoset(v, t, q1, 0);
        else if (mode == 'C') res = run_fcoset(v, t, q1, 1);
        else if (mode == 'J') res = run_joint(v, t, q1, q2);
        if (res == NULL) { fprintf(stderr, "Internal null verdict\n"); return 2; }
        printf("%c %lld %lld %lld %lld %s\n", mode, v, t, q1, q2, res);
        fflush(stdout);
        if (!strncmp(res, "ERR_", 4) || !strcmp(res, "BUDGET") || !strncmp(res, "UNRESOLVED_", 11)) failed = 1;
    }
    return (failed || ferror(stdin)) ? 2 : 0;
}
