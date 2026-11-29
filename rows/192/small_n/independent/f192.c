/*
 * f192.c: heavy enumeration for the independent second implementation of
 * research/family192_small_n.
 *
 * Written by a separate Anthropic Claude agent (Claude Code, Opus) from
 * ../PROOF.md, ../certificate.json and TASK.md, without seeing ../check.py,
 * ../test_check.py, ../make_certificate.py or ../output.txt.
 *
 * Modes. Everything on stdout is one JSON document; timings go to stderr.
 *
 *   f192 compute [--bucket-key-drop]
 *       T1: every truth table on n = 1..5 variables (2^32 at n = 5), by
 *           Gray-code incremental updates of the exact integer Walsh
 *           spectrum. D(4,3) and D(5,3) are collected from this scan.
 *       T2: D(6,3) built explicitly as the pairs of Lemma 6, every member
 *           checked by its own 64-point Walsh transform; A(6,3); A(7,3) from
 *           Lemma 6 alone, grouping D(6,3) by its twenty degree-3
 *           coefficients (ten with --bucket-key-drop, a negative control).
 *   f192 cube NMAX
 *       s_n(x) and e_k(x) = sum_{|S| = k} prod_{i in S} x_i at every point of
 *       {-1,1}^n for n = 1..NMAX, each e_k summed literally over all subsets.
 *       Identical rows are merged with a multiplicity.
 *   f192 selftest
 *       incremental Walsh updates against direct sums, the 64-point
 *       transform against the definition, and the bit interleaving.
 *   f192 time-slice K
 *       time K chunks (of 256) of the n = 5 scan and extrapolate.
 *
 * Conventions (row 192): point index t enumerates
 * itertools.product((-1, 1), repeat=n), so variable x_i (1-based) is bit
 * n - i of t and a 1 bit means x_i = +1. A truth table has bit t set iff
 * f(t) = +1. A set S is a bitmask on the same bit positions as t, so
 * chi_S(t) = prod_{i in S} x_i(t). Walsh coefficients W(S) = 2^n fhat(S).
 *
 * Exact integer arithmetic only.
 *
 * Portability: the scan uses SSE2 when the compiler provides it
 * (__SSE2__, every x86-64 target). Elsewhere, or with -DF192_SCALAR, a
 * byte-wise fallback with the same semantics (wrapping 8-bit add and sub,
 * a zero-byte mask) is used. Both paths give identical output.
 */
#define _POSIX_C_SOURCE 199309L
#include <limits.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__SSE2__) && !defined(F192_SCALAR)
#include <emmintrin.h>
typedef __m128i v16;
static inline v16 v16_load(const void *p) { return _mm_load_si128((const __m128i *)p); }
static inline void v16_store(void *p, v16 a) { _mm_store_si128((__m128i *)p, a); }
static inline v16 v16_add(v16 a, v16 b) { return _mm_add_epi8(a, b); }
static inline v16 v16_sub(v16 a, v16 b) { return _mm_sub_epi8(a, b); }
/* bit i set iff byte i of a is zero */
static inline uint32_t v16_zero_mask(v16 a)
{
    return (uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(a, _mm_setzero_si128()));
}
#define F192_VECTOR "sse2"
#else
typedef struct { uint8_t b[16]; } v16;
static inline v16 v16_load(const void *p) { v16 r; memcpy(r.b, p, 16); return r; }
static inline void v16_store(void *p, v16 a) { memcpy(p, a.b, 16); }
static inline v16 v16_add(v16 a, v16 b)
{
    for (int i = 0; i < 16; i++)
        a.b[i] = (uint8_t)(a.b[i] + b.b[i]);
    return a;
}
static inline v16 v16_sub(v16 a, v16 b)
{
    for (int i = 0; i < 16; i++)
        a.b[i] = (uint8_t)(a.b[i] - b.b[i]);
    return a;
}
static inline uint32_t v16_zero_mask(v16 a)
{
    uint32_t m = 0;
    for (int i = 0; i < 16; i++)
        m |= (uint32_t)(a.b[i] == 0) << i;
    return m;
}
#define F192_VECTOR "scalar"
#endif

#define MAXN 5
#define CHUNK_BITS 8 /* n = 5: 2^8 chunks of 2^24 truth tables */
#define LOW_BITS 24
#define CROSS_SAMPLES 1000000

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void *xmalloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) {
        fprintf(stderr, "f192: out of memory (%zu bytes)\n", n);
        exit(2);
    }
    return p;
}

/* chi_S(t) as the literal product of x_i(t) over i in S. */
static int chi_lit(int n, uint64_t S, uint64_t t)
{
    int p = 1;
    for (int b = 0; b < n; b++)
        if (S >> b & 1u)
            p *= (t >> b & 1u) ? 1 : -1;
    return p;
}

/* ------------------------------------------------------------------ */
/* T1: tables and the Gray-code scan                                  */
/* ------------------------------------------------------------------ */

typedef struct {
    int8_t delta[32][32] __attribute__((aligned(16))); /* 2 chi_S(t), zero padded */
    int8_t chi[32][32];
    int srow[32];               /* 2 s_n(t) */
    uint32_t lev[MAXN + 1];     /* lev[k]: bit S set iff |S| = k */
    uint32_t full;              /* valid S */
    int n, N;
} Tables;

static void tables_init(Tables *T, int n)
{
    memset(T, 0, sizeof *T);
    T->n = n;
    T->N = 1 << n;
    T->full = (T->N == 32) ? 0xFFFFFFFFu : ((1u << T->N) - 1u);
    for (uint32_t S = 0; S < (uint32_t)T->N; S++)
        T->lev[__builtin_popcount(S)] |= 1u << S;
    for (uint32_t t = 0; t < (uint32_t)T->N; t++) {
        int s = 0;
        for (int b = 0; b < n; b++)
            s += (t >> b & 1u) ? 1 : -1;
        T->srow[t] = 2 * s;
        for (uint32_t S = 0; S < (uint32_t)T->N; S++) {
            T->chi[t][S] = (int8_t)chi_lit(n, S, t);
            T->delta[t][S] = (int8_t)(2 * T->chi[t][S]);
        }
    }
}

static void walsh_direct(const Tables *T, uint32_t mask, int8_t W[32])
{
    for (int S = 0; S < 32; S++) {
        int acc = 0;
        if (S < T->N)
            for (int t = 0; t < T->N; t++)
                acc += ((mask >> t) & 1u ? 1 : -1) * T->chi[t][S];
        W[S] = (int8_t)acc;
    }
}

typedef struct {
    uint64_t count[MAXN + 1];
    int maxL[MAXN + 1];      /* numerator over 2^n */
    uint32_t wit[MAXN + 1];  /* least truth table attaining maxL */
    uint32_t *keep;          /* truth tables of degree <= 3 */
    size_t nkeep, capkeep;
    uint64_t mismatches;     /* selftest only */
} Acc;

static void acc_init(Acc *a)
{
    memset(a, 0, sizeof *a);
    for (int d = 0; d <= MAXN; d++) {
        a->maxL[d] = INT_MIN;
        a->wit[d] = UINT32_MAX;
    }
}

static void acc_push(Acc *a, uint32_t mask)
{
    if (a->nkeep == a->capkeep) {
        size_t cap = a->capkeep ? 2 * a->capkeep : 4096;
        uint32_t *p = realloc(a->keep, cap * sizeof *p);
        if (!p) {
            fprintf(stderr, "f192: out of memory\n");
            exit(2);
        }
        a->keep = p;
        a->capkeep = cap;
    }
    a->keep[a->nkeep++] = mask;
}

static void acc_merge(Acc *dst, Acc *src)
{
    for (int d = 0; d <= MAXN; d++) {
        dst->count[d] += src->count[d];
        if (src->maxL[d] > dst->maxL[d] ||
            (src->maxL[d] == dst->maxL[d] && src->wit[d] < dst->wit[d])) {
            dst->maxL[d] = src->maxL[d];
            dst->wit[d] = src->wit[d];
        }
    }
    for (size_t i = 0; i < src->nkeep; i++)
        acc_push(dst, src->keep[i]);
    dst->mismatches += src->mismatches;
    free(src->keep);
    src->keep = NULL;
    src->nkeep = src->capkeep = 0;
}

static inline int degree_from_nz(uint32_t nz, const uint32_t lev[MAXN + 1])
{
    int d = 0;
    for (int k = 1; k <= MAXN; k++)
        d = (nz & lev[k]) ? k : d;
    return d;
}

/*
 * Visit the 2^lowbits truth tables that agree with start_mask on the points
 * t >= lowbits (start_mask has its low lowbits bits clear), in Gray-code
 * order. Each step flips f at one point t, which adds -2 f_old(t) chi_S(t)
 * to every W(S) and -2 f_old(t) s_n(t) to 2^n L.
 */
static inline __attribute__((always_inline)) void
run_chunk(const Tables *T, int lowbits, uint32_t start_mask, Acc *acc,
          const int check, const int keep)
{
    int8_t W[32] __attribute__((aligned(16)));
    walsh_direct(T, start_mask, W);
    int L = 0;
    for (int b = 0; b < T->n; b++)
        L += W[1u << b];
    v16 w0 = v16_load(W);
    v16 w1 = v16_load(W + 16);
    const uint64_t steps = (uint64_t)1 << lowbits;
    uint32_t mask = start_mask;
    for (uint64_t j = 0;;) {
        uint32_t z = v16_zero_mask(w0) | (v16_zero_mask(w1) << 16);
        uint32_t nz = ~z & T->full;
        int d = degree_from_nz(nz, T->lev);
        acc->count[d]++;
        if (L > acc->maxL[d] || (L == acc->maxL[d] && mask < acc->wit[d])) {
            acc->maxL[d] = L;
            acc->wit[d] = mask;
        }
        if (keep && d <= 3)
            acc_push(acc, mask);
        if (check) {
            int8_t Wd[32] __attribute__((aligned(16)));
            int8_t Wi[32] __attribute__((aligned(16)));
            walsh_direct(T, mask, Wd);
            v16_store(Wi, w0);
            v16_store(Wi + 16, w1);
            int Ld = 0, dd = 0;
            for (int b = 0; b < T->n; b++)
                Ld += Wd[1u << b];
            for (int S = 0; S < T->N; S++)
                if (Wd[S] != 0 && __builtin_popcount((unsigned)S) > dd)
                    dd = __builtin_popcount((unsigned)S);
            if (memcmp(Wd, Wi, 32) != 0 || Ld != L || dd != d)
                acc->mismatches++;
        }
        if (++j == steps)
            break;
        int t = __builtin_ctzll(j);
        uint32_t bit = 1u << t;
        const int8_t *dl = T->delta[t];
        if (mask & bit) {
            w0 = v16_sub(w0, v16_load(dl));
            w1 = v16_sub(w1, v16_load(dl + 16));
            L -= T->srow[t];
        } else {
            w0 = v16_add(w0, v16_load(dl));
            w1 = v16_add(w1, v16_load(dl + 16));
            L += T->srow[t];
        }
        mask ^= bit;
    }
}

static void scan_small(const Tables *T, Acc *acc, int keep, int check)
{
    if (check)
        run_chunk(T, T->N, 0u, acc, 1, keep);
    else
        run_chunk(T, T->N, 0u, acc, 0, keep);
}

/* n = 5, chunks [c0, c1) of the 256 chunks, in parallel. */
static void scan_five(const Tables *T, Acc *acc, int c0, int c1)
{
#pragma omp parallel
    {
        Acc local;
        acc_init(&local);
#pragma omp for schedule(dynamic, 1)
        for (int c = c0; c < c1; c++)
            run_chunk(T, LOW_BITS, (uint32_t)c << LOW_BITS, &local, 0, 1);
#pragma omp critical
        acc_merge(acc, &local);
    }
}

static int cmp_u32(const void *a, const void *b)
{
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

/* ------------------------------------------------------------------ */
/* D(4,3) and D(5,3) classes                                          */
/* ------------------------------------------------------------------ */

typedef struct {
    int8_t key[10]; /* W(S) for |S| = 3, S ascending */
    uint32_t mask;
    int L, E;       /* numerators over 2^n */
} Mem;

static int g_keylen;

static int cmp_mem(const void *a, const void *b)
{
    const Mem *x = a, *y = b;
    int c = memcmp(x->key, y->key, (size_t)g_keylen);
    if (c)
        return c;
    return (x->mask > y->mask) - (x->mask < y->mask);
}

/* Sort the members by (degree-3 coefficients, mask); return the class count
 * and fill cstart[0..ncls] if cstart is not NULL. */
static size_t build_classes(const Tables *T, const uint32_t *masks, size_t m,
                            Mem *mem, size_t *cstart)
{
    int P3[10], np3 = 0;
    for (int S = 0; S < T->N; S++)
        if (__builtin_popcount((unsigned)S) == 3)
            P3[np3++] = S;
    g_keylen = np3;
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < m; i++) {
        int8_t W[32];
        walsh_direct(T, masks[i], W);
        memset(mem[i].key, 0, sizeof mem[i].key);
        for (int q = 0; q < np3; q++)
            mem[i].key[q] = W[P3[q]];
        mem[i].mask = masks[i];
        int L = 0;
        for (int b = 0; b < T->n; b++)
            L += W[1u << b];
        mem[i].L = L;
        mem[i].E = W[0];
    }
    qsort(mem, m, sizeof *mem, cmp_mem);
    size_t ncls = 0;
    for (size_t i = 0; i < m; i++)
        if (i == 0 || memcmp(mem[i].key, mem[i - 1].key, (size_t)np3) != 0) {
            if (cstart)
                cstart[ncls] = i;
            ncls++;
        }
    if (cstart)
        cstart[ncls] = m;
    return ncls;
}

/* ------------------------------------------------------------------ */
/* T2: 64-point and 128-point transforms                               */
/* ------------------------------------------------------------------ */

/* bit i of v goes to bit 2i */
static inline uint64_t spread32(uint32_t v)
{
    uint64_t x = v;
    x = (x | (x << 16)) & 0x0000FFFF0000FFFFULL;
    x = (x | (x << 8)) & 0x00FF00FF00FF00FFULL;
    x = (x | (x << 4)) & 0x0F0F0F0F0F0F0F0FULL;
    x = (x | (x << 2)) & 0x3333333333333333ULL;
    x = (x | (x << 1)) & 0x5555555555555555ULL;
    return x;
}

/* Truth table on n + 1 variables whose restriction to x_{n+1} = -1 is g and
 * to x_{n+1} = +1 is h; x_{n+1} is bit 0 of the point index. */
static inline uint64_t join32(uint32_t g, uint32_t h)
{
    return spread32(g) | (spread32(h) << 1);
}

/* W(S) = sum_t f(t) chi_S(t) on 6 variables, by the fast transform. The
 * butterflies give F(S) = sum_t f(t) (-1)^{|S & t|}; since a 1 bit means
 * x = +1, chi_S(t) = (-1)^{|S|} (-1)^{|S & t|}. */
static inline void wht64(uint64_t m, int W[64])
{
    int v[64];
    for (int t = 0; t < 64; t++)
        v[t] = (m >> t & 1u) ? 1 : -1;
    for (int h = 1; h < 64; h <<= 1)
        for (int i = 0; i < 64; i += 2 * h)
            for (int j = i; j < i + h; j++) {
                int a = v[j], b = v[j + h];
                v[j] = a + b;
                v[j + h] = a - b;
            }
    for (int S = 0; S < 64; S++)
        W[S] = (__builtin_popcount((unsigned)S) & 1) ? -v[S] : v[S];
}

static inline int degree64(const int W[64])
{
    int d = 0;
    for (int S = 0; S < 64; S++)
        if (W[S] != 0 && __builtin_popcount((unsigned)S) > d)
            d = __builtin_popcount((unsigned)S);
    return d;
}

static int P3_6[20];

static void init_p3_6(void)
{
    int q = 0;
    for (int S = 0; S < 64; S++)
        if (__builtin_popcount((unsigned)S) == 3)
            P3_6[q++] = S;
}

/* Base-9 code of the degree-3 coefficients W(S)/16 in {-4..4}. With drop,
 * only S on the first five variables (bit 0, i.e. x_6, clear) are used. A
 * coefficient that is not a multiple of 16 in [-64, 64] sets *gridfail. */
static inline uint64_t code3(const int W[64], int drop, int *gridfail)
{
    uint64_t key = 0;
    for (int q = 0; q < 20; q++) {
        int S = P3_6[q];
        if (drop && (S & 1))
            continue;
        int w = W[S];
        if (w % 16 != 0 || w < -64 || w > 64) {
            *gridfail = 1;
            w = 0;
        }
        key = key * 9u + (uint64_t)(w / 16 + 4);
    }
    return key;
}

typedef struct {
    uint64_t bucket;
    uint64_t payload; /* i:20 | j:20 | a+2048:12 | b+2048:12 */
} Rec;

static inline uint64_t pack(uint64_t i, uint64_t j, int a, int b)
{
    return (i << 44) | (j << 24) | ((uint64_t)(a + 2048) << 12) | (uint64_t)(b + 2048);
}
static inline uint32_t un_i(uint64_t p) { return (uint32_t)(p >> 44); }
static inline uint32_t un_j(uint64_t p) { return (uint32_t)(p >> 24 & 0xFFFFFu); }
static inline int un_a(uint64_t p) { return (int)(p >> 12 & 0xFFFu) - 2048; }
static inline int un_b(uint64_t p) { return (int)(p & 0xFFFu) - 2048; }

static void radix_sort(Rec *a, Rec *tmp, size_t n)
{
    size_t *cnt = xmalloc(65536 * sizeof *cnt);
    Rec *src = a, *dst = tmp;
    for (int pass = 0; pass < 4; pass++) {
        int sh = 16 * pass;
        memset(cnt, 0, 65536 * sizeof *cnt);
        for (size_t i = 0; i < n; i++)
            cnt[src[i].bucket >> sh & 0xFFFFu]++;
        size_t s = 0;
        for (size_t k = 0; k < 65536; k++) {
            size_t c = cnt[k];
            cnt[k] = s;
            s += c;
        }
        for (size_t i = 0; i < n; i++)
            dst[cnt[src[i].bucket >> sh & 0xFFFFu]++] = src[i];
        Rec *t = src;
        src = dst;
        dst = t;
    }
    /* four passes: the sorted data is back in a */
    free(cnt);
}

/* 7-variable truth table (lo: points 0..63, hi: points 64..127) whose
 * restrictions to x_7 = -1 and x_7 = +1 are the 6-variable tables g and h. */
static void join64(uint64_t g, uint64_t h, uint64_t *lo, uint64_t *hi)
{
    *lo = join32((uint32_t)g, (uint32_t)h);
    *hi = join32((uint32_t)(g >> 32), (uint32_t)(h >> 32));
}

/* direct 128-point Walsh transform from the definition */
static void walsh128(uint64_t lo, uint64_t hi, int W[128])
{
    for (int S = 0; S < 128; S++) {
        int acc = 0;
        for (int t = 0; t < 128; t++) {
            int bit = t < 64 ? (int)(lo >> t & 1u) : (int)(hi >> (t - 64) & 1u);
            acc += (bit ? 1 : -1) * chi_lit(7, (uint64_t)S, (uint64_t)t);
        }
        W[S] = acc;
    }
}

static uint64_t xorshift(uint64_t *s)
{
    uint64_t x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return *s = x;
}

/* ------------------------------------------------------------------ */
/* compute mode                                                       */
/* ------------------------------------------------------------------ */

static int mode_compute(int drop)
{
    double t0 = now();
    init_p3_6();
    printf("{\"mode\":\"compute\",\"bucket_key_drop\":%s,\"T1\":[", drop ? "true" : "false");

    uint32_t *keep4 = NULL, *keep5 = NULL;
    size_t nkeep4 = 0, nkeep5 = 0;
    for (int n = 1; n <= 5; n++) {
        Tables T;
        tables_init(&T, n);
        Acc acc;
        acc_init(&acc);
        double ts = now();
        if (n < 5)
            scan_small(&T, &acc, n == 4, 0);
        else
            scan_five(&T, &acc, 0, 1 << CHUNK_BITS);
        fprintf(stderr, "[timing] T1 scan n=%d: %.2f s\n", n, now() - ts);
        uint64_t total = 0;
        for (int d = 0; d <= n; d++)
            total += acc.count[d];
        printf("%s{\"n\":%d,\"total\":%llu,\"degrees\":[", n > 1 ? "," : "", n,
               (unsigned long long)total);
        for (int d = 0; d <= n; d++) {
            printf("%s{\"d\":%d,\"count\":%llu,\"maxLnum\":%d,\"witness\":%u}",
                   d ? "," : "", d, (unsigned long long)acc.count[d],
                   acc.count[d] ? acc.maxL[d] : 0, acc.count[d] ? acc.wit[d] : 0u);
        }
        printf("]}");
        if (n == 4) {
            keep4 = acc.keep;
            nkeep4 = acc.nkeep;
        } else if (n == 5) {
            keep5 = acc.keep;
            nkeep5 = acc.nkeep;
        } else {
            free(acc.keep);
        }
    }
    printf("]");

    /* D(4,3): classes by the four degree-3 coefficients (reported only). */
    {
        Tables T4;
        tables_init(&T4, 4);
        qsort(keep4, nkeep4, sizeof *keep4, cmp_u32);
        Mem *mem4 = xmalloc(nkeep4 * sizeof *mem4);
        size_t ncls4 = build_classes(&T4, keep4, nkeep4, mem4, NULL);
        printf(",\"D43\":{\"count\":%zu,\"classes\":%zu}", nkeep4, ncls4);
        free(mem4);
        free(keep4);
    }

    /* D(5,3): classes by the ten degree-3 coefficients. */
    Tables T5;
    tables_init(&T5, 5);
    double ts = now();
    qsort(keep5, nkeep5, sizeof *keep5, cmp_u32);
    size_t m = nkeep5;
    if (m >= (1u << 20)) {
        fprintf(stderr, "f192: |D(5,3)| = %zu does not fit the 20-bit packing\n", m);
        return 2;
    }
    Mem *mem = xmalloc(m * sizeof *mem);
    size_t *cstart = xmalloc((m + 1) * sizeof *cstart);
    size_t ncls = build_classes(&T5, keep5, m, mem, cstart);
    free(keep5);
    int maxL53 = INT_MIN, maxLE53 = INT_MIN;
    for (size_t i = 0; i < m; i++) {
        if (mem[i].L > maxL53)
            maxL53 = mem[i].L;
        if (mem[i].L + mem[i].E > maxLE53)
            maxLE53 = mem[i].L + mem[i].E;
    }
    printf(",\"D53\":{\"count\":%zu,\"classes\":%zu,\"maxLnum\":%d,\"maxLplusEnum\":%d,\"den\":32}",
           m, ncls, maxL53, maxLE53);

    /* D(6,3): every ordered pair inside a class, verified by its own
     * 64-point transform. */
    uint64_t *off = xmalloc((ncls + 1) * sizeof *off);
    off[0] = 0;
    for (size_t c = 0; c < ncls; c++) {
        uint64_t sz = cstart[c + 1] - cstart[c];
        off[c + 1] = off[c] + sz * sz;
    }
    size_t total = (size_t)off[ncls];
    Rec *rec = xmalloc(total * sizeof *rec);
    uint64_t degfail = 0, gridfail = 0;
    int bestL = INT_MIN;
    uint64_t bestL_mask = UINT64_MAX;
#pragma omp parallel
    {
        uint64_t ldeg = 0, lgrid = 0;
        int lbest = INT_MIN;
        uint64_t lbest_mask = UINT64_MAX;
#pragma omp for schedule(dynamic, 16)
        for (size_t c = 0; c < ncls; c++) {
            uint64_t pos = off[c];
            for (size_t i = cstart[c]; i < cstart[c + 1]; i++)
                for (size_t j = cstart[c]; j < cstart[c + 1]; j++) {
                    uint64_t m64 = join32(mem[i].mask, mem[j].mask);
                    int W[64];
                    wht64(m64, W);
                    if (degree64(W) > 3)
                        ldeg++;
                    int L = W[32] + W[16] + W[8] + W[4] + W[2] + W[1];
                    int E = W[0];
                    int gf = 0;
                    uint64_t bucket = code3(W, drop, &gf);
                    lgrid += (uint64_t)gf;
                    if (L > lbest || (L == lbest && m64 < lbest_mask)) {
                        lbest = L;
                        lbest_mask = m64;
                    }
                    rec[pos].bucket = bucket;
                    rec[pos].payload = pack(i, j, L - E, L + E);
                    pos++;
                }
        }
#pragma omp critical
        {
            degfail += ldeg;
            gridfail += lgrid;
            if (lbest > bestL || (lbest == bestL && lbest_mask < bestL_mask)) {
                bestL = lbest;
                bestL_mask = lbest_mask;
            }
        }
    }
    fprintf(stderr, "[timing] D(6,3) build (%zu members): %.2f s\n", total, now() - ts);

    /* Completeness probe: pairs from different D(5,3) classes. */
    uint32_t *cls = xmalloc(m * sizeof *cls);
    for (size_t c = 0; c < ncls; c++)
        for (size_t i = cstart[c]; i < cstart[c + 1]; i++)
            cls[i] = (uint32_t)c;
    uint64_t seed = 0x9E3779B97F4A7C15ULL, cross_bad = 0, cross_done = 0;
    while (cross_done < CROSS_SAMPLES) {
        size_t i = (size_t)(xorshift(&seed) % m), j = (size_t)(xorshift(&seed) % m);
        if (cls[i] == cls[j])
            continue;
        int W[64];
        wht64(join32(mem[i].mask, mem[j].mask), W);
        if (degree64(W) <= 3)
            cross_bad++;
        cross_done++;
    }
    free(cls);

    /* Group D(6,3) by the bucket key; A(7,3) by Lemma 6. */
    ts = now();
    Rec *tmp = xmalloc(total * sizeof *tmp);
    radix_sort(rec, tmp, total);
    free(tmp);
    size_t ng = 0;
    for (size_t r = 0; r < total; r++)
        if (r == 0 || rec[r].bucket != rec[r - 1].bucket)
            ng++;
    size_t *gstart = xmalloc((ng + 1) * sizeof *gstart);
    ng = 0;
    for (size_t r = 0; r < total; r++)
        if (r == 0 || rec[r].bucket != rec[r - 1].bucket)
            gstart[ng++] = r;
    gstart[ng] = total;

    int best = INT_MIN, maxb_all = INT_MIN;
    size_t best_g = SIZE_MAX, best_ra = 0, best_rb = 0;
    uint64_t inv_fail = 0, grid2 = 0;
#pragma omp parallel
    {
        int lbest = INT_MIN, lmaxb = INT_MIN;
        size_t lg = SIZE_MAX, lra = 0, lrb = 0;
        uint64_t linv = 0, lgrid = 0;
#pragma omp for schedule(dynamic, 1024)
        for (size_t g = 0; g < ng; g++) {
            int ma = INT_MIN, mb = INT_MIN;
            size_t ra = 0, rb = 0;
            uint64_t full0 = 0;
            for (size_t r = gstart[g]; r < gstart[g + 1]; r++) {
                uint64_t p = rec[r].payload;
                int a = un_a(p), b = un_b(p);
                if (a > ma) {
                    ma = a;
                    ra = r;
                }
                if (b > mb) {
                    mb = b;
                    rb = r;
                }
                /* Lemma 6 hypothesis: all members of a group share the
                 * twenty degree-3 coefficients, recomputed from the table. */
                int W[64], gf = 0;
                wht64(join32(mem[un_i(p)].mask, mem[un_j(p)].mask), W);
                uint64_t full = code3(W, 0, &gf);
                lgrid += (uint64_t)gf;
                if (r == gstart[g])
                    full0 = full;
                else if (full != full0)
                    linv++;
            }
            if (mb > lmaxb)
                lmaxb = mb;
            if (ma + mb > lbest || (ma + mb == lbest && g < lg)) {
                lbest = ma + mb;
                lg = g;
                lra = ra;
                lrb = rb;
            }
        }
#pragma omp critical
        {
            inv_fail += linv;
            grid2 += lgrid;
            if (lmaxb > maxb_all)
                maxb_all = lmaxb;
            if (lbest > best || (lbest == best && lg < best_g)) {
                best = lbest;
                best_g = lg;
                best_ra = lra;
                best_rb = lrb;
            }
        }
    }
    fprintf(stderr, "[timing] D(6,3) grouping (%zu groups): %.2f s\n", ng, now() - ts);

    /* The attaining member of D(7,3): f_- = argmax (L - E), f_+ = argmax (L + E). */
    uint64_t gm = join32(mem[un_i(rec[best_ra].payload)].mask, mem[un_j(rec[best_ra].payload)].mask);
    uint64_t gp = join32(mem[un_i(rec[best_rb].payload)].mask, mem[un_j(rec[best_rb].payload)].mask);
    uint64_t lo, hi;
    join64(gm, gp, &lo, &hi);
    int W7[128];
    walsh128(lo, hi, W7);
    int deg7 = 0, L7 = 0;
    for (int S = 0; S < 128; S++)
        if (W7[S] != 0 && __builtin_popcount((unsigned)S) > deg7)
            deg7 = __builtin_popcount((unsigned)S);
    for (int b = 0; b < 7; b++)
        L7 += W7[1 << b];

    printf(",\"D63\":{\"count\":%zu,\"degree_failures\":%llu,\"grid_failures\":%llu,"
           "\"maxLnum\":%d,\"den\":64,\"witness\":\"%016llx\","
           "\"cross_class_samples\":%llu,\"cross_class_degree_le3\":%llu,"
           "\"key_coefficients\":%d,\"groups\":%zu,\"group_invariant_failures\":%llu,"
           "\"group_grid_failures\":%llu,\"A73num\":%d,\"A73den\":128,"
           "\"lemma7_maxLplusEnum\":%d,"
           "\"A73_witness\":{\"minus\":\"%016llx\",\"plus\":\"%016llx\","
           "\"table\":\"%016llx%016llx\",\"degree\":%d,\"Lnum\":%d,\"den\":128}}",
           total, (unsigned long long)degfail, (unsigned long long)gridfail, bestL,
           (unsigned long long)bestL_mask, (unsigned long long)cross_done,
           (unsigned long long)cross_bad, drop ? 10 : 20, ng,
           (unsigned long long)inv_fail, (unsigned long long)grid2, best, maxb_all,
           (unsigned long long)gm, (unsigned long long)gp, (unsigned long long)hi,
           (unsigned long long)lo, deg7, L7);
    printf("}\n");
    free(gstart);
    free(rec);
    free(off);
    free(cstart);
    free(mem);
    fprintf(stderr, "[timing] compute total: %.2f s\n", now() - t0);
    return 0;
}

/* ------------------------------------------------------------------ */
/* cube mode                                                          */
/* ------------------------------------------------------------------ */

static int g_cols;

static int cmp_rows(const void *x, const void *y)
{
    const int *a = x, *b = y;
    for (int c = 0; c < g_cols; c++)
        if (a[c] != b[c])
            return a[c] < b[c] ? -1 : 1;
    return 0;
}

static int mode_cube(int nmax)
{
    double t0 = now();
    if (nmax < 1 || nmax > 16) {
        fprintf(stderr, "f192: cube NMAX must be in 1..16\n");
        return 2;
    }
    printf("{\"mode\":\"cube\",\"nmax\":%d,\"cube\":[", nmax);
    for (int n = 1; n <= nmax; n++) {
        long N = 1L << n;
        int cols = n + 2; /* s, e_0, ..., e_n */
        int *rows = xmalloc((size_t)N * (size_t)cols * sizeof *rows);
#pragma omp parallel for schedule(static)
        for (long t = 0; t < N; t++) {
            int *r = rows + t * cols;
            int x[16], s = 0;
            for (int b = 0; b < n; b++) {
                x[b] = (t >> b & 1) ? 1 : -1;
                s += x[b];
            }
            r[0] = s;
            for (int k = 0; k <= n; k++)
                r[1 + k] = 0;
            for (long S = 0; S < N; S++) {
                int p = 1, k = 0;
                for (int b = 0; b < n; b++)
                    if (S >> b & 1) {
                        p *= x[b];
                        k++;
                    }
                r[1 + k] += p;
            }
        }
        g_cols = cols;
        qsort(rows, (size_t)N, (size_t)cols * sizeof *rows, cmp_rows);
        printf("%s{\"n\":%d,\"points\":%ld,\"rows\":[", n > 1 ? "," : "", n, N);
        int first = 1;
        for (long t = 0; t < N;) {
            long u = t;
            while (u < N && memcmp(rows + u * cols, rows + t * cols, (size_t)cols * sizeof *rows) == 0)
                u++;
            printf("%s[%ld", first ? "" : ",", u - t);
            for (int c = 0; c < cols; c++)
                printf(",%d", rows[t * cols + c]);
            printf("]");
            first = 0;
            t = u;
        }
        printf("]}");
        free(rows);
    }
    printf("]}\n");
    fprintf(stderr, "[timing] cube n<=%d: %.2f s\n", nmax, now() - t0);
    return 0;
}

/* ------------------------------------------------------------------ */
/* selftest and timing                                                */
/* ------------------------------------------------------------------ */

static int mode_selftest(void)
{
    fprintf(stderr, "selftest: vector path %s\n", F192_VECTOR);
    int bad = 0;
    init_p3_6();
    for (int n = 1; n <= 4; n++) {
        Tables T;
        tables_init(&T, n);
        Acc acc;
        acc_init(&acc);
        scan_small(&T, &acc, 0, 1);
        uint64_t total = 0;
        for (int d = 0; d <= n; d++)
            total += acc.count[d];
        if (acc.mismatches || total != ((uint64_t)1 << T.N)) {
            fprintf(stderr, "selftest: n=%d incremental scan mismatch\n", n);
            bad = 1;
        }
        free(acc.keep);
    }
    {
        Tables T;
        tables_init(&T, 5);
        const uint32_t starts[4] = {0u, 0x12340000u, 0xA5A50000u, 0xFFFF0000u};
        for (int s = 0; s < 4; s++) {
            Acc acc;
            acc_init(&acc);
            run_chunk(&T, 16, starts[s], &acc, 1, 0);
            if (acc.mismatches) {
                fprintf(stderr, "selftest: n=5 slice %08x mismatch\n", starts[s]);
                bad = 1;
            }
            free(acc.keep);
        }
    }
    uint64_t seed = 12345;
    for (int r = 0; r < 20000; r++) {
        uint64_t m = xorshift(&seed);
        uint32_t g = (uint32_t)m, h = (uint32_t)(m >> 32);
        uint64_t j = join32(g, h), naive = 0;
        for (int t = 0; t < 32; t++)
            naive |= ((uint64_t)(g >> t & 1u) << (2 * t)) | ((uint64_t)(h >> t & 1u) << (2 * t + 1));
        if (j != naive) {
            fprintf(stderr, "selftest: join32 mismatch\n");
            bad = 1;
            break;
        }
        int W[64];
        wht64(m, W);
        for (int S = 0; S < 64; S++) {
            int acc = 0;
            for (int t = 0; t < 64; t++)
                acc += ((m >> t & 1u) ? 1 : -1) * chi_lit(6, (uint64_t)S, (uint64_t)t);
            if (acc != W[S]) {
                fprintf(stderr, "selftest: wht64 mismatch\n");
                bad = 1;
                r = 20000;
                break;
            }
        }
    }
    /* restriction check: the x_6 = -1 half of join32(g, h) has spectrum of g */
    {
        Tables T;
        tables_init(&T, 5);
        uint64_t m = 0x0123456789ABCDEFULL;
        uint32_t g = (uint32_t)m, h = (uint32_t)(m >> 32);
        int W[64];
        int8_t Wg[32], Wh[32];
        wht64(join32(g, h), W);
        walsh_direct(&T, g, Wg);
        walsh_direct(&T, h, Wh);
        for (int S = 0; S < 32; S++) {
            /* S on x_1..x_5 is bit-shifted by one in the 6-variable index */
            if (W[S << 1] != Wg[S] + Wh[S]) {
                fprintf(stderr, "selftest: Lemma 6 coefficient identity (sum) failed\n");
                bad = 1;
            }
            if (W[(S << 1) | 1] != Wh[S] - Wg[S]) {
                fprintf(stderr, "selftest: Lemma 6 coefficient identity (difference) failed\n");
                bad = 1;
            }
        }
    }
    printf("{\"mode\":\"selftest\",\"ok\":%s}\n", bad ? "false" : "true");
    return bad ? 1 : 0;
}

static int mode_time_slice(int k)
{
    if (k < 1 || k > (1 << CHUNK_BITS)) {
        fprintf(stderr, "f192: K must be in 1..256\n");
        return 2;
    }
    Tables T;
    tables_init(&T, 5);
    Acc acc;
    acc_init(&acc);
    double ts = now();
    scan_five(&T, &acc, 0, k);
    double el = now() - ts;
    fprintf(stderr, "[timing] %d of 256 chunks (%d threads): %.2f s; full n=5 scan ~ %.1f s\n", k,
            omp_get_max_threads(), el, el * 256.0 / k);
    printf("{\"mode\":\"time-slice\",\"chunks\":%d}\n", k);
    free(acc.keep);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && strcmp(argv[1], "compute") == 0) {
        int drop = 0;
        for (int i = 2; i < argc; i++) {
            if (strcmp(argv[i], "--bucket-key-drop") == 0)
                drop = 1;
            else {
                fprintf(stderr, "f192: unknown option %s\n", argv[i]);
                return 2;
            }
        }
        return mode_compute(drop);
    }
    if (argc == 3 && strcmp(argv[1], "cube") == 0)
        return mode_cube(atoi(argv[2]));
    if (argc == 2 && strcmp(argv[1], "selftest") == 0)
        return mode_selftest();
    if (argc == 3 && strcmp(argv[1], "time-slice") == 0)
        return mode_time_slice(atoi(argv[2]));
    fprintf(stderr, "usage: f192 compute [--bucket-key-drop] | cube NMAX | selftest | time-slice K\n");
    return 2;
}
