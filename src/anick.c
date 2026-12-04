/****************************************************************************
**
**  anick.c  --  GAP kernel module: the differentials of the Anick resolution
**               of a finite group given by a polycyclic generating sequence.
**
**  Provides the GAP function
**
**      ANICK_RESOLUTION_C( gentab, rel, inv, N, p )
**
**  gentab : list of length |G|; gentab[g][j] = index of elts[g]*f_j, where
**           f_1..f_k is the pcgs and elts[m] = f_1^e_1 ... f_k^e_k with
**           m-1 = sum e_i w_i,  w_k = 1,  w_i = w_{i+1} r_{i+1}
**           (so elts[1] is the identity).
**  rel    : relative orders r_1..r_k of the pcgs.
**  inv    : inv[g] = index of elts[g]^-1.
**  N      : top degree.
**  p      : 0 (coefficients in Z) or an integer M > 1 (coefficients in
**           Z/MZ).  No division is ever needed, so for any M the result is
**           the reduction mod M of the integral differentials.  With
**           M = p^(v+1), |G|_p = p^v, this gives the p-part of H_n(G,Z)
**           exactly, and the coefficients cannot overflow (useful for a
**           pcgs with composite relative orders).
**
**  Returns a list D of length N; D[n][j] is the boundary of the j-th free
**  generator in degree n, as a list of triples [i, g, c] meaning
**  c * elts[g] * e_i  (left action, as in HAP), sorted, each [i,g] at most
**  once, c <> 0 (in [1..M-1] when M > 0).  This is the format of the
**  optional HAP component R!.boundarySorted.
**
**  Algorithm (as in ResolutionAnick in GAP, and in Perseus 6):
**  tips f_i^{r_i} and f_j f_i (j > i); n-chains = non-increasing letter
**  sequences, stored as a tree (parent chain + last segment).  With right
**  modules P_n = Z[chains_n] (x) ZG:
**      d_1(f_j)       = () (x) f_j - () (x) 1
**      d_{n+1}(c . t) = c (x) t - h( d_n(c) . t )
**      h(c (x) g)     = (cs) (x) u - h( d(cs).u - c (x) g )  if g = s u
**                       extends c, and 0 otherwise,
**  h memoised on the monomials c (x) g.  The left-action output uses
**  c (x) g  <->  g^-1 . e_c.
**
**  Over Z the coefficients are 64-bit integers with overflow checks; an
**  overflow raises a GAP error (use the GAP version of ResolutionAnick then).
**  For |G| <= 4096 a full multiplication table is built (4|G|^2 bytes);
**  for larger groups products are computed from gentab on the fly.
**
**  BUILD   gac -d -o anick.so anick.c        (gac is in the GAP root dir)
**  LOAD    LoadDynamicModule("/path/to/anick.so");   then  Read("anick.g");
**          ResolutionAnick then uses this function automatically.
**
****************************************************************************/

#include "gap_all.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct { uint64_t key; int64_t c; } Term;
typedef struct { int64_t len; Term *t; } Vec;

/* growable array of terms */
typedef struct { Term *t; int64_t len, cap; } TBuf;
static void tb_push(TBuf *b, uint64_t key, int64_t c)
{
    if (b->len == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 64;
        b->t = (Term *)realloc(b->t, b->cap * sizeof(Term));
        if (!b->t) abort();
    }
    b->t[b->len].key = key; b->t[b->len].c = c; b->len++;
}

/* open-addressing hash map  uint64 key -> int32 value */
typedef struct { uint64_t *keys; int32_t *vals; uint8_t *used; int64_t cap, n; } HMap;
static void hm_init(HMap *h, int64_t cap)
{
    h->cap = 16; while (h->cap < 2 * cap) h->cap *= 2;
    h->keys = (uint64_t *)malloc(h->cap * sizeof(uint64_t));
    h->vals = (int32_t *)malloc(h->cap * sizeof(int32_t));
    h->used = (uint8_t *)calloc(h->cap, 1);
    h->n = 0;
}
static inline uint64_t hm_hash(uint64_t x)
{
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x;
}
static int32_t *hm_find(HMap *h, uint64_t key)          /* NULL if absent */
{
    uint64_t i = hm_hash(key) & (h->cap - 1);
    while (h->used[i]) {
        if (h->keys[i] == key) return &h->vals[i];
        i = (i + 1) & (h->cap - 1);
    }
    return NULL;
}
static void hm_put(HMap *h, uint64_t key, int32_t val);
static void hm_grow(HMap *h)
{
    HMap g; int64_t i;
    g.cap = 2 * h->cap; g.n = 0;
    g.keys = (uint64_t *)malloc(g.cap * sizeof(uint64_t));
    g.vals = (int32_t *)malloc(g.cap * sizeof(int32_t));
    g.used = (uint8_t *)calloc(g.cap, 1);
    for (i = 0; i < h->cap; i++) if (h->used[i]) hm_put(&g, h->keys[i], h->vals[i]);
    free(h->keys); free(h->vals); free(h->used); *h = g;
}
static void hm_put(HMap *h, uint64_t key, int32_t val)
{
    uint64_t i;
    if (2 * (h->n + 1) > h->cap) hm_grow(h);
    i = hm_hash(key) & (h->cap - 1);
    while (h->used[i]) {
        if (h->keys[i] == key) { h->vals[i] = val; return; }
        i = (i + 1) & (h->cap - 1);
    }
    h->used[i] = 1; h->keys[i] = key; h->vals[i] = val; h->n++;
}
static void hm_free(HMap *h) { free(h->keys); free(h->vals); free(h->used); }

/* the whole computation */
typedef struct {
    int64_t ord, k, N, p;
    int64_t *rel, *w;
    int32_t *gentab;      /* ord x k, 0-based */
    int32_t *table;       /* ord x ord or NULL */
    int32_t *inv, *firstL, *firstE;
    /* chains, degrees 0..N */
    int64_t *nch;
    int32_t **parent, **seg, **lastL, **lastR, **child;
    /* differentials d[n][c], n = 1..N */
    Vec **d;
    /* memoised homotopy h_n, n = 0..N-2 */
    HMap *memo;
    Vec **pool; int64_t *poolLen, *poolCap;
    int overflow;
} Ctx;

static inline int32_t mult(Ctx *X, int32_t a, int32_t b)
{
    int64_t i, e;
    if (X->table) return X->table[(int64_t)a * X->ord + b];
    for (i = 0; i < X->k; i++) {                  /* b = f_1^e_1 ... f_k^e_k */
        e = (b / X->w[i]) % X->rel[i];
        while (e-- > 0) a = X->gentab[(int64_t)a * X->k + i];
    }
    return a;
}

static inline int64_t addc(Ctx *X, int64_t a, int64_t b)
{
    int64_t r;
    if (X->p) { r = (a + b) % X->p; return r < 0 ? r + X->p : r; }
    if (__builtin_add_overflow(a, b, &r)) { X->overflow = 1; return 0; }
    return r;
}
static inline int64_t mulc(Ctx *X, int64_t a, int64_t b)
{
    int64_t r;
    if (X->p) { r = (int64_t)(((__int128)a * b) % X->p); return r < 0 ? r + X->p : r; }
    if (__builtin_mul_overflow(a, b, &r)) { X->overflow = 1; return 0; }
    return r;
}
static inline int64_t negc(Ctx *X, int64_t a)
{
    if (X->p) return a ? X->p - a : 0;
    if (a == INT64_MIN) { X->overflow = 1; return 0; }
    return -a;
}

static int cmp_term(const void *x, const void *y)
{
    uint64_t a = ((const Term *)x)->key, b = ((const Term *)y)->key;
    return (a > b) - (a < b);
}

/* sort, merge equal keys, drop zeros; returns a new vector */
static Vec normalize(Ctx *X, Term *t, int64_t len)
{
    Vec v; int64_t i, j;
    v.len = 0; v.t = NULL;
    if (len == 0) return v;
    qsort(t, len, sizeof(Term), cmp_term);
    v.t = (Term *)malloc(len * sizeof(Term));
    for (i = 0; i < len; ) {
        uint64_t key = t[i].key; int64_t c = 0;
        for (j = i; j < len && t[j].key == key; j++) c = addc(X, c, t[j].c);
        if (X->p) { c %= X->p; if (c < 0) c += X->p; }
        if (c != 0) { v.t[v.len].key = key; v.t[v.len].c = c; v.len++; }
        i = j;
    }
    return v;
}

/* v . u (right action); keys stay distinct, so only a sort is needed */
static Vec rmul(Ctx *X, const Vec *v, int32_t u)
{
    Vec r; int64_t i;
    r.len = v->len; r.t = r.len ? (Term *)malloc(r.len * sizeof(Term)) : NULL;
    for (i = 0; i < v->len; i++) {
        uint64_t c = v->t[i].key / X->ord; int32_t g = (int32_t)(v->t[i].key % X->ord);
        r.t[i].key = c * X->ord + mult(X, g, u); r.t[i].c = v->t[i].c;
    }
    if (r.len > 1) qsort(r.t, r.len, sizeof(Term), cmp_term);
    return r;
}

/* does c (x) g (c of degree n) extend to a chain?  -> child chain ch and u */
static int ext(Ctx *X, int64_t n, int64_t c, int32_t g, int32_t *ch, int32_t *u)
{
    int64_t j, s, L, R, t;
    if (g == 0) return 0;
    j = X->firstL[g]; s = X->firstE[g];
    L = X->lastL[n][c]; R = X->lastR[n][c];
    if (j < L) t = 1;
    else if (j == L && R + s >= X->rel[j]) t = X->rel[j] - R;
    else return 0;
    *ch = X->child[n][c * X->k + j];
    *u = g - (int32_t)(t * X->w[j]);
    return 1;
}

static int32_t pool_store(Ctx *X, int64_t n, Vec v)
{
    if (X->poolLen[n] == X->poolCap[n]) {
        X->poolCap[n] = X->poolCap[n] ? 2 * X->poolCap[n] : 1024;
        X->pool[n] = (Vec *)realloc(X->pool[n], X->poolCap[n] * sizeof(Vec));
        if (!X->pool[n]) abort();
    }
    X->pool[n][X->poolLen[n]] = v;
    return (int32_t)(X->poolLen[n]++);
}

typedef struct { uint64_t key, lead; Vec D; int64_t pos; } Frame;

/* h_n on the monomial with key k0: index into pool[n]; iterative.
   Returns -1 on error (non-termination or bad leading coefficient). */
static int32_t hom(Ctx *X, int64_t n, uint64_t k0)
{
    HMap *mm = &X->memo[n];
    int32_t *f = hm_find(mm, k0);
    Frame *st = NULL; int64_t sp = 0, scap = 0;
    if (f) return *f;

#define OPEN(K, PUSHED) do {                                                   \
    uint64_t K_ = (K); int64_t c_ = K_ / X->ord; int32_t g_ = (int32_t)(K_ % X->ord); \
    int32_t ch_, u_; int64_t i_, at_ = -1; Frame fr_;                          \
    PUSHED = 0;                                                                \
    if (!ext(X, n, c_, g_, &ch_, &u_)) {                                       \
        Vec z_; z_.len = 0; z_.t = NULL; hm_put(mm, K_, pool_store(X, n, z_)); \
    } else {                                                                   \
        fr_.key = K_; fr_.lead = (uint64_t)ch_ * X->ord + u_; fr_.pos = 0;     \
        fr_.D = rmul(X, &X->d[n + 1][ch_], u_);                                \
        for (i_ = 0; i_ < fr_.D.len; i_++) if (fr_.D.t[i_].key == K_) { at_ = i_; break; } \
        if (at_ < 0 || fr_.D.t[at_].c != 1) { free(fr_.D.t); goto fail; }      \
        memmove(fr_.D.t + at_, fr_.D.t + at_ + 1, (fr_.D.len - at_ - 1) * sizeof(Term)); \
        fr_.D.len--;                                                           \
        hm_put(mm, K_, -1);                                                    \
        if (sp == scap) { scap = scap ? 2 * scap : 64; st = (Frame *)realloc(st, scap * sizeof(Frame)); } \
        st[sp++] = fr_; PUSHED = 1;                                            \
    } } while (0)

    {
        int pushed;
        OPEN(k0, pushed);
        if (!pushed) { free(st); return *hm_find(mm, k0); }
    }
    while (sp > 0) {
        int pushed = 0;
        while (st[sp - 1].pos < st[sp - 1].D.len) {
            uint64_t k2 = st[sp - 1].D.t[st[sp - 1].pos].key;
            int32_t *f2 = hm_find(mm, k2);
            if (!f2) {
                int pp;
                OPEN(k2, pp);
                if (pp) { pushed = 1; break; }
                st[sp - 1].pos++; continue;
            }
            if (*f2 < 0) goto fail;                     /* cycle: not a pcgs */
            st[sp - 1].pos++;
        }
        if (pushed) continue;
        {   /* all children known: h(key) = lead - sum c2 * h(k2) */
            Frame *fr = &st[sp - 1];
            TBuf acc = { NULL, 0, 0 };
            int64_t i, j;
            Vec res;
            tb_push(&acc, fr->lead, 1);
            for (i = 0; i < fr->D.len; i++) {
                int32_t ix = *hm_find(mm, fr->D.t[i].key);
                Vec *hv = &X->pool[n][ix];
                for (j = 0; j < hv->len; j++)
                    tb_push(&acc, hv->t[j].key, negc(X, mulc(X, fr->D.t[i].c, hv->t[j].c)));
            }
            res = normalize(X, acc.t, acc.len);
            free(acc.t);
            hm_put(mm, fr->key, pool_store(X, n, res));
            free(fr->D.t);
            sp--;
        }
    }
    free(st);
    return *hm_find(mm, k0);
fail:
    while (sp > 0) { free(st[sp - 1].D.t); sp--; }
    free(st);
    return -1;
#undef OPEN
}

/* sum of coeff * h_n(term) over a vector */
static int hvec(Ctx *X, int64_t n, const Vec *v, TBuf *acc, int negate)
{
    int64_t i, j;
    for (i = 0; i < v->len; i++) {
        int32_t ix = hom(X, n, v->t[i].key);
        Vec *hv;
        if (ix < 0) return 0;
        hv = &X->pool[n][ix];
        for (j = 0; j < hv->len; j++) {
            int64_t c = mulc(X, v->t[i].c, hv->t[j].c);
            tb_push(acc, hv->t[j].key, negate ? negc(X, c) : c);
        }
    }
    return 1;
}

typedef struct { int32_t i, g; int64_t c; } Triple;
static int cmp_triple(const void *x, const void *y)
{
    const Triple *a = (const Triple *)x, *b = (const Triple *)y;
    if (a->i != b->i) return (a->i > b->i) - (a->i < b->i);
    return (a->g > b->g) - (a->g < b->g);
}

static void free_ctx(Ctx *X)
{
    int64_t n, c;
    if (X->d) for (n = 1; n <= X->N; n++) if (X->d[n]) {
        for (c = 0; c < X->nch[n]; c++) free(X->d[n][c].t);
        free(X->d[n]);
    }
    free(X->d);
    if (X->memo) for (n = 0; n <= X->N; n++) {
        if (X->memo[n].keys) hm_free(&X->memo[n]);
        if (X->pool[n]) { for (c = 0; c < X->poolLen[n]; c++) free(X->pool[n][c].t); free(X->pool[n]); }
    }
    free(X->memo); free(X->pool); free(X->poolLen); free(X->poolCap);
    if (X->parent) for (n = 0; n <= X->N; n++) {
        free(X->parent[n]); free(X->seg[n]); free(X->lastL[n]); free(X->lastR[n]); free(X->child[n]);
    }
    free(X->parent); free(X->seg); free(X->lastL); free(X->lastR); free(X->child); free(X->nch);
    free(X->rel); free(X->w); free(X->gentab); free(X->table); free(X->inv); free(X->firstL); free(X->firstE);
}

static Obj FuncANICK_RESOLUTION_C(Obj self, Obj gentab, Obj rel, Obj inv, Obj Nobj, Obj pobj)
{
    Ctx X; int64_t i, j, n, c, a, b;
    Obj D;
    const char *err = NULL;

    memset(&X, 0, sizeof(X));
    if (!IS_INTOBJ(Nobj) || !IS_INTOBJ(pobj)) ErrorQuit("ANICK_RESOLUTION_C: N and p must be small integers", 0, 0);
    X.N = INT_INTOBJ(Nobj); X.p = INT_INTOBJ(pobj);
    X.ord = LEN_LIST(gentab); X.k = LEN_LIST(rel);
    if (X.N < 1 || X.ord < 1 || X.k < 1 || LEN_LIST(inv) != X.ord)
        ErrorQuit("ANICK_RESOLUTION_C: bad arguments", 0, 0);
    if (X.p < 0 || X.p == 1 || X.p > ((int64_t)1 << 62)) ErrorQuit("ANICK_RESOLUTION_C: p must be 0 or an integer > 1", 0, 0);

    /* group data */
    X.rel = (int64_t *)malloc(X.k * sizeof(int64_t));
    X.w = (int64_t *)malloc(X.k * sizeof(int64_t));
    for (i = 0; i < X.k; i++) X.rel[i] = INT_INTOBJ(ELM_LIST(rel, i + 1));
    X.w[X.k - 1] = 1;
    for (i = X.k - 2; i >= 0; i--) X.w[i] = X.w[i + 1] * X.rel[i + 1];
    if (X.w[0] * X.rel[0] != X.ord) { free_ctx(&X); ErrorQuit("ANICK_RESOLUTION_C: |G| <> product of relative orders", 0, 0); }
    X.gentab = (int32_t *)malloc(X.ord * X.k * sizeof(int32_t));
    X.inv = (int32_t *)malloc(X.ord * sizeof(int32_t));
    for (a = 0; a < X.ord; a++) {
        Obj row = ELM_LIST(gentab, a + 1);
        for (i = 0; i < X.k; i++) X.gentab[a * X.k + i] = INT_INTOBJ(ELM_LIST(row, i + 1)) - 1;
        X.inv[a] = INT_INTOBJ(ELM_LIST(inv, a + 1)) - 1;
    }
    X.firstL = (int32_t *)malloc(X.ord * sizeof(int32_t));
    X.firstE = (int32_t *)malloc(X.ord * sizeof(int32_t));
    for (a = 0; a < X.ord; a++) {
        X.firstL[a] = -1; X.firstE[a] = 0;
        for (i = 0; i < X.k; i++) {
            int64_t e = (a / X.w[i]) % X.rel[i];
            if (e) { X.firstL[a] = (int32_t)i; X.firstE[a] = (int32_t)e; break; }
        }
    }
    if (X.ord <= 4096) {                         /* full multiplication table */
        X.table = NULL;
        {
            int32_t *T = (int32_t *)malloc(X.ord * X.ord * sizeof(int32_t));
            for (a = 0; a < X.ord; a++) for (b = 0; b < X.ord; b++) T[a * X.ord + b] = mult(&X, (int32_t)a, (int32_t)b);
            X.table = T;
        }
    }

    /* chains, degrees 0..N */
    X.nch = (int64_t *)calloc(X.N + 1, sizeof(int64_t));
    X.parent = (int32_t **)calloc(X.N + 1, sizeof(int32_t *));
    X.seg = (int32_t **)calloc(X.N + 1, sizeof(int32_t *));
    X.lastL = (int32_t **)calloc(X.N + 1, sizeof(int32_t *));
    X.lastR = (int32_t **)calloc(X.N + 1, sizeof(int32_t *));
    X.child = (int32_t **)calloc(X.N + 1, sizeof(int32_t *));
    X.nch[0] = 1;
    X.parent[0] = (int32_t *)malloc(sizeof(int32_t)); X.parent[0][0] = -1;
    X.seg[0] = (int32_t *)malloc(sizeof(int32_t)); X.seg[0][0] = 0;
    X.lastL[0] = (int32_t *)malloc(sizeof(int32_t)); X.lastL[0][0] = (int32_t)X.k;   /* virtual letter */
    X.lastR[0] = (int32_t *)malloc(sizeof(int32_t)); X.lastR[0][0] = 0;
    for (n = 0; n < X.N; n++) {
        int64_t cnt = 0;
        for (c = 0; c < X.nch[n]; c++) cnt += (X.lastL[n][c] < X.k ? X.lastL[n][c] + 1 : X.k);
        if (cnt > INT32_MAX / 2 || cnt * X.ord > (int64_t)1 << 62) { free_ctx(&X); ErrorQuit("ANICK_RESOLUTION_C: too many chains", 0, 0); }
        X.nch[n + 1] = cnt;
        X.parent[n + 1] = (int32_t *)malloc((cnt ? cnt : 1) * sizeof(int32_t));
        X.seg[n + 1] = (int32_t *)malloc((cnt ? cnt : 1) * sizeof(int32_t));
        X.lastL[n + 1] = (int32_t *)malloc((cnt ? cnt : 1) * sizeof(int32_t));
        X.lastR[n + 1] = (int32_t *)malloc((cnt ? cnt : 1) * sizeof(int32_t));
        X.child[n] = (int32_t *)malloc(X.nch[n] * X.k * sizeof(int32_t));
        for (i = 0; i < X.nch[n] * X.k; i++) X.child[n][i] = -1;
        cnt = 0;
        for (c = 0; c < X.nch[n]; c++) {
            int64_t L = X.lastL[n][c], R = X.lastR[n][c];
            for (j = 0; j < X.k && j <= L; j++) {
                int64_t run = (j < L) ? 1 : X.rel[j] - R;
                X.parent[n + 1][cnt] = (int32_t)c;
                X.seg[n + 1][cnt] = (int32_t)(run * X.w[j]);
                X.lastL[n + 1][cnt] = (int32_t)j;
                X.lastR[n + 1][cnt] = (int32_t)run;
                X.child[n][c * X.k + j] = (int32_t)cnt;
                cnt++;
            }
        }
    }
    X.child[X.N] = (int32_t *)malloc((X.nch[X.N] * X.k > 0 ? X.nch[X.N] * X.k : 1) * sizeof(int32_t));
    for (i = 0; i < X.nch[X.N] * X.k; i++) X.child[X.N][i] = -1;

    /* memo tables h_0 .. h_{N-2} */
    X.memo = (HMap *)calloc(X.N + 1, sizeof(HMap));
    X.pool = (Vec **)calloc(X.N + 1, sizeof(Vec *));
    X.poolLen = (int64_t *)calloc(X.N + 1, sizeof(int64_t));
    X.poolCap = (int64_t *)calloc(X.N + 1, sizeof(int64_t));
    for (n = 0; n + 2 <= X.N; n++) hm_init(&X.memo[n], 1024);

    /* differentials */
    X.d = (Vec **)calloc(X.N + 1, sizeof(Vec *));
    for (n = 1; n <= X.N && !err; n++) {
        X.d[n] = (Vec *)calloc(X.nch[n], sizeof(Vec));
        for (c = 0; c < X.nch[n]; c++) {
            int32_t par = X.parent[n][c], t = X.seg[n][c];
            TBuf acc = { NULL, 0, 0 };
            if (n == 1) {
                tb_push(&acc, (uint64_t)t, 1);
                tb_push(&acc, 0, X.p ? X.p - 1 : -1);
            } else {
                Vec Xv = rmul(&X, &X.d[n - 1][par], t);
                tb_push(&acc, (uint64_t)par * X.ord + t, 1);
                if (!hvec(&X, n - 2, &Xv, &acc, 1)) err = "the contracting homotopy failed (is the input a pcgs?)";
                free(Xv.t);
            }
            X.d[n][c] = normalize(&X, acc.t, acc.len);
            free(acc.t);
            if (err) break;
            if (X.overflow) { err = "integer overflow: use the GAP version of ResolutionAnick"; break; }
        }
    }
    if (err) { free_ctx(&X); ErrorQuit("ANICK_RESOLUTION_C: %s", (Int)err, 0); }

    /* output in HAP's left convention: c (x) g  <->  g^-1 . e_c */
    D = NEW_PLIST(T_PLIST, X.N);
    SET_LEN_PLIST(D, X.N);
    for (n = 1; n <= X.N; n++) {
        Obj Dn = NEW_PLIST(T_PLIST, X.nch[n]);
        SET_LEN_PLIST(Dn, X.nch[n]);
        SET_ELM_PLIST(D, n, Dn); CHANGED_BAG(D);
        for (c = 0; c < X.nch[n]; c++) {
            Vec *v = &X.d[n][c];
            Triple *tr = (Triple *)malloc((v->len ? v->len : 1) * sizeof(Triple));
            Obj L;
            for (i = 0; i < v->len; i++) {
                tr[i].i = (int32_t)(v->t[i].key / X.ord);
                tr[i].g = X.inv[v->t[i].key % X.ord];
                tr[i].c = v->t[i].c;
            }
            qsort(tr, v->len, sizeof(Triple), cmp_triple);
            L = NEW_PLIST(v->len ? T_PLIST_DENSE : T_PLIST_EMPTY, v->len);
            SET_LEN_PLIST(L, v->len);
            SET_ELM_PLIST(Dn, c + 1, L); CHANGED_BAG(Dn);
            for (i = 0; i < v->len; i++) {
                Obj T = NEW_PLIST(T_PLIST_CYC, 3);
                SET_LEN_PLIST(T, 3);
                SET_ELM_PLIST(T, 1, INTOBJ_INT(tr[i].i + 1));
                SET_ELM_PLIST(T, 2, INTOBJ_INT(tr[i].g + 1));
                SET_ELM_PLIST(T, 3, ObjInt_Int8(tr[i].c));
                CHANGED_BAG(T);
                SET_ELM_PLIST(L, i + 1, T); CHANGED_BAG(L);
            }
            free(tr);
        }
    }
    free_ctx(&X);
    return D;
}

static StructGVarFunc GVarFuncs[] = {
    GVAR_FUNC_5ARGS(ANICK_RESOLUTION_C, gentab, rel, inv, N, p),
    { 0 }
};

static Int InitKernel(StructInitInfo * module) { InitHdlrFuncsFromTable(GVarFuncs); return 0; }
static Int InitLibrary(StructInitInfo * module) { InitGVarFuncsFromTable(GVarFuncs); return 0; }

static StructInitInfo module = {
    .type = MODULE_DYNAMIC,
    .name = "anick",
    .initKernel = InitKernel,
    .initLibrary = InitLibrary,
};

StructInitInfo * Init__Dynamic(void) { return &module; }
