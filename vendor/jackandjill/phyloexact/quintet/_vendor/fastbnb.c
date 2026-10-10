/* fastbnb.c -- compiled hot loop for ml_rank.py (Avenue 3 certified ML ranking).
 *
 * Ports box_ub() + reduce_box() + exclude_rival() to C doubles.  This is a
 * TRANSCRIPTION, not a redesign: every bound formula, padding constant, branch
 * condition, clamp order, tie-break, and in-place face-reduction side effect
 * of ml_rank.py is reproduced statement for statement.  The certified float
 * register (IEEE-754 doubles + outward padding, see ml_rank.py docstring and
 * PORT.md) is preserved:
 *   - compile with -ffp-contract=off and NO -ffast-math: every C float op is
 *     one IEEE-754 round-to-nearest operation, same as a numpy scalar op;
 *   - dot products / reductions are sequential; the register's padded error
 *     bound (K_EPS = 1e-13 >= 6x gamma_142) is valid for ANY summation order,
 *     so it covers both numpy's (BLAS/pairwise, unspecified) and ours;
 *   - log() is glibc libm (<= 1 ulp), inside the register's 4-ulp log pad.
 * The exact-integer certificates (cert_point on the 2^-30 grid) stay in
 * Python; attain checks reach them through the `attain_cb` callback.
 *
 * NOT bit-identical to the numpy path in general (matmul/log reordering);
 * outward validity is order-independent -- see PORT.md section 3.
 *
 * Build:
 *   gcc -O2 -fPIC -shared -ffp-contract=off -o fastbnb.so fastbnb.c -lm
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NV 7
#define NP 128

/* constants -- MUST match ml_rank.py exactly */
static const double K_EPS   = 1e-13;
static const double LOG_PAD = 1e-8;

typedef double (*attain_cb)(const double *mid7);

typedef struct {
    int ncls;
    const double *CfT;     /* NP x ncls, row-major (mask-major): CfT[mask*ncls+c] */
    const double *nvec;    /* ncls */
    const double *errv;    /* ncls */
    double Lsum;
    /* anchor (form C); has_anchor==0 -> skip form C */
    int has_anchor;
    const double *aw;      /* ncls */
    double a_lub, a_werr, a_L;
    /* scratch */
    double *V;             /* NP*ncls */
    double *mono;          /* NP      */
    double *Pm;            /* ncls    */
    double *r0, *q, *rmin, *rmax;  /* ncls each */
    double *u;             /* NP      */
    int    *idx;           /* ncls    */
    double *lnPmax;        /* ncls    */
} Ctx;

/* ---------------------------------------------------------------- monomials
 * Same doubling construction (and hence the same per-entry multiplication
 * order, ascending variable index) as ml_rank.monomials()/vertex_monomials().
 */
static void monomials_c(const double *x, double *m)
{
    m[0] = 1.0;
    for (int i = 0; i < NV; i++) {
        int n = 1 << i;
        for (int k = 0; k < n; k++)
            m[k + n] = m[k] * x[i];
    }
}

/* V[v][c] = sum_mask prod_{i in mask} x_i(v) * CfT[mask][c],  x_i(v) = hi_i
 * if vertex bit i is set else lo_i.  Computed as a 7-level tensor (Horner)
 * contraction instead of the dense 128x128 matmul: start from T = CfT
 * (index bits = mask bits) and for each variable i replace the pair
 * (A, B) = (T[j], T[j | 2^i]) by (A + lo_i*B, A + hi_i*B); after 7 levels the
 * index bits are vertex bits.  Exact-real-identical to M @ CfT by
 * distributivity; float error <= gamma_14 * sum_mask |CfT[mask][c]| per entry
 * (|x| <= 1), which is 64x inside the register's errv pad -- PORT.md sec. 4.
 * 18x fewer flops than the dense matmul (7*128 vs 128*128 MACs per class).
 */
static void compute_V(Ctx *C, const double *lo, const double *hi)
{
    int ncls = C->ncls;
    double *V = C->V;
    {   /* level i = 0 reads CfT directly (fuses the initial copy) */
        double xlo = lo[0], xhi = hi[0];
        for (int j = 0; j < NP; j += 2) {
            const double *restrict A0 = C->CfT + (size_t)j * ncls;
            const double *restrict B0 = C->CfT + (size_t)(j + 1) * ncls;
            double *restrict A = V + (size_t)j * ncls;
            double *restrict B = V + (size_t)(j + 1) * ncls;
            for (int c = 0; c < ncls; c++) {
                double a = A0[c], b = B0[c];
                A[c] = a + xlo * b;
                B[c] = a + xhi * b;
            }
        }
    }
    for (int i = 1; i < NV; i++) {
        int bit = 1 << i;
        double xlo = lo[i], xhi = hi[i];
        for (int j = 0; j < NP; j++) {
            if (j & bit)
                continue;
            double *restrict A = V + (size_t)j * ncls;
            double *restrict B = V + (size_t)(j | bit) * ncls;
            for (int c = 0; c < ncls; c++) {
                double a = A[c], b = B[c];
                A[c] = a + xlo * b;
                B[c] = a + xhi * b;
            }
        }
    }
}

/* Fixed-order 8-lane dot product: lane k accumulates elements c == k (mod 8)
 * in ascending c, lanes combine as ((s0+s1)+(s2+s3)) + ((s4+s5)+(s6+s7)).
 * A deterministic, machine-independent summation order (each lane is a
 * sequential IEEE chain; the combine tree is fixed).  Any fixed order is
 * covered by the register's dot-product pad (K_EPS >= 6x gamma_142 covers
 * every summation order of <= 135 terms) -- PORT.md sec. 3.  8 independent
 * add chains break the FP-add latency serialization of a naive loop.      */
static inline double dot8(const double *a, const double *b, int n)
{
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    double s4 = 0.0, s5 = 0.0, s6 = 0.0, s7 = 0.0;
    int c = 0;
    for (; c + 8 <= n; c += 8) {
        s0 += a[c] * b[c];         s1 += a[c + 1] * b[c + 1];
        s2 += a[c + 2] * b[c + 2]; s3 += a[c + 3] * b[c + 3];
        s4 += a[c + 4] * b[c + 4]; s5 += a[c + 5] * b[c + 5];
        s6 += a[c + 6] * b[c + 6]; s7 += a[c + 7] * b[c + 7];
    }
    switch (n - c) {               /* tail keeps lane assignment c mod 8 */
    case 7: s6 += a[c + 6] * b[c + 6]; /* fall through */
    case 6: s5 += a[c + 5] * b[c + 5]; /* fall through */
    case 5: s4 += a[c + 4] * b[c + 4]; /* fall through */
    case 4: s3 += a[c + 3] * b[c + 3]; /* fall through */
    case 3: s2 += a[c + 2] * b[c + 2]; /* fall through */
    case 2: s1 += a[c + 1] * b[c + 1]; /* fall through */
    case 1: s0 += a[c] * b[c];
    }
    return ((s0 + s1) + (s2 + s3)) + ((s4 + s5) + (s6 + s7));
}

/* ------------------------------------------------------------- reduce_box
 * Transcription of ml_rank.reduce_box(): certified monotonicity
 * face-reduction.  Returns 1 if any variable was clamped (lo/hi modified in
 * place); V is NOT recomputed inside a pass (same as the prototype).
 */
#define NCLS_MAX 512

static int reduce_box_c(Ctx *C, double *lo, double *hi)
{
    int ncls = C->ncls;
    const double *restrict V = C->V;
    const double *restrict errv = C->errv;
    const double *restrict nvec = C->nvec;
    int changed = 0;

    /* per-class vertex ranges of P, once per call from the entry V --
     * exactly the prototype's Pmax/Pmin/pos computed before its i-loop.
     * Stack-local scratch (provably alias-free => the min/max sweeps
     * vectorize); ternary min/max == the prototype's compares (no NaNs). */
    double Pmax_a[NCLS_MAX], Pminsafe_a[NCLS_MAX], pos_a[NCLS_MAX];
    double dmin_a[NCLS_MAX], dmax_a[NCLS_MAX];
    for (int c = 0; c < ncls; c++) { Pmax_a[c] = -HUGE_VAL; Pminsafe_a[c] = HUGE_VAL; }
    for (int v = 0; v < NP; v++) {
        const double *restrict row = V + (size_t)v * ncls;
        for (int c = 0; c < ncls; c++) {
            double val = row[c];
            Pmax_a[c] = (val > Pmax_a[c]) ? val : Pmax_a[c];
            Pminsafe_a[c] = (val < Pminsafe_a[c]) ? val : Pminsafe_a[c];
        }
    }
    for (int c = 0; c < ncls; c++) {
        double Pmax = Pmax_a[c] + errv[c];
        if (!(Pmax > 1e-300)) Pmax = 1e-300;            /* np.maximum(.,1e-300) */
        double Pmin = Pminsafe_a[c] - errv[c];
        int pos = Pmin > 0.0;
        Pmax_a[c] = Pmax;
        Pminsafe_a[c] = pos ? Pmin : 1.0;
        pos_a[c] = pos ? 1.0 : 0.0;
    }

    for (int i = 0; i < NV; i++) {
        if (hi[i] - lo[i] <= 1e-12)
            continue;
        int bit = 1 << i;
        for (int c = 0; c < ncls; c++) { dmin_a[c] = HUGE_VAL; dmax_a[c] = -HUGE_VAL; }
        for (int v = 0; v < NP; v++) {
            if (v & bit)
                continue;
            const double *restrict rowA = V + (size_t)v * ncls;
            const double *restrict rowB = V + (size_t)(v | bit) * ncls;
            for (int c = 0; c < ncls; c++) {
                double d = rowB[c] - rowA[c];
                dmin_a[c] = (d < dmin_a[c]) ? d : dmin_a[c];
                dmax_a[c] = (d > dmax_a[c]) ? d : dmax_a[c];
            }
        }
        double dot_inf = 0.0;
        double dot_sup = 0.0;
        for (int c = 0; c < ncls; c++) {
            int pos = pos_a[c] != 0.0;
            double derr = 2.02 * errv[c];
            double Bmin = dmin_a[c] - derr;
            double Bmax = dmax_a[c] + derr;
            double inf_r = (Bmin >= 0.0) ? Bmin / Pmax_a[c]
                          : (pos ? Bmin / Pminsafe_a[c] : -HUGE_VAL);
            double sup_r = (Bmax <= 0.0) ? Bmax / Pmax_a[c]
                          : (pos ? Bmax / Pminsafe_a[c] : HUGE_VAL);
            dot_inf += nvec[c] * inf_r;
            dot_sup += nvec[c] * sup_r;
        }
        if (dot_inf > 0.0) {                    /* certifiedly increasing */
            lo[i] = hi[i];
            changed = 1;
            continue;
        }
        if (dot_sup < 0.0) {                    /* certifiedly decreasing */
            hi[i] = lo[i];
            changed = 1;
        }
    }
    return changed;
}

/* NOTE on the transcription above: the prototype computes Pmax/Pmin/pos ONCE
 * per reduce_box call (before the i-loop) from the V at entry, and V is not
 * recomputed inside the call, so folding the per-class range computation into
 * the i-loop reads the SAME V values and yields the SAME per-class quantities.
 * The prototype's per-variable derivative ranges use np.diff along variable i,
 * i.e. the 64 pair differences reproduced here.  Per-class quantities are
 * identical IEEE expressions; only the order of the ncls-length dot product
 * differs (register-covered, PORT.md sec. 3).                              */

/* ------------------------------------------------------------------ box_ub
 * Transcription of ml_rank.box_ub().  lo/hi may be clamped in place.
 * use_theta==0 reproduces theta=None.  Returns ub; fills scores[NV], *l_mid.
 */
static double box_ub_c(Ctx *C, double *lo, double *hi,
                       int use_theta, double theta,
                       double *scores, double *l_mid_out)
{
    int ncls = C->ncls;
    const double *errv = C->errv, *nvec = C->nvec;
    double *V = C->V;

    compute_V(C, lo, hi);
    for (int pass = 0; pass < 3; pass++) {
        if (!reduce_box_c(C, lo, hi))
            break;
        compute_V(C, lo, hi);
    }

    double l_mid = -HUGE_VAL;
    for (int i = 0; i < NV; i++) scores[i] = 0.0;

    /* form C (summit anchor) -- cheapest, try first */
    double ub = HUGE_VAL;
    if (C->has_anchor) {
        double smax = -HUGE_VAL, amax = 0.0;
        for (int v = 0; v < NP; v++) {
            double s = dot8(V + (size_t)v * ncls, C->aw, ncls);
            if (s > smax) smax = s;
            double a = fabs(s);
            if (a > amax) amax = a;
        }
        double errS = K_EPS * amax + C->a_werr;
        ub = C->a_lub + smax + errS - C->a_L + LOG_PAD;
        if (use_theta && ub < theta) { *l_mid_out = l_mid; return ub; }
    }

    /* per-class vertex max/min of V (used by forms B and A) */
    double Vmax[NCLS_MAX], Vmin[NCLS_MAX];
    for (int c = 0; c < ncls; c++) { Vmax[c] = -HUGE_VAL; Vmin[c] = HUGE_VAL; }
    for (int v = 0; v < NP; v++) {
        const double *restrict Vrow = V + (size_t)v * ncls;
        for (int c = 0; c < ncls; c++) {
            double val = Vrow[c];
            Vmax[c] = (val > Vmax[c]) ? val : Vmax[c];
            Vmin[c] = (val < Vmin[c]) ? val : Vmin[c];
        }
    }

    /* form B (midpoint anchor) with iterated tangent reweighting */
    double mid[NV];
    for (int i = 0; i < NV; i++) mid[i] = 0.5 * (lo[i] + hi[i]);
    monomials_c(mid, C->mono);
    for (int c = 0; c < ncls; c++) C->Pm[c] = 0.0;
    for (int mask = 0; mask < NP; mask++) {
        double mm = C->mono[mask];
        const double *row = C->CfT + (size_t)mask * ncls;
        for (int c = 0; c < ncls; c++)
            C->Pm[c] += row[c] * mm;
    }
    {
        double s = 0.0;
        for (int c = 0; c < ncls; c++) {
            double p = C->Pm[c];
            if (!(p > 1e-300)) p = 1e-300;
            s += nvec[c] * log(p);
        }
        l_mid = s;
    }
    int Pm_ok = 1;
    for (int c = 0; c < ncls; c++)
        if (!(C->Pm[c] > 1e3 * errv[c])) { Pm_ok = 0; break; }

    if (Pm_ok) {
        double lm_ub = 0.0;
        for (int c = 0; c < ncls; c++)
            lm_ub += nvec[c] * log(C->Pm[c] + errv[c]);
        lm_ub += LOG_PAD;
        /* rmax/rmin -- overwrite Vmax/Vmin scratch AFTER extracting values */
        for (int c = 0; c < ncls; c++) {
            double Pm_lo = C->Pm[c] - errv[c];
            double vmax = Vmax[c], vmin = Vmin[c];
            C->rmax[c] = (vmax + errv[c]) / Pm_lo;
            double rm = (vmin - errv[c]) / (C->Pm[c] + errv[c]);
            C->rmin[c] = (rm > 1e-15) ? rm : 1e-15;   /* np.maximum(.,1e-15) */
            C->r0[c] = 1.0;
        }
        for (int round = 0; round < 3; round++) {
            /* q_c = n_c / (Pm_lo_c * r0_c); u = V @ q */
            double qerr = 0.0;
            double umax = -HUGE_VAL, uabsmax = 0.0;
            int vstar = 0;
            double *qq = C->q;
            for (int c = 0; c < ncls; c++) {
                double Pm_lo = C->Pm[c] - errv[c];
                qq[c] = nvec[c] / (Pm_lo * C->r0[c]);
                qerr += qq[c] * errv[c];
            }
            for (int v = 0; v < NP; v++) {
                double s = dot8(V + (size_t)v * ncls, qq, ncls);
                C->u[v] = s;
                if (s > umax) { umax = s; vstar = v; }   /* first max kept:   */
                /* strict > keeps the FIRST occurrence, matching np.argmax */
                double a = fabs(s);
                if (a > uabsmax) uabsmax = a;
            }
            double uerr = qerr * 1.01 + K_EPS * uabsmax;
            double cst = 0.0;
            for (int c = 0; c < ncls; c++)
                cst += nvec[c] * log(C->r0[c]);
            double cand = lm_ub + cst + C->u[vstar] + uerr - C->Lsum + LOG_PAD;
            if (cand < ub) ub = cand;
            if (use_theta && ub < theta) { *l_mid_out = l_mid; return ub; }
            /* r0 = clip(V[vstar]/Pm, rmin, rmax); r0 = max(r0, 1e-12) */
            const double *Vs = V + (size_t)vstar * ncls;
            for (int c = 0; c < ncls; c++) {
                double r = Vs[c] / C->Pm[c];
                if (r < C->rmin[c]) r = C->rmin[c];   /* np.clip: lo first */
                if (r > C->rmax[c]) r = C->rmax[c];   /* then hi           */
                if (!(r > 1e-12)) r = 1e-12;          /* np.maximum        */
                C->r0[c] = r;
            }
        }
    }

    /* form A (per-class vertex max, decorrelated).  Pmax from the CURRENT V,
     * exactly as the prototype recomputes V.max(axis=0) at this point.  Note
     * Vmax[] may have been overwritten by rmax when Pm_ok -- recompute.    */
    {
        /* row-major argmax sweep (ascending v, strict > keeps the FIRST
         * maximum = np.argmax); doubles as form A's per-class vertex max. */
        double *vm = C->lnPmax;                 /* becomes lnPmax below */
        for (int c = 0; c < ncls; c++) { vm[c] = -HUGE_VAL; C->idx[c] = 0; }
        for (int v = 0; v < NP; v++) {
            const double *row = V + (size_t)v * ncls;
            for (int c = 0; c < ncls; c++)
                if (row[c] > vm[c]) { vm[c] = row[c]; C->idx[c] = v; }
        }
        double ubA = 0.0;
        for (int c = 0; c < ncls; c++) {
            double Pmax = vm[c] + errv[c];
            if (!(Pmax > 1e-300)) Pmax = 1e-300;
            ubA += nvec[c] * log(Pmax);
        }
        ubA += LOG_PAD;
        if (ubA < ub) ub = ubA;
    }

    if (use_theta && ub < theta) { *l_mid_out = l_mid; return ub; }

    /* split scores: per-variable cross-class decorrelation.  lnPmax = log of
     * the SAME per-class vertex max + errv used by form A (prototype computes
     * both from V.max(axis=0) at this point).                              */
    for (int c = 0; c < ncls; c++) {
        double p = C->lnPmax[c] + errv[c];
        if (!(p > 1e-300)) p = 1e-300;
        C->lnPmax[c] = log(p);
    }
    for (int i = 0; i < NV; i++) {
        int bit = 1 << i;
        double s = 0.0;
        for (int c = 0; c < ncls; c++) {
            double vf = V[(size_t)(C->idx[c] ^ bit) * ncls + c] + errv[c];
            if (!(vf > 1e-300)) vf = 1e-300;
            double d = C->lnPmax[c] - log(vf);
            if (d > 0.0) s += nvec[c] * d;      /* n @ maximum(d, 0) */
        }
        scores[i] = s;
    }
    /* curvature term.  gi_c = (sum_mask Cf[c][mask]*dmono[mask]) / Pm_c with
     * dmono nonzero only on masks containing bit i; per-class sums accumulate
     * over ascending mask in a row-major sweep (scratch: r0, free after the
     * form-B rounds; curvature only runs when Pm_ok, same as the rounds).  */
    if (Pm_ok) {
        double *sarr = C->r0;
        for (int i = 0; i < NV; i++) {
            double ri = 0.5 * (hi[i] - lo[i]);
            if (ri > 1e-12) {
                int bit = 1 << i;
                for (int c = 0; c < ncls; c++) sarr[c] = 0.0;
                for (int mask = 0; mask < NP; mask++) {
                    if (!(mask & bit))
                        continue;
                    double dm = C->mono[mask ^ bit];
                    const double *row = C->CfT + (size_t)mask * ncls;
                    for (int c = 0; c < ncls; c++)
                        sarr[c] += row[c] * dm;
                }
                double acc = 0.0;
                for (int c = 0; c < ncls; c++) {
                    double gi = sarr[c] / C->Pm[c];
                    acc += nvec[c] * gi * gi;
                }
                scores[i] += 0.5 * acc * ri * ri;
            }
        }
    }
    *l_mid_out = l_mid;
    return ub;
}

/* NOTE (form-B dot order): the prototype computes gi = (Cf @ dmono)/Pm where
 * dmono has nonzeros only on masks containing bit i; skipping the exact-zero
 * terms changes no rounded value (x + 0.0*coef adds a signed zero; every
 * partial sum here is reached with at least the constant-term... we do NOT
 * rely on that: we simply never ADD the zero terms, and adding +/-0.0 to a
 * running sum s yields s exactly for s != -0.0; s == -0.0 can only become
 * +0.0, and a zero gi contributes 0 to acc either way).  Register-covered
 * regardless (PORT.md sec. 3).                                             */

/* ------------------------------------------------------------ heap of boxes */

typedef struct {
    double negub;
    long   counter;
    double lo[NV], hi[NV], sc[NV];
} Box;

static inline int box_less(const Box *a, const Box *b)
{
    /* heapq tuple order on (-ub, counter): smaller tuple = higher priority */
    if (a->negub != b->negub)
        return a->negub < b->negub;
    return a->counter < b->counter;
}

static void heap_push(Box *h, long *n, const Box *b)
{
    long i = (*n)++;
    h[i] = *b;
    while (i > 0) {
        long p = (i - 1) >> 1;
        if (box_less(&h[i], &h[p])) {
            Box t = h[p]; h[p] = h[i]; h[i] = t;
            i = p;
        } else break;
    }
}

static void heap_pop(Box *h, long *n, Box *out)
{
    *out = h[0];
    h[0] = h[--(*n)];
    long i = 0;
    for (;;) {
        long l = 2 * i + 1, r = l + 1, m = i;
        if (l < *n && box_less(&h[l], &h[m])) m = l;
        if (r < *n && box_less(&h[r], &h[m])) m = r;
        if (m == i) break;
        Box t = h[m]; h[m] = h[i]; h[i] = t;
        i = m;
    }
}

/* -------------------------------------------------------- exclude_rival
 * Transcription of ml_rank.exclude_rival().  Returns via out[4]:
 *   out[0] status: 0 EXCLUDED, 1 BUDGET, 2 ATTAINS
 *   out[1] evals
 *   out[2] sup_ub   (+inf for ATTAINS)
 *   out[3] attain_lb (only meaningful for ATTAINS)
 * cb: exact-integer certified lower bound at the (snapped) midpoint --
 *     Python's cert_point via ctypes callback; may return -inf.
 */
int exclude_rival_c(int ncls,
                    const double *CfT, const double *nvec, const double *errv,
                    double Lsum,
                    int has_anchor, const double *aw,
                    double a_lub, double a_werr, double a_L,
                    double theta, long cap,
                    attain_cb cb,
                    double *out)
{
    Ctx C;
    memset(&C, 0, sizeof(C));
    C.ncls = ncls; C.CfT = CfT; C.nvec = nvec; C.errv = errv; C.Lsum = Lsum;
    C.has_anchor = has_anchor; C.aw = aw;
    C.a_lub = a_lub; C.a_werr = a_werr; C.a_L = a_L;
    if (ncls > 512) return -1;              /* qbuf bound; never hit (<=~135) */
    C.V    = malloc(sizeof(double) * NP * ncls);
    C.mono = malloc(sizeof(double) * NP);
    C.Pm   = malloc(sizeof(double) * ncls);
    C.r0   = malloc(sizeof(double) * ncls);
    C.q    = malloc(sizeof(double) * ncls);
    C.rmin = malloc(sizeof(double) * ncls);
    C.rmax = malloc(sizeof(double) * ncls);
    C.u    = malloc(sizeof(double) * NP);
    C.idx  = malloc(sizeof(int) * ncls);
    C.lnPmax = malloc(sizeof(double) * ncls);
    Box *heap = malloc(sizeof(Box) * (size_t)(cap + 16));
    long nheap = 0;
    int status = 1;                          /* BUDGET default */
    double sup_ub = 0.0, attain_lb = 0.0;
    long evals = 1;
    long counter = 1;
    double prune_max = -HUGE_VAL;
    int attain_checks = 0;

    if (!C.V || !C.mono || !C.Pm || !C.r0 || !C.q || !C.rmin ||
        !C.rmax || !C.u || !C.idx || !C.lnPmax || !heap) {
        status = -2; goto done;
    }

    {
        Box root;
        for (int i = 0; i < NV; i++) { root.lo[i] = 0.0; root.hi[i] = 1.0; }
        double lmid;
        double ub = box_ub_c(&C, root.lo, root.hi, 1, theta, root.sc, &lmid);
        if (ub < theta) {
            status = 0; sup_ub = ub; goto done;
        }
        root.negub = -ub;
        root.counter = 0;
        heap_push(heap, &nheap, &root);
    }

    while (nheap > 0) {
        Box b;
        heap_pop(heap, &nheap, &b);
        double top = -b.negub;
        if (top < theta) {
            status = 0;
            sup_ub = (top > prune_max) ? top : prune_max;
            goto done;
        }
        if (evals >= cap) {
            status = 1;
            sup_ub = (top > prune_max) ? top : prune_max;
            goto done;
        }
        /* split variable: argmax(sc * (w > 1e-9)), first max on ties */
        double w[NV];
        for (int j = 0; j < NV; j++) w[j] = b.hi[j] - b.lo[j];
        int i = 0;
        {
            double bestv = -HUGE_VAL;
            for (int j = 0; j < NV; j++) {
                double t = (w[j] > 1e-9) ? b.sc[j] * 1.0 : b.sc[j] * 0.0;
                if (t > bestv) { bestv = t; i = j; }
            }
        }
        if (w[i] <= 1e-9) {
            double bestv = -HUGE_VAL;
            i = 0;
            for (int j = 0; j < NV; j++)
                if (w[j] > bestv) { bestv = w[j]; i = j; }
            if (w[i] <= 1e-9) {
                status = 1;
                sup_ub = (top > prune_max) ? top : prune_max;
                goto done;
            }
        }
        double mid = 0.5 * (b.lo[i] + b.hi[i]);
        for (int half = 0; half < 2; half++) {
            Box ch;
            memcpy(ch.lo, b.lo, sizeof(ch.lo));
            memcpy(ch.hi, b.hi, sizeof(ch.hi));
            if (half == 0) ch.hi[i] = mid; else ch.lo[i] = mid;
            double clmid;
            double cub = box_ub_c(&C, ch.lo, ch.hi, 1, theta, ch.sc, &clmid);
            evals += 1;
            if (clmid > theta - 1e-6 && attain_checks < 4) {
                attain_checks += 1;
                double m7[NV];
                for (int j = 0; j < NV; j++)
                    m7[j] = 0.5 * (ch.lo[j] + ch.hi[j]);
                double plo = cb(m7);
                if (plo >= theta) {
                    status = 2;
                    sup_ub = HUGE_VAL;
                    attain_lb = plo;
                    goto done;
                }
            }
            if (cub >= theta) {
                ch.negub = -cub;
                ch.counter = counter++;
                heap_push(heap, &nheap, &ch);
            } else if (cub > prune_max) {
                prune_max = cub;
            }
        }
    }
    status = 0;
    sup_ub = prune_max;

done:
    out[0] = (double)status;
    out[1] = (double)evals;
    out[2] = sup_ub;
    out[3] = attain_lb;
    free(C.V); free(C.mono); free(C.Pm); free(C.r0); free(C.q);
    free(C.rmin); free(C.rmax); free(C.u); free(C.idx); free(C.lnPmax);
    free(heap);
    return status;
}

/* ------------------------------------------------- standalone box evaluator
 * For selfcheck / fuzz box-level cross-validation.  Mirrors one box_ub call;
 * lo/hi are modified in place (face reduction), exactly like the Python one.
 * use_theta==0 <=> theta=None.
 */
int eval_box_c(int ncls,
               const double *CfT, const double *nvec, const double *errv,
               double Lsum,
               int has_anchor, const double *aw,
               double a_lub, double a_werr, double a_L,
               int use_theta, double theta,
               double *lo, double *hi,
               double *out /* ub, l_mid, scores[7] */)
{
    Ctx C;
    memset(&C, 0, sizeof(C));
    C.ncls = ncls; C.CfT = CfT; C.nvec = nvec; C.errv = errv; C.Lsum = Lsum;
    C.has_anchor = has_anchor; C.aw = aw;
    C.a_lub = a_lub; C.a_werr = a_werr; C.a_L = a_L;
    if (ncls > 512) return -1;
    C.V    = malloc(sizeof(double) * NP * ncls);
    C.mono = malloc(sizeof(double) * NP);
    C.Pm   = malloc(sizeof(double) * ncls);
    C.r0   = malloc(sizeof(double) * ncls);
    C.q    = malloc(sizeof(double) * ncls);
    C.rmin = malloc(sizeof(double) * ncls);
    C.rmax = malloc(sizeof(double) * ncls);
    C.u    = malloc(sizeof(double) * NP);
    C.idx  = malloc(sizeof(int) * ncls);
    C.lnPmax = malloc(sizeof(double) * ncls);
    double scores[NV], lmid;
    double ub = box_ub_c(&C, lo, hi, use_theta, theta, scores, &lmid);
    out[0] = ub;
    out[1] = lmid;
    for (int i = 0; i < NV; i++) out[2 + i] = scores[i];
    free(C.V); free(C.mono); free(C.Pm); free(C.r0); free(C.q);
    free(C.rmin); free(C.rmax); free(C.u); free(C.idx); free(C.lnPmax);
    return 0;
}
