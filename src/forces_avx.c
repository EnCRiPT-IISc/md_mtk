/* Pair force kernel — AVX-512 primary path (16-wide + FMA), NEON 4-wide,
 * SSE 4-wide fallback.
 *
 * Compile-time paths:
 *   __AVX512F__  : 16-wide AVX-512 inner loop, SSE 4-wide tail
 *   __aarch64__  : 4-wide native NEON (Apple Silicon)
 *   default      : 4-wide SSE (x86 without AVX-512)
 */
#ifdef __aarch64__
#  include <arm_neon.h>
#else
#  include <immintrin.h>
#endif
#include <math.h>

/* ============================================================
 * SSE helpers (4-wide) — x86 only; 4-wide tail on AVX-512 machines
 * and primary vectorised path on non-AVX-512 x86.
 * ============================================================ */
#ifndef __aarch64__
/* Fast exp(x): Cephes-style degree-5 Horner, ~4 ULP, x in [-87, 88] */
static inline __m128 fast_exp_ps(__m128 x)
{
    const __m128 ln2inv = _mm_set1_ps(1.44269504f);
    const __m128 ln2hi  = _mm_set1_ps(0.693359375f);
    const __m128 ln2lo  = _mm_set1_ps(-2.12194440e-4f);
    x = _mm_max_ps(_mm_set1_ps(-87.f), _mm_min_ps(_mm_set1_ps(88.f), x));
    __m128 n = _mm_round_ps(_mm_mul_ps(x, ln2inv),
                             _MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
    __m128 r = _mm_sub_ps(x, _mm_mul_ps(n, ln2hi));
    r = _mm_sub_ps(r, _mm_mul_ps(n, ln2lo));
    __m128 p = _mm_set1_ps(1.f/120.f);
    p = _mm_add_ps(_mm_set1_ps(1.f/24.f), _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f/6.f),  _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(0.5f),     _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f),      _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f),      _mm_mul_ps(p, r));
    __m128i ni = _mm_add_epi32(_mm_cvtps_epi32(n), _mm_set1_epi32(127));
    return _mm_mul_ps(p, _mm_castsi128_ps(_mm_slli_epi32(ni, 23)));
}

/* erfc(x) for x >= 0, A&S 7.1.28, max error 1.5e-7.
 * Takes precomputed exp(-x^2) so the virial reuses it. */
static inline __m128 fast_erfc_ps(__m128 x, __m128 exp_neg_x2)
{
    __m128 t = _mm_rcp_ps(_mm_add_ps(_mm_set1_ps(1.f),
                           _mm_mul_ps(_mm_set1_ps(0.3275911f), x)));
    __m128 poly = _mm_add_ps(_mm_set1_ps( 0.254829592f), _mm_mul_ps(t,
                  _mm_add_ps(_mm_set1_ps(-0.284496736f), _mm_mul_ps(t,
                  _mm_add_ps(_mm_set1_ps( 1.421413741f), _mm_mul_ps(t,
                  _mm_add_ps(_mm_set1_ps(-1.453152027f), _mm_mul_ps(t,
                              _mm_set1_ps( 1.061405429f)))))))));
    return _mm_mul_ps(_mm_mul_ps(poly, t), exp_neg_x2);
}
#endif /* !__aarch64__ */

/* ============================================================
 * NEON helpers (4-wide, FMA) — aarch64 / Apple Silicon
 * ============================================================ */
#ifdef __aarch64__
/* Fast exp(x): same Cephes algorithm, FMA Horner, 4-wide NEON */
static inline float32x4_t fast_exp_neon(float32x4_t x)
{
    const float32x4_t ln2inv = vdupq_n_f32(1.44269504f);
    const float32x4_t ln2hi  = vdupq_n_f32(0.693359375f);
    const float32x4_t ln2lo  = vdupq_n_f32(-2.12194440e-4f);
    x = vmaxq_f32(vdupq_n_f32(-87.f), vminq_f32(vdupq_n_f32(88.f), x));
    float32x4_t n  = vrndnq_f32(vmulq_f32(x, ln2inv));
    float32x4_t r  = vfmsq_f32(x, n, ln2hi);   /* r = x - n*ln2hi */
    r              = vfmsq_f32(r, n, ln2lo);    /* r -= n*ln2lo    */
    float32x4_t p  = vdupq_n_f32(1.f/120.f);
    p = vfmaq_f32(vdupq_n_f32(1.f/24.f), p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f/6.f),  p, r);
    p = vfmaq_f32(vdupq_n_f32(0.5f),     p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f),      p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f),      p, r);
    int32x4_t ni = vaddq_s32(vcvtq_s32_f32(n), vdupq_n_s32(127));
    return vmulq_f32(p, vreinterpretq_f32_s32(vshlq_n_s32(ni, 23)));
}

/* erfc(x) for x >= 0, A&S 7.1.28, max error 1.5e-7 */
static inline float32x4_t fast_erfc_neon(float32x4_t x, float32x4_t exp_neg_x2)
{
    float32x4_t denom = vfmaq_f32(vdupq_n_f32(1.f), vdupq_n_f32(0.3275911f), x);
    float32x4_t t = vrecpeq_f32(denom);
    t = vmulq_f32(t, vrecpsq_f32(t, denom));   /* one NR step */
    float32x4_t poly = vdupq_n_f32( 1.061405429f);
    poly = vfmaq_f32(vdupq_n_f32(-1.453152027f), poly, t);
    poly = vfmaq_f32(vdupq_n_f32( 1.421413741f), poly, t);
    poly = vfmaq_f32(vdupq_n_f32(-0.284496736f), poly, t);
    poly = vfmaq_f32(vdupq_n_f32( 0.254829592f), poly, t);
    return vmulq_f32(vmulq_f32(poly, t), exp_neg_x2);
}
#endif /* __aarch64__ */

/* ============================================================
 * AVX-512 helpers (16-wide, FMA)
 * ============================================================ */
#ifdef __AVX512F__

/* Fast exp(x): same Cephes algorithm, FMA Horner, 16-wide */
static inline __m512 fast_exp_ps_512(__m512 x)
{
    x = _mm512_max_ps(_mm512_set1_ps(-87.f), _mm512_min_ps(_mm512_set1_ps(88.f), x));
    /* n = round(x / ln2) as integer and float */
    __m512i ni = _mm512_cvtps_epi32(_mm512_mul_ps(x, _mm512_set1_ps(1.44269504f)));
    __m512  n  = _mm512_cvtepi32_ps(ni);
    /* r = x - n*ln2 (two-term for accuracy) */
    __m512  r  = _mm512_fnmadd_ps(n, _mm512_set1_ps(0.693359375f),  x);
    r          = _mm512_fnmadd_ps(n, _mm512_set1_ps(-2.12194440e-4f), r);
    /* Degree-5 Horner with FMA */
    __m512 p = _mm512_set1_ps(1.f/120.f);
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f/24.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f/6.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(0.5f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f));
    /* Scale by 2^n */
    __m512i pow2 = _mm512_slli_epi32(_mm512_add_epi32(ni, _mm512_set1_epi32(127)), 23);
    return _mm512_mul_ps(p, _mm512_castsi512_ps(pow2));
}

/* erfc(x), A&S 7.1.28, FMA Horner, 16-wide */
static inline __m512 fast_erfc_ps_512(__m512 x, __m512 exp_neg_x2)
{
    /* t = 1 / (1 + 0.3275911*x), 14-bit reciprocal is enough */
    __m512 t = _mm512_rcp14_ps(
                   _mm512_fmadd_ps(_mm512_set1_ps(0.3275911f), x, _mm512_set1_ps(1.f)));
    __m512 poly = _mm512_set1_ps(1.061405429f);
    poly = _mm512_fmadd_ps(poly, t, _mm512_set1_ps(-1.453152027f));
    poly = _mm512_fmadd_ps(poly, t, _mm512_set1_ps( 1.421413741f));
    poly = _mm512_fmadd_ps(poly, t, _mm512_set1_ps(-0.284496736f));
    poly = _mm512_fmadd_ps(poly, t, _mm512_set1_ps( 0.254829592f));
    return _mm512_mul_ps(_mm512_mul_ps(poly, t), exp_neg_x2);
}

#endif /* __AVX512F__ */

/* ============================================================
 * Main kernel — called from Fortran as forces_lj_avx_
 *
 * N = nlocal: outer loop over local atoms only.
 * Neighbor list entries may index ghost atoms (slot >= N, 0-based).
 * Ghost positions are already at the correct periodic image — no MIC needed.
 *
 * Newton's 3rd law for every pair: force on both atoms and full pair energy,
 * whether atm2 is local or ghost. The neighbor list holds a pair that crosses a
 * rank boundary on one rank only (see nlist_create), and the caller sends the
 * forces accumulated on ghost atoms back to their owners (ghost_force_reverse).
 * ax, ay, az therefore cover local and ghost slots; they and ePot are zeroed by
 * the caller, not here.
 *
 * Array layouts (Fortran column-major, 1-based → flat C pointers):
 *   list(max_buf, N)        : neighbors of atm1 at list + atm1_0 * max_buf
 *   eps_table(ntype, ntype) : element (t1,t2) at eps_table[t2_0*ntype + t1_0]
 *   AtomType(N_global)      : indexed by global atom ID (1-based)
 *   AtomId(nlocal+nghosts)  : local/ghost slot → global atom ID (1-based)
 * ============================================================ */
void forces_lj_avx_(
    const float * __restrict__ rx, const float * __restrict__ ry, const float * __restrict__ rz,
    const float *box_p, const float *rcutsq_p,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double * __restrict__ ax, double * __restrict__ ay, double * __restrict__ az,
    double *ePot,
    const int   *AtomType, const int *AtomId,
    const int   *N_p,
    const float *eps_table,
    const float *sigmasq_table,
    const float *q1q2_table,
    const float *massinv_arr,
    const int   *ntype_p,
    const float *alpha_p,
    const float *alpha_by_sqrt_pi_p)
{
    int N = *N_p, ntype = *ntype_p, max_buf = *max_buf_p;
    float rcutsq    = *rcutsq_p;
    float alpha     = *alpha_p;
    float two_absp  = 2.f * (*alpha_by_sqrt_pi_p);
    /* box_p unused: ghost positions already at correct images */

#ifdef __AVX512F__
    /* Pre-broadcast loop-invariant scalars */
    const __m512  rcutsq_v512  = _mm512_set1_ps(rcutsq);
    const __m512  alpha_v512   = _mm512_set1_ps(alpha);
    const __m512  two_absp_v512= _mm512_set1_ps(two_absp);
    const __m512i one_i512     = _mm512_set1_epi32(1);
#endif

#ifdef __aarch64__
    const float32x4_t rcutsq_v   = vdupq_n_f32(rcutsq);
    const float32x4_t alpha_v    = vdupq_n_f32(alpha);
    const float32x4_t two_absp_v = vdupq_n_f32(two_absp);
#else
    const __m128 rcutsq_v   = _mm_set1_ps(rcutsq);
    const __m128 alpha_v    = _mm_set1_ps(alpha);
    const __m128 two_absp_v = _mm_set1_ps(two_absp);
    const __m128 zero_v     = _mm_setzero_ps();
#endif

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {

        int   type1_0   = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1  = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];

        int tot = total[atm1_0];
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;
        int k = 0;

        /* ================================================================
         * AVX-512 inner loop: 16 neighbors per iteration
         * ================================================================ */
#ifdef __AVX512F__
        {
        /* Running vector accumulators for atm1 force (reduced once at the end) */
        __m512 fx1_acc = _mm512_setzero_ps();
        __m512 fy1_acc = _mm512_setzero_ps();
        __m512 fz1_acc = _mm512_setzero_ps();

        const __m512 massinv1_v512 = _mm512_set1_ps(massinv1);
        const __m512i ntype_v512   = _mm512_set1_epi32(ntype);
        const __m512i type1_0_v512 = _mm512_set1_epi32(type1_0);

        for (; k <= tot - 16; k += 16) {

            /* Load 16 neighbor slots (1-based Fortran) → 0-based C */
            __m512i atm2_f = _mm512_loadu_si512((const __m512i*)(neigh + k));
            __m512i atm2_0 = _mm512_sub_epi32(atm2_f, one_i512);

            /* Gather positions of 16 neighbors */
            __m512 rx2 = _mm512_i32gather_ps(atm2_0, rx, 4);
            __m512 ry2 = _mm512_i32gather_ps(atm2_0, ry, 4);
            __m512 rz2 = _mm512_i32gather_ps(atm2_0, rz, 4);

            /* Two-level gather: slot → global ID → atom type (all 1-based) */
            __m512i gid2_f  = _mm512_i32gather_epi32(atm2_0, AtomId,   4);
            __m512i gid2_0  = _mm512_sub_epi32(gid2_f, one_i512);
            __m512i type2_f = _mm512_i32gather_epi32(gid2_0, AtomType, 4);
            __m512i type2_0 = _mm512_sub_epi32(type2_f, one_i512);

            /* Column-major FF table index: t2*ntype + t1 */
            __m512i ff_idx = _mm512_add_epi32(
                                 _mm512_mullo_epi32(type2_0, ntype_v512),
                                 type1_0_v512);

            __m512 eps_v  = _mm512_i32gather_ps(ff_idx, eps_table,      4);
            __m512 sig_v  = _mm512_i32gather_ps(ff_idx, sigmasq_table,   4);
            __m512 q1q2_v = _mm512_i32gather_ps(ff_idx, q1q2_table,      4);

            /* Displacements (no MIC — ghosts already wrapped) */
            __m512 dx = _mm512_sub_ps(_mm512_set1_ps(rx1), rx2);
            __m512 dy = _mm512_sub_ps(_mm512_set1_ps(ry1), ry2);
            __m512 dz = _mm512_sub_ps(_mm512_set1_ps(rz1), rz2);

            __m512 rijsq = _mm512_fmadd_ps(dz, dz,
                               _mm512_fmadd_ps(dy, dy,
                               _mm512_mul_ps(dx, dx)));

            /* Cutoff mask — skip the whole block if all 16 are outside */
            __mmask16 mask = _mm512_cmp_ps_mask(rijsq, rcutsq_v512, _CMP_LT_OQ);
            if (mask == 0) continue;

            /* rsqrt: 14-bit seed + one Newton-Raphson → ~28-bit accuracy */
            __m512 rsqrt = _mm512_rsqrt14_ps(rijsq);
            rsqrt = _mm512_mul_ps(rsqrt,
                        _mm512_fnmadd_ps(
                            _mm512_mul_ps(_mm512_set1_ps(0.5f), rijsq),
                            _mm512_mul_ps(rsqrt, rsqrt),
                            _mm512_set1_ps(1.5f)));
            __m512 r_v = _mm512_mul_ps(rijsq, rsqrt);   /* r = r^2 / r = r */

            /* LJ */
            __m512 sr2  = _mm512_mul_ps(sig_v, _mm512_mul_ps(rsqrt, rsqrt));
            __m512 sr6  = _mm512_mul_ps(sr2, _mm512_mul_ps(sr2, sr2));
            __m512 sr12 = _mm512_mul_ps(sr6, sr6);

            /* Ewald real-space */
            __m512 ar      = _mm512_mul_ps(alpha_v512, r_v);
            __m512 exp_neg = fast_exp_ps_512(
                                 _mm512_sub_ps(_mm512_setzero_ps(),
                                               _mm512_mul_ps(ar, ar)));
            __m512 erfc_ar   = fast_erfc_ps_512(ar, exp_neg);
            __m512 erfc_kr   = _mm512_mul_ps(erfc_ar, rsqrt);       /* erfc/r */
            __m512 atmvirial = _mm512_fmadd_ps(two_absp_v512, exp_neg, erfc_kr);

            /* Energy: eps4*(sr12-sr6) + q1q2*erfc/r, zeroed outside cutoff */
            __m512 eps4  = _mm512_mul_ps(_mm512_set1_ps(4.f),  eps_v);
            __m512 eps24 = _mm512_mul_ps(_mm512_set1_ps(24.f), eps_v);
            __m512 uij = _mm512_maskz_add_ps(mask,
                             _mm512_mul_ps(eps4, _mm512_sub_ps(sr12, sr6)),
                             _mm512_mul_ps(q1q2_v, erfc_kr));

            /* Force magnitude / r^2, zeroed outside cutoff */
            __m512 fij_n = _mm512_fmadd_ps(q1q2_v, atmvirial,
                               _mm512_mul_ps(eps24,
                                   _mm512_fmsub_ps(_mm512_set1_ps(2.f), sr12, sr6)));
            __m512 fij = _mm512_maskz_mul_ps(mask, fij_n,
                             _mm512_mul_ps(rsqrt, rsqrt));

            /* Force components */
            __m512 fx = _mm512_mul_ps(fij, dx);
            __m512 fy = _mm512_mul_ps(fij, dy);
            __m512 fz = _mm512_mul_ps(fij, dz);

            /* Accumulate force on atm1 (horizontal reduction deferred to end) */
            fx1_acc = _mm512_fmadd_ps(fx, massinv1_v512, fx1_acc);
            fy1_acc = _mm512_fmadd_ps(fy, massinv1_v512, fy1_acc);
            fz1_acc = _mm512_fmadd_ps(fz, massinv1_v512, fz1_acc);

            /* Energy: full pair energy, whether atm2 is local or ghost */
            epot_loc += (double)_mm512_reduce_add_ps(uij);

            /* Newton's 3rd law scatter — scalar over 16 lanes */
            float fx_a[16], fy_a[16], fz_a[16];
            int   atm2_a[16], type2_a[16];
            _mm512_storeu_ps(fx_a, fx);
            _mm512_storeu_ps(fy_a, fy);
            _mm512_storeu_ps(fz_a, fz);
            _mm512_storeu_si512((__m512i*)atm2_a, atm2_0);
            _mm512_storeu_si512((__m512i*)type2_a, type2_0);

            for (int lane = 0; lane < 16; lane++) {
                if (!((mask >> lane) & 1)) continue;   /* outside the cutoff */
                int    a   = atm2_a[lane];
                float  mi2 = massinv_arr[type2_a[lane]];
                ax[a] -= (double)(fx_a[lane] * mi2);
                ay[a] -= (double)(fy_a[lane] * mi2);
                az[a] -= (double)(fz_a[lane] * mi2);
            }
        } /* end AVX-512 16-wide loop */

        /* Horizontal reduction of atm1 force accumulators */
        fx1 += (double)_mm512_reduce_add_ps(fx1_acc);
        fy1 += (double)_mm512_reduce_add_ps(fy1_acc);
        fz1 += (double)_mm512_reduce_add_ps(fz1_acc);
        } /* AVX-512 block */
#endif /* __AVX512F__ */

        /* ================================================================
         * NEON 4-wide loop (aarch64 / Apple Silicon)
         * ================================================================ */
#ifdef __aarch64__
        {
        float32x4_t fx1_acc = vdupq_n_f32(0.f);
        float32x4_t fy1_acc = vdupq_n_f32(0.f);
        float32x4_t fz1_acc = vdupq_n_f32(0.f);
        const float32x4_t rx1_v      = vdupq_n_f32(rx1);
        const float32x4_t ry1_v      = vdupq_n_f32(ry1);
        const float32x4_t rz1_v      = vdupq_n_f32(rz1);
        const float32x4_t massinv1_v = vdupq_n_f32(massinv1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            float eps_a[4]  = { eps_table[t0*ntype+type1_0],  eps_table[t1*ntype+type1_0],
                                 eps_table[t2*ntype+type1_0],  eps_table[t3*ntype+type1_0] };
            float sig_a[4]  = { sigmasq_table[t0*ntype+type1_0], sigmasq_table[t1*ntype+type1_0],
                                 sigmasq_table[t2*ntype+type1_0], sigmasq_table[t3*ntype+type1_0] };
            float q1q2_a[4] = { q1q2_table[t0*ntype+type1_0], q1q2_table[t1*ntype+type1_0],
                                 q1q2_table[t2*ntype+type1_0], q1q2_table[t3*ntype+type1_0] };
            float32x4_t eps_v  = vld1q_f32(eps_a);
            float32x4_t sig_v  = vld1q_f32(sig_a);
            float32x4_t q1q2_v = vld1q_f32(q1q2_a);

            float rx_a[4] = {rx[a0],rx[a1],rx[a2],rx[a3]};
            float ry_a[4] = {ry[a0],ry[a1],ry[a2],ry[a3]};
            float rz_a[4] = {rz[a0],rz[a1],rz[a2],rz[a3]};
            float32x4_t rx2_v = vld1q_f32(rx_a);
            float32x4_t ry2_v = vld1q_f32(ry_a);
            float32x4_t rz2_v = vld1q_f32(rz_a);

            float32x4_t dx = vsubq_f32(rx1_v, rx2_v);
            float32x4_t dy = vsubq_f32(ry1_v, ry2_v);
            float32x4_t dz = vsubq_f32(rz1_v, rz2_v);
            float32x4_t rijsq = vfmaq_f32(vfmaq_f32(vmulq_f32(dx,dx), dy,dy), dz,dz);

            uint32x4_t mask = vcltq_f32(rijsq, rcutsq_v);
            if (vmaxvq_u32(mask) == 0) continue;

            float32x4_t rsqrt = vrsqrteq_f32(rijsq);
            rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));
            float32x4_t r_v = vmulq_f32(rijsq, rsqrt);

            float32x4_t sr2  = vmulq_f32(sig_v, vmulq_f32(rsqrt, rsqrt));
            float32x4_t sr6  = vmulq_f32(sr2, vmulq_f32(sr2, sr2));
            float32x4_t sr12 = vmulq_f32(sr6, sr6);

            float32x4_t ar        = vmulq_f32(alpha_v, r_v);
            float32x4_t exp_neg   = fast_exp_neon(vnegq_f32(vmulq_f32(ar, ar)));
            float32x4_t erfc_ar   = fast_erfc_neon(ar, exp_neg);
            float32x4_t erfc_kr   = vmulq_f32(erfc_ar, rsqrt);
            float32x4_t atmvirial = vfmaq_f32(erfc_kr, two_absp_v, exp_neg);

            float32x4_t eps4  = vmulq_f32(vdupq_n_f32(4.f),  eps_v);
            float32x4_t eps24 = vmulq_f32(vdupq_n_f32(24.f), eps_v);
            float32x4_t uij_raw = vfmaq_f32(vmulq_f32(q1q2_v, erfc_kr),
                                             eps4, vsubq_f32(sr12, sr6));
            float32x4_t uij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(uij_raw)));

            float32x4_t fij_n = vfmaq_f32(vmulq_f32(q1q2_v, atmvirial),
                                            eps24, vsubq_f32(vaddq_f32(sr12,sr12), sr6));
            float32x4_t fij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(
                                  vmulq_f32(fij_n, vmulq_f32(rsqrt, rsqrt)))));

            float32x4_t fx = vmulq_f32(fij, dx);
            float32x4_t fy = vmulq_f32(fij, dy);
            float32x4_t fz = vmulq_f32(fij, dz);

            fx1_acc = vfmaq_f32(fx1_acc, fx, massinv1_v);
            fy1_acc = vfmaq_f32(fy1_acc, fy, massinv1_v);
            fz1_acc = vfmaq_f32(fz1_acc, fz, massinv1_v);

            float uij_a4[4], fx_a4[4], fy_a4[4], fz_a4[4];
            vst1q_f32(uij_a4, uij); vst1q_f32(fx_a4, fx);
            vst1q_f32(fy_a4, fy);   vst1q_f32(fz_a4, fz);
            const int   atm2_a4[4] = {a0, a1, a2, a3};
            const float mi2_a4[4]  = { massinv_arr[t0], massinv_arr[t1],
                                        massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a4[lane];
                epot_loc += (double)uij_a4[lane];
                ax[a] -= (double)(fx_a4[lane] * mi2_a4[lane]);
                ay[a] -= (double)(fy_a4[lane] * mi2_a4[lane]);
                az[a] -= (double)(fz_a4[lane] * mi2_a4[lane]);
            }
        }
        fx1 += (double)vaddvq_f32(fx1_acc);
        fy1 += (double)vaddvq_f32(fy1_acc);
        fz1 += (double)vaddvq_f32(fz1_acc);
        } /* NEON block */
#endif /* __aarch64__ */

        /* ================================================================
         * SSE 4-wide loop: handles the 4-to-15 element tail on AVX-512
         * machines, and is the primary vectorized path on non-AVX-512 x86.
         * ================================================================ */
#ifndef __aarch64__
        {
        __m128 rx1_v = _mm_set1_ps(rx1);
        __m128 ry1_v = _mm_set1_ps(ry1);
        __m128 rz1_v = _mm_set1_ps(rz1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]   - 1;
            int a1 = neigh[k+1] - 1;
            int a2 = neigh[k+2] - 1;
            int a3 = neigh[k+3] - 1;

            int t0 = AtomType[AtomId[a0]-1] - 1;
            int t1 = AtomType[AtomId[a1]-1] - 1;
            int t2 = AtomType[AtomId[a2]-1] - 1;
            int t3 = AtomType[AtomId[a3]-1] - 1;

            __m128 eps_v = _mm_set_ps(
                eps_table[t3*ntype + type1_0], eps_table[t2*ntype + type1_0],
                eps_table[t1*ntype + type1_0], eps_table[t0*ntype + type1_0]);
            __m128 sig_v = _mm_set_ps(
                sigmasq_table[t3*ntype + type1_0], sigmasq_table[t2*ntype + type1_0],
                sigmasq_table[t1*ntype + type1_0], sigmasq_table[t0*ntype + type1_0]);
            __m128 q1q2_v = _mm_set_ps(
                q1q2_table[t3*ntype + type1_0], q1q2_table[t2*ntype + type1_0],
                q1q2_table[t1*ntype + type1_0], q1q2_table[t0*ntype + type1_0]);

            __m128 rx2_v = _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]);
            __m128 ry2_v = _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]);
            __m128 rz2_v = _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]);

            __m128 dx = _mm_sub_ps(rx1_v, rx2_v);
            __m128 dy = _mm_sub_ps(ry1_v, ry2_v);
            __m128 dz = _mm_sub_ps(rz1_v, rz2_v);

            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            __m128 mask = _mm_cmplt_ps(rijsq, rcutsq_v);
            if (_mm_movemask_ps(mask) == 0) continue;

            __m128 rsqrt = _mm_rsqrt_ps(rijsq);
            rsqrt = _mm_mul_ps(rsqrt, _mm_sub_ps(_mm_set1_ps(1.5f),
                    _mm_mul_ps(_mm_set1_ps(0.5f),
                    _mm_mul_ps(rijsq, _mm_mul_ps(rsqrt, rsqrt)))));
            __m128 r_v = _mm_mul_ps(rijsq, rsqrt);

            __m128 sr2  = _mm_mul_ps(sig_v, _mm_mul_ps(rsqrt, rsqrt));
            __m128 sr6  = _mm_mul_ps(sr2, _mm_mul_ps(sr2, sr2));
            __m128 sr12 = _mm_mul_ps(sr6, sr6);

            __m128 ar        = _mm_mul_ps(alpha_v, r_v);
            __m128 exp_neg   = fast_exp_ps(_mm_sub_ps(zero_v, _mm_mul_ps(ar, ar)));
            __m128 erfc_ar   = fast_erfc_ps(ar, exp_neg);
            __m128 erfc_kr   = _mm_mul_ps(erfc_ar, rsqrt);
            __m128 atmvirial = _mm_add_ps(erfc_kr,
                               _mm_mul_ps(two_absp_v, exp_neg));

            __m128 eps4  = _mm_mul_ps(_mm_set1_ps(4.f),  eps_v);
            __m128 eps24 = _mm_mul_ps(_mm_set1_ps(24.f), eps_v);
            __m128 uij = _mm_and_ps(mask,
                         _mm_add_ps(_mm_mul_ps(eps4, _mm_sub_ps(sr12, sr6)),
                                    _mm_mul_ps(q1q2_v, erfc_kr)));
            __m128 fij_n = _mm_add_ps(
                _mm_mul_ps(eps24, _mm_sub_ps(_mm_add_ps(sr12,sr12), sr6)),
                _mm_mul_ps(q1q2_v, atmvirial));
            __m128 fij = _mm_and_ps(mask,
                         _mm_mul_ps(fij_n, _mm_mul_ps(rsqrt, rsqrt)));

            __m128 fx = _mm_mul_ps(fij, dx);
            __m128 fy = _mm_mul_ps(fij, dy);
            __m128 fz = _mm_mul_ps(fij, dz);

            float uij_a[4], fx_a[4], fy_a[4], fz_a[4];
            _mm_storeu_ps(uij_a, uij);
            _mm_storeu_ps(fx_a, fx);
            _mm_storeu_ps(fy_a, fy);
            _mm_storeu_ps(fz_a, fz);

            int   atm2_a[4] = {a0, a1, a2, a3};
            float mi2_a[4]  = {
                massinv_arr[t0], massinv_arr[t1],
                massinv_arr[t2], massinv_arr[t3]};

            for (int lane = 0; lane < 4; lane++) {
                int    a = atm2_a[lane];
                double u = (double)uij_a[lane];
                fx1 += (double)(fx_a[lane] * massinv1);
                fy1 += (double)(fy_a[lane] * massinv1);
                fz1 += (double)(fz_a[lane] * massinv1);
                epot_loc += u;
                ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
            }
        }
        } /* SSE block */
#endif /* !__aarch64__ */

        /* ================================================================
         * Scalar tail
         * ================================================================ */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            float eps     = eps_table    [t*ntype + type1_0];
            float sigmasq = sigmasq_table[t*ntype + type1_0];
            float q1q2    = q1q2_table   [t*ntype + type1_0];

            float rxij = rx1 - rx[a];
            float ryij = ry1 - ry[a];
            float rzij = rz1 - rz[a];
            float rsq = rxij*rxij + ryij*ryij + rzij*rzij;
            if (rsq >= rcutsq) continue;

            float rij   = sqrtf(rsq);
            float sr2   = sigmasq / rsq;
            float sr6   = sr2*sr2*sr2;
            float sr12  = sr6*sr6;
            float erfc_kr   = erfcf(alpha*rij) / rij;
            float atmvirial = erfc_kr + two_absp * expf(-(alpha*rij)*(alpha*rij));
            float uij = 4.f*eps*(sr12-sr6) + q1q2*erfc_kr;
            float fij = (24.f*eps*(2.f*sr12-sr6) + q1q2*atmvirial) / rsq;

            fx1 += (double)(fij * rxij * massinv1);
            fy1 += (double)(fij * ryij * massinv1);
            fz1 += (double)(fij * rzij * massinv1);
            epot_loc += (double)uij;
            ax[a] -= (double)(fij * rxij * massinv_arr[t]);
            ay[a] -= (double)(fij * ryij * massinv_arr[t]);
            az[a] -= (double)(fij * rzij * massinv_arr[t]);
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}

/* ================================================================
 * forces_lj_mdf_avx_: LJ + Ewald + MDF taper
 *
 * Same pair tables as forces_lj_avx_ (epsilon, sigmasq, q1q2).
 * Extra scalars: r_mdf_p (inner taper onset), rcut_p (outer cutoff).
 * MDF taper:
 *   x = (r - r_mdf) / (rcut - r_mdf), clamped to [0,1]
 *   fx   = (1-x)^3*(1+3x+6x^2)    for r > r_mdf; else 1
 *   dfdx = 30*(x*(1-x))^2          for r > r_mdf; else 0
 *   U  = u_lj*fx + q1q2*erfc/r
 *   f  = (24*eps*(2*sr12-sr6)*fx + r*u_lj*inv_dr*dfdx + q1q2*atmvirial) / r^2
 *
 * Does NOT reset ePot/ax/ay/az — accumulates into Fortran-zeroed arrays.
 * ================================================================ */
void forces_lj_mdf_avx_(
    const float * __restrict__ rx, const float * __restrict__ ry, const float * __restrict__ rz,
    const float *box_p, const float *rcutsq_p,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double * __restrict__ ax, double * __restrict__ ay, double * __restrict__ az,
    double *ePot,
    const int   *AtomType, const int *AtomId,
    const int   *N_p,
    const float *eps_table,
    const float *sigmasq_table,
    const float *q1q2_table,
    const float *massinv_arr,
    const int   *ntype_p,
    const float *alpha_p,
    const float *alpha_by_sqrt_pi_p,
    const float *r_mdf_p,
    const float *rcut_p)
{
    int N = *N_p, ntype = *ntype_p, max_buf = *max_buf_p;
    float rcutsq      = *rcutsq_p;
    float alpha       = *alpha_p;
    float two_absp    = 2.f * (*alpha_by_sqrt_pi_p);
    float r_mdf       = *r_mdf_p;
    float delta_r     = *rcut_p - r_mdf;
    float inv_delta_r = 1.f / delta_r;

#ifdef __AVX512F__
    const __m512  rcutsq_v512   = _mm512_set1_ps(rcutsq);
    const __m512  alpha_v512    = _mm512_set1_ps(alpha);
    const __m512  two_absp_v512 = _mm512_set1_ps(two_absp);
    const __m512i one_i512      = _mm512_set1_epi32(1);
    const __m512  r_mdf_v512    = _mm512_set1_ps(r_mdf);
    const __m512  inv_dr_v512   = _mm512_set1_ps(inv_delta_r);
#endif

#ifdef __aarch64__
    const float32x4_t rcutsq_v   = vdupq_n_f32(rcutsq);
    const float32x4_t alpha_v    = vdupq_n_f32(alpha);
    const float32x4_t two_absp_v = vdupq_n_f32(two_absp);
    const float32x4_t r_mdf_v    = vdupq_n_f32(r_mdf);
    const float32x4_t inv_dr_v   = vdupq_n_f32(inv_delta_r);
#else
    const __m128 rcutsq_v    = _mm_set1_ps(rcutsq);
    const __m128 alpha_v     = _mm_set1_ps(alpha);
    const __m128 two_absp_v  = _mm_set1_ps(two_absp);
    const __m128 zero_v      = _mm_setzero_ps();
    const __m128 r_mdf_v128  = _mm_set1_ps(r_mdf);
    const __m128 inv_dr_v128 = _mm_set1_ps(inv_delta_r);
#endif

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {

        int   type1_0  = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1 = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];

        int tot = total[atm1_0];
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;
        int k = 0;

#ifdef __AVX512F__
        {
        __m512 fx1_acc = _mm512_setzero_ps();
        __m512 fy1_acc = _mm512_setzero_ps();
        __m512 fz1_acc = _mm512_setzero_ps();

        const __m512  massinv1_v512 = _mm512_set1_ps(massinv1);
        const __m512i ntype_v512    = _mm512_set1_epi32(ntype);
        const __m512i type1_0_v512  = _mm512_set1_epi32(type1_0);

        for (; k <= tot - 16; k += 16) {

            __m512i atm2_f = _mm512_loadu_si512((const __m512i*)(neigh + k));
            __m512i atm2_0 = _mm512_sub_epi32(atm2_f, one_i512);

            __m512 rx2 = _mm512_i32gather_ps(atm2_0, rx, 4);
            __m512 ry2 = _mm512_i32gather_ps(atm2_0, ry, 4);
            __m512 rz2 = _mm512_i32gather_ps(atm2_0, rz, 4);

            __m512i gid2_f  = _mm512_i32gather_epi32(atm2_0, AtomId,   4);
            __m512i gid2_0  = _mm512_sub_epi32(gid2_f, one_i512);
            __m512i type2_f = _mm512_i32gather_epi32(gid2_0, AtomType, 4);
            __m512i type2_0 = _mm512_sub_epi32(type2_f, one_i512);

            __m512i ff_idx = _mm512_add_epi32(
                                 _mm512_mullo_epi32(type2_0, ntype_v512),
                                 type1_0_v512);

            __m512 eps_v  = _mm512_i32gather_ps(ff_idx, eps_table,     4);
            __m512 sig_v  = _mm512_i32gather_ps(ff_idx, sigmasq_table,  4);
            __m512 q1q2_v = _mm512_i32gather_ps(ff_idx, q1q2_table,    4);

            __m512 dx = _mm512_sub_ps(_mm512_set1_ps(rx1), rx2);
            __m512 dy = _mm512_sub_ps(_mm512_set1_ps(ry1), ry2);
            __m512 dz = _mm512_sub_ps(_mm512_set1_ps(rz1), rz2);

            __m512 rijsq = _mm512_fmadd_ps(dz, dz,
                               _mm512_fmadd_ps(dy, dy,
                               _mm512_mul_ps(dx, dx)));

            __mmask16 mask = _mm512_cmp_ps_mask(rijsq, rcutsq_v512, _CMP_LT_OQ);
            if (mask == 0) continue;

            __m512 rsqrt = _mm512_rsqrt14_ps(rijsq);
            rsqrt = _mm512_mul_ps(rsqrt,
                        _mm512_fnmadd_ps(
                            _mm512_mul_ps(_mm512_set1_ps(0.5f), rijsq),
                            _mm512_mul_ps(rsqrt, rsqrt),
                            _mm512_set1_ps(1.5f)));
            __m512 r_v = _mm512_mul_ps(rijsq, rsqrt);

            /* LJ */
            __m512 sr2  = _mm512_mul_ps(sig_v, _mm512_mul_ps(rsqrt, rsqrt));
            __m512 sr6  = _mm512_mul_ps(sr2, _mm512_mul_ps(sr2, sr2));
            __m512 sr12 = _mm512_mul_ps(sr6, sr6);

            /* Ewald */
            __m512 ar      = _mm512_mul_ps(alpha_v512, r_v);
            __m512 exp_neg = fast_exp_ps_512(
                                 _mm512_sub_ps(_mm512_setzero_ps(),
                                               _mm512_mul_ps(ar, ar)));
            __m512 erfc_ar   = fast_erfc_ps_512(ar, exp_neg);
            __m512 erfc_kr   = _mm512_mul_ps(erfc_ar, rsqrt);
            __m512 atmvirial = _mm512_fmadd_ps(two_absp_v512, exp_neg, erfc_kr);

            /* MDF taper */
            __m512 x_v = _mm512_mul_ps(_mm512_sub_ps(r_v, r_mdf_v512), inv_dr_v512);
            x_v = _mm512_max_ps(_mm512_setzero_ps(),
                      _mm512_min_ps(_mm512_set1_ps(1.f), x_v));
            __mmask16 mdf_mask = _mm512_cmp_ps_mask(r_v, r_mdf_v512, _CMP_GT_OQ);
            __m512 one_m_x = _mm512_sub_ps(_mm512_set1_ps(1.f), x_v);
            __m512 omx3    = _mm512_mul_ps(_mm512_mul_ps(one_m_x, one_m_x), one_m_x);
            __m512 poly    = _mm512_fmadd_ps(_mm512_set1_ps(6.f),
                                 _mm512_mul_ps(x_v, x_v),
                                 _mm512_fmadd_ps(_mm512_set1_ps(3.f), x_v,
                                                 _mm512_set1_ps(1.f)));
            __m512 fx_v    = _mm512_mask_blend_ps(mdf_mask, _mm512_set1_ps(1.f),
                                 _mm512_mul_ps(omx3, poly));
            __m512 x_omx   = _mm512_mul_ps(x_v, one_m_x);
            __m512 dfdx_v  = _mm512_mask_mul_ps(_mm512_setzero_ps(), mdf_mask,
                                 _mm512_set1_ps(30.f),
                                 _mm512_mul_ps(x_omx, x_omx));

            /* LJ+MDF energy and force */
            __m512 u_lj  = _mm512_mul_ps(_mm512_set1_ps(4.f),
                               _mm512_mul_ps(eps_v, _mm512_sub_ps(sr12, sr6)));
            __m512 lj_pl = _mm512_mul_ps(_mm512_set1_ps(24.f),
                               _mm512_mul_ps(eps_v,
                                   _mm512_fmsub_ps(_mm512_set1_ps(2.f), sr12, sr6)));
            __m512 f_lj  = _mm512_fmadd_ps(
                               _mm512_mul_ps(r_v, _mm512_mul_ps(u_lj, inv_dr_v512)),
                               dfdx_v,
                               _mm512_mul_ps(lj_pl, fx_v));
            __m512 uij   = _mm512_maskz_mov_ps(mask,
                               _mm512_fmadd_ps(u_lj, fx_v,
                                   _mm512_mul_ps(q1q2_v, erfc_kr)));
            __m512 fij_n = _mm512_fmadd_ps(q1q2_v, atmvirial, f_lj);
            __m512 fij   = _mm512_maskz_mul_ps(mask, fij_n,
                               _mm512_mul_ps(rsqrt, rsqrt));

            __m512 fx = _mm512_mul_ps(fij, dx);
            __m512 fy = _mm512_mul_ps(fij, dy);
            __m512 fz = _mm512_mul_ps(fij, dz);

            fx1_acc = _mm512_fmadd_ps(fx, massinv1_v512, fx1_acc);
            fy1_acc = _mm512_fmadd_ps(fy, massinv1_v512, fy1_acc);
            fz1_acc = _mm512_fmadd_ps(fz, massinv1_v512, fz1_acc);

            /* Energy: full pair energy, whether atm2 is local or ghost */
            epot_loc += (double)_mm512_reduce_add_ps(uij);

            float fx_a[16], fy_a[16], fz_a[16];
            int   atm2_a[16], type2_a[16];
            _mm512_storeu_ps(fx_a, fx);
            _mm512_storeu_ps(fy_a, fy);
            _mm512_storeu_ps(fz_a, fz);
            _mm512_storeu_si512((__m512i*)atm2_a, atm2_0);
            _mm512_storeu_si512((__m512i*)type2_a, type2_0);

            for (int lane = 0; lane < 16; lane++) {
                if (!((mask >> lane) & 1)) continue;   /* outside the cutoff */
                int   a   = atm2_a[lane];
                float mi2 = massinv_arr[type2_a[lane]];
                ax[a] -= (double)(fx_a[lane] * mi2);
                ay[a] -= (double)(fy_a[lane] * mi2);
                az[a] -= (double)(fz_a[lane] * mi2);
            }
        }

        fx1 += (double)_mm512_reduce_add_ps(fx1_acc);
        fy1 += (double)_mm512_reduce_add_ps(fy1_acc);
        fz1 += (double)_mm512_reduce_add_ps(fz1_acc);
        } /* AVX-512 block */
#endif /* __AVX512F__ */

        /* NEON 4-wide (aarch64) */
#ifdef __aarch64__
        {
        float32x4_t fx1_acc = vdupq_n_f32(0.f);
        float32x4_t fy1_acc = vdupq_n_f32(0.f);
        float32x4_t fz1_acc = vdupq_n_f32(0.f);
        const float32x4_t rx1_v      = vdupq_n_f32(rx1);
        const float32x4_t ry1_v      = vdupq_n_f32(ry1);
        const float32x4_t rz1_v      = vdupq_n_f32(rz1);
        const float32x4_t massinv1_v = vdupq_n_f32(massinv1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            float eps_a[4]  = { eps_table[t0*ntype+type1_0],  eps_table[t1*ntype+type1_0],
                                 eps_table[t2*ntype+type1_0],  eps_table[t3*ntype+type1_0] };
            float sig_a[4]  = { sigmasq_table[t0*ntype+type1_0], sigmasq_table[t1*ntype+type1_0],
                                 sigmasq_table[t2*ntype+type1_0], sigmasq_table[t3*ntype+type1_0] };
            float q1q2_a[4] = { q1q2_table[t0*ntype+type1_0], q1q2_table[t1*ntype+type1_0],
                                 q1q2_table[t2*ntype+type1_0], q1q2_table[t3*ntype+type1_0] };
            float32x4_t eps_v  = vld1q_f32(eps_a);
            float32x4_t sig_v  = vld1q_f32(sig_a);
            float32x4_t q1q2_v = vld1q_f32(q1q2_a);

            float rx_a[4]={rx[a0],rx[a1],rx[a2],rx[a3]};
            float ry_a[4]={ry[a0],ry[a1],ry[a2],ry[a3]};
            float rz_a[4]={rz[a0],rz[a1],rz[a2],rz[a3]};
            float32x4_t rx2_v=vld1q_f32(rx_a), ry2_v=vld1q_f32(ry_a), rz2_v=vld1q_f32(rz_a);

            float32x4_t dx = vsubq_f32(rx1_v, rx2_v);
            float32x4_t dy = vsubq_f32(ry1_v, ry2_v);
            float32x4_t dz = vsubq_f32(rz1_v, rz2_v);
            float32x4_t rijsq = vfmaq_f32(vfmaq_f32(vmulq_f32(dx,dx), dy,dy), dz,dz);

            uint32x4_t mask = vcltq_f32(rijsq, rcutsq_v);
            if (vmaxvq_u32(mask) == 0) continue;

            float32x4_t rsqrt = vrsqrteq_f32(rijsq);
            rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));
            float32x4_t r_v = vmulq_f32(rijsq, rsqrt);

            float32x4_t sr2  = vmulq_f32(sig_v, vmulq_f32(rsqrt, rsqrt));
            float32x4_t sr6  = vmulq_f32(sr2, vmulq_f32(sr2, sr2));
            float32x4_t sr12 = vmulq_f32(sr6, sr6);

            float32x4_t ar        = vmulq_f32(alpha_v, r_v);
            float32x4_t exp_neg   = fast_exp_neon(vnegq_f32(vmulq_f32(ar, ar)));
            float32x4_t erfc_ar   = fast_erfc_neon(ar, exp_neg);
            float32x4_t erfc_kr   = vmulq_f32(erfc_ar, rsqrt);
            float32x4_t atmvirial = vfmaq_f32(erfc_kr, two_absp_v, exp_neg);

            /* MDF taper */
            float32x4_t x_v    = vmaxq_f32(vdupq_n_f32(0.f),
                                     vminq_f32(vdupq_n_f32(1.f),
                                     vmulq_f32(vsubq_f32(r_v, r_mdf_v), inv_dr_v)));
            uint32x4_t mdf_mask = vcgtq_f32(r_v, r_mdf_v);
            float32x4_t one_m_x = vsubq_f32(vdupq_n_f32(1.f), x_v);
            float32x4_t omx3    = vmulq_f32(vmulq_f32(one_m_x, one_m_x), one_m_x);
            float32x4_t poly    = vfmaq_f32(vfmaq_f32(vdupq_n_f32(1.f),
                                                        vdupq_n_f32(3.f), x_v),
                                             vdupq_n_f32(6.f), vmulq_f32(x_v, x_v));
            float32x4_t fx_t    = vbslq_f32(mdf_mask, vmulq_f32(omx3, poly), vdupq_n_f32(1.f));
            float32x4_t x_omx   = vmulq_f32(x_v, one_m_x);
            float32x4_t dfdx_t  = vbslq_f32(mdf_mask,
                                      vmulq_f32(vdupq_n_f32(30.f), vmulq_f32(x_omx, x_omx)),
                                      vdupq_n_f32(0.f));

            float32x4_t eps4  = vmulq_f32(vdupq_n_f32(4.f),  eps_v);
            float32x4_t eps24 = vmulq_f32(vdupq_n_f32(24.f), eps_v);
            float32x4_t u_lj  = vmulq_f32(eps4,  vsubq_f32(sr12, sr6));
            float32x4_t lj_pl = vmulq_f32(eps24, vsubq_f32(vaddq_f32(sr12,sr12), sr6));
            float32x4_t f_lj  = vfmaq_f32(vmulq_f32(lj_pl, fx_t),
                                            vmulq_f32(r_v, vmulq_f32(u_lj, inv_dr_v)),
                                            dfdx_t);
            float32x4_t uij_raw = vfmaq_f32(vmulq_f32(q1q2_v, erfc_kr), u_lj, fx_t);
            float32x4_t uij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(uij_raw)));
            float32x4_t fij_n = vfmaq_f32(f_lj, q1q2_v, atmvirial);
            float32x4_t fij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(
                                  vmulq_f32(fij_n, vmulq_f32(rsqrt, rsqrt)))));

            float32x4_t fx = vmulq_f32(fij, dx);
            float32x4_t fy = vmulq_f32(fij, dy);
            float32x4_t fz = vmulq_f32(fij, dz);
            fx1_acc = vfmaq_f32(fx1_acc, fx, massinv1_v);
            fy1_acc = vfmaq_f32(fy1_acc, fy, massinv1_v);
            fz1_acc = vfmaq_f32(fz1_acc, fz, massinv1_v);

            float uij_a4[4], fx_a4[4], fy_a4[4], fz_a4[4];
            vst1q_f32(uij_a4, uij); vst1q_f32(fx_a4, fx);
            vst1q_f32(fy_a4, fy);   vst1q_f32(fz_a4, fz);
            const int   atm2_a4[4] = {a0, a1, a2, a3};
            const float mi2_a4[4]  = { massinv_arr[t0], massinv_arr[t1],
                                        massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a4[lane];
                epot_loc += (double)uij_a4[lane];
                ax[a] -= (double)(fx_a4[lane] * mi2_a4[lane]);
                ay[a] -= (double)(fy_a4[lane] * mi2_a4[lane]);
                az[a] -= (double)(fz_a4[lane] * mi2_a4[lane]);
            }
        }
        fx1 += (double)vaddvq_f32(fx1_acc);
        fy1 += (double)vaddvq_f32(fy1_acc);
        fz1 += (double)vaddvq_f32(fz1_acc);
        } /* NEON block */
#endif /* __aarch64__ */

        /* SSE 4-wide tail */
#ifndef __aarch64__
        {
        __m128 rx1_v = _mm_set1_ps(rx1);
        __m128 ry1_v = _mm_set1_ps(ry1);
        __m128 rz1_v = _mm_set1_ps(rz1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]   - 1;
            int a1 = neigh[k+1] - 1;
            int a2 = neigh[k+2] - 1;
            int a3 = neigh[k+3] - 1;

            int t0 = AtomType[AtomId[a0]-1] - 1;
            int t1 = AtomType[AtomId[a1]-1] - 1;
            int t2 = AtomType[AtomId[a2]-1] - 1;
            int t3 = AtomType[AtomId[a3]-1] - 1;

            __m128 eps_v = _mm_set_ps(
                eps_table[t3*ntype+type1_0], eps_table[t2*ntype+type1_0],
                eps_table[t1*ntype+type1_0], eps_table[t0*ntype+type1_0]);
            __m128 sig_v = _mm_set_ps(
                sigmasq_table[t3*ntype+type1_0], sigmasq_table[t2*ntype+type1_0],
                sigmasq_table[t1*ntype+type1_0], sigmasq_table[t0*ntype+type1_0]);
            __m128 q1q2_v = _mm_set_ps(
                q1q2_table[t3*ntype+type1_0], q1q2_table[t2*ntype+type1_0],
                q1q2_table[t1*ntype+type1_0], q1q2_table[t0*ntype+type1_0]);

            __m128 rx2_v = _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]);
            __m128 ry2_v = _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]);
            __m128 rz2_v = _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]);

            __m128 dx = _mm_sub_ps(rx1_v, rx2_v);
            __m128 dy = _mm_sub_ps(ry1_v, ry2_v);
            __m128 dz = _mm_sub_ps(rz1_v, rz2_v);

            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            __m128 mask = _mm_cmplt_ps(rijsq, rcutsq_v);
            if (_mm_movemask_ps(mask) == 0) continue;

            __m128 rsqrt = _mm_rsqrt_ps(rijsq);
            rsqrt = _mm_mul_ps(rsqrt, _mm_sub_ps(_mm_set1_ps(1.5f),
                    _mm_mul_ps(_mm_set1_ps(0.5f),
                    _mm_mul_ps(rijsq, _mm_mul_ps(rsqrt, rsqrt)))));
            __m128 r_v = _mm_mul_ps(rijsq, rsqrt);

            __m128 sr2  = _mm_mul_ps(sig_v, _mm_mul_ps(rsqrt, rsqrt));
            __m128 sr6  = _mm_mul_ps(sr2, _mm_mul_ps(sr2, sr2));
            __m128 sr12 = _mm_mul_ps(sr6, sr6);

            __m128 ar        = _mm_mul_ps(alpha_v, r_v);
            __m128 exp_neg   = fast_exp_ps(_mm_sub_ps(zero_v, _mm_mul_ps(ar, ar)));
            __m128 erfc_ar   = fast_erfc_ps(ar, exp_neg);
            __m128 erfc_kr   = _mm_mul_ps(erfc_ar, rsqrt);
            __m128 atmvirial = _mm_add_ps(erfc_kr, _mm_mul_ps(two_absp_v, exp_neg));

            /* MDF taper */
            __m128 x_v128  = _mm_max_ps(_mm_setzero_ps(),
                             _mm_min_ps(_mm_set1_ps(1.f),
                             _mm_mul_ps(_mm_sub_ps(r_v, r_mdf_v128), inv_dr_v128)));
            __m128 mdf_cmp = _mm_cmpgt_ps(r_v, r_mdf_v128);
            __m128 one_m_x = _mm_sub_ps(_mm_set1_ps(1.f), x_v128);
            __m128 omx3    = _mm_mul_ps(_mm_mul_ps(one_m_x, one_m_x), one_m_x);
            __m128 poly    = _mm_add_ps(_mm_mul_ps(_mm_set1_ps(6.f), _mm_mul_ps(x_v128, x_v128)),
                             _mm_add_ps(_mm_mul_ps(_mm_set1_ps(3.f), x_v128), _mm_set1_ps(1.f)));
            __m128 fx128   = _mm_or_ps(_mm_andnot_ps(mdf_cmp, _mm_set1_ps(1.f)),
                                        _mm_and_ps(mdf_cmp, _mm_mul_ps(omx3, poly)));
            __m128 x_omx   = _mm_mul_ps(x_v128, one_m_x);
            __m128 dfdx128 = _mm_and_ps(mdf_cmp,
                             _mm_mul_ps(_mm_set1_ps(30.f), _mm_mul_ps(x_omx, x_omx)));

            __m128 eps4  = _mm_mul_ps(_mm_set1_ps(4.f),  eps_v);
            __m128 eps24 = _mm_mul_ps(_mm_set1_ps(24.f), eps_v);
            __m128 u_lj  = _mm_mul_ps(eps4, _mm_sub_ps(sr12, sr6));
            __m128 lj_pl = _mm_mul_ps(eps24, _mm_sub_ps(_mm_add_ps(sr12,sr12), sr6));
            __m128 f_lj  = _mm_add_ps(_mm_mul_ps(lj_pl, fx128),
                           _mm_mul_ps(_mm_mul_ps(r_v, _mm_mul_ps(u_lj, inv_dr_v128)),
                                      dfdx128));
            __m128 uij   = _mm_and_ps(mask,
                           _mm_add_ps(_mm_mul_ps(u_lj, fx128),
                                      _mm_mul_ps(q1q2_v, erfc_kr)));
            __m128 fij_n = _mm_add_ps(f_lj, _mm_mul_ps(q1q2_v, atmvirial));
            __m128 fij   = _mm_and_ps(mask,
                           _mm_mul_ps(fij_n, _mm_mul_ps(rsqrt, rsqrt)));

            __m128 fx = _mm_mul_ps(fij, dx);
            __m128 fy = _mm_mul_ps(fij, dy);
            __m128 fz = _mm_mul_ps(fij, dz);

            float uij_a[4], fx_a[4], fy_a[4], fz_a[4];
            _mm_storeu_ps(uij_a, uij);
            _mm_storeu_ps(fx_a, fx);
            _mm_storeu_ps(fy_a, fy);
            _mm_storeu_ps(fz_a, fz);

            int   atm2_a[4] = {a0, a1, a2, a3};
            float mi2_a[4]  = {
                massinv_arr[t0], massinv_arr[t1],
                massinv_arr[t2], massinv_arr[t3]};

            for (int lane = 0; lane < 4; lane++) {
                int    a = atm2_a[lane];
                double u = (double)uij_a[lane];
                fx1 += (double)(fx_a[lane] * massinv1);
                fy1 += (double)(fy_a[lane] * massinv1);
                fz1 += (double)(fz_a[lane] * massinv1);
                epot_loc += u;
                ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
            }
        }
        } /* SSE block */
#endif /* !__aarch64__ */

        /* Scalar tail */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            float eps     = eps_table    [t*ntype + type1_0];
            float sigmasq = sigmasq_table[t*ntype + type1_0];
            float q1q2    = q1q2_table   [t*ntype + type1_0];

            float rxij = rx1 - rx[a];
            float ryij = ry1 - ry[a];
            float rzij = rz1 - rz[a];
            float rsq = rxij*rxij + ryij*ryij + rzij*rzij;
            if (rsq >= rcutsq) continue;

            float rij  = sqrtf(rsq);
            float sr2  = sigmasq / rsq;
            float sr6  = sr2*sr2*sr2;
            float sr12 = sr6*sr6;
            float erfc_kr   = erfcf(alpha*rij) / rij;
            float atmvirial = erfc_kr + two_absp * expf(-(alpha*rij)*(alpha*rij));

            float x_s    = (rij > r_mdf) ? (rij - r_mdf) * inv_delta_r : 0.f;
            float omx_s  = 1.f - x_s;
            float fx_s   = (rij > r_mdf)
                               ? omx_s*omx_s*omx_s*(1.f + 3.f*x_s + 6.f*x_s*x_s)
                               : 1.f;
            float dfdx_s = (rij > r_mdf)
                               ? 30.f*(x_s*omx_s)*(x_s*omx_s)
                               : 0.f;

            float u_lj = 4.f*eps*(sr12 - sr6);
            float f_lj = 24.f*eps*(2.f*sr12 - sr6)*fx_s + rij*u_lj*inv_delta_r*dfdx_s;
            float uij  = u_lj*fx_s + q1q2*erfc_kr;
            float fij  = (f_lj + q1q2*atmvirial) / rsq;

            fx1 += (double)(fij * rxij * massinv1);
            fy1 += (double)(fij * ryij * massinv1);
            fz1 += (double)(fij * rzij * massinv1);
            epot_loc += (double)uij;
            ax[a] -= (double)(fij * rxij * massinv_arr[t]);
            ay[a] -= (double)(fij * ryij * massinv_arr[t]);
            az[a] -= (double)(fij * rzij * massinv_arr[t]);
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}

/* ================================================================
 * forces_buck_avx_: Buckingham exp-6 + Ewald
 *
 * U  = A*exp(-r/rho) - C/r^6 + q1q2*erfc(alpha*r)/r
 * f_n = u_rep*(r/rho) - 6*C/r^6    (numerator; divide by r^2 for fij)
 *
 * Tables: A_table, rho_table, C_table, q1q2_table.
 * Does NOT reset ePot/ax/ay/az.
 * ================================================================ */
void forces_buck_avx_(
    const float * __restrict__ rx, const float * __restrict__ ry, const float * __restrict__ rz,
    const float *box_p, const float *rcutsq_p,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double * __restrict__ ax, double * __restrict__ ay, double * __restrict__ az,
    double *ePot,
    const int   *AtomType, const int *AtomId,
    const int   *N_p,
    const float *A_table,
    const float *rho_table,
    const float *C_table,
    const float *q1q2_table,
    const float *massinv_arr,
    const int   *ntype_p,
    const float *alpha_p,
    const float *alpha_by_sqrt_pi_p)
{
    int N = *N_p, ntype = *ntype_p, max_buf = *max_buf_p;
    float rcutsq   = *rcutsq_p;
    float alpha    = *alpha_p;
    float two_absp = 2.f * (*alpha_by_sqrt_pi_p);

#ifdef __AVX512F__
    const __m512  rcutsq_v512   = _mm512_set1_ps(rcutsq);
    const __m512  alpha_v512    = _mm512_set1_ps(alpha);
    const __m512  two_absp_v512 = _mm512_set1_ps(two_absp);
    const __m512i one_i512      = _mm512_set1_epi32(1);
#endif

#ifdef __aarch64__
    const float32x4_t rcutsq_v   = vdupq_n_f32(rcutsq);
    const float32x4_t alpha_v    = vdupq_n_f32(alpha);
    const float32x4_t two_absp_v = vdupq_n_f32(two_absp);
#else
    const __m128 rcutsq_v   = _mm_set1_ps(rcutsq);
    const __m128 alpha_v    = _mm_set1_ps(alpha);
    const __m128 two_absp_v = _mm_set1_ps(two_absp);
    const __m128 zero_v     = _mm_setzero_ps();
#endif

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {

        int   type1_0  = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1 = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];

        int tot = total[atm1_0];
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;
        int k = 0;

#ifdef __AVX512F__
        {
        __m512 fx1_acc = _mm512_setzero_ps();
        __m512 fy1_acc = _mm512_setzero_ps();
        __m512 fz1_acc = _mm512_setzero_ps();

        const __m512  massinv1_v512 = _mm512_set1_ps(massinv1);
        const __m512i ntype_v512    = _mm512_set1_epi32(ntype);
        const __m512i type1_0_v512  = _mm512_set1_epi32(type1_0);

        for (; k <= tot - 16; k += 16) {

            __m512i atm2_f = _mm512_loadu_si512((const __m512i*)(neigh + k));
            __m512i atm2_0 = _mm512_sub_epi32(atm2_f, one_i512);

            __m512 rx2 = _mm512_i32gather_ps(atm2_0, rx, 4);
            __m512 ry2 = _mm512_i32gather_ps(atm2_0, ry, 4);
            __m512 rz2 = _mm512_i32gather_ps(atm2_0, rz, 4);

            __m512i gid2_f  = _mm512_i32gather_epi32(atm2_0, AtomId,   4);
            __m512i gid2_0  = _mm512_sub_epi32(gid2_f, one_i512);
            __m512i type2_f = _mm512_i32gather_epi32(gid2_0, AtomType, 4);
            __m512i type2_0 = _mm512_sub_epi32(type2_f, one_i512);

            __m512i ff_idx = _mm512_add_epi32(
                                 _mm512_mullo_epi32(type2_0, ntype_v512),
                                 type1_0_v512);

            __m512 A_v    = _mm512_i32gather_ps(ff_idx, A_table,    4);
            __m512 rho_v  = _mm512_i32gather_ps(ff_idx, rho_table,  4);
            __m512 C_v    = _mm512_i32gather_ps(ff_idx, C_table,    4);
            __m512 q1q2_v = _mm512_i32gather_ps(ff_idx, q1q2_table, 4);

            __m512 dx = _mm512_sub_ps(_mm512_set1_ps(rx1), rx2);
            __m512 dy = _mm512_sub_ps(_mm512_set1_ps(ry1), ry2);
            __m512 dz = _mm512_sub_ps(_mm512_set1_ps(rz1), rz2);

            __m512 rijsq = _mm512_fmadd_ps(dz, dz,
                               _mm512_fmadd_ps(dy, dy,
                               _mm512_mul_ps(dx, dx)));

            __mmask16 mask = _mm512_cmp_ps_mask(rijsq, rcutsq_v512, _CMP_LT_OQ);
            if (mask == 0) continue;

            __m512 rsqrt = _mm512_rsqrt14_ps(rijsq);
            rsqrt = _mm512_mul_ps(rsqrt,
                        _mm512_fnmadd_ps(
                            _mm512_mul_ps(_mm512_set1_ps(0.5f), rijsq),
                            _mm512_mul_ps(rsqrt, rsqrt),
                            _mm512_set1_ps(1.5f)));
            __m512 r_v = _mm512_mul_ps(rijsq, rsqrt);

            /* sr6 = 1/r^6 */
            __m512 rsq2 = _mm512_mul_ps(rsqrt, rsqrt);
            __m512 sr6  = _mm512_mul_ps(_mm512_mul_ps(rsq2, rsq2), rsq2);

            /* exp(-r/rho) */
            __m512 rho_safe = _mm512_max_ps(rho_v, _mm512_set1_ps(1e-6f));
            __m512 exp_rep  = fast_exp_ps_512(
                                  _mm512_div_ps(
                                      _mm512_sub_ps(_mm512_setzero_ps(), r_v),
                                      rho_safe));

            /* Ewald */
            __m512 ar      = _mm512_mul_ps(alpha_v512, r_v);
            __m512 exp_neg = fast_exp_ps_512(
                                 _mm512_sub_ps(_mm512_setzero_ps(),
                                               _mm512_mul_ps(ar, ar)));
            __m512 erfc_ar   = fast_erfc_ps_512(ar, exp_neg);
            __m512 erfc_kr   = _mm512_mul_ps(erfc_ar, rsqrt);
            __m512 atmvirial = _mm512_fmadd_ps(two_absp_v512, exp_neg, erfc_kr);

            /* Buckingham energy and force */
            __m512 u_rep    = _mm512_mul_ps(A_v, exp_rep);
            __m512 u_att    = _mm512_mul_ps(C_v, sr6);
            __m512 u_buck   = _mm512_sub_ps(u_rep, u_att);
            __m512 r_ov_rho = _mm512_div_ps(r_v, rho_safe);
            __m512 f_buck_n = _mm512_fmsub_ps(u_rep, r_ov_rho,
                                  _mm512_mul_ps(_mm512_set1_ps(6.f), u_att));

            __m512 uij   = _mm512_maskz_add_ps(mask, u_buck,
                               _mm512_mul_ps(q1q2_v, erfc_kr));
            __m512 fij_n = _mm512_fmadd_ps(q1q2_v, atmvirial, f_buck_n);
            __m512 fij   = _mm512_maskz_mul_ps(mask, fij_n,
                               _mm512_mul_ps(rsqrt, rsqrt));

            __m512 fx = _mm512_mul_ps(fij, dx);
            __m512 fy = _mm512_mul_ps(fij, dy);
            __m512 fz = _mm512_mul_ps(fij, dz);

            fx1_acc = _mm512_fmadd_ps(fx, massinv1_v512, fx1_acc);
            fy1_acc = _mm512_fmadd_ps(fy, massinv1_v512, fy1_acc);
            fz1_acc = _mm512_fmadd_ps(fz, massinv1_v512, fz1_acc);

            /* Energy: full pair energy, whether atm2 is local or ghost */
            epot_loc += (double)_mm512_reduce_add_ps(uij);

            float fx_a[16], fy_a[16], fz_a[16];
            int   atm2_a[16], type2_a[16];
            _mm512_storeu_ps(fx_a, fx);
            _mm512_storeu_ps(fy_a, fy);
            _mm512_storeu_ps(fz_a, fz);
            _mm512_storeu_si512((__m512i*)atm2_a, atm2_0);
            _mm512_storeu_si512((__m512i*)type2_a, type2_0);

            for (int lane = 0; lane < 16; lane++) {
                if (!((mask >> lane) & 1)) continue;   /* outside the cutoff */
                int   a   = atm2_a[lane];
                float mi2 = massinv_arr[type2_a[lane]];
                ax[a] -= (double)(fx_a[lane] * mi2);
                ay[a] -= (double)(fy_a[lane] * mi2);
                az[a] -= (double)(fz_a[lane] * mi2);
            }
        }

        fx1 += (double)_mm512_reduce_add_ps(fx1_acc);
        fy1 += (double)_mm512_reduce_add_ps(fy1_acc);
        fz1 += (double)_mm512_reduce_add_ps(fz1_acc);
        } /* AVX-512 block */
#endif /* __AVX512F__ */

        /* NEON 4-wide (aarch64) */
#ifdef __aarch64__
        {
        float32x4_t fx1_acc = vdupq_n_f32(0.f);
        float32x4_t fy1_acc = vdupq_n_f32(0.f);
        float32x4_t fz1_acc = vdupq_n_f32(0.f);
        const float32x4_t rx1_v      = vdupq_n_f32(rx1);
        const float32x4_t ry1_v      = vdupq_n_f32(ry1);
        const float32x4_t rz1_v      = vdupq_n_f32(rz1);
        const float32x4_t massinv1_v = vdupq_n_f32(massinv1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            float A_a[4]    = { A_table[t0*ntype+type1_0],   A_table[t1*ntype+type1_0],
                                 A_table[t2*ntype+type1_0],   A_table[t3*ntype+type1_0] };
            float rho_a[4]  = { rho_table[t0*ntype+type1_0], rho_table[t1*ntype+type1_0],
                                 rho_table[t2*ntype+type1_0], rho_table[t3*ntype+type1_0] };
            float C_a[4]    = { C_table[t0*ntype+type1_0],   C_table[t1*ntype+type1_0],
                                 C_table[t2*ntype+type1_0],   C_table[t3*ntype+type1_0] };
            float q1q2_a[4] = { q1q2_table[t0*ntype+type1_0], q1q2_table[t1*ntype+type1_0],
                                 q1q2_table[t2*ntype+type1_0], q1q2_table[t3*ntype+type1_0] };
            float32x4_t A_v    = vld1q_f32(A_a);
            float32x4_t rho_v  = vld1q_f32(rho_a);
            float32x4_t C_v    = vld1q_f32(C_a);
            float32x4_t q1q2_v = vld1q_f32(q1q2_a);

            float rx_a[4]={rx[a0],rx[a1],rx[a2],rx[a3]};
            float ry_a[4]={ry[a0],ry[a1],ry[a2],ry[a3]};
            float rz_a[4]={rz[a0],rz[a1],rz[a2],rz[a3]};
            float32x4_t rx2_v=vld1q_f32(rx_a), ry2_v=vld1q_f32(ry_a), rz2_v=vld1q_f32(rz_a);

            float32x4_t dx = vsubq_f32(rx1_v, rx2_v);
            float32x4_t dy = vsubq_f32(ry1_v, ry2_v);
            float32x4_t dz = vsubq_f32(rz1_v, rz2_v);
            float32x4_t rijsq = vfmaq_f32(vfmaq_f32(vmulq_f32(dx,dx), dy,dy), dz,dz);

            uint32x4_t mask = vcltq_f32(rijsq, rcutsq_v);
            if (vmaxvq_u32(mask) == 0) continue;

            float32x4_t rsqrt = vrsqrteq_f32(rijsq);
            rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));
            float32x4_t r_v = vmulq_f32(rijsq, rsqrt);

            float32x4_t rsq2    = vmulq_f32(rsqrt, rsqrt);
            float32x4_t sr6     = vmulq_f32(vmulq_f32(rsq2, rsq2), rsq2);
            float32x4_t rho_safe = vmaxq_f32(rho_v, vdupq_n_f32(1e-6f));
            float32x4_t exp_rep  = fast_exp_neon(vdivq_f32(vnegq_f32(r_v), rho_safe));

            float32x4_t ar        = vmulq_f32(alpha_v, r_v);
            float32x4_t exp_neg   = fast_exp_neon(vnegq_f32(vmulq_f32(ar, ar)));
            float32x4_t erfc_ar   = fast_erfc_neon(ar, exp_neg);
            float32x4_t erfc_kr   = vmulq_f32(erfc_ar, rsqrt);
            float32x4_t atmvirial = vfmaq_f32(erfc_kr, two_absp_v, exp_neg);

            float32x4_t u_rep    = vmulq_f32(A_v, exp_rep);
            float32x4_t u_att    = vmulq_f32(C_v, sr6);
            float32x4_t u_buck   = vsubq_f32(u_rep, u_att);
            float32x4_t r_ov_rho = vdivq_f32(r_v, rho_safe);
            float32x4_t f_buck_n = vfmsq_f32(vmulq_f32(u_rep, r_ov_rho),
                                              vdupq_n_f32(6.f), u_att);

            float32x4_t uij_raw = vfmaq_f32(vmulq_f32(q1q2_v, erfc_kr),
                                             u_buck, vdupq_n_f32(1.f));
            float32x4_t uij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(uij_raw)));
            float32x4_t fij_n = vfmaq_f32(f_buck_n, q1q2_v, atmvirial);
            float32x4_t fij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(
                                  vmulq_f32(fij_n, vmulq_f32(rsqrt, rsqrt)))));

            float32x4_t fx = vmulq_f32(fij, dx);
            float32x4_t fy = vmulq_f32(fij, dy);
            float32x4_t fz = vmulq_f32(fij, dz);
            fx1_acc = vfmaq_f32(fx1_acc, fx, massinv1_v);
            fy1_acc = vfmaq_f32(fy1_acc, fy, massinv1_v);
            fz1_acc = vfmaq_f32(fz1_acc, fz, massinv1_v);

            float uij_a4[4], fx_a4[4], fy_a4[4], fz_a4[4];
            vst1q_f32(uij_a4, uij); vst1q_f32(fx_a4, fx);
            vst1q_f32(fy_a4, fy);   vst1q_f32(fz_a4, fz);
            const int   atm2_a4[4] = {a0, a1, a2, a3};
            const float mi2_a4[4]  = { massinv_arr[t0], massinv_arr[t1],
                                        massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a4[lane];
                epot_loc += (double)uij_a4[lane];
                ax[a] -= (double)(fx_a4[lane] * mi2_a4[lane]);
                ay[a] -= (double)(fy_a4[lane] * mi2_a4[lane]);
                az[a] -= (double)(fz_a4[lane] * mi2_a4[lane]);
            }
        }
        fx1 += (double)vaddvq_f32(fx1_acc);
        fy1 += (double)vaddvq_f32(fy1_acc);
        fz1 += (double)vaddvq_f32(fz1_acc);
        } /* NEON block */
#endif /* __aarch64__ */

        /* SSE 4-wide tail */
#ifndef __aarch64__
        {
        __m128 rx1_v = _mm_set1_ps(rx1);
        __m128 ry1_v = _mm_set1_ps(ry1);
        __m128 rz1_v = _mm_set1_ps(rz1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]   - 1;
            int a1 = neigh[k+1] - 1;
            int a2 = neigh[k+2] - 1;
            int a3 = neigh[k+3] - 1;

            int t0 = AtomType[AtomId[a0]-1] - 1;
            int t1 = AtomType[AtomId[a1]-1] - 1;
            int t2 = AtomType[AtomId[a2]-1] - 1;
            int t3 = AtomType[AtomId[a3]-1] - 1;

            __m128 A_v = _mm_set_ps(
                A_table[t3*ntype+type1_0], A_table[t2*ntype+type1_0],
                A_table[t1*ntype+type1_0], A_table[t0*ntype+type1_0]);
            __m128 rho_v = _mm_set_ps(
                rho_table[t3*ntype+type1_0], rho_table[t2*ntype+type1_0],
                rho_table[t1*ntype+type1_0], rho_table[t0*ntype+type1_0]);
            __m128 C_v = _mm_set_ps(
                C_table[t3*ntype+type1_0], C_table[t2*ntype+type1_0],
                C_table[t1*ntype+type1_0], C_table[t0*ntype+type1_0]);
            __m128 q1q2_v = _mm_set_ps(
                q1q2_table[t3*ntype+type1_0], q1q2_table[t2*ntype+type1_0],
                q1q2_table[t1*ntype+type1_0], q1q2_table[t0*ntype+type1_0]);

            __m128 rx2_v = _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]);
            __m128 ry2_v = _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]);
            __m128 rz2_v = _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]);

            __m128 dx = _mm_sub_ps(rx1_v, rx2_v);
            __m128 dy = _mm_sub_ps(ry1_v, ry2_v);
            __m128 dz = _mm_sub_ps(rz1_v, rz2_v);

            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            __m128 mask = _mm_cmplt_ps(rijsq, rcutsq_v);
            if (_mm_movemask_ps(mask) == 0) continue;

            __m128 rsqrt = _mm_rsqrt_ps(rijsq);
            rsqrt = _mm_mul_ps(rsqrt, _mm_sub_ps(_mm_set1_ps(1.5f),
                    _mm_mul_ps(_mm_set1_ps(0.5f),
                    _mm_mul_ps(rijsq, _mm_mul_ps(rsqrt, rsqrt)))));
            __m128 r_v = _mm_mul_ps(rijsq, rsqrt);

            /* sr6 = 1/r^6 */
            __m128 rsq2 = _mm_mul_ps(rsqrt, rsqrt);
            __m128 sr6  = _mm_mul_ps(_mm_mul_ps(rsq2, rsq2), rsq2);

            /* exp(-r/rho) */
            __m128 rho_safe_v = _mm_max_ps(rho_v, _mm_set1_ps(1e-6f));
            __m128 exp_rep    = fast_exp_ps(
                                    _mm_div_ps(
                                        _mm_sub_ps(_mm_setzero_ps(), r_v),
                                        rho_safe_v));

            /* Ewald */
            __m128 ar        = _mm_mul_ps(alpha_v, r_v);
            __m128 exp_neg   = fast_exp_ps(_mm_sub_ps(zero_v, _mm_mul_ps(ar, ar)));
            __m128 erfc_ar   = fast_erfc_ps(ar, exp_neg);
            __m128 erfc_kr   = _mm_mul_ps(erfc_ar, rsqrt);
            __m128 atmvirial = _mm_add_ps(erfc_kr, _mm_mul_ps(two_absp_v, exp_neg));

            /* Buckingham */
            __m128 u_rep    = _mm_mul_ps(A_v, exp_rep);
            __m128 u_att    = _mm_mul_ps(C_v, sr6);
            __m128 u_buck   = _mm_sub_ps(u_rep, u_att);
            __m128 r_ov_rho = _mm_div_ps(r_v, rho_safe_v);
            __m128 f_buck_n = _mm_sub_ps(_mm_mul_ps(u_rep, r_ov_rho),
                                         _mm_mul_ps(_mm_set1_ps(6.f), u_att));

            __m128 uij   = _mm_and_ps(mask,
                           _mm_add_ps(u_buck, _mm_mul_ps(q1q2_v, erfc_kr)));
            __m128 fij_n = _mm_add_ps(f_buck_n, _mm_mul_ps(q1q2_v, atmvirial));
            __m128 fij   = _mm_and_ps(mask,
                           _mm_mul_ps(fij_n, _mm_mul_ps(rsqrt, rsqrt)));

            __m128 fx = _mm_mul_ps(fij, dx);
            __m128 fy = _mm_mul_ps(fij, dy);
            __m128 fz = _mm_mul_ps(fij, dz);

            float uij_a[4], fx_a[4], fy_a[4], fz_a[4];
            _mm_storeu_ps(uij_a, uij);
            _mm_storeu_ps(fx_a, fx);
            _mm_storeu_ps(fy_a, fy);
            _mm_storeu_ps(fz_a, fz);

            int   atm2_a[4] = {a0, a1, a2, a3};
            float mi2_a[4]  = {
                massinv_arr[t0], massinv_arr[t1],
                massinv_arr[t2], massinv_arr[t3]};

            for (int lane = 0; lane < 4; lane++) {
                int    a = atm2_a[lane];
                double u = (double)uij_a[lane];
                fx1 += (double)(fx_a[lane] * massinv1);
                fy1 += (double)(fy_a[lane] * massinv1);
                fz1 += (double)(fz_a[lane] * massinv1);
                epot_loc += u;
                ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
            }
        }
        } /* SSE block */
#endif /* !__aarch64__ */

        /* Scalar tail */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            float A    = A_table   [t*ntype + type1_0];
            float rho  = rho_table [t*ntype + type1_0];
            float C    = C_table   [t*ntype + type1_0];
            float q1q2 = q1q2_table[t*ntype + type1_0];

            float rxij = rx1 - rx[a];
            float ryij = ry1 - ry[a];
            float rzij = rz1 - rz[a];
            float rsq = rxij*rxij + ryij*ryij + rzij*rzij;
            if (rsq >= rcutsq) continue;

            float rij     = sqrtf(rsq);
            float sr6     = 1.f / (rsq*rsq*rsq);
            float u_rep   = A * expf(-rij/rho);
            float u_att   = C * sr6;
            float u_buck  = u_rep - u_att;
            float f_buck_n = u_rep*(rij/rho) - 6.f*C*sr6;
            float erfc_kr   = erfcf(alpha*rij) / rij;
            float atmvirial = erfc_kr + two_absp * expf(-(alpha*rij)*(alpha*rij));
            float uij = u_buck + q1q2*erfc_kr;
            float fij = (f_buck_n + q1q2*atmvirial) / rsq;

            fx1 += (double)(fij * rxij * massinv1);
            fy1 += (double)(fij * ryij * massinv1);
            fz1 += (double)(fij * rzij * massinv1);
            epot_loc += (double)uij;
            ax[a] -= (double)(fij * rxij * massinv_arr[t]);
            ay[a] -= (double)(fij * ryij * massinv_arr[t]);
            az[a] -= (double)(fij * rzij * massinv_arr[t]);
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}

/* ================================================================
 * forces_buck_mdf_avx_: Buckingham exp-6 + Ewald + MDF taper
 *
 * f_buck = (u_rep*(r/rho) - 6*C/r^6)*fx + r*u_buck/delta_r*dfdx
 * U      = u_buck*fx + q1q2*erfc(alpha*r)/r
 *
 * Does NOT reset ePot/ax/ay/az.
 * ================================================================ */
void forces_buck_mdf_avx_(
    const float * __restrict__ rx, const float * __restrict__ ry, const float * __restrict__ rz,
    const float *box_p, const float *rcutsq_p,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double * __restrict__ ax, double * __restrict__ ay, double * __restrict__ az,
    double *ePot,
    const int   *AtomType, const int *AtomId,
    const int   *N_p,
    const float *A_table,
    const float *rho_table,
    const float *C_table,
    const float *q1q2_table,
    const float *massinv_arr,
    const int   *ntype_p,
    const float *alpha_p,
    const float *alpha_by_sqrt_pi_p,
    const float *r_mdf_p,
    const float *rcut_p)
{
    int N = *N_p, ntype = *ntype_p, max_buf = *max_buf_p;
    float rcutsq      = *rcutsq_p;
    float alpha       = *alpha_p;
    float two_absp    = 2.f * (*alpha_by_sqrt_pi_p);
    float r_mdf       = *r_mdf_p;
    float delta_r     = *rcut_p - r_mdf;
    float inv_delta_r = 1.f / delta_r;

#ifdef __AVX512F__
    const __m512  rcutsq_v512   = _mm512_set1_ps(rcutsq);
    const __m512  alpha_v512    = _mm512_set1_ps(alpha);
    const __m512  two_absp_v512 = _mm512_set1_ps(two_absp);
    const __m512i one_i512      = _mm512_set1_epi32(1);
    const __m512  r_mdf_v512    = _mm512_set1_ps(r_mdf);
    const __m512  inv_dr_v512   = _mm512_set1_ps(inv_delta_r);
#endif

#ifdef __aarch64__
    const float32x4_t rcutsq_v   = vdupq_n_f32(rcutsq);
    const float32x4_t alpha_v    = vdupq_n_f32(alpha);
    const float32x4_t two_absp_v = vdupq_n_f32(two_absp);
    const float32x4_t r_mdf_v    = vdupq_n_f32(r_mdf);
    const float32x4_t inv_dr_v   = vdupq_n_f32(inv_delta_r);
#else
    const __m128 rcutsq_v    = _mm_set1_ps(rcutsq);
    const __m128 alpha_v     = _mm_set1_ps(alpha);
    const __m128 two_absp_v  = _mm_set1_ps(two_absp);
    const __m128 zero_v      = _mm_setzero_ps();
    const __m128 r_mdf_v128  = _mm_set1_ps(r_mdf);
    const __m128 inv_dr_v128 = _mm_set1_ps(inv_delta_r);
#endif

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {

        int   type1_0  = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1 = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];

        int tot = total[atm1_0];
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;
        int k = 0;

#ifdef __AVX512F__
        {
        __m512 fx1_acc = _mm512_setzero_ps();
        __m512 fy1_acc = _mm512_setzero_ps();
        __m512 fz1_acc = _mm512_setzero_ps();

        const __m512  massinv1_v512 = _mm512_set1_ps(massinv1);
        const __m512i ntype_v512    = _mm512_set1_epi32(ntype);
        const __m512i type1_0_v512  = _mm512_set1_epi32(type1_0);

        for (; k <= tot - 16; k += 16) {

            __m512i atm2_f = _mm512_loadu_si512((const __m512i*)(neigh + k));
            __m512i atm2_0 = _mm512_sub_epi32(atm2_f, one_i512);

            __m512 rx2 = _mm512_i32gather_ps(atm2_0, rx, 4);
            __m512 ry2 = _mm512_i32gather_ps(atm2_0, ry, 4);
            __m512 rz2 = _mm512_i32gather_ps(atm2_0, rz, 4);

            __m512i gid2_f  = _mm512_i32gather_epi32(atm2_0, AtomId,   4);
            __m512i gid2_0  = _mm512_sub_epi32(gid2_f, one_i512);
            __m512i type2_f = _mm512_i32gather_epi32(gid2_0, AtomType, 4);
            __m512i type2_0 = _mm512_sub_epi32(type2_f, one_i512);

            __m512i ff_idx = _mm512_add_epi32(
                                 _mm512_mullo_epi32(type2_0, ntype_v512),
                                 type1_0_v512);

            __m512 A_v    = _mm512_i32gather_ps(ff_idx, A_table,    4);
            __m512 rho_v  = _mm512_i32gather_ps(ff_idx, rho_table,  4);
            __m512 C_v    = _mm512_i32gather_ps(ff_idx, C_table,    4);
            __m512 q1q2_v = _mm512_i32gather_ps(ff_idx, q1q2_table, 4);

            __m512 dx = _mm512_sub_ps(_mm512_set1_ps(rx1), rx2);
            __m512 dy = _mm512_sub_ps(_mm512_set1_ps(ry1), ry2);
            __m512 dz = _mm512_sub_ps(_mm512_set1_ps(rz1), rz2);

            __m512 rijsq = _mm512_fmadd_ps(dz, dz,
                               _mm512_fmadd_ps(dy, dy,
                               _mm512_mul_ps(dx, dx)));

            __mmask16 mask = _mm512_cmp_ps_mask(rijsq, rcutsq_v512, _CMP_LT_OQ);
            if (mask == 0) continue;

            __m512 rsqrt = _mm512_rsqrt14_ps(rijsq);
            rsqrt = _mm512_mul_ps(rsqrt,
                        _mm512_fnmadd_ps(
                            _mm512_mul_ps(_mm512_set1_ps(0.5f), rijsq),
                            _mm512_mul_ps(rsqrt, rsqrt),
                            _mm512_set1_ps(1.5f)));
            __m512 r_v = _mm512_mul_ps(rijsq, rsqrt);

            /* sr6 = 1/r^6 */
            __m512 rsq2 = _mm512_mul_ps(rsqrt, rsqrt);
            __m512 sr6  = _mm512_mul_ps(_mm512_mul_ps(rsq2, rsq2), rsq2);

            /* exp(-r/rho) */
            __m512 rho_safe = _mm512_max_ps(rho_v, _mm512_set1_ps(1e-6f));
            __m512 exp_rep  = fast_exp_ps_512(
                                  _mm512_div_ps(
                                      _mm512_sub_ps(_mm512_setzero_ps(), r_v),
                                      rho_safe));

            /* Ewald */
            __m512 ar      = _mm512_mul_ps(alpha_v512, r_v);
            __m512 exp_neg = fast_exp_ps_512(
                                 _mm512_sub_ps(_mm512_setzero_ps(),
                                               _mm512_mul_ps(ar, ar)));
            __m512 erfc_ar   = fast_erfc_ps_512(ar, exp_neg);
            __m512 erfc_kr   = _mm512_mul_ps(erfc_ar, rsqrt);
            __m512 atmvirial = _mm512_fmadd_ps(two_absp_v512, exp_neg, erfc_kr);

            /* MDF taper */
            __m512 x_v = _mm512_mul_ps(_mm512_sub_ps(r_v, r_mdf_v512), inv_dr_v512);
            x_v = _mm512_max_ps(_mm512_setzero_ps(),
                      _mm512_min_ps(_mm512_set1_ps(1.f), x_v));
            __mmask16 mdf_mask = _mm512_cmp_ps_mask(r_v, r_mdf_v512, _CMP_GT_OQ);
            __m512 one_m_x = _mm512_sub_ps(_mm512_set1_ps(1.f), x_v);
            __m512 omx3    = _mm512_mul_ps(_mm512_mul_ps(one_m_x, one_m_x), one_m_x);
            __m512 poly    = _mm512_fmadd_ps(_mm512_set1_ps(6.f),
                                 _mm512_mul_ps(x_v, x_v),
                                 _mm512_fmadd_ps(_mm512_set1_ps(3.f), x_v,
                                                 _mm512_set1_ps(1.f)));
            __m512 fx_v    = _mm512_mask_blend_ps(mdf_mask, _mm512_set1_ps(1.f),
                                 _mm512_mul_ps(omx3, poly));
            __m512 x_omx   = _mm512_mul_ps(x_v, one_m_x);
            __m512 dfdx_v  = _mm512_mask_mul_ps(_mm512_setzero_ps(), mdf_mask,
                                 _mm512_set1_ps(30.f),
                                 _mm512_mul_ps(x_omx, x_omx));

            /* Buckingham+MDF energy and force */
            __m512 u_rep    = _mm512_mul_ps(A_v, exp_rep);
            __m512 u_att    = _mm512_mul_ps(C_v, sr6);
            __m512 u_buck   = _mm512_sub_ps(u_rep, u_att);
            __m512 r_ov_rho = _mm512_div_ps(r_v, rho_safe);
            __m512 f_buck_n = _mm512_fmsub_ps(u_rep, r_ov_rho,
                                  _mm512_mul_ps(_mm512_set1_ps(6.f), u_att));
            /* f_buck = f_buck_n*fx + r*u_buck*inv_dr*dfdx */
            __m512 f_buck = _mm512_fmadd_ps(
                                _mm512_mul_ps(r_v, _mm512_mul_ps(u_buck, inv_dr_v512)),
                                dfdx_v,
                                _mm512_mul_ps(f_buck_n, fx_v));

            __m512 uij   = _mm512_maskz_mov_ps(mask,
                               _mm512_fmadd_ps(u_buck, fx_v,
                                   _mm512_mul_ps(q1q2_v, erfc_kr)));
            __m512 fij_n = _mm512_fmadd_ps(q1q2_v, atmvirial, f_buck);
            __m512 fij   = _mm512_maskz_mul_ps(mask, fij_n,
                               _mm512_mul_ps(rsqrt, rsqrt));

            __m512 fx = _mm512_mul_ps(fij, dx);
            __m512 fy = _mm512_mul_ps(fij, dy);
            __m512 fz = _mm512_mul_ps(fij, dz);

            fx1_acc = _mm512_fmadd_ps(fx, massinv1_v512, fx1_acc);
            fy1_acc = _mm512_fmadd_ps(fy, massinv1_v512, fy1_acc);
            fz1_acc = _mm512_fmadd_ps(fz, massinv1_v512, fz1_acc);

            /* Energy: full pair energy, whether atm2 is local or ghost */
            epot_loc += (double)_mm512_reduce_add_ps(uij);

            float fx_a[16], fy_a[16], fz_a[16];
            int   atm2_a[16], type2_a[16];
            _mm512_storeu_ps(fx_a, fx);
            _mm512_storeu_ps(fy_a, fy);
            _mm512_storeu_ps(fz_a, fz);
            _mm512_storeu_si512((__m512i*)atm2_a, atm2_0);
            _mm512_storeu_si512((__m512i*)type2_a, type2_0);

            for (int lane = 0; lane < 16; lane++) {
                if (!((mask >> lane) & 1)) continue;   /* outside the cutoff */
                int   a   = atm2_a[lane];
                float mi2 = massinv_arr[type2_a[lane]];
                ax[a] -= (double)(fx_a[lane] * mi2);
                ay[a] -= (double)(fy_a[lane] * mi2);
                az[a] -= (double)(fz_a[lane] * mi2);
            }
        }

        fx1 += (double)_mm512_reduce_add_ps(fx1_acc);
        fy1 += (double)_mm512_reduce_add_ps(fy1_acc);
        fz1 += (double)_mm512_reduce_add_ps(fz1_acc);
        } /* AVX-512 block */
#endif /* __AVX512F__ */

        /* NEON 4-wide (aarch64) */
#ifdef __aarch64__
        {
        float32x4_t fx1_acc = vdupq_n_f32(0.f);
        float32x4_t fy1_acc = vdupq_n_f32(0.f);
        float32x4_t fz1_acc = vdupq_n_f32(0.f);
        const float32x4_t rx1_v      = vdupq_n_f32(rx1);
        const float32x4_t ry1_v      = vdupq_n_f32(ry1);
        const float32x4_t rz1_v      = vdupq_n_f32(rz1);
        const float32x4_t massinv1_v = vdupq_n_f32(massinv1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            float A_a[4]    = { A_table[t0*ntype+type1_0],   A_table[t1*ntype+type1_0],
                                 A_table[t2*ntype+type1_0],   A_table[t3*ntype+type1_0] };
            float rho_a[4]  = { rho_table[t0*ntype+type1_0], rho_table[t1*ntype+type1_0],
                                 rho_table[t2*ntype+type1_0], rho_table[t3*ntype+type1_0] };
            float C_a[4]    = { C_table[t0*ntype+type1_0],   C_table[t1*ntype+type1_0],
                                 C_table[t2*ntype+type1_0],   C_table[t3*ntype+type1_0] };
            float q1q2_a[4] = { q1q2_table[t0*ntype+type1_0], q1q2_table[t1*ntype+type1_0],
                                 q1q2_table[t2*ntype+type1_0], q1q2_table[t3*ntype+type1_0] };
            float32x4_t A_v    = vld1q_f32(A_a);
            float32x4_t rho_v  = vld1q_f32(rho_a);
            float32x4_t C_v    = vld1q_f32(C_a);
            float32x4_t q1q2_v = vld1q_f32(q1q2_a);

            float rx_a[4]={rx[a0],rx[a1],rx[a2],rx[a3]};
            float ry_a[4]={ry[a0],ry[a1],ry[a2],ry[a3]};
            float rz_a[4]={rz[a0],rz[a1],rz[a2],rz[a3]};
            float32x4_t rx2_v=vld1q_f32(rx_a), ry2_v=vld1q_f32(ry_a), rz2_v=vld1q_f32(rz_a);

            float32x4_t dx = vsubq_f32(rx1_v, rx2_v);
            float32x4_t dy = vsubq_f32(ry1_v, ry2_v);
            float32x4_t dz = vsubq_f32(rz1_v, rz2_v);
            float32x4_t rijsq = vfmaq_f32(vfmaq_f32(vmulq_f32(dx,dx), dy,dy), dz,dz);

            uint32x4_t mask = vcltq_f32(rijsq, rcutsq_v);
            if (vmaxvq_u32(mask) == 0) continue;

            float32x4_t rsqrt = vrsqrteq_f32(rijsq);
            rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));
            float32x4_t r_v = vmulq_f32(rijsq, rsqrt);

            float32x4_t rsq2     = vmulq_f32(rsqrt, rsqrt);
            float32x4_t sr6      = vmulq_f32(vmulq_f32(rsq2, rsq2), rsq2);
            float32x4_t rho_safe = vmaxq_f32(rho_v, vdupq_n_f32(1e-6f));
            float32x4_t exp_rep  = fast_exp_neon(vdivq_f32(vnegq_f32(r_v), rho_safe));

            float32x4_t ar        = vmulq_f32(alpha_v, r_v);
            float32x4_t exp_neg   = fast_exp_neon(vnegq_f32(vmulq_f32(ar, ar)));
            float32x4_t erfc_ar   = fast_erfc_neon(ar, exp_neg);
            float32x4_t erfc_kr   = vmulq_f32(erfc_ar, rsqrt);
            float32x4_t atmvirial = vfmaq_f32(erfc_kr, two_absp_v, exp_neg);

            /* MDF taper */
            float32x4_t x_v    = vmaxq_f32(vdupq_n_f32(0.f),
                                     vminq_f32(vdupq_n_f32(1.f),
                                     vmulq_f32(vsubq_f32(r_v, r_mdf_v), inv_dr_v)));
            uint32x4_t mdf_mask = vcgtq_f32(r_v, r_mdf_v);
            float32x4_t one_m_x = vsubq_f32(vdupq_n_f32(1.f), x_v);
            float32x4_t omx3    = vmulq_f32(vmulq_f32(one_m_x, one_m_x), one_m_x);
            float32x4_t poly    = vfmaq_f32(vfmaq_f32(vdupq_n_f32(1.f),
                                                        vdupq_n_f32(3.f), x_v),
                                             vdupq_n_f32(6.f), vmulq_f32(x_v, x_v));
            float32x4_t fx_t    = vbslq_f32(mdf_mask, vmulq_f32(omx3, poly), vdupq_n_f32(1.f));
            float32x4_t x_omx   = vmulq_f32(x_v, one_m_x);
            float32x4_t dfdx_t  = vbslq_f32(mdf_mask,
                                      vmulq_f32(vdupq_n_f32(30.f), vmulq_f32(x_omx, x_omx)),
                                      vdupq_n_f32(0.f));

            float32x4_t u_rep    = vmulq_f32(A_v, exp_rep);
            float32x4_t u_att    = vmulq_f32(C_v, sr6);
            float32x4_t u_buck   = vsubq_f32(u_rep, u_att);
            float32x4_t r_ov_rho = vdivq_f32(r_v, rho_safe);
            float32x4_t f_buck_n = vfmsq_f32(vmulq_f32(u_rep, r_ov_rho),
                                              vdupq_n_f32(6.f), u_att);
            float32x4_t f_buck   = vfmaq_f32(vmulq_f32(f_buck_n, fx_t),
                                              vmulq_f32(r_v, vmulq_f32(u_buck, inv_dr_v)),
                                              dfdx_t);

            float32x4_t uij_raw = vfmaq_f32(vmulq_f32(q1q2_v, erfc_kr), u_buck, fx_t);
            float32x4_t uij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(uij_raw)));
            float32x4_t fij_n = vfmaq_f32(f_buck, q1q2_v, atmvirial);
            float32x4_t fij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(
                                  vmulq_f32(fij_n, vmulq_f32(rsqrt, rsqrt)))));

            float32x4_t fx = vmulq_f32(fij, dx);
            float32x4_t fy = vmulq_f32(fij, dy);
            float32x4_t fz = vmulq_f32(fij, dz);
            fx1_acc = vfmaq_f32(fx1_acc, fx, massinv1_v);
            fy1_acc = vfmaq_f32(fy1_acc, fy, massinv1_v);
            fz1_acc = vfmaq_f32(fz1_acc, fz, massinv1_v);

            float uij_a4[4], fx_a4[4], fy_a4[4], fz_a4[4];
            vst1q_f32(uij_a4, uij); vst1q_f32(fx_a4, fx);
            vst1q_f32(fy_a4, fy);   vst1q_f32(fz_a4, fz);
            const int   atm2_a4[4] = {a0, a1, a2, a3};
            const float mi2_a4[4]  = { massinv_arr[t0], massinv_arr[t1],
                                        massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a4[lane];
                epot_loc += (double)uij_a4[lane];
                ax[a] -= (double)(fx_a4[lane] * mi2_a4[lane]);
                ay[a] -= (double)(fy_a4[lane] * mi2_a4[lane]);
                az[a] -= (double)(fz_a4[lane] * mi2_a4[lane]);
            }
        }
        fx1 += (double)vaddvq_f32(fx1_acc);
        fy1 += (double)vaddvq_f32(fy1_acc);
        fz1 += (double)vaddvq_f32(fz1_acc);
        } /* NEON block */
#endif /* __aarch64__ */

        /* SSE 4-wide tail */
#ifndef __aarch64__
        {
        __m128 rx1_v = _mm_set1_ps(rx1);
        __m128 ry1_v = _mm_set1_ps(ry1);
        __m128 rz1_v = _mm_set1_ps(rz1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]   - 1;
            int a1 = neigh[k+1] - 1;
            int a2 = neigh[k+2] - 1;
            int a3 = neigh[k+3] - 1;

            int t0 = AtomType[AtomId[a0]-1] - 1;
            int t1 = AtomType[AtomId[a1]-1] - 1;
            int t2 = AtomType[AtomId[a2]-1] - 1;
            int t3 = AtomType[AtomId[a3]-1] - 1;

            __m128 A_v = _mm_set_ps(
                A_table[t3*ntype+type1_0], A_table[t2*ntype+type1_0],
                A_table[t1*ntype+type1_0], A_table[t0*ntype+type1_0]);
            __m128 rho_v = _mm_set_ps(
                rho_table[t3*ntype+type1_0], rho_table[t2*ntype+type1_0],
                rho_table[t1*ntype+type1_0], rho_table[t0*ntype+type1_0]);
            __m128 C_v = _mm_set_ps(
                C_table[t3*ntype+type1_0], C_table[t2*ntype+type1_0],
                C_table[t1*ntype+type1_0], C_table[t0*ntype+type1_0]);
            __m128 q1q2_v = _mm_set_ps(
                q1q2_table[t3*ntype+type1_0], q1q2_table[t2*ntype+type1_0],
                q1q2_table[t1*ntype+type1_0], q1q2_table[t0*ntype+type1_0]);

            __m128 rx2_v = _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]);
            __m128 ry2_v = _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]);
            __m128 rz2_v = _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]);

            __m128 dx = _mm_sub_ps(rx1_v, rx2_v);
            __m128 dy = _mm_sub_ps(ry1_v, ry2_v);
            __m128 dz = _mm_sub_ps(rz1_v, rz2_v);

            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            __m128 mask = _mm_cmplt_ps(rijsq, rcutsq_v);
            if (_mm_movemask_ps(mask) == 0) continue;

            __m128 rsqrt = _mm_rsqrt_ps(rijsq);
            rsqrt = _mm_mul_ps(rsqrt, _mm_sub_ps(_mm_set1_ps(1.5f),
                    _mm_mul_ps(_mm_set1_ps(0.5f),
                    _mm_mul_ps(rijsq, _mm_mul_ps(rsqrt, rsqrt)))));
            __m128 r_v = _mm_mul_ps(rijsq, rsqrt);

            /* sr6 = 1/r^6 */
            __m128 rsq2 = _mm_mul_ps(rsqrt, rsqrt);
            __m128 sr6  = _mm_mul_ps(_mm_mul_ps(rsq2, rsq2), rsq2);

            /* exp(-r/rho) */
            __m128 rho_safe_v = _mm_max_ps(rho_v, _mm_set1_ps(1e-6f));
            __m128 exp_rep    = fast_exp_ps(
                                    _mm_div_ps(
                                        _mm_sub_ps(_mm_setzero_ps(), r_v),
                                        rho_safe_v));

            /* Ewald */
            __m128 ar        = _mm_mul_ps(alpha_v, r_v);
            __m128 exp_neg   = fast_exp_ps(_mm_sub_ps(zero_v, _mm_mul_ps(ar, ar)));
            __m128 erfc_ar   = fast_erfc_ps(ar, exp_neg);
            __m128 erfc_kr   = _mm_mul_ps(erfc_ar, rsqrt);
            __m128 atmvirial = _mm_add_ps(erfc_kr, _mm_mul_ps(two_absp_v, exp_neg));

            /* MDF taper */
            __m128 x_v128  = _mm_max_ps(_mm_setzero_ps(),
                             _mm_min_ps(_mm_set1_ps(1.f),
                             _mm_mul_ps(_mm_sub_ps(r_v, r_mdf_v128), inv_dr_v128)));
            __m128 mdf_cmp = _mm_cmpgt_ps(r_v, r_mdf_v128);
            __m128 one_m_x = _mm_sub_ps(_mm_set1_ps(1.f), x_v128);
            __m128 omx3    = _mm_mul_ps(_mm_mul_ps(one_m_x, one_m_x), one_m_x);
            __m128 poly    = _mm_add_ps(_mm_mul_ps(_mm_set1_ps(6.f), _mm_mul_ps(x_v128, x_v128)),
                             _mm_add_ps(_mm_mul_ps(_mm_set1_ps(3.f), x_v128), _mm_set1_ps(1.f)));
            __m128 fx128   = _mm_or_ps(_mm_andnot_ps(mdf_cmp, _mm_set1_ps(1.f)),
                                        _mm_and_ps(mdf_cmp, _mm_mul_ps(omx3, poly)));
            __m128 x_omx   = _mm_mul_ps(x_v128, one_m_x);
            __m128 dfdx128 = _mm_and_ps(mdf_cmp,
                             _mm_mul_ps(_mm_set1_ps(30.f), _mm_mul_ps(x_omx, x_omx)));

            /* Buckingham+MDF */
            __m128 u_rep    = _mm_mul_ps(A_v, exp_rep);
            __m128 u_att    = _mm_mul_ps(C_v, sr6);
            __m128 u_buck   = _mm_sub_ps(u_rep, u_att);
            __m128 r_ov_rho = _mm_div_ps(r_v, rho_safe_v);
            __m128 f_buck_n = _mm_sub_ps(_mm_mul_ps(u_rep, r_ov_rho),
                                         _mm_mul_ps(_mm_set1_ps(6.f), u_att));
            __m128 f_buck   = _mm_add_ps(_mm_mul_ps(f_buck_n, fx128),
                              _mm_mul_ps(_mm_mul_ps(r_v, _mm_mul_ps(u_buck, inv_dr_v128)),
                                         dfdx128));

            __m128 uij   = _mm_and_ps(mask,
                           _mm_add_ps(_mm_mul_ps(u_buck, fx128),
                                      _mm_mul_ps(q1q2_v, erfc_kr)));
            __m128 fij_n = _mm_add_ps(f_buck, _mm_mul_ps(q1q2_v, atmvirial));
            __m128 fij   = _mm_and_ps(mask,
                           _mm_mul_ps(fij_n, _mm_mul_ps(rsqrt, rsqrt)));

            __m128 fx = _mm_mul_ps(fij, dx);
            __m128 fy = _mm_mul_ps(fij, dy);
            __m128 fz = _mm_mul_ps(fij, dz);

            float uij_a[4], fx_a[4], fy_a[4], fz_a[4];
            _mm_storeu_ps(uij_a, uij);
            _mm_storeu_ps(fx_a, fx);
            _mm_storeu_ps(fy_a, fy);
            _mm_storeu_ps(fz_a, fz);

            int   atm2_a[4] = {a0, a1, a2, a3};
            float mi2_a[4]  = {
                massinv_arr[t0], massinv_arr[t1],
                massinv_arr[t2], massinv_arr[t3]};

            for (int lane = 0; lane < 4; lane++) {
                int    a = atm2_a[lane];
                double u = (double)uij_a[lane];
                fx1 += (double)(fx_a[lane] * massinv1);
                fy1 += (double)(fy_a[lane] * massinv1);
                fz1 += (double)(fz_a[lane] * massinv1);
                epot_loc += u;
                ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
            }
        }
        } /* SSE block */
#endif /* !__aarch64__ */

        /* Scalar tail */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            float A    = A_table   [t*ntype + type1_0];
            float rho  = rho_table [t*ntype + type1_0];
            float C    = C_table   [t*ntype + type1_0];
            float q1q2 = q1q2_table[t*ntype + type1_0];

            float rxij = rx1 - rx[a];
            float ryij = ry1 - ry[a];
            float rzij = rz1 - rz[a];
            float rsq = rxij*rxij + ryij*ryij + rzij*rzij;
            if (rsq >= rcutsq) continue;

            float rij     = sqrtf(rsq);
            float sr6     = 1.f / (rsq*rsq*rsq);
            float u_rep   = A * expf(-rij/rho);
            float u_att   = C * sr6;
            float u_buck  = u_rep - u_att;
            float f_buck_n = u_rep*(rij/rho) - 6.f*C*sr6;
            float erfc_kr   = erfcf(alpha*rij) / rij;
            float atmvirial = erfc_kr + two_absp * expf(-(alpha*rij)*(alpha*rij));

            float x_s    = (rij > r_mdf) ? (rij - r_mdf) * inv_delta_r : 0.f;
            float omx_s  = 1.f - x_s;
            float fx_s   = (rij > r_mdf)
                               ? omx_s*omx_s*omx_s*(1.f + 3.f*x_s + 6.f*x_s*x_s)
                               : 1.f;
            float dfdx_s = (rij > r_mdf)
                               ? 30.f*(x_s*omx_s)*(x_s*omx_s)
                               : 0.f;

            float f_buck = f_buck_n*fx_s + rij*u_buck*inv_delta_r*dfdx_s;
            float uij    = u_buck*fx_s + q1q2*erfc_kr;
            float fij    = (f_buck + q1q2*atmvirial) / rsq;

            fx1 += (double)(fij * rxij * massinv1);
            fy1 += (double)(fij * ryij * massinv1);
            fz1 += (double)(fij * rzij * massinv1);
            epot_loc += (double)uij;
            ax[a] -= (double)(fij * rxij * massinv_arr[t]);
            ay[a] -= (double)(fij * ryij * massinv_arr[t]);
            az[a] -= (double)(fij * rzij * massinv_arr[t]);
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}

/* ================================================================
 * forces_coul_avx_: pure Coulomb (Ewald real-space only)
 *
 * For pairs with no LJ or Buckingham terms — e.g. O-H and H-H in
 * SPC/Fw water.  Only parameter table needed is q1q2.
 *
 *   U  = q1q2 * erfc(alpha*r) / r
 *   f  = q1q2 * (erfc(alpha*r)/r + 2*alpha/sqrt(pi)*exp(-(alpha*r)^2)) / r^2
 *
 * Does NOT reset ePot/ax/ay/az — accumulates into Fortran-zeroed arrays.
 * ================================================================ */
void forces_coul_avx_(
    const float * __restrict__ rx, const float * __restrict__ ry, const float * __restrict__ rz,
    const float *box_p, const float *rcutsq_p,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double * __restrict__ ax, double * __restrict__ ay, double * __restrict__ az,
    double *ePot,
    const int   *AtomType, const int *AtomId,
    const int   *N_p,
    const float *q1q2_table,
    const float *massinv_arr,
    const int   *ntype_p,
    const float *alpha_p,
    const float *alpha_by_sqrt_pi_p)
{
    int N = *N_p, ntype = *ntype_p, max_buf = *max_buf_p;
    float rcutsq   = *rcutsq_p;
    float alpha    = *alpha_p;
    float two_absp = 2.f * (*alpha_by_sqrt_pi_p);
    (void)box_p;  /* ghost positions already at correct images */

#ifdef __AVX512F__
    const __m512  rcutsq_v512   = _mm512_set1_ps(rcutsq);
    const __m512  alpha_v512    = _mm512_set1_ps(alpha);
    const __m512  two_absp_v512 = _mm512_set1_ps(two_absp);
    const __m512i one_i512      = _mm512_set1_epi32(1);
#endif

#ifdef __aarch64__
    const float32x4_t rcutsq_v   = vdupq_n_f32(rcutsq);
    const float32x4_t alpha_v    = vdupq_n_f32(alpha);
    const float32x4_t two_absp_v = vdupq_n_f32(two_absp);
#else
    const __m128 rcutsq_v   = _mm_set1_ps(rcutsq);
    const __m128 alpha_v    = _mm_set1_ps(alpha);
    const __m128 two_absp_v = _mm_set1_ps(two_absp);
    const __m128 zero_v     = _mm_setzero_ps();
#endif

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {

        int   type1_0  = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1 = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];

        int tot = total[atm1_0];
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;
        int k = 0;

        /* ================================================================
         * AVX-512 16-wide loop
         * ================================================================ */
#ifdef __AVX512F__
        {
        __m512 fx1_acc = _mm512_setzero_ps();
        __m512 fy1_acc = _mm512_setzero_ps();
        __m512 fz1_acc = _mm512_setzero_ps();

        const __m512 massinv1_v512 = _mm512_set1_ps(massinv1);
        const __m512i ntype_v512   = _mm512_set1_epi32(ntype);
        const __m512i type1_0_v512 = _mm512_set1_epi32(type1_0);

        for (; k <= tot - 16; k += 16) {
            __m512i atm2_f = _mm512_loadu_si512((const __m512i*)(neigh + k));
            __m512i atm2_0 = _mm512_sub_epi32(atm2_f, one_i512);

            __m512 rx2 = _mm512_i32gather_ps(atm2_0, rx, 4);
            __m512 ry2 = _mm512_i32gather_ps(atm2_0, ry, 4);
            __m512 rz2 = _mm512_i32gather_ps(atm2_0, rz, 4);

            __m512i gid2_f  = _mm512_i32gather_epi32(atm2_0, AtomId,   4);
            __m512i gid2_0  = _mm512_sub_epi32(gid2_f, one_i512);
            __m512i type2_f = _mm512_i32gather_epi32(gid2_0, AtomType, 4);
            __m512i type2_0 = _mm512_sub_epi32(type2_f, one_i512);

            __m512i ff_idx = _mm512_add_epi32(
                                 _mm512_mullo_epi32(type2_0, ntype_v512),
                                 type1_0_v512);
            __m512 q1q2_v = _mm512_i32gather_ps(ff_idx, q1q2_table, 4);

            __m512 dx = _mm512_sub_ps(_mm512_set1_ps(rx1), rx2);
            __m512 dy = _mm512_sub_ps(_mm512_set1_ps(ry1), ry2);
            __m512 dz = _mm512_sub_ps(_mm512_set1_ps(rz1), rz2);

            __m512 rijsq = _mm512_fmadd_ps(dz, dz,
                               _mm512_fmadd_ps(dy, dy,
                               _mm512_mul_ps(dx, dx)));

            __mmask16 mask = _mm512_cmp_ps_mask(rijsq, rcutsq_v512, _CMP_LT_OQ);
            if (mask == 0) continue;

            __m512 rsqrt = _mm512_rsqrt14_ps(rijsq);
            rsqrt = _mm512_mul_ps(rsqrt,
                        _mm512_fnmadd_ps(
                            _mm512_mul_ps(_mm512_set1_ps(0.5f), rijsq),
                            _mm512_mul_ps(rsqrt, rsqrt),
                            _mm512_set1_ps(1.5f)));
            __m512 r_v = _mm512_mul_ps(rijsq, rsqrt);

            __m512 ar      = _mm512_mul_ps(alpha_v512, r_v);
            __m512 exp_neg = fast_exp_ps_512(
                                 _mm512_sub_ps(_mm512_setzero_ps(),
                                               _mm512_mul_ps(ar, ar)));
            __m512 erfc_ar   = fast_erfc_ps_512(ar, exp_neg);
            __m512 erfc_kr   = _mm512_mul_ps(erfc_ar, rsqrt);
            __m512 atmvirial = _mm512_fmadd_ps(two_absp_v512, exp_neg, erfc_kr);

            __m512 uij = _mm512_maskz_mul_ps(mask, q1q2_v, erfc_kr);
            __m512 fij = _mm512_maskz_mul_ps(mask,
                             _mm512_mul_ps(q1q2_v, atmvirial),
                             _mm512_mul_ps(rsqrt, rsqrt));

            __m512 fx = _mm512_mul_ps(fij, dx);
            __m512 fy = _mm512_mul_ps(fij, dy);
            __m512 fz = _mm512_mul_ps(fij, dz);

            fx1_acc = _mm512_fmadd_ps(fx, massinv1_v512, fx1_acc);
            fy1_acc = _mm512_fmadd_ps(fy, massinv1_v512, fy1_acc);
            fz1_acc = _mm512_fmadd_ps(fz, massinv1_v512, fz1_acc);

            /* Energy: full pair energy, whether atm2 is local or ghost */
            epot_loc += (double)_mm512_reduce_add_ps(uij);

            float fx_a[16], fy_a[16], fz_a[16];
            int   atm2_a[16], type2_a[16];
            _mm512_storeu_ps(fx_a, fx);
            _mm512_storeu_ps(fy_a, fy);
            _mm512_storeu_ps(fz_a, fz);
            _mm512_storeu_si512((__m512i*)atm2_a, atm2_0);
            _mm512_storeu_si512((__m512i*)type2_a, type2_0);

            for (int lane = 0; lane < 16; lane++) {
                if (!((mask >> lane) & 1)) continue;   /* outside the cutoff */
                int   a   = atm2_a[lane];
                float mi2 = massinv_arr[type2_a[lane]];
                ax[a] -= (double)(fx_a[lane] * mi2);
                ay[a] -= (double)(fy_a[lane] * mi2);
                az[a] -= (double)(fz_a[lane] * mi2);
            }
        }

        fx1 += (double)_mm512_reduce_add_ps(fx1_acc);
        fy1 += (double)_mm512_reduce_add_ps(fy1_acc);
        fz1 += (double)_mm512_reduce_add_ps(fz1_acc);
        } /* AVX-512 block */
#endif /* __AVX512F__ */

        /* ================================================================
         * NEON 4-wide loop (aarch64 / Apple Silicon)
         * ================================================================ */
#ifdef __aarch64__
        {
        float32x4_t fx1_acc = vdupq_n_f32(0.f);
        float32x4_t fy1_acc = vdupq_n_f32(0.f);
        float32x4_t fz1_acc = vdupq_n_f32(0.f);
        const float32x4_t rx1_v      = vdupq_n_f32(rx1);
        const float32x4_t ry1_v      = vdupq_n_f32(ry1);
        const float32x4_t rz1_v      = vdupq_n_f32(rz1);
        const float32x4_t massinv1_v = vdupq_n_f32(massinv1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            float q1q2_a[4] = { q1q2_table[t0*ntype+type1_0], q1q2_table[t1*ntype+type1_0],
                                  q1q2_table[t2*ntype+type1_0], q1q2_table[t3*ntype+type1_0] };
            float32x4_t q1q2_v = vld1q_f32(q1q2_a);

            float rx_a[4] = {rx[a0],rx[a1],rx[a2],rx[a3]};
            float ry_a[4] = {ry[a0],ry[a1],ry[a2],ry[a3]};
            float rz_a[4] = {rz[a0],rz[a1],rz[a2],rz[a3]};
            float32x4_t rx2_v = vld1q_f32(rx_a);
            float32x4_t ry2_v = vld1q_f32(ry_a);
            float32x4_t rz2_v = vld1q_f32(rz_a);

            float32x4_t dx = vsubq_f32(rx1_v, rx2_v);
            float32x4_t dy = vsubq_f32(ry1_v, ry2_v);
            float32x4_t dz = vsubq_f32(rz1_v, rz2_v);
            float32x4_t rijsq = vfmaq_f32(vfmaq_f32(vmulq_f32(dx,dx), dy,dy), dz,dz);

            uint32x4_t mask = vcltq_f32(rijsq, rcutsq_v);
            if (vmaxvq_u32(mask) == 0) continue;

            float32x4_t rsqrt = vrsqrteq_f32(rijsq);
            rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));
            float32x4_t r_v = vmulq_f32(rijsq, rsqrt);

            float32x4_t ar        = vmulq_f32(alpha_v, r_v);
            float32x4_t exp_neg   = fast_exp_neon(vnegq_f32(vmulq_f32(ar, ar)));
            float32x4_t erfc_ar   = fast_erfc_neon(ar, exp_neg);
            float32x4_t erfc_kr   = vmulq_f32(erfc_ar, rsqrt);
            float32x4_t atmvirial = vfmaq_f32(erfc_kr, two_absp_v, exp_neg);

            float32x4_t uij_raw = vmulq_f32(q1q2_v, erfc_kr);
            float32x4_t uij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(uij_raw)));

            float32x4_t fij = vreinterpretq_f32_u32(
                                  vandq_u32(mask, vreinterpretq_u32_f32(
                                  vmulq_f32(vmulq_f32(q1q2_v, atmvirial),
                                            vmulq_f32(rsqrt, rsqrt)))));

            float32x4_t fx = vmulq_f32(fij, dx);
            float32x4_t fy = vmulq_f32(fij, dy);
            float32x4_t fz = vmulq_f32(fij, dz);

            fx1_acc = vfmaq_f32(fx1_acc, fx, massinv1_v);
            fy1_acc = vfmaq_f32(fy1_acc, fy, massinv1_v);
            fz1_acc = vfmaq_f32(fz1_acc, fz, massinv1_v);

            float uij_a4[4], fx_a4[4], fy_a4[4], fz_a4[4];
            vst1q_f32(uij_a4, uij); vst1q_f32(fx_a4, fx);
            vst1q_f32(fy_a4, fy);   vst1q_f32(fz_a4, fz);
            const int   atm2_a4[4] = {a0, a1, a2, a3};
            const float mi2_a4[4]  = { massinv_arr[t0], massinv_arr[t1],
                                        massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a4[lane];
                epot_loc += (double)uij_a4[lane];
                ax[a] -= (double)(fx_a4[lane] * mi2_a4[lane]);
                ay[a] -= (double)(fy_a4[lane] * mi2_a4[lane]);
                az[a] -= (double)(fz_a4[lane] * mi2_a4[lane]);
            }
        }
        fx1 += (double)vaddvq_f32(fx1_acc);
        fy1 += (double)vaddvq_f32(fy1_acc);
        fz1 += (double)vaddvq_f32(fz1_acc);
        } /* NEON block */
#endif /* __aarch64__ */

        /* ================================================================
         * SSE 4-wide loop (non-AVX-512 x86)
         * ================================================================ */
#ifndef __aarch64__
        {
        __m128 rx1_v = _mm_set1_ps(rx1);
        __m128 ry1_v = _mm_set1_ps(ry1);
        __m128 rz1_v = _mm_set1_ps(rz1);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]   - 1, a1 = neigh[k+1] - 1;
            int a2 = neigh[k+2] - 1, a3 = neigh[k+3] - 1;

            int t0 = AtomType[AtomId[a0]-1] - 1, t1 = AtomType[AtomId[a1]-1] - 1;
            int t2 = AtomType[AtomId[a2]-1] - 1, t3 = AtomType[AtomId[a3]-1] - 1;

            __m128 q1q2_v = _mm_set_ps(
                q1q2_table[t3*ntype + type1_0], q1q2_table[t2*ntype + type1_0],
                q1q2_table[t1*ntype + type1_0], q1q2_table[t0*ntype + type1_0]);

            __m128 rx2_v = _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]);
            __m128 ry2_v = _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]);
            __m128 rz2_v = _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]);

            __m128 dx = _mm_sub_ps(rx1_v, rx2_v);
            __m128 dy = _mm_sub_ps(ry1_v, ry2_v);
            __m128 dz = _mm_sub_ps(rz1_v, rz2_v);

            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            __m128 mask = _mm_cmplt_ps(rijsq, rcutsq_v);
            if (_mm_movemask_ps(mask) == 0) continue;

            __m128 rsqrt = _mm_rsqrt_ps(rijsq);
            rsqrt = _mm_mul_ps(rsqrt, _mm_sub_ps(_mm_set1_ps(1.5f),
                    _mm_mul_ps(_mm_set1_ps(0.5f),
                    _mm_mul_ps(rijsq, _mm_mul_ps(rsqrt, rsqrt)))));
            __m128 r_v = _mm_mul_ps(rijsq, rsqrt);

            __m128 ar        = _mm_mul_ps(alpha_v, r_v);
            __m128 exp_neg   = fast_exp_ps(_mm_sub_ps(zero_v, _mm_mul_ps(ar, ar)));
            __m128 erfc_ar   = fast_erfc_ps(ar, exp_neg);
            __m128 erfc_kr   = _mm_mul_ps(erfc_ar, rsqrt);
            __m128 atmvirial = _mm_add_ps(erfc_kr, _mm_mul_ps(two_absp_v, exp_neg));

            __m128 uij = _mm_and_ps(mask, _mm_mul_ps(q1q2_v, erfc_kr));
            __m128 fij = _mm_and_ps(mask,
                         _mm_mul_ps(_mm_mul_ps(q1q2_v, atmvirial),
                                    _mm_mul_ps(rsqrt, rsqrt)));

            __m128 fx = _mm_mul_ps(fij, dx);
            __m128 fy = _mm_mul_ps(fij, dy);
            __m128 fz = _mm_mul_ps(fij, dz);

            float uij_a[4], fx_a[4], fy_a[4], fz_a[4];
            _mm_storeu_ps(uij_a, uij);
            _mm_storeu_ps(fx_a, fx);
            _mm_storeu_ps(fy_a, fy);
            _mm_storeu_ps(fz_a, fz);

            int   atm2_a[4] = {a0, a1, a2, a3};
            float mi2_a[4]  = {
                massinv_arr[t0], massinv_arr[t1],
                massinv_arr[t2], massinv_arr[t3]};

            for (int lane = 0; lane < 4; lane++) {
                int    a = atm2_a[lane];
                double u = (double)uij_a[lane];
                fx1 += (double)(fx_a[lane] * massinv1);
                fy1 += (double)(fy_a[lane] * massinv1);
                fz1 += (double)(fz_a[lane] * massinv1);
                epot_loc += u;
                ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
            }
        }
        } /* SSE block */
#endif /* !__aarch64__ */

        /* ================================================================
         * Scalar tail
         * ================================================================ */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            float q1q2 = q1q2_table[t*ntype + type1_0];

            float rxij = rx1 - rx[a];
            float ryij = ry1 - ry[a];
            float rzij = rz1 - rz[a];
            float rsq  = rxij*rxij + ryij*ryij + rzij*rzij;
            if (rsq >= rcutsq) continue;

            float rij       = sqrtf(rsq);
            float erfc_kr   = erfcf(alpha*rij) / rij;
            float atmvirial = erfc_kr + two_absp * expf(-(alpha*rij)*(alpha*rij));
            float uij = q1q2 * erfc_kr;
            float fij = q1q2 * atmvirial / rsq;

            fx1 += (double)(fij * rxij * massinv1);
            fy1 += (double)(fij * ryij * massinv1);
            fz1 += (double)(fij * rzij * massinv1);
            epot_loc += (double)uij;
            ax[a] -= (double)(fij * rxij * massinv_arr[t]);
            ay[a] -= (double)(fij * ryij * massinv_arr[t]);
            az[a] -= (double)(fij * rzij * massinv_arr[t]);
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}

/* ================================================================
 * forces_sw2_avx_: two-body Stillinger-Weber term (pair style sw2)
 *
 *   U = Aeps * [B (sigma/r)^4 - 1] * exp(sigma / (r - a sigma)),   r < a sigma
 *
 * tab(8, ntype, ntype) holds, for each pair of types, four constants as a
 * single-precision value and the remainder of the double-precision value
 * (hi, lo):  A*epsilon (internal energy unit), sigma, a*sigma, B*sigma^4.
 * Each pair has its own cutoff a*sigma; pairs closer than sigma/100 to it are
 * left out, as in forces_sw3 (the exponential is below exp(-100) there).
 *
 * Accuracy. Unlike the kernels above, this one uses exact square roots and
 * divisions and an exponential with a degree-7 polynomial. The lo parts matter:
 * a constant rounded to single precision is off by the same few 1e-8 for every
 * pair, which shifted the energy of 2000 mW particles by 0.010 kcal/mol; the
 * rounding of the distances is random and averages out.
 *
 * Does NOT reset ePot/ax/ay/az.
 * ================================================================ */
#define SW2_EXP_MIN (-80.f)   /* keeps exp and its products away from denormals */

#ifdef __aarch64__
static inline float32x4_t sw2_exp_neon(float32x4_t x)
{
    x = vmaxq_f32(vdupq_n_f32(SW2_EXP_MIN), vminq_f32(vdupq_n_f32(88.f), x));
    float32x4_t n = vrndnq_f32(vmulq_f32(x, vdupq_n_f32(1.44269504f)));
    float32x4_t r = vfmsq_f32(x, n, vdupq_n_f32(0.693359375f));
    r             = vfmsq_f32(r, n, vdupq_n_f32(-2.12194440e-4f));
    float32x4_t p = vdupq_n_f32(1.f/5040.f);
    p = vfmaq_f32(vdupq_n_f32(1.f/720.f), p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f/120.f), p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f/24.f),  p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f/6.f),   p, r);
    p = vfmaq_f32(vdupq_n_f32(0.5f),      p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f),       p, r);
    p = vfmaq_f32(vdupq_n_f32(1.f),       p, r);
    int32x4_t ni = vaddq_s32(vcvtq_s32_f32(n), vdupq_n_s32(127));
    return vmulq_f32(p, vreinterpretq_f32_s32(vshlq_n_s32(ni, 23)));
}
#else
static inline __m128 sw2_exp_ps(__m128 x)
{
    x = _mm_max_ps(_mm_set1_ps(SW2_EXP_MIN), _mm_min_ps(_mm_set1_ps(88.f), x));
    __m128 n = _mm_round_ps(_mm_mul_ps(x, _mm_set1_ps(1.44269504f)),
                            _MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
    __m128 r = _mm_sub_ps(x, _mm_mul_ps(n, _mm_set1_ps(0.693359375f)));
    r = _mm_sub_ps(r, _mm_mul_ps(n, _mm_set1_ps(-2.12194440e-4f)));
    __m128 p = _mm_set1_ps(1.f/5040.f);
    p = _mm_add_ps(_mm_set1_ps(1.f/720.f), _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f/120.f), _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f/24.f),  _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f/6.f),   _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(0.5f),      _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f),       _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f),       _mm_mul_ps(p, r));
    __m128i ni = _mm_add_epi32(_mm_cvtps_epi32(n), _mm_set1_epi32(127));
    return _mm_mul_ps(p, _mm_castsi128_ps(_mm_slli_epi32(ni, 23)));
}
#endif

#ifdef __AVX512F__
static inline __m512 sw2_exp_ps_512(__m512 x)
{
    x = _mm512_max_ps(_mm512_set1_ps(SW2_EXP_MIN), _mm512_min_ps(_mm512_set1_ps(88.f), x));
    __m512i ni = _mm512_cvtps_epi32(_mm512_mul_ps(x, _mm512_set1_ps(1.44269504f)));
    __m512  n  = _mm512_cvtepi32_ps(ni);
    __m512  r  = _mm512_fnmadd_ps(n, _mm512_set1_ps(0.693359375f),  x);
    r          = _mm512_fnmadd_ps(n, _mm512_set1_ps(-2.12194440e-4f), r);
    __m512 p = _mm512_set1_ps(1.f/5040.f);
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f/720.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f/120.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f/24.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f/6.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(0.5f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f));
    p = _mm512_fmadd_ps(p, r, _mm512_set1_ps(1.f));
    __m512i pow2 = _mm512_slli_epi32(_mm512_add_epi32(ni, _mm512_set1_epi32(127)), 23);
    return _mm512_mul_ps(p, _mm512_castsi512_ps(pow2));
}
#endif

void forces_sw2_avx_(
    const float * __restrict__ rx, const float * __restrict__ ry, const float * __restrict__ rz,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double * __restrict__ ax, double * __restrict__ ay, double * __restrict__ az,
    double *ePot,
    const int   *AtomType, const int *AtomId,
    const int   *N_p,
    const float *tab,
    const float *massinv_arr,
    const int   *ntype_p,
    const float *aguard_p)
{
    int N = *N_p, ntype = *ntype_p, max_buf = *max_buf_p;
    const float aguard = *aguard_p;         /* pairs beyond aguard*sigma are skipped (a - 0.01) */

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {

        int tot = total[atm1_0];
        if (tot == 0) continue;

        int   type1_0  = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1 = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;
        int k = 0;

#ifdef __AVX512F__
        {
        __m512 fx1_acc = _mm512_setzero_ps();
        __m512 fy1_acc = _mm512_setzero_ps();
        __m512 fz1_acc = _mm512_setzero_ps();
        const __m512i one_i512      = _mm512_set1_epi32(1);
        const __m512  one_v512      = _mm512_set1_ps(1.f);
        const __m512  massinv1_v512 = _mm512_set1_ps(massinv1);
        const __m512i ntype_v512    = _mm512_set1_epi32(ntype);
        const __m512i type1_0_v512  = _mm512_set1_epi32(type1_0);

        for (; k <= tot - 16; k += 16) {
            __m512i atm2_f = _mm512_loadu_si512((const __m512i*)(neigh + k));
            __m512i atm2_0 = _mm512_sub_epi32(atm2_f, one_i512);

            __m512 rx2 = _mm512_i32gather_ps(atm2_0, rx, 4);
            __m512 ry2 = _mm512_i32gather_ps(atm2_0, ry, 4);
            __m512 rz2 = _mm512_i32gather_ps(atm2_0, rz, 4);

            __m512i gid2_f  = _mm512_i32gather_epi32(atm2_0, AtomId,   4);
            __m512i gid2_0  = _mm512_sub_epi32(gid2_f, one_i512);
            __m512i type2_f = _mm512_i32gather_epi32(gid2_0, AtomType, 4);
            __m512i type2_0 = _mm512_sub_epi32(type2_f, one_i512);
            __m512i ff_idx  = _mm512_add_epi32(
                                  _mm512_mullo_epi32(type2_0, ntype_v512), type1_0_v512);

            /* entry m of the pair is tab[8*ff_idx + m] */
            ff_idx = _mm512_slli_epi32(ff_idx, 3);
            __m512 aeps_v = _mm512_i32gather_ps(ff_idx, tab,     4);
            __m512 aeps_l = _mm512_i32gather_ps(ff_idx, tab + 1, 4);
            __m512 sig_v  = _mm512_i32gather_ps(ff_idx, tab + 2, 4);
            __m512 sig_l  = _mm512_i32gather_ps(ff_idx, tab + 3, 4);
            __m512 rc_v   = _mm512_i32gather_ps(ff_idx, tab + 4, 4);
            __m512 rc_l   = _mm512_i32gather_ps(ff_idx, tab + 5, 4);
            __m512 bs4_v  = _mm512_i32gather_ps(ff_idx, tab + 6, 4);
            __m512 bs4_l  = _mm512_i32gather_ps(ff_idx, tab + 7, 4);

            __m512 dx = _mm512_sub_ps(_mm512_set1_ps(rx1), rx2);
            __m512 dy = _mm512_sub_ps(_mm512_set1_ps(ry1), ry2);
            __m512 dz = _mm512_sub_ps(_mm512_set1_ps(rz1), rz2);
            __m512 rijsq = _mm512_fmadd_ps(dz, dz,
                               _mm512_fmadd_ps(dy, dy, _mm512_mul_ps(dx, dx)));

            __m512 rg = _mm512_mul_ps(_mm512_set1_ps(aguard), sig_v);
            __mmask16 mask = _mm512_cmp_ps_mask(rijsq, _mm512_mul_ps(rg, rg), _CMP_LT_OQ);
            if (mask == 0) continue;

            __m512 r_v  = _mm512_sqrt_ps(rijsq);
            __m512 rinv = _mm512_div_ps(one_v512, r_v);
            /* d = r - a sigma < 0; -1 in the lanes outside the cutoff */
            __m512 d    = _mm512_mask_blend_ps(mask, _mm512_set1_ps(-1.f),
                              _mm512_sub_ps(_mm512_sub_ps(r_v, rc_v), rc_l));
            __m512 dinv = _mm512_div_ps(one_v512, d);
            __m512 sd   = _mm512_fmadd_ps(sig_l, dinv, _mm512_mul_ps(sig_v, dinv));
            __m512 ex   = sw2_exp_ps_512(sd);
            __m512 ri2  = _mm512_mul_ps(rinv, rinv);
            __m512 ri4  = _mm512_mul_ps(ri2, ri2);
            __m512 bsr4 = _mm512_fmadd_ps(bs4_l, ri4, _mm512_mul_ps(bs4_v, ri4));
            __m512 ae   = _mm512_fmadd_ps(aeps_l, ex, _mm512_mul_ps(aeps_v, ex));
            __m512 u    = _mm512_mul_ps(ae, _mm512_sub_ps(bsr4, one_v512));
            /* -dU/dr = 4 ae bsr4 / r + u sigma / d^2 */
            __m512 mdudr = _mm512_fmadd_ps(_mm512_mul_ps(_mm512_set1_ps(4.f), ae),
                                           _mm512_mul_ps(bsr4, rinv),
                                           _mm512_mul_ps(u, _mm512_mul_ps(sd, dinv)));
            __m512 uij = _mm512_maskz_mov_ps(mask, u);
            __m512 fij = _mm512_maskz_mul_ps(mask, mdudr, rinv);

            __m512 fx = _mm512_mul_ps(fij, dx);
            __m512 fy = _mm512_mul_ps(fij, dy);
            __m512 fz = _mm512_mul_ps(fij, dz);
            fx1_acc = _mm512_fmadd_ps(fx, massinv1_v512, fx1_acc);
            fy1_acc = _mm512_fmadd_ps(fy, massinv1_v512, fy1_acc);
            fz1_acc = _mm512_fmadd_ps(fz, massinv1_v512, fz1_acc);

            float uij_a[16], fx_a[16], fy_a[16], fz_a[16];
            int   atm2_a[16], type2_a[16];
            _mm512_storeu_ps(uij_a, uij);
            _mm512_storeu_ps(fx_a, fx);
            _mm512_storeu_ps(fy_a, fy);
            _mm512_storeu_ps(fz_a, fz);
            _mm512_storeu_si512((__m512i*)atm2_a, atm2_0);
            _mm512_storeu_si512((__m512i*)type2_a, type2_0);

            for (int lane = 0; lane < 16; lane++) {
                if (!((mask >> lane) & 1)) continue;
                int   a   = atm2_a[lane];
                float mi2 = massinv_arr[type2_a[lane]];
                epot_loc += (double)uij_a[lane];
                ax[a] -= (double)(fx_a[lane] * mi2);
                ay[a] -= (double)(fy_a[lane] * mi2);
                az[a] -= (double)(fz_a[lane] * mi2);
            }
        }
        fx1 += (double)_mm512_reduce_add_ps(fx1_acc);
        fy1 += (double)_mm512_reduce_add_ps(fy1_acc);
        fz1 += (double)_mm512_reduce_add_ps(fz1_acc);
        } /* AVX-512 block */
#endif /* __AVX512F__ */

#ifdef __aarch64__
        {
        float32x4_t fx1_acc = vdupq_n_f32(0.f);
        float32x4_t fy1_acc = vdupq_n_f32(0.f);
        float32x4_t fz1_acc = vdupq_n_f32(0.f);
        const float32x4_t rx1_v = vdupq_n_f32(rx1), ry1_v = vdupq_n_f32(ry1), rz1_v = vdupq_n_f32(rz1);
        const float32x4_t massinv1_v = vdupq_n_f32(massinv1);
        const float32x4_t one_v = vdupq_n_f32(1.f);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            /* the eight constants of each of the four pairs, turned into eight vectors */
            const float *p0 = tab + 8*(t0*ntype+type1_0), *p1 = tab + 8*(t1*ntype+type1_0);
            const float *p2 = tab + 8*(t2*ntype+type1_0), *p3 = tab + 8*(t3*ntype+type1_0);
            float32x4_t z02 = vzip1q_f32(vld1q_f32(p0), vld1q_f32(p2));
            float32x4_t y02 = vzip2q_f32(vld1q_f32(p0), vld1q_f32(p2));
            float32x4_t z13 = vzip1q_f32(vld1q_f32(p1), vld1q_f32(p3));
            float32x4_t y13 = vzip2q_f32(vld1q_f32(p1), vld1q_f32(p3));
            float32x4_t aeps_v = vzip1q_f32(z02, z13), aeps_l = vzip2q_f32(z02, z13);
            float32x4_t sig_v  = vzip1q_f32(y02, y13), sig_l  = vzip2q_f32(y02, y13);
            z02 = vzip1q_f32(vld1q_f32(p0+4), vld1q_f32(p2+4));
            y02 = vzip2q_f32(vld1q_f32(p0+4), vld1q_f32(p2+4));
            z13 = vzip1q_f32(vld1q_f32(p1+4), vld1q_f32(p3+4));
            y13 = vzip2q_f32(vld1q_f32(p1+4), vld1q_f32(p3+4));
            float32x4_t rc_v  = vzip1q_f32(z02, z13), rc_l  = vzip2q_f32(z02, z13);
            float32x4_t bs4_v = vzip1q_f32(y02, y13), bs4_l = vzip2q_f32(y02, y13);

            float rx_a[4]={rx[a0],rx[a1],rx[a2],rx[a3]};
            float ry_a[4]={ry[a0],ry[a1],ry[a2],ry[a3]};
            float rz_a[4]={rz[a0],rz[a1],rz[a2],rz[a3]};
            float32x4_t dx = vsubq_f32(rx1_v, vld1q_f32(rx_a));
            float32x4_t dy = vsubq_f32(ry1_v, vld1q_f32(ry_a));
            float32x4_t dz = vsubq_f32(rz1_v, vld1q_f32(rz_a));
            float32x4_t rijsq = vfmaq_f32(vfmaq_f32(vmulq_f32(dx,dx), dy,dy), dz,dz);

            float32x4_t rg = vmulq_n_f32(sig_v, aguard);
            uint32x4_t mask = vcltq_f32(rijsq, vmulq_f32(rg, rg));
            if (vmaxvq_u32(mask) == 0) continue;

            float32x4_t r_v  = vsqrtq_f32(rijsq);
            float32x4_t rinv = vdivq_f32(one_v, r_v);
            /* d = r - a sigma < 0; -1 in the lanes outside the cutoff */
            float32x4_t d    = vbslq_f32(mask, vsubq_f32(vsubq_f32(r_v, rc_v), rc_l),
                                         vdupq_n_f32(-1.f));
            float32x4_t dinv = vdivq_f32(one_v, d);
            float32x4_t sd   = vfmaq_f32(vmulq_f32(sig_v, dinv), sig_l, dinv);
            float32x4_t ex   = sw2_exp_neon(sd);
            float32x4_t ri2  = vmulq_f32(rinv, rinv);
            float32x4_t ri4  = vmulq_f32(ri2, ri2);
            float32x4_t bsr4 = vfmaq_f32(vmulq_f32(bs4_v, ri4), bs4_l, ri4);
            float32x4_t ae   = vfmaq_f32(vmulq_f32(aeps_v, ex), aeps_l, ex);
            float32x4_t u    = vmulq_f32(ae, vsubq_f32(bsr4, one_v));
            /* -dU/dr = 4 ae bsr4 / r + u sigma / d^2 */
            float32x4_t mdudr = vfmaq_f32(vmulq_f32(u, vmulq_f32(sd, dinv)),
                                          vmulq_n_f32(ae, 4.f), vmulq_f32(bsr4, rinv));
            float32x4_t uij = vreinterpretq_f32_u32(vandq_u32(mask, vreinterpretq_u32_f32(u)));
            float32x4_t fij = vreinterpretq_f32_u32(vandq_u32(mask,
                                  vreinterpretq_u32_f32(vmulq_f32(mdudr, rinv))));

            float32x4_t fx = vmulq_f32(fij, dx);
            float32x4_t fy = vmulq_f32(fij, dy);
            float32x4_t fz = vmulq_f32(fij, dz);
            fx1_acc = vfmaq_f32(fx1_acc, fx, massinv1_v);
            fy1_acc = vfmaq_f32(fy1_acc, fy, massinv1_v);
            fz1_acc = vfmaq_f32(fz1_acc, fz, massinv1_v);

            float uij_a4[4], fx_a4[4], fy_a4[4], fz_a4[4];
            vst1q_f32(uij_a4, uij); vst1q_f32(fx_a4, fx);
            vst1q_f32(fy_a4, fy);   vst1q_f32(fz_a4, fz);
            const int   atm2_a4[4] = {a0, a1, a2, a3};
            const float mi2_a4[4]  = { massinv_arr[t0], massinv_arr[t1],
                                       massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a4[lane];
                epot_loc += (double)uij_a4[lane];
                ax[a] -= (double)(fx_a4[lane] * mi2_a4[lane]);
                ay[a] -= (double)(fy_a4[lane] * mi2_a4[lane]);
                az[a] -= (double)(fz_a4[lane] * mi2_a4[lane]);
            }
        }
        fx1 += (double)vaddvq_f32(fx1_acc);
        fy1 += (double)vaddvq_f32(fy1_acc);
        fz1 += (double)vaddvq_f32(fz1_acc);
        } /* NEON block */
#endif /* __aarch64__ */

#ifndef __aarch64__
        {
        const __m128 rx1_v = _mm_set1_ps(rx1), ry1_v = _mm_set1_ps(ry1), rz1_v = _mm_set1_ps(rz1);
        const __m128 one_v = _mm_set1_ps(1.f);

        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]-1, a1 = neigh[k+1]-1, a2 = neigh[k+2]-1, a3 = neigh[k+3]-1;
            int t0 = AtomType[AtomId[a0]-1]-1, t1 = AtomType[AtomId[a1]-1]-1;
            int t2 = AtomType[AtomId[a2]-1]-1, t3 = AtomType[AtomId[a3]-1]-1;

            /* the eight constants of each of the four pairs, turned into eight vectors */
            const float *p0 = tab + 8*(t0*ntype+type1_0), *p1 = tab + 8*(t1*ntype+type1_0);
            const float *p2 = tab + 8*(t2*ntype+type1_0), *p3 = tab + 8*(t3*ntype+type1_0);
            __m128 aeps_v = _mm_loadu_ps(p0), aeps_l = _mm_loadu_ps(p1);
            __m128 sig_v  = _mm_loadu_ps(p2), sig_l  = _mm_loadu_ps(p3);
            _MM_TRANSPOSE4_PS(aeps_v, aeps_l, sig_v, sig_l);
            __m128 rc_v  = _mm_loadu_ps(p0+4), rc_l  = _mm_loadu_ps(p1+4);
            __m128 bs4_v = _mm_loadu_ps(p2+4), bs4_l = _mm_loadu_ps(p3+4);
            _MM_TRANSPOSE4_PS(rc_v, rc_l, bs4_v, bs4_l);

            __m128 dx = _mm_sub_ps(rx1_v, _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]));
            __m128 dy = _mm_sub_ps(ry1_v, _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]));
            __m128 dz = _mm_sub_ps(rz1_v, _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]));
            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            __m128 rg   = _mm_mul_ps(_mm_set1_ps(aguard), sig_v);
            __m128 mask = _mm_cmplt_ps(rijsq, _mm_mul_ps(rg, rg));
            if (_mm_movemask_ps(mask) == 0) continue;

            __m128 r_v  = _mm_sqrt_ps(rijsq);
            __m128 rinv = _mm_div_ps(one_v, r_v);
            /* d = r - a sigma < 0; -1 in the lanes outside the cutoff */
            __m128 d    = _mm_sub_ps(_mm_sub_ps(r_v, rc_v), rc_l);
            d           = _mm_or_ps(_mm_and_ps(mask, d), _mm_andnot_ps(mask, _mm_set1_ps(-1.f)));
            __m128 dinv = _mm_div_ps(one_v, d);
            __m128 sd   = _mm_add_ps(_mm_mul_ps(sig_v, dinv), _mm_mul_ps(sig_l, dinv));
            __m128 ex   = sw2_exp_ps(sd);
            __m128 ri2  = _mm_mul_ps(rinv, rinv);
            __m128 ri4  = _mm_mul_ps(ri2, ri2);
            __m128 bsr4 = _mm_add_ps(_mm_mul_ps(bs4_v, ri4), _mm_mul_ps(bs4_l, ri4));
            __m128 ae   = _mm_add_ps(_mm_mul_ps(aeps_v, ex), _mm_mul_ps(aeps_l, ex));
            __m128 u    = _mm_mul_ps(ae, _mm_sub_ps(bsr4, one_v));
            /* -dU/dr = 4 ae bsr4 / r + u sigma / d^2 */
            __m128 mdudr = _mm_add_ps(
                _mm_mul_ps(_mm_mul_ps(_mm_set1_ps(4.f), ae), _mm_mul_ps(bsr4, rinv)),
                _mm_mul_ps(u, _mm_mul_ps(sd, dinv)));
            __m128 uij = _mm_and_ps(mask, u);
            __m128 fij = _mm_and_ps(mask, _mm_mul_ps(mdudr, rinv));

            __m128 fx = _mm_mul_ps(fij, dx);
            __m128 fy = _mm_mul_ps(fij, dy);
            __m128 fz = _mm_mul_ps(fij, dz);

            float uij_a[4], fx_a[4], fy_a[4], fz_a[4];
            _mm_storeu_ps(uij_a, uij);
            _mm_storeu_ps(fx_a, fx);
            _mm_storeu_ps(fy_a, fy);
            _mm_storeu_ps(fz_a, fz);
            int   atm2_a[4] = {a0, a1, a2, a3};
            float mi2_a[4]  = { massinv_arr[t0], massinv_arr[t1],
                                massinv_arr[t2], massinv_arr[t3] };
            for (int lane = 0; lane < 4; lane++) {
                int a = atm2_a[lane];
                fx1 += (double)(fx_a[lane] * massinv1);
                fy1 += (double)(fy_a[lane] * massinv1);
                fz1 += (double)(fz_a[lane] * massinv1);
                epot_loc += (double)uij_a[lane];
                ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
            }
        }
        } /* SSE block */
#endif /* !__aarch64__ */

        /* Scalar tail, in double precision */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            const float *p = tab + 8*(t*ntype + type1_0);
            double aeps = (double)p[0] + (double)p[1];
            double sig  = (double)p[2] + (double)p[3];
            double rc   = (double)p[4] + (double)p[5];
            double bs4  = (double)p[6] + (double)p[7];

            double rxij = (double)rx1 - (double)rx[a];
            double ryij = (double)ry1 - (double)ry[a];
            double rzij = (double)rz1 - (double)rz[a];
            double rsq = rxij*rxij + ryij*ryij + rzij*rzij;
            double rg  = (double)aguard * (double)p[2];
            if (rsq >= rg*rg) continue;

            double r    = sqrt(rsq);
            double rinv = 1.0 / r;
            double dinv = 1.0 / (r - rc);
            double bsr4 = bs4 * (rinv*rinv)*(rinv*rinv);
            double ae   = aeps * exp(sig*dinv);
            double u    = ae * (bsr4 - 1.0);
            double fij  = (4.0*ae*bsr4*rinv + u*sig*dinv*dinv) * rinv;

            fx1 += fij * rxij * (double)massinv1;
            fy1 += fij * ryij * (double)massinv1;
            fz1 += fij * rzij * (double)massinv1;
            epot_loc += u;
            ax[a] -= fij * rxij * (double)massinv_arr[t];
            ay[a] -= fij * ryij * (double)massinv_arr[t];
            az[a] -= fij * rzij * (double)massinv_arr[t];
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}
