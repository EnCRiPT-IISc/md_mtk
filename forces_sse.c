/* SSE-vectorized pair force kernel — maps to NEON on ARM64 via sse2neon.h */
#ifdef __aarch64__
#include "sse2neon.h"
#else
#include <immintrin.h>
#endif
#include <math.h>

/* Fast exp(x) — Cephes-style, ~4 ULP, valid for x in [-87, 88] */
static inline __m128 fast_exp_ps(__m128 x)
{
    const __m128 ln2inv = _mm_set1_ps(1.44269504f);
    const __m128 ln2hi  = _mm_set1_ps(0.693359375f);
    const __m128 ln2lo  = _mm_set1_ps(-2.12194440e-4f);
    const __m128 clamp_lo = _mm_set1_ps(-87.f);
    const __m128 clamp_hi = _mm_set1_ps( 88.f);
    x = _mm_max_ps(clamp_lo, _mm_min_ps(clamp_hi, x));
    __m128 n = _mm_round_ps(_mm_mul_ps(x, ln2inv),
                             _MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
    __m128 r = _mm_sub_ps(x, _mm_mul_ps(n, ln2hi));
    r = _mm_sub_ps(r, _mm_mul_ps(n, ln2lo));
    /* Degree-5 Horner for exp(r) on [-ln2/2, ln2/2] */
    __m128 p = _mm_set1_ps(1.f/120.f);
    p = _mm_add_ps(_mm_set1_ps(1.f/24.f), _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f/6.f),  _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(0.5f),     _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f),      _mm_mul_ps(p, r));
    p = _mm_add_ps(_mm_set1_ps(1.f),      _mm_mul_ps(p, r));
    __m128i ni = _mm_add_epi32(_mm_cvtps_epi32(n), _mm_set1_epi32(127));
    return _mm_mul_ps(p, _mm_castsi128_ps(_mm_slli_epi32(ni, 23)));
}

/* erfc(x) for x >= 0 using A&S 7.1.28 — max error 1.5e-7
 * Pass precomputed exp(-x^2) to reuse it for the virial term. */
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

/*
 * forces_pair_sse_  — called from Fortran (lowercase + trailing underscore).
 *
 * N = nlocal: outer loop runs only over local atoms.
 * Neighbor list entries may point to ghost atoms (index >= N, 0-based).
 *
 * Ghost positions are already placed at the correct periodic image by
 * ghost_exchange, so no minimum image convention is needed here.
 *
 * Newton's 3rd law:
 *   atm2 local  (a < N) : force on both atoms, full energy contribution
 *   atm2 ghost  (a >= N): force on atm1 only, half energy contribution
 *
 * Array layouts (Fortran column-major, 1-based → flat C pointers):
 *   list(max_buf, N)         : neighbors of atm1 at &list[atm1_0 * max_buf]
 *   eps_table(ntype, ntype)  : element (t1,t2) at eps_table[t2_0*ntype + t1_0]
 *   AtomType(N_global)       : indexed by global atom ID (1-based)
 *   AtomId(nlocal+nghosts)   : maps local/ghost slot → global atom ID (1-based)
 */
void forces_pair_sse_(
    const float *rx, const float *ry, const float *rz,
    const float *box_p, const float *rcutsq_p,
    const int   *list,
    const int   *total,
    const int   *max_buf_p,
    double *ax, double *ay, double *az,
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
    float rcutsq = *rcutsq_p;
    float alpha = *alpha_p, two_absp = 2.f * (*alpha_by_sqrt_pi_p);
    /* box_p unused: no MIC needed, ghost positions are already correct */

    __m128 rcutsq_v   = _mm_set1_ps(rcutsq);
    __m128 alpha_v    = _mm_set1_ps(alpha);
    __m128 two_absp_v = _mm_set1_ps(two_absp);
    __m128 zero_v     = _mm_setzero_ps();

    *ePot = 0.0;
    for (int i = 0; i < N; i++) { ax[i] = 0.0; ay[i] = 0.0; az[i] = 0.0; }

    for (int atm1_0 = 0; atm1_0 < N; atm1_0++) {
        int type1_0 = AtomType[AtomId[atm1_0] - 1] - 1;
        float massinv1 = massinv_arr[type1_0];
        float rx1 = rx[atm1_0], ry1 = ry[atm1_0], rz1 = rz[atm1_0];
        __m128 rx1_v = _mm_set1_ps(rx1);
        __m128 ry1_v = _mm_set1_ps(ry1);
        __m128 rz1_v = _mm_set1_ps(rz1);

        int tot = total[atm1_0];
        /* Column-major: neighbors of atm1_0 are contiguous */
        const int *neigh = list + (long)atm1_0 * max_buf;

        double fx1 = 0.0, fy1 = 0.0, fz1 = 0.0;
        double epot_loc = 0.0;

        int k = 0;

        /* ---- vectorized: 4 neighbors at a time ---- */
        for (; k <= tot - 4; k += 4) {
            int a0 = neigh[k]   - 1;
            int a1 = neigh[k+1] - 1;
            int a2 = neigh[k+2] - 1;
            int a3 = neigh[k+3] - 1;

            /* 0-based types for atm2 */
            int t0 = AtomType[AtomId[a0]-1] - 1;
            int t1 = AtomType[AtomId[a1]-1] - 1;
            int t2 = AtomType[AtomId[a2]-1] - 1;
            int t3 = AtomType[AtomId[a3]-1] - 1;

            /* FF parameters — column-major: elem(t1,t2) at t2*ntype+t1 */
            __m128 eps_v = _mm_set_ps(
                eps_table[t3*ntype + type1_0], eps_table[t2*ntype + type1_0],
                eps_table[t1*ntype + type1_0], eps_table[t0*ntype + type1_0]);
            __m128 sig_v = _mm_set_ps(
                sigmasq_table[t3*ntype + type1_0], sigmasq_table[t2*ntype + type1_0],
                sigmasq_table[t1*ntype + type1_0], sigmasq_table[t0*ntype + type1_0]);
            __m128 q1q2_v = _mm_set_ps(
                q1q2_table[t3*ntype + type1_0], q1q2_table[t2*ntype + type1_0],
                q1q2_table[t1*ntype + type1_0], q1q2_table[t0*ntype + type1_0]);

            /* Gather positions — no MIC, ghost positions already correct */
            __m128 rx2_v = _mm_set_ps(rx[a3], rx[a2], rx[a1], rx[a0]);
            __m128 ry2_v = _mm_set_ps(ry[a3], ry[a2], ry[a1], ry[a0]);
            __m128 rz2_v = _mm_set_ps(rz[a3], rz[a2], rz[a1], rz[a0]);

            __m128 dx = _mm_sub_ps(rx1_v, rx2_v);
            __m128 dy = _mm_sub_ps(ry1_v, ry2_v);
            __m128 dz = _mm_sub_ps(rz1_v, rz2_v);

            __m128 rijsq = _mm_add_ps(_mm_add_ps(
                _mm_mul_ps(dx,dx), _mm_mul_ps(dy,dy)), _mm_mul_ps(dz,dz));

            /* Cutoff mask — skip chunk if all 4 are outside */
            __m128 mask = _mm_cmplt_ps(rijsq, rcutsq_v);
            if (_mm_movemask_ps(mask) == 0) continue;

            /* Fast reciprocal sqrt + one Newton-Raphson step */
            __m128 rsqrt = _mm_rsqrt_ps(rijsq);
            rsqrt = _mm_mul_ps(rsqrt, _mm_sub_ps(_mm_set1_ps(1.5f),
                    _mm_mul_ps(_mm_set1_ps(0.5f),
                    _mm_mul_ps(rijsq, _mm_mul_ps(rsqrt, rsqrt)))));
            __m128 r_v = _mm_mul_ps(rijsq, rsqrt);  /* r = r^2 * (1/r) */

            /* LJ: sr2 = sigma^2/r^2 */
            __m128 sr2  = _mm_mul_ps(sig_v, _mm_mul_ps(rsqrt, rsqrt));
            __m128 sr6  = _mm_mul_ps(sr2, _mm_mul_ps(sr2, sr2));
            __m128 sr12 = _mm_mul_ps(sr6, sr6);

            /* Ewald real-space */
            __m128 ar        = _mm_mul_ps(alpha_v, r_v);
            __m128 exp_neg   = fast_exp_ps(_mm_sub_ps(zero_v, _mm_mul_ps(ar, ar)));
            __m128 erfc_ar   = fast_erfc_ps(ar, exp_neg);
            __m128 erfc_kr   = _mm_mul_ps(erfc_ar, rsqrt);   /* erfc(ar)/r */
            __m128 atmvirial = _mm_add_ps(erfc_kr,
                               _mm_mul_ps(two_absp_v, exp_neg));

            /* Energy and force magnitude (zeroed outside cutoff) */
            __m128 eps4  = _mm_mul_ps(_mm_set1_ps(4.f),  eps_v);
            __m128 eps24 = _mm_mul_ps(_mm_set1_ps(24.f), eps_v);
            __m128 uij = _mm_and_ps(mask,
                         _mm_add_ps(_mm_mul_ps(eps4, _mm_sub_ps(sr12, sr6)),
                                    _mm_mul_ps(q1q2_v, erfc_kr)));
            __m128 fij_n = _mm_add_ps(
                _mm_mul_ps(eps24, _mm_sub_ps(_mm_add_ps(sr12,sr12), sr6)),
                _mm_mul_ps(q1q2_v, atmvirial));
            /* fij = fij_num / rijsq = fij_num * rsqrt^2 */
            __m128 fij = _mm_and_ps(mask,
                         _mm_mul_ps(fij_n, _mm_mul_ps(rsqrt, rsqrt)));

            /* Force components = fij * displacement */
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
                if (a < N) {
                    /* local-local: Newton's 3rd law, full energy */
                    epot_loc += u;
                    ax[a] -= (double)(fx_a[lane] * mi2_a[lane]);
                    ay[a] -= (double)(fy_a[lane] * mi2_a[lane]);
                    az[a] -= (double)(fz_a[lane] * mi2_a[lane]);
                } else {
                    /* local-ghost: force on atm1 only, half energy */
                    epot_loc += 0.5 * u;
                }
            }
        }

        /* ---- scalar tail (remaining k < 4) ---- */
        for (; k < tot; k++) {
            int a = neigh[k] - 1;
            int t = AtomType[AtomId[a]-1] - 1;
            float eps     = eps_table    [t*ntype + type1_0];
            float sigmasq = sigmasq_table[t*ntype + type1_0];
            float q1q2    = q1q2_table   [t*ntype + type1_0];

            /* No MIC — ghost positions already correctly placed */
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
            if (a < N) {
                /* local-local: Newton's 3rd law, full energy */
                epot_loc += (double)uij;
                ax[a] -= (double)(fij * rxij * massinv_arr[t]);
                ay[a] -= (double)(fij * ryij * massinv_arr[t]);
                az[a] -= (double)(fij * rzij * massinv_arr[t]);
            } else {
                /* local-ghost: force on atm1 only, half energy */
                epot_loc += 0.5 * (double)uij;
            }
        }

        ax[atm1_0] += fx1;
        ay[atm1_0] += fy1;
        az[atm1_0] += fz1;
        *ePot += epot_loc;
    }
}
