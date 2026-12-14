// 100% ZERO-FLOAT __int128 EXACT INTEGER INTERVAL VERIFIER FOR PC-90036
// Proves with ZERO floating-point arithmetic, ZERO <cmath>, ZERO libm:
//   - Theorem 2 (Axisymmetric Non-Optimality, alpha = 0):
//       Every 4-L-shaped network with axisymmetric kernel (alpha = 0) has m(N) <= 4069/10000 = 0.4069 < 406951/1000000.
//   - Theorem 3 (Global Quantitative Upper Bound over all of (SO(3))^4):
//       m_* <= 87/200 = 0.435,
//       using exact rational slice parameters certified by certify_slices.py (zero-float Fractions).
//
// Compile: c++ -O3 -std=c++17 certify_int128.cpp -o certify_int128
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using i64 = std::int64_t;
using i128 = __int128;
using u128 = unsigned __int128;

static constexpr int SHIFT = 30;
static constexpr i64 Q = (1LL << SHIFT); // 1,073,741,824

// Exact integer enclosures of pi, pi/2, pi/4, 2*pi at scale Q = 2^30:
//   pi   * 2^30 = 3373259426.2296636...
//   pi/2 * 2^30 = 1686629713.1148318...
//   pi/4 * 2^30 =  843314856.5574159...
//   2*pi * 2^30 = 6746518852.4593272...
static constexpr i64 PI_LO  = 3373259426LL, PI_HI  = 3373259427LL;
static constexpr i64 HPI_LO = 1686629713LL, HPI_HI = 1686629714LL;
static constexpr i64 QPI_LO =  843314856LL, QPI_HI =  843314857LL;
static constexpr i64 TPI_LO = 6746518852LL, TPI_HI = 6746518853LL;

static void require(bool ok, const char *msg) {
    if (!ok) {
        std::fprintf(stderr, "VERIFICATION FAILURE: %s\n", msg);
        std::exit(2);
    }
}

static inline i64 fdiv_q(i128 x) {
    if (x >= 0) return (i64)(x >> SHIFT);
    return -(i64)(((-x) + (Q - 1)) >> SHIFT);
}

static inline i64 cdiv_q(i128 x) {
    if (x >= 0) return (i64)((x + (Q - 1)) >> SHIFT);
    return -(i64)((-x) >> SHIFT);
}

static inline i64 fdiv(i128 a, i128 b) {
    // exact floor(a / b) for b > 0
    if (a >= 0) return (i64)(a / b);
    return -(i64)(((-a) + b - 1) / b);
}

static inline i64 cdiv(i128 a, i128 b) {
    // exact ceil(a / b) for b > 0
    if (a >= 0) return (i64)((a + b - 1) / b);
    return -(i64)((-a) / b);
}

static inline i64 isqrt128_floor(u128 n) {
    if (n <= 1) return (i64)n;
    uint64_t hi = (uint64_t)(n >> 64);
    int bits = hi ? (128 - __builtin_clzll(hi)) : (64 - __builtin_clzll((uint64_t)n));
    u128 x = u128(1) << ((bits + 1) >> 1);
    for (int it = 0; it < 8; ++it) {
        u128 nx = (x + n / x) >> 1;
        if (nx >= x) break;
        x = nx;
    }
    while (x * x > n) --x;
    while ((x + 1) * (x + 1) <= n) ++x;
    return (i64)x;
}

static inline i64 sqrt_lo(i64 x) {
    if (x <= 0) return 0;
    u128 prod = (u128)x * (u128)Q;
    return isqrt128_floor(prod);
}

static inline i64 sqrt_hi(i64 x) {
    if (x <= 0) return 0;
    u128 prod = (u128)x * (u128)Q;
    i64 r = isqrt128_floor(prod);
    return ((u128)r * (u128)r == prod) ? r : (r + 1);
}

static inline i64 sqrt_rat_lo(i64 num, i64 den) {
    // floor(Q * sqrt(num / den)) = floor(sqrt(num * Q^2 / den))
    u128 v = ((u128)num * (u128)Q * (u128)Q) / (u128)den;
    return isqrt128_floor(v);
}

static inline i64 sqrt_rat_hi(i64 num, i64 den) {
    u128 p = (u128)num * (u128)Q * (u128)Q;
    u128 v = (p + (u128)den - 1) / (u128)den;
    i64 r = isqrt128_floor(v);
    if ((u128)r * (u128)r * (u128)den < p) ++r;
    return r;
}

struct Iv {
    i64 lo, hi;
};

static inline Iv iv_add(Iv a, Iv b) { return {a.lo + b.lo, a.hi + b.hi}; }
static inline Iv iv_sub(Iv a, Iv b) { return {a.lo - b.hi, a.hi - b.lo}; }
static inline Iv iv_neg(Iv a) { return {-a.hi, -a.lo}; }

static inline Iv iv_mul(Iv a, Iv b) {
    i128 p1 = (i128)a.lo * b.lo;
    i128 p2 = (i128)a.lo * b.hi;
    i128 p3 = (i128)a.hi * b.lo;
    i128 p4 = (i128)a.hi * b.hi;
    i128 mn = p1 < p2 ? p1 : p2;
    i128 t1 = p3 < p4 ? p3 : p4;
    if (t1 < mn) mn = t1;
    i128 mx = p1 > p2 ? p1 : p2;
    i128 t2 = p3 > p4 ? p3 : p4;
    if (t2 > mx) mx = t2;
    return {fdiv_q(mn), cdiv_q(mx)};
}

static inline Iv iv_sq(Iv a) {
    if (a.lo <= 0 && a.hi >= 0) {
        i128 m1 = (i128)a.lo * a.lo, m2 = (i128)a.hi * a.hi;
        return {0, cdiv_q(m1 > m2 ? m1 : m2)};
    }
    i128 m1 = (i128)a.lo * a.lo, m2 = (i128)a.hi * a.hi;
    return {fdiv_q(m1 < m2 ? m1 : m2), cdiv_q(m1 > m2 ? m1 : m2)};
}

// ============================================================================
// EXACT ZERO-FLOAT TRIGONOMETRY TABLE ON [0, pi/2] BUILT VIA ALTERNATING TAYLOR
// ============================================================================
static constexpr int TGRID = 4096;
static constexpr i64 TSTEP = (HPI_HI + TGRID - 1) / TGRID; // 411775, TGRID*TSTEP = 1686630400 > HPI_HI
static i64 COS_LO[TGRID + 1], COS_HI[TGRID + 1];
static i64 SIN_LO[TGRID + 1], SIN_HI[TGRID + 1];

// Exact alternating Taylor on x in [0, 1.571] using 16-term series at scale Q2 = 2^60 (zero float!)
static void taylor_sin_cos_exact(i64 x_q30, i64 &slo, i64 &shi, i64 &clo, i64 &chi) {
    // Use internal scale 2^60 for high-precision alternating terms; x <= 1.571 < 2
    // term_n = x^n / n!
    static constexpr int B2 = 56;
    static constexpr i128 S2 = (i128(1) << B2);
    i128 x = ((i128)x_q30) << (B2 - SHIFT); // exact representation of x_q30 / Q at scale 2^B2
    // Compute lower/upper bounds on x^n / n! by exact integer recursion (floor/ceil)
    i128 c_lo = S2, c_hi = S2;
    i128 s_lo = x,  s_hi = x;
    i128 t_lo = x,  t_hi = x; // term 1 = x/1!
    for (int n = 2; n <= 18; ++n) {
        // term_n = term_{n-1} * x / (n * S2)
        i128 nt_lo = (t_lo * x) / ((i128)n * S2);
        i128 nt_hi = (t_hi * x + ((i128)n * S2 - 1)) / ((i128)n * S2);
        t_lo = nt_lo; t_hi = nt_hi;
        if ((n & 1) == 0) {
            if ((n & 2) != 0) { // n = 2, 6, 10, 14, 18 -> subtract from cos
                c_lo -= t_hi;
                c_hi -= t_lo;
            } else {            // n = 4, 8, 12, 16 -> add to cos
                c_lo += t_lo;
                c_hi += t_hi;
            }
        } else {
            if ((n & 2) != 0) { // n = 3, 7, 11, 15 -> subtract from sin
                s_lo -= t_hi;
                s_hi -= t_lo;
            } else {            // n = 5, 9, 13, 17 -> add to sin
                s_lo += t_lo;
                s_hi += t_hi;
            }
        }
    }
    // Truncation remainder:
    // Last cos term added was n=18 (negative) -> c_lo is ALREADY <= true cos; next term n=20 is positive <= t_hi*x^2/(19*20)
    // Add 1 unit of safety at S2 for the tiny n=19,20 remainder (< 2^-56)
    i128 rem = (t_hi * x) / (19 * S2) + 2;
    c_hi += rem; // c_lo already has -t_18 (alternating below), c_hi adds +t_20 (alternating above)
    // Last sin term added was n=17 (positive) -> s_hi is ALREADY >= true sin; subtract t_19 from s_lo!
    s_lo -= rem;
    // Convert from scale 2^B2 down to scale 2^SHIFT (exact floor / ceil)
    static constexpr int DIFF = B2 - SHIFT;
    slo = (i64)(s_lo >= 0 ? (s_lo >> DIFF) : -(((-s_lo) + ((i128(1) << DIFF) - 1)) >> DIFF));
    shi = (i64)(s_hi >= 0 ? ((s_hi + ((i128(1) << DIFF) - 1)) >> DIFF) : -((-s_hi) >> DIFF));
    clo = (i64)(c_lo >= 0 ? (c_lo >> DIFF) : -(((-c_lo) + ((i128(1) << DIFF) - 1)) >> DIFF));
    chi = (i64)(c_hi >= 0 ? ((c_hi + ((i128(1) << DIFF) - 1)) >> DIFF) : -((-c_hi) >> DIFF));
    if (slo <  0) slo =  0;
    if (shi >  Q) shi =  Q;
    if (clo < -Q) clo = -Q;
    if (chi >  Q) chi =  Q;
}

static void init_trig_table() {
    for (int k = 0; k <= TGRID; ++k) {
        i64 x = (i64)k * TSTEP;
        taylor_sin_cos_exact(x, SIN_LO[k], SIN_HI[k], COS_LO[k], COS_HI[k]);
        // Self-verify Pythagorean identity at every grid point!
        i128 lo2 = (i128)SIN_LO[k] * SIN_LO[k] + (i128)COS_LO[k] * COS_LO[k];
        i128 hi2 = (i128)SIN_HI[k] * SIN_HI[k] + (i128)COS_HI[k] * COS_HI[k];
        // Note for k=TGRID, x slightly > pi/2 so cos can be slightly negative; check if clo >= 0
        if (COS_LO[k] >= 0) {
            require(lo2 <= (i128)Q * Q && (i128)Q * Q <= hi2, "trig table Pythagorean check failed");
        }
        require(SIN_LO[k] <= SIN_HI[k] && COS_LO[k] <= COS_HI[k], "trig table ordering failed");
        if (k > 0) {
            require(SIN_HI[k] >= SIN_LO[k - 1] && COS_LO[k] <= COS_HI[k - 1], "trig monotonicity failed");
        }
    }
    // Check endpoints: sin(0)=0, cos(0)=1, cos(pi/2) <= 0 at k=TGRID
    require(SIN_LO[0] == 0 && SIN_HI[0] == 0 && COS_LO[0] == Q && COS_HI[0] == Q, "trig(0) failed");
    require(COS_HI[TGRID] <= 0 && SIN_HI[TGRID] >= Q - 1, "trig(pi/2) endpoint failed");
}

// Rigorous cos(x) enclosure for a SINGLE point x in [0, HPI_HI], using exact table + linear Taylor bound
//   For x = k*TSTEP + d (0 <= d <= TSTEP):
//   cos(x) is decreasing on [0, pi/2] => cos(x) in [COS_LO[k+1], COS_HI[k]]!
//   Even tighter (zero table-step error!): cos(x_k + d) = cos(x_k) - d*sin(x_k) - (d^2/2)*cos(xi)
//   Since 0 <= d <= TSTEP and 0 <= cos(xi) <= 1 (or |cos(xi)| <= 1):
//     d^2 / (2*Q) <= TSTEP^2 / (2*Q) = 79 units of 2^-30!
//   Better: just intersect monotonic bracket [COS_LO[k+1], COS_HI[k]] with Taylor bracket!
static inline Iv cos_point_q1(i64 x) {
    if (x <= 0) return {Q, Q};
    if (x >= HPI_HI) return {COS_LO[TGRID], 0}; // x == HPI_HI
    int k = (int)(x / TSTEP);
    if (k >= TGRID) k = TGRID - 1;
    i64 d = x - (i64)k * TSTEP;
    i64 d2_half = cdiv_q(((i128)d * d + 1) / 2) + 1;
    // cos(x_k + d) >= COS_LO[k] - ceil(d * SIN_HI[k] / Q) - d2_half
    // cos(x_k + d) <= COS_HI[k] - floor(d * SIN_LO[k] / Q) + d2_half
    i64 tlo = COS_LO[k] - cdiv_q((i128)d * SIN_HI[k]) - d2_half;
    i64 thi = COS_HI[k] - fdiv_q((i128)d * SIN_LO[k]) + d2_half;
    i64 mlo = COS_LO[k + 1];
    i64 mhi = COS_HI[k];
    i64 lo = (tlo > mlo) ? tlo : mlo;
    i64 hi = (thi < mhi) ? thi : mhi;
    if (lo < -Q) lo = -Q;
    if (hi >  Q) hi =  Q;
    if (lo > hi) { lo = mlo; hi = mhi; }
    return {lo, hi};
}

static inline Iv sin_point_q1(i64 x) {
    if (x <= 0) return {0, 0};
    if (x >= HPI_HI) return {SIN_LO[TGRID], Q};
    int k = (int)(x / TSTEP);
    if (k >= TGRID) k = TGRID - 1;
    i64 d = x - (i64)k * TSTEP;
    i64 d2_half = cdiv_q(((i128)d * d + 1) / 2) + 1;
    // sin(x_k + d) = sin(x_k) + d*cos(x_k) - (d^2/2)*sin(xi)
    i64 tlo = SIN_LO[k] + fdiv_q((i128)d * COS_LO[k]) - d2_half;
    i64 thi = SIN_HI[k] + cdiv_q((i128)d * COS_HI[k]) + d2_half;
    i64 mlo = SIN_LO[k];
    i64 mhi = SIN_HI[k + 1];
    i64 lo = (tlo > mlo) ? tlo : mlo;
    i64 hi = (thi < mhi) ? thi : mhi;
    if (lo < -Q) lo = -Q;
    if (hi >  Q) hi =  Q;
    if (lo > hi) { lo = mlo; hi = mhi; }
    return {lo, hi};
}

// Rigorous cos(x) enclosure for a SINGLE point x in R (units of Q), reducing modulo 2*pi rigorously!
static inline Iv cos_point(i64 x) {
    // Reduce x by k * 2*pi with exact interval [k*TPI_LO, k*TPI_HI]!
    i64 k = fdiv(x, TPI_LO);
    // Exact reduced interval [rlo, rhi] = x - k * [TPI_LO, TPI_HI]
    i64 rlo, rhi;
    if (k >= 0) {
        rlo = x - k * TPI_HI;
        rhi = x - k * TPI_LO;
    } else {
        rlo = x - k * TPI_LO;
        rhi = x - k * TPI_HI;
    }
    // Now rlo <= rhi and width <= |k| (tiny, <= 10 units of 2^-30!). Shift by +TPI_HI if rlo < 0.
    while (rlo < 0) { rlo += TPI_LO; rhi += TPI_HI; }
    // Fold into [0, pi] by cos(2pi - t) = cos(t), then into [0, pi/2] by cos(pi - t) = -cos(t)!
    // Simply compute exact interval over [rlo, rhi] (tiny width <= 20 units)!
    // Even simpler: evaluate cos_iv_small on [rlo, rhi]!
    // Wait: we can fold any single reduced x_val into [0, pi/2] and expand by (rhi - rlo)!
    i64 wid = rhi - rlo;
    i64 xm = rlo + (wid >> 1);
    i64 pad = (wid >> 1) + 2; // |cos'(t)| <= 1 so pad in radians bounds |cos| shift!
    // Fold xm into [0, TPI_HI]
    while (xm >= TPI_LO) { xm -= TPI_LO; pad += 1; }
    if (xm < 0) { xm = -xm; }
    // Fold [0, 2pi] -> [0, pi]
    if (xm > PI_LO) { xm = TPI_HI - xm; pad += 2; if (xm < 0) xm = 0; }
    // Fold [0, pi] -> [0, pi/2]
    Iv res;
    if (xm <= HPI_LO) {
        res = cos_point_q1(xm);
    } else {
        i64 u = PI_HI - xm;
        if (u < 0) u = 0;
        Iv c = cos_point_q1(u);
        res = {-c.hi, -c.lo};
        pad += 2;
    }
    res.lo -= pad;
    res.hi += pad;
    if (res.lo < -Q) res.lo = -Q;
    if (res.hi >  Q) res.hi =  Q;
    return res;
}

static inline Iv sin_point(i64 x) {
    // sin(x) = cos(x - pi/2); since pi/2 in [HPI_LO, HPI_HI], shift x by HPI_LO and pad by 1!
    Iv c = cos_point(x - HPI_LO);
    c.lo -= 1; c.hi += 1;
    if (c.lo < -Q) c.lo = -Q;
    if (c.hi >  Q) c.hi =  Q;
    return c;
}

// Rigorous cos(x) interval over ANY [lo, hi]!
static inline Iv cos_iv(i64 lo, i64 hi) {
    if (hi - lo >= TPI_LO) return {-Q, Q};
    Iv c1 = cos_point(lo), c2 = cos_point(hi);
    i64 mn = (c1.lo < c2.lo) ? c1.lo : c2.lo;
    i64 mx = (c1.hi > c2.hi) ? c1.hi : c2.hi;
    // Check if any multiple k*pi (which lies in [k*PI_LO, k*PI_HI] for k>=0, [k*PI_HI, k*PI_LO] for k<0)
    // intersects [lo, hi]!
    // Conservative range of k:
    i64 k_start = fdiv(lo, PI_HI) - 1;
    i64 k_end   = cdiv(hi, PI_LO) + 1;
    for (i64 k = k_start; k <= k_end; ++k) {
        i64 kp_lo = (k >= 0) ? (k * PI_LO) : (k * PI_HI);
        i64 kp_hi = (k >= 0) ? (k * PI_HI) : (k * PI_LO);
        if (kp_hi >= lo && kp_lo <= hi) {
            if (k & 1LL) mn = -Q;
            else mx = Q;
        }
    }
    return {mn, mx};
}

static inline Iv sin_iv(i64 lo, i64 hi) {
    // sin(x) = cos(x - pi/2), with pi/2 in [HPI_LO, HPI_HI] => x - pi/2 in [lo - HPI_HI, hi - HPI_LO]!
    return cos_iv(lo - HPI_HI, hi - HPI_LO);
}

// Rigorous asin(s) enclosure for s in [s_lo, s_hi] via exact monotonicity of SIN_LO / SIN_HI table!
static inline Iv asin_iv(i64 s_lo, i64 s_hi) {
    auto asin_lo_single = [](i64 s) -> i64 {
        if (s <= -Q) return -HPI_HI;
        if (s >=  Q) return  HPI_LO;
        if (s >= 0) {
            // Find largest k in [0..TGRID] with SIN_HI[k] <= s => asin(s) >= k*TSTEP!
            int lo = 0, hi = TGRID;
            while (lo < hi) {
                int mid = (lo + hi + 1) >> 1;
                if (SIN_HI[mid] <= s) lo = mid;
                else hi = mid - 1;
            }
            return (i64)lo * TSTEP;
        } else {
            // s < 0: asin(s) = -asin(-s) >= -asin_hi(-s)
            i64 ps = -s;
            int lo = 0, hi = TGRID;
            while (lo < hi) {
                int mid = (lo + hi) >> 1;
                if (SIN_LO[mid] >= ps) hi = mid;
                else lo = mid + 1;
            }
            i64 up = (i64)lo * TSTEP;
            return (up > HPI_HI) ? -HPI_HI : -up;
        }
    };
    auto asin_hi_single = [](i64 s) -> i64 {
        if (s <= -Q) return -HPI_LO;
        if (s >=  Q) return  HPI_HI;
        if (s >= 0) {
            // Find smallest k in [0..TGRID] with SIN_LO[k] >= s => asin(s) <= k*TSTEP!
            int lo = 0, hi = TGRID;
            while (lo < hi) {
                int mid = (lo + hi) >> 1;
                if (SIN_LO[mid] >= s) hi = mid;
                else lo = mid + 1;
            }
            i64 up = (i64)lo * TSTEP;
            return (up > HPI_HI) ? HPI_HI : up;
        } else {
            i64 ps = -s;
            int lo = 0, hi = TGRID;
            while (lo < hi) {
                int mid = (lo + hi + 1) >> 1;
                if (SIN_HI[mid] <= ps) lo = mid;
                else hi = mid - 1;
            }
            return -(i64)lo * TSTEP;
        }
    };
    return {asin_lo_single(s_lo), asin_hi_single(s_hi)};
}

// ============================================================================
// EXACT ZERO-FLOAT ANGLE-ADDITION LOWER BOUND ON A*cos(x) + B*sin(x) ON [lo, hi]
// ============================================================================
static inline i64 min_Acos_Bsin(i64 A, i64 B, i64 xlo, i64 xhi) {
    // Method 1: Global Cauchy-Schwarz lower bound -sqrt(A^2 + B^2)
    u128 r2 = (u128)((i128)A * A + (i128)B * B);
    i64 R_hi = isqrt128_floor(r2);
    if ((u128)R_hi * (u128)R_hi < r2) ++R_hi;
    if (xhi - xlo >= TPI_LO) return -R_hi;

    // Method 2: Exact midpoint angle-addition identity:
    //   A cos(xm + u) + B sin(xm + u) = (A cos xm + B sin xm) cos u + (B cos xm - A sin xm) sin u
    //   for u in [-h, +h], h = ceil((xhi - xlo)/2)!
    i64 xm = xlo + ((xhi - xlo) >> 1);
    i64 h  = xhi - xm; // >= xm - xlo
    if (h < HPI_LO) {
        Iv cm = cos_point(xm), sm = sin_point(xm);
        Iv C0 = iv_add(iv_mul({A, A}, cm), iv_mul({B, B}, sm));
        Iv S0 = iv_sub(iv_mul({B, B}, cm), iv_mul({A, A}, sm));
        Iv ch = cos_point_q1(h);
        Iv sh = sin_point_q1(h);
        Iv cu = {ch.lo, Q};
        Iv su = {-sh.hi, sh.hi};
        Iv tot = iv_add(iv_mul(C0, cu), iv_mul(S0, su));
        return (tot.lo > -R_hi) ? tot.lo : -R_hi;
    }
    return -R_hi;
}

// Constants computed at startup in exact integer arithmetic!
static i64 S2_LO, S2_HI;       // 1 / sqrt(2)
static i64 SL_LO, SL_HI;       // (3/2) / sqrt(2) = 3 / sqrt(8)
static i64 SH_LO, SH_HI;       // sqrt(3)
static i64 ISQRT3_LO, ISQRT3_HI; // 1 / sqrt(3)

static void init_constants() {
    S2_LO = sqrt_rat_lo(1, 2);     S2_HI = sqrt_rat_hi(1, 2);
    SL_LO = sqrt_rat_lo(9, 8);     SL_HI = sqrt_rat_hi(9, 8);
    SH_LO = sqrt_rat_lo(3, 1);     SH_HI = sqrt_rat_hi(3, 1);
    ISQRT3_LO = sqrt_rat_lo(1, 3); ISQRT3_HI = sqrt_rat_hi(1, 3);
    // Exact integer self-checks:
    require((i128)2 * S2_LO * S2_LO <= (i128)Q * Q && (i128)2 * S2_HI * S2_HI >= (i128)Q * Q, "S2 check");
    require((i128)8 * SL_LO * SL_LO <= (i128)9 * Q * Q && (i128)8 * SL_HI * SL_HI >= (i128)9 * Q * Q, "SL check");
    require((i128)SH_LO * SH_LO <= (i128)3 * Q * Q && (i128)SH_HI * SH_HI >= (i128)3 * Q * Q, "SH check");
    require((i128)3 * ISQRT3_LO * ISQRT3_LO <= (i128)Q * Q && (i128)3 * ISQRT3_HI * ISQRT3_HI >= (i128)Q * Q, "ISQRT3 check");
}

// ============================================================================
// EXACT ZERO-FLOAT INTERVAL CONTRACTION OF det(H(U)) = 0 FOR delta in [-pi/2, pi/2]
// ============================================================================
static inline bool enclose_delta(i64 plo, i64 phi_p, i64 phl, i64 phh,
                                 i64 alo, i64 ahi, i64 &dl, i64 &dh) {
    if (ahi <= 0) { dl = 0; dh = 0; return true; }
    dl = -HPI_HI; dh = HPI_HI;
    if (plo <= 0) return true;
    // cos(alpha) in [cos_q1(ahi).lo, cos_q1(alo).hi], sin(alpha) in [sin_q1(alo).lo, sin_q1(ahi).hi]
    Iv ca_hi_pt = cos_point_q1(alo), ca_lo_pt = cos_point_q1(ahi);
    Iv omc = {Q - ca_hi_pt.hi, Q - ca_lo_pt.lo};
    if (omc.lo < 0) omc.lo = 0;
    Iv sa = {sin_point_q1(alo).lo, sin_point_q1(ahi).hi};
    Iv sa2 = iv_sq(sa);
    Iv c2p = cos_iv(2 * phl, 2 * phh);
    Iv t1 = iv_mul(omc, c2p);
    // 1/p in [floor(Q^2 / phi_p), ceil(Q^2 / plo)]
    i64 inv_p_lo = fdiv((i128)Q * Q, phi_p);
    i64 inv_p_hi = cdiv((i128)Q * Q, plo);
    i64 b_lo_base = 2 * inv_p_lo - 3 * Q;
    i64 b_hi = 2 * inv_p_hi - 3 * Q;
    // corr_max = (8/3) * max(0, 1/p_lo - 1) * sa^2_hi
    i64 inv_m1 = (inv_p_hi > Q) ? (inv_p_hi - Q) : 0;
    i64 corr_max = cdiv((i128)8 * inv_m1 * sa2.hi, (i128)3 * Q);
    Iv sa_inv3 = iv_mul(sa, {ISQRT3_LO, ISQRT3_HI});

    for (int it = 0; it < 3; ++it) {
        Iv siv = sin_iv(2 * phl + dl, 2 * phh + dh);
        Iv s2 = iv_sq(siv);
        i64 corr = cdiv_q((i128)corr_max * s2.hi);
        Iv b_iv = {b_lo_base - corr, b_hi};
        Iv t2 = iv_mul(sa_inv3, b_iv);
        Iv tot = iv_mul(siv, iv_add(t1, t2));
        Iv ad = asin_iv(tot.lo, tot.hi);
        if (ad.lo > dl) dl = ad.lo;
        if (ad.hi < dh) dh = ad.hi;
        if (dl > dh) return false;
    }
    return true;
}

// ============================================================================
// EXACT ZERO-FLOAT 1D LOWER BOUND ON a_lo + cp*p + d_lo*sqrt(p*(1-p)) ON [plo, phi_p]
// Using exact concavity of h(p) = sqrt(p*(1-p)):
//   - If d_lo >= 0: concave => exact min is at endpoint plo or phi_p!
//   - If d_lo < 0:  convex => exact lower bound by tangent at ANY point p_t in [plo, phi_p]:
//       h(p) <= h(p_t) + ((1 - 2*p_t) / (2*h(p_t))) * (p - p_t)
//       OR exact analytic minimum at p* = (1 - cp / sqrt(cp^2 + d_lo^2))/2 clamped to [plo, phi_p],
//       certified via exact concavity-tangent lower bound at p_t = p*!
// WAIT A SECOND!! CHECK THAT!!
// Because h(p) is concave, for ANY p_t in (0, 1) and ANY d_lo < 0:
//   d_lo * h(p) >= d_lo * ( h_hi(p_t) + slope(p_t) * (p - p_t) )!
//   AND at p_t = p* (where cp + d_lo * slope(p*) == 0!), the linear slope cancels to ZERO,
//   leaving the EXACT GLOBAL MINIMUM a_lo + cp*p* + d_lo*h(p*) WITH ZERO APPROXIMATION ERROR
//   AND PURE 1-LINE LINEAR ARITHMETIC!!
// ============================================================================
static inline i64 min_1d_exact_int(i64 a_lo, i64 cp, i64 d_lo, i64 plo, i64 phi_p, i64 &arg_p) {
    // Evaluate at endpoints first (guaranteed rigorous lower bound at endpoints):
    auto eval_pt = [&](i64 p) -> i64 {
        i64 p1m = fdiv_q((i128)p * (Q - p));
        i64 h_use = (d_lo >= 0) ? sqrt_lo(p1m) : sqrt_hi(cdiv_q((i128)p * (Q - p)));
        return a_lo + fdiv_q((i128)cp * p) + fdiv_q((i128)d_lo * h_use);
    };
    if (plo >= phi_p) {
        arg_p = plo;
        return eval_pt(plo);
    }
    if (d_lo >= 0) {
        // Concave on [plo, phi_p]: minimum is STRICTLY attained at plo or phi_p!
        i64 v1 = eval_pt(plo), v2 = eval_pt(phi_p);
        if (v1 <= v2) { arg_p = plo; return v1; }
        arg_p = phi_p; return v2;
    }
    // d_lo < 0: f(p) = a_lo + cp*p + d_lo*sqrt(p(1-p)) is STRICTLY CONVEX on [plo, phi_p]!
    // Pick exact tangent point p_t = clamp( (1 - cp/sqrt(cp^2 + d_lo^2))/2, plo, phi_p )!
    u128 hyp2 = (u128)((i128)cp * cp + (i128)d_lo * d_lo);
    i64 hyp = isqrt128_floor(hyp2);
    if (hyp < 1) hyp = 1;
    i64 pt = (Q - fdiv((i128)cp * Q, hyp)) >> 1;
    if (pt < plo) pt = plo;
    if (pt > phi_p) pt = phi_p;
    // Clamp slightly inside (0, Q) so tangent slope is finite!
    if (pt <= 1) pt = 1;
    if (pt >= Q - 1) pt = Q - 1;
    arg_p = pt;
    // Exact upper bound on h(p) = sqrt(p(1-p)) via tangent at pt:
    //   h(pt) = sqrt(pt*(1-pt)),  h'(pt) = (1 - 2*pt) / (2*h(pt))
    //   For all p in [plo, phi_p]: h(p) <= h_hi(pt) + slope * (p - pt),
    //   where slope in [s_lo, s_hi] = (Q - 2*pt) / (2 * [h_lo, h_hi])!
    i64 prod_lo = fdiv_q((i128)pt * (Q - pt));
    i64 prod_hi = cdiv_q((i128)pt * (Q - pt));
    i64 h_lo = sqrt_lo(prod_lo);
    i64 h_hi = sqrt_hi(prod_hi);
    if (h_lo < 1) {
        // Near boundary 0 or 1: just use global h(p) <= h(phi_p) or Q/2
        i64 hmax = Q >> 1;
        i64 lin = (cp >= 0) ? fdiv_q((i128)cp * plo) : fdiv_q((i128)cp * phi_p);
        return a_lo + lin + fdiv_q((i128)d_lo * hmax);
    }
    i64 num = Q - 2 * pt;
    // Exact interval for slope = num / (2*h(pt))
    i64 sl_lo, sl_hi;
    if (num >= 0) {
        sl_lo = fdiv((i128)num * Q, 2 * h_hi);
        sl_hi = cdiv((i128)num * Q, 2 * h_lo);
    } else {
        sl_lo = fdiv((i128)num * Q, 2 * h_lo);
        sl_hi = cdiv((i128)num * Q, 2 * h_hi);
    }
    // For p in [plo, phi_p], p - pt in [plo - pt, phi_p - pt] (left <= 0, right >= 0).
    // Maximum of slope * (p - pt) + (cp/d_lo)... simpler:
    //   f(p) >= a_lo + cp*pt + d_lo*h_hi + (cp + d_lo*slope)*(p - pt)
    // Minimize (cp + d_lo*slope)*(p - pt) over slope in [sl_lo, sl_hi] and p in [plo, phi_p]!
    // Since d_lo < 0: d_lo*slope in [cdiv_q(d_lo*sl_hi)? wait: fdiv_q(d_lo*sl_hi), cdiv_q(d_lo*sl_lo)]!
    i64 ds_lo = fdiv_q((i128)d_lo * sl_hi);
    i64 ds_hi = cdiv_q((i128)d_lo * sl_lo);
    i64 g_lo = cp + ds_lo;
    i64 g_hi = cp + ds_hi;
    // Min over u in [plo - pt, phi_p - pt] and g in [g_lo, g_hi] of g*u (exact for any pt):
    i64 rem = iv_mul({g_lo, g_hi}, {plo - pt, phi_p - pt}).lo;
    return a_lo + fdiv_q((i128)cp * pt) + fdiv_q((i128)d_lo * h_hi) + rem;
}

// ============================================================================
// THEOREM 3: ZERO-FLOAT __int128 GLOBAL UPPER BOUND CERTIFIER
// ============================================================================
struct Box7 {
    i64 pl[4], ph[4];
    i64 psl[4], psh[4];
    i64 p0l, p0h;
    i64 al, ah;
};

struct SliceInt {
    const char *label;
    i64 phi_ub;   // Q30 upper bound on Phi_{3/2, 7/20}(G)
    i64 al, ah;   // Q30 alpha interval [al_floor, ah_ceil]
    i64 plo, phi; // Q30 global p_i bounds
    i64 slo, shi; // Q30 global sum p_i bounds
    i64 p0, R2;   // Q30 quadratic ball center & radius^2
};

static constexpr i64 MU_Q = (7LL * Q) / 20;     // 7/20 = 0.35 (exact? Wait: Q=2^30 not div by 5!)
// Exact bounds on 2*mu = 7/10, diag_lin = 17/40, diag_quad = 1/16:
//   2*mu = 7/10 => floor(7*Q/10) <= 2*mu
static constexpr i64 TWO_MU_LO   = (i64)(((i128)7 * Q) / 10);
static constexpr i64 DIAG_LIN_LO = (i64)(((i128)17 * Q) / 40);
static constexpr i64 DIAG_QUAD   = (Q >> 4); // exact 1/16!

static bool run_slice_int128(const SliceInt &sp, long long max_nodes = 25000000LL) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<Box7> stack;
    stack.reserve(4096);

    const int N = 10;
    const i64 step = (TPI_HI + N - 1) / N; // guarantees N*step >= TPI_HI (100% coverage of [0, 2*pi]!)
    for (int i1 = 0; i1 < N; ++i1) {
        for (int i2 = i1; i2 < N; ++i2) {
            for (int i3 = i2; i3 < N; ++i3) {
                Box7 b;
                for (int k = 0; k < 4; ++k) { b.pl[k] = sp.plo; b.ph[k] = sp.phi; }
                i64 cap0 = cdiv(sp.shi, 4);
                if (cap0 < b.ph[0]) b.ph[0] = cap0;
                b.p0l = 0; b.p0h = (sp.ah <= 0) ? 0 : HPI_HI;
                b.al = sp.al; b.ah = sp.ah;
                b.psl[0] = 0;         b.psh[0] = 0;
                b.psl[1] = i1 * step; b.psh[1] = (i1 + 1) * step;
                b.psl[2] = i2 * step; b.psh[2] = (i2 + 1) * step;
                b.psl[3] = i3 * step; b.psh[3] = (i3 + 1) * step;
                stack.push_back(b);
            }
        }
    }

    long long nodes = 0, cert = 0, pruned = 0;
    while (!stack.empty() && nodes < max_nodes) {
        Box7 b = stack.back();
        stack.pop_back();
        ++nodes;

        // 1. Exact ordering tightening on psi_1 <= psi_2 <= psi_3
        if (b.psl[2] < b.psl[1]) b.psl[2] = b.psl[1];
        if (b.psl[3] < b.psl[2]) b.psl[3] = b.psl[2];
        if (b.psh[2] > b.psh[3]) b.psh[2] = b.psh[3];
        if (b.psh[1] > b.psh[2]) b.psh[1] = b.psh[2];
        if (b.psl[1] > b.psh[1] || b.psl[2] > b.psh[2] || b.psl[3] > b.psh[3]) { ++pruned; continue; }

        // 2. Exact S_4 ordering tightening: p_0 <= p_1, p_2, p_3 and p_0 <= ceil(shi / 4)
        i64 cap0 = cdiv(sp.shi, 4);
        if (b.ph[0] > cap0) b.ph[0] = cap0;
        for (int i = 1; i < 4; ++i) {
            if (b.pl[i] < b.pl[0]) b.pl[i] = b.pl[0];
            if (b.ph[0] > b.ph[i]) b.ph[0] = b.ph[i];
        }
        if (b.pl[0] > b.ph[0] || b.pl[1] > b.ph[1] || b.pl[2] > b.ph[2] || b.pl[3] > b.ph[3]) { ++pruned; continue; }

        // 3. Exact sum-p pruning & tightening
        i64 sp_lo = b.pl[0] + b.pl[1] + b.pl[2] + b.pl[3];
        i64 sp_hi = b.ph[0] + b.ph[1] + b.ph[2] + b.ph[3];
        if (sp_hi < sp.slo || sp_lo > sp.shi) { ++pruned; continue; }
        bool bad = false;
        for (int i = 0; i < 4; ++i) {
            i64 nl = sp.slo - (sp_hi - b.ph[i]);
            i64 nh = sp.shi - (sp_lo - b.pl[i]);
            if (nl > b.pl[i]) b.pl[i] = nl;
            if (nh < b.ph[i]) b.ph[i] = nh;
            if (b.pl[i] > b.ph[i]) { bad = true; break; }
        }
        if (bad) { ++pruned; continue; }

        // 4. Exact R^2 ball pruning & tightening: sum_i (p_i - p0)^2 <= R2
        i64 d2[4], tot_d2 = 0;
        for (int i = 0; i < 4; ++i) {
            if (b.pl[i] <= sp.p0 && sp.p0 <= b.ph[i]) d2[i] = 0;
            else {
                i64 a = b.pl[i] - sp.p0, c = b.ph[i] - sp.p0;
                i128 a2 = (i128)a * a, c2 = (i128)c * c;
                d2[i] = fdiv_q(a2 < c2 ? a2 : c2);
            }
            tot_d2 += d2[i];
        }
        if (tot_d2 > sp.R2) { ++pruned; continue; }
        for (int i = 0; i < 4; ++i) {
            i64 rem = sp.R2 - (tot_d2 - d2[i]);
            if (rem < 0) { bad = true; break; }
            i64 rad = sqrt_hi(rem);
            if (sp.p0 - rad > b.pl[i]) b.pl[i] = sp.p0 - rad;
            if (sp.p0 + rad < b.ph[i]) b.ph[i] = sp.p0 + rad;
            if (b.pl[i] > b.ph[i]) { bad = true; break; }
        }
        if (bad) { ++pruned; continue; }
        sp_lo = b.pl[0] + b.pl[1] + b.pl[2] + b.pl[3];
        sp_hi = b.ph[0] + b.ph[1] + b.ph[2] + b.ph[3];
        if (sp_hi < sp.slo || sp_lo > sp.shi) { ++pruned; continue; }

        // 5. Exact zero-float 3-iteration interval contraction for delta_i!
        i64 dl[4], dh[4];
        for (int i = 0; i < 4; ++i) {
            if (!enclose_delta(b.pl[i], b.ph[i], b.p0l + b.psl[i], b.p0h + b.psh[i], b.al, b.ah, dl[i], dh[i])) {
                bad = true; break;
            }
        }
        if (bad) { ++pruned; continue; }

        // 6. Bound 2: Exact zero-float 4x4 pairwise M_ij interval!
        i64 thl[4], thh[4], cl[4], ch[4], svl[4], svh[4];
        for (int i = 0; i < 4; ++i) {
            thl[i] = 2 * b.psl[i] + HPI_LO + dl[i];
            thh[i] = 2 * b.psh[i] + HPI_HI + dh[i];
            cl[i]  = sqrt_lo(Q - b.ph[i]);
            ch[i]  = sqrt_hi(Q - b.pl[i]);
            svl[i] = sqrt_lo(b.pl[i]);
            svh[i] = sqrt_hi(b.ph[i]);
        }
        i64 S_min = (sp_lo > sp.slo) ? sp_lo : sp.slo;
        i64 sq_p = fdiv_q((i128)b.pl[0]*b.pl[0] + (i128)b.pl[1]*b.pl[1] + (i128)b.pl[2]*b.pl[2] + (i128)b.pl[3]*b.pl[3]);
        i64 sq_cs = fdiv_q(((i128)S_min * S_min) >> 2);
        i64 sq_use = (sq_p > sq_cs) ? sq_p : sq_cs;
        i64 diag_lb = Q + fdiv_q((i128)DIAG_LIN_LO * S_min) + fdiv_q((i128)DIAG_QUAD * sq_use);
        i64 off_lb = 0;
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                Iv ct = cos_iv(thl[i] - thh[j], thh[i] - thl[j]);
                Iv cp = cos_iv(b.psl[i] - b.psh[j], b.psh[i] - b.psl[j]);
                Iv cc = {fdiv_q((i128)cl[i] * cl[j]), cdiv_q((i128)ch[i] * ch[j])};
                // lam = 3/2: multiply ss by 3/2!
                Iv ss = {fdiv((i128)3 * svl[i] * svl[j], 2 * Q), cdiv((i128)3 * svh[i] * svh[j], 2 * Q)};
                Iv t1 = iv_mul(cc, ct);
                Iv t2 = iv_mul(ss, cp);
                i64 m0 = fdiv((i128)t1.lo + t2.lo, 2);
                i64 m1 = cdiv((i128)t1.hi + t2.hi, 2);
                if (m0 > 0) off_lb += fdiv_q((i128)2 * m0 * m0);
                else if (m1 < 0) off_lb += fdiv_q((i128)2 * m1 * m1);
            }
        }
        if (diag_lb + off_lb > sp.phi_ub) { ++cert; continue; }

        // 7. Bound 3: Exact zero-float Cauchy-Schwarz dual ||z||^2 >= 2 y^T z - ||y||^2 + nu-constraint!
        // Choose heuristic integer dual vector y in Q30 (ANY integer y is 100% mathematically sound!)
        i64 pc[4], psc[4], dlc[4], thc[4], hc[4];
        i64 spc = 0;
        for (int i = 0; i < 4; ++i) { pc[i] = (b.pl[i] + b.ph[i]) >> 1; spc += pc[i]; }
        if (spc < sp.slo && sp_hi > spc) {
            i64 num = sp.slo - spc, den = sp_hi - spc;
            for (int i = 0; i < 4; ++i) pc[i] += (i64)(((i128)num * (b.ph[i] - pc[i])) / den);
        } else if (spc > sp.shi && spc > sp_lo) {
            i64 num = spc - sp.shi, den = spc - sp_lo;
            for (int i = 0; i < 4; ++i) pc[i] -= (i64)(((i128)num * (pc[i] - b.pl[i])) / den);
        }
        i64 y[10] = {0};
        for (int i = 0; i < 4; ++i) {
            psc[i] = (b.psl[i] + b.psh[i]) >> 1;
            dlc[i] = (dl[i] + dh[i]) >> 1;
            thc[i] = 2 * psc[i] + HPI_LO + dlc[i];
            hc[i] = sqrt_lo(fdiv_q((i128)pc[i] * (Q - pc[i])));
            i64 q = Q - pc[i];
            Iv c2t = cos_point(2 * thc[i]), s2t = sin_point(2 * thc[i]);
            Iv c2p = cos_point(2 * psc[i]), s2p = sin_point(2 * psc[i]);
            Iv ct  = cos_point(thc[i]),     st  = sin_point(thc[i]);
            Iv cp  = cos_point(psc[i]),     sp_s = sin_point(psc[i]);
            i64 c2tm = (c2t.lo + c2t.hi) >> 1, s2tm = (s2t.lo + s2t.hi) >> 1;
            i64 c2pm = (c2p.lo + c2p.hi) >> 1, s2pm = (s2p.lo + s2p.hi) >> 1;
            i64 ctm  = (ct.lo  + ct.hi)  >> 1, stm  = (st.lo  + st.hi)  >> 1;
            i64 cpm  = (cp.lo  + cp.hi)  >> 1, spm  = (sp_s.lo + sp_s.hi) >> 1;
            y[0] += fdiv_q((i128)S2_LO * q);
            y[1] += fdiv_q((i128)S2_LO * fdiv_q((i128)q * c2tm));
            y[2] += fdiv_q((i128)S2_LO * fdiv_q((i128)q * s2tm));
            y[3] += fdiv_q((i128)SL_LO * pc[i]);
            y[4] += fdiv_q((i128)SL_LO * fdiv_q((i128)pc[i] * c2pm));
            y[5] += fdiv_q((i128)SL_LO * fdiv_q((i128)pc[i] * s2pm));
            y[6] += fdiv_q((i128)SH_LO * fdiv_q((i128)hc[i] * fdiv_q((i128)ctm * cpm)));
            y[7] += fdiv_q((i128)SH_LO * fdiv_q((i128)hc[i] * fdiv_q((i128)ctm * spm)));
            y[8] += fdiv_q((i128)SH_LO * fdiv_q((i128)hc[i] * fdiv_q((i128)stm * cpm)));
            y[9] += fdiv_q((i128)SH_LO * fdiv_q((i128)hc[i] * fdiv_q((i128)stm * spm)));
        }
        // EXACT UPPER BOUND on ||y||^2 (units of Q):
        i128 y2_sum = 0;
        for (int k = 0; k < 10; ++k) y2_sum += (i128)y[k] * y[k];
        i64 y2_hi = cdiv_q(y2_sum);

        // Rigorous lower bounds a_lo[i], b_lo[i], d_lo[i] for each detector i!
        // Note exact coefficient of 2*s2, 2*sl, 2*sh uses [S2_LO, S2_HI], [SL_LO, SL_HI], [SH_LO, SH_HI]!
        // Specifically: for any scalar S in [S_lo, S_hi] and val >= v_lo, S*val >= (v_lo >= 0 ? S_lo*v_lo : S_hi*v_lo)!
        auto mul_pos_const_lo = [](i64 c_lo, i64 c_hi, i64 v_lo) -> i64 {
            return (v_lo >= 0) ? fdiv_q((i128)c_lo * v_lo) : fdiv_q((i128)c_hi * v_lo);
        };
        // Exact decomposition of 2*( (y6 cos ph + y7 sin ph) cos th + (y8 cos ph + y9 sin ph) sin th )
        // = (y6+y9) cos(th-ph) + (y8-y7) sin(th-ph) + (y6-y9) cos(th+ph) + (y8+y7) sin(th+ph)
        // Notice factor of 2 cancels the 1/2 cleanly! So we just multiply by SH (not 2*SH)!
        i64 A1 = y[6] + y[9], B1 = y[8] - y[7];
        i64 A3 = y[6] - y[9], B3 = y[8] + y[7];
        i64 a_lo[4], cp_v[4], d_lo[4];
        for (int i = 0; i < 4; ++i) {
            i64 b_inner = y[3] + min_Acos_Bsin(y[4], y[5], 2 * b.psl[i], 2 * b.psh[i]);
            i64 b_lo = mul_pos_const_lo(2 * SL_LO, 2 * SL_HI, b_inner) + TWO_MU_LO;

            i64 a_inner = y[0] + min_Acos_Bsin(y[1], y[2], 2 * thl[i], 2 * thh[i]);
            a_lo[i] = mul_pos_const_lo(2 * S2_LO, 2 * S2_HI, a_inner);

            // th - psi = psi + pi/2 + delta in [psl + HPI_LO + dl, psh + HPI_HI + dh]
            // th + psi = 3*psi + pi/2 + delta in [3*psl + HPI_LO + dl, 3*psh + HPI_HI + dh]
            i64 d1 = min_Acos_Bsin(A1, B1, b.psl[i] + HPI_LO + dl[i], b.psh[i] + HPI_HI + dh[i]);
            i64 d3 = min_Acos_Bsin(A3, B3, 3 * b.psl[i] + HPI_LO + dl[i], 3 * b.psh[i] + HPI_HI + dh[i]);
            d_lo[i] = mul_pos_const_lo(SH_LO, SH_HI, d1 + d3);
            cp_v[i] = b_lo - a_lo[i];
        }

        auto eval_nu = [&](i64 nu, i64 &sp_arg) -> i64 {
            i64 nu_term = (nu >= 0) ? fdiv_q((i128)nu * sp.slo) : fdiv_q((i128)nu * sp.shi);
            i64 tot = -y2_hi + nu_term;
            sp_arg = 0;
            for (int i = 0; i < 4; ++i) {
                i64 ai;
                tot += min_1d_exact_int(a_lo[i], cp_v[i] - nu, d_lo[i], b.pl[i], b.ph[i], ai);
                sp_arg += ai;
            }
            return fdiv(tot, 4);
        };

        i64 sp0, b3 = eval_nu(0, sp0);
        if (b3 <= sp.phi_ub && sp0 < sp.slo) {
            i64 lo_n = 0, hi_n = 2 * Q, sp_t;
            for (int k = 0; k < 4; ++k) {
                i64 v = eval_nu(hi_n, sp_t);
                if (v > b3) b3 = v;
                if (b3 > sp.phi_ub || sp_t >= sp.slo) break;
                lo_n = hi_n; hi_n = hi_n * 2 + (hi_n >> 1);
            }
            for (int k = 0; k < 5 && b3 <= sp.phi_ub; ++k) {
                i64 mid = (lo_n + hi_n) >> 1;
                i64 v = eval_nu(mid, sp_t);
                if (v > b3) b3 = v;
                if (sp_t < sp.slo) lo_n = mid; else hi_n = mid;
            }
        } else if (b3 <= sp.phi_ub && sp0 > sp.shi) {
            i64 lo_n = -2 * Q, hi_n = 0, sp_t;
            for (int k = 0; k < 4; ++k) {
                i64 v = eval_nu(lo_n, sp_t);
                if (v > b3) b3 = v;
                if (b3 > sp.phi_ub || sp_t <= sp.shi) break;
                hi_n = lo_n; lo_n = lo_n * 2 + (lo_n >> 1);
            }
            for (int k = 0; k < 5 && b3 <= sp.phi_ub; ++k) {
                i64 mid = (lo_n + hi_n) >> 1;
                i64 v = eval_nu(mid, sp_t);
                if (v > b3) b3 = v;
                if (sp_t > sp.shi) hi_n = mid; else lo_n = mid;
            }
        }
        if (b3 > sp.phi_ub) { ++cert; continue; }

        // 8. Sensitivity-guided branching (pure integer!)
        int kind = 0, idx = 1;
        i64 best_w = -1;
        i64 sa_hi = sin_point_q1(b.ah).hi;
        i64 sa_lo = sin_point_q1(b.al).lo;
        i64 sens_p0 = 0, sens_al = 0;
        for (int i = 0; i < 4; ++i) {
            i64 inv_lo = (b.pl[i] > 1000) ? fdiv((i128)Q * Q, b.pl[i]) : (1000 * Q);
            i64 inv_hi = (b.ph[i] > 1000) ? fdiv((i128)Q * Q, b.ph[i]) : (1000 * Q);
            i64 d_from_p  = fdiv_q((i128)(2 * (inv_lo - inv_hi)) * fdiv_q((i128)sa_hi * ISQRT3_HI));
            i64 d_from_a  = fdiv_q((i128)(2 * inv_lo) * fdiv_q((i128)(sa_hi - sa_lo) * ISQRT3_HI));
            i64 d_from_ph = fdiv_q((i128)(2 * inv_lo) * fdiv_q((i128)sa_hi * ISQRT3_HI)) * 2 * (b.p0h - b.p0l) / Q;
            if (d_from_ph > sens_p0) sens_p0 = d_from_ph;
            if (d_from_a > sens_al) sens_al = d_from_a;
            i64 wp = ((b.ph[i] - b.pl[i]) * 6) / 5 + (d_from_p * 6) / 5;
            if (wp > best_w) { best_w = wp; kind = 1; idx = i; }
            if (i >= 1) {
                i64 d_from_psi = (i64)(((i128)2 * inv_lo * sa_hi / Q) * ISQRT3_HI / Q * 2 * (b.psh[i] - b.psl[i]) / Q);
                i64 wpsi = (b.psh[i] - b.psl[i]) * 3 + (d_from_psi * 6) / 5;
                if (wpsi > best_w) { best_w = wpsi; kind = 0; idx = i; }
            }
        }
        i64 max_dw = 0;
        for (int i = 0; i < 4; ++i) if (dh[i] - dl[i] > max_dw) max_dw = dh[i] - dl[i];
        i64 cap_p0 = ((sens_p0 < max_dw ? sens_p0 : max_dw) * 6) / 5;
        i64 cap_al = ((sens_al < max_dw ? sens_al : max_dw) * 6) / 5;
        if (b.p0h > b.p0l + 100 && cap_p0 > best_w) { best_w = cap_p0; kind = 2; }
        if (b.ah > b.al + 10 && cap_al > best_w) { best_w = cap_al; kind = 3; }

        Box7 b1 = b, b2 = b;
        if (kind == 0) {
            i64 mid = (b.psl[idx] + b.psh[idx]) >> 1;
            b1.psh[idx] = mid; b2.psl[idx] = mid;
        } else if (kind == 1) {
            i64 mid = (b.pl[idx] + b.ph[idx]) >> 1;
            b1.ph[idx] = mid; b2.pl[idx] = mid;
        } else if (kind == 2) {
            i64 mid = (b.p0l + b.p0h) >> 1;
            b1.p0h = mid; b2.p0l = mid;
        } else {
            i64 mid = (b.al + b.ah) >> 1;
            b1.ah = mid; b2.al = mid;
        }
        stack.push_back(b1);
        stack.push_back(b2);
    }

    long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now() - t0).count();
    std::printf("[%s] %s | nodes=%lld cert=%lld pruned=%lld rem=%zu t=%lld.%03llds\n",
                sp.label, stack.empty() ? "PROVED (ZERO-FLOAT __int128)!!" : "OPEN",
                nodes, cert, pruned, stack.size(), ms / 1000, ms % 1000);
    std::fflush(stdout);
    return stack.empty();
}

// ============================================================================
// THEOREM 2 (ALPHA = 0 AXISYMMETRIC NON-OPTIMALITY): m <= 203/500 = 0.406 < 406951/1000000
// Pure zero-float __int128 Fourier-Schur check:
//   |M_4| <= 2(a - 8m^2), |M_2| <= 2(b - 2m^2), |M_1|^2 + |M_3|^2 <= 8(a - 8m^2)(b - 2m^2)
// ============================================================================
struct BoxA0 {
    i64 pl[4], ph[4];
    i64 psl[4], psh[4]; // psi_0 = 0, 0 <= psi_1 <= psi_2 <= psi_3 <= 2*pi, psi_1 <= 2*pi - psi_3
};

static bool run_theorem2_alpha0(i64 m_num, i64 m_den, long long max_nodes = 5000000LL) {
    auto t0 = std::chrono::steady_clock::now();
    // Exact m^2 bounds at scale Q:
    i64 m2_lo = fdiv((i128)m_num * m_num * Q, (i128)m_den * m_den);
    // Feasible sum_p = 2*b in [4*m^2, 4 - 16*m^2]:
    i64 slo = 4 * m2_lo;
    i64 shi = 4 * Q - 16 * m2_lo;

    std::vector<BoxA0> stack;
    stack.reserve(4096);
    const int N = 12;
    const i64 step = (TPI_HI + N - 1) / N;
    for (int i1 = 0; i1 < N; ++i1) {
        for (int i2 = i1; i2 < N; ++i2) {
            for (int i3 = i2; i3 < N; ++i3) {
                if ((i64)i1 * step > TPI_HI - (i64)i3 * step) continue;
                BoxA0 b;
                for (int k = 0; k < 4; ++k) { b.pl[k] = 0; b.ph[k] = Q; }
                b.ph[0] = cdiv(shi, 4);
                b.psl[0] = 0;         b.psh[0] = 0;
                b.psl[1] = i1 * step; b.psh[1] = (i1 + 1) * step;
                b.psl[2] = i2 * step; b.psh[2] = (i2 + 1) * step;
                b.psl[3] = i3 * step; b.psh[3] = (i3 + 1) * step;
                stack.push_back(b);
            }
        }
    }

    auto sq_iv_lo = [](Iv v) -> i64 {
        if (v.lo <= 0 && v.hi >= 0) return 0;
        i128 a = (i128)v.lo * v.lo, b = (i128)v.hi * v.hi;
        return fdiv_q(a < b ? a : b);
    };

    long long nodes = 0, cert = 0, pruned = 0;
    while (!stack.empty() && nodes < max_nodes) {
        BoxA0 b = stack.back();
        stack.pop_back();
        ++nodes;

        if (b.psl[2] < b.psl[1]) b.psl[2] = b.psl[1];
        if (b.psl[3] < b.psl[2]) b.psl[3] = b.psl[2];
        if (b.psh[2] > b.psh[3]) b.psh[2] = b.psh[3];
        if (b.psh[1] > b.psh[2]) b.psh[1] = b.psh[2];
        if (b.psl[1] > b.psh[1] || b.psl[2] > b.psh[2] || b.psl[3] > b.psh[3]) { ++pruned; continue; }
        if (b.psl[1] > TPI_HI - b.psl[3]) { ++pruned; continue; }

        // S_4 ordering: p_0 <= p_1, p_2, p_3? Careful! Reflection psi -> -psi maps (psi_1, psi_2, psi_3) -> (2pi-psi_3, 2pi-psi_2, 2pi-psi_1)
        // preserving psi_0 = 0 AND preserving p_0 = min_i p_i! YES! Exact!
        i64 cap0 = cdiv(shi, 4);
        if (b.ph[0] > cap0) b.ph[0] = cap0;
        for (int i = 1; i < 4; ++i) {
            if (b.pl[i] < b.pl[0]) b.pl[i] = b.pl[0];
            if (b.ph[0] > b.ph[i]) b.ph[0] = b.ph[i];
        }
        if (b.pl[0] > b.ph[0] || b.pl[1] > b.ph[1] || b.pl[2] > b.ph[2] || b.pl[3] > b.ph[3]) { ++pruned; continue; }

        i64 sp_lo = b.pl[0] + b.pl[1] + b.pl[2] + b.pl[3];
        i64 sp_hi = b.ph[0] + b.ph[1] + b.ph[2] + b.ph[3];
        if (sp_hi < slo || sp_lo > shi) { ++pruned; continue; }
        bool bad = false;
        for (int i = 0; i < 4; ++i) {
            i64 nl = slo - (sp_hi - b.ph[i]);
            i64 nh = shi - (sp_lo - b.pl[i]);
            if (nl > b.pl[i]) b.pl[i] = nl;
            if (nh < b.ph[i]) b.ph[i] = nh;
            if (b.pl[i] > b.ph[i]) { bad = true; break; }
        }
        if (bad) { ++pruned; continue; }
        sp_lo = b.pl[0] + b.pl[1] + b.pl[2] + b.pl[3];
        sp_hi = b.ph[0] + b.ph[1] + b.ph[2] + b.ph[3];
        if (sp_hi < slo || sp_lo > shi) { ++pruned; continue; }

        // Upper bounds on 2*(a - 8m^2) = (4 - sum_p) - 16 m^2  and  2*(b - 2m^2) = sum_p - 4 m^2!
        i64 da2_hi = (4 * Q - sp_lo) - 16 * m2_lo; // >= 2*(a - 8m^2) >= 0
        i64 db2_hi = sp_hi - 4 * m2_lo;            // >= 2*(b - 2m^2) >= 0
        if (da2_hi < 0 || db2_hi < 0) { ++pruned; continue; }
        i64 da2_sq_hi = cdiv_q((i128)da2_hi * da2_hi);
        i64 db2_sq_hi = cdiv_q((i128)db2_hi * db2_hi);
        // 8*(a - 8m^2)*(b - 2m^2) = 2 * (2(a-8m^2)) * (2(b-2m^2)) <= 2 * da2_hi * db2_hi!
        // Even tighter: since 2(a-8m^2) + 2(b-2m^2) = 4 - 20m^2 =: S_tot,
        //   product <= max_{S in [sp_lo, sp_hi]} (4 - S - 16m^2)*(S - 4m^2)!
        i64 S_opt = 2 * Q - 6 * m2_lo;
        i64 S_use = (S_opt < sp_lo) ? sp_lo : ((S_opt > sp_hi) ? sp_hi : S_opt);
        i64 prod_hi = cdiv_q((i128)2 * (4 * Q - S_use - 16 * m2_lo) * (S_use - 4 * m2_lo));

        // Direct interval check on |M_4|^2, |M_2|^2, and |M_1|^2 + |M_3|^2!
        Iv m4r = {0, 0}, m4i = {0, 0}, m2r = {0, 0}, m2i = {0, 0};
        Iv m1r = {0, 0}, m1i = {0, 0}, m3r = {0, 0}, m3i = {0, 0};
        for (int i = 0; i < 4; ++i) {
            Iv qi = {Q - b.ph[i], Q - b.pl[i]};
            Iv pi = {b.pl[i], b.ph[i]};
            // h_i = sqrt(p*(1-p)) interval on [pl, ph]:
            i64 h1 = sqrt_lo(fdiv_q((i128)b.pl[i] * (Q - b.pl[i])));
            i64 h2 = sqrt_lo(fdiv_q((i128)b.ph[i] * (Q - b.ph[i])));
            i64 hlo = (h1 < h2) ? h1 : h2;
            i64 hhi;
            if (b.pl[i] <= (Q >> 1) && (Q >> 1) <= b.ph[i]) hhi = (Q >> 1);
            else {
                i64 u1 = sqrt_hi(cdiv_q((i128)b.pl[i] * (Q - b.pl[i])));
                i64 u2 = sqrt_hi(cdiv_q((i128)b.ph[i] * (Q - b.ph[i])));
                hhi = (u1 > u2) ? u1 : u2;
            }
            Iv hi = {hlo, hhi};
            m4r = iv_add(m4r, iv_mul(qi, cos_iv(4 * b.psl[i], 4 * b.psh[i])));
            m4i = iv_add(m4i, iv_mul(qi, sin_iv(4 * b.psl[i], 4 * b.psh[i])));
            m2r = iv_add(m2r, iv_mul(pi, cos_iv(2 * b.psl[i], 2 * b.psh[i])));
            m2i = iv_add(m2i, iv_mul(pi, sin_iv(2 * b.psl[i], 2 * b.psh[i])));
            m1r = iv_add(m1r, iv_mul(hi, cos_iv(b.psl[i], b.psh[i])));
            m1i = iv_add(m1i, iv_mul(hi, sin_iv(b.psl[i], b.psh[i])));
            m3r = iv_add(m3r, iv_mul(hi, cos_iv(3 * b.psl[i], 3 * b.psh[i])));
            m3i = iv_add(m3i, iv_mul(hi, sin_iv(3 * b.psl[i], 3 * b.psh[i])));
        }
        if (sq_iv_lo(m4r) + sq_iv_lo(m4i) > da2_sq_hi) { ++cert; continue; }
        if (sq_iv_lo(m2r) + sq_iv_lo(m2i) > db2_sq_hi) { ++cert; continue; }
        if (sq_iv_lo(m1r) + sq_iv_lo(m1i) + sq_iv_lo(m3r) + sq_iv_lo(m3i) > prod_hi) { ++cert; continue; }

        // Exact coupled linear-cancellation tests (eliminates sum(p) interval dependency!):
        //   1) |M_2| > sum(p) - 4*m^2  <=>  4*m^2 + sum_i p_i * (u.e^{2i psi_i} - 1) > 0  for any |u| <= 1!
        //   2) |M_4| > sum(1-p) - 16*m^2 <=> 16*m^2 + sum_i (1-p_i) * (v.e^{4i psi_i} - 1) > 0  for any |v| <= 1!
        //   3) Exact Schur-Horn on G_22 and G_11: sum_{j != i} p_j >= 2*m^2  and  sum_{j != i} (1 - p_j) >= 8*m^2!
        for (int i = 0; i < 4; ++i) {
            if (sp_hi - b.ph[i] < 2 * m2_lo) { bad = true; break; }
            if ((4 * Q - sp_lo) - (Q - b.pl[i]) < 8 * m2_lo) { bad = true; break; }
        }
        if (bad) { ++pruned; continue; }

        {
            // Exact coupled separable Farkas/Lagrangian combination of the 3 alpha=0 Fourier-Schur inequalities:
            //   L_2(p)  = 4m^2 + sum p_i*(u.e^{2i psi_i} - 1) <= |M_2| - 2(b - 2m^2) <= 0
            //   L_4(p)  = 16m^2 + sum (1-p_i)*(v.e^{4i psi_i} - 1) <= |M_4| - 2(a - 8m^2) <= 0
            //   L_13(p) = (-|y1|^2 - |y3|^2 - f(Sc) + Sc*f'(Sc)) + sum (-f'(Sc)*p_i + d_i*sqrt(p_i(1-p_i)))
            //           <= |M_1|^2 + |M_3|^2 - 8(a-8m^2)(b-2m^2) <= 0
            // Since f(S) = 2*(4 - S - 16m^2)*(S - 4m^2) is strictly concave (f''(S) = -4 < 0),
            // f(S) <= f(Sc) + f'(Sc)*(S - Sc) holds EXACTLY for all S!
            // Therefore for ANY weights (w4, w2, w13) >= 0, min_{p in box} (w4*L4 + w2*L2 + w13*L13) > 0 certifies infeasibility!

            // 1) L_2(p) = c2_0 + sum c2_p[i]*p_i:
            bool has_L2 = false;
            i64 c2_0 = 4 * m2_lo, c2_p[4] = {0, 0, 0, 0};
            i64 c2r = (m2r.lo + m2r.hi) >> 1, c2i = (m2i.lo + m2i.hi) >> 1;
            u128 n2 = (u128)((i128)c2r * c2r + (i128)c2i * c2i);
            i64 r2_hi = isqrt128_floor(n2);
            if ((u128)r2_hi * (u128)r2_hi < n2) ++r2_hi;
            if (r2_hi > 1000) {
                has_L2 = true;
                i64 ur = fdiv((i128)c2r * Q, r2_hi);
                i64 ui = fdiv((i128)c2i * Q, r2_hi);
                while ((i128)ur * ur + (i128)ui * ui > (i128)Q * Q) {
                    if (ur > 0) --ur; else if (ur < 0) ++ur;
                    if (ui > 0) --ui; else if (ui < 0) ++ui;
                }
                i64 lhs = c2_0;
                for (int i = 0; i < 4; ++i) {
                    c2_p[i] = min_Acos_Bsin(ur, ui, 2 * b.psl[i], 2 * b.psh[i]) - Q;
                    lhs += (c2_p[i] >= 0) ? fdiv_q((i128)b.pl[i] * c2_p[i]) : fdiv_q((i128)b.ph[i] * c2_p[i]);
                }
                if (lhs > 0) { ++cert; continue; }
            }

            // 2) L_4(p) = c4_0 + sum c4_p[i]*p_i:
            bool has_L4 = false;
            i64 c4_0 = 16 * m2_lo, c4_p[4] = {0, 0, 0, 0};
            i64 c4r = (m4r.lo + m4r.hi) >> 1, c4i = (m4i.lo + m4i.hi) >> 1;
            u128 n4 = (u128)((i128)c4r * c4r + (i128)c4i * c4i);
            i64 r4_hi = isqrt128_floor(n4);
            if ((u128)r4_hi * (u128)r4_hi < n4) ++r4_hi;
            if (r4_hi > 1000) {
                has_L4 = true;
                i64 vr = fdiv((i128)c4r * Q, r4_hi);
                i64 vi = fdiv((i128)c4i * Q, r4_hi);
                while ((i128)vr * vr + (i128)vi * vi > (i128)Q * Q) {
                    if (vr > 0) --vr; else if (vr < 0) ++vr;
                    if (vi > 0) --vi; else if (vi < 0) ++vi;
                }
                i64 lhs = 16 * m2_lo;
                for (int i = 0; i < 4; ++i) {
                    i64 coef = min_Acos_Bsin(vr, vi, 4 * b.psl[i], 4 * b.psh[i]) - Q;
                    // (1 - p_i) * coef = coef + (-coef) * p_i
                    c4_0 += coef;
                    c4_p[i] = -coef;
                    lhs += (coef >= 0) ? fdiv_q((i128)(Q - b.ph[i]) * coef) : fdiv_q((i128)(Q - b.pl[i]) * coef);
                }
                if (lhs > 0) { ++cert; continue; }
            }

            // 3) L_13(p) = c13_0 + sum (c13_p * p_i + d13_h[i] * sqrt(p_i*(1-p_i))):
            // Concave tangent of f(S) = 2*(4 - S - 16*m2_lo)*(S - 4*m2_lo) at Sc = clamp((sp_lo+sp_hi)/2, slo, shi):
            //   f'(Sc) = 2*(4 - 12*m2_lo - 2*Sc)  (EXACT in Q30!)
            //   f(Sc) - Sc*f'(Sc) = 2*Sc^2 - 16*m2_lo*(4 - 16*m2_lo) (upper-bounded by cdiv_q!)
            // Check algebra:
            //   f(S) = -2*S^2 + 2*(4 - 12*m2)*S - 8*m2*(4 - 16*m2)
            //   f(Sc) + f'(Sc)*(S - Sc) = f'(Sc)*S + (2*Sc^2 - 8*m2*(4 - 16*m2))!
            //   Check at S = Sc: (2*(4-12m2) - 4*Sc)*Sc + 2*Sc^2 - 8*m2*(4-16*m2) = -2*Sc^2 + 2*(4-12m2)*Sc - 8*m2*(4-16*m2) == f(Sc)! EXACT!
            i64 Sc = (sp_lo + sp_hi) >> 1;
            if (Sc < slo) Sc = slo;
            if (Sc > shi) Sc = shi;
            i64 fprime = 2 * (4 * Q - 12 * m2_lo - 2 * Sc); // exact slope f'(Sc) in Q30!
            // Exact upper bound on f(Sc) - Sc*f'(Sc) = 2*Sc^2 - 8*m2_lo*(4 - 16*m2_lo):
            // Wait: careful with sign of m2_lo! We need f_true(S) <= f_m2lo(S) for all S in [slo, shi]:
            //   Since 4 - S - 16*m^2 <= 4 - S - 16*m2_lo and S - 4*m^2 <= S - 4*m2_lo (both >= 0 on [slo, shi]),
            //   f_true(S) <= f_m2lo(S) = 2*(4 - S - 16*m2_lo)*(S - 4*m2_lo) <= f_m2lo(Sc) + f_m2lo'(Sc)*(S - Sc) ALWAYS!
            i64 f_const_hi = cdiv_q((i128)2 * Sc * Sc - (i128)8 * m2_lo * (4 * Q - 16 * m2_lo));

            i64 y1r = (m1r.lo + m1r.hi) >> 1, y1i = (m1i.lo + m1i.hi) >> 1;
            i64 y3r = (m3r.lo + m3r.hi) >> 1, y3i = (m3i.lo + m3i.hi) >> 1;
            i64 y13sq_hi = cdiv_q((i128)y1r*y1r + (i128)y1i*y1i + (i128)y3r*y3r + (i128)y3i*y3i);
            i64 c13_0 = -y13sq_hi - f_const_hi;
            i64 c13_p = -fprime;
            i64 d13_h[4];
            for (int i = 0; i < 4; ++i) {
                d13_h[i] = min_Acos_Bsin(2 * y1r, 2 * y1i, b.psl[i], b.psh[i])
                         + min_Acos_Bsin(2 * y3r, 2 * y3i, 3 * b.psl[i], 3 * b.psh[i]);
            }

            // Evaluate exact 1D-separable Farkas combinations (w4, w2, w13) with exact min_1d_exact_int!
            auto check_farkas = [&](i64 w4, i64 w2, i64 w13) -> bool {
                if ((w4 > 0 && !has_L4) || (w2 > 0 && !has_L2)) return false;
                i64 tot = w4 * c4_0 + w2 * c2_0 + w13 * c13_0;
                for (int i = 0; i < 4; ++i) {
                    i64 cp_i = w4 * c4_p[i] + w2 * c2_p[i] + w13 * c13_p;
                    i64 dh_i = w13 * d13_h[i];
                    i64 dummy;
                    tot += min_1d_exact_int(0, cp_i, dh_i, b.pl[i], b.ph[i], dummy);
                }
                return tot > 0;
            };

            if (check_farkas(0, 0, 1) ||
                check_farkas(1, 0, 1) ||
                check_farkas(0, 1, 1) ||
                check_farkas(2, 0, 1) ||
                check_farkas(0, 2, 1) ||
                check_farkas(1, 1, 1) ||
                check_farkas(1, 1, 0) ||
                check_farkas(4, 0, 1) ||
                check_farkas(1, 0, 2) ||
                check_farkas(0, 1, 2)) {
                ++cert;
                continue;
            }
        }

        // Branch on widest weighted dim among psi_1..3 and p_0..3
        int kind = 0, idx = 1;
        i64 best_w = -1;
        for (int i = 1; i < 4; ++i) {
            i64 w = (b.psh[i] - b.psl[i]) * 3;
            if (w > best_w) { best_w = w; kind = 0; idx = i; }
        }
        for (int i = 0; i < 4; ++i) {
            i64 w = (b.ph[i] - b.pl[i]) * 2;
            if (w > best_w) { best_w = w; kind = 1; idx = i; }
        }
        BoxA0 b1 = b, b2 = b;
        if (kind == 0) {
            i64 mid = (b.psl[idx] + b.psh[idx]) >> 1;
            b1.psh[idx] = mid; b2.psl[idx] = mid;
        } else {
            i64 mid = (b.pl[idx] + b.ph[idx]) >> 1;
            b1.ph[idx] = mid; b2.pl[idx] = mid;
        }
        stack.push_back(b1);
        stack.push_back(b2);
    }

    long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now() - t0).count();
    std::printf("[Thm 2 alpha=0 m <= %lld/%lld] %s | nodes=%lld cert=%lld pruned=%lld rem=%zu t=%lld.%03llds\n",
                (long long)m_num, (long long)m_den,
                stack.empty() ? "PROVED (ZERO-FLOAT __int128)!!" : "OPEN",
                nodes, cert, pruned, stack.size(), ms / 1000, ms % 1000);
    std::fflush(stdout);
    return stack.empty();
}

int main(int argc, char **argv) {
    init_constants();
    init_trig_table();
    std::printf("Zero-float __int128 trig table (M=%d) & algebraic constants self-verified!\n", TGRID);

    bool do_slices = false;
    bool do_thm2 = false;
    i64 t2_num = 4069, t2_den = 10000; // 0.4069 < 406951/1000000
    long long max_nodes = 25000000LL;

    if (argc == 1) {
        do_slices = true;
        do_thm2 = true;
    } else {
        for (int i = 1; i < argc; ++i) {
            if (std::strcmp(argv[i], "--slices-stdin") == 0) {
                do_slices = true;
            } else if (std::strcmp(argv[i], "--thm2") == 0 && i + 2 < argc) {
                do_thm2 = true;
                t2_num = std::atoll(argv[++i]);
                t2_den = std::atoll(argv[++i]);
            } else if (std::strcmp(argv[i], "--max-nodes") == 0 && i + 1 < argc) {
                max_nodes = std::atoll(argv[++i]);
            } else {
                std::fprintf(stderr, "Usage: %s [--slices-stdin] [--thm2 num den] [--max-nodes N]\n", argv[0]);
                return 2;
            }
        }
    }

    auto rat_lo = [](i64 n, i64 d) { return fdiv((i128)n * Q, d); };
    auto rat_hi = [](i64 n, i64 d) { return cdiv((i128)n * Q, d); };

    if (do_slices) {
        int n_slices = 0;
        if (std::scanf("%d", &n_slices) == 1 && n_slices > 0) {
            bool all_ok = true;
            for (int k = 0; k < n_slices; ++k) {
                char lbl[64];
                long long phi_ub, aln, ald, ahn, ahd, plo, phi, slo, shi, p0, R2;
                require(std::scanf("%63s %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld %lld",
                                   lbl, &phi_ub, &aln, &ald, &ahn, &ahd, &plo, &phi, &slo, &shi, &p0, &R2) == 12,
                        "bad slice input");
                SliceInt si{lbl, phi_ub, rat_lo(aln, ald), rat_hi(ahn, ahd), plo, phi, slo, shi, p0, R2};
                if (!run_slice_int128(si, max_nodes)) all_ok = false;
            }
            require(all_ok, "One or more slices failed!");
            std::printf("ALL SLICES 100%% CERTIFIED WITH ZERO FLOATING-POINT ARITHMETIC!\n");
        } else {
            require(false, "Expected slice count on stdin");
        }
    }

    if (do_thm2) {
        bool ok_t2 = run_theorem2_alpha0(t2_num, t2_den, max_nodes);
        require(ok_t2, "Theorem 2 failed");
    }
    return 0;
}
