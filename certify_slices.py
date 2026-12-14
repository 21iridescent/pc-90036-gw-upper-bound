#!/usr/bin/env python3
"""
Zero-float exact rational interval certifier for PC-90036 Theorem 1 and slice parameters.
Uses ONLY Python standard library (`fractions.Fraction`, `math.isqrt`) — ZERO floating-point arithmetic!
All intermediate outward-rounded rational bounds are snapped to dyadic rationals at 2^-44 so every
inequality is 100% rigorous (sound outward rounding) while running in ~1 second.
"""
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path

B = 44
SCALE = 1 << B
Q30 = 1 << 30


def snap_lo(q: F) -> F:
    """Exact rational <= q with denominator dividing 2^B."""
    n = (q.numerator << B) // q.denominator
    return F(n, SCALE)


def snap_hi(q: F) -> F:
    """Exact rational >= q with denominator dividing 2^B."""
    num = q.numerator << B
    den = q.denominator
    n = -((-num) // den)
    return F(n, SCALE)


def sqrt_lo(q: F) -> F:
    if q <= 0:
        return F(0)
    num = q.numerator << (2 * B)
    r = math.isqrt(num // q.denominator)
    res = F(r, SCALE)
    assert res * res <= q
    return res


def sqrt_hi(q: F) -> F:
    if q <= 0:
        return F(0)
    num = q.numerator << (2 * B)
    den = q.denominator
    c = (num + den - 1) // den
    r = math.isqrt(c)
    if r * r < c:
        r += 1
    res = F(r, SCALE)
    assert res * res >= q
    return res


def sin_lo(x: F) -> F:
    assert 0 <= x <= 1
    x2 = x * x
    return snap_lo(x * (1 - x2 * (F(1, 6) - x2 * (F(1, 120) - x2 * F(1, 5040)))))


def sin_hi(x: F) -> F:
    assert 0 <= x <= 1
    x2 = x * x
    return snap_hi(x * (1 - x2 * (F(1, 6) - x2 * F(1, 120))))


def cos_lo(x: F) -> F:
    assert 0 <= x <= 1
    x2 = x * x
    return snap_lo(1 - x2 * (F(1, 2) - x2 * (F(1, 24) - x2 * F(1, 720))))


def cos_hi(x: F) -> F:
    assert 0 <= x <= 1
    x2 = x * x
    return snap_hi(1 - x2 * (F(1, 2) - x2 * F(1, 24)))


SQRT3_LO = sqrt_lo(F(3))
SQRT3_HI = sqrt_hi(F(3))


def u0_lo(alpha: F) -> F:
    sa_lo, sa_hi = sin_lo(alpha), sin_hi(alpha)
    ca_lo, ca_hi = cos_lo(alpha), cos_hi(alpha)
    rad = F(2) - 4 * sa_hi * sa_hi
    num_lo = SQRT3_LO * sa_lo * ca_lo + sqrt_lo(rad)
    den_hi = F(1) + ca_hi * ca_hi
    return snap_lo(num_lo / den_hi)


def thm1_m2_hi(alpha: F) -> F:
    u = u0_lo(alpha)
    u2 = u * u
    return snap_hi((1 - u2) / (3 - u2))


# 16 exact rational Pythagorean unit directions (ct, st) with ct^2 + st^2 == 1
PYTH_DIRS = [
    (F(1), F(0)), (F(-1), F(0)), (F(0), F(1)), (F(0), F(-1)),
    (F(3, 5), F(4, 5)), (F(3, 5), F(-4, 5)), (F(-3, 5), F(4, 5)), (F(-3, 5), F(-4, 5)),
    (F(4, 5), F(3, 5)), (F(4, 5), F(-3, 5)), (F(-4, 5), F(3, 5)), (F(-4, 5), F(-3, 5)),
    (F(12, 13), F(5, 13)), (F(12, 13), F(-5, 13)), (F(5, 13), F(12, 13)), (F(5, 13), F(-12, 13)),
]
for _ct, _st in PYTH_DIRS:
    assert _ct * _ct + _st * _st == 1


def iv_sq(a):
    if a[0] <= 0 <= a[1]:
        return (F(0), snap_hi(max(a[0] * a[0], a[1] * a[1])))
    p0, p1 = a[0] * a[0], a[1] * a[1]
    return (snap_lo(min(p0, p1)), snap_hi(max(p0, p1)))


def certify_subcell(m2: F, a_lo: F, a_hi: F, b_lo: F, b_hi: F, lam: F, mu: F, k_ball: F, p0: F):
    c_iv = (cos_lo(a_hi), cos_hi(a_lo))
    sa_iv = (sin_lo(a_lo), sin_hi(a_hi))
    sa2_iv = (snap_lo(sa_iv[0] * sa_iv[0]), snap_hi(sa_iv[1] * sa_iv[1]))
    s_iv = (snap_lo(SQRT3_LO * sa_iv[0]), snap_hi(SQRT3_HI * sa_iv[1]))
    a_iv = (F(2) - b_hi, F(2) - b_lo)

    u_lo = u0_lo(a_lo)
    p02_hi = snap_hi(1 - u_lo * u_lo)
    if a_iv[1] * p02_hi < 4 * m2:
        return None

    p_10_hi = c_iv[1] - s_iv[0]
    x_lo_crude = snap_lo(4 * m2 / (p_10_hi * p_10_hi) - a_iv[1] / 2)
    s2_hi = snap_hi(s_iv[1] * s_iv[1])
    s2_lo = snap_lo(s_iv[0] * s_iv[0])
    rhs_01 = (1 + s2_hi) * (a_iv[1] / 2) - 4 * m2
    x_hi_crude = snap_hi(rhs_01 / (1 - s2_hi) if rhs_01 >= 0 else rhs_01 / (1 - s2_lo))
    if x_lo_crude > x_hi_crude:
        return None
    X_BND = max(abs(x_lo_crude), abs(x_hi_crude))
    Y_BND = a_iv[1] / 2

    for _pass in range(2):
        hps = []
        for ct, st in PYTH_DIRS:
            if ct >= 0:
                p_iv = (snap_lo(c_iv[0] * ct - s_iv[1]), snap_hi(c_iv[1] * ct - s_iv[0]))
            else:
                p_iv = (snap_lo(c_iv[1] * ct - s_iv[1]), snap_hi(c_iv[0] * ct - s_iv[0]))
            p2_iv = iv_sq(p_iv)
            st2 = st * st
            A_iv = (st2 - p2_iv[1], st2 - p2_iv[0])
            b1, b2 = -2 * st * p_iv[0], -2 * st * p_iv[1]
            B_iv = (min(b1, b2), max(b1, b2))
            A0 = snap_lo((A_iv[0] + A_iv[1]) / 2)
            B0 = snap_lo((B_iv[0] + B_iv[1]) / 2)
            dA = max(abs(A_iv[0] - A0), abs(A_iv[1] - A0))
            dB = max(abs(B_iv[0] - B0), abs(B_iv[1] - B0))
            C_hi = snap_hi((p2_iv[1] + st2) * (a_iv[1] / 2) - 4 * m2 + dA * X_BND + dB * Y_BND)
            hps.append((A0, B0, C_hi))
        hps.append((F(1), F(0), x_hi_crude))
        hps.append((F(-1), F(0), -x_lo_crude))
        hps.append((F(0), F(1), a_iv[1] / 2))
        hps.append((F(0), F(-1), a_iv[1] / 2))

        verts = []
        nh = len(hps)
        for i in range(nh):
            a1, b1, c1 = hps[i]
            for j in range(i + 1, nh):
                a2, b2, c2 = hps[j]
                det = a1 * b2 - a2 * b1
                if det == 0:
                    continue
                vx = (c1 * b2 - c2 * b1) / det
                vy = (a1 * c2 - a2 * c1) / det
                ok = True
                for aa, bb, cc in hps:
                    if aa * vx + bb * vy > cc:
                        ok = False
                        break
                if ok:
                    verts.append((vx, vy))
        if not verts:
            return None
        X_BND = snap_hi(max(abs(vx) for vx, _ in verts))
        Y_BND = snap_hi(max(abs(vy) for _, vy in verts))

    max_r2 = snap_hi(max(vx * vx + vy * vy for vx, vy in verts))
    r11_hi = sqrt_hi(max_r2)
    x_hi = snap_hi(max(vx for vx, _ in verts))
    y_max = Y_BND

    g11_f2_hi = snap_hi((a_iv[1] * a_iv[1]) / 2 + 2 * max_r2)
    db_hi = max(F(0), b_hi - 2 * m2)
    g22_f2_hi = snap_hi((b_hi * b_hi + db_hi * db_hi) / 2)

    G00_max = a_iv[1] / 2 + x_hi
    avg_a_term = (2 + 5 * sa2_iv[1]) * (a_iv[1] / 2) + (5 * sa2_iv[1] * x_hi if x_hi >= 0 else 5 * sa2_iv[0] * x_hi)
    avg_a_hi = snap_hi(avg_a_term / 8 - m2)
    avg_b_hi = snap_hi(b_hi / 2 - m2)
    prod_hi = max(F(0), avg_a_hi) * max(F(0), avg_b_hi)
    norm_rad = snap_hi(c_iv[1] * c_iv[1] * G00_max * G00_max + y_max * y_max)
    freq2_hi = snap_hi((s_iv[1] / 8) * sqrt_hi(norm_rad) * db_hi)
    lhs_hi = snap_hi(max(F(0), prod_hi + freq2_hi))

    cms_lo = c_iv[0] - s_iv[1]
    assert cms_lo > 0
    A1_lo = snap_lo(cms_lo * cms_lo + s2_lo)
    A1_hi = snap_hi((c_iv[1] - s_iv[0]) ** 2 + s2_hi)
    dA1_sq_hi = snap_hi(max((A1_lo - 1) ** 2, (A1_hi - 1) ** 2))
    lam_Q_lo = snap_lo(((A1_lo + 1) - sqrt_hi(dA1_sq_hi + 4 * s2_hi)) / 2)
    assert lam_Q_lo > 0
    c_f2_hi = snap_hi(16 * lhs_hi / lam_Q_lo)
    c_frob_hi = sqrt_hi(c_f2_hi)

    phi_ub = snap_hi(g11_f2_hi + lam * lam * g22_f2_hi + 2 * lam * c_f2_hi + mu * b_hi)

    gamma = (1 + (k_ball - 1) * p0) / 2
    fk2_hi = snap_hi((g11_f2_hi + k_ball * k_ball * g22_f2_hi + 2 * k_ball * c_f2_hi)
                     - 2 * gamma * (2 + (k_ball - 1) * b_lo) + 4 * gamma * gamma)
    R2_hi = snap_hi((F(4) / ((k_ball - 1) ** 2)) * max(F(0), fk2_hi))

    # Exact Weyl / Schur-Horn bounds on every detector's p_i across k in {3, 7/2, 4, 9/2, 5}:
    p_lo_cell = F(0)
    p_hi_cell = F(1)
    for kw in (F(3), F(7, 2), F(4), F(9, 2), F(5)):
        sk = sqrt_hi(kw)
        lmin = snap_lo(min(a_iv[0] / 2 - r11_hi, kw * m2) - sk * c_frob_hi)
        lmax = snap_hi(max(a_iv[1] / 2 + r11_hi, kw * (b_hi - m2)) + sk * c_frob_hi)
        lo_k = snap_lo((2 * lmin - 1) / (kw - 1))
        hi_k = snap_hi((2 * lmax - 1) / (kw - 1))
        if lo_k > p_lo_cell:
            p_lo_cell = lo_k
        if hi_k < p_hi_cell:
            p_hi_cell = hi_k

    # Also intersect with ball bound p0 +- sqrt(R2_hi):
    rad = sqrt_hi(R2_hi)
    p_lo_cell = max(p_lo_cell, p0 - rad)
    p_hi_cell = min(p_hi_cell, p0 + rad)
    if p_lo_cell > p_hi_cell:
        return None

    return phi_ub, R2_hi, p_lo_cell, p_hi_cell, b_lo, b_hi


def certify_slice(m: F, a_lo: F, a_hi: F, lam: F, mu: F, k_ball: F, p0: F, n_a=10, n_b=32):
    m2 = m * m
    u_lo = u0_lo(a_lo)
    b_min_g = 2 * m2
    b_max_g = snap_hi(F(2) - 4 * m2 / (1 - u_lo * u_lo))
    if b_max_g < b_min_g:
        return None
    max_phi = F(-1)
    max_R2 = F(0)
    min_p = F(1)
    max_p = F(0)
    feas_b_lo = F(10)
    feas_b_hi = F(-1)
    for ia in range(n_a):
        al = a_lo + (a_hi - a_lo) * ia / n_a
        ah = a_lo + (a_hi - a_lo) * (ia + 1) / n_a
        for ib in range(n_b):
            bl = b_min_g + (b_max_g - b_min_g) * ib / n_b
            bh = b_min_g + (b_max_g - b_min_g) * (ib + 1) / n_b
            res = certify_subcell(m2, al, ah, bl, bh, lam, mu, k_ball, p0)
            if res is None:
                continue
            phi_u, r2_u, plo_c, phi_c, rbl, rbh = res
            if phi_u > max_phi: max_phi = phi_u
            if r2_u > max_R2: max_R2 = r2_u
            if plo_c < min_p: min_p = plo_c
            if phi_c > max_p: max_p = phi_c
            if rbl < feas_b_lo: feas_b_lo = rbl
            if rbh > feas_b_hi: feas_b_hi = rbh
    if max_phi < 0:
        return None
    return {
        "a_lo": a_lo, "a_hi": a_hi,
        "k_ball": k_ball, "p0": p0,
        "phi_ub": max_phi, "R2_ub": max_R2,
        "p_lo": min_p, "p_hi": max_p,
        "s_lo": 2 * feas_b_lo, "s_hi": 2 * feas_b_hi,
    }


def main():
    t0 = time.time()
    print("=== ZERO-FLOAT EXACT RATIONAL CERTIFICATION (OUTWARD-ROUNDED) ===")
    a_877 = F(832, 10000)
    m2_877_hi = thm1_m2_hi(a_877)
    t_877 = F(406951, 1000000)
    assert m2_877_hi < t_877 * t_877
    print(f"[PASS] Thm 1 (#877): alpha >= {a_877} rad ({float(a_877)*180/math.pi:.4f} deg) => m^2 <= {float(m2_877_hi):.9f} < {float(t_877**2):.9f}")

    lam = F(3, 2); mu = F(7, 20)
    # Certified Theorem 3 bound m_* <= 87/200 = 0.435 across 3 continuous alpha-slices
    # All ball centers p0 are exact dyadic rationals so p0 * 2^30 is an exact integer (zero rounding).
    configs = [
        ("87/200 (0.435)", F(87, 200), F(270, 10000), [
            (F(0), F(100, 10000), F(7, 2), F(31, 128)),
            (F(100, 10000), F(190, 10000), F(4), F(7, 32)),
            (F(190, 10000), F(270, 10000), F(9, 2), F(13, 64)),
        ]),
    ]
    out = {}
    for name, m_tar, a_cut, slices in configs:
        m2_hi = thm1_m2_hi(a_cut)
        assert m2_hi < m_tar * m_tar
        print(f"\n[PASS] Thm 1 ({name}): alpha >= {a_cut} rad ({float(a_cut)*180/math.pi:.4f} deg) => m^2 <= {float(m2_hi):.9f} < {float(m_tar**2):.9f}")
        s_list = []
        for al, ah, kb, p0 in slices:
            assert (p0 * Q30).denominator == 1, f"p0={p0} must be exact dyadic at 2^-30"
            r = certify_slice(m_tar, al, ah, lam, mu, kb, p0, n_a=12, n_b=32)
            print(f"  [{float(al)*180/math.pi:.3f}, {float(ah)*180/math.pi:.3f}] deg (k={float(kb)}, p0={r['p0']}): "
                  f"UB={float(r['phi_ub']):.6f}, R2={float(r['R2_ub']):.6f}, "
                  f"p in [{float(r['p_lo']):.4f},{float(r['p_hi']):.4f}], sum_p in [{float(r['s_lo']):.4f},{float(r['s_hi']):.4f}]")
            # Store exact integer-scaled Q30 outward-rounded constants for __int128 verifier!
            s_list.append({
                "a_lo_num": r["a_lo"].numerator, "a_lo_den": r["a_lo"].denominator,
                "a_hi_num": r["a_hi"].numerator, "a_hi_den": r["a_hi"].denominator,
                "p0_q30": int(r["p0"] * Q30),
                "phi_ub_q30": -((-r["phi_ub"].numerator * Q30) // r["phi_ub"].denominator),
                "R2_ub_q30":  -((-r["R2_ub"].numerator * Q30) // r["R2_ub"].denominator),
                "p_lo_q30":   (r["p_lo"].numerator * Q30) // r["p_lo"].denominator,
                "p_hi_q30":   -((-r["p_hi"].numerator * Q30) // r["p_hi"].denominator),
                "s_lo_q30":   (r["s_lo"].numerator * Q30) // r["s_lo"].denominator,
                "s_hi_q30":   -((-r["s_hi"].numerator * Q30) // r["s_hi"].denominator),
            })
        out[name] = s_list
    out_path = Path(__file__).resolve().parent / "slices_certified.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {out_path.name} in {time.time() - t0:.2f}s (ZERO floating-point operations in proof!)")


if __name__ == "__main__":
    main()
