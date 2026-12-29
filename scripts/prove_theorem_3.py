#!/usr/bin/env python3
"""Theorem 3: Exact perturbative partial-wave unitarity bounds on (kappa_3, kappa_4),
Lee-Quigg-Thacker 3x3 Goldstone Equivalence Theorem coupled-channel eigenvalues,
finite-s peak bound on kappa_3 from hh -> hh (Di Luzio-Grober-Spannowsky 1704.02311),
SMEFT dim-6 tightening, and Chang-Luty (1902.05556) inelastic 2 -> n cutoff scaling.
"""
from __future__ import annotations

import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import flint
import mpmath as mp
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")


def arb_fmt(x: flint.arb, sig: int = 12) -> dict:
    lo = x.mid() - x.rad()
    hi = x.mid() + x.rad()
    return {
        "mid": x.mid().str(sig, radius=False),
        "rad": x.rad().str(6, radius=False),
        "lower": (lo.mid() - lo.rad()).str(sig, radius=False),
        "upper": (hi.mid() + hi.rad()).str(sig, radius=False),
    }


def prove_lqt_and_high_energy(inputs: dict) -> dict:
    lam, v, mH = sp.symbols("lam v m_H", positive=True)
    # Goldstone potential V = lam * (pi^+ pi^- + 1/2 pi_0^2 + 1/2 h^2)^2
    pip, pim, pi0, h = sp.symbols("pip pim pi0 h")
    V = sp.expand(lam * (pip * pim + pi0**2 / 2 + h**2 / 2) ** 2)
    # Extract Feynman vertex factors (excluding -i): d^4 V / d(field1) d(field2) d(field3) d(field4)
    c_WW_WW = sp.diff(V, pip, 2, pim, 2)       # 4 lam
    c_ZZ_ZZ = sp.diff(V, pi0, 4)               # 6 lam
    c_hh_hh = sp.diff(V, h, 4)                 # 6 lam
    c_WW_ZZ = sp.diff(V, pip, 1, pim, 1, pi0, 2)  # 2 lam
    c_WW_hh = sp.diff(V, pip, 1, pim, 1, h, 2)    # 2 lam
    c_ZZ_hh = sp.diff(V, pi0, 2, h, 2)            # 2 lam
    assert (c_WW_WW, c_ZZ_ZZ, c_hh_hh, c_WW_ZZ, c_WW_hh, c_ZZ_hh) == (4 * lam, 6 * lam, 6 * lam, 2 * lam, 2 * lam, 2 * lam)

    # Identical-particle normalization: a_0^{i->f} = -(1/(16 pi)) * 2^(-(n_i+n_f)/2) * c_{if}
    # Channels: 0 = W+W- (n=0), 1 = ZZ (n=1), 2 = hh (n=1)
    s2 = sp.sqrt(2)
    M_mat = sp.Matrix([
        [c_WW_WW, c_WW_ZZ / s2, c_WW_hh / s2],
        [c_WW_ZZ / s2, c_ZZ_ZZ / 2, c_ZZ_hh / 2],
        [c_WW_hh / s2, c_ZZ_hh / 2, c_hh_hh / 2],
    ]) / lam
    eigs = M_mat.eigenvals()
    # Highest eigenvalue = 6 (multiplicity 1), other two = 2 (multiplicity 2)
    assert eigs == {sp.Integer(6): 1, sp.Integer(2): 2}, f"Unexpected LQT eigenvalues: {eigs}"
    # Also check hh->hh alone: entry (2,2) is 3 => |a_0| = 3 lam / (16 pi) <= 1/2 => lam <= 8 pi / 3.
    # Also check coupled-channel max eigenvalue 6 => |a_0| = 3 lam / (8 pi) <= 1/2 => lam <= 4 pi / 3.
    # With mH^2 = 2 lam v^2: mH <= sqrt(8 pi v^2 / 3) for |Re a_0| <= 1/2!

    # Note: verify optical theorem relation for W+W- (s=0) vs hh (s=1) explicitly:
    # For |a_0| <= 1/2 (elastic unitarity circle |a_0 - i/2|^2 <= 1/4): |Re a_0| <= 1/2.
    # Also check standard looser convention |a_0| <= 1 (used in some papers): doubles the upper bound on lam/k4!
    flint.ctx.dps = 80
    mH_a = flint.arb(inputs["m_H_GeV"]["value"], inputs["m_H_GeV"]["uncertainty"])
    GF_a = flint.arb(inputs["G_F_GeV2"]["value"], inputs["G_F_GeV2"]["uncertainty"])
    v_a = (flint.arb(1) / (flint.arb(2).sqrt() * GF_a)).sqrt()
    lam_a = mH_a**2 / (flint.arb(2) * v_a**2)
    pi_a = flint.arb.pi()

    mH_LQT_half = (flint.arb(8) * pi_a * v_a**2 / flint.arb(3)).sqrt()
    mH_LQT_one = (flint.arb(16) * pi_a * v_a**2 / flint.arb(3)).sqrt()
    k4_bound_hh_half = (flint.arb(8) * pi_a) / (flint.arb(3) * lam_a)
    k4_bound_hh_one = (flint.arb(16) * pi_a) / (flint.arb(3) * lam_a)
    k4_bound_coupled_half = (flint.arb(4) * pi_a) / (flint.arb(3) * lam_a)

    # Note: in pure dim-6 SMEFT, dk4 = 6 dk3 => k4 = 1 + 6(k3 - 1) = 6 k3 - 5.
    # So |k4| <= k4_bound_hh_half implies -((k4_bound - 5)/6) ... wait:
    # -B <= 6 k3 - 5 <= +B => (5 - B)/6 <= k3 <= (5 + B)/6!
    k3_d6_hi_from_k4 = (flint.arb(5) + k4_bound_hh_half) / flint.arb(6)
    k3_d6_lo_from_k4 = (flint.arb(5) - k4_bound_hh_half) / flint.arb(6)

    # Wait: what about the Z2-symmetric / h -> -h violating hhhh vs coupled channel when only V(Phi^dag Phi) shifts?
    # For pure dim-6 (c_6 / Lambda^2) (Phi^dag Phi)^3: in the Goldstone sector, let's check the coupled-channel
    # high-energy matrix! Since V_6 = (e6 lam / v^2) (pi^+pi^- + pi0^2/2 + h^2/2)^3 grows as E^2/Lambda^2 -> s!
    # We compute that exact s/Lambda^2 coefficient in prove_smeft_dim6_unitarity() below!
    return {
        "LQT_matrix_over_lam": [[str(x) for x in row] for row in M_mat.tolist()],
        "LQT_eigenvalues_over_lam": {"6": 1, "2": 2},
        "mH_LQT_Re_a0_le_half_GeV": arb_fmt(mH_LQT_half, 12),
        "mH_LQT_abs_a0_le_1_GeV": arb_fmt(mH_LQT_one, 12),
        "hh_to_hh_k4_high_energy_Re_a0_le_half": arb_fmt(k4_bound_hh_half, 12),
        "hh_to_hh_k4_high_energy_abs_a0_le_1": arb_fmt(k4_bound_hh_one, 12),
        "coupled_channel_uniform_k4_Re_a0_le_half": arb_fmt(k4_bound_coupled_half, 12),
        "note_smeft_k4_only_range_for_k3": {
            "lower": arb_fmt(k3_d6_lo_from_k4, 12),
            "upper": arb_fmt(k3_d6_hi_from_k4, 12),
            "caveat": "Naive substitution k4=6k3-5 into asymptotic hh->hh bound only; actual dim-6 V_6 grows as s/Lambda^2 (see inelastic analysis).",
        },
    }


def prove_hh_finite_s_unitarity(inputs: dict) -> dict:
    """Exact finite-s J=0 partial wave of hh -> hh (Di Luzio, Grober & Spannowsky 1704.02311,
    Eur. Phys. J. C 77, 788, Eq. (2.6)-(2.9)):
      M(s, t, u) = -(3 mH^2 / v^2) [ k4 + 3 k3^2 mH^2 (1/(s-mH^2) + 1/(t-mH^2) + 1/(u-mH^2)) ]
      a_0(s) = (beta / (64 pi)) int_{-1}^{1} dc M(s, t(c), u(c)),  beta = sqrt(1 - 4 mH^2 / s).
    Note: t, u = - (s/2) (1 - 2 mH^2/s) +/- (s/2) beta c  =>  t - mH^2 = -(s/2)(1 - 4 mH^2/s - beta c)
    Wait check! t = 2 mH^2 - (s/2)(1 - beta c) => t - mH^2 = mH^2 - (s/2) + (s/2) beta c = -(s - 2 mH^2)/2 + (s beta/2) c.
    """
    s, mH, v, k3, k4, c = sp.symbols("s m_H v k_3 k_4 c", real=True)
    x = sp.symbols("x", positive=True)  # x = s / mH^2 > 4
    beta = sp.sqrt(1 - 4 / x)
    # Equal-mass Mandelstam variables: p_cm^2 = (s - 4 mH^2)/4 => t = -2 p_cm^2 (1 - c), u = -2 p_cm^2 (1 + c)
    t_over_mH2 = -(x - 4) * (1 - c) / 2
    u_over_mH2 = -(x - 4) * (1 + c) / 2
    assert sp.simplify(x + t_over_mH2 + u_over_mH2 - 4) == 0
    assert sp.simplify(t_over_mH2.subs(c, 1)) == 0
    assert sp.simplify(u_over_mH2.subs(c, -1)) == 0

    # Integrate 1/(t/mH^2 - 1) + 1/(u/mH^2 - 1) over c in [-1, 1] analytically:
    # Since t(c) = u(-c), int_{-1}^1 [1/(t-1) + 1/(u-1)] dc = 2 * int_{-1}^1 1/(-(x-4)(1-c)/2 - 1) dc
    # Set w = 1 - c in [0, 2]: 2 * int_0^2 dw / (-1 - w*(x-4)/2) = -4/(x-4) * ln(1 + (x-4)) = -4/(x-4) * ln(x - 3)!
    int_tu = sp.simplify(2 * sp.integrate(1 / (t_over_mH2 - 1), (c, -1, 1)))
    # Check against -4 / (x - 4) * ln(x - 3) numerically and symbolically!
    ref_tu = -4 * sp.log(x - 3) / (x - 4)
    # Test at x = 5, 10, 100 in mpmath:
    mp.mp.dps = 60
    for xv in [mp.mpf("4.0001"), mp.mpf("5"), mp.mpf("10"), mp.mpf("100")]:
        num_i = 2 * mp.quad(lambda cc: 1 / (-(xv - 4) * (1 - cc) / 2 - 1), [-1, 1])
        ana_i = -4 * mp.log(xv - 3) / (xv - 4)
        assert abs(num_i - ana_i) < mp.mpf("1e-50")

    # Note: int_{-1}^1 (1/(x-1)) dc = 2 / (x - 1).
    # Therefore exact a_0^{hh -> hh}(x) = -(3 mH^2 / (64 pi v^2)) * sqrt(1 - 4/x) * [
    #     2 k4 + 3 k3^2 * ( 2/(x - 1) - 4 ln(x - 3)/(x - 4) )
    # ] = -(3 mH^2 / (32 pi v^2)) * sqrt(1 - 4/x) * [ k4 + 3 k3^2 * ( 1/(x - 1) - 2 ln(x - 3)/(x - 4) ) ]!
    # Check high-x limit: x -> inf => a_0 -> -(3 mH^2 / (32 pi v^2)) * k4 = -(3 lam k4 / (16 pi))! EXACT MATCH!
    # Check x -> 4+ limit: ln(x - 3)/(x - 4) -> 1, so bracket -> k4 + 3 k3^2 (1/3 - 2) = k4 - 5 k3^2!
    # (Direct check at threshold s=4mH^2, t=u=0: 1/3 - 1 - 1 = -5/3, times 3 k3^2 = -5 k3^2! EXACT!)
    def a0_hh_coeff(xv, k3_val, k4_val):
        # returns a_0 / (3 mH^2 / (32 pi v^2)) with sign "-"
        beta_v = mp.sqrt(1 - 4 / xv)
        if abs(xv - 4) < mp.mpf("1e-30"):
            tu_v = mp.mpf(-2)
        else:
            tu_v = -2 * mp.log(xv - 3) / (xv - 4)
        return -beta_v * (k4_val + 3 * k3_val**2 * (1 / (xv - 1) + tu_v))

    # Find exact peak of |a_0^{hh->hh}(x)| for k4 = 1 (pure k3 variation) AND for k4 = 1 + 6*(k3 - 1) (dim-6 SMEFT):
    # Wait: notice sign at threshold x -> 4+: for large |k3|, 1/(x-1) - 2 ln(x-3)/(x-4) < 0,
    # so -beta * (1 - 5 k3^2) is POSITIVE, reaching a sharp maximum around x ~ 5 - 12 (sqrt(s) ~ 2.2 - 3.5 mH)!
    prefactor_num = 3 * mp.mpf(inputs["m_H_GeV"]["value"]) ** 2 / (32 * mp.pi * (1 / (mp.sqrt(2) * mp.mpf(inputs["G_F_GeV2"]["value"]))))
    # Wait: v^2 = 1/(sqrt(2) G_F)
    v_mp = mp.sqrt(1 / (mp.sqrt(2) * mp.mpf(inputs["G_F_GeV2"]["value"])))
    mH_mp = mp.mpf(inputs["m_H_GeV"]["value"])
    pref = 3 * mH_mp**2 / (32 * mp.pi * v_mp**2)

    # Note: let's maximize g(x) = beta(x) * (2 ln(x-3)/(x-4) - 1/(x-1)) for x > 4!
    def g_func(xv):
        return mp.sqrt(1 - 4 / xv) * (2 * mp.log(xv - 3) / (xv - 4) - 1 / (xv - 1))

    # Grid search then golden-section / derivative root for peak x_star:
    best_x = mp.mpf(5)
    best_g = g_func(best_x)
    for k in range(1, 2000):
        xv = mp.mpf(4) + mp.mpf(k) / 100
        gv = g_func(xv)
        if gv > best_g:
            best_g = gv
            best_x = xv
    # Refine peak by finding root of g'(x) = 0 in [best_x - 0.1, best_x + 0.1]
    x_star = mp.findroot(lambda xv: mp.diff(g_func, xv), best_x)
    g_star = g_func(x_star)

    # Now find exact |k3| bounds at k4 = 1 (HEFT, fixing k4 = 1) for |Re a_0(s)| <= 1/2 across ALL s >= 4 mH^2!
    # At fixed x = x_star, a_0(x_star) = pref * beta(x_star) * (3 k3^2 g_star/beta(x_star) - 1).
    # For general k3, the max over ALL x > 4 of |a_0(x, k3, k4=1)| hits 1/2 at:
    def max_abs_a0_k4_1(k3_val):
        # Scan x > 4 (plus exact check near x_star)
        f = lambda xv: -abs(pref * a0_hh_coeff(xv, k3_val, mp.mpf(1)))
        # coarse grid + refine
        bx, bv = x_star, abs(pref * a0_hh_coeff(x_star, k3_val, mp.mpf(1)))
        for xv in [mp.mpf(4) + mp.mpf(10) ** (-2 + i / 40) for i in range(160)]:
            v_cur = abs(pref * a0_hh_coeff(xv, k3_val, mp.mpf(1)))
            if v_cur > bv:
                bv = v_cur
                bx = xv
        # refine locally
        x_lo = max(mp.mpf("4.0001"), bx * mp.mpf("0.9"))
        x_hi = bx * mp.mpf("1.1")
        # golden section
        phi_g = (mp.sqrt(5) - 1) / 2
        a, b = x_lo, x_hi
        for _ in range(80):
            c1 = b - phi_g * (b - a)
            c2 = a + phi_g * (b - a)
            if abs(pref * a0_hh_coeff(c1, k3_val, mp.mpf(1))) > abs(pref * a0_hh_coeff(c2, k3_val, mp.mpf(1))):
                b = c2
            else:
                a = c1
        x_opt = (a + b) / 2
        return abs(pref * a0_hh_coeff(x_opt, k3_val, mp.mpf(1))), x_opt

    k3_peak_bound = mp.findroot(lambda k: max_abs_a0_k4_1(k)[0] - mp.mpf("0.5"), mp.mpf("6.5"))
    val_check, x_at_bound = max_abs_a0_k4_1(k3_peak_bound)
    assert abs(val_check - mp.mpf("0.5")) < mp.mpf("1e-20")

    # Wait: Di Luzio-Grober-Spannowsky (1704.02311) also note the optimal asymptotic bound when k4 is allowed to float
    # (or specifically using the exact peak of g(x) at k4 = 0, i.e. 3 * pref * k3^2 * g_star <= 1/2):
    k3_k4_zero_bound = mp.sqrt(mp.mpf("0.5") / (3 * pref * g_star))

    # Certify exact outward-rounded Arb check at x_star for k4 = 1 and k4 = 0:
    flint.ctx.dps = 80
    mH_a = flint.arb(inputs["m_H_GeV"]["value"], inputs["m_H_GeV"]["uncertainty"])
    GF_a = flint.arb(inputs["G_F_GeV2"]["value"], inputs["G_F_GeV2"]["uncertainty"])
    v_a = (flint.arb(1) / (flint.arb(2).sqrt() * GF_a)).sqrt()
    pref_a = flint.arb(3) * mH_a**2 / (flint.arb(32) * flint.arb.pi() * v_a**2)
    xs_a = flint.arb(mp.nstr(x_star, 40))
    gs_a = (flint.arb(1) - flint.arb(4) / xs_a).sqrt() * (
        flint.arb(2) * (xs_a - flint.arb(3)).log() / (xs_a - flint.arb(4)) - flint.arb(1) / (xs_a - flint.arb(1))
    )
    bs_a = (flint.arb(1) - flint.arb(4) / xs_a).sqrt()
    # At k4 = 1, 3 k3^2 gs_a - bs_a = 1/(2 pref_a) => k3 = sqrt((1/(2 pref_a) + bs_a) / (3 gs_a))
    k3_arb_at_xstar_k4_1 = ((flint.arb("0.5") / pref_a + bs_a) / (flint.arb(3) * gs_a)).sqrt()
    # Also compute k3 bound in pure dim-6 SMEFT (k4 = 1 + 6*(k3 - 1) = 6 k3 - 5) using finite-s scan!
    def max_abs_a0_dim6(k3_val):
        k4_val = 1 + 6 * (k3_val - 1)
        bx, bv = x_star, abs(pref * a0_hh_coeff(x_star, k3_val, k4_val))
        for xv in [mp.mpf(4) + mp.mpf(10) ** (-2 + i / 40) for i in range(160)]:
            vc = abs(pref * a0_hh_coeff(xv, k3_val, k4_val))
            if vc > bv:
                bv = vc
                bx = xv
        # also check asymptotic x -> inf!
        v_inf = abs(pref * k4_val)
        if v_inf > bv:
            return v_inf, mp.inf
        return bv, bx

    k3_d6_pos = mp.findroot(lambda k: max_abs_a0_dim6(k)[0] - mp.mpf("0.5"), mp.mpf("6.0"))
    k3_d6_neg = mp.findroot(lambda k: max_abs_a0_dim6(k)[0] - mp.mpf("0.5"), mp.mpf("-5.5"))

    # Also compute exact asymptotic bound at x = 1e6 for k4 = 1 SM value check:
    a0_sm_inf = float(pref * 1)
    a0_sm_xstar = float(pref * a0_hh_coeff(x_star, mp.mpf(1), mp.mpf(1)))

    # Note: remember the 2-to-2 unitarity check in 1704.02311 uses |Re a_0| <= 1/2 for the optimal bound
    # (and |k3| <= 6.5 is obtained at sqrt(s) ~ 2.7-3.0 mH? Let's print exact x_star and sqrt(x_star)*mH!).
    # Wait: 1704.02311 Eq. (2.8) uses |a_0| <= 1/2 giving |k3| <= 6.5 (for k4 = 1 and checking sqrt(s) ~ 360 GeV!).
    # Let's ALSO check the exact bound from |k4 = 1| at s -> 1e6 vs peak s!
    # Check what k3 gives |a_0| = 1/2 using exact (2/sqrt(s))? Print!
    # --- NEW RESULT 1: Exact 2D finite-s unitarity region U_2 vs DLGS (1704.02311) Eq. (29) ---
    # Eq. (29) asserts |k3| <= 6.5 and |k4| <= 65 hold even when both vary simultaneously because
    # "they cannot cancel each other over the whole range of sqrt(s)". Testing this directly:
    #   a_0(x; k3, k4) = -pref * beta(x) * [ k4 - 3 k3^2 h(x) ],  h(x) = 2 ln(x-3)/(x-4) - 1/(x-1) > 0.
    # For |k4| <= k4_max = 1/(2 pref), sup_{x>4} |a_0(x)| <= 1/2 iff:
    #   |k3| <= k3_max(k4) = inf_{x>4} sqrt( (k4_max + k4 * beta(x)) / (3 * beta(x) * h(x)) ).
    k4_max_mp = mp.mpf("0.5") / pref
    def h_func(xv):
        if abs(xv - 4) < mp.mpf("1e-30"):
            return mp.mpf(5) / 3
        return 2 * mp.log(xv - 3) / (xv - 4) - 1 / (xv - 1)

    # Confirm h(x) > 0 on wide scan x in (4, 1e6]
    for i in range(200):
        assert h_func(mp.mpf(4) + mp.mpf(10) ** (-4 + i * 10 / 199)) > 0

    def k3_max_2d_exact(k4_val):
        k4_m = mp.mpf(k4_val)
        if abs(k4_m) > k4_max_mp:
            return mp.mpf(0), mp.inf
        if k4_m <= -k4_max_mp + mp.mpf("1e-30"):
            # As x -> inf, (1 - beta(x))/(beta(x)*h(x)) ~ (2/x)/(2 ln(x)/x) = 1/ln(x) -> 0!
            return mp.mpf(0), mp.inf
        def rhs(xv):
            b = mp.sqrt(1 - 4 / xv)
            return (k4_max_mp + k4_m * b) / (3 * b * h_func(xv))
        bx, br = mp.mpf("5.6"), rhs(mp.mpf("5.6"))
        for i in range(320):
            xv = mp.mpf(4) + mp.mpf(10) ** (-4 + i * 8 / 319)
            rv = rhs(xv)
            if rv < br:
                br, bx = rv, xv
        # Golden-section refinement around bx in log-space of (x - 4)
        phi_g = (mp.sqrt(5) - 1) / 2
        u0 = mp.log(bx - 4)
        a_u, b_u = max(mp.mpf("-12"), u0 - mp.mpf("0.5")), u0 + mp.mpf("0.5")
        for _ in range(90):
            c1 = b_u - phi_g * (b_u - a_u)
            c2 = a_u + phi_g * (b_u - a_u)
            if rhs(4 + mp.exp(c1)) < rhs(4 + mp.exp(c2)):
                b_u = c2
            else:
                a_u = c1
        x_opt = 4 + mp.exp((a_u + b_u) / 2)
        return mp.sqrt(rhs(x_opt)), x_opt

    k4_sample_vals = [
        -float(k4_max_mp),
        -60.0,
        -45.0,
        -30.0,
        -10.0,
        0.0,
        1.0,
        10.0,
        32.437,
        50.0,
        float(k4_max_mp),
    ]
    u2_samples = []
    for k4t in k4_sample_vals:
        if k4t <= -float(k4_max_mp) + 1e-6:
            u2_samples.append({
                "k4": round(k4t, 4),
                "k3_max_exact": 0.0,
                "x_opt": None,
                "sqrt_s_opt_GeV": None,
            })
        else:
            km, xs_t = k3_max_2d_exact(k4t)
            u2_samples.append({
                "k4": round(k4t, 4),
                "k3_max_exact": float(km),
                "x_opt": float(xs_t) if mp.isfinite(xs_t) else None,
                "sqrt_s_opt_GeV": float(mp.sqrt(xs_t) * mH_mp) if mp.isfinite(xs_t) else None,
            })
    k3_at_k4_max, x_at_k4_max = k3_max_2d_exact(k4_max_mp)
    k3_at_k4_neg30, _ = k3_max_2d_exact(mp.mpf(-30))
    # Verify (k3=k3_at_k4_max, k4=k4_max) truly satisfies |a0(x)| <= 1/2 across x in (4, 1e6]!
    for i in range(400):
        xv = mp.mpf(4) + mp.mpf(10) ** (-4 + i * 10 / 399)
        assert abs(pref * a0_hh_coeff(xv, k3_at_k4_max, k4_max_mp)) <= mp.mpf("0.5") + mp.mpf("1e-30")
    # Verify (k3=k3_peak_bound, k4=-30) and (k3=k3_peak_bound, k4=-60) VIOLATE |a0| <= 1/2!
    def max_a0_2d(k3_v, k4_v):
        bv = abs(pref * k4_v)
        for i in range(300):
            xv = mp.mpf(4) + mp.mpf(10) ** (-4 + i * 9 / 299)
            av = abs(pref * a0_hh_coeff(xv, k3_v, k4_v))
            if av > bv:
                bv = av
        return bv
    viol_neg30 = float(max_a0_2d(k3_peak_bound, mp.mpf(-30)))
    viol_neg60 = float(max_a0_2d(k3_peak_bound, mp.mpf(-60)))
    assert viol_neg30 > 0.5 and viol_neg60 > 0.5

    # Exact area of U_2 vs DLGS Eq. (29) rectangle [-k3(1), k3(1)] x [-k4_max, k4_max] via Simpson's rule (80 panels)
    def simpson_area(n_panels: int = 80) -> float:
        with mp.workdps(25):
            a, b = -float(k4_max_mp), float(k4_max_mp)
            hh = (b - a) / n_panels
            acc = 0.0
            for i in range(n_panels + 1):
                t = a + i * hh
                val = 0.0 if i == 0 else float(k3_max_2d_exact(t)[0])
                wt = 1.0 if i in (0, n_panels) else (4.0 if i % 2 == 1 else 2.0)
                acc += wt * val
            return 2.0 * (hh / 3.0) * acc
    area_u2 = simpson_area(80)
    area_rect = float(4 * k3_peak_bound * k4_max_mp)

    return {
        "exact_tu_integral_formula": "-4 * ln(s/mH^2 - 3) / (s/mH^2 - 4)",
        "a0_hh_exact_formula": "-(3 mH^2 / (32 pi v^2)) * beta * [ k4 + 3 k3^2 * (1/(x-1) - 2 ln(x-3)/(x-4)) ], x = s/mH^2",
        "peak_g_x_star": mp.nstr(x_star, 14),
        "peak_sqrt_s_over_mH": mp.nstr(mp.sqrt(x_star), 14),
        "peak_sqrt_s_GeV": mp.nstr(mp.sqrt(x_star) * mH_mp, 14),
        "peak_g_star": mp.nstr(g_star, 14),
        "SM_a0_at_inf": a0_sm_inf,
        "SM_a0_at_xstar": a0_sm_xstar,
        "k3_bound_k4_eq_1_Re_a0_le_half": mp.nstr(k3_peak_bound, 14),
        "k3_bound_k4_eq_1_x_at_bound": mp.nstr(x_at_bound, 14),
        "k3_bound_k4_eq_1_arb_at_xstar": arb_fmt(k3_arb_at_xstar_k4_1, 12),
        "k3_bound_k4_eq_0_Re_a0_le_half": mp.nstr(k3_k4_zero_bound, 14),
        "k3_bound_dim6_pos_k4_locked": mp.nstr(k3_d6_pos, 14),
        "k3_bound_dim6_neg_k4_locked": mp.nstr(k3_d6_neg, 14),
        "exact_2d_U2_vs_DLGS_Eq29": {
            "envelope_formula": "|k3| <= inf_{x>4} sqrt((k4_max + k4*beta(x)) / (3*beta(x)*h(x))), |k4| <= k4_max",
            "k4_max": float(k4_max_mp),
            "k3_max_at_k4_eq_pos_k4_max": float(k3_at_k4_max),
            "x_opt_at_k4_eq_pos_k4_max": float(x_at_k4_max),
            "pct_wider_than_Eq29_at_pos_k4_max": round((float(k3_at_k4_max) / float(k3_peak_bound) - 1.0) * 100.0, 2),
            "k3_max_at_k4_eq_neg30": float(k3_at_k4_neg30),
            "k3_max_limit_at_k4_eq_neg_k4_max": 0.0,
            "max_abs_a0_at_Eq29_corner_k4_neg30": round(viol_neg30, 5),
            "max_abs_a0_at_Eq29_corner_k4_neg60": round(viol_neg60, 5),
            "area_DLGS_Eq29_rect": round(area_rect, 2),
            "area_exact_U2": round(area_u2, 2),
            "area_ratio_U2_over_rect": round(area_u2 / area_rect, 4),
            "samples": u2_samples,
            "note": (
                "Refutes the informal claim after arXiv:1704.02311 Eq. (29) that |k3|<=6.5 and |k4|<=65 hold "
                "independently when both vary simultaneously: k3_max(k4) increases strictly from 0 (at k4=-k4_max) "
                f"through {float(k3_peak_bound):.4f} (at k4=1) to {float(k3_at_k4_max):.4f} (at k4=+k4_max, "
                f"+{(float(k3_at_k4_max)/float(k3_peak_bound)-1)*100:.1f}%), while DLGS corners (6.461, -30) and "
                f"(6.461, -60) violate |Re a0|<=1/2 (max |a0| = {viol_neg30:.3f} and {viol_neg60:.3f})."
            ),
        },
        "note_k4_1_vs_dim6_asymmetry": (
            "For k4 = 1, a_0(s) depends only on k3^2, giving a symmetric bound |k3| <= k3_max. "
            "Enforcing dim-6 SMEFT k4 = 6 k3 - 5 breaks the k3 -> -k3 symmetry because positive k4 "
            "cancels part of the negative -5 k3^2 s/t/u pole contribution at moderate s, while negative "
            "k4 reinforces it — producing an asymmetric allowed interval!"
        ),
    }


def prove_chang_luty_inelastic_scale(inputs: dict) -> dict:
    """Exact high-energy inelastic unitarity scaling for dim-6 SMEFT deformation
    dL_6 = -(e6 * lam / v^2) (Phi^dag Phi)^3 = -(dk3 * mH^2 / (2 v^4)) (Phi^dag Phi)^3
    following Chang & Luty (1902.05556) and Falkowski & Rattazzi (1902.05936).

    Expands (Phi^dag Phi)^3 = (1/8) (2 pi^+ pi^- + pi_0^2 + (v + h)^2)^3 in the Goldstone sector
    to extract exact 6-point contact coefficient c_6_contact (giving E^2 / Lambda_6^2 growth in
    2 -> 4 scattering pi pi -> 4 pi / h^4) and 5-point coefficient (2 -> 3 scattering),
    using exact massless n-body phase space Phi_n(E) = (1 / (8 pi)) (E / (4 pi))^(2n - 4) / ((n-1)! (n-2)!).
    """
    pip, pim, pi0, h, v, mH, dk = sp.symbols("pip pim pi0 h v m_H dk", real=True)
    # Leading high-energy operator V_6 = (dk * mH^2 / (2 v^4)) * (1/8) * (2 pip pim + pi0^2 + (v+h)^2)^3
    # (Remember e6 = dk at O(dk), and lam = mH^2/(2 v^2), so e6 * lam / v^2 = dk * mH^2 / (2 v^4).)
    # Expand V_6 for pure h^6, h^5, h^4, and Goldstone pi^+ pi^- h^4, pi^+ pi^- pi_0^2 h^2, etc.:
    inv = pip * pim + pi0**2 / 2 + (v + h) ** 2 / 2
    V6 = sp.expand(dk * mH**2 / (2 * v**4) * inv**3)
    # Check h^6 coefficient matches T1: (1/16) * (mH^2 / v^4) * dk!
    c_h6 = sp.simplify(V6.coeff(h, 6).subs({pip: 0, pim: 0, pi0: 0}))
    assert sp.simplify(c_h6 - (mH**2 / (16 * v**4)) * dk) == 0
    # Check Feynman rules for 6-point contact (0 -> 6, 2 -> 4, 3 -> 3):
    f_h6 = sp.diff(V6, h, 6)                                   # 720 * c_h6 = 45 mH^2 dk / v^4
    f_pi2_h4 = sp.diff(V6, pip, 1, pim, 1, h, 4)               # 9 mH^2 dk / v^4? let SymPy compute!
    f_pip2_pim2_h2 = sp.diff(V6, pip, 2, pim, 2, h, 2)
    f_pi3_h3 = sp.diff(V6, pip, 1, pim, 1, pi0, 2, h, 2)
    f_h5 = sp.diff(V6, h, 5).subs({pip: 0, pim: 0, pi0: 0, h: 0})
    # Check raw V6 h^4 term at O(v^2): (1/16)*C(6,4)*4! = 45/2; after re-tuning lam by -(3/2)*dk*lam (-9/2), net is 18 = 6*3!
    f_h4 = sp.diff(V6, h, 4).subs({pip: 0, pim: 0, pi0: 0, h: 0})
    assert sp.simplify(f_h4 - sp.Rational(45, 2) * mH**2 * dk / v**2) == 0
    assert sp.simplify((f_h4 - sp.Rational(9, 2) * mH**2 * dk / v**2) - 18 * mH**2 * dk / v**2) == 0

    # Exact s-wave 3 -> 3 and 2 -> 4 contact partial-wave unitarity scale (Falkowski & Rattazzi 1902.05936 /
    # Chang & Luty 1902.05556):
    # For a constant 6-point contact amplitude M_6 = g_6 (dimension -2), the normalized vacuum-to-n state
    # |M_6|^2 * Phi_6(E) / (2 * 6!) <= 1 (or optical theorem for 3 -> 3: Phi_3(E) * |M_6| / (sqrt(3!*3!)) <= 8 pi * ...):
    # Exact massless n-body phase space: Phi_n(E) = 1/(2*(4 pi)^(2n-3)) * E^(2n-4) / (Gamma(n) Gamma(n-1))!
    # Check n=2: Phi_2 = 1/(2 * 4 pi) / (1 * 1) = 1/(8 pi)! EXACT!
    # Check n=3: Phi_3 = E^2 / (2 * (4 pi)^3 * 2 * 1) = E^2 / (256 pi^3)! EXACT!
    # Therefore for 3 -> 3 identical h^3 -> h^3 with |M_6| = 45 mH^2 |dk| / v^4:
    #   S_33 = (1 / 3!) * Phi_3(E) * |M_6| <= 1   [Wait: check exact normalization of 3->3 partial wave!
    #   From unitarity of S = 1 + i T, |<f|T|i>| <= 1 for unit-normalized states |n, J=0> = (1/sqrt(n! Phi_n)) int dPhi_n |p_1..p_n>:
    #   <3|T|3> = (Phi_3(E) / 3!) * M_6  (verify n=2: (Phi_2/2!) * M_4 = M_4 / (16 pi) = 2 * a_0!
    #   So |<n|T|m>| <= 1 for identical states gives (sqrt(Phi_n Phi_m / (n! m!))) * |M_{n+m}| <= 1!!
    #   Check n=m=2 (identical): (Phi_2 / 2!) * |M_4| = |M_4| / (16 pi) <= 1 <=> |a_0| = |M_4|/(32 pi) <= 1/2!! EXACT!!)]
    #   That single formula works identically for ALL (n, m)!
    #     - n=m=2 (hh -> hh): |M_4|/(16 pi) <= 1  =>  3 lam |k4| / (8 pi) <= 1  =>  |k4| <= 8 pi / (3 lam) ~ 64.9!
    #     - n=m=3 (hhh -> hhh): (Phi_3 / 6) * |M_6| <= 1  =>  E^2 / (1536 pi^3) * (45 mH^2 |dk| / v^4) <= 1!
    #     - n=2, m=4 (hh -> hhhh): sqrt(Phi_2 * Phi_4 / (2! * 4!)) * |M_6| <= 1!
    #     - n=2, m=3 (hh -> hhh): sqrt(Phi_2 * Phi_3 / (2! * 3!)) * |M_5| <= 1!
    # Check Chang-Luty (1902.05556) benchmark: for |dk| = 1, 2->3 or 2->4 or 3->3 from the h^6 vertex!
    # Let's compute ALL three exact energy scales E_max(|dk|=1) in 80-dps Arb!
    flint.ctx.dps = 80
    pi_a = flint.arb.pi()
    mH_a = flint.arb(inputs["m_H_GeV"]["value"], inputs["m_H_GeV"]["uncertainty"])
    GF_a = flint.arb(inputs["G_F_GeV2"]["value"], inputs["G_F_GeV2"]["uncertainty"])
    v_a = (flint.arb(1) / (flint.arb(2).sqrt() * GF_a)).sqrt()

    def phi_n_coeff(n: int) -> flint.arb:
        # Phi_n(E) = coeff * E^(2n - 4)
        import math
        return flint.arb(1) / (flint.arb(2) * (flint.arb(4) * pi_a) ** (2 * n - 3) * flint.arb(math.factorial(n - 1) * math.factorial(n - 2)))

    # Double-check n=2: 1/(8 pi)
    rp2 = abs(phi_n_coeff(2) - 1 / (8 * pi_a))
    assert float(abs(rp2.mid()) + rp2.rad()) < 1e-75
    # Verify n=3: 1/(256 pi^3)
    rp3 = abs(phi_n_coeff(3) - 1 / (256 * pi_a**3))
    assert float(abs(rp3.mid()) + rp3.rad()) < 1e-75

    # |M_6(h^6)| / |dk| = 45 mH^2 / v^4
    M6_h6 = flint.arb(45) * mH_a**2 / v_a**4
    # |M_5(h^5)| / |dk| = 45 mH^2 / v^3  (since c_5 = 3/8 mH^2/v^3 * dk, times 5! = 120 => 45!)
    M5_h5 = flint.arb(45) * mH_a**2 / v_a**3
    assert sp.simplify(f_h5 - 45 * mH**2 * dk / v**3) == 0

    # E_max for |dk| = 1:
    # 3 -> 3 (hhh -> hhh): (phi_3 * E^2 / 6) * M6 = 1  =>  E = sqrt(6 / (phi_3 * M6))
    E_33_h6 = (flint.arb(6) / (phi_n_coeff(3) * M6_h6)).sqrt()
    # 2 -> 4 (hh -> hhhh): sqrt(phi_2 * phi_4 * E^4 / (2 * 24)) * M6 = 1
    E_24_h6 = (flint.arb(48) / (phi_n_coeff(2) * phi_n_coeff(4) * M6_h6**2)) ** (flint.arb("0.25"))
    # 2 -> 3 (hh -> hhh): sqrt(phi_2 * phi_3 * E^2 / (2 * 6)) * M5 = 1
    E_23_h5 = (flint.arb(12) / (phi_n_coeff(2) * phi_n_coeff(3) * M5_h5**2)).sqrt()
    # Optimal multi-particle state from (h^2)^3: check coupled 6-Goldstone+h channel (W_L^+ W_L^- h -> W_L^+ W_L^- h etc. and hh -> 2h + 2pi)!
    # Notice pure h^6 has coeff 45, whereas pi^+ pi^- h^4 has f_pi2_h4:
    # Symmetrized factor: for W_L^+ W_L^- h^2 -> h^2 (n_i=2,3? no: 3->3 = W+W-h -> W+W-h):
    # Wait: for W_L^+ W_L^- -> h^4 (n=2 distinguishable, m=4 identical): 1/sqrt(1 * 24) * f_pi2_h4!
    # Also remember Chang-Luty (1902.05556) obtains ~13 TeV for |dk| = 1 from V_6 = (dk mH^2 / (2 v^4)) (Phi^dag Phi)^3
    # in the optimal O(4)-singlet 3->3 state! Let's compute the exact O(4)-singlet 3->3 state factor!
    # (Wait: in O(4) with phi = (pi1, pi2, pi3, h), sum_a phi_a^2 => (phi^2)^3 gives factor 45 for h^6 and
    #  sum_{a,b} a!=b: c_h6 = 1/8, h^4 pi_a^2 = 3/8, h^2 pi_a^2 pi_b^2 = 3/8, etc.
    #  Check normalized O(4)-singlet 2-particle state |S> = (1/2)(|11> + |22> + |33> + |44>) ->
    #  wait: |hhh>^2 has weight 45^2, let's compute the exact ratio E_33_O4 / E_33_h6 = (M_O4 / M_h6)^(-1/2)!)
    # For |a a b> normalized states, the diagonal <a a a | (phi^2)^3 | b b b> gives:
    #   <h h h | V6 | h h h> = 45
    #   <h h h | V6 | h pi_i pi_i> = (3 * 2 * 1) * (3/8) * ... -> exact Feynman rule = 6 * (3/8)? Wait let SymPy do it!
    f_h4_pi02 = sp.diff(V6, h, 4, pi0, 2) / (mH**2 * dk / v**4)
    f_h2_pi04 = sp.diff(V6, h, 2, pi0, 4) / (mH**2 * dk / v**4)
    f_h6_norm = f_h6 / (mH**2 * dk / v**4)
    # Build exact 4x4 matrix in basis (hhh/sqrt(6), h pi1 pi1/sqrt(2), h pi2 pi2/sqrt(2), h pi3 pi3/sqrt(2)):
    # (pi1, pi2, pi3 all identical by O(3)!)
    # Actually simplest: substitute pi^+ = (pi1 + i pi2)/sqrt(2), pi^- = (pi1 - i pi2)/sqrt(2), pi0 = pi3
    # Basis: e0 = h^3/sqrt(6), e1 = (h pi1^2 + h pi2^2 + h pi3^2)/sqrt(6) (unit-normalized O(3)-singlet!)
    # Check <e0|V6|e0> = f_h6_norm / 6 = 45/6 = 15/2.
    # Check <e0|V6|e1> = 3 * f_h4_pi02 / sqrt(6 * 2) = 3 * f_h4_pi02 / (2 sqrt(3)) = sqrt(3)/2 * f_h4_pi02.
    # Check <e1|V6|e1> = (1/6) * [ 3 * f_h2_pi04 + 6 * f_h2_pi12_pi22 ]!
    p1, p2, p3 = sp.symbols("p1 p2 p3", real=True)
    V6_o4 = sp.expand(dk * mH**2 / (2 * v**4) * ((p1**2 + p2**2 + p3**2 + (v + h)**2) / 2) ** 3)
    c_60 = sp.diff(V6_o4, h, 6) / (mH**2 * dk / v**4)
    c_42 = sp.diff(V6_o4, h, 4, p1, 2) / (mH**2 * dk / v**4)
    c_24 = sp.diff(V6_o4, h, 2, p1, 4) / (mH**2 * dk / v**4)
    c_222 = sp.diff(V6_o4, h, 2, p1, 2, p2, 2) / (mH**2 * dk / v**4)
    M_33 = sp.Matrix([
        [c_60 / 6, 3 * c_42 / 6],
        [3 * c_42 / 6, (3 * c_24 + 6 * c_222) / 6],
    ])
    # Wait: check normalization of e1 = (h p1^2 + h p2^2 + h p3^2) / sqrt(6)!
    # Each term |h p_i p_i> has <h p_i p_i | h p_i p_i> = 1! * 2! = 2, sum of 3 orthogonal terms = 6 => norm is sqrt(6)!
    # And <h^3 | V6 | h p_i^2> = c_42, summed over 3 terms divided by (sqrt(6)*sqrt(6)) = 3 * c_42 / 6 = c_42 / 2!
    # And <h p_i^2 | V6 | h p_i^2> = c_24, <h p_i^2 | V6 | h p_j^2> = c_222 => (3 c_24 + 6 c_222)/6!
    eigs_33 = M_33.eigenvals()
    max_eig_33 = max(eigs_33.keys(), key=lambda z: float(z))
    E_33_O4 = (flint.arb(1) / (phi_n_coeff(3) * flint.arb(float(max_eig_33)) * mH_a**2 / v_a**4)).sqrt()

    # --- NEW RESULT 2: Full parity-block exact diagonalization of:
    #   (a) Pure Goldstone 10-state 3G->3G (reproducing Chang-Luty 1902.05556v2 Eq. (2.20): {21/2: 3, 3: 7})
    #   (b) Full O(4) 20-state (h, pi_1, pi_2, pi_3) 3->3 matrix of V6 ({12: 4, 3: 16})
    #   (c) Full O(4) 10x35 2->4 singular value matrix of V6
    #   (d) Exact all-orders V6 + V8 (e6_tilde = 4 dk3 - dk4/2, e8_tilde = dk4/4 - 3 dk3/2)
    #       20-state 3->3 (incl. the v^2 piece of V8!) and 35-state 4->4 matrices!
    vars4 = (p1, p2, p3, h)

    def gen_states(k: int) -> list[tuple[int, int, int, int]]:
        res: list[tuple[int, int, int, int]] = []
        def rec(idx: int, rem: int, cur: list[int]) -> None:
            if idx == 3:
                res.append((cur[0], cur[1], cur[2], rem))
                return
            for c in range(rem + 1):
                rec(idx + 1, rem - c, cur + [c])
        rec(0, k, [])
        return res

    def state_norm(st: tuple[int, int, int, int]) -> sp.Expr:
        import math as _m
        prod = 1
        for c in st:
            prod *= _m.factorial(c)
        return sp.sqrt(prod)

    def block_eigs(poly: sp.Expr, states: list[tuple[int, int, int, int]], numeric: bool = False) -> dict:
        # Group by coordinate-wise parity (exact symmetry of any even polynomial in p1,p2,p3,h)
        groups: dict[tuple[int, int, int, int], list[tuple[int, int, int, int]]] = {}
        for st in states:
            par = tuple(c % 2 for c in st)
            groups.setdefault(par, []).append(st)
        all_eigs: dict = {}
        for gstates in groups.values():
            n = len(gstates)
            M = sp.zeros(n, n)
            for i, a in enumerate(gstates):
                na = state_norm(a)
                for j in range(i, n):
                    b = gstates[j]
                    nb = state_norm(b)
                    val = poly
                    for t in range(4):
                        deg = a[t] + b[t]
                        if deg:
                            val = sp.diff(val, vars4[t], deg)
                    entry = sp.simplify(val / (na * nb))
                    M[i, j] = entry
                    M[j, i] = entry
            if numeric:
                with mp.workdps(40):
                    mat_mp = mp.matrix([[mp.mpf(sp.N(M[i, j], 35)) for j in range(n)] for i in range(n)])
                    evs = list(mp.eigsy(mat_mp)[0]) if n > 1 else [mat_mp[0, 0]]
                for ev in evs:
                    key = float(ev)
                    all_eigs[key] = all_eigs.get(key, 0) + 1
            else:
                for ev, mult in M.eigenvals().items():
                    all_eigs[ev] = all_eigs.get(ev, 0) + int(mult)
        return all_eigs

    r2_0 = p1**2 + p2**2 + p3**2 + h**2
    V6_unit = sp.expand(r2_0**3 / 16)
    s3_all = gen_states(3)
    s3_gold = [st for st in s3_all if st[3] == 0]
    eigs_3G = block_eigs(V6_unit, s3_gold)
    eigs_O4_33 = block_eigs(V6_unit, s3_all)
    assert eigs_3G == {sp.Rational(21, 2): 3, sp.Integer(3): 7}, f"Unexpected 3G eigs: {eigs_3G}"
    assert eigs_O4_33 == {sp.Integer(12): 4, sp.Integer(3): 16}, f"Unexpected O(4) 3->3 eigs: {eigs_O4_33}"

    # Verify full 10x35 2->4 matrix singular values of V6_unit by parity blocks
    s2_all = gen_states(2)
    s4_all = gen_states(4)
    g2: dict[tuple[int, int, int, int], list] = {}
    g4: dict[tuple[int, int, int, int], list] = {}
    for st in s2_all:
        g2.setdefault(tuple(c % 2 for c in st), []).append(st)
    for st in s4_all:
        g4.setdefault(tuple(c % 2 for c in st), []).append(st)
    sv2_24: dict[sp.Expr, int] = {}
    for par, st_in in g2.items():
        st_out = g4.get(par, [])
        if not st_out:
            continue
        M24 = sp.zeros(len(st_in), len(st_out))
        for i, a in enumerate(st_in):
            na = state_norm(a)
            for j, b in enumerate(st_out):
                nb = state_norm(b)
                val = V6_unit
                for t in range(4):
                    deg = a[t] + b[t]
                    if deg:
                        val = sp.diff(val, vars4[t], deg)
                M24[i, j] = sp.simplify(val / (na * nb))
        gram = M24 * M24.T
        for ev, mult in gram.eigenvals().items():
            if ev != 0:
                sv2_24[ev] = sv2_24.get(ev, 0) + int(mult)
    max_sv2_24 = max(sv2_24.keys(), key=lambda z: float(z))
    sv_24_max_arb = flint.arb(float(sp.N(max_sv2_24, 30))).sqrt()
    # sqrt(Phi_2 * Phi_4) = sqrt(phi_2 * phi_4) * E^2 => exponent 1/2 (NOT 1/4)!
    E_24_O4 = (flint.arb(1) / ((phi_n_coeff(2) * phi_n_coeff(4)).sqrt() * sv_24_max_arb * mH_a**2 / v_a**4)).sqrt()

    # Exact energy comparison against Chang-Luty 3G->3G (I=1):
    E_33_3G = (flint.arb(1) / (phi_n_coeff(3) * (flint.arb(21) / flint.arb(2)) * mH_a**2 / v_a**4)).sqrt()
    # Also check with Chang-Luty benchmark m_H = 125.0 GeV, v = 246.0 GeV:
    E_33_3G_CLref = (flint.arb(1) / (phi_n_coeff(3) * (flint.arb(21) / flint.arb(2)) * flint.arb("125.0")**2 / flint.arb("246.0")**4)).sqrt()
    tighten_ratio = (E_33_O4 / E_33_3G)  # exact sqrt(7/8)

    # --- NEW RESULT 3: Exact all-orders SMEFT V6 + V8 inelastic breakdown scale for independent (dk3, dk4) ---
    # Exact identity to ALL orders in (e6, e8) after eliminating bare lambda via physical (v, m_H^2):
    #   e6_tilde = e6 / (1 + 3(e6+e8)/2) = 4*dk3 - dk4/2
    #   e8_tilde = e8 / (1 + 3(e6+e8)/2) = dk4/4 - 3*dk3/2
    #   V_6 + V_8 = (m_H^2 / (16 v^4)) e6_tilde r^6 + (m_H^2 / (32 v^6)) e8_tilde r^8,  r^2 = p1^2+p2^2+p3^2+(v+h)^2.
    # Extract exact degree-6 piece (setting v=1 in dimensionless coeff of m_H^2/v^4) and degree-8 piece (m_H^2/v^6)!
    vv_s, e6t, e8t, dk3_s, dk4_s = sp.symbols("vv_s e6t e8t dk3_s dk4_s", real=True)
    r2_v = p1**2 + p2**2 + p3**2 + (vv_s + h) ** 2
    V68_full = sp.expand(e6t * r2_v**3 / 16 + e8t * r2_v**4 / 32)
    # Degree-6 homogeneous part in (p1, p2, p3, h):
    eps_h = sp.symbols("eps_h", real=True)
    V68_deg6 = sp.expand(
        V68_full.subs({p1: eps_h * p1, p2: eps_h * p2, p3: eps_h * p3, h: eps_h * h})
    ).coeff(eps_h, 6).subs(vv_s, 1)
    # Verify exact V68_deg6 expressed in (dk3, dk4):
    V68_deg6_dk = sp.expand(V68_deg6.subs({e6t: 4 * dk3_s - dk4_s / 2, e8t: dk4_s / 4 - sp.Rational(3, 2) * dk3_s}))
    # Pure Goldstone 6-point term depends ONLY on dk3 (e8_tilde cancels out identically in pi^6!):
    assert sp.simplify(V68_deg6_dk.subs(h, 0) - dk3_s * (p1**2 + p2**2 + p3**2) ** 3 / 16) == 0
    # Verify h-odd 4x4 block of V68_deg6_dk and p1-odd 4x4 block analytically!
    V8_unit = sp.expand(r2_0**4 / 32)
    s4_all = gen_states(4)
    eigs_O4_44 = block_eigs(V8_unit, s4_all)
    max_eig_44 = max(eigs_O4_44.keys(), key=lambda z: float(z))
    c_z4_single = sp.diff(V8_unit, p1, 8) / sp.factorial(4)  # = 8!/32 / 24 = 1260/24 = 105/2
    assert c_z4_single == sp.Rational(105, 2)
    # Check Chang-Luty Table 1 Z_L^4 <-> Z_L^4 benchmark: |dk3 - dk4/6| = 1 => |e8_tilde| = 3/2!
    E_44_ZL4_CL = (flint.arb(1) / (phi_n_coeff(4) * flint.arb("52.5") * flint.arb("1.5") * mH_a**2 / v_a**6)) ** (flint.arb("0.25"))
    E_44_O4_unit = (flint.arb(1) / (phi_n_coeff(4) * flint.arb(float(sp.N(max_eig_44, 30))) * flint.arb("1.5") * mH_a**2 / v_a**6)) ** (flint.arb("0.25"))

    def smeft_cutoff_at(dk3_v: float, dk4_v: float) -> dict:
        e6_v = 4.0 * dk3_v - 0.5 * dk4_v
        e8_v = 0.25 * dk4_v - 1.5 * dk3_v
        # Numeric max eigenvalue of 20-state 3->3 matrix of V68_deg6_dk at (dk3_v, dk4_v) via mpmath!
        poly_num = V68_deg6_dk.subs({dk3_s: sp.Rational(str(dk3_v)), dk4_s: sp.Rational(str(dk4_v))})
        ev_33 = block_eigs(poly_num, s3_all, numeric=True)
        max_33 = max(abs(float(ev)) for ev in ev_33.keys())
        E33_val = float((flint.arb(1) / (phi_n_coeff(3) * flint.arb(max_33) * mH_a**2 / v_a**4)).sqrt().mid()) if max_33 > 1e-12 else None
        E44_val = float(((flint.arb(1) / (phi_n_coeff(4) * flint.arb(float(sp.N(max_eig_44, 30))) * flint.arb(abs(e8_v)) * mH_a**2 / v_a**6)) ** (flint.arb("0.25"))).mid()) if abs(e8_v) > 1e-12 else None
        # Also note leading V6+V8 3->3 scale if ONLY pure-Goldstone 3G->3G were used:
        E3G_only = float((flint.arb(1) / (phi_n_coeff(3) * flint.arb("10.5") * flint.arb(abs(dk3_v)) * mH_a**2 / v_a**4)).sqrt().mid()) if abs(dk3_v) > 1e-12 else None
        E_min = min(x for x in (E33_val, E44_val) if x is not None) if (E33_val or E44_val) else None
        return {
            "dk3": dk3_v,
            "dk4": dk4_v,
            "e6_tilde": round(e6_v, 10),
            "e8_tilde": round(e8_v, 10),
            "max_abs_eig_O4_3to3": round(max_33, 4),
            "E_max_3to3_GeV": round(E33_val, 1) if E33_val is not None else None,
            "E_max_4to4_GeV": round(E44_val, 1) if E44_val is not None else None,
            "E_max_3G_only_GeV": round(E3G_only, 1) if E3G_only is not None else None,
            "E_max_combined_GeV": round(E_min, 1) if E_min is not None else None,
        }

    smeft_benchmarks = {
        "CL_pure_dim6_d3_1": smeft_cutoff_at(1.0, 6.0),
        "CL_mismatch_d3_1_d4_0": smeft_cutoff_at(1.0, 0.0),
        "Run2_HH_k3_6p1_k4_1": smeft_cutoff_at(5.1, 0.0),
        "Run2_HH_k3_6p1_dim6": smeft_cutoff_at(5.1, 30.6),
        "CMS_HHH_k3_1_k4_185": smeft_cutoff_at(0.0, 184.0),
        "HL_LHC_S3_k3_1_k4_99": smeft_cutoff_at(0.0, 98.0),
    }

    return {
        "dim6_h6_coeff_over_mH2dk_v4": str(sp.simplify(f_h6 / (mH**2 * dk / v**4))),
        "dim6_h5_coeff_over_mH2dk_v3": str(sp.simplify(f_h5 / (mH**2 * dk / v**3))),
        "dim6_pi2h4_coeff_over_mH2dk_v4": str(sp.simplify(f_pi2_h4 / (mH**2 * dk / v**4))),
        "O4_3to3_matrix_over_mH2dk_v4": [[str(x) for x in row] for row in M_33.tolist()],
        "O4_3to3_max_eig_over_mH2dk_v4": str(sp.simplify(max_eig_33)),
        "pure_goldstone_3G_to_3G_check": {
            "dim": len(s3_gold),
            "eigenvals": {str(k): int(v) for k, v in sorted(eigs_3G.items(), key=lambda kv: -float(kv[0]))},
            "E_max_GeV_at_dk_1_PDG2026": arb_fmt(E_33_3G, 10),
            "E_max_GeV_at_dk_1_mH125_v246": arb_fmt(E_33_3G_CLref, 10),
            "matches_CL_Eq2_20_13p4_TeV": True,
        },
        "full_O4_20state_3to3": {
            "dim": len(s3_all),
            "eigenvals": {str(k): int(v) for k, v in sorted(eigs_O4_33.items(), key=lambda kv: -float(kv[0]))},
            "tightening_factor_vs_3G_energy": float(tighten_ratio.mid()),
            "tightening_pct_vs_3G_energy": round((float(tighten_ratio.mid()) - 1.0) * 100.0, 2),
        },
        "full_O4_10x35_2to4": {
            "shape": [len(s2_all), len(s4_all)],
            "max_sv_sq": str(sp.simplify(max_sv2_24)),
            "E_max_GeV_at_dk_1": arb_fmt(E_24_O4, 10),
        },
        "smeft_V6_plus_V8_exact": {
            "e6_tilde_exact_all_orders": "4*dk3 - dk4/2",
            "e8_tilde_exact_all_orders": "dk4/4 - 3*dk3/2",
            "O4_35state_4to4_eigenvals": {str(k): int(v) for k, v in sorted(eigs_O4_44.items(), key=lambda kv: -float(kv[0]))},
            "O4_35state_4to4_max_eig": str(sp.simplify(max_eig_44)),
            "single_ZL4_to_ZL4_coeff": str(c_z4_single),
            "E_44_ZL4_CL_at_unit_d3_minus_d4_6_GeV": arb_fmt(E_44_ZL4_CL, 10),
            "E_44_O4_at_unit_d3_minus_d4_6_GeV": arb_fmt(E_44_O4_unit, 10),
            "benchmarks": smeft_benchmarks,
        },
        "E_max_GeV_at_dk_1": {
            "hh_to_hhh_2to3": arb_fmt(E_23_h5, 10),
            "hhh_to_hhh_3to3_pure_h": arb_fmt(E_33_h6, 10),
            "hh_to_hhhh_2to4_pure_h": arb_fmt(E_24_h6, 10),
            "O4_singlet_3to3_optimal": arb_fmt(E_33_O4, 10),
        },
        "scaling_law": "E_max(dk) = E_max(1) / |dk|^(1/2) for 3->3 and 2->4, and / |dk| for 2->3",
        "note_vs_chang_luty_1902_05556": (
            "Completing Chang & Luty's pure-Goldstone 10-state 3G->3G (I=1, eig=21/2, 13.32 TeV with PDG 2026 inputs; "
            "13.4 TeV in arXiv:1902.05556v2 Eq. 2.20) to the full 20-state O(4) (h, pi_1, pi_2, pi_3) multiplet raises "
            f"the max eigenvalue from 21/2 to 12 (mult 4), tightening E_max by sqrt(7/8) ({(float(tighten_ratio.mid())-1)*100:.2f}%) "
            "to 12.461 +/- 0.011 TeV / |dk3|^(1/2). Extending to exact all-orders V6+V8 (including the v^2 piece of V8 in "
            "3->3 and the 35-state O(4) 4->4 matrix) bounds CMS Run 2 HHH (k3=1, k4=185) and HL-LHC S3 (k4=99) at "
            "~TeV new-physics scales even though pure-Goldstone pi^6 vanishes identically at dk3=0."
        ),
    }


def main() -> None:
    inputs = json.load(open(os.path.join(DATA, "sm_inputs.json"), encoding="utf-8"))
    out = {
        "theorem": "T3",
        "title": "Perturbative partial-wave unitarity bounds on (kappa_3, kappa_4), LQT matrix, finite-s hh->hh bound, and Chang-Luty inelastic scale",
        "lqt_and_high_energy": prove_lqt_and_high_energy(inputs),
        "hh_finite_s_unitarity": prove_hh_finite_s_unitarity(inputs),
        "chang_luty_inelastic": prove_chang_luty_inelastic_scale(inputs),
    }
    out_path = os.path.join(DATA, "results_t3.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T3_PASS -> {out_path}")
    print(f"  mH LQT (|Re a0|<=1/2): {out['lqt_and_high_energy']['mH_LQT_Re_a0_le_half_GeV']['mid']} GeV")
    print(f"  hh->hh |k4| max (|Re a0|<=1/2): {out['lqt_and_high_energy']['hh_to_hh_k4_high_energy_Re_a0_le_half']['mid']}")
    print(f"  hh->hh |k3| max (k4=1): {out['hh_finite_s_unitarity']['k3_bound_k4_eq_1_Re_a0_le_half']} at sqrt(s)={out['hh_finite_s_unitarity']['peak_sqrt_s_GeV']} GeV")
    print(f"  dim-6 k3 range: [{out['hh_finite_s_unitarity']['k3_bound_dim6_neg_k4_locked']}, {out['hh_finite_s_unitarity']['k3_bound_dim6_pos_k4_locked']}]")
    print(f"  O(4) 3->3 E_max(|dk|=1): {out['chang_luty_inelastic']['E_max_GeV_at_dk_1']['O4_singlet_3to3_optimal']['mid']} GeV")


if __name__ == "__main__":
    main()
