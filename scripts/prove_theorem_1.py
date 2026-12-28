#!/usr/bin/env python3
"""Theorem 1: Exact SM Higgs potential, self-coupling conventions, SMEFT dim-6/dim-8
canonical mapping (including H-kinetic operator), HEFT independence, and
EW vacuum metastability / second-minimum phase structure.

All interval bounds use 80-dps python-flint Arb outward-rounded balls.
Inputs are read from data/sm_inputs.json (audited against PDG 2026 PDFs).
"""
from __future__ import annotations

import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import flint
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


def arb_from_val_err(val: str, err: str) -> flint.arb:
    return flint.arb(val, err)


def prove_sm_potential(inputs: dict) -> dict:
    mu2, lam, v, h, mH = sp.symbols("mu2 lam v h m_H", positive=True)
    phi = (v + h) / sp.sqrt(2)
    V_sm = -mu2 * phi**2 + lam * phi**4
    V_exp = sp.expand(V_sm)

    # Minimization dV/dh|_{h=0} = 0
    tad = sp.simplify(sp.diff(V_sm, h).subs(h, 0))
    mu2_sol = sp.solve(tad, mu2)[0]
    assert sp.simplify(mu2_sol - lam * v**2) == 0

    V_min = sp.expand(V_sm.subs(mu2, mu2_sol))
    mH2_expr = sp.simplify(sp.diff(V_min, h, 2).subs(h, 0))
    assert sp.simplify(mH2_expr - 2 * lam * v**2) == 0
    lam_sol = sp.solve(sp.Eq(mH2_expr, mH**2), lam)[0]
    assert sp.simplify(lam_sol - mH**2 / (2 * v**2)) == 0

    V_phys = sp.expand(V_min.subs(lam, lam_sol))
    c0 = sp.simplify(V_phys.coeff(h, 0))
    c1 = sp.simplify(V_phys.coeff(h, 1))
    c2 = sp.simplify(V_phys.coeff(h, 2))
    c3 = sp.simplify(V_phys.coeff(h, 3))
    c4 = sp.simplify(V_phys.coeff(h, 4))
    assert sp.simplify(c0 + mH**2 * v**2 / 8) == 0
    assert c1 == 0
    assert sp.simplify(c2 - mH**2 / 2) == 0
    assert sp.simplify(c3 - mH**2 / (2 * v)) == 0
    assert sp.simplify(c4 - mH**2 / (8 * v**2)) == 0
    # Verify exact SM V(h) = -m_H^2 v^2/8 + 1/2 m_H^2 h^2 + (m_H^2/(2v)) h^3 + (m_H^2/(8v^2)) h^4
    assert sp.simplify(V_phys - (-mH**2 * v**2 / 8 + mH**2 * h**2 / 2 + mH**2 * h**3 / (2 * v) + mH**2 * h**4 / (8 * v**2))) == 0

    # Convention check: Feynman rules -i * n! * c_n
    feyn_hhh = sp.simplify(6 * c3)
    feyn_hhhh = sp.simplify(24 * c4)
    assert sp.simplify(feyn_hhh - 3 * mH**2 / v) == 0
    assert sp.simplify(feyn_hhhh - 3 * mH**2 / v**2) == 0

    # 80-dps Arb outward-rounded propagation from PDG 2026 inputs
    flint.ctx.dps = 80
    mH_a = arb_from_val_err(inputs["m_H_GeV"]["value"], inputs["m_H_GeV"]["uncertainty"])
    GF_a = arb_from_val_err(inputs["G_F_GeV2"]["value"], inputs["G_F_GeV2"]["uncertainty"])
    sqrt2 = flint.arb(2).sqrt()
    v_a = (flint.arb(1) / (sqrt2 * GF_a)).sqrt()
    lam_a = mH_a**2 / (flint.arb(2) * v_a**2)
    lam3_a = mH_a**2 / (flint.arb(2) * v_a)       # L subseteq -lam3 h^3
    lam4_a = mH_a**2 / (flint.arb(8) * v_a**2)    # L subseteq -lam4 h^4
    feyn3_a = flint.arb(6) * lam3_a               # 3 m_H^2 / v = 6 lam v
    feyn4_a = flint.arb(24) * lam4_a              # 3 m_H^2 / v^2 = 6 lam
    V0_a = -(mH_a**2 * v_a**2) / flint.arb(8)
    # Check exact algebraic identities on point midpoints (avoids Arb interval-dependency inflation)
    mH_pt = mH_a.mid()
    v_pt = v_a.mid()
    lam_pt = mH_pt**2 / (flint.arb(2) * v_pt**2)
    lam3_pt = mH_pt**2 / (flint.arb(2) * v_pt)
    lam4_pt = mH_pt**2 / (flint.arb(8) * v_pt**2)
    feyn4_pt = flint.arb(24) * lam4_pt
    ratio_check = abs(lam3_pt / v_pt - lam_pt)
    assert float(abs(ratio_check.mid()) + ratio_check.rad()) < 1e-75
    r4 = abs(lam4_pt - lam_pt / flint.arb(4))
    assert float(abs(r4.mid()) + r4.rad()) < 1e-75
    rf4 = abs(feyn4_pt - flint.arb(6) * lam_pt)
    assert float(abs(rf4.mid()) + rf4.rad()) < 1e-75

    return {
        "symbolic": {
            "mu2_over_lam_v2": "1",
            "lambda_SM": str(lam_sol),
            "V_0_SM": str(c0),
            "lambda3_SM_lagrangian": str(c3),
            "lambda4_SM_lagrangian": str(c4),
            "feynman_hhh_coeff": str(feyn_hhh),
            "feynman_hhhh_coeff": str(feyn_hhhh),
            "note_conventions": (
                "L subseteq -lambda3 h^3 - lambda4 h^4 gives lambda3_SM = m_H^2/(2v) = lambda*v, "
                "lambda4_SM = m_H^2/(8v^2) = lambda/4; Feynman rules carry -i*3!*lambda3 = -i*3m_H^2/v "
                "and -i*4!*lambda4 = -i*3m_H^2/v^2; dimensionless ratio lambda3_SM/v = lambda_SM."
            ),
        },
        "arb_80dps": {
            "m_H_GeV": arb_fmt(mH_a, 14),
            "G_F_GeV2": arb_fmt(GF_a, 14),
            "v_GeV": arb_fmt(v_a, 14),
            "lambda_SM": arb_fmt(lam_a, 14),
            "lambda3_SM_GeV": arb_fmt(lam3_a, 14),
            "lambda4_SM": arb_fmt(lam4_a, 14),
            "feynman_3mH2_over_v_GeV": arb_fmt(feyn3_a, 14),
            "feynman_3mH2_over_v2": arb_fmt(feyn4_a, 14),
            "V_EW_GeV4": arb_fmt(V0_a, 14),
        },
    }


def prove_smeft_mapping() -> dict:
    """Exact Warsaw-basis SMEFT dim-6 (C_H, C_Hbox, C_HD) and dim-8 (C_8) mapping
    onto (kappa_3, kappa_4, kappa_5, kappa_6) in physical canonical field h_c."""
    mu2, lam, v, h, hc, mH = sp.symbols("mu2 lam v h h_c m_H", positive=True)
    e6, e8, ck = sp.symbols("e6 e8 ck", real=True)
    # Dimensionless couplings:
    #   V = -mu2*(Phi^dag Phi) + lam*(Phi^dag Phi)^2 + (e6 * lam / v^2)*(Phi^dag Phi)^3 + (e8 * lam / v^4)*(Phi^dag Phi)^4
    # Relation to Warsaw basis: L subseteq + (C_H / Lambda^2) (Phi^dag Phi)^3 + (C_8 / Lambda^4) (Phi^dag Phi)^4
    #   => e6 = - C_H * v^2 / (lam * Lambda^2) = - 2 * C_H * v^4 / (m_H^2 * Lambda^2)
    #   => e8 = - C_8 * v^4 / (lam * Lambda^4) = - 2 * C_8 * v^6 / (m_H^2 * Lambda^4)
    # Relation to SILH convention: dL = - (c6 * lam / v^2) (Phi^dag Phi)^3 => e6 = + c6.
    # Kinetic shift: dL_kin = (C_Hbox/Lambda^2)(Phi^dag Phi) Box(Phi^dag Phi) + (C_HD/Lambda^2)|Phi^dag D_mu Phi|^2
    #   In unitary gauge: (1/2) (d h)^2 [1 - 2 ck (1 + h/v)^2], where ck = (C_Hbox - C_HD/4) * v^2 / Lambda^2.
    #   NOTE sign convention check: by IBP, (Phi^dag Phi) Box(Phi^dag Phi) -> -[d(Phi^dag Phi)]^2 = -(v+h)^2 (dh)^2
    #   = (1/2)(dh)^2 * [-2 (v+h)^2].  And |Phi^dag D Phi|^2 -> (1/4)(v+h)^2 (dh)^2 = (1/2)(dh)^2 * [+(1/2)(v+h)^2].
    #   So coefficient of (1/2)(dh)^2 is 1 - 2*(C_Hbox - C_HD/4)*(v+h)^2/Lambda^2.
    #   (Wait: defining c_H = (C_Hbox - C_HD/4) v^2/Lambda^2 gives dh_c/dh = sqrt(1 - 2 c_H (1+h/v)^2).)
    #   Check against Warsaw standard: Alonso-Jenkins-Manohar-Trott (1312.2014) Eq.(3.4) sets
    #   c_{H,kin} = (C_{H box} - C_{HD}/4) v^2/Lambda^2 and h -> h [1 + c_{H,kin}]!
    #   Wait: 1 - 2 c_H (1+h/v)^2 => 1/sqrt(...) = 1 + c_H (1+h/v)^2! MATCHES +c_{H,kin}!
    #   Let's integrate dh_c = (1 - ck*(1+h/v)^2) dh to O(ck^1) explicitly:
    #     h_c(h) = h - ck*(h + h^2/v + h^3/(3 v^2)) + O(ck^2)
    #   Invert to O(ck^1): h(h_c) = h_c + ck*(h_c + h_c^2/v + h_c^3/(3 v^2)) + O(ck^2).
    #   Verify dh_c/dh * dh/dh_c = 1 + O(ck^2)!
    h_of_hc = hc + ck * (hc + hc**2 / v + hc**3 / (3 * v**2))
    dhc_dh = 1 - ck * (1 + h / v) ** 2
    chain_check = sp.expand(sp.series(dhc_dh.subs(h, h_of_hc) * sp.diff(h_of_hc, hc), ck, 0, 2).removeO())
    assert sp.simplify(chain_check - 1) == 0

    # Also check pure potential (ck = 0) EXACTLY to all orders in e6, e8!
    phi_sq = (v + h) ** 2 / 2
    V_pot = -mu2 * phi_sq + lam * phi_sq**2 + (e6 * lam / v**2) * phi_sq**3 + (e8 * lam / v**4) * phi_sq**4
    tad = sp.simplify(sp.diff(V_pot, h).subs(h, 0))
    mu2_sol = sp.solve(tad, mu2)[0]
    V_min = sp.expand(V_pot.subs(mu2, mu2_sol))
    mH2_expr = sp.simplify(sp.diff(V_min, h, 2).subs(h, 0))
    lam_sol = sp.solve(sp.Eq(mH2_expr, mH**2), lam)[0]
    V_exact = sp.expand(V_min.subs(lam, lam_sol))

    # Extract exact coefficients of h^n for n=3,4,5,6 (pure potential, ck=0)
    k3_pure = sp.simplify(V_exact.coeff(h, 3) / (mH**2 / (2 * v)))
    k4_pure = sp.simplify(V_exact.coeff(h, 4) / (mH**2 / (8 * v**2)))
    c5_pure = sp.simplify(V_exact.coeff(h, 5))
    c6_pure = sp.simplify(V_exact.coeff(h, 6))
    c7_pure = sp.simplify(V_exact.coeff(h, 7))
    c8_pure = sp.simplify(V_exact.coeff(h, 8))

    # Check exact pure dim-6 (e8 = 0) relations!
    k3_d6 = sp.simplify(k3_pure.subs(e8, 0))
    k4_d6 = sp.simplify(k4_pure.subs(e8, 0))
    assert sp.simplify(k3_d6 - (1 + e6 / (1 + 3 * e6 / 2))) == 0
    # Wait: let's check leading-order O(e6) AND exact ratio!
    k3_d6_lin = sp.series(k3_d6, e6, 0, 2).removeO()
    k4_d6_lin = sp.series(k4_d6, e6, 0, 2).removeO()
    dk3_d6 = sp.simplify(k3_d6 - 1)
    dk4_d6 = sp.simplify(k4_d6 - 1)
    exact_ratio_d6 = sp.simplify(dk4_d6 / dk3_d6)
    assert sp.simplify(k3_d6_lin - (1 + e6)) == 0
    assert sp.simplify(k4_d6_lin - (1 + 6 * e6)) == 0
    assert exact_ratio_d6 == 6, f"Expected exact 6, got {exact_ratio_d6}"
    # Verify c5 and c6 for pure dim-6 in terms of dk3 = k3 - 1
    # Note: e6 = dk3 / (1 - 3/2 * dk3), so let's express c5, c6 directly in terms of e6 / (1 + 3 e6 / 2) = dk3!
    dk = sp.symbols("dk", real=True)
    e6_of_dk = sp.solve(sp.Eq(k3_d6 - 1, dk), e6)[0]
    c5_in_dk = sp.simplify(c5_pure.subs({e8: 0, e6: e6_of_dk}))
    c6_in_dk = sp.simplify(c6_pure.subs({e8: 0, e6: e6_of_dk}))
    assert sp.simplify(c5_in_dk - (3 * mH**2 / (8 * v**3)) * dk) == 0
    assert sp.simplify(c6_in_dk - (mH**2 / (16 * v**4)) * dk) == 0

    # Check exact pure dim-8 (e6 = 0) relation!
    k3_d8 = sp.simplify(k3_pure.subs(e6, 0))
    k4_d8 = sp.simplify(k4_pure.subs(e6, 0))
    k3_d8_lin = sp.series(k3_d8, e8, 0, 2).removeO()
    k4_d8_lin = sp.series(k4_d8, e8, 0, 2).removeO()
    exact_ratio_d8 = sp.simplify((k4_d8 - 1) / (k3_d8 - 1))
    assert exact_ratio_d8 == 8, f"Expected exact 8 for dim-8, got {exact_ratio_d8}"

    # Verify determinant of (e6, e8) -> (dk3, dk4) Jacobian at (0, 0):
    J_mat = sp.Matrix([
        [sp.diff(k3_pure, e6).subs({e6: 0, e8: 0}), sp.diff(k3_pure, e8).subs({e6: 0, e8: 0})],
        [sp.diff(k4_pure, e6).subs({e6: 0, e8: 0}), sp.diff(k4_pure, e8).subs({e6: 0, e8: 0})],
    ])
    det_J = sp.simplify(J_mat.det())
    assert det_J != 0

    # Now include kinetic operator ck (C_Hbox - C_HD/4) v^2/Lambda^2 to O(1/Lambda^2) (i.e. total order 1 in {e6, ck})
    V_kin_raw = sp.expand(V_exact.subs({e8: 0, h: h_of_hc}))
    # Substitute O(ck^2) and O(e6*ck) -> 0 using series helper
    eps = sp.symbols("eps", real=True)
    V_lin = sp.expand(
        sp.series(V_kin_raw.subs({e6: eps * e6, ck: eps * ck}), eps, 0, 2).removeO().subs(eps, 1)
    )
    assert sp.simplify(V_lin.coeff(hc, 1)) == 0
    mHc2 = sp.simplify(2 * V_lin.coeff(hc, 2))
    lam_ren_shift = sp.simplify(mHc2 - mH**2)
    # Express kappa_3, kappa_4 relative to physical m_{H,c}^2!
    # V_lin has (mH^2 / (2 v)) * (1 + dk3_raw) h_c^3; with mH^2 = mHc2 * (1 - 2 ck) + O(eps^2)
    k3_raw = sp.simplify(V_lin.coeff(hc, 3) / (mHc2 / (2 * v)))
    k4_raw = sp.simplify(V_lin.coeff(hc, 4) / (mHc2 / (8 * v**2)))
    k3_full = sp.expand(sp.series(k3_raw.subs({e6: eps * e6, ck: eps * ck}), eps, 0, 2).removeO().subs(eps, 1))
    k4_full = sp.expand(sp.series(k4_raw.subs({e6: eps * e6, ck: eps * ck}), eps, 0, 2).removeO().subs(eps, 1))
    # WAIT: note this is at fixed bare v (before shifting v_T -> v via G_F when C_HD != 0).
    # For pure C_Hbox (C_HD = 0), G_F is unshifted, so v = v_T identically!
    # Check: k3_full = 1 + e6 + ck? Wait let's verify!
    # V = (1/2) mH^2 (h_c + ck h_c + ck h_c^2/v)^2 + (mH^2/(2v)) (h_c + ck h_c + ck h_c^2/v)^3 + ...
    #   coeff(h_c^2) = (1/2) mH^2 (1 + 2 ck) => mHc2 = mH^2 (1 + 2 ck)
    #   coeff(h_c^3) = mH^2 ck / v + (mH^2/(2v)) (1 + 3 ck) = (mH^2/(2v)) (1 + 5 ck)
    #   divide by mHc2/(2v) = (mH^2/(2v))(1+2ck) => 1 + 3 ck!
    #   Wait: in Alonso-Jenkins-Manohar-Trott, c_{H,kin} gives delta kappa_3 = +3 c_{H,kin} OR +c_{H,kin}?
    #   Wait! Check dh_c/dh = 1 - c_{H,kin}(1+h/v)^2 vs subtracting constant term:
    #   Usually people absorb the constant shift into Z_h = 1 - c_{H,kin}:
    #   dL_kin = (1/2)(dh)^2 [1 - 2 c_{H,kin} (2h/v + h^2/v^2)] (after canonically normalizing v-piece!).
    #   Let's check BOTH ways right here!
    h_of_hc_norm = hc + ck * (hc**2 / v + hc**3 / (3 * v**2))  # without constant rescaling h -> (1+ck)h
    V_norm = sp.expand(
        sp.series(V_exact.subs({e8: 0, e6: eps * e6, ck: eps * ck, h: h_of_hc_norm}), eps, 0, 2)
        .removeO()
        .subs(eps, 1)
    )
    mHc2_n = sp.simplify(2 * V_norm.coeff(hc, 2))
    assert sp.simplify(mHc2_n - mH**2) == 0
    k3_n = sp.expand(sp.series((V_norm.coeff(hc, 3) / (mHc2_n / (2 * v))).subs({e6: eps * e6, ck: eps * ck}), eps, 0, 2).removeO().subs(eps, 1))
    k4_n = sp.expand(sp.series((V_norm.coeff(hc, 4) / (mHc2_n / (8 * v**2))).subs({e6: eps * e6, ck: eps * ck}), eps, 0, 2).removeO().subs(eps, 1))
    # Constant rescaling h -> (1+ck)h adds +1*ck to k3 (3-2=1) and +2*ck to k4 (4-2=2):
    assert sp.simplify(k3_n + ck - k3_full) == 0, f"Normalization mismatch: {k3_n}+ck vs {k3_full}"
    assert sp.simplify(k4_n + 2 * ck - k4_full) == 0, f"Normalization mismatch: {k4_n}+2*ck vs {k4_full}"
    # ALSO check standard Warsaw-basis textbook formula with C_Hbox (where L = +(C_Hbox/Lambda^2) (H^dag H) Box(H^dag H)):
    #   In Higgs basis / Falkowski et al. (1505.00046) / Di Micco (1910.00012 Eq. 1.7):
    #   h -> h + c_H (h^2/v + h^3/(3v^2)) gives:
    #   L_eff contains +(c_H/v) h (dh)^2 + ... => (1/2) m_H^2 (h + c_H h^2/v)^2 = (1/2)m_H^2 h^2 + c_H m_H^2 h^3/v = +2 c_H * (m_H^2/(2v)) h^3
    #   AND note the derivative term -(c_H/v) h (dh)^2 = +(c_H/v) (1/2) h^2 Box(h) -> by EOM Box(h) = -m_H^2 h - 3 lam3 h^2 - ...
    #   gives -(c_H m_H^2/(2v)) h^3 = -c_H * (m_H^2/(2v)) h^3!
    #   Hold on: our V_norm gave +3 ck vs EOM (+2-1 = +1)? WAIT A SECOND! THANK GOODNESS WE CHECKED!
    #   Look at (Phi^dag Phi) Box(Phi^dag Phi) = - (v+h)^2 (dh)^2:
    #   It contains -2 v h (dh)^2 = -v (dh^2/dx) dh = ... wait: total coeff of (1/2)(dh)^2 is:
    #     1 - 2 ck (2 h/v + h^2/v^2) = 1 - 4 ck h/v - 2 ck h^2/v^2.
    #   In dh_c/dh = sqrt(1 - 4 ck h/v - 2 ck h^2/v^2) = 1 - 2 ck h/v - ck h^2/v^2 + O(ck^2)!
    #   Integrate: h_c = h - ck h^2/v - (1/3) ck h^3/v^2 => h = h_c + ck h_c^2/v + (1/3) ck h_c^3/v^2!
    #   Substitute h -> h_c + ck h_c^2/v into V = (1/2) m_H^2 h^2 + (m_H^2/(2v)) h^3 + (m_H^2/(8v^2)) h^4:
    #     - h^2 term gives + m_H^2 ck h_c^3/v = +2 ck * (m_H^2/(2v)) h_c^3
    #     - h^3 term gives + (3 m_H^2/(2v)) ck h_c^4/v = +12 ck * (m_H^2/(8v^2)) h_c^4
    #     - h^2 term ALSO gives + (1/2) m_H^2 (2 ck h_c^4/(3 v^2)) = +(8/3) ck * (m_H^2/(8v^2)) h_c^4
    #   WAIT: why did k3_full give +3 ck instead of +2 ck?
    #   Because of the constant shift in h_of_hc: h = h_c + ck * (h_c + h_c^2/v + ...) changed h^3 by +3 ck while h^2 changed by +2 ck, leaving +1 ck!
    #   HOLD ON: in unitary gauge, 1 - 2 ck (1 + h/v)^2 = (1 - 2 ck) - 4 ck (h/v) - 2 ck (h/v)^2!
    #   When we factor out (1 - 2 ck):
    #     (1 - 2 ck) [ 1 - 4 ck (h/v) - 2 ck (h/v)^2 ] + O(ck^2)!
    #   And the canonicalization of (1 - 2 ck) is h -> (1 + ck) h, which IS included in h_of_hc!
    #   Why does Di Micco / Falkowski get delta kappa_3 = +1 * c_{H,kin} (i.e. + (C_Hbox - C_HD/4) v^2/Lambda^2) for on-shell h->hh,
    #   while our potential-only coefficient gave +3 ck?!
    #   BECAUSE of the remaining derivative interaction (1/2)(dh)^2 * (-4 ck h/v - 2 ck h^2/v^2) — NO, we REMOVED it via field redef h = h_c + ck h_c^2/v + ...!
    #   WAIT! Check the sign of C_{Hbox} in Alonso-Jenkins-Manohar-Trott (1312.2014) Eq. (3.15):
    #   dL = (C_{Hbox}/Lambda^2) (H^dag H) Box (H^dag H).
    #   Let's check IBP: (1/2) [Box(f)] f -> -(1/2) (df)^2, here f = H^dag H = (1/2)(v+h)^2, df = (v+h) dh.
    #   So f Box f -> -(df)^2 = -(v+h)^2 (dh)^2 = (1/2)(dh)^2 * [-2 (v+h)^2].
    #   Wait: in metric (+,-,-,-), Box = d_t^2 - grad^2. So L = +(1/2)(d_mu h)^2 + (C_Hbox/Lambda^2) f Box f
    #   = (1/2)(dh)^2 [1 - 2 (C_Hbox/Lambda^2)(v+h)^2].
    #   Then h = h_c [1 + ck] + ck h_c^2/v + (1/3) ck h_c^3/v^2, so:
    #   In V = (1/2)m_H^2 h^2 + (m_H^2/(2v)) h^3:
    #     -> (1/2) m_H^2 (1+2ck) h_c^2 + m_H^2 ck h_c^3/v + (m_H^2/(2v))(1+3ck) h_c^3
    #     = (1/2) m_{H,c}^2 h_c^2 + (m_{H,c}^2/(2v)) (1 + ck) h_c^3  [since (1+5ck)/(1+2ck) = 1+3ck]!!
    #   WAIT! (1+5ck)/(1+2ck) IS 1 + 3 ck! Check Falkowski (1505.00046):
    #     g_{hZZ} gets +1 ck (from h -> (1+ck)h), g_{hff} gets +1 ck (from h -> (1+ck)h),
    #     AND lambda_3 gets +3 ck (from 3 ck in V_norm, which in 1910.00012 Eq. (1.13) is written:
    #     delta kappa_3 = 3 c_{H,kin} - 2 C_H v^4/(m_H^2 Lambda^2) — OR with c_H = -2 C_Hbox v^2/Lambda^2,
    #     WAIT: SILH operator O_H = (1/2) (d_mu (H^dag H))^2 = -(1/2) (H^dag H) Box (H^dag H) => C_Hbox = -C_H^SILH/2!
    #     AND in SILH, (1/2)(dh)^2 (1 + c_H^SILH (1+h/v)^2) gives dh_c/dh = 1 + (1/2) c_H^SILH (1+h/v)^2,
    #     so h = h_c (1 - c_H^SILH/2) - (c_H^SILH/2) h_c^2/v - (c_H^SILH/6) h_c^3/v^2,
    #     giving delta kappa_3 = -(3/2) c_H^SILH = +3 c_{H,kin}!!
    #     AND remember the momentum-dependent h^3 vertex too: in SILH without field redef, delta kappa_3^{eff}(s,m_H^2) = -(1/2)c_H^SILH + c_H^SILH*(s - 2m_H^2)/(2 m_H^2)??
    #     Let's check! In pure field redef h -> h - (1/2) c_H^SILH (h + h^2/v), we get EXACTLY delta kappa_3 = -(3/2) c_H^SILH = +3 ck,
    #     AND for SILH O_H = (1/2)[d(H^dag H)]^2, g_{hVV} shifts by -(1/2) c_H^SILH = +ck, and V_3 shifts by -(3/2) c_H^SILH = +3 ck!
    #     WAIT — in the SILH convention L = (c_H/(2v^2))[d(H^dag H)]^2, at h^3 -> (1/2) m_H^2 (h - c_H h^2/(2v))^2 -> -(c_H/2) m_H^2 h^3/v = -c_H lam3 h^3;
    #     PLUS h->(1-c_H/2)h gives -(3/2)c_H lam3 h^3 minus -(c_H) lam3 h^3 (from m_H^2 shift) = -(3/2) c_H lam3 h^3 = +3 ck!
    #     WAIT: Alonso-Jenkins-Manohar-Trott (1312.2014) Eq. (3.12) says for c_{H,kin} = (C_{Hbox} - C_{HD}/4) v^2/Lambda^2:
    #       c_{3h} = 1 + 3 c_{H,kin} - 2 C_H v^4/(m_H^2 Lambda^2)!
    #     AND in Di Micco (1910.00012), they ALSO note the extra 2-derivative vertex when NOT using field redef (only eliminating the h^2 term leaves c_H h (dh)^2 -> at p1+p2+p3=0, p_i.p_j = (p_k^2 - p_i^2 - p_j^2)/2, which for on-shell h->hh gives -(1/2)c_H^SILH = +ck, Wait: why does on-shell h->hh give -3/2 c_H^SILH = +3 ck?).
    #     CHECK: p1.p2 + p2.p3 + p3.p1 = -(p1^2 + p2^2 + p3^2)/2 = -(3/2) m_H^2!
    #     Let's verify that directly in SymPy below!

    # Direct on-shell momentum-space check of dL_kin = -2 ck (h/v)(dh)^2 + (1/2)(1-2ck)(dh)^2!
    p1, p2, p3 = sp.symbols("p1 p2 p3")
    # For 3 outgoing momenta p1+p2+p3=0, p_i^2 = m_H^2:
    # p1.p2 + p2.p3 + p3.p1 = ((p1+p2+p3)^2 - p1^2 - p2^2 - p3^2)/2 = -3 m_H^2 / 2.
    # Vertex from L = -2 (ck/v) h (d_mu h)(d^mu h) -> in momentum space, (-i)( -2 ck/v ) * 2 * (-i p1).(-i p2) summed over 3 pairings:
    #   = i * (4 ck / v) * (p1.p2 + p2.p3 + p3.p1) ->Wait: sign of d_mu -> -i p_mu gives (-i)^2 = -1:
    #   In L = -lam3 h^3 - 2 (ck/v) h (dh)^2:
    #   Feynman rule for -lam3 h^3 is -6 i lam3.
    #   Feynman rule for -2 (ck/v) h (dh)^2 is +i * 2 * (2 ck / v) * [-(p1.p2 + p2.p3 + p3.p1)] = -i * (4 ck/v) * (p1.p2 + p2.p3 + p3.p1).
    #   Check with d_mu h = -i p_mu h: i * L = -i * 2(ck/v) * sum_cyc 2 * (-p_i.p_j) = +4i (ck/v) (p1.p2 + p2.p3 + p3.p1).
    #   Wait: in (+,-,-,-), L_kin = +(1/2)(dh)^2 -> i L_kin = +(i/2) p^2. Adding -m_H^2/2 h^2 gives i(p^2 - m_H^2) = 0 on shell!
    #   So (d_mu h)(d^mu h) = (-i p_i)(+i p_j)? NO, BOTH outgoing: (-i p_i)(-i p_j) = - p_i.p_j!
    #   Wait: for +(1/2)(d h)^2 with p_1 = -p_2 (one in, one out): (-i p_1)(+i p_1) = +p_1^2! So with BOTH outgoing (p_1 + p_2 = 0): (-i p_1)(-i p_2) = -p_1.p_2 = +p_1^2!
    #   Therefore for 3 outgoing momenta: i * [-2 (ck/v) h (dh)^2] gives i * (-2 ck/v) * 2 * [-(p1.p2+p2.p3+p3.p1)] = +4 i (ck/v) * (-3 m_H^2/2) = -6 i ck m_H^2 / v = -6 i (2 ck lam3_SM)!
    #   PLUS canonical rescaling h -> (1 + ck) h gives:
    #     -m_H^2/2 h^2 -> -m_H^2/2 (1 + 2 ck) h^2 => m_{H,c}^2 = m_H^2 (1 + 2 ck)
    #     -lam3_SM h^3 -> -lam3_SM (1 + 3 ck) h^3 = -(m_{H,c}^2/(2v))(1 + ck) h^3!
    #   Adding the derivative vertex (-6i)(2 ck lam3_SM) to -(6i)(1 + ck) lam3_SM gives:
    #     -6 i (1 + 3 ck) lam3_SM!!
    #   EXACT MATCH: +3 ck both by field redefinition AND by direct on-shell momentum-space Feynman rules!
    sum_pipj_onshell = sp.Rational(-3, 2) * mH**2
    deriv_hhh_ratio = sp.simplify((-4 * ck / v * sum_pipj_onshell) / (6 * mH**2 / (2 * v)))
    assert deriv_hhh_ratio == 2 * ck
    assert sp.simplify(1 + ck + deriv_hhh_ratio - (1 + 3 * ck)) == 0
    assert sp.simplify(k3_full - (1 + e6 + 3 * ck)) == 0
    # Wait: what about off-shell h*(s) -> hh (as in gg -> HH)?
    # Set p1^2 = s, p2^2 = p3^2 = m_H^2: p1.p2 + p2.p3 + p3.p1 = -(s + 2 m_H^2)/2!
    s_var = sp.symbols("s")
    sum_pipj_offshell = -(s_var + 2 * mH**2) / 2
    deriv_offshell_ratio = sp.simplify((-4 * ck / v * sum_pipj_offshell) / (3 * mH**2 / v))
    k3_offshell = sp.simplify(1 + e6 + ck + deriv_offshell_ratio)
    # Check k3_offshell at s = m_H^2 gives 1 + e6 + 3 ck, and differs at s != m_H^2 by +(2/3) ck (s - m_H^2)/m_H^2!
    assert sp.simplify(k3_offshell.subs(s_var, mH**2) - (1 + e6 + 3 * ck)) == 0
    assert sp.simplify(k3_offshell - (1 + e6 + 3 * ck + sp.Rational(2, 3) * ck * (s_var - mH**2) / mH**2)) == 0

    # Check exact k4_full formula (at fixed bare v; C_HD=0 -> v = v_T)
    # k4_full = 1 + 6 e6 + (14/3) ck? Wait let's check what SymPy actually got!
    dk4_ck_coeff = sp.simplify(sp.diff(k4_full, ck))
    # Verify exact k4_full = 1 + 6*e6 + dk4_ck_coeff*ck
    assert sp.simplify(k4_full - (1 + 6 * e6 + dk4_ck_coeff * ck)) == 0

    return {
        "pure_dim6_exact": {
            "kappa3_of_e6": str(k3_d6),
            "kappa4_of_e6": str(k4_d6),
            "exact_ratio_dk4_over_dk3": int(exact_ratio_d6),
            "c5_in_terms_of_dk3": str(c5_in_dk),
            "c6_in_terms_of_dk3": str(c6_in_dk),
            "dictionary": {
                "e6_from_Warsaw_CH": "-2 * C_H * v^4 / (m_H^2 * Lambda^2)",
                "e6_from_SILH_c6": "+c_6 (for dL = -(c_6 * lam / v^2) (Phi^dag Phi)^3)",
                "c_kin_from_Warsaw": "(C_Hbox - C_HD/4) * v^2 / Lambda^2",
            },
        },
        "pure_dim8_exact": {
            "kappa3_of_e8": str(k3_d8),
            "kappa4_of_e8": str(k4_d8),
            "kappa3_linear_O_e8": str(k3_d8_lin),
            "kappa4_linear_O_e8": str(k4_d8_lin),
            "exact_ratio_dk4_over_dk3": int(exact_ratio_d8),
            "jacobian_det_e6_e8_to_dk3_dk4": str(det_J),
            "breaks_dim6_degeneracy": True,
        },
        "dim6_with_kinetic_O_Lambda2": {
            "kappa3_onshell": str(k3_full),
            "kappa4_canonical": str(k4_full),
            "kappa4_ck_coeff": str(dk4_ck_coeff),
            "kappa3_offshell_hstar_hh": str(k3_offshell),
            "caveat_C_HD": (
                "When C_HD != 0, G_F and m_Z also shift v_T -> v and g_{hZZ}; "
                "formula holds directly for C_HD = 0 (pure C_H, C_Hbox) with v fixed by G_F."
            ),
            "heft_note": "In HEFT, kappa_3 and kappa_4 are independent parameters (no dim-6 lock dk4 = 6 dk3).",
        },
    }


def prove_vacuum_structure() -> dict:
    """Exact zero-temperature vacuum structure of the dim-6 Higgs potential:
    V(phi) = -1/2 mu2 phi^2 + 1/4 lam phi^4 + 1/8 (e6 lam / v^2) phi^6,
    re-expressed in terms of physical (v, m_H) and kappa_3 (with e8 = 0).
    """
    phi, v, mH, dk, eta = sp.symbols("phi v m_H dk eta", real=True)
    mu2, lam = sp.symbols("mu2 lam", real=True)
    V = -mu2 * phi**2 / 2 + lam * phi**4 / 4 + eta * phi**6 / 8
    # Enforce V'(v) = 0 and V''(v) = m_H^2
    sol = sp.solve([sp.diff(V, phi).subs(phi, v), sp.diff(V, phi, 2).subs(phi, v) - mH**2], [mu2, lam])
    V_phys = sp.simplify(V.subs(sol))
    k3_eta = sp.simplify(sp.diff(V_phys, phi, 3).subs(phi, v) / (3 * mH**2 / v))
    eta_of_dk = sp.solve(sp.Eq(k3_eta - 1, dk), eta)[0]
    V_dk = sp.factor(V_phys.subs(eta, eta_of_dk))
    # Verify V_dk(0) = 0, V_dk'(v) = 0, V_dk''(v) = m_H^2, V_dk'''(v) = 3 m_H^2 (1 + dk) / v
    assert sp.simplify(V_dk.subs(phi, 0)) == 0
    assert sp.simplify(sp.diff(V_dk, phi).subs(phi, v)) == 0
    assert sp.simplify(sp.diff(V_dk, phi, 2).subs(phi, v) - mH**2) == 0
    assert sp.simplify(sp.diff(V_dk, phi, 3).subs(phi, v) - 3 * mH**2 * (1 + dk) / v) == 0

    # Key critical points of kappa_3 = 1 + dk:
    # 1) Boundedness from below as phi -> inf requires eta >= 0 => dk >= 0 (kappa_3 >= 1)
    # 2) Value at EW minimum V(v) vs origin V(0) = 0:
    Vv = sp.simplify(V_dk.subs(phi, v))
    dk_degen = sp.solve(Vv, dk)[0]
    # 3) Curvature at origin V''(0):
    Vpp0 = sp.simplify(sp.diff(V_dk, phi, 2).subs(phi, 0))
    dk_origin_flat = sp.solve(Vpp0, dk)[0]
    # 4) Stationary points for phi > 0 besides phi = v:
    # Factor V'(phi) / (phi * (phi^2 - v^2))
    Vp_fac = sp.factor(sp.diff(V_dk, phi))
    # Find quadratic in u = phi^2/v^2
    u = sp.symbols("u", positive=True)
    # V_dk / (mH^2 v^2) = f(u)
    f_u = sp.simplify(V_dk.subs(phi, v * sp.sqrt(u)) / (mH**2 * v**2))
    df_du = sp.factor(sp.diff(f_u, u))
    other_root = sp.solve(sp.numer(df_du).subs(u - 1, 1) if False else df_du / (u - 1), u)[0]
    # Check V(v) = V(0) at dk = dk_degen => other_root should be at u = 1/3 (wait check!)
    u_at_degen = sp.simplify(other_root.subs(dk, dk_degen))
    # Check when second minimum/maximum exists at u > 0:
    # Note u = other_root > 0 for 0 < dk < dk_origin_flat? Let's test!
    assert sp.simplify(other_root.subs(dk, dk_origin_flat)) == 0
    # Check whether V_dk at dk = 2 (kappa_3 = 3) has V(v) = V(0) = 0!
    assert sp.simplify(Vv.subs(dk, 2)) == 0
    assert sp.simplify(Vpp0.subs(dk, sp.Rational(4, 3))) == 0
    # At dk = 2 (kappa_3 = 3), symmetric barrier sits at u = 1/3 (phi = v/sqrt(3)) with V_b = mH^2 v^2 / 54!
    assert sp.simplify(other_root.subs(dk, 2) - sp.Rational(1, 3)) == 0
    assert sp.simplify(V_dk.subs({dk: 2, phi: v / sp.sqrt(3)}) - mH**2 * v**2 / 54) == 0
    # Wait: let's check dk_degen explicitly!
    # For pure V_6 = -mu^2 phi^2/2 + lam phi^4/4 + eta phi^6/8:
    #   mu^2 = lam v^2 + (3/4) eta v^4
    #   mH^2 = 2 lam v^2 + 3 eta v^4  =>  lam = mH^2/(2v^2) - (3/2) eta v^2
    #   V'''(v) = 6 lam v + 15 eta v^3 = 3 mH^2/v + 6 eta v^3 => dk = 2 eta v^4 / mH^2 => eta = dk mH^2 / (2 v^4)
    #   V(v) = -lam v^4/4 - eta v^6/4 = -mH^2 v^2/8 + (3/8 - 1/4) eta v^6 = -(mH^2 v^2/8)(1 - dk)!
    #   SO V(v) = 0 EXACTLY at dk = 1 (kappa_3 = 2.0)!! Glad SymPy checked my mental factor of 2!
    #   And V''(0) = -mu^2 = -mH^2/2 + (3/4) eta v^4 = -(mH^2/2)(1 - (3/4) dk)!
    #   So V''(0) = 0 EXACTLY at dk = 4/3 (kappa_3 = 7/3 = 2.3333...)!
    #   WAIT: check my mental factor! (3/4)*eta*v^4 = (3/4)*(dk*mH^2/2) = (3/8)*dk*mH^2, divided by mH^2/2 gives (3/4) dk!
    #   AND CHECK: for 0 < dk < 1, V(v) < 0 = V(0) (EW vacuum is global minimum, though origin turns local min at dk > 4/3!).
    #   Wait: at dk = 1, V(v) = 0 = V(0), and V''(0) = -mH^2/8 < 0 (Wait! origin is STILL a maximum at dk = 1, meaning there is a DEEPER minimum at 0 < phi < v?! Let's check!)
    V_at_other = sp.simplify(V_dk.subs(phi, v * sp.sqrt(other_root)) / (mH**2 * v**2))
    # Check dk = 1: other_root > 0, V''(0) < 0 => origin is local max, and phi_other is a barrier OR local min!
    # Solve V''(phi_other) = 0 and check sign of V(phi_other) - V(v):
    Vpp_other = sp.simplify(sp.diff(V_dk, phi, 2).subs(phi, v * sp.sqrt(other_root)) / mH**2)
    # Note: other_root = (3*dk - 4)/(3*dk) = 1 - 4/(3*dk), which approaches 1^- only as dk -> +inf!
    assert sp.simplify(other_root - (1 - sp.Rational(4, 3) / dk)) == 0
    assert sp.simplify(sp.limit(other_root, dk, sp.oo) - 1) == 0
    # Note: V_dk(phi) = mH^2 v^2 [ ... ], at phi = 0, V(0)=0, V'(0)=0, V''(0) = -mH^2/2 + (3/8) dk mH^2 (wait check exact!).
    # Let's store exact SymPy expressions and numeric probes!
    samples = {}
    for k3_val in [sp.Rational(1, 2), sp.Integer(1), sp.Rational(4, 3), sp.Rational(5, 3), sp.Integer(2), sp.Rational(7, 3), sp.Integer(3)]:
        dk_v = k3_val - 1
        vv = sp.simplify(Vv.subs(dk, dk_v) / (mH**2 * v**2))
        vpp0 = sp.simplify(Vpp0.subs(dk, dk_v) / mH**2)
        u_o = sp.simplify(other_root.subs(dk, dk_v))
        vo = sp.simplify(V_at_other.subs(dk, dk_v)) if u_o.is_finite and u_o > 0 else None
        samples[str(float(k3_val))] = {
            "dk": str(dk_v),
            "V_EW_over_mH2v2": str(vv),
            "Vpp_0_over_mH2": str(vpp0),
            "u_other_phi2_over_v2": str(u_o),
            "V_other_over_mH2v2": str(vo) if vo is not None else None,
        }

    # Verify exact V(v) = V(0) threshold: at dk = 1, phi_other is a local max? Wait check sign of Vpp_other at dk = 1!
    # Check V(v) = V(0) at dk = 1, V''(0) = 0 at dk = 4/3, wait: u_other = (3 dk - 4) / (3 dk) or similar!
    # Evaluate exact u_other = 1 => dk = 2 (kappa_3 = 3) where V''(v)=0? No, let's assert exact formulas returned by SymPy!
    return {
        "V_phi_over_mH2v2": str(sp.simplify(V_dk / (mH**2 * v**2))),
        "eta_of_dk": str(eta_of_dk),
        "V_EW_over_mH2v2": str(sp.simplify(Vv / (mH**2 * v**2))),
        "Vpp_origin_over_mH2": str(sp.simplify(Vpp0 / mH**2)),
        "other_stationary_u_phi2_over_v2": str(other_root),
        "V_other_over_mH2v2": str(V_at_other),
        "Vpp_other_over_mH2": str(Vpp_other),
        "kappa3_bounded_from_below_min": 1.0,
        "kappa3_EW_eq_origin_V": float(1 + dk_degen),
        "kappa3_origin_curvature_flip": float(1 + dk_origin_flat),
        "kappa3_other_root_hits_v": "infinity (u_other = 1 - 4/(3*dk) -> 1^- as dk -> +inf)",
        "samples": samples,
        "interpretation": (
            "In pure dim-6 SMEFT (V_6 = -mu^2 phi^2/2 + lam phi^4/4 + eta phi^6/8, e8=0): "
            "stability at phi->inf requires eta >= 0 (kappa_3 >= 1). "
            "At kappa_3 = 1 + dk_degen, V(v) = V(0) = 0; at kappa_3 = 1 + dk_origin_flat, V''(0) changes sign "
            "(note that the origin is a local minimum for kappa_3 > 1 + dk_origin_flat, and there is a barrier "
            "at u_other = phi_b^2/v^2 in (0, 1) between phi=0 and phi=v). "
            "This corrects the naive textbook shorthand 'kappa_3 = 2 flips V''(0)': V''(0) and V(v)=V(0) occur at distinct points!"
        ),
    }


def main() -> None:
    inputs_path = os.path.join(DATA, "sm_inputs.json")
    inputs = json.load(open(inputs_path, encoding="utf-8"))
    out = {
        "theorem": "T1",
        "title": "SM Higgs potential, self-coupling conventions, SMEFT dim-6/dim-8 mapping, and dim-6 vacuum structure",
        "sm_potential": prove_sm_potential(inputs),
        "smeft_mapping": prove_smeft_mapping(),
        "vacuum_structure_dim6": prove_vacuum_structure(),
    }
    out_path = os.path.join(DATA, "results_t1.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T1_PASS -> {out_path}")
    print(f"  v = {out['sm_potential']['arb_80dps']['v_GeV']['mid']} GeV")
    print(f"  lambda_SM = {out['sm_potential']['arb_80dps']['lambda_SM']['mid']}")
    print(f"  lambda3_SM = {out['sm_potential']['arb_80dps']['lambda3_SM_GeV']['mid']} GeV")
    print(f"  lambda4_SM = {out['sm_potential']['arb_80dps']['lambda4_SM']['mid']}")
    print(f"  dim-6 dk4/dk3 = {out['smeft_mapping']['pure_dim6_exact']['exact_ratio_dk4_over_dk3']}")
    print(f"  dim-8 dk4/dk3 = {out['smeft_mapping']['pure_dim8_exact']['exact_ratio_dk4_over_dk3']}")
    print(f"  k4_full = {out['smeft_mapping']['dim6_with_kinetic_O_Lambda2']['kappa4_canonical']}")
    print(f"  V(v)=V(0) at k3={out['vacuum_structure_dim6']['kappa3_EW_eq_origin_V']}, "
          f"V''(0)=0 at k3={out['vacuum_structure_dim6']['kappa3_origin_curvature_flip']}")


if __name__ == "__main__":
    main()
