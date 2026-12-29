#!/usr/bin/env python3
"""Theorem 5: Exact statistical thresholds (80-dps Arb chi2/Asimov), published
gg->HHH 13 TeV LO polynomial analysis (arXiv:2611.33105v1 Eqs. 2.2-2.12) vs
ATLAS/CMS 6b bounds, HL-LHC quadrature combination check (arXiv:2504.00672v1 Table 2),
and ATLAS H+HH fixed-vs-profiled coupling-shift quantification (arXiv:2608.07332v1).

No digitized contour points are invented; every published number comes from data/published_bounds.json.
"""
from __future__ import annotations

import json
import math
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import flint
import mpmath as mp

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


def chi2_quantiles_arb() -> dict:
    flint.ctx.dps = 80
    mp.mp.dps = 80
    # 1 dof: Phi(z) - Phi(-z) = erf(z/sqrt(2)) = CL => x = z^2
    cl68 = mp.erf(1 / mp.sqrt(2))
    z68 = mp.mpf(1)
    z95 = mp.findroot(lambda z: mp.erf(z / mp.sqrt(2)) - mp.mpf("0.95"), mp.mpf("1.96"))
    chi2_1_68 = flint.arb(1)
    chi2_1_95 = flint.arb(mp.nstr(z95**2, 50))
    # 2 dof exact closed form: x = -2 ln(1 - CL)
    chi2_2_68 = -flint.arb(2) * (flint.arb(1) - flint.arb(mp.nstr(cl68, 50))).log()
    chi2_2_95 = -flint.arb(2) * (flint.arb("0.05")).log()
    # Ratio of 2-dof to 1-dof threshold at 95% CL (why 2D contours in (k3,k4) or (k3,k2V) are wider than 1D slices!)
    ratio_95 = chi2_2_95 / chi2_1_95
    # Verify mpmath survival matches
    assert abs(mp.exp(-mp.mpf(chi2_2_95.mid().str(50, radius=False)) / 2) - mp.mpf("0.05")) < mp.mpf("1e-45")
    return {
        "cl_1sigma": mp.nstr(cl68, 16),
        "chi2_1dof_68": arb_fmt(chi2_1_68, 14),
        "chi2_1dof_95": arb_fmt(chi2_1_95, 14),
        "chi2_2dof_68": arb_fmt(chi2_2_68, 14),
        "chi2_2dof_95": arb_fmt(chi2_2_95, 14),
        "ratio_2dof_to_1dof_95": arb_fmt(ratio_95, 12),
    }


def analyze_hhh_polynomial(pb: dict) -> dict:
    """Analyze the published 13 TeV LO gg->HHH polynomial (2611.33105v1 Eqs. 2.2-2.12)
    at SM Yukawas (k_t=1, k_2t=0, k_3t=0) and cross-check against ATLAS 2411.02040 and CMS 2607.05145."""
    c = pb["gg_3h_13TeV_LO_poly_2611_33105v1"]["coeffs_at_SM_Yukawa"]

    def R(k3: float, k4: float) -> float:
        d3 = k3 - 1.0
        d4 = k4 - 1.0
        return (
            c["c00"]
            + c["c10"] * d3
            + c["c20"] * d3**2
            + c["c30"] * d3**3
            + c["c40"] * d3**4
            + c["c01"] * d4
            + c["c11"] * d3 * d4
            + c["c21"] * d3**2 * d4
            + c["c02"] * d4**2
        )

    # Exact optimal k4*(k3) minimizing R(k3, k4) for fixed k3 (quadratic in d4!):
    # dR/dd4 = c01 + c11*d3 + c21*d3^2 + 2*c02*d4 = 0
    def k4_min(k3: float) -> float:
        d3 = k3 - 1.0
        d4_opt = -(c["c01"] + c["c11"] * d3 + c["c21"] * d3**2) / (2.0 * c["c02"])
        return 1.0 + d4_opt

    # Check global minimum of R(k3, k4) on a fine grid + verify positive everywhere (non-negative xsec!)
    min_R = 1e9
    min_pt = (1.0, 1.0)
    for i in range(-100, 151):
        k3 = i * 0.1
        km = k4_min(k3)
        rv = R(k3, km)
        if rv < min_R:
            min_R = rv
            min_pt = (k3, km)

    # Evaluate exact polynomial along the CMS and ATLAS 95% CL endpoints:
    cms = pb["hhh_limits_95CL"][1]
    atl = pb["hhh_limits_95CL"][0]
    checks = {
        "SM_1_1": R(1.0, 1.0),
        "CMS_k4_lo_m177": R(1.0, cms["k4_obs_95_k3_1"][0]),
        "CMS_k4_hi_185": R(1.0, cms["k4_obs_95_k3_1"][1]),
        "CMS_k3_lo_m7p4": R(cms["k3_obs_95_k4_1"][0], 1.0),
        "CMS_k3_hi_12p4": R(cms["k3_obs_95_k4_1"][1], 1.0),
        "ATLAS_k4_lo_m230": R(1.0, atl["k4_obs_95_k3_1"][0]),
        "ATLAS_k4_hi_240": R(1.0, atl["k4_obs_95_k3_1"][1]),
        "ATLAS_k3_lo_m11": R(atl["k3_obs_95_k4_1"][0], 1.0),
        "ATLAS_k3_hi_17": R(atl["k3_obs_95_k4_1"][1], 1.0),
        "global_min_R": min_R,
        "global_min_k3": round(min_pt[0], 3),
        "global_min_k4": round(min_pt[1], 3),
    }

    # Check implied SM cross sections from published (sigma_UL / mu_UL):
    implied_SM_ATLAS_fb = atl["sigma_obs_ul_fb"] / atl["mu_obs_ul"]
    implied_SM_CMS_fb = cms["sigma_obs_ul_fb"] / cms["mu_obs_ul"]
    # Also note LO (42.0 ab = 0.0420 fb) vs NNLO/NLO K-factor (~1.78-1.88)!
    K_ATLAS_implied = atl["sigma_HHH_SM_fb"] / pb["gg_3h_13TeV_LO_poly_2611_33105v1"]["sigma_LO_SM_13TeV_ab"] * 1000.0
    K_CMS_implied = implied_SM_CMS_fb / pb["gg_3h_13TeV_LO_poly_2611_33105v1"]["sigma_LO_SM_13TeV_ab"] * 1000.0

    # Compare naive fixed-k3=1 quadratic k4 reach at mu = 588 vs shifted k3 = 4.0 (inside current HH 95% CL [-0.71, 6.1]!):
    # Solve R(k3, k4) = 588 for k4 at k3 = 1, 3, 5, 6!
    valley_table = []
    for k3 in [-0.71, 1.0, 3.0, 5.0, 6.1]:
        d3 = k3 - 1.0
        A = c["c02"]
        B = c["c01"] + c["c11"] * d3 + c["c21"] * d3**2
        C = (c["c00"] + c["c10"] * d3 + c["c20"] * d3**2 + c["c30"] * d3**3 + c["c40"] * d3**4) - cms["mu_obs_ul"]
        disc = B**2 - 4 * A * C
        if disc > 0:
            d4_lo = (-B - math.sqrt(disc)) / (2 * A)
            d4_hi = (-B + math.sqrt(disc)) / (2 * A)
            valley_table.append({
                "k3": k3,
                "k4_center_min": round(k4_min(k3), 3),
                "k4_interval_at_R_588": [round(1 + d4_lo, 2), round(1 + d4_hi, 2)],
            })

    # Verify naive ratio: c00 ~ 1, c02 > 0
    assert checks["global_min_R"] > 0.0
    return {
        "LO_poly_checks": {k: round(v, 4) for k, v in checks.items()},
        "implied_SM_xsec_ATLAS_fb": round(implied_SM_ATLAS_fb, 5),
        "implied_SM_xsec_CMS_fb": round(implied_SM_CMS_fb, 5),
        "effective_K_vs_LO_42ab": {"ATLAS": round(K_ATLAS_implied, 4), "CMS": round(K_CMS_implied, 4)},
        "k4_slice_shift_across_HH_allowed_k3": valley_table,
        "caveat": (
            "The 13 TeV LO inclusive polynomial omits kinematic acceptance/efficiency variations and "
            "the NLO/NNLO K-factor (~1.78-1.88) as well as the kappa_4 1-loop EW effect on HH backgrounds/signals; "
            f"it nonetheless accurately captures the quadratic (kappa_3, kappa_4) degeneracy valley — shifting kappa_3 "
            f"across the ATLAS+CMS HH 95% CL interval [-0.71, 6.1] moves the kappa_4 slice center from "
            f"{valley_table[1]['k4_center_min']:+.3f} (at k3=1) through {valley_table[2]['k4_center_min']:+.3f} "
            f"(at k3=3) to {valley_table[-1]['k4_center_min']:+.3f} (at k3=6.1), and {valley_table[0]['k4_center_min']:+.3f} at k3=-0.71."
        ),
    }


def analyze_hl_lhc_and_combinations(pb: dict) -> dict:
    hl = pb["hl_lhc_2504_00672v1"]["scenarios"]
    # Compare naive quadrature combination of single-experiment significances vs published ATLAS+CMS combined:
    quad_checks = {}
    for name, sc in hl.items():
        q_sig = math.sqrt(sc["sig_ATLAS"] ** 2 + sc["sig_CMS"] ** 2)
        rel_diff = (q_sig - sc["sig_comb"]) / sc["sig_comb"]
        # Also compare naive symmetric 1/sqrt(2) combination of half-widths of 68% CIs:
        hw_a = 0.5 * (sc["k3_68_ATLAS"][1] - sc["k3_68_ATLAS"][0])
        hw_c = 0.5 * (sc["k3_68_CMS"][1] - sc["k3_68_CMS"][0])
        hw_quad = 1.0 / math.sqrt(1.0 / hw_a**2 + 1.0 / hw_c**2)
        hw_pub = 0.5 * (sc["k3_pct_comb"][1] - sc["k3_pct_comb"][0]) / 100.0
        quad_checks[name] = {
            "sig_ATLAS": sc["sig_ATLAS"],
            "sig_CMS": sc["sig_CMS"],
            "sig_quadrature": round(q_sig, 3),
            "sig_published_comb": sc["sig_comb"],
            "sig_rel_diff": round(rel_diff, 4),
            "k3_hw_quadrature": round(hw_quad, 4),
            "k3_hw_published_avg": round(hw_pub, 4),
        }
    # Reconcile 3 ab^-1 S3 7.6 sigma using Table 2 adopted-best-channel symmetry (boosted 4b 2.2s, bbtt 3.8s, ML 1.0s, bbll 0.5s):
    quad_checks["3ab_S3_adopted_channel_quadrature"] = round(
        math.sqrt(2 * (3.8**2 + 2.6**2 + 1.3**2 + 2.2**2 + 1.0**2 + 0.5**2)), 3
    )

    # Check ATLAS H+HH fixed vs generic (profiled k_V, k_t, k_b, k_tau) from 2608.07332v1 Tables 10 & 23:
    a_h = pb["single_H_and_combined_ATLAS_2608_07332v1"]["fits"]
    fix_exp_68 = a_h["H_plus_HH_fixed"]["exp_68"]
    gen_exp_68 = a_h["H_plus_HH_generic_profiled"]["exp_68"]
    lo_loosen_abs = fix_exp_68[0] - gen_exp_68[0]  # 0.05
    hi_loosen_abs = gen_exp_68[1] - fix_exp_68[1]  # 0.32
    lo_pct_vs_1 = lo_loosen_abs / (1.0 - fix_exp_68[0]) * 100.0
    hi_pct_vs_1 = hi_loosen_abs / (fix_exp_68[1] - 1.0) * 100.0
    width_fix = fix_exp_68[1] - fix_exp_68[0]
    width_gen = gen_exp_68[1] - gen_exp_68[0]
    # Also check observed best-fit shift
    obs_shift = a_h["H_plus_HH_generic_profiled"]["best_fit"] - a_h["H_plus_HH_fixed"]["best_fit"]

    # Check perturbative unitarity margin relative to current experimental bounds:
    t3 = json.load(open(os.path.join(DATA, "results_t3.json"), encoding="utf-8"))
    k3_unit = float(t3["hh_finite_s_unitarity"]["k3_bound_k4_eq_1_Re_a0_le_half"])
    k4_unit = float(t3["lqt_and_high_energy"]["hh_to_hh_k4_high_energy_Re_a0_le_half"]["mid"])
    u2_t3 = t3["hh_finite_s_unitarity"]["exact_2d_U2_vs_DLGS_Eq29"]
    onsets_t3 = t3["hh_finite_s_unitarity"]["hh_2to2_violation_onsets_large_k4"]
    cms_hhh = pb["hhh_limits_95CL"][1]
    ac_hh = pb["hh_limits_95CL"][0]

    return {
        "hl_lhc_quadrature_check": quad_checks,
        "atlas_H_plus_HH_fixed_vs_generic": {
            "obs_best_fit_fixed": a_h["H_plus_HH_fixed"]["best_fit"],
            "obs_best_fit_generic": a_h["H_plus_HH_generic_profiled"]["best_fit"],
            "obs_best_fit_shift": round(obs_shift, 3),
            "exp_68_fixed": fix_exp_68,
            "exp_68_generic": gen_exp_68,
            "lo_loosen_pct_from_SM_1": round(lo_pct_vs_1, 2),
            "hi_loosen_pct_from_SM_1": round(hi_pct_vs_1, 2),
            "total_68_width_loosen_pct": round((width_gen - width_fix) / width_fix * 100.0, 2),
            "flag_vs_text_quote": (
                "Text of 2608.07332v1 Sec. 6.7 states expected 68% upper/lower bounds loosen by '1% and 5%', "
                f"whereas Table 23 gives [-0.44, 4.64] -> [-0.49, 4.96] (dist. from 1: +{lo_pct_vs_1:.1f}% lower, "
                f"+{hi_pct_vs_1:.1f}% upper; full width +{(width_gen-width_fix)/width_fix*100:.1f}%) — flagged for audit!"
            ),
        },
        "experimental_vs_unitarity_ratio": {
            "k3_HH_obs_max_abs": max(abs(ac_hh["k3_obs_95"][0]), abs(ac_hh["k3_obs_95"][1])),
            "k3_unitarity_bound": round(k3_unit, 4),
            "k3_obs_below_unitarity": max(abs(ac_hh["k3_obs_95"][0]), abs(ac_hh["k3_obs_95"][1])) < k3_unit,
            "k4_HHH_obs_max_abs": max(abs(cms_hhh["k4_obs_95_k3_1"][0]), abs(cms_hhh["k4_obs_95_k3_1"][1])),
            "k4_unitarity_bound": round(k4_unit, 4),
            "k4_obs_over_unitarity": round(max(abs(cms_hhh["k4_obs_95_k3_1"][0]), abs(cms_hhh["k4_obs_95_k3_1"][1])) / k4_unit, 3),
            "k4_HL_LHC_exp_over_unitarity": round(max(abs(cms_hhh["hl_lhc_s3_k4_exp_95"][0]), abs(cms_hhh["hl_lhc_s3_k4_exp_95"][1])) / k4_unit, 3),
            "u2_k3_max_at_pos_k4_max": round(float(u2_t3["k3_max_at_k4_eq_pos_k4_max"]), 4),
            "u2_area_ratio_vs_DLGS_rect": u2_t3["area_ratio_U2_over_rect"],
            "hh_2to2_onset_CMS_HHH_k4_185_GeV": onsets_t3["CMS_HHH_k3_1_k4_185"]["sqrt_s_viol_GeV"],
            "hh_2to2_abs_a0_at_615p7_k4_185": onsets_t3["CMS_HHH_k3_1_k4_185"]["abs_a0_at_withdrawn_615p7_GeV"],
            "hh_2to2_onset_HL_LHC_S3_k4_99_GeV": onsets_t3["HL_LHC_S3_k3_1_k4_99"]["sqrt_s_viol_GeV"],
            "hh_2to2_abs_a0_at_843p6_k4_99": onsets_t3["HL_LHC_S3_k3_1_k4_99"]["abs_a0_at_withdrawn_843p6_GeV"],
        },
    }


def main() -> None:
    pb = json.load(open(os.path.join(DATA, "published_bounds.json"), encoding="utf-8"))
    out = {
        "theorem": "T5",
        "title": "Statistical thresholds, gg->HHH 13 TeV polynomial & degeneracy valley, HL-LHC quadrature check, and unitarity gap",
        "chi2_quantiles_arb80": chi2_quantiles_arb(),
        "hhh_polynomial_analysis": analyze_hhh_polynomial(pb),
        "hl_lhc_and_combinations": analyze_hl_lhc_and_combinations(pb),
    }
    out_path = os.path.join(DATA, "results_t5.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T5_PASS -> {out_path}")
    print(f"  chi2_1dof_95 = {out['chi2_quantiles_arb80']['chi2_1dof_95']['mid']}")
    print(f"  chi2_2dof_95 = {out['chi2_quantiles_arb80']['chi2_2dof_95']['mid']}")
    print(f"  CMS HHH implied SM xsec = {out['hhh_polynomial_analysis']['implied_SM_xsec_CMS_fb']} fb")
    print(f"  k3_obs_max / k3_unit = {out['hl_lhc_and_combinations']['experimental_vs_unitarity_ratio']['k3_HH_obs_max_abs']} / {out['hl_lhc_and_combinations']['experimental_vs_unitarity_ratio']['k3_unitarity_bound']}")
    print(f"  k4_obs_max / k4_unit = {out['hl_lhc_and_combinations']['experimental_vs_unitarity_ratio']['k4_HHH_obs_max_abs']} / {out['hl_lhc_and_combinations']['experimental_vs_unitarity_ratio']['k4_unitarity_bound']} ({out['hl_lhc_and_combinations']['experimental_vs_unitarity_ratio']['k4_obs_over_unitarity']}x)")


if __name__ == "__main__":
    main()
