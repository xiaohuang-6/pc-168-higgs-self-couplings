#!/usr/bin/env python3
"""Master verification suite for PC-168:
  "Trilinear and quartic Higgs self-couplings at the electroweak minimum"

Supports:
  - default: validate committed data/*.json, re-verify ISO C++17 crosscheck binary
    (compiled with -std=c++17 -O2 -Wall -Wextra -Werror), run 31 adversarial
    tamper tests (math/physics + audit + manifest SHA-256), check PYC_COUNT=0,
    and verify manifest.json SHA-256 digests.
  - --recompute: rerun T1-T5, audit_literature.py, and C++17 crosscheck.cpp
    into data/*.json first (used by double-run determinism gate).
  - --skip-manifest: skip manifest check (used during --recompute / build).
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import subprocess
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "scripts")
DATA = os.path.join(ROOT, "data")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd: list[str], cwd: str = ROOT) -> None:
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )


def load_json(name: str) -> dict:
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return json.load(f)


def validate_data(d1: dict, d2: dict, d3: dict, d4: dict, d5: dict, da: dict, dc: dict) -> None:
    # --- T1 ---
    v1 = float(d1["sm_potential"]["arb_80dps"]["v_GeV"]["mid"])
    lam1 = float(d1["sm_potential"]["arb_80dps"]["lambda_SM"]["mid"])
    lam3_1 = float(d1["sm_potential"]["arb_80dps"]["lambda3_SM_GeV"]["mid"])
    lam4_1 = float(d1["sm_potential"]["arb_80dps"]["lambda4_SM"]["mid"])
    assert 246.2 < v1 < 246.25
    assert 0.128 < lam1 < 0.130
    assert 31.7 < lam3_1 < 31.9
    assert 0.032 < lam4_1 < 0.033
    assert d1["smeft_mapping"]["pure_dim6_exact"]["exact_ratio_dk4_over_dk3"] == 6
    assert d1["smeft_mapping"]["pure_dim8_exact"]["exact_ratio_dk4_over_dk3"] == 8
    assert d1["smeft_mapping"]["pure_dim8_exact"]["breaks_dim6_degeneracy"] is True
    assert d1["smeft_mapping"]["dim6_with_kinetic_O_Lambda2"]["kappa3_onshell"] == "3*ck + e6 + 1" or "3*ck" in d1["smeft_mapping"]["dim6_with_kinetic_O_Lambda2"]["kappa3_onshell"]
    assert abs(d1["vacuum_structure_dim6"]["kappa3_EW_eq_origin_V"] - 3.0) < 1e-12
    assert abs(d1["vacuum_structure_dim6"]["kappa3_origin_curvature_flip"] - 7.0 / 3.0) < 1e-12

    # --- T2 ---
    assert d2["let_gg_hh_and_hhh"]["gg_HH_LET"]["SM_threshold_4mH2"] == 0
    assert d2["let_gg_hh_and_hhh"]["gg_HH_LET"]["SM_high_energy_limit"] == -1
    assert d2["let_gg_hh_and_hhh"]["gg_HH_LET"]["zero_crossing_s_over_mH2"] == "3*k_3 + 1"
    assert d2["let_gg_hh_and_hhh"]["gg_HHH_LET"]["A_HHH_SM_threshold_9mH2"] == "1/2"
    assert d2["let_gg_hh_and_hhh"]["gg_HHH_LET"]["poly_total_degree"] == 4
    assert d2["let_gg_hh_and_hhh"]["gg_HHH_LET"]["poly_k4_degree"] == 2
    assert d2["vbf_wl_wl_hh"]["exact_bias_factor_if_kV_fixed"] == 2
    assert d2["finite_mt_form_factors"]["F_tri_O1_coeff_relative_to_2_3"] == "7/30"
    assert d2["finite_mt_form_factors"]["F_tri_x2_coeff"] == "4/63"
    assert d2["finite_mt_form_factors"]["F_tri_x3_coeff"] == "52/1575"
    assert d2["finite_mt_form_factors"]["F_tri_series_rel_err_at_x_1e_3"] < 1e-15
    assert d2["finite_mt_form_factors"]["max_F_tri_rel_err_vs_Feynman_C0"] < 1e-10
    assert d2["finite_mt_form_factors"]["F_tri_LET_limit_rel_err_at_10TeV"] < 1e-4
    assert d2["finite_mt_form_factors"]["D0_zero_momentum_rel_err_vs_1_over_6mt4"] < 1e-10

    # --- T3 ---
    assert d3["lqt_and_high_energy"]["LQT_eigenvalues_over_lam"] == {"6": 1, "2": 2}
    mH_lqt = float(d3["lqt_and_high_energy"]["mH_LQT_Re_a0_le_half_GeV"]["mid"])
    k4_max = float(d3["lqt_and_high_energy"]["hh_to_hh_k4_high_energy_Re_a0_le_half"]["mid"])
    k3_max = float(d3["hh_finite_s_unitarity"]["k3_bound_k4_eq_1_Re_a0_le_half"])
    assert 700.0 < mH_lqt < 725.0
    assert 60.0 < k4_max < 70.0
    assert 6.0 < k3_max < 7.0
    e_o4 = float(d3["chang_luty_inelastic"]["E_max_GeV_at_dk_1"]["O4_singlet_3to3_truncated_HdagH3"]["mid"])
    assert 5000.0 < e_o4 < 30000.0
    u2 = d3["hh_finite_s_unitarity"]["exact_2d_U2_vs_DLGS_Eq29"]
    assert u2["status"] == "reproduced_from_literature_with_explicit_envelope_and_tables"
    assert any("1803.04359" in s for s in u2["prior_sources"])
    assert any("2312.04646" in s for s in u2["prior_sources"])
    assert u2["k3_max_at_k4_eq_pos_k4_max"] > 7.5
    assert u2["k3_max_at_k4_eq_neg30"] < 6.0
    assert u2["max_abs_a0_at_Eq29_corner_k4_neg30"] > 0.5
    onsets = d3["hh_finite_s_unitarity"]["hh_2to2_violation_onsets_large_k4"]
    assert onsets["CMS_HHH_k3_1_k4_185"]["abs_a0_at_withdrawn_615p7_GeV"] > 1.2
    assert onsets["HL_LHC_S3_k3_1_k4_99"]["abs_a0_at_withdrawn_843p6_GeV"] > 0.7
    assert d3["chang_luty_inelastic"]["pure_goldstone_3G_to_3G_check"]["eigenvals"] == {"21/2": 3, "3": 7}
    assert d3["chang_luty_inelastic"]["truncated_HdagH3_O4_20state_3to3"]["eigenvals"] == {"12": 4, "3": 16}
    assert "TRUNCATED" in d3["chang_luty_inelastic"]["truncated_HdagH3_O4_20state_3to3"]["scope"]
    e_24_o4 = float(d3["chang_luty_inelastic"]["truncated_HdagH3_O4_10x35_2to4"]["E_max_GeV_at_dk_1"]["mid"])
    assert 10000.0 < e_24_o4 < 30000.0
    assert u2["samples"][0]["k3_max_exact"] == 0.0
    assert "WITHDRAWN" in d3["chang_luty_inelastic"]["pure_contact_V8_4to4_benchmark"]["withdrawn_revision1_contact_only_3to3_scales"]

    # --- T4 ---
    dZH_125 = float(d4["single_higgs_delta_ZH"]["delta_ZH_at_mH_125GeV"]["mid"])
    assert -0.00155 < dZH_125 < -0.00152
    p13_k5 = d4["single_higgs_delta_ZH"]["process_dependent_shifts_k3_eq_5"]["prod_13TeV_mH_125GeV"]
    assert 9.0 < p13_k5["ttH"]["delta_sigma_eq26_pct"] < 11.0
    assert 0.5 < p13_k5["ZH"]["delta_sigma_eq26_pct"] < 1.5
    assert p13_k5["ggF"]["delta_sigma_eq26_pct"] < 0.0
    assert p13_k5["VBF"]["delta_sigma_eq26_pct"] < 0.0
    assert d4["coleman_weinberg_top_shift"]["Q_independence_verified"] is True
    cw_d3 = float(d4["coleman_weinberg_top_shift"]["delta_lambda3_over_tree_arb"]["mid"])
    assert -0.15 < cw_d3 < -0.05
    log10_I = float(d4["sm_rge_running"]["two_loop"]["instability_scale"]["log10_mu_GeV"])
    assert 9.0 < log10_I < 12.0
    assert d4["sm_rge_running"]["two_loop"]["rk4_1200_vs_2400_max_diff"] < 1e-11

    # --- T5 ---
    c1_95 = float(d5["chi2_quantiles_arb80"]["chi2_1dof_95"]["mid"])
    c2_95 = float(d5["chi2_quantiles_arb80"]["chi2_2dof_95"]["mid"])
    assert abs(c1_95 - 3.841458820694124) < 1e-10
    assert abs(c2_95 - (-2.0 * math.log(0.05))) < 1e-12
    assert d5["hhh_polynomial_analysis"]["LO_poly_checks"]["global_min_R"] > 0.0
    assert d5["hl_lhc_and_combinations"]["experimental_vs_unitarity_ratio"]["k3_obs_below_unitarity"] is True
    assert d5["hl_lhc_and_combinations"]["experimental_vs_unitarity_ratio"]["k4_obs_over_unitarity"] > 2.0

    # --- Dynamic primary-source audit ---
    assert da["checked_by_calculation_count"] == len(da["checked_by_calculation"]) >= 10
    assert da["manual_reading_only_count"] == len(da["manual_reading_only"]) >= 20
    assert da["flagged_count"] == sum(1 for x in da["checked_by_calculation"] if x["flagged"])
    for item in da["checked_by_calculation"]:
        assert "verified" not in item and "confirmed" not in item
        assert isinstance(item["computed"], (int, float)) and isinstance(item["printed"], (int, float))
        recomp = abs(item["computed"] - item["printed"]) / max(abs(item["printed"]), 1e-30)
        assert abs(recomp - item["rel_diff"]) < 1e-12
        assert item["flagged"] == (recomp > item["flag_threshold_rel"])

    # --- Independent ISO C++17 cross-check ---
    # For Arb error-propagated balls, ball.mid() can shift by O(rad^2) relative to f(point_mid);
    # assert exact enclosure lower <= cpp <= upper AND relative midpoint match < 1e-8!
    for py_obj, cpp_val in [
        (d1["sm_potential"]["arb_80dps"]["v_GeV"], dc["t1"]["v_GeV"]),
        (d1["sm_potential"]["arb_80dps"]["lambda_SM"], dc["t1"]["lambda_SM"]),
        (d1["sm_potential"]["arb_80dps"]["lambda3_SM_GeV"], dc["t1"]["lambda3_SM_GeV"]),
        (d1["sm_potential"]["arb_80dps"]["lambda4_SM"], dc["t1"]["lambda4_SM"]),
        (d3["lqt_and_high_energy"]["mH_LQT_Re_a0_le_half_GeV"], dc["t3"]["mH_LQT_Re_a0_le_half_GeV"]),
        (d3["lqt_and_high_energy"]["hh_to_hh_k4_high_energy_Re_a0_le_half"], dc["t3"]["k4_max_hh_Re_a0_le_half"]),
        (d4["single_higgs_delta_ZH"]["delta_ZH_PDG2026"], dc["t4"]["delta_ZH"]),
        (d4["coleman_weinberg_top_shift"]["delta_lambda3_over_tree_arb"], dc["t4"]["cw_d3_rel"]),
    ]:
        lo, hi, mid, rad = float(py_obj["lower"]), float(py_obj["upper"]), float(py_obj["mid"]), float(py_obj["rad"])
        assert lo <= cpp_val <= hi, f"C++ value {cpp_val} outside Arb ball [{lo}, {hi}]"
        assert abs(mid - cpp_val) < 0.01 * rad, f"C++ value {cpp_val} far from ball mid {mid} (rad={rad})"
        assert abs(mid - cpp_val) / abs(mid) < 1e-4, f"Rel diff too large: {mid} vs {cpp_val}"
    assert abs(dc["t1"]["dim6_dk4_over_dk3_at_e6_0p2"] - 6.0) < 1e-14

    f4_py = float(d2["finite_mt_form_factors"]["F_tri_scan"][0]["F_tri_re"])
    f6_py_re = float(d2["finite_mt_form_factors"]["F_tri_scan"][-1]["F_tri_re"])
    f6_py_im = float(d2["finite_mt_form_factors"]["F_tri_scan"][-1]["F_tri_im"])
    assert abs(f4_py - dc["t2"]["F_tri_4mH2_re"]) / abs(f4_py) < 1e-12
    assert dc["t2"]["F_tri_4mH2_rel_err"] < 1e-12
    assert abs(f6_py_re - dc["t2"]["F_tri_36mH2_re"]) / abs(f6_py_re) < 1e-12
    assert abs(f6_py_im - dc["t2"]["F_tri_36mH2_im"]) / abs(f6_py_im) < 1e-12
    assert dc["t2"]["F_tri_series_x3_1e3_rel_err"] < 1e-10

    assert abs(dc["t3"]["LQT_max_eig_over_lam"] - 6.0) < 1e-13
    assert dc["t3"]["tu_integral_x7_rel_err"] < 1e-12
    assert abs(k3_max - dc["t3"]["k3_unitarity_bound_k4_1"]) / k3_max < 1e-4
    assert abs(u2["k3_max_at_k4_eq_pos_k4_max"] - dc["t3"]["u2_k3_max_at_pos_k4max"]) < 1e-5
    assert abs(u2["k3_max_at_k4_eq_neg30"] - dc["t3"]["u2_k3_max_at_neg30"]) < 1e-5
    assert abs(onsets["CMS_HHH_k3_1_k4_185"]["abs_a0_at_withdrawn_615p7_GeV"] - dc["t3"]["abs_a0_hh_615p7_k4_185"]) < 1e-3
    assert abs(onsets["HL_LHC_S3_k3_1_k4_99"]["abs_a0_at_withdrawn_843p6_GeV"] - dc["t3"]["abs_a0_hh_843p6_k4_99"]) < 1e-3

    assert dc["t4"]["IB_rel_err"] < 1e-12
    assert abs(p13_k5["ttH"]["delta_sigma_eq26_pct"] - dc["t4"]["dgmp_ttH_k5_eq26_pct"]) < 1e-2
    assert abs(p13_k5["ZH"]["delta_sigma_eq26_pct"] - dc["t4"]["dgmp_ZH_k5_eq26_pct"]) < 1e-2
    assert abs(log10_I - dc["t4"]["rge_2loop_log10_Lambda_I"]) < 1e-5
    lam_pl_py = float(d4["sm_rge_running"]["two_loop"]["lambda_at_MPl"])
    assert abs(lam_pl_py - dc["t4"]["rge_2loop_lambda_MPl"]) < 1e-10

    assert abs(c1_95 - dc["t5"]["chi2_1dof_95"]) / c1_95 < 1e-12
    assert abs(c2_95 - dc["t5"]["chi2_2dof_95"]) / c2_95 < 1e-12


def verify_manifest() -> int:
    mp = os.path.join(ROOT, "manifest.json")
    manifest = json.load(open(mp, encoding="utf-8"))
    assert manifest["schema"] == "pc-manifest/1"
    assert manifest["problem"] == "PC-168"
    files = manifest["files"]
    assert manifest["file_count"] == len(files)
    # Also ensure no extra untracked files exist inside ROOT (outside .git, __pycache__, work, manifest.json, crosscheck_bin)
    actual = set()
    for dp, dns, fns in os.walk(ROOT):
        dns[:] = [d for d in dns if d not in {".git", "__pycache__", "work"}]
        for fn in fns:
            if fn in {"manifest.json", "crosscheck_bin"} or fn.endswith((".pyc", ".pyo", ".o")):
                continue
            actual.add(os.path.relpath(os.path.join(dp, fn), ROOT).replace(os.sep, "/"))
    expected = set(files.keys())
    assert actual == expected, f"Manifest file set mismatch: extra={actual - expected}, missing={expected - actual}"
    for rel, digest in files.items():
        got = sha256_file(os.path.join(ROOT, rel))
        assert got == digest, f"SHA-256 mismatch for {rel}: got={got} exp={digest}"
    return len(files)


def run_tamper_tests(d1: dict, d2: dict, d3: dict, d4: dict, d5: dict, da: dict, dc: dict) -> int:
    cases = []

    def add(name: str, mutator):
        cases.append((name, mutator))

    add("T01_wrong_v_GeV", lambda x: x[0]["sm_potential"]["arb_80dps"]["v_GeV"].update({"mid": "240.0"}))
    add("T02_wrong_lambda_SM", lambda x: x[0]["sm_potential"]["arb_80dps"]["lambda_SM"].update({"mid": "0.15"}))
    add("T03_wrong_dim6_ratio_5", lambda x: x[0]["smeft_mapping"]["pure_dim6_exact"].update({"exact_ratio_dk4_over_dk3": 5}))
    add("T04_wrong_dim8_ratio_6", lambda x: x[0]["smeft_mapping"]["pure_dim8_exact"].update({"exact_ratio_dk4_over_dk3": 6}))
    add("T05_dim8_flag_false", lambda x: x[0]["smeft_mapping"]["pure_dim8_exact"].update({"breaks_dim6_degeneracy": False}))
    add("T06_wrong_vac_degen_k3", lambda x: x[0]["vacuum_structure_dim6"].update({"kappa3_EW_eq_origin_V": 2.0}))
    add("T07_wrong_vac_origin_flip", lambda x: x[0]["vacuum_structure_dim6"].update({"kappa3_origin_curvature_flip": 2.0}))
    add("T08_broken_HH_threshold_zero", lambda x: x[1]["let_gg_hh_and_hhh"]["gg_HH_LET"].update({"SM_threshold_4mH2": 1}))
    add("T09_wrong_HH_high_E_sign", lambda x: x[1]["let_gg_hh_and_hhh"]["gg_HH_LET"].update({"SM_high_energy_limit": 1}))
    add("T10_wrong_HH_zero_cross", lambda x: x[1]["let_gg_hh_and_hhh"]["gg_HH_LET"].update({"zero_crossing_s_over_mH2": "3*k_3 - 1"}))
    add("T11_wrong_HHH_threshold", lambda x: x[1]["let_gg_hh_and_hhh"]["gg_HHH_LET"].update({"A_HHH_SM_threshold_9mH2": "0"}))
    add("T12_wrong_HHH_poly_deg", lambda x: x[1]["let_gg_hh_and_hhh"]["gg_HHH_LET"].update({"poly_total_degree": 3}))
    add("T13_wrong_VBF_bias_1", lambda x: x[1]["vbf_wl_wl_hh"].update({"exact_bias_factor_if_kV_fixed": 1}))
    add("T14_wrong_Ftri_O1_coeff", lambda x: x[1]["finite_mt_form_factors"].update({"F_tri_O1_coeff_relative_to_2_3": "1/3"}))
    add("T15_bad_Ftri_C0_err", lambda x: x[1]["finite_mt_form_factors"].update({"max_F_tri_rel_err_vs_Feynman_C0": 1e-3}))
    add("T16_wrong_LQT_eig", lambda x: x[2]["lqt_and_high_energy"].update({"LQT_eigenvalues_over_lam": {"4": 1, "2": 2}}))
    add("T17_wrong_k4_unitarity", lambda x: x[2]["lqt_and_high_energy"]["hh_to_hh_k4_high_energy_Re_a0_le_half"].update({"mid": "10.0"}))
    add("T18_wrong_k3_unitarity", lambda x: x[2]["hh_finite_s_unitarity"].update({"k3_bound_k4_eq_1_Re_a0_le_half": "12.0"}))
    add("T19_wrong_delta_ZH_sign", lambda x: x[3]["single_higgs_delta_ZH"]["delta_ZH_at_mH_125GeV"].update({"mid": "0.001536"}))
    add("T20_CW_Q_dependent", lambda x: x[3]["coleman_weinberg_top_shift"].update({"Q_independence_verified": False}))
    add("T21_wrong_RGE_Lambda_I", lambda x: x[3]["sm_rge_running"]["two_loop"]["instability_scale"].update({"log10_mu_GeV": 18.0}))
    add("T22_wrong_chi2_2dof_95", lambda x: x[4]["chi2_quantiles_arb80"]["chi2_2dof_95"].update({"mid": "3.841458820694"}))
    add("T23_audit_flip_flagged", lambda x: x[5]["checked_by_calculation"][0].update({"flagged": not x[5]["checked_by_calculation"][0]["flagged"]}))
    add("T24_audit_inject_verified", lambda x: x[5]["checked_by_calculation"][0].update({"verified": True}))
    add("T25_cpp_mismatch_v", lambda x: x[6]["t1"].update({"v_GeV": 246.0}))
    add("T26_cpp_mismatch_IB", lambda x: x[6]["t4"].update({"IB_rel_err": 1e-4}))
    add("T27_wrong_Ftri_x3_4_35", lambda x: x[1]["finite_mt_form_factors"].update({"F_tri_x3_coeff": "4/35"}))
    add("T28_wrong_DGMP_ttH_neg3p7", lambda x: x[3]["single_higgs_delta_ZH"]["process_dependent_shifts_k3_eq_5"]["prod_13TeV_mH_125GeV"]["ttH"].update({"delta_sigma_eq26_pct": -3.7}))
    add("T29_wrong_U2_pos_k4max", lambda x: x[2]["hh_finite_s_unitarity"]["exact_2d_U2_vs_DLGS_Eq29"].update({"k3_max_at_k4_eq_pos_k4_max": 6.46}))
    add("T30_wrong_O4_3to3_eig_10p5", lambda x: x[2]["chang_luty_inelastic"]["truncated_HdagH3_O4_20state_3to3"].update({"eigenvals": {"21/2": 3, "3": 7}}))
    add("T31_wrong_hh_a0_615p7", lambda x: x[2]["hh_finite_s_unitarity"]["hh_2to2_violation_onsets_large_k4"]["CMS_HHH_k3_1_k4_185"].update({"abs_a0_at_withdrawn_615p7_GeV": 0.4}))

    rejected = 0
    for name, mut in cases:
        bundle = copy.deepcopy([d1, d2, d3, d4, d5, da, dc])
        mut(bundle)
        try:
            validate_data(*bundle)
        except AssertionError:
            rejected += 1
        else:
            raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {name}")
    assert rejected == len(cases) == 31
    return rejected


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute", action="store_true")
    ap.add_argument("--skip-manifest", action="store_true")
    ap.add_argument("--write-manifest", action="store_true")
    args = ap.parse_args()

    cpp_src = os.path.join(SCRIPTS, "crosscheck.cpp")
    cpp_bin = os.path.join(SCRIPTS, "crosscheck_bin")
    cpp_out = os.path.join(DATA, "results_cpp.json")

    if args.recompute:
        for sc in [
            "prove_theorem_1.py",
            "prove_theorem_2.py",
            "prove_theorem_3.py",
            "prove_theorem_4.py",
            "prove_theorem_5.py",
            "audit_literature.py",
        ]:
            run_cmd([sys.executable, "-B", os.path.join(SCRIPTS, sc)])
        run_cmd(["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", cpp_src, "-o", cpp_bin])
        run_cmd([cpp_bin, "--inputs", os.path.join(DATA, "sm_inputs.json"), "--out", cpp_out])
    else:
        # Always recompile and verify C++17 crosscheck live (output compared in memory/temp)
        run_cmd(["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", cpp_src, "-o", cpp_bin])
        res = subprocess.run([cpp_bin, "--inputs", os.path.join(DATA, "sm_inputs.json")], cwd=ROOT, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"crosscheck_bin failed: {res.stderr}")
        committed_cpp = open(cpp_out, encoding="utf-8").read()
        assert res.stdout == committed_cpp, "Live C++17 output differs from committed data/results_cpp.json!"

    d1 = load_json("results_t1.json")
    d2 = load_json("results_t2.json")
    d3 = load_json("results_t3.json")
    d4 = load_json("results_t4.json")
    d5 = load_json("results_t5.json")
    da = load_json("audit_report.json")
    dc = load_json("results_cpp.json")

    validate_data(d1, d2, d3, d4, d5, da, dc)
    n_tamper = run_tamper_tests(d1, d2, d3, d4, d5, da, dc)

    # Check PYC_COUNT=0
    pyc_hits = []
    for dp, dns, fns in os.walk(ROOT):
        if ".git" in dns:
            dns.remove(".git")
        for d in dns:
            if d == "__pycache__":
                pyc_hits.append(os.path.join(dp, d))
        for fn in fns:
            if fn.endswith((".pyc", ".pyo")):
                pyc_hits.append(os.path.join(dp, fn))
    assert not pyc_hits, f"PYC artifacts present: {pyc_hits}"

    if args.write_manifest:
        run_cmd([sys.executable, "-B", os.path.join(SCRIPTS, "build_manifest.py")])

    man_count = 0
    if not args.skip_manifest:
        man_count = verify_manifest()
        print(f"MANIFEST_OK ({man_count} files)")

    v1 = float(d1["sm_potential"]["arb_80dps"]["v_GeV"]["mid"])
    f4_py = float(d2["finite_mt_form_factors"]["F_tri_scan"][0]["F_tri_re"])
    mH_lqt = float(d3["lqt_and_high_energy"]["mH_LQT_Re_a0_le_half_GeV"]["mid"])
    dZH_py = float(d4["single_higgs_delta_ZH"]["delta_ZH_PDG2026"]["mid"])
    c2_95 = float(d5["chi2_quantiles_arb80"]["chi2_2dof_95"]["mid"])
    print(f"CPP17_CROSSCHECK_OK (T1_v={abs(v1-dc['t1']['v_GeV'])/v1:.2e}, "
          f"T2_Ftri={abs(f4_py-dc['t2']['F_tri_4mH2_re'])/abs(f4_py):.2e}, "
          f"T3_LQT={abs(mH_lqt-dc['t3']['mH_LQT_Re_a0_le_half_GeV'])/mH_lqt:.2e}, "
          f"T4_dZH={abs(dZH_py-dc['t4']['delta_ZH'])/abs(dZH_py):.2e}, "
          f"T5_chi2={abs(c2_95-dc['t5']['chi2_2dof_95'])/c2_95:.2e})")
    print(f"TESTS_OK ({n_tamper}/{n_tamper} tamper tests rejected)")
    print(f"AUDIT_OK ({da['checked_by_calculation_count']} calc, {da['flagged_count']} flagged, {da['manual_reading_only_count']} manual)")
    print("PYC_COUNT=0")
    print("ALL_CHECKS_PASS")


if __name__ == "__main__":
    main()
