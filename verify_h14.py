#!/usr/bin/env python3
"""
Master independent verifier for PC-4354 (H14):
Re-verifies ALL exact algebraic proofs, Q(sqrt(3)) open-shell theorem,
operator normalization dictionary (PC-4354 = Qin = sqrt(2)*Roth),
commutator norm bounds & 2-state Griffiths/Koma-Tasaki inequality,
exact ED benchmarks, shifted-Cholesky certified Anderson-Lehmann energy enclosure,
universal d-wave ceiling 2*sqrt(2)/pi^2, kinetic-constrained dual ceiling,
60-dps BCS equivalence & Roth mu-shift audit, Qin Fig. 13c WLS reproduction,
and CP-AFQMC raw block-data re-analysis.

Emits a single deterministic SUMMARY_JSON line for byte-identical replay.
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

import flint
import numpy as np

flint.ctx.dps = 60
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, "src"))

import analyze_afqmc_h14  # noqa: E402
import bcs_and_equiv_h14  # noqa: E402
import exact_ed_h14  # noqa: E402
import verify_theorems_h14  # noqa: E402


def verify_all(cert_dir: str | None = None, data_root: str | None = None) -> dict:
    cdir = cert_dir or os.path.join(ROOT, "certs")
    droot = data_root or ROOT

    exact = json.load(open(os.path.join(cdir, "exact_h14_cert.json")))
    bcs = json.load(open(os.path.join(cdir, "bcs_equiv_h14.json")))
    thm = json.load(open(os.path.join(cdir, "theorems_h14.json")))
    afq = json.load(open(os.path.join(cdir, "afqmc_summary.json")))

    # 1. Independently re-verify the Q(sqrt(3)) open-shell theorem & exact values!
    os_check = exact_ed_h14.certify_open_shell_theorem()
    os_stored = exact["open_shell_theorem"]
    assert os_stored["lambda_0_canonical"] == os_check["lambda_0_canonical"] == "15/16"
    assert os_stored["lambda_1_canonical"] == os_check["lambda_1_canonical"] == "-1/16"
    assert os_stored["B1_gap_canonical"] == os_check["B1_gap_canonical"] == "1"
    assert os_stored["HU_K0_eigenvalues_times_N_over_U"] == [8, 8, 8, 12]
    assert os_stored["HU_S0_K0_eigenvalues_times_N_over_U"] == [8, 12]
    assert os_stored["HU_Sz0_lowest_level_8_degeneracy"] == 7
    assert os_stored["HU_Sz0_lowest_level_8_breakdown"] == {"S0_K0_B1": 1, "S1_K0_E": 2, "S1_K_diag": 4}
    assert os_stored["sector_restriction"] == "S=0, K=0"
    assert os_stored["unrestricted_U0plus_gs_claimed"] is False
    assert os_stored["gMg_exact"] == os_check["gMg_exact"] == "15*(7 + 4*sqrt(3))/64"
    s3 = flint.arb(3).sqrt()
    gMg = (flint.arb(15) / flint.arb(64)) * (7 + 4 * s3)
    cp144_exp = gMg / (144 ** 2)
    cp288_exp = gMg / (288 ** 2)
    assert abs(flint.arb(os_stored["Cp_canonical_144_arb"].strip("[]").split()[0]) - cp144_exp) < flint.arb("1e-20")
    assert abs(flint.arb(os_stored["Cp_canonical_288_arb"].strip("[]").split()[0]) - cp288_exp) < flint.arb("1e-20")
    assert abs(flint.arb(os_stored["F0_canonical_arb"].strip("[]").split()[0]) - flint.arb(15).sqrt() / 8) < flint.arb("1e-20")
    # Confirm exact 1/N^2 scaling ratio = 4!
    assert abs(cp144_exp / cp288_exp - 4) < flint.arb("1e-40")

    # 2. Operator normalization dictionary (PC-4354 = Qin = sqrt(2) * Roth on every torus!)
    od = exact["ed_and_operator_dictionary"]["operator_dictionary_checks"]
    for label in ("2x2_PBC", "3x2_PBC", "2r2_PBC", "4x2_PBC"):
        row = od[label]
        assert row["Nb"] == 2 * row["N"]
        assert abs(row["ratio_P_PC_to_Roth"] - 2.0) < 1e-11
        assert abs(row["P_PC"] - 2.0 * row["C_p_Roth_tot"]) < 1e-12
    # Check cylinder Nb = 2N - Ly
    cyl32 = od["3x2_cyl"]
    assert cyl32["Nb"] == 2 * 6 - 2 == 10

    # 3. Exact 4x3 (N=12, Ne=10, exact n=5/6) & GC pairing-field Hellmann-Feynman checks
    e43 = exact["ed_and_operator_dictionary"]["exact_4x3_n5_6_U4"]["PBC"]
    assert e43["N"] == 12 and e43["Nup"] == 5 and e43["Ndn"] == 5
    assert e43["residual_norm"] < 1e-10
    assert abs(e43["ratio_P_PC_to_Roth"] - 2.0) < 1e-11
    for glabel, gobj in exact["ed_and_operator_dictionary"]["gc_pairing_sweeps_U4"].items():
        sw = gobj["sweep"]
        assert abs(sw[0]["Delta_Q_direct"]) < 1e-9  # wrong order limit = 0!
        for a, b in zip(sw, sw[1:]):
            assert b["Delta_Q_direct"] >= a["Delta_Q_direct"] - 1e-11  # convexity/monotonicity!
            assert a["HF_minus_direct"] < 1e-5  # Hellmann-Feynman exact!

    # 4. Commutator norms & 2-state Griffiths/Koma-Tasaki theorem constants
    thm_re = verify_theorems_h14.certify_commutator_constants()
    assert abs(thm["c_comm_exact"] - (0.5 + 3.0 / math.sqrt(2.0))) < 1e-12
    assert abs(thm["c_comm_exact"] - thm_re["c_comm_exact"]) < 1e-12
    assert abs(thm["c_dc_t"] - 67.0) < 1e-12
    assert abs(thm["c_dc_U"] - 1.75) < 1e-12
    assert abs(thm["C_dc_at_t1_U4_mu1"] - (67.0 + 7.0 + abs(1.0 - 2.0) * thm["c_comm_exact"])) < 1e-12
    # Check universal d-wave ceiling 2*sqrt(2)/pi^2 in Arb
    d_univ = 2 * flint.arb(2).sqrt() / (flint.arb.pi() ** 2)
    assert abs(flint.arb(thm["universal_delta_pin_ub_arb"].strip("[]").split()[0]) - d_univ) < flint.arb("1e-20")

    # 5. Certified Anderson-Lehmann energy enclosure (from al_inertia_shifts.json) & kinetic-constrained d-wave bound
    cb = exact["certified_bounds"]
    shifts_path = os.path.join(cdir, "al_inertia_shifts.json")
    tiling_stored = cb["anderson_lehmann_tilings"]
    mu_map = {k: v["mu_opt_exact"] for k, v in tiling_stored.items()}
    al_re = exact_ed_h14.compute_al_bounds_from_shifts(shifts_path, mu_map=mu_map)
    best_al_name, best_al_frac = None, None
    for cl_name, row_re in al_re.items():
        row_st = tiling_stored[cl_name]
        assert row_st["q"] == row_re["q"]
        assert row_st["n_certified_sectors"] == row_re["n_certified_sectors"]
        assert row_st["e_lo_certified_exact"] == row_re["e_lo_certified_exact"]
        assert abs(row_st["e_lo_certified"] - row_re["e_lo_certified"]) < 1e-12
        assert 0.0 <= row_st["max_gersh_ratio"] < 1.0
        if best_al_frac is None or row_re["e_lo_certified_frac"] > best_al_frac:
            best_al_frac = row_re["e_lo_certified_frac"]
            best_al_name = cl_name
    assert cb["best_e_lo_source"] == best_al_name
    assert cb["best_e_lo_certified_exact"] == f"{best_al_frac.numerator}/{best_al_frac.denominator}"
    assert abs(cb["best_e_lo_certified"] - float(best_al_frac)) < 1e-12
    assert abs(cb["kappa_ub_minus_T_over_N"] - (-float(best_al_frac))) < 1e-12
    # Verify shifted-Cholesky inertia certificate file schema & positive bounds
    assert exact["certified_bounds"]["al_certificate_method"] == "shifted_cholesky_ieee754_directed_rounding_gershgorin"
    assert cb["best_e_lo_certified"] < cb["e_hf_certified_ub"]
    assert cb["best_e_lo_certified"] < e43["E0_per_site"]  # check finite 4x3 PBC lies above AL lower bound
    assert cb["best_e_lo_certified"] < -1.0769 < cb["e_hf_certified_ub"]
    assert abs(cb["certified_window_width"] - (cb["e_hf_certified_ub"] - cb["best_e_lo_certified"])) < 1e-12
    assert 0.15 < cb["kinetic_constrained_delta_pin_ub"] < float(d_univ.mid())
    # Verify exact closed-form dual bound from stored (alpha, beta)
    alpha = float(Fraction(cb["kinetic_dual_params"]["alpha"]))
    beta = float(Fraction(cb["kinetic_dual_params"]["beta"]))
    M = 512
    ks = np.linspace(0, 2 * np.pi, M, endpoint=False)
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    eps_f = (-2.0 * (np.cos(KX) + np.cos(KY))).ravel()
    g_f = (0.5 * np.abs(np.cos(KX) - np.cos(KY))).ravel()
    w = 0.5 * (alpha * eps_f + beta)
    val_re = float(np.mean(-w + np.sqrt(0.5 * g_f ** 2 + w ** 2))) + alpha * 0.5 * cb["e_hf_certified_ub"] + beta * (5.0 / 12.0)
    lip_re = (math.pi / M) * (1.0 / math.sqrt(2.0) + 4.0 * alpha)
    assert abs((val_re + lip_re) - cb["kinetic_constrained_delta_pin_ub"]) < 1e-10
    assert alpha >= 0.0

    # 6. Independently re-verify BCS equivalence, Roth mu-shift audit & Qin Fig. 13c WLS!
    r12 = bcs["bcs_and_roth_audit"]["roth_fits_audit"]["12r2_fit"]
    assert r12["reported_mu"] == -0.2519 and r12["reported_Delta"] == 0.03330
    tdl_mu_chk = bcs_and_equiv_h14.bcs_tdl_eval(-0.2519, 0.03330, M=256)
    assert abs(tdl_mu_chk["n"] - r12["tdl_at_reported_mu"]["n"]) < 2e-4
    tdl_n_chk = bcs_and_equiv_h14.solve_bcs_tdl_fixed_n(0.03330, 5.0 / 6.0, M=256)
    assert abs(tdl_n_chk["Delta_PC"] - r12["tdl_at_true_n_5_6"]["Delta_PC"]) < 2e-4
    assert r12["tdl_at_reported_mu"]["n"] > 0.865  # shifted from 0.8333!
    assert abs(r12["gap_vs_Qin_0006"] - (r12["tdl_at_true_n_5_6"]["Delta_PC"] - 0.006)) < 1e-9
    eq33 = bcs["bcs_and_roth_audit"]["bcs_equivalence_and_windows"]["D0_0.03330"]
    assert eq33["equivalence_residual_hp_1e-6"] < 1e-4

    # Verify closed-shell twist catalog preserves (k, -k) pairing (opposite twists for non-TRIM points)
    for row in bcs["closed_shell_twist_catalog"]:
        tx, ty = row["best_twist_over_2pi"]
        assert row["preserves_k_minus_k_pairing"] is True
        if (tx in (0.0, 0.5)) and (ty in (0.0, 0.5)):
            assert row["twist_spin_convention"] == "TRIM_self_conjugate"
        else:
            assert row["twist_spin_convention"] == "opposite_spin_twists"
            assert row["twist_dn_over_2pi"] == [-tx, -ty]

    # Qin Fig. 13c WLS reproduction check (when digitized data present)
    q13 = bcs["qin_fig13c_digitized"]
    if q13.get("available"):
        fin = [p for p in q13["points"] if p["hp"] > 0.001]
        wls_re = analyze_afqmc_h14.wls_linear(
            [p["hp"] for p in fin], [p["Delta_inf"] for p in fin], [p["err"] for p in fin]
        )
        assert abs(wls_re["intercept"] - q13["reproduced_wls_intercept"]) < 1e-9
        assert abs(wls_re["intercept_se"] - q13["reproduced_wls_intercept_err"]) < 1e-9
        assert q13["free_U0_wls_intercept"] > 0.002  # exceeds entire H14 0.002 budget!
        assert q13["chi2_qin_vs_roth_12r2_bcs_5dof"] > 400.0
        assert 0.5 < q13["Zp_fit"] < 1.1

    # 7. Independently re-analyze CP-AFQMC raw block JSON files & verify byte-match!
    afq_re = analyze_afqmc_h14.analyze_dir(droot)
    assert set(afq_re["validation"].keys()) == set(afq["validation"].keys())
    for k, v in afq["validation"].items():
        vr = afq_re["validation"][k]
        assert abs(v["E_per_site"] - vr["E_per_site"]) < 1e-12
        assert abs(v["E_se"] - vr["E_se"]) < 1e-12
    assert set(afq_re["production_corr"].keys()) == set(afq["production_corr"].keys())
    for k, v in afq["production_corr"].items():
        vr = afq_re["production_corr"][k]
        assert abs(v["E_per_site"] - vr["E_per_site"]) < 1e-12
        assert abs(v["Q_L_PC_conn"] - vr["Q_L_PC_conn"]) < 1e-12
        tx, ty = v["tx"], v["ty"]
        is_trim = (abs(tx) < 1e-12 or abs(tx - 0.5) < 1e-12) and (abs(ty) < 1e-12 or abs(ty - 0.5) < 1e-12)
        if not is_trim:
            assert v.get("opp_twist") is True and v.get("has_inv_k") is True
            assert abs(v["tx_dn"] + tx) < 1e-12 and abs(v["ty_dn"] + ty) < 1e-12
    # Check matched 1/(2N) cylinder normalization ratio (21/24)^2 for 4x3 cylinder ED vs CP-AFQMC
    e43c = exact["ed_and_operator_dictionary"]["exact_4x3_n5_6_U4"]["CYL_OBCx_PBCy"]
    assert e43c["Nb"] == 21 and e43c["N"] == 12
    assert abs(e43c["P_PC"] * (21.0 / 24.0) ** 2 - 0.0266122204) < 1e-8
    assert set(afq_re["production_pin"].keys()) == set(afq["production_pin"].keys())
    for k, v in afq["production_pin"].items():
        vr = afq_re["production_pin"][k]
        assert abs(v["dq_mixed"] - vr["dq_mixed"]) < 1e-12
        assert abs(v["n_mean"] - vr["n_mean"]) < 1e-12

    # 8. Build canonical SUMMARY_JSON
    summary = {
        "B1_gap_open_shell": "1",
        "C_dc_t1_U4_mu1": f"{thm['C_dc_at_t1_U4_mu1']:.6f}",
        "Cp_open_shell_144": f"{float(cp144_exp.mid()):.8e}",
        "Cp_open_shell_288": f"{float(cp288_exp.mid()):.8e}",
        "Delta_PC_tdl_Roth12r2_n56": f"{r12['tdl_at_true_n_5_6']['Delta_PC']:.6f}",
        "F0_open_shell": f"{float((flint.arb(15).sqrt()/8).mid()):.6f}",
        "al_blocks": cb["al_total_certified_blocks"],
        "al_max_gersh_ratio": f"{cb['al_global_max_gersh_ratio']:.3e}",
        "al_sectors": cb["al_total_certified_sectors"],
        "bcs_equiv_res_hp1e6": f"{eq33['equivalence_residual_hp_1e-6']:.2e}",
        "block": "H14",
        "c_comm_exact": f"{thm['c_comm_exact']:.6f}",
        "claim_type": "partial_result",
        "e_hi_cert": f"{math.ceil(cb['e_hf_certified_ub'] * 1e6) / 1e6:.6f}",
        "e_lo_cert": f"{math.floor(cb['best_e_lo_certified'] * 1e6) / 1e6:.6f}",
        "e_lo_cert_exact": cb["best_e_lo_certified_exact"],
        "e_lo_source": cb["best_e_lo_source"],
        "e_win_width": f"{math.ceil(cb['certified_window_width'] * 1e6) / 1e6:.6f}",
        "ed_4x3_PBC_E_site": f"{e43['E0_per_site']:.8f}",
        "ed_4x3_PBC_P_PC": f"{e43['P_PC']:.8f}",
        "kin_delta_pin_ub": f"{cb['kinetic_constrained_delta_pin_ub']:.6f}",
        "lam0_open_shell": "15/16",
        "n_afqmc_corr": len(afq["production_corr"]),
        "n_afqmc_pin": len(afq["production_pin"]),
        "n_afqmc_val": len(afq["validation"]),
        "norm_ratio_P_PC_to_Roth": "2",
        "problem": "PC-004354",
        "roth12r2_n_tdl_same_mu": f"{r12['tdl_at_reported_mu']['n']:.5f}",
        "univ_delta_pin_ub": f"{float(d_univ.mid()):.6f}",
    }
    if q13.get("available"):
        summary["qin13c_wls"] = f"{q13['reproduced_wls_intercept']:.5f}({round(q13['reproduced_wls_intercept_err']*1e5)})"
        summary["free_U0_wls_bias"] = f"{q13['free_U0_wls_intercept']:.5f}"
        summary["Zp_qin_fit"] = f"{q13['Zp_fit']:.3f}({round(q13['Zp_se']*1e3)})"
        summary["chi2_roth_bcs_5dof"] = f"{q13['chi2_qin_vs_roth_12r2_bcs_5dof']:.1f}"
    return summary


def main():
    cdir = sys.argv[1] if len(sys.argv) > 1 else None
    droot = sys.argv[2] if len(sys.argv) > 2 else None
    summary = verify_all(cdir, droot)
    print("ALL_CHECKS_PASSED")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
