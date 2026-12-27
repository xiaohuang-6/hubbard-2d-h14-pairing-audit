#!/usr/bin/env python3
"""
25-case adversarial tamper test suite for PC-4354 (H14).
Copies certs/ to a temp directory, mutates one critical invariant per case,
and asserts verify_h14.verify_all() (and certify_al_inertia --verify for the
shifted-Cholesky certificate cases) rejects every single mutation.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import verify_h14  # noqa: E402


def mutate_json(path, fn):
    d = json.load(open(path))
    fn(d)
    json.dump(d, open(path, "w"))


def main():
    cases = [
        ("01_lam0_open_shell", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("lambda_0_canonical", "3/4")),
        ("02_lam1_open_shell", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("lambda_1_canonical", "0")),
        ("03_B1_gap", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("B1_gap_canonical", "0.5")),
        ("04_HU_eigvals", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("HU_K0_eigenvalues_times_N_over_U", [8, 8, 10, 12])),
        ("05_Cp_144_value", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("Cp_canonical_144_arb", "[2.57e-4 +/- 1e-10]")),
        ("06_Cp_288_value", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("Cp_canonical_288_arb", "[1.00e-4 +/- 1e-10]")),
        ("07_norm_ratio_2", "exact_h14_cert.json",
         lambda d: d["ed_and_operator_dictionary"]["operator_dictionary_checks"]["2x2_PBC"].__setitem__("ratio_P_PC_to_Roth", 1.0)),
        ("08_cyl_Nb", "exact_h14_cert.json",
         lambda d: d["ed_and_operator_dictionary"]["operator_dictionary_checks"]["3x2_cyl"].__setitem__("Nb", 12)),
        ("09_ed_4x3_residual", "exact_h14_cert.json",
         lambda d: d["ed_and_operator_dictionary"]["exact_4x3_n5_6_U4"]["PBC"].__setitem__("residual_norm", 1e-3)),
        ("10_gc_wrong_order_nonzero", "exact_h14_cert.json",
         lambda d: d["ed_and_operator_dictionary"]["gc_pairing_sweeps_U4"]["4x2_PBC"]["sweep"][0].__setitem__("Delta_Q_direct", 0.01)),
        ("11_c_comm_exact", "theorems_h14.json",
         lambda d: d.__setitem__("c_comm_exact", 2.0)),
        ("12_c_dc_t", "theorems_h14.json",
         lambda d: d.__setitem__("c_dc_t", 40.0)),
        ("13_univ_delta_pin_ub", "theorems_h14.json",
         lambda d: d.__setitem__("universal_delta_pin_ub_arb", "[0.2000 +/- 1e-8]")),
        ("14_e_lo_violates_roth", "exact_h14_cert.json",
         lambda d: d["certified_bounds"].__setitem__("best_e_lo_certified", -1.05)),
        ("15_kin_dual_bound", "exact_h14_cert.json",
         lambda d: d["certified_bounds"].__setitem__("kinetic_constrained_delta_pin_ub", 0.19)),
        ("16_roth_mu_shift_density", "bcs_equiv_h14.json",
         lambda d: d["bcs_and_roth_audit"]["roth_fits_audit"]["12r2_fit"]["tdl_at_reported_mu"].__setitem__("n", 0.83333)),
        ("17_free_U0_bias", "bcs_equiv_h14.json",
         lambda d: d["qin_fig13c_digitized"].__setitem__("free_U0_wls_intercept", 0.0005)),
        ("18_roth_bcs_chi2", "bcs_equiv_h14.json",
         lambda d: d["qin_fig13c_digitized"].__setitem__("chi2_qin_vs_roth_12r2_bcs_5dof", 5.0)),
        ("19_thm2_sector_restriction", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("sector_restriction", "full_Sz0")),
        ("20_thm2_level8_degen", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("HU_Sz0_lowest_level_8_degeneracy", 1)),
        ("21_thm2_unrestricted_gs", "exact_h14_cert.json",
         lambda d: d["open_shell_theorem"].__setitem__("unrestricted_U0plus_gs_claimed", True)),
        ("22_twist_6x6_equal_spin", "bcs_equiv_h14.json",
         lambda d: [r.__setitem__("twist_dn_over_2pi", [0.25, 0.25]) for r in d["closed_shell_twist_catalog"] if r["cluster"] == "6x6"]),
        ("23_al_e_lo_exact_mismatch", "exact_h14_cert.json",
         lambda d: d["certified_bounds"]["anderson_lehmann_tilings"]["3x3"].__setitem__(
             "e_lo_certified", d["certified_bounds"]["anderson_lehmann_tilings"]["3x3"]["e_lo_certified"] + 1e-5)),
        ("24_al_delta_num_tamper", "al_inertia_shifts.json",
         lambda d: d.__setitem__("delta_num", 8)),
    ]
    rejected = 0
    for name, fname, fn in cases:
        with tempfile.TemporaryDirectory() as td:
            cdir = os.path.join(td, "certs")
            shutil.copytree(os.path.join(ROOT, "certs"), cdir)
            mutate_json(os.path.join(cdir, fname), fn)
            try:
                verify_h14.verify_all(cdir, ROOT)
                print(f"FAIL (NOT REJECTED): {name}")
            except Exception as e:
                rejected += 1
                print(f"REJECTED {name}: {type(e).__name__}")

    # 25: Direct C++ shifted-Cholesky rejection when 3x3 (4,5) shift is raised past lambda_min
    total = len(cases) + 1
    with tempfile.TemporaryDirectory() as td:
        bin_path = os.path.join(td, "certify_al_inertia")
        subprocess.run(
            ["g++", "-O2", "-fopenmp", "-frounding-math", "-ffp-contract=off", "-std=c++20",
             os.path.join(ROOT, "src", "certify_al_inertia.cpp"), "-o", bin_path, "-lm"],
            check=True,
        )
        shifts_mut = os.path.join(td, "al_inertia_shifts.json")
        shutil.copyfile(os.path.join(ROOT, "certs", "al_inertia_shifts.json"), shifts_mut)
        mutate_json(shifts_mut, lambda d: d["3x3"].__setitem__("4,5", d["3x3"]["4,5"] + 32))
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", "4")
        proc = subprocess.run([bin_path, "--verify", shifts_mut], env=env, capture_output=True, text=True)
        if proc.returncode != 0:
            rejected += 1
            print(f"REJECTED 25_al_shift_3x3_45_too_high: rc={proc.returncode}")
        else:
            print("FAIL (NOT REJECTED): 25_al_shift_3x3_45_too_high")

    print(f"TAMPER_TESTS_REJECTED={rejected}/{total}")
    if rejected != total:
        sys.exit(1)


if __name__ == "__main__":
    main()
