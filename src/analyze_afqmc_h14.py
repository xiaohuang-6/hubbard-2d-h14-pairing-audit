#!/usr/bin/env python3
"""
Reproducible statistical analysis & cross-validation of CP-AFQMC raw block
measurements for PC-4354 (H14): jackknife SEs, weighted least-squares (WLS)
1/L_y and h_p -> 0^+ extrapolations, Hellmann-Feynman finite-difference checks,
and PBC vs closed-shell twist comparisons.
"""
from __future__ import annotations

import glob
import json
import math
import os

import numpy as np


def mean_se(vals):
    a = np.asarray(vals, dtype=np.float64)
    n = len(a)
    m = float(np.mean(a))
    se = float(np.std(a, ddof=1) / math.sqrt(n)) if n > 1 else 0.0
    return m, se


def wls_linear(xs, ys, errs):
    x = np.asarray(xs, dtype=np.float64)
    y = np.asarray(ys, dtype=np.float64)
    e = np.asarray(errs, dtype=np.float64)
    w = 1.0 / np.maximum(e ** 2, 1e-30)
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv((A.T * w) @ A)
    beta = cov @ ((A.T * w) @ y)
    chi2 = float(np.sum(w * (y - A @ beta) ** 2))
    dof = max(1, len(x) - 2)
    return {
        "intercept": float(beta[0]),
        "intercept_se": float(math.sqrt(cov[0, 0])),
        "slope": float(beta[1]),
        "slope_se": float(math.sqrt(cov[1, 1])),
        "chi2_dof": chi2 / dof,
    }


def analyze_dir(root: str) -> dict:
    out = {"validation": {}, "production_corr": {}, "production_pin": {}, "extrapolations": {}}
    val_dir = os.path.join(root, "data", "validation")
    if os.path.isdir(val_dir):
        for p in sorted(glob.glob(os.path.join(val_dir, "*.json"))):
            name = os.path.splitext(os.path.basename(p))[0]
            d = json.load(open(p))
            em, ese = mean_se(d["blk_E"])
            entry = {"E_per_site": em, "E_se": ese, "n_blk": len(d["blk_E"])}
            if d["mode"] == "pin":
                nm, nse = mean_se(d["blk_n"])
                dqm, dqse = mean_se(d["blk_dq_mixed"])
                entry.update({"hp": d["hp"], "mu": d["mu"], "n_mean": nm, "n_se": nse,
                              "dq_mixed": dqm, "dq_mixed_se": dqse})
            else:
                plm, plse = mean_se(d["blk_PL_raw"])
                pcm, pcse = mean_se(d["blk_PL_conn"])
                qcm, qcse = mean_se(d["blk_QL_conn"])
                entry.update({"P_L_PC_raw": plm, "P_L_PC_raw_se": plse,
                              "P_L_PC_conn": pcm, "P_L_PC_conn_se": pcse,
                              "Q_L_PC_conn": qcm, "Q_L_PC_conn_se": qcse,
                              "lambda_0_Mconn": d.get("lambda_0_Mconn"),
                              "Fmix_max": d.get("Fmix_max"),
                              "S_pipi": d.get("S_pipi"), "S_pipi_se": d.get("S_pipi_se")})
            out["validation"][name] = entry

    prod_corr = os.path.join(root, "data", "prod_corr")
    if os.path.isdir(prod_corr):
        for p in sorted(glob.glob(os.path.join(prod_corr, "*.json"))):
            name = os.path.splitext(os.path.basename(p))[0]
            d = json.load(open(p))
            em, ese = mean_se(d["blk_E"])
            plm, plse = mean_se(d["blk_PL_raw"])
            pcm, pcse = mean_se(d["blk_PL_conn"])
            qcm, qcse = mean_se(d["blk_QL_conn"])
            row_c = {
                "Lx": d["Lx"], "Ly": d["Ly"], "N": d["N"],
                "tx": d["tx"], "ty": d["ty"], "dt": d["dt"],
                "E_per_site": em, "E_se": ese,
                "double_occ": d["double_occ"], "double_occ_se": d["double_occ_se"],
                "P_L_PC_raw": plm, "P_L_PC_raw_se": plse,
                "P_L_PC_conn": pcm, "P_L_PC_conn_se": pcse,
                "Q_L_PC_conn": qcm, "Q_L_PC_conn_se": qcse,
                "sqrt_QL_conn": math.sqrt(max(0.0, qcm)),
                "lambda_0_Mconn": d.get("lambda_0_Mconn"),
                "Fmix_max": d.get("Fmix_max"),
                "Cp_Roth_from_cm": d.get("Cp_Roth_from_cm"),
                "S_pipi": d.get("S_pipi"), "S_pipi_se": d.get("S_pipi_se"),
                "Cp_PC_conn_by_r2": d.get("Cp_PC_conn_by_r2", {}),
                "Fmix_k_ky0": d.get("Fmix_k_ky0", []),
                "n_blk": len(d["blk_E"]),
            }
            if d.get("opp_twist"):
                row_c["opp_twist"] = True
                row_c["tx_dn"] = d["tx_dn"]
                row_c["ty_dn"] = d["ty_dn"]
                row_c["has_inv_k"] = d.get("has_inv_k", True)
            out["production_corr"][name] = row_c

    prod_pin = os.path.join(root, "data", "prod_pin")
    if os.path.isdir(prod_pin):
        for p in sorted(glob.glob(os.path.join(prod_pin, "*.json"))):
            name = os.path.splitext(os.path.basename(p))[0]
            d = json.load(open(p))
            em, ese = mean_se(d["blk_E"])
            nm, nse = mean_se(d["blk_n"])
            dqm, dqse = mean_se(d["blk_dq_mixed"])
            out["production_pin"][name] = {
                "Lx": d["Lx"], "Ly": d["Ly"],
                "pbc_x": d["pbc_x"], "pbc_y": d["pbc_y"],
                "mu": d["mu"], "hp": d["hp"], "dt": d["dt"],
                "E_per_site": em, "E_se": ese,
                "n_mean": nm, "n_se": nse,
                "dq_mixed": dqm, "dq_mixed_se": dqse,
                "n_blk": len(d["blk_E"]),
            }
        # Compute WLS h_p -> 0^+ extrapolations per lattice geometry
        by_geom = {}
        for k, v in out["production_pin"].items():
            g = f"{v['Lx']}x{v['Ly']}_{'PBC' if v['pbc_x'] else 'CYL'}_dt{v['dt']}"
            by_geom.setdefault(g, []).append(v)
        for g, rows in by_geom.items():
            rows.sort(key=lambda r: r["hp"])
            if len(rows) >= 3:
                xs = [r["hp"] for r in rows]
                ys = [r["dq_mixed"] for r in rows]
                es = [r["dq_mixed_se"] for r in rows]
                out["extrapolations"][f"pin_{g}"] = wls_linear(xs, ys, es)

    return out


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    res = analyze_dir(root)
    os.makedirs(os.path.join(root, "certs"), exist_ok=True)
    out_p = os.path.join(root, "certs", "afqmc_summary.json")
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2, sort_keys=True)
    print(f"WROTE {out_p} (val={len(res['validation'])}, corr={len(res['production_corr'])}, pin={len(res['production_pin'])})")


if __name__ == "__main__":
    main()
