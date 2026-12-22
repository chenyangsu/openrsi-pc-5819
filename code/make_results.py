"""Collect every key number into results/results.json (display values rounded; full precision
stays in the per-analysis JSON files) and apply the pre-specified decision rules D1-D7."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

from variants import holm

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
COMPS = ["PantheonPlus", "DESY5", "DESDovekie"]


def L(name):
    return json.load(open(os.path.join(R, name)))


def r4(x):
    return None if x is None else float("%.4g" % x)


def main():
    val, mat, w, ph = L("validation.json"), L("matched.json"), L("w0wa.json"), L("posthoc.json")
    var = {c: L("variants_%s.json" % c) for c in COMPS}
    con = {c: L("controls_%s.json" % c) for c in COMPS}
    out = dict(problem="PC-5819", units="Omega_m dimensionless; delta, step in mag; chi2 dimensionless",
               prespec_sha256="ed14142a1c39b35ab2982a298eeab9d1e116fec86034cf93cc5d82cc78d60921",
               conventions="posterior mean +- sd (flat priors); SN M free and marginalised; BAO = DESI DR2 alone; "
                           "mock p two-sided from 2000 null mocks; p_maxT = Westfall-Young FWER within compilation; "
                           "p_global = min(1, 3 p_maxT)")
    # validation
    b = val["DESI_DR2_BAO"]
    out["validation"] = {"DESI_DR2_BAO": dict(Om=r4(b["Om_mean"]), sd=r4(b["Om_sd"]), hrd_Mpc=r4(b["hrd_mean"]),
                                              hrd_sd_Mpc=r4(b["hrd_sd"]), corr=r4(b["corr_Om_hrd"]),
                                              published=b["published"], source=val["published"]["DESI_DR2_BAO"]["source"])}
    out["tension_full_sample"] = {}
    for c in COMPS + ["Union3"]:
        v, p = val[c], val["published"][c]
        out["validation"][c] = dict(N=v["N"], Om=r4(v["Om_mean"]), sd=r4(v["Om_sd"]), Om_map=r4(v["Om_map"]),
                                    published="%s -%s +%s" % (p["value"], p["err_lo"], p["err_hi"]),
                                    source=p["source"], diff_in_published_sigma=r4(v["diff_in_published_sigma"]),
                                    chi2_min=r4(v["chi2min"]), dof=v["dof"])
        t = v["tension_vs_DESI_DR2"]
        out["tension_full_sample"][c] = dict(dOm=r4(t["dOm"]), sigma_comb=r4(t["sigma_comb"]),
                                             T_gauss_sigma=r4(t["n_sigma_gauss"]), T_shift_sigma=r4(t["n_sigma_shift"]),
                                             Q_DMAP=r4(t["Q_DMAP"]), p_Q_DMAP=r4(t["p_QDMAP"]),
                                             D1=("consistent with scatter" if t["n_sigma_gauss"] < 2 else
                                                 "mild" if t["n_sigma_gauss"] < 3 else "significant"))
    # variants
    out["variants"] = {}
    loc = {}
    for c in COMPS:
        rows = []
        for v in var[c]["variants"]:
            if not v.get("computable"):
                rows.append(dict(id=v["id"], computable=False)); continue
            rows.append(dict(id=v["id"], n=v["n"], Om=r4(v["mean"]), sd=r4(v["sd"]), shift=r4(v["shift"]),
                             null_shift_sd=r4(v["mock_shift_sd"]), p_mock=r4(v["p_mock"]),
                             p_maxT=r4(v["p_maxT"]), p_global=r4(min(1, 3 * v["p_maxT"])),
                             p_holm=r4(v["p_holm"]), q_bh=r4(v["q_bh"]), p_hausman=r4(v["p_hausman"]),
                             gap_share_removed=r4(v["gap_share_removed"]),
                             T_gauss_sigma=r4(v["tension"]["n_sigma_gauss"])))
        out["variants"][c] = dict(family_size=var[c]["family_size"], n_lowz=var[c]["n_lowz"],
                                  full_Om=r4(var[c]["full"]["mean"]), full_sd=r4(var[c]["full"]["sd"]), rows=rows)
        loc[c] = [r["id"] for r in rows if r.get("computable", True) and r["p_maxT"] < 0.05
                  and r["gap_share_removed"] >= 0.5]
        sig = [dict(id=r["id"], Om=r["Om"], p_maxT=r["p_maxT"], p_global=r["p_global"], f=r["gap_share_removed"])
               for r in rows if r.get("computable", True) and r["p_maxT"] < 0.05]
        out["variants"][c]["fwer_significant_within"] = sig
    # offsets (V4/V5) with Holm over 6 LR tests
    lr = []
    for c in COMPS:
        for fam in ["V4", "V5"]:
            v = [x for x in var[c]["variants"] if x["fam"] == fam][0]
            lr.append((c, fam, v))
    hp = holm([v["p_LR"] for _, _, v in lr])
    out["offsets"] = {}
    for (c, fam, v), h in zip(lr, hp):
        obs = con[c]["NC1"]["observed_V4" if fam == "V4" else "observed_V5"]
        out["offsets"]["%s_%s" % (c, fam)] = dict(
            delta_mag=r4(obs["delta_marg_mean"]), delta_sd_mag=r4(obs["delta_marg_sd"]),
            delta_cond_sd_mag=r4(obs["delta_sd_cond"]), dchi2=r4(v["dchi2"]), p_LR=r4(v["p_LR"]),
            p_LR_mock=r4(v["p_LR_mock"]), p_LR_holm6=r4(h), Om=r4(v["mean"]), sd=r4(v["sd"]),
            T_gauss_sigma=r4(v["tension"]["n_sigma_gauss"]), gap_share_removed=r4(v["gap_share_removed"]),
            random_split_rank_p_dchi2=r4(con[c]["NC1"]["rank_p_dchi2"]) if fam == "V4" else None)
    # decisions
    D = {}
    D["D1"] = {c: out["tension_full_sample"][c]["D1"] for c in COMPS + ["Union3"]}
    D["D2"] = {c: (loc[c] if loc[c] else "no variant locates the offset") for c in COMPS}
    D["D3"] = {}
    for c in COMPS:
        o = out["offsets"]["%s_V4" % c]
        D["D3"][c] = ("accounts for the gap" if o["T_gauss_sigma"] < 1 and o["p_LR_holm6"] < 0.05 else
                      "compatible but not required" if o["T_gauss_sigma"] < 1 else "does not account for the gap")
    out["decisions"] = D
    # matched SNe and decomposition
    out["matched_SNe_D4"] = {k: dict(n_SNe=v["n_B_SNe"], n_lowz=v["n_lowz"], n_des=v["n_des"],
                                     step_mag=r4(v["step_mean"]), step_ci95_mag=[r4(x) for x in v["step_ci95"]],
                                     step_median_mag=r4(v["step_median"]),
                                     des_slope_mag_per_z=r4(v["des_slope_per_z"]),
                                     des_slope_ci95=[r4(x) for x in v["des_slope_ci95"]],
                                     Om_B_with_A_like_LOWZ=r4(v["Om_B_with_A_like_LOWZ"][0]),
                                     Om_A_with_B_like_LOWZ=r4(v["Om_A_with_B_like_LOWZ"][0]))
                             for k, v in mat["D4"].items()}
    d5 = mat["D5"]
    path = d5["zero_point_DESrows"]
    keys = ["a_DES5YR_full", "b_DES5YR_common", "c_swap_mu_LOWZ", "d_swap_mu_DES_too", "e_swap_cov",
            "f_swap_z", "g_Dovekie_full"]
    out["recalibration_decomposition_D5"] = dict(
        path_Om=[dict(step=k, Om=r4(path[k]["mean"]), sd=r4(path[k]["sd"])) for k in keys],
        increments=[dict(step=keys[i], dOm=r4(path[keys[i]]["mean"] - path[keys[i - 1]]["mean"])) for i in range(1, len(keys))],
        reversed_order_DES_first_Om=r4(path["c'_swap_mu_DES_first"]["mean"]),
        zero_point_allrows_swap_LOWZ_Om=r4(d5["zero_point_allrows"]["c_swap_mu_LOWZ"]["mean"]),
        total_dOm=r4(path["g_Dovekie_full"]["mean"] - path["a_DES5YR_full"]["mean"]),
        LOWZ_mu_change_vs_DES_mag=r4(d5["mu_change_LOWZ_minus_DES_mean"]),
        n_common=d5["n_common"], n_common_lowz=d5["n_common_lowz"],
        n_only_DES5YR=d5["n_only_DES5YR"], n_only_Dovekie=d5["n_only_Dovekie"])
    out["shared_observation_correlation_D7"] = {}
    for k, v in mat["D7"].items():
        A, B = k.split("__")
        mA, sA = val[A]["Om_mean"], val[A]["Om_sd"]
        mB, sB = val[B]["Om_mean"], val[B]["Om_sd"]
        z = {}
        for lab, rho in [("rho_lo", v["rho_stat_only"]), ("rho_hi", min(v["rho_stat_plus_sys"], 1.0))]:
            sd = np.sqrt(max(sA ** 2 + sB ** 2 - 2 * rho * sA * sB, 1e-12))
            z[lab] = dict(rho=r4(rho), sd_diff=r4(sd), z=r4((mA - mB) / sd))
        out["shared_observation_correlation_D7"][k] = dict(dOm=r4(mA - mB), **z,
                                                          rho_hi_raw=r4(v["rho_stat_plus_sys"]))
    # common history
    out["common_history_D6"] = {}
    for c in COMPS + ["Union3"]:
        x = w[c]
        e = dict(Q_DMAP_LCDM=r4(x["Q_DMAP_LCDM"]), p_LCDM=r4(x["p_Q_LCDM"]), Q_DMAP_w0wa=r4(x["Q_DMAP_w0wa"]),
                 p_w0wa_dof1=r4(x["p_Q_w0wa_dof1"]), p_w0wa_dof3=r4(x["p_Q_w0wa_dof3"]),
                 joint_w0wa_best=[r4(t) for t in x["joint_w0wa"][1]],
                 dchi2_joint_LCDM_minus_w0wa=r4(x["dchi2_joint_LCDM_minus_w0wa"]),
                 D6=("w0wa accounts for residual" if x["p_Q_w0wa_dof1"] >= 0.32 else "w0wa does not account for residual"))
        if "joint_LCDM_offset" in x:
            e.update(dchi2_joint_LCDM_minus_LCDMoffset=r4(x["dchi2_joint_LCDM_minus_LCDMoffset"]),
                     Q_DMAP_LCDM_offset=r4(x["Q_DMAP_LCDM_offset"]))
        out["common_history_D6"][c] = e
    out["common_history_D6"]["BAO_alone"] = dict(chi2_LCDM=r4(w["BAO"]["LCDM"][0]), chi2_w0wa=r4(w["BAO"]["w0wa"][0]),
                                                 w0wa_best=[r4(t) for t in w["BAO"]["w0wa"][1]])
    # controls
    out["negative_controls"] = {}
    for c in COMPS:
        n1 = con[c]["NC1"]
        out["negative_controls"][c] = dict(
            NC1_random_splits=dict(n=n1["n_splits"], size=n1["size"], KS_p_vs_chi2_1=r4(n1["ks_vs_chi2_1_p"]),
                                   mean_dchi2=r4(n1["mean_dchi2"]), rate_p_lt_0p05=r4(n1["rate_p_lt_0p05"]),
                                   rate_ci95=[r4(x) for x in n1["rate_ci95"]]),
            NC2_placebo=[dict(id=p["id"], n=p["n"], delta_mag=r4(p["delta_marg_mean"]), sd_mag=r4(p["delta_marg_sd"]),
                              dchi2=r4(p["dchi2"]), p_LR=r4(p["p_LR"]), shift=r4(p["shift"])) for p in con[c]["NC2"]])
    allp = [p["p_LR"] for c in COMPS for p in con[c]["NC2"]]
    out["negative_controls"]["NC2_total"] = dict(n=len(allp), n_p_lt_0p05=int(sum(p < 0.05 for p in allp)))
    # post hoc
    a = ph["A_triple_matched"]
    out["posthoc_not_prespecified"] = dict(
        triple_matched_Dovekie_minus_DES5YR=dict(LOWZ_mag=r4(a["dov_minus_des5_LOWZ_triple"]),
                                                 DES_in_PantheonPlus_mag=r4(a["dov_minus_des5_DES_triple"]),
                                                 DES_not_in_PantheonPlus_mag=r4(a["dov_minus_des5_DES_notinP"]),
                                                 n_lowz=a["n_triple_lowz"], n_des=a["n_triple_des"],
                                                 median_z_DES_in_PantheonPlus=r4(a["median_z_DES_triple"]),
                                                 median_z_DES_all=r4(a["median_z_DES_all"])),
        offset_closure={k: {kk: r4(vv) for kk, vv in v.items()} for k, v in ph["E_offset_closure"].items() if k.startswith("closure")},
        step_sd_from_own_covariances={k: dict(sd_sys_A=r4(v["sd_sys_A"]), sd_sys_B=r4(v["sd_sys_B"]),
                                              sd_sys_quadrature=r4(v["sd_sys_quadrature"]))
                                      for k, v in ph["F_step_sd_from_covariances"].items()},
        union3_node_cuts=[dict(id=x["id"], n_nodes=x["n_nodes"], Om=r4(x["mean"]), sd=r4(x["sd"]))
                          for x in ph["B_union3_node_cuts"]["cuts"]],
        pantheonplus_groups_with_estimated_statprime=[dict(id=g["id"], Om=r4(g["mean"]), shift=r4(g["shift"]))
                                                      for g in ph["C_pantheonplus_groups_statprime"]["groups"] if "mean" in g],
        dovekie_float32_check_dOm=r4(ph["D_dovekie_float32"]["diff"]),
        D4_D5_excluding_rows_with_stat_err_gt_1mag={k: ({kk: (r4(vv) if not isinstance(vv, list) else [r4(t) for t in vv])
                                                        for kk, vv in v.items()}) for k, v in ph["G_goodrows_robustness"].items()})
    for k, v in out["posthoc_not_prespecified"]["step_sd_from_own_covariances"].items():
        st = out["matched_SNe_D4"][k]["step_mag"]
        v["step_over_quadrature"] = r4(abs(st) / v["sd_sys_quadrature"])
    json.dump(out, open(os.path.join(R, "results.json"), "w"), indent=1)
    print(json.dumps(out["decisions"], indent=1))
    print(json.dumps(out["offsets"], indent=1))
    print(json.dumps(out["shared_observation_correlation_D7"], indent=1))
    print(json.dumps(out["posthoc_not_prespecified"]["step_sd_from_own_covariances"], indent=1))


if __name__ == "__main__":
    main()
