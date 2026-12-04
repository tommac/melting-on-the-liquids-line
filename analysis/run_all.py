"""Run the complete analysis and write machine-readable results (version 2).

Inputs   data/fusion_inputs.csv      audited calorimetric inputs and substance selection (build_inputs.py)
Outputs  results/triple_point.csv    one row per selected substance: inputs, baselines, closure, sensitivities
         results/melting_curves.json predicted and measured melting curves
         results/eos_alternatives.json  closure re-solved with a second published equation of state (3 fluids)
         results/closure_roots.json  every root of Eq. (7) with residual, bulk moduli and EOS limits (Version 3)
         results/curve_diagnostics.json  the followed branch along each predicted curve and where it ends (Version 3)
         results/common_pressures.json  measured, predicted and adiabat melting temperatures at common pressures (Version 3)
         results/run_info.json

Nothing is fitted anywhere.  Run from the repository root:
    PYTHONPATH=analysis .venv/bin/python analysis/run_all.py
"""
from __future__ import annotations

import csv
import json
import math
import os
import warnings

import numpy as np
import CoolProp
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import get_fluid_param_string
from scipy.optimize import brentq

from hsi import (Liquid, build_adiabat, close_triple_point, Crystal, melting_curve, melting_segments,
                 adiabat_identity_error, close_triple_point_perturbed, isochoric_curvature, closure_roots,
                 melt_slope_report, adiabat_extent, closure_root_table, melting_curve_track, melting_branch_end, crystal_KT)

warnings.filterwarnings("ignore")
RGAS = 8.314462618
os.makedirs("results", exist_ok=True)
inp = {r["name"]: r for r in csv.DictReader(open("data/fusion_inputs.csv")) if r["selected"] == "1"}

# independent calorimetric values for the substances the NIST WebBook does not cover (curated, with sources)
try:
    ALT = {r["name"]: float(r["Hfus_alt"]) for r in csv.DictReader(open("data/fusion_independent.csv")) if r["Hfus_alt"]}
except FileNotFoundError:
    ALT = {}

ATOMS = {"Argon", "Krypton", "Xenon", "Neon"}
LINEAR = {"CarbonDioxide", "NitrousOxide", "CarbonylSulfide", "Chlorine", "Nitrogen", "Oxygen", "Fluorine",
          "CarbonMonoxide", "Hydrogen", "HydrogenChloride"}
QUANTUM = {"Hydrogen", "ParaHydrogen", "OrthoHydrogen", "Deuterium", "Helium"}   # de Boer parameter > ~1
# Molecules with internal rotation about C-C single bonds between heavy atoms (conformers): fixed list, used only
# to report subgroup statistics.  C3 and shorter have no conformers and count as rigid.
FLEXIBLE = {"n-Butane", "n-Pentane", "Isopentane", "n-Hexane", "Isohexane", "n-Heptane", "n-Octane", "n-Nonane",
            "n-Decane", "n-Undecane", "n-Dodecane", "1-Butene", "n-Perfluorobutane", "n-Perfluorohexane",
            "Dichloroethane", "EthylBenzene", "Tetrahydrofuran", "R113", "R115", "R116", "R143a", "R218"}
HBOND = {"Methanol", "Ethanol", "Water", "Ammonia", "HydrogenChloride"}
EPS = 0.02      # relative step for the sensitivity coefficients


def meta(name):
    j = json.loads(get_fluid_param_string(name, "JSON"))[0]
    eos = j["EOS"][0]
    segs = melting_segments(name)
    out = dict(eos_ref=eos.get("BibTeX_EOS", ""), melt_ref="", melt_form="", melt_Tmax=float("nan"), melt_parts=len(segs))
    if segs:
        out["melt_ref"], out["melt_form"] = segs[0]["ref"], segs[0]["form"]
        # A second segment means that another crystal coexists with the liquid there: the comparison stops at the
        # end of the first segment.
        out["melt_Tmax"] = float(segs[0].get("T_max", "nan"))
    return out


def iso_variant(liq: Liquid, Hf: float):
    """Robustness check: reference liquid at the crystal's density AND temperature (metastable compressed liquid)."""
    R, Tt, rl, pt = liq.R, liq.Tt, liq.rho0, liq.pt
    l0 = liq.props(rl, Tt)

    def P(rho):
        a = liq.props(rho, Tt)
        if a["cv"] <= 0 or a["gam"] <= 0:
            raise ValueError
        us = l0["u"] - (Hf - pt * (1 / rl - 1 / rho))
        return rho * (R * Tt + a["W"] + a["gam"] * (us - a["u"]))

    prev = None
    for r in np.linspace(rl * 1.002, rl * 1.45, 70):
        try:
            v = P(r) - pt
        except Exception:
            prev = None
            continue
        if prev is not None and prev[1] * v < 0:
            rs = brentq(lambda q: P(q) - pt, prev[0], r, xtol=1e-7)
            return (1 / rl - 1 / rs) * rl
        prev = (r, v)
    return float("nan")


def log_sens(f0, f1, eps):
    """d ln f / d ln(parameter) from a one-sided step of relative size eps."""
    if f0 is None or f1 is None:
        return float("nan")
    return math.log(f1 / f0) / math.log(1.0 + eps)


NANKEYS = ("x_pred", "slope_pred", "rho_s_pred", "T_ref", "p_ref", "gamma_ref", "Gamma_pred", "x_pred_iso",
           "x_pred_crc", "slope_pred_crc", "x_pred_quad", "slope_pred_quad", "S_H", "S_gamma", "S_W", "identity_err",
           "n_roots", "root2_ratio", "adiabat_end_ratio", "cv_over_cvres_ref", "Hfus_alt", "slope_pred_alt",
           "curve_Tcap", "curve_Pcap_exp", "curve_Pratio_cap", "curve_Terr_mean", "curve_Terr_max",
           "curve_shift_err_cap", "adiabat_Terr_mean", "adiabat_shift_err_cap", "curve_fsens", "curve_shift_err_half",
           "adiabat_shift_err_half", "betaV_ref", "rhoR_ref", "curve_Phalf_exp", "curve_fsens_rise_half", "curve_fsens_rise_double")
P_COMMON = (10e6, 20e6, 50e6, 100e6, 200e6, 500e6, 1000e6)     # Pa; Version 3, errors at common pressures

rows, curves, roots_all, diag_all, common = [], {}, {}, {}, {}
for name, r_in in inp.items():
    try:
        liq = Liquid(name)
    except Exception as e:
        print("skip", name, e)
        continue
    Hf = float(r_in["Hfus"])
    Hf_crc = float(r_in["Hfus_crc"])
    m = meta(name)
    R, Tt = liq.R, liq.Tt
    l0 = liq.props(liq.rho0, Tt)
    cv_total_l = liq.AS.cvmolar()                      # the state was just set by props()
    dS = Hf / Tt
    row = dict(name=name, formula=r_in["formula"], Tt=Tt, Tc=liq.Tc, pt=liq.pt, rho_l=liq.rho0, Hfus=Hf,
               dS_R=dS / RGAS, sres_l=l0["s"] / R, cvres_l=l0["cv"] / R, gamma_l=l0["gam"],
               betaV=l0["betaV"], KT=l0["KT"], eos_ref=m["eos_ref"], eos_pmax=liq.pmax,
               eos_Tmax=liq.AS.Tmax(),
               melt_ref=m["melt_ref"], melt_Tmax=m["melt_Tmax"], melt_parts=m["melt_parts"],
               quantum=int(name in QUANTUM), plastic=int(dS / RGAS < 2.5 and name not in ATOMS),
               cv_over_cvres_l=cv_total_l / l0["cv"] if l0["cv"] != 0 else float("nan"))
    row["f"] = 3 if (name in ATOMS or row["plastic"]) else (5 if name in LINEAR else 6)
    # ---- provenance (new in v2) --------------------------------------------------------------------
    row.update(Hfus_crc=Hf_crc, Hfus_source=r_in["Hfus_source"], in_v1=int(r_in["in_v1"]),
               flexible=int(name in FLEXIBLE), hbond=int(name in HBOND), melt_form=m["melt_form"],
               applicable=int(l0["gam"] > 0 and l0["cv"] > 0 and name not in QUANTUM))
    # ---- experiment -----------------------------------------------------------------------------
    # Version 3: the analytic derivative at Tt of the segment that passes through the triple point (hsi.melt_slope_report);
    # the forward difference of Versions 1 and 2 is kept in the *_forward columns for the comparison table.
    mr = melt_slope_report(liq) if liq.has_melt else {}
    slope_exp = mr.get("slope", float("nan"))
    slope_fwd = mr.get("slope_forward", float("nan"))
    row["slope_exp"] = slope_exp
    row["x_exp"] = dS / slope_exp * liq.rho0 if np.isfinite(slope_exp) else float("nan")
    row["Gamma_exp"] = l0["KT"] / (Tt * (slope_exp - l0["betaV"])) if np.isfinite(slope_exp) else float("nan")
    # Consistency screen of the MEASURED slope (independent of the closure): along the melting line
    # d ln(rho_l)/dP = (1 - beta_V/(dP/dT))/K_T, so beta_V/(dP/dT) >= 1 would make the freezing liquid less dense as
    # the pressure rises.  Written this way the screen does not depend on the sign of the slope (Version 3; Versions 1
    # and 2 used dP/dT > beta_V, which a negative slope such as that of ice Ih fails).
    row["slope_exp_over_betaV"] = slope_exp / l0["betaV"] if np.isfinite(slope_exp) else float("nan")
    row["screen_ok"] = int(l0["betaV"] / slope_exp < 1) if np.isfinite(slope_exp) else ""
    row.update(slope_exp_forward=slope_fwd,
               x_exp_forward=dS / slope_fwd * liq.rho0 if np.isfinite(slope_fwd) else float("nan"),
               screen_ok_forward=int(slope_fwd > l0["betaV"]) if np.isfinite(slope_fwd) else "",
               melt_segment=mr.get("segment", ""), melt_side=mr.get("side", ""),
               melt_p_at_Tt=mr.get("p_seg_at_Tt", float("nan")), melt_T_star=mr.get("T_star", float("nan")),
               slope_exp_T_star=mr.get("slope_at_T_star", float("nan")))
    # ---- baselines ------------------------------------------------------------------------------
    row["slope_L0"] = l0["betaV"] + l0["KT"] / (l0["gam"] * Tt)          # liquid-only adiabat rule
    dVt = (dS - RGAS * math.log(2)) / l0["betaV"]
    row["slope_tallon"] = dS / dVt if dVt > 0 else float("nan")          # R ln 2 rule, Eq. (12)
    for k in NANKEYS:
        row[k] = float("nan")
    # ---- one-line closure -----------------------------------------------------------------------
    tc, ad = None, None
    try:
        ad = build_adiabat(liq, rho_max_ratio=1.8, n=220)
        tc = close_triple_point(liq, ad, Hf)
    except Exception:
        ad = None
    if tc is not None:
        row.update(x_pred=tc.x, slope_pred=tc.slope, rho_s_pred=tc.rho_s, T_ref=tc.T_ad, p_ref=tc.p_ad,
                   gamma_ref=tc.gam_s, Gamma_pred=l0["KT"] / (Tt * (tc.slope - l0["betaV"])),
                   identity_err=adiabat_identity_error(ad))
        qref = liq.props(tc.rho_s, tc.T_ad)                # reference state of Eq. (6')
        row["cv_over_cvres_ref"] = liq.AS.cvmolar() / qref["cv"]
        # gamma = (beta_V - rho R)/(rho cv_res): Version 3 propagates the subtraction (summary_stats.py)
        row.update(betaV_ref=qref["betaV"], rhoR_ref=tc.rho_s * R)
        roots = closure_roots(liq, ad, Hf)
        row.update(n_roots=len(roots), root2_ratio=roots[1] if len(roots) > 1 else float("nan"),
                   adiabat_end_ratio=float(ad.rho[-1] / ad.rho[0]))
        # closure with the CRC value as tabulated (differs from the main result only where the phase rule acted)
        tcc = tc if Hf_crc == Hf else close_triple_point(liq, ad, Hf_crc)
        if tcc is not None:
            row.update(x_pred_crc=tcc.x, slope_pred_crc=tcc.slope)
        # closure with an independent calorimetric value, where one was found
        if name in ALT:
            tca = close_triple_point(liq, ad, ALT[name])
            row.update(Hfus_alt=ALT[name], slope_pred_alt=tca.slope if tca else float("nan"))
        # sensitivity coefficients d ln(slope) / d ln(input)
        t0 = close_triple_point_perturbed(liq, ad, Hf)
        if t0 is not None:
            tH = close_triple_point_perturbed(liq, ad, Hf * (1 + EPS))
            tg = close_triple_point_perturbed(liq, ad, Hf, eps_gamma=EPS)
            tW = close_triple_point_perturbed(liq, ad, Hf, eps_W=EPS)
            row.update(S_H=log_sens(t0.slope, tH.slope if tH else None, EPS),
                       S_gamma=log_sens(t0.slope, tg.slope if tg else None, EPS),
                       S_W=log_sens(t0.slope, tW.slope if tW else None, EPS))
        # exploratory variant: quadratic continuation of the line with the liquid's own isochoric curvature
        try:
            tq = close_triple_point_perturbed(liq, ad, Hf, kappa=isochoric_curvature(liq, ad))
            if tq is not None:
                row.update(x_pred_quad=tq.x, slope_pred_quad=tq.slope)
        except Exception:
            pass
    try:
        row["x_pred_iso"] = iso_variant(liq, Hf)
    except Exception:
        pass
    # ---- Version 3: every root of Eq. (7), and where the adiabat table ends and why ----------------------------
    if row["applicable"] and liq.has_melt:
        try:
            ext = adiabat_extent(liq, rho_max_ratio=1.8, n=220)
        except Exception as ex:
            ext = dict(end_ratio=float("nan"), reason="error: " + str(ex)[:80])
        rec = dict(adiabat_end_ratio=ext["end_ratio"], adiabat_end_reason=ext["reason"], eos_pmax=liq.pmax,
                   eos_Tmax=liq.AS.Tmax(), roots=[])
        if tc is not None:
            rec["roots"] = closure_root_table(liq, ad, Hf, row["f"])
        elif ad is not None and len(ad.rho) > 3:
            from hsi import closure_function
            F = closure_function(liq, ad, Hf)
            grid = np.linspace(liq.rho0 * 1.001, ad.rho[-1] * 0.999, 400)
            vals = [F(r) / (R * Tt) for r in grid]
            rec.update(F_over_RT_min=float(min(vals)), F_over_RT_max=float(max(vals)), F_over_RT_end=float(vals[-1]))
        roots_all[name] = rec
    # ---- melting curve --------------------------------------------------------------------------
    if tc is not None and liq.has_melt and not row["quantum"]:
        pcap = min(liq.pmax, 1.0e9)
        Tcap = Tt
        Tmax = m["melt_Tmax"] if np.isfinite(m["melt_Tmax"]) and m["melt_Tmax"] < 5000 else Tt * 4
        for T in np.linspace(Tt * 1.005, Tmax, 600):
            try:
                pe = liq.p_melt_exp(T)
            except Exception:
                break
            if not np.isfinite(pe) or pe > pcap:
                break
            Tcap = T
        if Tcap > Tt * 1.03:
            try:
                cr = Crystal(liq, ad, tc, row["f"])
                pe_cap0 = liq.p_melt_exp(Tcap)
                mc = np.zeros((0, 6))
                for ext in (1.12, 1.3, 1.6):
                    mc = melting_curve(liq, cr, tc, Tt + (Tcap - Tt) * ext, n=110)
                    if len(mc) > 5 and mc[-1, 1] > pe_cap0:
                        break
            except Exception:
                mc = np.zeros((0, 6))
            if len(mc) > 5:
                Tp, Pp = mc[:, 0], mc[:, 1]
                Tg = np.linspace(Tt + 0.1 * (Tcap - Tt), Tcap, 30)
                e, ea = [], []
                for T in Tg:
                    pe = liq.p_melt_exp(T)
                    if Pp[0] < pe < Pp[-1]:
                        e.append(np.interp(pe, Pp, Tp) / T - 1)
                    if ad.p[0] < pe < ad.p[-1]:
                        ea.append(np.interp(pe, ad.p, ad.T) / T - 1)
                e, ea = np.array(e), np.array(ea)
                pe_cap = liq.p_melt_exp(Tcap)
                row["curve_Tcap"], row["curve_Pcap_exp"] = Tcap, pe_cap
                if len(e):
                    row["curve_Terr_mean"] = float(np.mean(np.abs(e)))
                    row["curve_Terr_max"] = float(e[np.argmax(np.abs(e))])
                if Tcap <= Tp[-1]:
                    row["curve_Pratio_cap"] = float(np.interp(Tcap, Tp, Pp) / pe_cap)
                if Pp[0] < pe_cap < Pp[-1]:
                    row["curve_shift_err_cap"] = float((np.interp(pe_cap, Pp, Tp) - Tt) / (Tcap - Tt) - 1)
                if len(ea):
                    row["adiabat_Terr_mean"] = float(np.mean(np.abs(ea)))
                if ad.p[0] < pe_cap < ad.p[-1]:
                    row["adiabat_shift_err_cap"] = float((np.interp(pe_cap, ad.p, ad.T) - Tt) / (Tcap - Tt) - 1)
                # the same error half-way up the range (in temperature)
                Th = Tt + 0.5 * (Tcap - Tt)
                peh = liq.p_melt_exp(Th)
                row["curve_Phalf_exp"] = peh
                if Pp[0] < peh < Pp[-1]:
                    row["curve_shift_err_half"] = float((np.interp(peh, Pp, Tp) - Tt) / (Th - Tt) - 1)
                if ad.p[0] < peh < ad.p[-1]:
                    row["adiabat_shift_err_half"] = float((np.interp(peh, ad.p, ad.T) - Tt) / (Th - Tt) - 1)
                # sensitivity to the crystal heat-capacity parameter f (halve / double)
                try:
                    sens = []
                    for ff in (0.5 * row["f"], 2.0 * row["f"]):
                        mc2 = melting_curve(liq, Crystal(liq, ad, tc, ff), tc, Tp[-1], n=60)
                        if len(mc2) > 5 and mc2[0, 1] < pe_cap < mc2[-1, 1]:
                            sens.append(np.interp(pe_cap, mc2[:, 1], mc2[:, 0]))
                    if len(sens) == 2 and Pp[0] < pe_cap < Pp[-1]:
                        row["curve_fsens"] = float((max(sens) - min(sens)) / np.interp(pe_cap, Pp, Tp))
                except Exception:
                    pass
                # Version 3: the same sensitivity in units of the predicted rise, each direction separately, with curves
                # long enough to reach the cap pressure for every fluid
                fs_v3 = {}
                try:
                    Tq = float(np.interp(pe_cap, Pp, Tp))
                    for lab, ff in (("half", 0.5 * row["f"]), ("double", 2.0 * row["f"])):
                        crf = Crystal(liq, ad, tc, ff)
                        mc3 = melting_curve(liq, crf, tc, Tt + 2.5 * (Tcap - Tt), n=150)
                        reached = len(mc3) > 5 and mc3[0, 1] < pe_cap < mc3[-1, 1]
                        if reached:
                            row["curve_fsens_rise_" + lab] = float((np.interp(pe_cap, mc3[:, 1], mc3[:, 0]) - Tq) / (Tq - Tt))
                        fs_v3[lab] = dict(f=ff, KT_crystal_Tt=crystal_KT(crf, tc.rho_s, Tt), reached_cap=int(reached))
                        if not reached:                   # where and why the branch of this crystal ends
                            fs_v3[lab]["end"] = melting_branch_end(liq, crf, tc, Tt + 2.5 * (Tcap - Tt))
                except Exception:
                    pass
                # ---- Version 3: the followed branch along the curve, where it ends, and common pressures -------
                try:
                    diag_all[name] = dict(track=melting_curve_track(liq, cr, mc, n_points=8),
                                          end=melting_branch_end(liq, cr, tc, Tt + 3.0 * (Tcap - Tt)),
                                          p_cap=pe_cap, T_cap=Tcap, KT_crystal_Tt=crystal_KT(cr, tc.rho_s, Tt), fsens=fs_v3)
                except Exception as ex:
                    diag_all[name] = dict(error=str(ex)[:200])
                cp = []
                for P in P_COMMON:
                    if not (liq.pt < P <= pe_cap and Pp[0] < P < Pp[-1]):
                        continue
                    try:
                        Te = brentq(lambda T: liq.p_melt_exp(T) - P, Tt, Tcap, xtol=1e-9)
                    except Exception:
                        continue
                    cp.append(dict(P=P, T_exp=Te, T_pred=float(np.interp(P, Pp, Tp)),
                                   T_adiabat=float(np.interp(P, ad.p, ad.T)) if ad.p[0] < P < ad.p[-1] else float("nan")))
                common[name] = dict(Tt=Tt, pt=liq.pt, slope_pred=tc.slope, slope_L0=row["slope_L0"], points=cp)
                curves[name] = dict(Tt=Tt, Tcap=Tcap, T=Tp.tolist(), P=Pp.tolist(), rho_l=mc[:, 2].tolist(),
                                    rho_s=mc[:, 3].tolist(), dS_R=mc[:, 4].tolist(), x=mc[:, 5].tolist(),
                                    ad_T=ad.T.tolist(), ad_P=ad.p.tolist(),
                                    exp_T=np.linspace(Tt, Tcap, 80).tolist(),
                                    exp_P=[liq.p_melt_exp(T) if T > Tt else liq.pt for T in np.linspace(Tt, Tcap, 80)])
    rows.append(row)
    r = row
    print(f"{name:18s} x_pred={r['x_pred']*100:6.2f}% x_exp={r['x_exp']*100:6.2f}%  slope pred/exp={r['slope_pred']/r['slope_exp'] if np.isfinite(r['slope_exp']) else float('nan'):5.2f}"
          f"  curve |dT|/T mean={r['curve_Terr_mean']*100:5.2f}% shift err={r['curve_shift_err_cap']*100:6.1f}% (adiabat {r['adiabat_shift_err_cap']*100:6.1f}%)")

with open("results/triple_point.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
json.dump(curves, open("results/melting_curves.json", "w"))


def _clean(o):
    """JSON-safe copy: numpy scalars to float, non-finite numbers to None."""
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(float(o)) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


json.dump(_clean(roots_all), open("results/closure_roots.json", "w"), indent=1)
json.dump(_clean(diag_all), open("results/curve_diagnostics.json", "w"), indent=1)
json.dump(_clean(common), open("results/common_pressures.json", "w"), indent=1)

# ---- the same closure with a second, independently published equation of state ---------------------------
# CoolProp ships two equations of state for three fluids of the test set.  Re-solving Eq. (7) with the second one
# measures how much of the prediction depends on which equation of state is used.
alt = {}
for name in ("Neon", "n-Pentane", "Methanol"):
    if name not in inp:
        continue
    j = json.loads(get_fluid_param_string(name, "JSON"))[0]
    if len(j["EOS"]) < 2:
        continue
    Hf = float(inp[name]["Hfus"])
    rec = []
    for i, eos in enumerate(j["EOS"][:2]):
        tag = name if i == 0 else name + "-EOS2"
        if i:
            jj = json.loads(json.dumps(j))
            jj["EOS"] = [eos]
            jj["INFO"].update(NAME=tag, ALIASES=[], CAS=tag, REFPROP_NAME="N/A")
            CP.add_fluids_as_JSON("HEOS", json.dumps([jj]))
        liq = Liquid(tag)
        l0 = liq.props(liq.rho0, liq.Tt)
        tc = close_triple_point(liq, build_adiabat(liq, rho_max_ratio=1.8, n=220), Hf)
        rec.append(dict(eos_ref=eos.get("BibTeX_EOS", ""), eos_pmax=liq.pmax, gamma_l=l0["gam"],
                        slope_L0=l0["betaV"] + l0["KT"] / (l0["gam"] * liq.Tt),
                        slope_pred=tc.slope if tc else float("nan"), x_pred=tc.x if tc else float("nan"),
                        p_ref=tc.p_ad if tc else float("nan")))
    alt[name] = rec
    print(f"{name}: slope with {rec[0]['eos_ref']} {rec[0]['slope_pred']/1e6:.3f}, with {rec[1]['eos_ref']} {rec[1]['slope_pred']/1e6:.3f} MPa/K")
json.dump(alt, open("results/eos_alternatives.json", "w"), indent=1)
# ---- isobutane: the three measured melting points behind its correlation (Goodwin 1979, private communication of
# S. E. Babb), compared directly with the predicted curve.  They lie far above the pressure limit of the equation of state.
iso_pts = []
if "IsoButane" in inp and os.path.exists("data/isobutane_points.csv"):
    liq = Liquid("IsoButane")
    ad = build_adiabat(liq, rho_max_ratio=1.8, n=220)
    tc = close_triple_point(liq, ad, float(inp["IsoButane"]["Hfus"]))
    mc = melting_curve(liq, Crystal(liq, ad, tc, 6), tc, 200.0, n=160)
    for r_ in csv.DictReader(open("data/isobutane_points.csv")):
        T, P = float(r_["T_K"]), float(r_["P_bar"]) * 1e5
        Tp = float(np.interp(P, mc[:, 1], mc[:, 0]))
        Ta = float(np.interp(P, ad.p, ad.T))
        iso_pts.append(dict(T=T, P=P, T_pred=Tp, T_adiabat=Ta, rise_err=(Tp - liq.Tt) / (T - liq.Tt) - 1,
                            rise_err_adiabat=(Ta - liq.Tt) / (T - liq.Tt) - 1, P_correlation=liq.p_melt_exp(T) if T <= 127 else float("nan"),
                            p_over_pmax=P / liq.pmax))
        print(f"isobutane {P/1e6:.0f} MPa: measured {T:.1f} K, predicted {Tp:.1f} K ({100*iso_pts[-1]['rise_err']:+.0f} % in the rise)")
json.dump(iso_pts, open("results/isobutane_points.json", "w"), indent=1)
json.dump(dict(coolprop=CoolProp.__version__, n_fluids=len(rows), n_curves=len(curves), sensitivity_step=EPS),
          open("results/run_info.json", "w"))
print(len(rows), "fluids;", len(curves), "melting curves")
