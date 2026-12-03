"""Run the complete analysis and write machine-readable results.

Selection rule (fixed before looking at outcomes): every pure fluid for which
  (i)   CoolProp ships a Helmholtz-energy reference equation of state,
  (ii)  the lower temperature limit of that EOS is the real triple point
        (|T_t(EOS) - T_m(CRC)| < 1.5 K), and
  (iii) the CRC Handbook (via the `chemicals` package) lists an enthalpy of fusion.
Nothing is fitted.  Outputs go to results/.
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

from hsi import Liquid, build_adiabat, close_triple_point, Crystal, melting_curve

warnings.filterwarnings("ignore")
RGAS = 8.314462618
os.makedirs("results", exist_ok=True)
raw = {r["name"]: r for r in csv.DictReader(open("data/triple_point_table_raw.csv"))}

ATOMS = {"Argon", "Krypton", "Xenon", "Neon"}
LINEAR = {"CarbonDioxide", "NitrousOxide", "CarbonylSulfide", "Chlorine", "Nitrogen", "Oxygen", "Fluorine",
          "CarbonMonoxide", "Hydrogen", "HydrogenChloride"}
QUANTUM = {"Hydrogen", "ParaHydrogen", "OrthoHydrogen", "Deuterium", "Helium"}   # de Boer parameter > ~1


def meta(name):
    j = json.loads(get_fluid_param_string(name, "JSON"))[0]
    eos = j["EOS"][0]
    ml = j.get("ANCILLARIES", {}).get("melting_line")
    out = dict(eos_ref=eos.get("BibTeX_EOS", ""), melt_ref="", melt_Tmax=float("nan"), melt_parts=0)
    if ml:
        out["melt_ref"] = ml.get("BibTeX", "")
        parts = ml["parts"]
        out["melt_parts"] = len(parts)
        try:
            # A second segment means a solid-solid-liquid triple point: beyond it a DIFFERENT crystal coexists
            # with the liquid, so the comparison is restricted to the first segment.
            tmax = float(parts[0].get("T_max", "nan"))
            if len(parts) > 1:
                t2 = parts[1].get("T_0", parts[1].get("T_min"))
                if t2 is not None:
                    tmax = min(tmax, float(t2))
            out["melt_Tmax"] = tmax
        except Exception:
            pass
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


rows, curves = [], {}
names = [n for n, r in raw.items() if r["Hfus"] and r["Tm_crc"] not in ("", "None")
         and abs(float(r["Tt"]) - float(r["Tm_crc"])) < 1.5]
for name in names:
    try:
        liq = Liquid(name)
    except Exception as e:
        print("skip", name, e)
        continue
    Hf = float(raw[name]["Hfus"])
    m = meta(name)
    R, Tt = liq.R, liq.Tt
    l0 = liq.props(liq.rho0, Tt)
    dS = Hf / Tt
    row = dict(name=name, formula=raw[name]["formula"], Tt=Tt, Tc=liq.Tc, pt=liq.pt, rho_l=liq.rho0, Hfus=Hf,
               dS_R=dS / RGAS, sres_l=l0["s"] / R, cvres_l=l0["cv"] / R, gamma_l=l0["gam"],
               betaV=l0["betaV"], KT=l0["KT"], eos_ref=m["eos_ref"], eos_pmax=liq.pmax,
               melt_ref=m["melt_ref"], melt_Tmax=m["melt_Tmax"], melt_parts=m["melt_parts"],
               quantum=int(name in QUANTUM), plastic=int(dS / RGAS < 2.5 and name not in ATOMS))
    row["f"] = 3 if (name in ATOMS or row["plastic"]) else (5 if name in LINEAR else 6)
    # ---- experiment -----------------------------------------------------------------------------
    slope_exp = liq.melt_slope_exp() if liq.has_melt else float("nan")
    row["slope_exp"] = slope_exp
    row["x_exp"] = dS / slope_exp * liq.rho0 if np.isfinite(slope_exp) else float("nan")
    row["Gamma_exp"] = l0["KT"] / (Tt * (slope_exp - l0["betaV"])) if np.isfinite(slope_exp) else float("nan")
    # ---- baselines ------------------------------------------------------------------------------
    row["slope_L0"] = l0["betaV"] + l0["KT"] / (l0["gam"] * Tt)          # liquid-only adiabat rule
    dVt = (dS - RGAS * math.log(2)) / l0["betaV"]
    row["slope_tallon"] = dS / dVt if dVt > 0 else float("nan")          # Tallon (1980)
    # ---- one-line closure -----------------------------------------------------------------------
    tc = None
    try:
        ad = build_adiabat(liq, rho_max_ratio=1.8, n=220)
        tc = close_triple_point(liq, ad, Hf)
    except Exception as e:
        ad = None
    if tc is None:
        row.update(x_pred=float("nan"), slope_pred=float("nan"), rho_s_pred=float("nan"), T_ref=float("nan"),
                   p_ref=float("nan"), gamma_ref=float("nan"), Gamma_pred=float("nan"))
    else:
        row.update(x_pred=tc.x, slope_pred=tc.slope, rho_s_pred=tc.rho_s, T_ref=tc.T_ad, p_ref=tc.p_ad,
                   gamma_ref=tc.gam_s, Gamma_pred=l0["KT"] / (Tt * (tc.slope - l0["betaV"])))
    try:
        row["x_pred_iso"] = iso_variant(liq, Hf)
    except Exception:
        row["x_pred_iso"] = float("nan")
    # ---- melting curve --------------------------------------------------------------------------
    for k in ("curve_Tcap", "curve_Pcap_exp", "curve_Pratio_cap", "curve_Terr_mean", "curve_Terr_max",
              "curve_shift_err_cap", "adiabat_Terr_mean", "adiabat_shift_err_cap", "curve_fsens"):
        row[k] = float("nan")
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
json.dump(dict(coolprop=CoolProp.__version__, n_fluids=len(rows)), open("results/run_info.json", "w"))
print(len(rows), "fluids;", len(curves), "melting curves")
