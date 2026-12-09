"""Version 5 of the study: calculations added for certXiv's review of the paper's v3 (manuscript Version 4).

  1. Isobutane near its triple point.  The melting pressures that the closure (Eq. 11) and the CoolProp correlation
     predict at T_t + 1 ... 10 K, their difference, and the precision a single equilibrium measurement needs to tell
     them apart (the two predictions are 24 and 13 MPa at T_t + 5 K = 118.7 K).
  2. n-Butane.  CoolProp caps its equation of state at 12 MPa, which leaves a compared range below 3 % of T_t, and the
     curve was excluded by the range rule of Section 3.5.  The published formulation (Buecker and Wagner 2006) states a
     range to 69 MPa, the upper end of its fitted p-rho-T data.  The closure's melting curve is compared with the
     correlation up to 69 MPa by the method of analysis/run_all.py, as a supplementary comparison outside the benchmark
     (the 18-curve benchmark is not changed).
  3. Xenon (no melting correlation in the data set; Table 3 lists the closure's initial slope as a prediction).  The
     secant of the closure's melting line between the two lowest-pressure melting points of Michels and Prins (1962),
     against the secant of those two points.  A secant, not an initial slope: it is independent of the triple point.
  4. Isobutane at 295 K, where freezing near 1.41 GPa has been reported: where the closure's predicted line is at that
     temperature, far outside the range of the equation of state (reported for completeness, not as a test).

  5. Carbon dioxide: the closure with Ancsin's enthalpy of fusion (8802 J/mol) in place of the CRC value, and Eq. (1) with the
     crystal volume of Krupskii et al. (28.56 cm3/mol), both as quoted in NIST IR 8608 (alternative inputs, not a benchmark).

No melting-curve parameter is fitted.  Inputs: results/triple_point.csv (run_all.py), data/xenon_melting.csv.  Output: results/revision5.json.
Run from the repository root:   PYTHONPATH=analysis .venv/bin/python analysis/revision5.py
"""
from __future__ import annotations

import csv
import json
import math
import warnings

import numpy as np
from scipy.optimize import brentq

from hsi import Liquid, build_adiabat, close_triple_point, Crystal, melting_curve

warnings.filterwarnings("ignore")
TP = {r["name"]: r for r in csv.DictReader(open("results/triple_point.csv"))}
ATM = 101325.0


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def setup(name):
    """The closure exactly as in run_all.py: adiabat to 1.8 times the liquid density, Eq. (7), crystal of Eq. (11)."""
    r = TP[name]
    liq = Liquid(name)
    ad = build_adiabat(liq, rho_max_ratio=1.8, n=220)
    tc = close_triple_point(liq, ad, fnum(r["Hfus"]))
    cr = Crystal(liq, ad, tc, fnum(r["f"]))
    if abs(tc.rho_s / fnum(r["rho_s_pred"]) - 1) > 1e-9:
        raise SystemExit("%s: closure differs from results/triple_point.csv" % name)
    return liq, ad, tc, cr


def T_on_curve(mc, p):
    """Temperature of a predicted melting curve (rows of melting_curve) at pressure p, by linear interpolation."""
    Tp, Pp = mc[:, 0], mc[:, 1]
    if not Pp[0] <= p <= Pp[-1]:
        raise ArithmeticError("pressure %.3g Pa outside the computed curve (%.3g to %.3g Pa)" % (p, Pp[0], Pp[-1]))
    return float(np.interp(p, Pp, Tp))


out = {}

# ==== 1. isobutane near the triple point =====================================================================================
liq, ad, tc, cr = setup("IsoButane")
Tt = liq.Tt
mc = melting_curve(liq, cr, tc, Tt + 10.0, n=201)
if len(mc) < 201:
    raise SystemExit("isobutane: predicted melting line ends below T_t + 10 K")
rows = []
for dT in (1.0, 2.0, 3.0, 5.0, 10.0):
    T = Tt + dT
    p_cl = float(np.interp(T, mc[:, 0], mc[:, 1]))
    p_co = liq.p_melt_exp(T)
    # local slopes dP/dT of the two lines at T (central differences)
    s_cl = float(np.interp(T + 0.05, mc[:, 0], mc[:, 1]) - np.interp(T - 0.05, mc[:, 0], mc[:, 1])) / 0.1
    s_co = (liq.p_melt_exp(T + 0.05) - liq.p_melt_exp(T - 0.05)) / 0.1
    # at the correlation's pressure, the closure's temperature (how far apart the lines are in temperature)
    T_cl_at_pco = T_on_curve(mc, p_co)
    dP = p_cl - p_co
    rows.append(dict(dT=dT, T=T, p_closure_MPa=p_cl / 1e6, p_correlation_MPa=p_co / 1e6, dp_MPa=dP / 1e6,
                     slope_closure_MPa_K=s_cl / 1e6, slope_correlation_MPa_K=s_co / 1e6,
                     dT_at_p_correlation_K=T - T_cl_at_pco,
                     # a measured point (T, p) decides between the lines at the 95 % level (k = 2) if its combined standard
                     # uncertainty, expressed in pressure along the steeper line, is below a quarter of their separation
                     u_p_needed_MPa=abs(dP) / 4 / 1e6,
                     u_T_needed_K=abs(dP) / 4 / max(s_cl, s_co)))
out["isobutane_near_tp"] = dict(Tt=Tt, rows=rows)

# ==== 4. isobutane at 295 K (far outside the equation of state; for completeness) ===========================================
try:
    mc295 = melting_curve(liq, cr, tc, 295.0, n=400)
    reached = len(mc295) == 400 and abs(mc295[-1, 0] - 295.0) < 1e-9
    out["isobutane_295K"] = dict(reached=int(reached), T_end=float(mc295[-1, 0]) if len(mc295) else None,
                                 p_end_MPa=float(mc295[-1, 1]) / 1e6 if len(mc295) else None,
                                 rho_s_end_ratio=float(mc295[-1, 3] / liq.rho0) if len(mc295) else None,
                                 table_end_ratio=float(ad.rho[-1] / liq.rho0), p_ref_end_MPa=float(ad.p_ad(mc295[-1, 3])) / 1e6 if len(mc295) else None,
                                 eos_pmax_MPa=liq.pmax / 1e6)
    try:                                                                  # the Simon correlation, far outside its 114-372 MPa basis
        out["isobutane_295K"]["p_correlation_MPa"] = liq.p_melt_exp(295.0) / 1e6
    except Exception:                                                     # noqa: BLE001
        out["isobutane_295K"]["p_correlation_MPa"] = None
except Exception as ex:                                                   # noqa: BLE001
    out["isobutane_295K"] = dict(reached=0, error=str(ex))

# ==== 2. n-butane up to the published range of its equation of state ===========================================================
P_PUBLISHED = 69.0e6                       # Buecker and Wagner (2006): fitted p-rho-T data to 69 MPa (data/eos_coverage.csv)
liq, ad, tc, cr = setup("n-Butane")
Tt = liq.Tt
r_ = TP["n-Butane"]


def Tcap_for(pcap):
    """As analysis/run_all.py: the highest temperature of a 600-point grid from 1.005 T_t at which the correlation stays
    at or below pcap."""
    Tcap = Tt
    Tmax_ = fnum(r_.get("melt_Tmax")) if math.isfinite(fnum(r_.get("melt_Tmax"))) and fnum(r_.get("melt_Tmax")) < 5000 else Tt * 4
    for T in np.linspace(Tt * 1.005, Tmax_, 600):
        try:
            pe = liq.p_melt_exp(T)
        except Exception:                                               # noqa: BLE001
            break
        if not np.isfinite(pe) or pe > pcap:
            break
        Tcap = T
    return Tcap


nb = dict(eos_pmax_MPa=liq.pmax / 1e6, published_pmax_MPa=P_PUBLISHED / 1e6)
for lab, pcap in (("coolprop_cap", min(liq.pmax, 1e9)), ("published_range", P_PUBLISHED)):
    Tcap = Tcap_for(pcap)
    d_ = dict(P_limit_MPa=pcap / 1e6, Tcap=Tcap, Tcap_over_Tt=Tcap / Tt, compared=int(Tcap > Tt * 1.03))
    if Tcap > Tt * 1.03:
        pe_cap = liq.p_melt_exp(Tcap)
        mcb = np.zeros((0, 6))
        for ext in (1.12, 1.3, 1.6):
            mcb = melting_curve(liq, cr, tc, Tt + (Tcap - Tt) * ext, n=110)
            if len(mcb) > 5 and mcb[-1, 1] > pe_cap:
                break
        Tp, Pp = mcb[:, 0], mcb[:, 1]
        d_.update(P_cap_MPa=pe_cap / 1e6,
                  rise_err_closure=float((np.interp(pe_cap, Pp, Tp) - Tt) / (Tcap - Tt) - 1),
                  rise_err_adiabat=float((np.interp(pe_cap, ad.p, ad.T) - Tt) / (Tcap - Tt) - 1),
                  slope_pred=fnum(r_["slope_pred"]), slope_L0=fnum(r_["slope_L0"]),
                  p_ref_max_MPa=float(max(ad.p_ad(rs) for rs in mcb[mcb[:, 1] <= pe_cap * (1 + 1e-9), 3])) / 1e6)
        k = d_["slope_L0"] / d_["slope_pred"]
        d_["rise_err_scaled"] = (1 + d_["rise_err_adiabat"]) * k - 1
        d_["rise_err_tangent"] = (pe_cap - liq.pt) / d_["slope_pred"] / (Tcap - Tt) - 1
    nb[lab] = d_
out["n_butane"] = nb

# ==== 3. xenon: secant between the two lowest-pressure points of Michels and Prins ============================================
XE = [r for r in csv.DictReader(open("data/xenon_melting.csv"))]
liq, ad, tc, cr = setup("Xenon")
pts = sorted(((fnum(r["T_K"]), fnum(r["p_atm"]) * ATM) for r in XE if r["use"] == "secant"), key=lambda t: t[1])
(T1, p1), (T2, p2) = pts[0], pts[-1]
mcx = melting_curve(liq, cr, tc, T2 + 2.0, n=101)
T1p, T2p = T_on_curve(mcx, p1), T_on_curve(mcx, p2)
out["xenon"] = dict(points=[dict(T=T, p_MPa=p / 1e6) for T, p in pts], Tt_eos=liq.Tt, pt_eos_MPa=liq.pt / 1e6,
                    secant_measured_K_MPa=(T2 - T1) / ((p2 - p1) / 1e6), secant_closure_K_MPa=(T2p - T1p) / ((p2 - p1) / 1e6),
                    initial_closure_K_MPa=1e6 / fnum(TP["Xenon"]["slope_pred"]), T_closure_at_points=[T1p, T2p],
                    initial_adiabat_K_MPa=1e6 / fnum(TP["Xenon"]["slope_L0"]))
out["xenon"]["secant_ratio"] = out["xenon"]["secant_closure_K_MPa"] / out["xenon"]["secant_measured_K_MPa"]

# ==== 5. carbon dioxide: Ancsin's enthalpy of fusion and the crystal volume of Krupskii et al. (NIST IR 8608, Sec. 10.1) ======
# NIST IR 8608 quotes Ancsin's 200 J/g as 8802 J/mol and the crystal volume of Krupskii et al. at the triple point as
# 28.56 cm3/mol; it constrains the initial slope of its melting equation (4.66 MPa/K) to agree within 1 % with the Clapeyron
# slope from these two values and its own liquid volume.  Here: the closure with Ancsin's enthalpy in place of the CRC value
# (an alternative input, not a change of the benchmark), and Eq. (1) with the measured crystal volume and either enthalpy.
H_ANCSIN = 8802.0                          # J/mol, as quoted in NIST IR 8608, p. 36 (200 J/g)
V_KRUPSKII = 28.56e-6                      # m3/mol, crystal at the triple point, as quoted in NIST IR 8608, p. 36
liq, ad, tc, cr = setup("CarbonDioxide")
rc = TP["CarbonDioxide"]
H_crc, s_ref = fnum(rc["Hfus"]), fnum(rc["slope_exp"])
Vl = 1.0 / liq.rho0
tc_a = close_triple_point(liq, ad, H_ANCSIN)
dv_k = Vl - V_KRUPSKII
out["co2"] = dict(H_crc=H_crc, H_ancsin=H_ANCSIN, V_liquid_cm3=Vl * 1e6, V_krupskii_cm3=V_KRUPSKII * 1e6, slope_ref_MPa_K=s_ref / 1e6,
                  slope_closure_crc_MPa_K=H_crc / (liq.Tt * tc.x * Vl) / 1e6, slope_closure_ancsin_MPa_K=H_ANCSIN / (liq.Tt * tc_a.x * Vl) / 1e6,
                  V_closure_crc_cm3=(1 - tc.x) * Vl * 1e6, V_closure_ancsin_cm3=(1 - tc_a.x) * Vl * 1e6,
                  slope_eq1_krupskii_crc_MPa_K=H_crc / (liq.Tt * dv_k) / 1e6, slope_eq1_krupskii_ancsin_MPa_K=H_ANCSIN / (liq.Tt * dv_k) / 1e6,
                  slope_nist_eq20_MPa_K=4.66)
c_ = out["co2"]
c_.update(ratio_closure_crc=c_["slope_closure_crc_MPa_K"] / c_["slope_ref_MPa_K"], ratio_closure_ancsin=c_["slope_closure_ancsin_MPa_K"] / c_["slope_ref_MPa_K"],
          ratio_eq1_krupskii_crc=c_["slope_eq1_krupskii_crc_MPa_K"] / c_["slope_ref_MPa_K"],
          ratio_eq1_krupskii_ancsin=c_["slope_eq1_krupskii_ancsin_MPa_K"] / c_["slope_ref_MPa_K"],
          closure_vs_krupskii_pct=100 * (c_["V_closure_crc_cm3"] / c_["V_krupskii_cm3"] - 1),
          closure_ancsin_vs_krupskii_pct=100 * (c_["V_closure_ancsin_cm3"] / c_["V_krupskii_cm3"] - 1),
          H_ancsin_vs_crc_pct=100 * (H_ANCSIN / H_crc - 1))

json.dump(out, open("results/revision5.json", "w"), indent=1)
print("carbon dioxide:", json.dumps(out["co2"], default=float))
for r in out["isobutane_near_tp"]["rows"]:
    print("isobutane T_t+%4.1f K: closure %6.2f MPa, correlation %6.2f MPa, apart %5.2f MPa (%.2f K at the correlation's pressure); "
          "u_p < %.2f MPa, u_T < %.2f K" % (r["dT"], r["p_closure_MPa"], r["p_correlation_MPa"], r["dp_MPa"], r["dT_at_p_correlation_K"],
                                           r["u_p_needed_MPa"], r["u_T_needed_K"]))
print("isobutane 295 K:", out["isobutane_295K"])
print("n-butane:", json.dumps(out["n_butane"], default=float))
print("xenon:", json.dumps(out["xenon"], default=float))
