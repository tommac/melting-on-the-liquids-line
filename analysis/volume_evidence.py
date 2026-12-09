"""Independent volume evidence (Version 3, Table 10).

Inputs   data/volume_evidence.csv   literature values of the volume change on melting or of the crystal volume, each with
                                     its method, its source and whether it derives from a melting slope (curated by hand)
         results/triple_point.csv   enthalpy of fusion and crystal degrees of freedom used by the main run (run_all.py)
Outputs  results/volume_evidence.json

For each literature value the script evaluates the same quantity
  (i)  for the closure: the volume change of Eq. (7), or the molar volume of the crystal of Eq. (11) at the state of the
       measurement (at zero pressure, or on the closure's own predicted melting line at the stated temperature, and for
       comparison at the pressure of the melting correlation at that temperature);
  (ii) for the measured slope: the volume change of Eq. (1), or the crystal volume at the triple point that follows from it.
It also records what the two explanations of the isobutane residual predict for a measurement near its triple point,
and the extrapolations of the propane volumes to the triple point.  Nothing is fitted.  Run from the repository root:
    PYTHONPATH=analysis .venv/bin/python analysis/volume_evidence.py
"""
from __future__ import annotations

import csv
import json
import math
import os
import warnings

import numpy as np
from scipy.optimize import brentq

from hsi import Liquid, build_adiabat, close_triple_point, Crystal, melting_curve, crystal_KT
import eligibility

warnings.filterwarnings("ignore")
os.makedirs("results", exist_ok=True)

TP = {r["name"]: r for r in csv.DictReader(open("results/triple_point.csv"))}
EV = list(csv.DictReader(open("data/volume_evidence.csv")))
MOLAR_MASS = {}                      # g/mol, from the equation of state (for densities quoted in g/cm3)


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
    MOLAR_MASS[name] = liq.AS.molar_mass() * 1e3
    return liq, ad, tc, cr


def crystal_volume(cr, ad, T, p, rho_guess):
    """Molar volume (cm3/mol) and isothermal bulk modulus (Pa) of the crystal of Eq. (11) at (T, p)."""
    lo_lim, hi_lim = ad.rho[0] * 1.0001, ad.rho[-1] * 0.999
    lo, hi = max(lo_lim, rho_guess * 0.98), min(hi_lim, rho_guess * 1.02)
    f = lambda r: float(cr.p(r, T)) - p
    for _ in range(40):
        if f(lo) < 0 < f(hi):
            break
        lo, hi = max(lo_lim, lo * 0.98), min(hi_lim, hi * 1.02)
    rs = brentq(f, lo, hi, xtol=1e-12 * rho_guess)
    return 1e6 / rs, crystal_KT(cr, rs, T)


def melt_state(liq, cr, tc, T, n=40):
    """The closure's own predicted melting line at temperature T: (pressure in Pa, crystal volume in cm3/mol)."""
    mc = melting_curve(liq, cr, tc, T, n=n)
    if len(mc) < n or abs(mc[-1, 0] - T) > 1e-9:
        raise ArithmeticError("predicted melting line of %s does not reach %.2f K" % (liq.name, T))
    return float(mc[-1, 1]), 1e6 / float(mc[-1, 3])


out = dict(rows=[], propane={}, isobutane={})
cache = {}


def compute_row(e):
    """The closure's value for one record of data/volume_evidence*.csv, at the state of the measurement."""
    name = e["name"]
    if name not in cache:
        cache[name] = setup(name)
    liq, ad, tc, cr = cache[name]
    r = TP[name]
    Tt, Vl = liq.Tt, 1e6 / liq.rho0
    dV_pred = tc.x * Vl                                       # cm3/mol, Eq. (7)
    dV_corr = fnum(r["x_exp"]) * Vl                           # cm3/mol, Eq. (1) with the measured slope
    T = fnum(e["T_K"])
    rec = dict(id=e["id"], name=name, quantity=e["quantity"], state=e["state"], T=T, value=fnum(e["value_cm3_mol"]),
               u=fnum(e["u_cm3_mol"]), printed=e["printed"], from_melting_slope=e["from_melting_slope"],
               method=e["method"], source=e["source"], Tt=Tt, V_liquid=Vl)
    if e["quantity"] == "dV":
        rec.update(closure=dV_pred, from_correlation=dV_corr)
    elif e["state"] == "triple":
        rec.update(closure=Vl - dV_pred, from_correlation=Vl - dV_corr, p=liq.pt)
    elif e["state"] == "p0":
        try:
            V, KT = crystal_volume(cr, ad, T, 0.0, tc.rho_s)
            rec.update(closure=V, KT_crystal=KT, p=0.0)
        except ValueError:
            # the crystal of Eq. (11) has no zero-pressure state at T within the range of the adiabat: record the largest
            # pressure it reaches there, and the density at which it does
            rr = np.linspace(ad.rho[0] * 1.0001, ad.rho[-1] * 0.999, 2001)
            pr = np.array([float(cr.p(x, T)) for x in rr])
            i = int(np.argmax(pr))
            rec.update(closure=None, p=0.0, p_max=float(pr[i]), rho_at_p_max=float(rr[i]), rho_at_p_max_over_rho_s=float(rr[i] / tc.rho_s))
    elif e["state"] == "melt":
        p_pred, V = melt_state(liq, cr, tc, T)
        p_corr = liq.p_melt_exp(T)
        V_at_corr, KT = crystal_volume(cr, ad, T, p_corr, 1e6 / V)
        rec.update(closure=V, p=p_pred, p_correlation=p_corr, closure_at_p_correlation=V_at_corr, KT_crystal=KT)
    else:
        raise SystemExit("unknown state " + e["state"])
    # the closure's crystal carried from the state of the measurement to the triple point (its own expansion and
    # compression), so that every measurement can be set beside the two triple-point values
    if e["quantity"] == "Vs":
        V_tp = Vl - dV_pred
        rec.update(closure_tp=V_tp, from_correlation_tp=Vl - dV_corr, density_g_cm3=MOLAR_MASS[name] / rec["value"])
        if rec["closure"] is not None:
            rec["at_triple_point_via_closure"] = rec["value"] + (V_tp - rec["closure"])
            rec["closure_dev_pct"] = 100 * (rec["closure"] / rec["value"] - 1)
            rec["correlation_dev_pct_at_tp"] = 100 * ((Vl - dV_corr) / rec["at_triple_point_via_closure"] - 1)
            rec["closure_dev_pct_at_tp"] = 100 * (V_tp / rec["at_triple_point_via_closure"] - 1)
    else:
        rec["closure_dev_pct"] = 100 * (rec["closure"] / rec["value"] - 1)
        rec["correlation_dev_pct"] = 100 * (rec["from_correlation"] / rec["value"] - 1)
        # enthalpy of fusion that the direct volume change implies with the measured slope, Eq. (1)
        rec["Hfus_implied_kJ"] = Tt * rec["value"] * 1e-6 * fnum(r["slope_exp"]) / 1e3
    return rec


for e in EV:
    out["rows"].append(compute_row(e))

# ---- propane: the closure's crystal around the triple point and the extrapolations of the measured volumes --------------
liq, ad, tc, cr = cache["n-Propane"]
Tt, Vl = liq.Tt, 1e6 / liq.rho0
V0, KT0 = crystal_volume(cr, ad, Tt, liq.pt, tc.rho_s)
Vm, _ = crystal_volume(cr, ad, Tt - 1.0, liq.pt, tc.rho_s)
Vp, _ = crystal_volume(cr, ad, Tt + 1.0, liq.pt, tc.rho_s)
rows = {x["id"]: x for x in out["rows"]}
melt_pts = [(rows[k]["T"], rows[k]["value"]) for k in ("C3H8-K09-88", "C3H8-K09-94", "C3H8-K09-102")]
zero_pts = [(rows[k]["T"], rows[k]["value"]) for k in ("C3H8-K09-76", "C3H8-K09-67", "C3H8-K09-59")]


def line_at(pts, x):
    xs, ys = zip(*pts)
    a, b = np.polyfit(xs, ys, 1)
    return float(a * x + b), float(a)


V_melt_lin, slope_melt = line_at(melt_pts, Tt)
V_zero_lin, slope_zero = line_at(zero_pts, Tt)
out["propane"] = dict(
    V_closure_tp=V0, V_correlation_tp=Vl - fnum(TP["n-Propane"]["x_exp"]) * Vl, V_liquid=Vl,
    two_explanations_differ_pct=100 * ((Vl - fnum(TP["n-Propane"]["x_exp"]) * Vl) / V0 - 1),
    alpha_closure=(Vp - Vm) / 2.0 / V0, KT_closure=KT0,
    K09_melt_linear_tp=V_melt_lin, K09_melt_dVdT=slope_melt, K09_zero_linear_tp=V_zero_lin, K09_zero_dVdT=slope_zero,
    alpha_K09_zero=slope_zero / V_zero_lin,
    p_corr_88=rows["C3H8-K09-88"]["p_correlation"], p_pred_88=rows["C3H8-K09-88"]["p"],
    p_fortes_88=(88.0 - Tt) / 9.78e-8,                    # the re-digitised initial slope of Fortes et al., linear
    bulk_at_tp=[rows[k]["at_triple_point_via_closure"] for k in ("C3H8-K09-88", "C3H8-K09-76", "C3H8-SL58")],
    film_diffraction_at_tp=[rows[k]["at_triple_point_via_closure"] for k in ("C3H8-H21", "C3D8-F26")])
pp = out["propane"]
pp["bulk_minus_closure_pct"] = [100 * (v / V0 - 1) for v in pp["bulk_at_tp"]]
pp["film_diffraction_minus_closure_pct"] = [100 * (v / V0 - 1) for v in pp["film_diffraction_at_tp"]]
pp["groups_differ_pct"] = 100 * (min(pp["bulk_at_tp"]) / max(pp["film_diffraction_at_tp"]) - 1)

# ---- isobutane: what the two explanations predict for a measurement near the triple point --------------------------------
liq, ad, tc, cr = setup("IsoButane")
r = TP["IsoButane"]
Tt, Vl = liq.Tt, 1e6 / liq.rho0
dV_corr = fnum(r["x_exp"]) * Vl
M = MOLAR_MASS["IsoButane"]
iso = dict(Tt=Tt, V_liquid=Vl, V_closure=Vl - tc.x * Vl, V_correlation=Vl - dV_corr,
           rho_closure=M / (Vl - tc.x * Vl), rho_correlation=M / (Vl - dV_corr),
           x_closure_pct=100 * tc.x, x_correlation_pct=100 * fnum(r["x_exp"]))
for dT in (2.0, 5.0):
    p_pred, _ = melt_state(liq, cr, tc, Tt + dT, n=30)
    iso["p_closure_plus%.0fK" % dT] = p_pred
    iso["p_correlation_plus%.0fK" % dT] = liq.p_melt_exp(Tt + dT)
iso["differ_pct"] = 100 * (iso["V_closure"] / iso["V_correlation"] - 1)
out["isobutane"] = iso

# ---- crystal volumes measured without a melting curve, including those compiled for the second paper of this project --------
R = {x["id"]: x for x in out["rows"]}
nearest = {}                     # per substance: the independent crystal volume measured nearest the triple point
for x in out["rows"]:
    if x["quantity"] != "Vs" or x["from_melting_slope"] != "no" or x.get("closure") is None:
        continue
    if x["name"] not in nearest or abs(x["T"] - x["Tt"]) < abs(nearest[x["name"]]["T"] - nearest[x["name"]]["Tt"]):
        nearest[x["name"]] = x
devs = [v["closure_dev_pct"] for v in nearest.values()]
cry = dict(nearest={k: dict(id=v["id"], T=v["T"], T_over_Tt=v["T"] / v["Tt"], dev_pct=v["closure_dev_pct"]) for k, v in nearest.items()},
           n_substances=len(nearest), median_abs_pct=float(np.median(np.abs(devs))), min_pct=min(devs), max_pct=max(devs),
           n_within1=sum(abs(d) <= 1.0 for d in devs), n_within2=sum(abs(d) <= 2.0 for d in devs))
# one source at two temperatures: the change of the closure's crystal volume relative to the measured change
PAIRS = {"Argon": ("Ar-A72-77", "Ar-A72-40"), "Krypton": ("Kr-A72-110", "Kr-A72-100"), "Neon": ("Ne-A72-19p9", "Ne-A72-13p5"),
         "CarbonDioxide": ("CO2-M17-195", "CO2-M17-150"), "n-Propane": ("C3H8-K09-76", "C3H8-K09-59")}
cry["expansion_ratio"] = {k: (R[a]["closure"] - R[b]["closure"]) / (R[a]["value"] - R[b]["value"]) for k, (a, b) in PAIRS.items()}


def eq1_slope_ratio(row, Vs):
    """Ratio to the measured slope of the slope that Eq. (1) gives with the calorimetric enthalpy of fusion and the crystal
    volume Vs (cm3/mol) at the triple point; row is a row of this script (liquid volume and T_t of the closure)."""
    r = TP[row["name"]]
    return fnum(r["Hfus"]) / (row["Tt"] * (row["V_liquid"] - Vs) * 1e-6) / fnum(r["slope_exp"])


def eq1_enthalpy(row, Vs):
    """Enthalpy of fusion (kJ/mol) that Eq. (1) gives with the measured slope and the crystal volume Vs at T_t."""
    return row["Tt"] * (row["V_liquid"] - Vs) * 1e-6 * fnum(TP[row["name"]]["slope_exp"]) / 1e3


ar = R["Ar-S73"]
cry["argon"] = dict(V_xray_tp=ar["at_triple_point_via_closure"], V_closure_tp=ar["closure_tp"], V_correlation_tp=ar["from_correlation_tp"],
                    xray_minus_closure_pct=100 * (ar["at_triple_point_via_closure"] / ar["closure_tp"] - 1),
                    xray_minus_correlation_pct=100 * (ar["at_triple_point_via_closure"] / ar["from_correlation_tp"] - 1),
                    Vs_over_dV=ar["closure_tp"] / (ar["V_liquid"] - ar["closure_tp"]),
                    slope_ratio_closure=fnum(TP["Argon"]["slope_pred"]) / fnum(TP["Argon"]["slope_exp"]),
                    slope_ratio_with_xray_volume=eq1_slope_ratio(ar, ar["at_triple_point_via_closure"]))
co = R["CO2-M17-195"]
MANGAN = lambda T: 1.72391 - 2.53e-4 * T - 2.87e-6 * T * T      # g/cm3, the fit of Mangan et al. (2017), 80-195 K
V_fit_tp = co["value"] * MANGAN(co["T"]) / MANGAN(co["Tt"])    # the fit continued from 195 K, with the molar mass of the compiled value
cry["co2"] = dict(V_xray_tp=co["at_triple_point_via_closure"], V_xray_fit_tp=V_fit_tp, V_closure_tp=co["closure_tp"],
                  V_correlation_tp=co["from_correlation_tp"], V_clusius_tp=co["V_liquid"] - R["CO2-C60"]["value"],
                  xray_minus_closure_pct=100 * (co["at_triple_point_via_closure"] / co["closure_tp"] - 1),
                  xray_fit_minus_closure_pct=100 * (V_fit_tp / co["closure_tp"] - 1),
                  xray_minus_correlation_pct=100 * (co["at_triple_point_via_closure"] / co["from_correlation_tp"] - 1),
                  xray_fit_minus_correlation_pct=100 * (V_fit_tp / co["from_correlation_tp"] - 1),
                  H_xray=eq1_enthalpy(co, co["at_triple_point_via_closure"]), H_xray_fit=eq1_enthalpy(co, V_fit_tp),
                  H_clusius=R["CO2-C60"]["Hfus_implied_kJ"], H_calorimetric=fnum(TP["CarbonDioxide"]["Hfus"]) / 1e3,
                  Vs_over_dV=co["closure_tp"] / (co["V_liquid"] - co["closure_tp"]),
                  slope_ratio_closure=fnum(TP["CarbonDioxide"]["slope_pred"]) / fnum(TP["CarbonDioxide"]["slope_exp"]),
                  slope_ratio_with_xray_volume=eq1_slope_ratio(co, co["at_triple_point_via_closure"]),
                  slope_ratio_with_xray_fit_volume=eq1_slope_ratio(co, V_fit_tp))
# the two neutron-diffraction volumes against the other values for the same crystal
gm = R["N2-GM57"]
V_gm = gm["V_liquid"] - gm["value"]
cry["neutron"] = dict(N2_vs_dilatometry_pct=100 * (R["N2-MHB20"]["value"] / V_gm - 1),
                      CH4_vs_CC_pct=100 * (R["CH4-MHB20"]["at_triple_point_via_closure"] / R["CH4-CDC75"]["value"] - 1),
                      N2_dilatometry_vs_closure_pct=100 * (R["N2-MHB20"]["closure_tp"] / V_gm - 1))
# carried to the triple point with the expansion the source itself gives (a straight line through its two temperatures, a
# lower bound because the expansion grows with temperature; for methane the authors' own fit), not with the closure's crystal
def own_line(a, b):
    xa, xb = R[a], R[b]
    return xa["value"] + (xb["value"] - xa["value"]) * (xa["Tt"] - xa["T"]) / (xb["T"] - xa["T"])


NA_A3 = 6.02214076e23 * 1e-24                                    # cm3/mol per cubic angstrom per molecule
mh = R["CH4-MHB20"]
own = {"Krypton": (own_line("Kr-A72-110", "Kr-A72-100"), R["Kr-A72-110"]), "Neon": (own_line("Ne-A72-19p9", "Ne-A72-13p5"), R["Ne-A72-19p9"]),
       "Methane": ((200.2 + 0.03 * mh["Tt"] + 0.0015 * mh["Tt"] ** 2) / 4 * NA_A3, mh)}
cry["own_expansion"] = {k: dict(V_tp=v, closure_vs_pct=100 * (x["closure_tp"] / v - 1), correlation_vs_pct=100 * (x["from_correlation_tp"] / v - 1))
                        for k, (v, x) in own.items()}
cry["own_expansion"]["Neon"]["handbook_vs_pct"] = 100 * (R["Ne-CP"]["value"] / own["Neon"][0] - 1)
# krypton: the temperature below which the crystal of Eq. (11) has no zero-pressure state
liq, ad, tc, cr = cache["Krypton"]
grid = np.linspace(ad.rho[0] * 1.0001, ad.rho[-1] * 0.999, 2001)
has_p0 = lambda T: max(float(cr.p(x, T)) for x in grid) > 0.0
lo_T, hi_T = 80.0, 100.0
assert not has_p0(lo_T) and has_p0(hi_T)
while hi_T - lo_T > 0.05:
    mid = 0.5 * (lo_T + hi_T)
    lo_T, hi_T = (mid, hi_T) if not has_p0(mid) else (lo_T, mid)
kr80 = R["Kr-A72-80"]
cry["krypton"] = dict(T_lowest_p0=hi_T, p_max_80_MPa=kr80["p_max"] / 1e6, rho_at_p_max_over_rho_s=kr80["rho_at_p_max_over_rho_s"])
# methanol: the same crystal with six degrees of freedom instead of three (the choice of the second paper for beta-methanol)
liq, ad, tc, cr = cache["Methanol"]
V6, _ = crystal_volume(Crystal(liq, ad, tc, 6.0), ad, R["CH3OH-KDB08"]["T"], 0.0, tc.rho_s)
cry["methanol_f6"] = dict(V=V6, dev_pct=100 * (V6 / R["CH3OH-KDB08"]["value"] - 1))
out["crystal"] = cry

# ---- Version 4: eligibility rules, comparison classes, and the uncertainty of volumes carried to the triple point ---------
# The five rules are fixed here, before any summary of Version 4 is computed, and applied mechanically to the attributes
# recorded for each value in data/volume_evidence.csv.  A value enters the summaries only if it passes all five; every
# value is listed in Table 10 with the rules it fails.
# The rules live in analysis/eligibility.py (Version 5), unchanged; anc/verify.py tests them separately.
RULES, NEAR = eligibility.RULES, eligibility.NEAR
EVD = {e["id"]: e for e in EV}
elig = {}
for x in out["rows"]:
    e = EVD[x["id"]]
    failed = eligibility.failed_rules(e)
    x.update(phase=e["phase"], isotopologue=e["isotopologue"], preparation=e["preparation"], p_state=e["p_state"],
             u_basis=e["u_basis"], failed_rules=failed, eligible=int(not failed))
    x["comparison"] = eligibility.comparison_class(x["quantity"], x["state"], x["T"], x["Tt"], x["closure"] is not None)
    if x["eligible"]:
        elig[x["id"]] = x
ev_v = [x for x in elig.values() if x["quantity"] == "Vs" and x["closure"] is not None]
direct = [x for x in ev_v if x["comparison"] == "direct, near the triple point"]
offa = [x for x in ev_v if x["comparison"] == "off-anchor"]
near4 = {}
for x in ev_v:
    if x["name"] not in near4 or abs(x["T"] - x["Tt"]) < abs(near4[x["name"]]["T"] - near4[x["name"]]["Tt"]):
        near4[x["name"]] = x


def summ(lst):
    d = [x["closure_dev_pct"] for x in lst]
    return dict(n=len(lst), n_substances=len({x["name"] for x in lst}), median_abs_pct=float(np.median(np.abs(d))) if d else float("nan"),
                min_pct=min(d) if d else float("nan"), max_pct=max(d) if d else float("nan"),
                n_within1=sum(abs(v) <= 1.0 for v in d), n_within2=sum(abs(v) <= 2.0 for v in d),
                ids=[x["id"] for x in lst])


# carried to the triple point: with the closure crystal's own expansion and compression, and its uncertainty.  The transport
# uncertainty is the transport correction times the relative error of the closure's expansion where one source gives two
# temperatures (cry["expansion_ratio"]), or times the median of those errors otherwise; the measurement uncertainty is the
# one recorded (where none is recorded the result is a lower bound).  Both propagate into the volume change on melting,
# dV = V_l - V_s, with the amplification V_s/dV, and so into the slope of Eq. (1).
exp_err = {k: abs(v - 1) for k, v in cry["expansion_ratio"].items()}
exp_err_med = float(np.median(list(exp_err.values())))
transport = {}
for n, x in sorted(near4.items()):
    V_tp = x["at_triple_point_via_closure"]
    corr = V_tp - x["value"]
    u_tr = abs(corr) * exp_err.get(n, exp_err_med)
    u_me = x["u"] if np.isfinite(x["u"]) else float("nan")
    u_tot = math.hypot(u_tr, u_me) if np.isfinite(u_me) else u_tr
    dV = x["V_liquid"] - V_tp
    amp = V_tp / dV
    transport[n] = dict(id=x["id"], T=x["T"], value=x["value"], V_tp=V_tp, correction=corr, u_transport=u_tr,
                        transport_err_basis="own pair" if n in exp_err else "median of the pairs", u_measurement=u_me,
                        u_total=u_tot, u_total_is_lower_bound=int(not np.isfinite(u_me)), dV=dV, amplification=amp,
                        u_dV_rel=u_tot / dV, slope_ratio_eq1=eq1_slope_ratio(x, V_tp),
                        slope_ratio_closure=fnum(TP[n]["slope_pred"]) / fnum(TP[n]["slope_exp"]),
                        closure_vs_measured_pct=100 * (x["closure_tp"] / V_tp - 1),
                        correlation_vs_measured_pct=100 * (x["from_correlation_tp"] / V_tp - 1))
    t_ = transport[n]
    # where does the measured, transported volume put the slope?  ratio of Eq. (1) to the measured slope, with its uncertainty
    t_["slope_ratio_eq1_u"] = t_["slope_ratio_eq1"] * t_["u_dV_rel"]
    t_["closure_within_u"] = int(abs(t_["closure_vs_measured_pct"]) <= 100 * u_tot / V_tp)
    t_["correlation_within_u"] = int(abs(t_["correlation_vs_measured_pct"]) <= 100 * u_tot / V_tp)
out["v4"] = dict(
    rules=[dict(name=nm, text=tx) for nm, tx, _ in RULES], near_fraction=NEAR,
    n_values=len(out["rows"]), n_eligible=len(elig), failed={nm: sorted(x["id"] for x in out["rows"] if nm in x["failed_rules"]) for nm, _, _ in RULES},
    no_volume=[dict(id=x["id"], name=x["name"], T=x["T"], p_max_MPa=x.get("p_max", float("nan")) / 1e6) for x in out["rows"] if x["closure"] is None],
    direct=summ(direct), off_anchor=summ(offa), all_states=summ(ev_v), nearest=summ(list(near4.values())),
    dV_direct=[dict(id=x["id"], name=x["name"], value=x["value"], closure=x["closure"], closure_dev_pct=x["closure_dev_pct"],
                    correlation_dev_pct=x["correlation_dev_pct"], eligible=x["eligible"]) for x in out["rows"] if x["quantity"] == "dV"],
    transport=transport, expansion_error_median=exp_err_med, expansion_error=exp_err)

# ---- Version 5: one inventory of per-state records, failures kept, transport with a consistent denominator -----------------
# (a) Every record of data/volume_evidence.csv appears exactly once in out["rows"], in the order of the file; every count
#     and summary below is computed from those records.  An eligible crystal-volume record for which the crystal of
#     Eq. (11) has no state (krypton at 80 K) is a failed prediction: it is counted as such, never dropped from a summary.
ids_csv = [e["id"] for e in EV]
if len(ids_csv) != len(set(ids_csv)) or ids_csv != [x["id"] for x in out["rows"]]:
    raise SystemExit("data/volume_evidence.csv: every record id must appear exactly once")
ev_all = [x for x in out["rows"] if x["eligible"]]
ev_vs = [x for x in ev_all if x["quantity"] == "Vs"]
fail5 = [x for x in ev_vs if x["closure"] is None]
inventory = dict(
    n_records=len(out["rows"]), ids=ids_csv, n_eligible=len(ev_all),
    n_eligible_vs_compared=sum(1 for x in ev_vs if x["closure"] is not None), n_eligible_dV=sum(1 for x in ev_all if x["quantity"] == "dV"),
    n_eligible_vs_failed=len(fail5), failed_predictions=[dict(id=x["id"], name=x["name"], T=x["T"], p_max_MPa=x["p_max"] / 1e6) for x in fail5],
    by_comparison={c: sorted(x["id"] for x in ev_all if x["comparison"] == c) for c in sorted({x["comparison"] for x in ev_all})},
    n_ineligible=len(out["rows"]) - len(ev_all),
    substances_eligible_vs=sorted({x["name"] for x in ev_vs if x["closure"] is not None}))


def with_failures(lst, failures):
    s_ = summ(lst)
    s_.update(n_failed=len(failures), failed_ids=[x["id"] for x in failures], n_attempted=len(lst) + len(failures))
    return s_


# (b) Transport to the triple point.  Carrying a measured volume along the closure crystal's own expansion keeps its residual
#     unchanged (closure at T_t minus carried value = closure minus measured value at the measured state), so it tests
#     nothing about that expansion; it is needed only to put the measured volume into Eq. (1) at T_t.  Where one source gives
#     two temperatures, the closure crystal's change of volume between them is q times the measured change.  With the
#     measured expansion taken as the reference, the transport correction of the model, c, becomes c/q, and the
#     discrepancy of the model's transport is |c| |1 - 1/q| (Version 4 used |c| |q - 1|, which measures it against the
#     model's expansion instead).  For substances without such a pair no expansion was measured: the median factor of the
#     pairs is applied as an assumption and the result is flagged.
qpair = dict(cry["expansion_ratio"])
fac = {k: abs(1 - 1 / v) for k, v in qpair.items()}
fac_med = float(np.median(list(fac.values())))
transport5 = {}
for n, x in sorted(near4.items()):
    corr = x["at_triple_point_via_closure"] - x["value"]
    rec5 = dict(id=x["id"], T=x["T"], value=x["value"], u_measurement=x["u"] if np.isfinite(x["u"]) else None,
                correction=corr, V_tp_model=x["at_triple_point_via_closure"], V_closure_tp=x["closure_tp"], V_liquid=x["V_liquid"],
                V_correlation_tp=x["from_correlation_tp"], residual_at_state_pct=x["closure_dev_pct"],
                residual_preserved=abs((x["closure_tp"] - x["at_triple_point_via_closure"]) - (x["closure"] - x["value"])) < 1e-9)
    if n in qpair:
        a_, b_ = PAIRS[n]
        rec5.update(q=qpair[n], transport_basis="measured pair", u_transport=abs(corr) * fac[n], V_tp_own=x["value"] + corr / qpair[n],
                    u_transport_v4=abs(corr) * abs(qpair[n] - 1), pair_ids=[a_, b_], pair_source=EVD[a_]["source"],
                    pair_T=[R[a_]["T"], R[b_]["T"]], same_source=int(EVD[a_]["source"] == EVD[x["id"]]["source"]))
    elif abs(corr) <= 1e-4 * x["value"]:            # measured at (or within 0.001 K of) the triple point: transport below 0.01 %
        rec5.update(q=None, transport_basis="negligible (state at the triple point)", u_transport=abs(corr), V_tp_own=None,
                    u_transport_v4=abs(corr) * exp_err_med, pair_ids=None, pair_source=None, pair_T=None, same_source=None)
    else:
        rec5.update(q=None, transport_basis="assumed (median of the pairs)", u_transport=abs(corr) * fac_med, V_tp_own=None,
                    u_transport_v4=abs(corr) * exp_err_med, pair_ids=None, pair_source=None, pair_T=None, same_source=None)
    rec5["slope_ratio_eq1_model"] = eq1_slope_ratio(x, rec5["V_tp_model"])
    rec5["slope_ratio_eq1_own"] = eq1_slope_ratio(x, rec5["V_tp_own"]) if rec5["V_tp_own"] is not None else None
    rec5["slope_ratio_closure"] = fnum(TP[n]["slope_pred"]) / fnum(TP[n]["slope_exp"])
    transport5[n] = rec5
out["v5"] = dict(
    inventory=inventory,
    direct=with_failures(direct, [x for x in fail5 if abs(x["T"] / x["Tt"] - 1) <= NEAR]),
    off_anchor=with_failures(offa, [x for x in fail5 if abs(x["T"] / x["Tt"] - 1) > NEAR]),
    all_states=with_failures(ev_v, fail5),
    nearest=summ(list(near4.values())),
    nearest_ids={n: x["id"] for n, x in near4.items()},
    transport=transport5, transport_factor=fac, transport_factor_median=fac_med, expansion_ratio=qpair)
if not all(t["residual_preserved"] for t in transport5.values()):
    raise SystemExit("transport along the closure crystal changed a residual")

# (c) Records added in Version 5 (data/volume_evidence_v5.csv: carbon dioxide from Krupskii et al., propane at 30 K and
#     n-butane at 90 K from Boese et al.), evaluated under the same five rules and by the same code.  They are kept apart
#     from the 41 records of Version 4, whose summaries above are the ones the rules were written for; the summaries of
#     the extended inventory are given beside them.
EV5_PATH = "data/volume_evidence_v5.csv"
EV5 = list(csv.DictReader(open(EV5_PATH, encoding="utf-8"))) if os.path.exists(EV5_PATH) else []
ids5 = [e["id"] for e in EV5]
if len(set(ids5)) != len(ids5) or set(ids5) & set(ids_csv):
    raise SystemExit("%s: every record id must appear exactly once in the two files" % EV5_PATH)
out["rows_v5"] = []
for e in EV5:
    x = compute_row(e)
    failed = eligibility.failed_rules(e)
    x.update(phase=e["phase"], isotopologue=e["isotopologue"], preparation=e["preparation"], p_state=e["p_state"],
             u_basis=e["u_basis"], failed_rules=failed, eligible=int(not failed))
    x["comparison"] = eligibility.comparison_class(x["quantity"], x["state"], x["T"], x["Tt"], x["closure"] is not None)
    if x["quantity"] == "Vs" and x["closure"] is None:
        x["T_over_Tt"] = x["T"] / x["Tt"]
    out["rows_v5"].append(x)
rows_ext = out["rows"] + out["rows_v5"]
ev_ext = [x for x in rows_ext if x["eligible"]]
ev_ext_v = [x for x in ev_ext if x["quantity"] == "Vs" and x["closure"] is not None]
fail_ext = [x for x in ev_ext if x["quantity"] == "Vs" and x["closure"] is None]
near_ext = {}
for x in ev_ext_v:
    if x["name"] not in near_ext or abs(x["T"] - x["Tt"]) < abs(near_ext[x["name"]]["T"] - near_ext[x["name"]]["Tt"]):
        near_ext[x["name"]] = x
out["v5"]["extended"] = dict(
    n_records=len(rows_ext), n_added=len(EV5), added_ids=ids5, n_eligible=len(ev_ext),
    added_eligible=[x["id"] for x in out["rows_v5"] if x["eligible"]],
    added_failed_rules={x["id"]: x["failed_rules"] for x in out["rows_v5"] if not x["eligible"]},
    added_no_state=[x["id"] for x in out["rows_v5"] if x["quantity"] == "Vs" and x["closure"] is None],
    direct=with_failures([x for x in ev_ext_v if x["comparison"] == "direct, near the triple point"],
                         [x for x in fail_ext if abs(x["T"] / x["Tt"] - 1) <= NEAR]),
    off_anchor=with_failures([x for x in ev_ext_v if x["comparison"] == "off-anchor"],
                             [x for x in fail_ext if abs(x["T"] / x["Tt"] - 1) > NEAR]),
    all_states=with_failures(ev_ext_v, fail_ext),
    nearest=summ(list(near_ext.values())),
    nearest_ids={n: x["id"] for n, x in near_ext.items()},
    failed_predictions=[dict(id=x["id"], name=x["name"], T=x["T"], p_max_MPa=x["p_max"] / 1e6) for x in fail_ext])

json.dump(out, open("results/volume_evidence.json", "w"), indent=1)
for x in out["rows"] + out["rows_v5"]:
    if x["closure"] is None:
        print("%-13s %-3s %-6s T=%7.2f  value %8.3f  closure: no zero-pressure state (largest pressure %.1f MPa)" % (
            x["id"], x["quantity"], x["state"], x["T"], x["value"], x["p_max"] / 1e6))
        continue
    print("%-13s %-3s %-6s T=%7.2f  value %8.3f  closure %8.3f (%+6.1f %%)  %s" % (
        x["id"], x["quantity"], x["state"], x["T"], x["value"], x["closure"], x["closure_dev_pct"],
        ("corr %.3f (%+.1f %%)" % (x["from_correlation"], x["correlation_dev_pct"])) if "from_correlation" in x and x["quantity"] == "dV"
        else ("at Tt via closure %.2f" % x.get("at_triple_point_via_closure", float("nan")))))
print("propane:", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in pp.items()}))
print("isobutane:", json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in iso.items()}))
print("crystal:", json.dumps({k: v for k, v in cry.items() if k != "nearest"}, default=float))
for k, v in cry["nearest"].items():
    print("   nearest %-14s %-13s T/Tt %.2f  %+.2f %%" % (k, v["id"], v["T_over_Tt"], v["dev_pct"]))
