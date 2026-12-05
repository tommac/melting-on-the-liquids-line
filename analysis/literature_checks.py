"""Version 4: two comparisons with primary measurements asked for by the review of the paper's v2 (manuscript Version 3).

  Isobutane at 120 K (review item 2).  Haynes measured the liquid on isotherms from 120 K upward, to 34.7 MPa; the
     points are listed in NBS Technical Note 1051 (data/isobutane_liquid_haynes.csv).  For each liquid state at 120 K
     the script gives the melting temperature that the closure and the correlation assign to its pressure, i.e. how far
     below its melting temperature the liquid would have been if that curve is right (a liquid can be compressed beyond
     its melting line and stay liquid for a while; it cannot be stable there).  It also gives the density that the
     equation of state assigns to the same state; the thermal-pressure coefficient beta_V = (dp/dT) at constant density
     from Haynes's 120 K and 130 K isotherms against the equation of state at the same densities; and the density of
     the liquid along each melting line from the triple point to 120 K, the observable behind the screen of Section 3.3.
  Methanol (review item 6).  The closure's melting line against the Simon equation that Sun et al. fitted to their
     measurements (data/melting_fits.csv), over the pressure range of those measurements, and the initial slopes.

Nothing is fitted.  Inputs: data/isobutane_liquid_haynes.csv, data/melting_fits.csv, results/triple_point.csv (written by
run_all.py).  Output: results/literature_checks.json.  Run from the repository root:
    PYTHONPATH=analysis .venv/bin/python analysis/literature_checks.py
"""
from __future__ import annotations

import csv
import json
import math
import warnings

import CoolProp.CoolProp as CP
import numpy as np
from scipy.optimize import brentq

from hsi import Liquid, build_adiabat, close_triple_point, Crystal, melting_curve

warnings.filterwarnings("ignore")
TP = {r["name"]: r for r in csv.DictReader(open("results/triple_point.csv"))}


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


def liquid_state(name):
    """A CoolProp state with the liquid phase imposed, so that compressed states beyond the melting line and stretched
    states inside the two-phase dome are evaluated from the Helmholtz function itself."""
    AS = CP.AbstractState("HEOS", name)
    AS.specify_phase(CP.iphase_liquid)
    return AS


def p_of(AS, rho_molar, T):
    AS.update(CP.DmolarT_INPUTS, rho_molar, T)
    return AS.p()


def rho_of(AS, T, p, rho_guess):
    return brentq(lambda d: p_of(AS, d, T) - p, rho_guess * 0.97, rho_guess * 1.03, xtol=1e-10 * rho_guess)


def T_of_correlation(liq, p, T_hi):
    return brentq(lambda t: liq.p_melt_exp(t) - p, liq.Tt + 1e-9, T_hi, xtol=1e-10)


out = {}

# ==== isobutane at 120 K =================================================================================================
name = "IsoButane"
liq, ad, tc, cr = setup(name)
AS = liquid_state(name)
M = AS.molar_mass() * 1e3                                    # g/mol
T_CORR_MAX = fnum(TP[name]["melt_Tmax"]) - 1e-6              # upper end of the correlation as shipped with CoolProp
H = [dict(T=fnum(r["T_K"]), p=fnum(r["P_MPa"]) * 1e6, rho=fnum(r["rho_kg_m3"])) for r in csv.DictReader(open("data/isobutane_liquid_haynes.csv"))]
H120 = sorted([h for h in H if h["T"] == 120.0], key=lambda h: h["p"])
H130 = sorted([h for h in H if h["T"] == 130.0], key=lambda h: h["p"])
mc = melting_curve(liq, cr, tc, 126.0, n=600)               # T, p, rho_l, rho_s, ... along the closure's melting line
if abs(mc[-1, 0] - 126.0) > 1e-9:
    raise SystemExit("isobutane: the predicted melting line does not reach 126 K")
T_cl = lambda p: float(np.interp(p, mc[:, 1], mc[:, 0]))
p_cl = lambda T: float(np.interp(T, mc[:, 0], mc[:, 1]))
T0 = 120.0
p_cl_120, p_co_120 = p_cl(T0), liq.p_melt_exp(T0)
states = []
for h in H120:
    rho_eos = rho_of(AS, T0, h["p"], liq.rho0) * M / 1e3     # kg/m3
    t_cl, t_co = T_cl(h["p"]), T_of_correlation(liq, h["p"], T_CORR_MAX)
    states.append(dict(p_MPa=h["p"] / 1e6, rho=h["rho"], rho_eos=rho_eos, eos_dev_pct=100 * (rho_eos / h["rho"] - 1),
                       Tm_closure=t_cl, Tm_correlation=t_co, below_Tm_closure_K=t_cl - T0, below_Tm_correlation_K=t_co - T0,
                       beyond_closure=int(h["p"] > p_cl_120), beyond_correlation=int(h["p"] > p_co_120)))
iso = dict(T=T0, Tt=liq.Tt, p_closure_MPa=p_cl_120 / 1e6, p_correlation_MPa=p_co_120 / 1e6, n_states=len(states),
           p_min_MPa=states[0]["p_MPa"], p_max_MPa=states[-1]["p_MPa"], states=states,
           n_beyond_closure=sum(s["beyond_closure"] for s in states), n_beyond_correlation=sum(s["beyond_correlation"] for s in states),
           max_excess_closure_MPa=states[-1]["p_MPa"] - p_cl_120 / 1e6, max_excess_correlation_MPa=states[-1]["p_MPa"] - p_co_120 / 1e6,
           max_below_Tm_closure_K=max(s["below_Tm_closure_K"] for s in states),
           max_below_Tm_correlation_K=max(s["below_Tm_correlation_K"] for s in states),
           eos_dev_pct_min=min(s["eos_dev_pct"] for s in states), eos_dev_pct_max=max(s["eos_dev_pct"] for s in states))
# melting pressure at 120 K if every reported state were stable liquid: at least the highest pressure reported
iso["p_if_stable_min_MPa"] = iso["p_max_MPa"]
# thermal-pressure coefficient (dp/dT) at constant density, from the two isotherms and from the equation of state
bv = []
rho120 = np.array([h["rho"] for h in H120])
p120 = np.array([h["p"] for h in H120])
for h in H130:
    if not rho120.min() <= h["rho"] <= rho120.max():
        continue
    p_at = float(np.interp(h["rho"], rho120, p120))
    d = h["rho"] / M * 1e3                                  # mol/m3
    b_eos = (p_of(AS, d, 130.0) - p_of(AS, d, 120.0)) / 10.0
    bv.append(dict(rho=h["rho"], betaV_data=(h["p"] - p_at) / 10.0 / 1e6, betaV_eos=b_eos / 1e6))
for x in bv:
    x["eos_over_data"] = x["betaV_eos"] / x["betaV_data"]
iso["betaV"] = dict(points=bv, n=len(bv), data_min=min(x["betaV_data"] for x in bv), data_max=max(x["betaV_data"] for x in bv),
                    eos_min=min(x["betaV_eos"] for x in bv), eos_max=max(x["betaV_eos"] for x in bv),
                    eos_over_data_mean=float(np.mean([x["eos_over_data"] for x in bv])),
                    rho_min=min(x["rho"] for x in bv), rho_max=max(x["rho"] for x in bv),
                    at_tp_eos=fnum(TP[name]["betaV"]) / 1e6, slope_correlation=fnum(TP[name]["slope_exp"]) / 1e6)
b = iso["betaV"]
b["ratio_tp"] = b["slope_correlation"] / b["at_tp_eos"]                         # the screen of Section 3.3: < 1 fails
b["at_tp_scaled"] = b["at_tp_eos"] / b["eos_over_data_mean"]                    # the same, if the equation of state
b["ratio_tp_scaled"] = b["slope_correlation"] / b["at_tp_scaled"]               # overestimates beta_V there by as much
b["eos_excess_pct_min"] = 100 * (min(x["eos_over_data"] for x in bv) - 1)
b["eos_excess_pct_max"] = 100 * (max(x["eos_over_data"] for x in bv) - 1)
b["tp_excess_over_slope_pct"] = 100 * (b["at_tp_eos"] / b["slope_correlation"] - 1)
b["tp_scaled_excess_over_slope_pct"] = 100 * (b["at_tp_scaled"] / b["slope_correlation"] - 1)
# the observable behind the screen: density of the liquid along each melting line, from the triple point to 120 K
Ts = np.linspace(liq.Tt + 1e-6, T0, 241)
rho_co = np.array([rho_of(AS, T, liq.p_melt_exp(T), liq.rho0) for T in Ts])
i = int(np.argmin(rho_co))
rho_cl_120 = float(np.interp(T0, mc[:, 0], mc[:, 2]))
iso["density_along"] = dict(
    correlation_min_change_pct=100 * (rho_co[i] / liq.rho0 - 1), correlation_T_at_min=float(Ts[i]),
    correlation_p_at_min_MPa=liq.p_melt_exp(float(Ts[i])) / 1e6, correlation_change_120_pct=100 * (rho_co[-1] / liq.rho0 - 1),
    closure_change_120_pct=100 * (rho_cl_120 / liq.rho0 - 1),
    closure_monotonic=int(bool(np.all(np.diff(mc[mc[:, 0] <= T0, 2]) > 0))),
    rho_tp=liq.rho0 * M / 1e3)
out["isobutane"] = iso

# ==== methanol against the measurements of Sun et al. ====================================================================
FITS = {r["name"]: r for r in csv.DictReader(open("data/melting_fits.csv"))}
name = "Methanol"
liq, ad, tc, cr = setup(name)
s = FITS[name]
T0s, a, bb = fnum(s["T0_K"]), fnum(s["a_MPa"]) * 1e6, fnum(s["b"])
p_sun = lambda T: a * ((T / T0s) ** bb - 1.0)
T_sun = lambda p: T0s * (p / a + 1.0) ** (1.0 / bb)
dpdT_sun = lambda T: a * bb * (T / T0s) ** (bb - 1.0) / T0s
P_lo, P_hi = fnum(s["P_min_MPa"]) * 1e6, fnum(s["P_max_MPa"]) * 1e6
mc = melting_curve(liq, cr, tc, T_sun(P_hi) + 3.0, n=500)
if mc[-1, 1] < P_hi:
    raise SystemExit("methanol: the predicted melting line does not reach the top of the measured range")
slope_pred, slope_corr = fnum(TP[name]["slope_pred"]), fnum(TP[name]["slope_exp"])
rows = []
for p in np.linspace(P_lo, P_hi, 41):
    tc_, ts_ = float(np.interp(p, mc[:, 1], mc[:, 0])), T_sun(p)
    tco = T_of_correlation(liq, p, fnum(TP[name]["melt_Tmax"]) - 1e-6)
    rows.append(dict(p_MPa=p / 1e6, T_closure=tc_, T_sun=ts_, T_correlation=tco, closure_minus_sun_K=tc_ - ts_,
                     correlation_minus_sun_K=tco - ts_,
                     rise_err_pct=100 * ((tc_ - liq.Tt) / (ts_ - T0s) - 1),              # each rise from its own zero-pressure end
                     rise_err_correlation_pct=100 * ((tco - liq.Tt) / (ts_ - T0s) - 1)))
d_cl = [r["closure_minus_sun_K"] for r in rows]
d_co = [r["correlation_minus_sun_K"] for r in rows]
out["methanol"] = dict(
    Tt=liq.Tt, T0_fit=T0s, Tt_minus_T0=liq.Tt - T0s, p_fit_at_Tt_MPa=p_sun(liq.Tt) / 1e6,
    P_min_MPa=P_lo / 1e6, P_max_MPa=P_hi / 1e6, T_min=T_sun(P_lo), T_max=T_sun(P_hi), max_dev_fit_K=fnum(s["max_dev_K"]),
    slope_sun_tt=dpdT_sun(liq.Tt) / 1e6, slope_sun_pmin=dpdT_sun(T_sun(P_lo)) / 1e6, slope_pred=slope_pred / 1e6,
    slope_correlation=slope_corr / 1e6, ratio_tt=slope_pred / dpdT_sun(liq.Tt), ratio_correlation=slope_pred / slope_corr,
    sun_over_correlation_pct=100 * (dpdT_sun(liq.Tt) / slope_corr - 1),
    closure_minus_sun_K_min=min(d_cl), closure_minus_sun_K_max=max(d_cl), closure_minus_sun_K_at_pmax=d_cl[-1],
    correlation_minus_sun_K_min=min(d_co), correlation_minus_sun_K_max=max(d_co),
    rise_err_pct_at_pmax=rows[-1]["rise_err_pct"], rise_err_correlation_pct_at_pmax=rows[-1]["rise_err_correlation_pct"],
    rise_err_pct_abs_max=max(abs(r["rise_err_pct"]) for r in rows), n=len(rows), rows=rows)


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(float(o)) else None
    if isinstance(o, np.integer):
        return int(o)
    return o


json.dump(_clean(out), open("results/literature_checks.json", "w"), indent=1)
ib, me = out["isobutane"], out["methanol"]
print("isobutane 120 K: closure %.2f MPa, correlation %.2f MPa; %d states to %.2f MPa; beyond closure %d (max %.2f K below Tm), "
      "beyond correlation %d (max %.2f K); EOS density %.3f..%.3f %%" % (ib["p_closure_MPa"], ib["p_correlation_MPa"], ib["n_states"],
      ib["p_max_MPa"], ib["n_beyond_closure"], ib["max_below_Tm_closure_K"], ib["n_beyond_correlation"], ib["max_below_Tm_correlation_K"],
      ib["eos_dev_pct_min"], ib["eos_dev_pct_max"]))
print("  beta_V data %.3f..%.3f, EOS %.3f..%.3f MPa/K (EOS/data %.3f); at Tt EOS %.3f, slope %.3f, ratio %.3f, scaled %.3f"
      % (b["data_min"], b["data_max"], b["eos_min"], b["eos_max"], b["eos_over_data_mean"], b["at_tp_eos"], b["slope_correlation"],
         b["ratio_tp"], b["ratio_tp_scaled"]))
print("  density along the correlation: min %+.4f %% at %.2f K (%.2f MPa), %+.4f %% at 120 K; closure %+.3f %% at 120 K"
      % tuple(ib["density_along"][k] for k in ("correlation_min_change_pct", "correlation_T_at_min", "correlation_p_at_min_MPa",
                                                "correlation_change_120_pct", "closure_change_120_pct")))
print("methanol vs Sun: slope %.3f vs %.3f (ratio %.3f; correlation %.3f, Sun/correlation %+.1f %%); closure-Sun %.2f..%.2f K, "
      "correlation-Sun %.2f..%.2f K; rise error at %.0f MPa %+.2f %%" % (me["slope_pred"], me["slope_sun_tt"], me["ratio_tt"],
      me["slope_correlation"], me["sun_over_correlation_pct"], me["closure_minus_sun_K_min"], me["closure_minus_sun_K_max"],
      me["correlation_minus_sun_K_min"], me["correlation_minus_sun_K_max"], me["P_max_MPa"], me["rise_err_pct_at_pmax"]))
