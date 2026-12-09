"""Summary statistics, confidence intervals and the uncertainty budget (version 3).

Reads   results/triple_point.csv, results/eos_alternatives.json, results/blind_aromatics.json,
        results/closure_roots.json, results/curve_diagnostics.json, results/common_pressures.json,
        archive/v1/results/triple_point.csv (only to restate what version 1 reported)
Writes  results/statistics.json     every number quoted in the text of the paper

Pure standard library on purpose: the same file is executed by anc/verify.py in a sandbox that has no numpy.
Run from the repository root:   python analysis/summary_stats.py
"""
from __future__ import annotations

import csv
import json
import math
import os
import random

SEED = 20261202
NBOOT = 10000
BAND = 0.15                 # "within +-15 %"

# Assumed standard uncertainties of the inputs (relative).  See Section 4.6 of the paper for where they come from.
U_H = 0.02                  # enthalpy of fusion
U_CV = 0.015                # isochoric heat capacity of the liquid (equations of state state 1-2 %)
U_BETA = 0.01               # thermal pressure coefficient of the liquid
U_W = 0.015                 # virial along the adiabat (density known to 0.03-0.2 %, amplified by K_T/P)
OUTSIDE = 2.0               # factor applied to the three liquid uncertainties when the reference state lies above p_max
RHO_BC = 0.0                # assumed correlation of the errors of beta_V and c_v (Version 3; varied in S["budget_correlations"])
RHO_GW = 0.0                # assumed correlation of the errors of gamma_ad and W_ad (Version 3; varied likewise)
U_MEAS = {"U": 0.06}        # measured initial slope: classes A and B are set below from the scatter of independent determinations


def fnum(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return x


def ok(*v):
    return all(isinstance(x, float) and math.isfinite(x) for x in v)


def load(path):
    rows = []
    for r in csv.DictReader(open(path)):
        d = {}
        for k, v in r.items():
            x = fnum(v)
            d[k] = v if (v != "" and not ok(x) and v not in ("nan", "NaN")) else x
        d["name"] = r["name"]
        for k in ("formula", "eos_ref", "melt_ref", "melt_form", "Hfus_source"):
            if k in r:
                d[k] = r[k]
        rows.append(d)
    return rows


# ---- elementary statistics ----------------------------------------------------------------------------
def median(v):
    s = sorted(v)
    n = len(s)
    return float("nan") if n == 0 else (s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2]))


def quantile(v, q):
    s = sorted(v)
    if not s:
        return float("nan")
    h = (len(s) - 1) * q
    lo = int(math.floor(h))
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (h - lo)


def gm(logs):
    return math.exp(sum(logs) / len(logs))


def rms(logs):
    return math.sqrt(sum(x * x for x in logs) / len(logs))


def boot_indices(n, nboot=NBOOT, seed=SEED):
    """Resampling plan shared by every statistic of a set, so that paired comparisons are paired."""
    rng = random.Random(seed + n)
    return [[int(rng.random() * n) for _ in range(n)] for _ in range(nboot)]


def ci(values):
    return [quantile(values, 0.025), quantile(values, 0.975)]


def describe(logs, plan=None):
    """logs: list of ln(predicted/measured).  Returns point statistics and bootstrap 95 % intervals."""
    n = len(logs)
    if n == 0:
        return dict(n=0)
    out = dict(n=n, gm=gm(logs), rms_log=rms(logs), median_abs_pct=100 * median([abs(math.exp(x) - 1) for x in logs]),
               within15=sum(1 for x in logs if abs(math.exp(x) - 1) <= BAND), max_abs_log=max(abs(x) for x in logs),
               min_ratio=math.exp(min(logs)), max_ratio=math.exp(max(logs)))
    if n >= 5:
        plan = plan or boot_indices(n)
        g, r, m, w = [], [], [], []
        for idx in plan:
            s = [logs[i] for i in idx]
            g.append(gm(s))
            r.append(rms(s))
            m.append(100 * median([abs(math.exp(x) - 1) for x in s]))
            w.append(sum(1 for x in s if abs(math.exp(x) - 1) <= BAND) / n)
        out.update(gm_ci=ci(g), rms_log_ci=ci(r), median_abs_pct_ci=ci(m), within15_frac_ci=ci(w))
    return out


def point_stats(logs):
    """describe() without the bootstrap, for the many subsets of the sensitivity analyses (Version 3)."""
    if not logs:
        return dict(n=0)
    return dict(n=len(logs), gm=gm(logs), rms_log=rms(logs), median_abs_pct=100 * median([abs(math.exp(x) - 1) for x in logs]),
                within15=sum(1 for x in logs if abs(math.exp(x) - 1) <= BAND))


def wilcoxon_exact(d):
    """Two-sided exact Wilcoxon signed-rank p-value for paired differences d (zeros dropped, mid-ranks for ties)."""
    d = [x for x in d if x != 0]
    n = len(d)
    if n == 0:
        return float("nan"), 0
    order = sorted(range(n), key=lambda i: abs(d[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(d[order[j + 1]]) == abs(d[order[i]]):
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = 0.5 * (i + j) + 1
        i = j + 1
    wplus = sum(r for r, x in zip(ranks, d) if x > 0)
    r2 = [int(round(2 * r)) for r in ranks]                # doubled ranks are integers
    total = sum(r2)
    counts = [0] * (total + 1)
    counts[0] = 1
    for r in r2:                                           # distribution of the rank sum under the null
        for s in range(total, r - 1, -1):
            counts[s] += counts[s - r]
    w2 = int(round(2 * wplus))
    lo = min(w2, total - w2)
    p = 2.0 * sum(counts[:lo + 1]) / 2 ** n
    return min(1.0, p), n


# ---- data ------------------------------------------------------------------------------------------------
rows = load("results/triple_point.csv")
by = {r["name"]: r for r in rows}
# Provenance class of the measured slope: curated in data/melting_sources.csv from the original publications
# (A: constrained by measurements at or near the triple point; B: two-parameter fit to high-pressure data,
# extrapolated to the triple point).  Class C is assigned here, mechanically, to any correlation whose slope fails
# the consistency screen beta_V/(dP/dT) < 1 (Version 3; equivalent to dP/dT > beta_V for positive slopes).
try:
    MSRC = {r["name"]: r for r in csv.DictReader(open("data/melting_sources.csv"))}
except FileNotFoundError:
    MSRC = {}
for r in rows:
    r["melt_class"] = MSRC.get(r["name"], {}).get("class", "") if ok(r["slope_exp"]) else ""
    r["melt_class_provenance"] = r["melt_class"]
    if r.get("screen_ok") == 0.0 and r["applicable"] == 1:
        r["melt_class"] = "C"
# Independent determinations of the initial slope (other fits and other data than the correlation used above).
INDEP = {}
if os.path.exists("data/melting_independent.csv"):
    for r_ in csv.DictReader(open("data/melting_independent.csv")):
        INDEP.setdefault(r_["name"], []).append(dict(slope=fnum(r_["slope"]) * 1e6, source=r_["source"], note=r_["note"]))
MEAS_DEV = {"A": [], "B": [], "U": []}
for r in rows:
    vals = [v["slope"] for v in INDEP.get(r["name"], [])]
    r["slope_indep"] = math.exp(sum(math.log(v) for v in vals) / len(vals)) if vals else float("nan")
    if vals and ok(r["slope_exp"]) and r["melt_class_provenance"] in MEAS_DEV:
        MEAS_DEV[r["melt_class_provenance"]] += [math.log(v / r["slope_exp"]) for v in vals]
rms_ = lambda v: math.sqrt(sum(x * x for x in v) / len(v)) if v else float("nan")
U_MEAS["A"] = max(0.02, rms_(MEAS_DEV["A"]))
U_MEAS["B"] = rms_(MEAS_DEV["B"])
U_MEAS["C"] = U_MEAS["B"]
# Version 4: class U (methanol) now has an independent determination (Sun et al.); the same rule as for A and B, but
# never below the 6 % that the curvature of its correlation within 0.4 K of the triple point implies
U_MEAS["U"] = max(U_MEAS["U"], rms_(MEAS_DEV["U"])) if MEAS_DEV["U"] else U_MEAS["U"]
test = [r for r in rows if ok(r["slope_exp"])]                                   # a melting correlation exists
appl = [r for r in test if r["applicable"] == 1]                                 # inside the domain of the theory
solved = [r for r in appl if ok(r["slope_pred"])]                                # Eq. (7) has a solution
no_solution = [r["name"] for r in appl if not ok(r["slope_pred"])]
rejected = [r["name"] for r in test if r["applicable"] != 1]

METHODS = {
    "closure": lambda r: r["slope_pred"],
    "closure_crc_as_tabulated": lambda r: r["slope_pred_crc"],
    "adiabat_rule": lambda r: r["slope_L0"],
    "Rln2_rule": lambda r: r["slope_tallon"],
    "closure_iso_reference": lambda r: r["dS_R"] * 8.314462618 * r["rho_l"] / r["x_pred_iso"] if ok(r["x_pred_iso"]) and r["x_pred_iso"] > 0 else float("nan"),
    "closure_quadratic": lambda r: r["slope_pred_quad"],
}
REEVES = "Reeves-JCP-1964"
SETS = {
    "all": lambda r: True,
    "v1_substances": lambda r: r["in_v1"] == 1,
    "screened": lambda r: r.get("screen_ok") == 1.0,
    "class_A": lambda r: r.get("melt_class") == "A",
    "class_AB": lambda r: r.get("melt_class") in ("A", "B", "U"),
    "class_B": lambda r: r.get("melt_class") == "B",
    "class_U": lambda r: r.get("melt_class") == "U",
    "class_C": lambda r: r.get("melt_class") == "C",
    "without_reeves": lambda r: r["melt_ref"] != REEVES,
    "eos_in_range": lambda r: ok(r["p_ref"]) and r["p_ref"] <= r["eos_pmax"],
    "eos_extrapolated": lambda r: ok(r["p_ref"]) and r["p_ref"] > r["eos_pmax"],
    "rigid": lambda r: r["flexible"] == 0 and r["hbond"] == 0,
    "flexible": lambda r: r["flexible"] == 1,
    "hbond": lambda r: r["hbond"] == 1,
    "rigid_class_A": lambda r: r["flexible"] == 0 and r["hbond"] == 0 and r.get("melt_class") == "A",
}

S = dict(meta=dict(seed=SEED, n_boot=NBOOT, band=BAND,
                   assumed_uncertainties=dict(dH=U_H, cv=U_CV, betaV=U_BETA, W=U_W, outside_factor=OUTSIDE, measured=U_MEAS)))
S["classes"] = {r["name"]: r["melt_class_provenance"] for r in rows if ok(r["slope_exp"])}
S["screen"] = dict(failed=sorted(r["name"] for r in rows if ok(r["slope_exp"]) and r.get("screen_ok") == 0.0 and r["applicable"] == 1),
                   ratio={r["name"]: r["slope_exp_over_betaV"] for r in rows if ok(r["slope_exp"]) and r["applicable"] == 1},
                   ratio_min_passing=min(r["slope_exp_over_betaV"] for r in rows if ok(r["slope_exp"]) and r["applicable"] == 1 and r.get("screen_ok") == 1.0),
                   ratio_max_passing=max(r["slope_exp_over_betaV"] for r in rows if ok(r["slope_exp"]) and r["applicable"] == 1 and r.get("screen_ok") == 1.0))
S["counts"] = dict(
    selected=len(rows), in_v1=sum(1 for r in rows if r["in_v1"] == 1), added=sorted(r["name"] for r in rows if r["in_v1"] != 1),
    with_melting_correlation=len(test), rejected_by_applicability=sorted(rejected), applicable=len(appl),
    no_solution=sorted(no_solution), slope_test=len(solved),
    phase_rule_changed=sorted(r["name"] for r in rows if r["Hfus_source"] != "CRC Handbook"))

# ---- slope test ----------------------------------------------------------------------------------------
S["slope"], S["sets"] = {}, {}
for sname, cond in SETS.items():
    S["slope"][sname] = {}
    for mname, fun in METHODS.items():
        # the two liquid-only baselines need no solution of Eq. (7): they are evaluated on every applicable fluid
        base = appl if mname in ("adiabat_rule", "Rln2_rule") else solved
        sel = [r for r in base if cond(r) and ok(fun(r)) and fun(r) > 0]
        logs = [math.log(fun(r) / r["slope_exp"]) for r in sel]
        S["slope"][sname][mname] = describe(logs)
        if mname == "closure":
            S["sets"][sname] = [r["name"] for r in sel]
            if sel:
                worst = max(sel, key=lambda r: abs(math.log(fun(r) / r["slope_exp"])))
                S["slope"][sname][mname]["worst"] = [worst["name"], fun(worst) / worst["slope_exp"]]
    # both methods on the SAME substances (those for which the closure has a solution)
    sel = [r for r in solved if cond(r)]
    if len(sel) >= 5:
        lc = [abs(math.log(r["slope_pred"] / r["slope_exp"])) for r in sel]
        la = [abs(math.log(r["slope_L0"] / r["slope_exp"])) for r in sel]
        plan = boot_indices(len(sel))
        diff = [rms([math.log(sel[i]["slope_pred"] / sel[i]["slope_exp"]) for i in idx]) -
                rms([math.log(sel[i]["slope_L0"] / sel[i]["slope_exp"]) for i in idx]) for idx in plan]
        p, nn = wilcoxon_exact([a - c for a, c in zip(la, lc)])
        S["slope"][sname]["paired_closure_vs_adiabat"] = dict(
            n=len(sel), rms_log_closure=rms([math.log(r["slope_pred"] / r["slope_exp"]) for r in sel]),
            rms_log_adiabat=rms([math.log(r["slope_L0"] / r["slope_exp"]) for r in sel]),
            rms_difference_ci=ci(diff), closure_better_in=sum(1 for a, c in zip(la, lc) if c < a), wilcoxon_p=p, wilcoxon_n=nn)

# ---- volume change and crystal density (the same comparison expressed differently) ----------------------
sel = solved
xr = [r["x_pred"] / r["x_exp"] for r in sel]
dens = [abs((r["rho_s_pred"] / (r["rho_l"] / (1 - r["x_exp"]))) - 1) for r in sel]
S["volume"] = dict(n=len(sel), x_exp_min_pct=100 * min(r["x_exp"] for r in sel), x_exp_max_pct=100 * max(r["x_exp"] for r in sel),
                   slope_exp_min=min(r["slope_exp"] for r in sel) / 1e6, slope_exp_max=max(r["slope_exp"] for r in sel) / 1e6,
                   median_abs_dx_pct=100 * median([abs(x - 1) for x in xr]),
                   density_median_abs_pct=100 * median(dens), density_mean_abs_pct=100 * sum(dens) / len(dens),
                   density_max_abs_pct=100 * max(dens), density_worst=max(sel, key=lambda r: abs((r["rho_s_pred"] / (r["rho_l"] / (1 - r["x_exp"]))) - 1))["name"])

# ---- null models: how much of the agreement would a constant relative volume change give? --------------
for label, sel in (("all", solved), ("class_AB", [r for r in solved if r.get("melt_class") in ("A", "B", "U")])):
    if len(sel) < 3:
        continue
    lx = [math.log(r["x_exp"]) for r in sel]
    mean = sum(lx) / len(lx)
    insample = [mean - v for v in lx]                       # ln(pred/meas slope) = ln(x_meas / x_const) ... sign irrelevant for rms
    loo = [(sum(lx) - v) / (len(lx) - 1) - v for v in lx]
    S.setdefault("null_constant_volume_change", {})[label] = dict(
        n=len(sel), x_geometric_mean_pct=100 * math.exp(mean), rms_log_in_sample=rms(insample), rms_log_leave_one_out=rms(loo),
        within15_leave_one_out=sum(1 for v in loo if abs(math.exp(v) - 1) <= BAND))

# ---- density exponents ---------------------------------------------------------------------------------
sel = [r for r in appl if ok(r["Gamma_exp"])]
S["exponents"] = dict(n=len(sel), Gamma_below_gamma=sum(1 for r in sel if r["Gamma_exp"] < r["gamma_l"]),
                      exceptions=sorted(r["name"] for r in sel if not r["Gamma_exp"] < r["gamma_l"]),
                      examples={r["name"]: dict(gamma=r["gamma_l"], Gamma_exp=r["Gamma_exp"], Gamma_pred=r["Gamma_pred"])
                                for r in sel if r["name"] in ("Argon", "Methane", "CarbonDioxide")})

# ---- melting curves --------------------------------------------------------------------------------------
def rise_errors(r):
    """Errors in the rise T_m(P) - T_t at the top of the compared range (cap) and half-way up it (half), for the
    closure (Eq. 11), the adiabat rule, and two curves that share the closure's initial slope but have no curvature of
    their own (Version 3):  tangent         T = T_t + (P - p_t)/(dP/dT)_Eq.7
                            scaled adiabat  T = T_t + (T_ad(P) - T_t) * slope_L0/(dP/dT)_Eq.7
    and the change of the predicted temperature at the cap when f is halved or doubled, in units of the rise."""
    span = r["curve_Tcap"] - r["Tt"]
    k = r["slope_L0"] / r["slope_pred"]
    out = dict(closure_cap=r["curve_shift_err_cap"], adiabat_cap=r["adiabat_shift_err_cap"],
               tangent_cap=(r["curve_Pcap_exp"] - r["pt"]) / r["slope_pred"] / span - 1,
               scaled_cap=(1 + r["adiabat_shift_err_cap"]) * k - 1,
               closure_half=r["curve_shift_err_half"], adiabat_half=r["adiabat_shift_err_half"],
               tangent_half=(r["curve_Phalf_exp"] - r["pt"]) / r["slope_pred"] / (0.5 * span) - 1,
               scaled_half=(1 + r["adiabat_shift_err_half"]) * k - 1)
    out["fsens_rise"] = abs(r["curve_fsens_rise_double"] - r["curve_fsens_rise_half"]) if ok(r["curve_fsens_rise_double"], r["curve_fsens_rise_half"]) else float("nan")
    out["fsens_rise_half"], out["fsens_rise_double"] = r["curve_fsens_rise_half"], r["curve_fsens_rise_double"]
    return out


cur = [r for r in solved if ok(r["curve_shift_err_cap"])]
S["curves"] = {}
for sname, cond in SETS.items():
    sel = [r for r in cur if cond(r)]
    if not sel:
        continue
    ec = [abs(r["curve_shift_err_cap"]) for r in sel]
    ea = [abs(r["adiabat_shift_err_cap"]) for r in sel if ok(r["adiabat_shift_err_cap"])]
    d = dict(n=len(sel), substances=[r["name"] for r in sel],
             closure_median_abs_pct=100 * median(ec), closure_mean_abs_pct=100 * sum(ec) / len(ec),
             closure_within5=sum(1 for v in ec if v <= 0.05), closure_within15=sum(1 for v in ec if v <= 0.15),
             closure_worst=[max(sel, key=lambda r: abs(r["curve_shift_err_cap"]))["name"], 100 * max(sel, key=lambda r: abs(r["curve_shift_err_cap"]))["curve_shift_err_cap"]],
             adiabat_n=len(ea), adiabat_median_abs_pct=100 * median(ea), adiabat_mean_abs_pct=100 * sum(ea) / len(ea),
             adiabat_overestimates=sum(1 for r in sel if ok(r["adiabat_shift_err_cap"]) and r["adiabat_shift_err_cap"] > 0),
             Terr_mean_median_pct=100 * median([r["curve_Terr_mean"] for r in sel]),
             Terr_mean_max_pct=100 * max(r["curve_Terr_mean"] for r in sel),
             fsens_median_pct=100 * median([r["curve_fsens"] for r in sel if ok(r["curve_fsens"])]),
             fsens_max_pct=100 * max([r["curve_fsens"] for r in sel if ok(r["curve_fsens"])] or [float("nan")]),
             Tcap_over_Tt_max=max(r["curve_Tcap"] / r["Tt"] for r in sel),
             Pcap_min_MPa=min(r["curve_Pcap_exp"] for r in sel) / 1e6, Pcap_max_MPa=max(r["curve_Pcap_exp"] for r in sel) / 1e6,
             Pcap_median_MPa=median([r["curve_Pcap_exp"] for r in sel]) / 1e6,
             Pcap_min_name=min(sel, key=lambda r: r["curve_Pcap_exp"])["name"], Pcap_max_name=max(sel, key=lambda r: r["curve_Pcap_exp"])["name"])
    rc = {r["name"]: rise_errors(r) for r in sel}
    for key in ("tangent_cap", "scaled_cap", "closure_half", "adiabat_half", "tangent_half", "scaled_half"):
        v = [abs(x[key]) for x in rc.values() if ok(x[key])]
        d[key + "_median_abs_pct"] = 100 * median(v) if v else float("nan")
        d[key + "_n"] = len(v)
    fr = {n_: x["fsens_rise"] for n_, x in rc.items() if ok(x["fsens_rise"])}
    if fr:
        d.update(fsens_rise_n=len(fr), fsens_rise_median_pct=100 * median(list(fr.values())), fsens_rise_max_pct=100 * max(fr.values()),
                 fsens_rise_max_name=max(fr, key=fr.get))
    for side in ("half", "double"):                    # each change of f separately, |change| in units of the predicted rise
        fv = {n_: abs(x["fsens_rise_" + side]) for n_, x in rc.items() if ok(x["fsens_rise_" + side])}
        if fv:
            d.update({f"fsens_{side}_n": len(fv), f"fsens_{side}_median_pct": 100 * median(list(fv.values())),
                      f"fsens_{side}_max_pct": 100 * max(fv.values()), f"fsens_{side}_max_name": max(fv, key=fv.get)})
    for comp in ("tangent", "scaled"):
        both = [x for x in rc.values() if ok(x["closure_cap"], x[comp + "_cap"])]
        if len(both) >= 5:
            p_, nn_ = wilcoxon_exact([abs(x[comp + "_cap"]) - abs(x["closure_cap"]) for x in both])
            d["closure_better_than_" + comp] = sum(1 for x in both if abs(x["closure_cap"]) < abs(x[comp + "_cap"]))
            d["wilcoxon_p_" + comp], d["wilcoxon_n_" + comp] = p_, nn_
    if sname == "all":
        d["per_substance"] = {n_: {k_: 100 * v_ for k_, v_ in x.items()} for n_, x in rc.items()}
    if len(sel) >= 5:
        plan = boot_indices(len(sel))
        d["closure_median_abs_pct_ci"] = ci([100 * median([ec[i] for i in idx]) for idx in plan])
        both = [r for r in sel if ok(r["adiabat_shift_err_cap"])]
        p, nn = wilcoxon_exact([abs(r["adiabat_shift_err_cap"]) - abs(r["curve_shift_err_cap"]) for r in both])
        d.update(adiabat_median_abs_pct_ci=ci([100 * median([abs(both[i]["adiabat_shift_err_cap"]) for i in idx]) for idx in boot_indices(len(both))]),
                 closure_better_in=sum(1 for r in both if abs(r["curve_shift_err_cap"]) < abs(r["adiabat_shift_err_cap"])),
                 wilcoxon_p=p, wilcoxon_n=nn)
    S["curves"][sname] = d

# ---- uncertainty budget -----------------------------------------------------------------------------------
def u_pred_of(r, rho_bc=RHO_BC, rho_gw=RHO_GW):
    """Propagated relative uncertainty of the predicted slope (Version 3).

    gamma = (beta_V - rho R)/(rho cv_res) involves two subtractions of exactly known terms: the relative error of
    beta_V is amplified by A = beta_V/(beta_V - rho R), that of cv by B = cv/cv_res, both at the reference state, and
    the two may be correlated (rho_bc).  The errors of gamma_ad and W_ad may be correlated too (rho_gw)."""
    k_out = 1.0 if r["p_ref"] <= r["eos_pmax"] else OUTSIDE
    A = r["betaV_ref"] / (r["betaV_ref"] - r["rhoR_ref"])
    B = r["cv_over_cvres_ref"]
    ug = k_out * math.sqrt(max((A * U_BETA) ** 2 + (B * U_CV) ** 2 - 2 * rho_bc * A * B * U_BETA * U_CV, 0.0))
    uw = k_out * U_W
    a, g, w = abs(r["S_H"]) * U_H, r["S_gamma"] * ug, r["S_W"] * uw
    return math.sqrt(max(a * a + g * g + w * w + 2 * rho_gw * g * w, 0.0)), dict(dH=a, gamma=abs(g), W=abs(w)), ug, A, B


bud = {}
for r in solved:
    inside = r["p_ref"] <= r["eos_pmax"]
    u_pred, parts, ug, A_sub, B_sub = u_pred_of(r)
    u_meas = U_MEAS.get(r.get("melt_class"), float("nan"))
    bud[r["name"]] = dict(S_H=r["S_H"], S_gamma=r["S_gamma"], S_W=r["S_W"], eos_inside=bool(inside), u_gamma_input=ug,
                          cv_over_cvres=B_sub, betaV_over_betaV_minus_rhoR=A_sub, u_dH=parts["dH"], u_gamma=parts["gamma"],
                          u_W=parts["W"], u_pred=u_pred, u_meas=u_meas, log_ratio=math.log(r["slope_pred"] / r["slope_exp"]),
                          melt_class=r.get("melt_class", ""))
for b_ in bud.values():
    b_["u_pred_pct"] = 100 * b_["u_pred"]
S["budget"] = dict(per_substance=bud,
                   S_H_median=median([b["S_H"] for b in bud.values()]), S_H_range=[min(b["S_H"] for b in bud.values()), max(b["S_H"] for b in bud.values())],
                   S_gamma_median=median([b["S_gamma"] for b in bud.values()]), S_gamma_range=[min(b["S_gamma"] for b in bud.values()), max(b["S_gamma"] for b in bud.values())],
                   S_W_median=median([b["S_W"] for b in bud.values()]), S_W_range=[min(b["S_W"] for b in bud.values()), max(b["S_W"] for b in bud.values())],
                   u_gamma_input_median_pct=100 * median([b["u_gamma_input"] for b in bud.values()]),
                   u_gamma_input_range_pct=[100 * min(b["u_gamma_input"] for b in bud.values()), 100 * max(b["u_gamma_input"] for b in bud.values())],
                   cv_ratio_range=[min(b["cv_over_cvres"] for b in bud.values()), max(b["cv_over_cvres"] for b in bud.values())],
                   betaV_ratio_range=[min(b["betaV_over_betaV_minus_rhoR"] for b in bud.values()), max(b["betaV_over_betaV_minus_rhoR"] for b in bud.values())],
                   cv_ratio_min_name=min(bud, key=lambda n: bud[n]["cv_over_cvres"]), cv_ratio_max_name=max(bud, key=lambda n: bud[n]["cv_over_cvres"]),
                   u_pred_median_pct=100 * median([b["u_pred"] for b in bud.values()]),
                   u_pred_range_pct=[100 * min(b["u_pred"] for b in bud.values()), 100 * max(b["u_pred"] for b in bud.values())])


def model_scatter(items):
    """Method-of-moments estimate of the intrinsic scatter s of the closure:  sum log_ratio^2/(u_i^2 + s^2) = n."""
    items = [b for b in items if ok(b["u_meas"])]
    if len(items) < 4:
        return dict(n=len(items))
    f = lambda s: sum(b["log_ratio"] ** 2 / (b["u_pred"] ** 2 + b["u_meas"] ** 2 + s * s) for b in items) - len(items)
    chi2_0 = f(0.0) + len(items)
    if f(0.0) <= 0:
        return dict(n=len(items), chi2_without_model_term=chi2_0, s_model=0.0)
    lo, hi = 0.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return dict(n=len(items), chi2_without_model_term=chi2_0, s_model=0.5 * (lo + hi))


S["budget"]["model_scatter_all"] = model_scatter(list(bud.values()))
S["budget"]["model_scatter_class_AB"] = model_scatter([b for b in bud.values() if b["melt_class"] in ("A", "B", "U")])
S["budget"]["model_scatter_class_A"] = model_scatter([b for b in bud.values() if b["melt_class"] == "A"])
for b_ in bud.values():
    b_["z"] = b_["log_ratio"] / math.hypot(b_["u_pred"], b_["u_meas"]) if ok(b_["u_meas"]) else float("nan")
S["budget"]["inside_error_bar"] = dict(
    expected_1=0.6827 * sum(1 for b in bud.values() if ok(b["u_meas"])), expected_2=0.9545 * sum(1 for b in bud.values() if ok(b["u_meas"])),
    n=sum(1 for b in bud.values() if ok(b["u_meas"])),
    within_1=sum(1 for b in bud.values() if ok(b["u_meas"]) and abs(b["log_ratio"]) <= math.hypot(b["u_pred"], b["u_meas"])),
    within_2=sum(1 for b in bud.values() if ok(b["u_meas"]) and abs(b["log_ratio"]) <= 2 * math.hypot(b["u_pred"], b["u_meas"])))

# ---- second equation of state --------------------------------------------------------------------------
if os.path.exists("results/eos_alternatives.json"):
    alt = json.load(open("results/eos_alternatives.json"))
    S["eos_alternatives"] = {k: dict(first=v[0]["eos_ref"], second=v[1]["eos_ref"], slope_first=v[0]["slope_pred"] / 1e6,
                                     slope_second=v[1]["slope_pred"] / 1e6, change_pct=100 * (v[1]["slope_pred"] / v[0]["slope_pred"] - 1),
                                     gamma_change_pct=100 * (v[1]["gamma_l"] / v[0]["gamma_l"] - 1),
                                     adiabat_rule_change_pct=100 * (v[1]["slope_L0"] / v[0]["slope_L0"] - 1))
                             for k, v in alt.items()}
    ch = [abs(v["change_pct"]) for v in S["eos_alternatives"].values()]
    S["eos_alternatives"]["_summary"] = dict(n=len(ch), min_abs_pct=min(ch), max_abs_pct=max(ch), median_abs_pct=median(ch))

# ---- predictions ------------------------------------------------------------------------------------------
pred = [r for r in rows if not ok(r["slope_exp"]) and ok(r["slope_pred"]) and r["applicable"] == 1]
tier = lambda r: 1 if (r["p_ref"] <= r["eos_pmax"] and r["T_ref"] <= r["eos_Tmax"]) else (2 if (r["p_ref"] <= 2 * r["eos_pmax"] and r["T_ref"] <= r["eos_Tmax"]) else 3)
S["predictions"] = dict(
    n_all=len(pred), tier1=sorted(r["name"] for r in pred if tier(r) == 1), tier2=sorted(r["name"] for r in pred if tier(r) == 2),
    tier3=sorted(r["name"] for r in pred if tier(r) == 3),
    no_solution=sorted(r["name"] for r in rows if not ok(r["slope_exp"]) and not ok(r["slope_pred"])),
    test_set_tiers={r["name"]: tier(r) for r in solved})
for t in (1, 2, 3):
    sel = [r for r in solved if tier(r) == t]
    if sel:
        S["predictions"][f"test_tier{t}"] = describe([math.log(r["slope_pred"] / r["slope_exp"]) for r in sel])
        S["predictions"][f"test_tier{t}"]["substances"] = [r["name"] for r in sel]

# ---- liquid-state quantities quoted in the discussion ----------------------------------------------------
S["liquid"] = dict(sres_min=min(r["sres_l"] for r in rows), sres_min_name=min(rows, key=lambda r: r["sres_l"])["name"],
                   sres_max=max(r["sres_l"] for r in rows), sres_max_name=max(rows, key=lambda r: r["sres_l"])["name"],
                   sres_noble={r["name"]: r["sres_l"] for r in rows if r["name"] in ("Neon", "Argon", "Krypton", "Xenon")},
                   Tt_over_Tc_min=min(r["Tt"] / r["Tc"] for r in rows), Tt_over_Tc_max=max(r["Tt"] / r["Tc"] for r in rows),
                   identity_err_max=max(r["identity_err"] for r in rows if ok(r["identity_err"])))

# ---- blind test ---------------------------------------------------------------------------------------------
if os.path.exists("results/blind_aromatics.json"):
    b = json.load(open("results/blind_aromatics.json"))
    pts = []
    for name, c in b.items():
        for p in c["points"]:
            pts.append(dict(name=name, T=p["T"], P_meas=p["P_meas"] / 1e6, P_pred=p["P_pred"] / 1e6, errP_pct=100 * (p["P_pred"] / p["P_meas"] - 1),
                            errT_pct=100 * (p["T_pred"] / p["T"] - 1), errT_K=p["T_pred"] - p["T"],
                            rise_err_pct=100 * ((p["T_pred"] - c["Tt"]) / (p["T"] - c["Tt"]) - 1),
                            errP_adiabat_pct=100 * (p["P_adiabat"] / p["P_meas"] - 1),
                            rise_err_adiabat_pct=100 * ((p["T_adiabat"] - c["Tt"]) / (p["T"] - c["Tt"]) - 1), above_Tt_K=p["T"] - c["Tt"]))
    S["blind"] = dict(points=pts, slopes={k: dict(pred=v["slope_pred"] / 1e6, simon=v["slope_simon"] / 1e6, adiabat=v["slope_L0"] / 1e6,
                                                     Hfus=v["Hfus"], eos_pmax=v["eos_pmax"] / 1e6, x_pred_pct=100 * v["x_pred"]) for k, v in b.items()})

# ---- what version 1 reported (recomputed from its archived output) --------------------------------------------
p1 = "archive/v1/results/triple_point.csv"
if os.path.exists(p1):
    r1 = load(p1)
    s1 = [r for r in r1 if ok(r["slope_exp"], r["slope_pred"]) and r["quantum"] == 0]
    logs = [math.log(r["slope_pred"] / r["slope_exp"]) for r in s1]
    c1 = [r for r in r1 if ok(r["curve_shift_err_cap"])]
    S["v1"] = dict(n=len(s1), gm=gm(logs), rms_log=rms(logs), within15=sum(1 for x in logs if abs(math.exp(x) - 1) <= BAND),
                   median_abs_pct=100 * median([abs(math.exp(x) - 1) for x in logs]),
                   curve_n=len(c1), curve_median_abs_pct=100 * median([abs(r["curve_shift_err_cap"]) for r in c1]),
                   adiabat_median_abs_pct=100 * median([abs(r["adiabat_shift_err_cap"]) for r in c1]),
                   n_selected=len(r1), ethane_ratio=[r["slope_pred"] / r["slope_exp"] for r in r1 if r["name"] == "Ethane"][0])

# ---- derived values quoted in the text of the paper ------------------------------------------------------------
NAMES = {"CarbonMonoxide": "carbon monoxide", "CycloHexane": "cyclohexane", "CarbonDioxide": "carbon dioxide", "n-Propane": "propane",
         "IsoButane": "isobutane", "n-Dodecane": "n-dodecane"}
low = lambda n: NAMES.get(n, n.lower())
S["volume"]["density_worst_name"] = low(S["volume"]["density_worst"])
for _d in S["curves"].values():                        # names that the text quotes, in running-text form
    for _k in [k for k in _d if k.endswith(("_max_name", "_min_name"))]:
        _d[_k] = low(_d[_k])
scr = [r for r in solved if r.get("screen_ok") == 1.0]
S["meta"]["assumed_uncertainties"].update(dH_pct=100 * U_H, cv_pct=100 * U_CV, betaV_pct=100 * U_BETA, W_pct=100 * U_W,
                                          measured_pct={k: 100 * v for k, v in U_MEAS.items()})
for sname in S["slope"]:
    for mname, d_ in S["slope"][sname].items():
        if isinstance(d_, dict) and "gm" in d_:
            d_["bias_pct"] = 100 * (d_["gm"] - 1)
        if isinstance(d_, dict) and "worst" in d_:
            d_["worst_name"] = low(d_["worst"][0])
    pc = S["slope"][sname].get("paired_closure_vs_adiabat")
    if pc:
        pc["rms_difference"] = pc["rms_log_closure"] - pc["rms_log_adiabat"]
# reference state beyond the pressure limit of the equation of state, screened substances only
sel = [r for r in scr if r["p_ref"] > r["eos_pmax"]]
S["slope"]["eos_extrapolated_screened"] = dict(closure=describe([math.log(r["slope_pred"] / r["slope_exp"]) for r in sel]))
S["sets"]["eos_extrapolated_screened"] = [r["name"] for r in sel]


def dens_err(r):
    return abs((r["rho_s_pred"] / (r["rho_l"] / (1 - r["x_exp"]))) - 1)


xmin, xmax = min(scr, key=lambda r: r["x_exp"]), max(scr, key=lambda r: r["x_exp"])
S["volume"].update(
    n_screened=len(scr), slope_span=max(r["slope_exp"] for r in scr) / min(r["slope_exp"] for r in scr),
    slope_exp_min=min(r["slope_exp"] for r in scr) / 1e6, slope_exp_max=max(r["slope_exp"] for r in scr) / 1e6,
    x_span=xmax["x_exp"] / xmin["x_exp"], x_exp_min_pct=100 * xmin["x_exp"], x_exp_max_pct=100 * xmax["x_exp"],
    x_exp_min_name=low(xmin["name"]), x_exp_max_name=low(xmax["name"]),
    median_abs_dx_pct_screened=100 * median([abs(r["x_pred"] / r["x_exp"] - 1) for r in scr]),
    density_median_abs_pct_screened=100 * median([dens_err(r) for r in scr]),
    density_max_abs_pct_screened=100 * max(dens_err(r) for r in scr), density_worst_screened=low(max(scr, key=dens_err)["name"]))

sel = [r for r in appl if ok(r["Gamma_exp"]) and r.get("screen_ok") == 1.0]
S["exponents"].update(n=len(sel), Gamma_below_gamma=sum(1 for r in sel if r["Gamma_exp"] < r["gamma_l"]),
                      exceptions=sorted(low(r["name"]) for r in sel if not r["Gamma_exp"] < r["gamma_l"]))

q = [(abs(math.log(r["slope_pred"] / r["slope_exp"])), abs(math.log(r["slope_pred_quad"] / r["slope_exp"]))) for r in scr if ok(r["slope_pred_quad"])]
S["quad"] = dict(n=len(q), closer=sum(1 for a, b in q if b < a - 0.005), further=sum(1 for a, b in q if b > a + 0.005),
                 same=sum(1 for a, b in q if abs(b - a) <= 0.005))

for key in ("model_scatter_all", "model_scatter_class_AB", "model_scatter_class_A"):
    if "s_model" in S["budget"][key]:
        S["budget"][key]["s_model_pct"] = 100 * S["budget"][key]["s_model"]
S["predictions"]["n_listed"] = len(S["predictions"]["tier1"]) + len(S["predictions"]["tier2"])
S["predictions"]["n_tier1"], S["predictions"]["n_tier2"], S["predictions"]["n_tier3"] = (len(S["predictions"][k]) for k in ("tier1", "tier2", "tier3"))

S["liquid"]["identity_err_test_max"] = max(r["identity_err"] for r in solved)
two = [r for r in solved if r.get("n_roots", 1) and r["n_roots"] > 1]
S["roots"] = dict(n=len(solved), with_second_root=len(two), second_root_min=min([r["root2_ratio"] for r in two] or [float("nan")]),
                  first_root_max=max(r["rho_s_pred"] / r["rho_l"] for r in solved), names=sorted(low(r["name"]) for r in two))
cl = [r for r in rows if r["applicable"] == 1]
S["liquid"].update(sres_max_classical=max(r["sres_l"] for r in cl), sres_max_classical_name=low(max(cl, key=lambda r: r["sres_l"])["name"]),
                   sres_min_name=low(S["liquid"]["sres_min_name"]))

if "blind" in S:
    pts = S["blind"]["points"]
    S["blind"].update(P_max=max(p["P_meas"] for p in pts), errT_min=min(p["errT_pct"] for p in pts), errT_max=max(p["errT_pct"] for p in pts),
                      rise_min=min(p["rise_err_pct"] for p in pts), rise_max=max(p["rise_err_pct"] for p in pts),
                      rise_adiabat_min=min(p["rise_err_adiabat_pct"] for p in pts), rise_adiabat_max=max(p["rise_err_adiabat_pct"] for p in pts))
    for v in S["blind"]["slopes"].values():
        v["Hfus_kJ"] = v["Hfus"] / 1e3

if os.path.exists("results/consistency.json"):
    cjs = json.load(open("results/consistency.json"))
    cjs["cc_max"] = max(cjs["clausius_clapeyron_max_rel_err"].values())
    S["consistency"] = cjs

# audit of the calorimetric inputs (data/fusion_inputs.csv, written by build_inputs.py)
if os.path.exists("data/fusion_inputs.csv"):
    fin_ = list(csv.DictReader(open("data/fusion_inputs.csv")))
    selx = [r for r in fin_ if r["selected"] == "1"]
    sp = [(fnum(r["nist_max"]) - fnum(r["nist_min"])) / fnum(r["Hfus"]) for r in selx if r["nist_n"] not in ("", "0", "1")]
    dv = [abs(fnum(r["nist_median"]) - fnum(r["Hfus"])) / fnum(r["Hfus"]) for r in selx if r["nist_n"] not in ("", "0")]
    S["inputs"] = dict(n_pure=len(fin_), n_v1=sum(1 for r in fin_ if r["in_v1"] == "1"), n_selected=len(selx),
                       n_joback=sum(1 for r in fin_ if r["in_v1"] == "1" and r["Hfus_v1_method"] == "JOBACK"),
                       n_dropped=sum(1 for r in fin_ if r["in_v1"] == "1" and r["selected"] != "1"),
                       n_added=sum(1 for r in fin_ if r["in_v1"] != "1" and r["selected"] == "1"),
                       dT_transition=5.0, rel_lump_pct=5.0, dT_triple=1.5,
                       n_spread=len(sp), spread_median_pct=100 * median(sp), spread_p90_pct=100 * quantile(sp, 0.9),
                       n_with_webbook=len(dv), dev_median_pct=100 * median(dv), dev_max_pct=100 * max(dv),
                       n_without_webbook=sum(1 for r in selx if r["nist_n"] in ("", "0")),
                       phase_rule_changed=[low(r["name"]) for r in selx if r["Hfus_source"] != "CRC Handbook"])

# ---- the measured side: scatter of independent determinations, closure against independent slopes, direct volumes ----
S["measured"] = dict(
    n_values_A=len(MEAS_DEV["A"]), rms_dev_A=rms_(MEAS_DEV["A"]), max_dev_A_pct=100 * max(abs(math.exp(x) - 1) for x in MEAS_DEV["A"]),
    n_values_B=len(MEAS_DEV["B"]), rms_dev_B=rms_(MEAS_DEV["B"]), min_dev_B_pct=100 * (math.exp(min(MEAS_DEV["B"])) - 1),
    max_dev_B_pct=100 * (math.exp(max(MEAS_DEV["B"])) - 1),
    n_substances_A=sum(1 for r in rows if r["name"] in INDEP and r["melt_class_provenance"] == "A"),
    n_substances_B=sum(1 for r in rows if r["name"] in INDEP and r["melt_class_provenance"] == "B"),
    u_meas_pct={k: 100 * v for k, v in U_MEAS.items()},
    independent={n: [dict(slope=v["slope"] / 1e6, source=v["source"]) for v in vs] for n, vs in INDEP.items()})
ind_sel = [r for r in solved if ok(r["slope_indep"])]
logs_i = [math.log(r["slope_pred"] / r["slope_indep"]) for r in ind_sel]
logs_c = [math.log(r["slope_pred"] / r["slope_exp"]) for r in ind_sel]
S["measured"].update(rms_dev_A_pct=100 * S["measured"]["rms_dev_A"], rms_dev_B_pct=100 * S["measured"]["rms_dev_B"],
                     n_substances=S["measured"]["n_substances_A"] + S["measured"]["n_substances_B"],
                     n_values=S["measured"]["n_values_A"] + S["measured"]["n_values_B"],
                     n_class_A=sum(1 for r in solved if r["melt_class"] == "A"), n_class_B_all=sum(1 for r in solved if r["melt_class_provenance"] == "B"))
S["measured"]["closure_vs_independent"] = describe(logs_i)
S["measured"]["closure_vs_correlation_same_substances"] = describe(logs_c)
S["measured"]["closure_vs_independent"]["substances"] = [r["name"] for r in ind_sel]
S["measured"]["closure_vs_independent"]["ratios"] = {r["name"]: r["slope_pred"] / r["slope_indep"] for r in ind_sel}
for cls in ("A", "B"):
    sel_ = [r for r in ind_sel if r["melt_class_provenance"] == cls]
    S["measured"]["closure_vs_independent_" + cls] = describe([math.log(r["slope_pred"] / r["slope_indep"]) for r in sel_])
if os.path.exists("data/volume_direct.csv"):
    dv = {}
    for r_ in csv.DictReader(open("data/volume_direct.csv")):
        r = by[r_["name"]]
        pred = r["x_pred"] / r["rho_l"] * 1e6                       # cm3/mol
        corr = r["x_exp"] / r["rho_l"] * 1e6
        dv[r_["name"]] = dict(direct=fnum(r_["dV_cm3_mol"]), u=fnum(r_["u_cm3_mol"]), closure=pred, from_correlation=corr,
                              closure_dev_pct=100 * (pred / fnum(r_["dV_cm3_mol"]) - 1), correlation_dev_pct=100 * (corr / fnum(r_["dV_cm3_mol"]) - 1),
                              Hfus_implied=r["Tt"] * fnum(r_["dV_cm3_mol"]) * 1e-6 * r["slope_exp"], source=r_["source"])
    for v_ in dv.values():
        v_["Hfus_implied_kJ"] = v_["Hfus_implied"] / 1e3
        v_["xray_below_cc_pct"] = 100 * (1 - v_["direct"] / v_["from_correlation"])
    S["volume_direct"] = dv
# Version 3: independent volume evidence in one table (Table 10), evaluated by analysis/volume_evidence.py
if os.path.exists("results/volume_evidence.json"):
    ve = json.load(open("results/volume_evidence.json"))
    vrows = {x["id"]: x for x in ve["rows"]}
    pp, ib = dict(ve["propane"]), dict(ve["isobutane"])
    k88 = vrows["C3H8-K09-88"]
    pp.update(bulk_min_pct=min(pp["bulk_minus_closure_pct"]), bulk_max_pct=max(pp["bulk_minus_closure_pct"]),
              film_min_pct=min(pp["film_diffraction_minus_closure_pct"]), film_max_pct=max(pp["film_diffraction_minus_closure_pct"]),
              film_max_abs_pct=max(abs(x) for x in pp["film_diffraction_minus_closure_pct"]),
              bulk_tp_min=min(pp["bulk_at_tp"]), bulk_tp_max=max(pp["bulk_at_tp"]),
              film_tp_min=min(pp["film_diffraction_at_tp"]), film_tp_max=max(pp["film_diffraction_at_tp"]),
              p_corr_88_MPa=pp["p_corr_88"] / 1e6, p_pred_88_MPa=pp["p_pred_88"] / 1e6, p_fortes_88_MPa=pp["p_fortes_88"] / 1e6,
              V_88_pressure_effect_pct=100 * abs(k88["closure_at_p_correlation"] / k88["closure"] - 1),
              KT_closure_GPa=pp["KT_closure"] / 1e9, alpha_closure_1e4=pp["alpha_closure"] * 1e4, alpha_K09_zero_1e4=pp["alpha_K09_zero"] * 1e4,
              k09_88_from_closure_tp=k88["at_triple_point_via_closure"])
    k09 = [v["closure_dev_pct"] for k, v in vrows.items() if k.startswith("C3H8-K09") and v["state"] != "triple"]   # measured states only
    pp.update(k09_smaller_min_pct=-max(k09), k09_smaller_max_pct=-min(k09))
    ib.update(p_closure_plus2K_MPa=ib["p_closure_plus2K"] / 1e6, p_correlation_plus2K_MPa=ib["p_correlation_plus2K"] / 1e6,
              p_closure_plus5K_MPa=ib["p_closure_plus5K"] / 1e6, p_correlation_plus5K_MPa=ib["p_correlation_plus5K"] / 1e6)
    S["volume_evidence"] = dict(rows=vrows, propane=pp, isobutane=ib, n_rows=len(vrows),
                                n2_co2_max_abs_pct=max(abs(vrows[k]["closure_dev_pct"]) for k in ("N2-GM57", "CO2-C60")),
                                co2_from_correlation_nist=vrows["CO2-C60"]["from_correlation"] * 8800.0 / by["CarbonDioxide"]["Hfus"],
                                from_slope=[k for k, v in vrows.items() if v["from_melting_slope"] == "yes"])
    if "crystal" in ve:          # crystal volumes measured without a melting curve, with those compiled for the second paper
        cx = json.loads(json.dumps(ve["crystal"]))
        a_, c_, n_ = cx["argon"], cx["co2"], cx["neutron"]
        a_["closure_excess_pct"] = 100 * (a_["V_closure_tp"] / a_["V_xray_tp"] - 1)
        c_.update(closure_excess_min_pct=100 * (c_["V_closure_tp"] / c_["V_xray_fit_tp"] - 1),
                  closure_excess_max_pct=100 * (c_["V_closure_tp"] / c_["V_xray_tp"] - 1),
                  xray_vs_correlation_max_abs_pct=max(abs(c_["xray_minus_correlation_pct"]), abs(c_["xray_fit_minus_correlation_pct"])),
                  clusius_vs_closure_abs_pct=abs(100 * (c_["V_clusius_tp"] / c_["V_closure_tp"] - 1)))
        n_.update(N2_below_dilatometry_pct=-n_["N2_vs_dilatometry_pct"], CH4_below_CC_pct=-n_["CH4_vs_CC_pct"],
                  CH4_own_below_CC_pct=100 * (1 - cx["own_expansion"]["Methane"]["V_tp"] / vrows["CH4-CDC75"]["value"]))
        ok_ = cx["own_expansion"]["Krypton"]
        ok_["both_within_pct"] = max(abs(ok_["closure_vs_pct"]), abs(ok_["correlation_vs_pct"]))
        a_["xray_vs_correlation_abs_pct"] = abs(a_["xray_minus_correlation_pct"])
        cx["min_abs_pct"], cx["max_abs_pct"] = abs(cx["min_pct"]), abs(cx["max_pct"])
        COMPILED = ("Anderson1972", "Schwalbe1973", "MaynardCasely2020", "Cheng1975", "Mangan2017", "vanNes1979", "Kirchner2008",
                    "Jonsson1976", "Bernes2023", "Kahn1973")
        cx["n_compiled"] = sum(v["source"] in COMPILED for v in vrows.values())
        cx["n_independent_rows"] = sum(v["quantity"] == "Vs" and v["from_melting_slope"] == "no" for v in vrows.values())
        cx["kr80"] = dict(value=vrows["Kr-A72-80"]["value"])
        S["volume_evidence"]["crystal"] = cx
if os.path.exists("results/isobutane_points.json"):
    ip = json.load(open("results/isobutane_points.json"))
    S["isobutane_points"] = dict(points=[dict(T=p_["T"], P_MPa=p_["P"] / 1e6, T_pred=p_["T_pred"], rise_err_pct=100 * p_["rise_err"],
                                              rise_err_adiabat_pct=100 * p_["rise_err_adiabat"], p_over_pmax=p_["p_over_pmax"]) for p_ in ip],
                                 secant_first=(ip[0]["P"] - by["IsoButane"]["pt"]) / (ip[0]["T"] - by["IsoButane"]["Tt"]) / 1e6 if ip else float("nan"))

# independent calorimetric values (elements and small inorganic molecules): agreement and effect on the prediction
if os.path.exists("data/fusion_independent.csv"):
    ind = list(csv.DictReader(open("data/fusion_independent.csv")))
    hv = [(r_, by[r_["name"]]) for r_ in ind if r_["Hfus_alt"] and r_["name"] in by]
    devs = {a["name"]: 100 * (b["Hfus"] / fnum(a["Hfus_alt"]) - 1) for a, b in hv}
    alts = [b for a, b in hv if ok(b.get("slope_pred_alt", float("nan")), b["slope_pred"])]
    gaps = {a["name"]: by[a["name"]]["Tt"] - fnum(a["transition_T"]) for a in ind if a["transition_T"] and a["name"] in by}
    S["inputs_independent"] = dict(
        n=len(hv), dev_pct=devs, dH_dev_max_pct=max(abs(v) for v in devs.values()), dH_dev_max_name=low(max(devs, key=lambda k_: abs(devs[k_]))),
        dH_dev_median_pct=median([abs(v) for v in devs.values()]),
        n_slope=len(alts), slope_change_max_pct=100 * max(abs(b["slope_pred_alt"] / b["slope_pred"] - 1) for b in alts),
        slope_change_max_name=low(max(alts, key=lambda b: abs(b["slope_pred_alt"] / b["slope_pred"] - 1))["name"]),
        ratio_alt={b["name"]: b["slope_pred_alt"] / b["slope_exp"] for b in alts if ok(b["slope_exp"])},
        transition_gap_K=gaps, n_no_webbook_test=sum(1 for r in test if r["name"] in {a["name"] for a in ind}))

# ==== Version 3 ====================================================================================================
# ---- what correcting the measured slopes changed: old (forward difference of Versions 1-2) and corrected, side by side
def slope_stats(key, screen_key, cond):
    out = {}
    for mname in ("closure", "adiabat_rule", "Rln2_rule"):
        fun = METHODS[mname]
        base = appl if mname in ("adiabat_rule", "Rln2_rule") else solved
        sel_ = [r for r in base if cond(r, screen_key) and ok(fun(r), r[key]) and fun(r) > 0 and r[key] > 0]
        out[mname] = point_stats([math.log(fun(r) / r[key]) for r in sel_])
        if sel_ and mname == "closure":
            w_ = max(sel_, key=lambda r: abs(math.log(fun(r) / r[key])))
            out[mname]["worst"] = [w_["name"], fun(w_) / w_[key]]
    return out


COHORT = {"all": lambda r, sk: True, "screened": lambda r, sk: r.get(sk) == 1.0,
          "class_A": lambda r, sk: r.get("melt_class") == "A", "class_B": lambda r, sk: r.get("melt_class_provenance") == "B"}
MEAS_DEV_OLD = {"A": [], "B": []}
for r in rows:
    if INDEP.get(r["name"]) and ok(r["slope_exp_forward"]) and r["melt_class_provenance"] in MEAS_DEV_OLD:
        MEAS_DEV_OLD[r["melt_class_provenance"]] += [math.log(v["slope"] / r["slope_exp_forward"]) for v in INDEP[r["name"]]]
U_MEAS_OLD = {"U": U_MEAS["U"], "A": max(0.02, rms_(MEAS_DEV_OLD["A"])), "B": rms_(MEAS_DEV_OLD["B"])}
U_MEAS_OLD["C"] = U_MEAS_OLD["B"]
bench = {}
for r in test:
    so, sn = r["slope_exp_forward"], r["slope_exp"]
    dS = r["dS_R"] * 8.314462618
    b_ = dict(slope_old=so / 1e6, slope_new=sn / 1e6, change_pct=100 * (sn / so - 1), dV_old=dS / so * 1e6, dV_new=dS / sn * 1e6,
              x_old_pct=100 * r["x_exp_forward"], x_new_pct=100 * r["x_exp"], screen_old=int(r["screen_ok_forward"]), screen_new=int(r["screen_ok"]),
              segment=int(r["melt_segment"]), n_segments=int(r["melt_parts"]), side=int(r["melt_side"]), applicable=int(r["applicable"]),
              p_corr_at_Tt_MPa=r["melt_p_at_Tt"] / 1e6, T_star_minus_Tt=r["melt_T_star"] - r["Tt"],
              slope_T_star=r["slope_exp_T_star"] / 1e6, T_star_change_pct=100 * (r["slope_exp_T_star"] / sn - 1))
    if ok(r["slope_pred"]):
        b_.update(ratio_old=r["slope_pred"] / so, ratio_new=r["slope_pred"] / sn)
    bench[r["name"]] = b_
items_old = [dict(b, log_ratio=math.log(by[n]["slope_pred"] / by[n]["slope_exp_forward"]), u_meas=U_MEAS_OLD.get(b["melt_class"], float("nan")))
             for n, b in bud.items()]
S["benchmark"] = dict(
    per_substance=bench,
    stats={k: dict(old=slope_stats("slope_exp_forward", "screen_ok_forward", c), new=slope_stats("slope_exp", "screen_ok", c)) for k, c in COHORT.items()},
    u_meas_A_pct=dict(old=100 * U_MEAS_OLD["A"], new=100 * U_MEAS["A"]), u_meas_B_pct=dict(old=100 * U_MEAS_OLD["B"], new=100 * U_MEAS["B"]),
    model_scatter_all_pct=dict(old=100 * model_scatter(items_old).get("s_model", float("nan")), new=S["budget"]["model_scatter_all"].get("s_model_pct")),
    model_scatter_class_A_pct=dict(old=100 * model_scatter([b for b in items_old if b["melt_class"] == "A"]).get("s_model", float("nan")),
                                   new=S["budget"]["model_scatter_class_A"].get("s_model_pct")),
    changed_more_than_1pct=sorted(n for n, b in bench.items() if abs(b["change_pct"]) > 1 and b["applicable"]),
    max_abs_change_other_pct=max(abs(b["change_pct"]) for n, b in bench.items() if b["applicable"] and abs(b["change_pct"]) <= 1.0),
    water=dict(slope_old=bench["Water"]["slope_old"], slope_new=bench["Water"]["slope_new"], dV_new=bench["Water"]["dV_new"],
               x_old_pct=bench["Water"]["x_old_pct"], x_new_pct=bench["Water"]["x_new_pct"], segment=bench["Water"]["segment"],
               screen_old=bench["Water"]["screen_old"], screen_new=bench["Water"]["screen_new"]) if "Water" in bench else {},
    methanol=dict(slope_old=bench["Methanol"]["slope_old"], slope_new=bench["Methanol"]["slope_new"], change_pct=bench["Methanol"]["change_pct"],
                  ratio_old=bench["Methanol"]["ratio_old"], ratio_new=bench["Methanol"]["ratio_new"]) if "Methanol" in bench else {})
for sk in S["benchmark"]["stats"].values():
    for side in sk.values():
        for d_ in side.values():
            if "gm" in d_:
                d_["bias_pct"] = 100 * (d_["gm"] - 1)
if "Water" in by and S["benchmark"]["water"]:         # regression check: ice Ih against Clausius-Clapeyron
    w_ = by["Water"]
    v_ice = 18.015268e-3 / 916.72                     # molar volume of ice Ih at the triple point (Feistel and Wagner 2006), m3/mol
    cc_ = w_["Hfus"] / w_["Tt"] / (1.0 / w_["rho_l"] - v_ice)
    S["benchmark"]["water"].update(cc_ice_Ih=cc_ / 1e6, cc_dev_abs_pct=abs(100 * (w_["slope_exp"] / cc_ - 1)))
offs_ = {n: abs(b["T_star_minus_Tt"]) for n, b in bench.items() if ok(b["T_star_minus_Tt"])}
S["benchmark"]["offset_abs_K"] = offs_
S["benchmark"]["offset_others_max_K"] = max(v for n, v in offs_.items() if n not in ("Isopentane", "Ethanol", "Hydrogen"))

# ---- disposition of every substance that has a melting correlation (the 22 "eligible" substances) ------------------
roots_j = json.load(open("results/closure_roots.json")) if os.path.exists("results/closure_roots.json") else {}
solved_names = {r["name"] for r in solved}
disp = {}
for r in test:
    n = r["name"]
    in_slope, in_curve = n in solved_names, n in solved_names and ok(r["curve_shift_err_cap"])
    if r["quantum"] == 1:
        why = "quantum fluid: outside the domain of the theory (applicability test)"
    elif r["applicable"] != 1:
        why = "gamma not positive in the triple-point liquid (applicability test)" if r["gamma_l"] <= 0 else "residual heat capacity not positive (applicability test)"
    elif not in_slope:
        rj = roots_j.get(n, {})
        why = "no root of Eq. (7): the adiabat could be traced only to %.3f times the liquid density (%s)" % (
            rj.get("adiabat_end_ratio") or float("nan"), rj.get("adiabat_end_reason", "?"))
    else:
        why = ""
    why_curve = why
    if in_slope and not in_curve:
        why_curve = "compared range shorter than 3 %% of T_t (equation of state limited to %.0f MPa)" % (r["eos_pmax"] / 1e6)
    disp[n] = dict(melt_class=r["melt_class_provenance"], applicable=int(r["applicable"]), slope_primary=int(in_slope), curve_primary=int(in_curve),
                   screen=int(r["screen_ok"]) if ok(r["screen_ok"]) else None,
                   eos_in_range=int(r["p_ref"] <= r["eos_pmax"]) if in_slope else None,
                   excluded_slope=why, excluded_curve=why_curve)
S["disposition"] = dict(per_substance=disp, n=len(disp), n_slope=sum(v["slope_primary"] for v in disp.values()),
                        n_curve=sum(v["curve_primary"] for v in disp.values()),
                        excluded_slope=sorted(n for n, v in disp.items() if not v["slope_primary"]),
                        excluded_curve=sorted(n for n, v in disp.items() if not v["curve_primary"]))

# ---- roots of Eq. (7) and the followed branch along the curves ---------------------------------------------------
if roots_j:
    sel_roots = {n: rj["roots"][0] for n, rj in roots_j.items() if rj.get("roots")}
    others = {n: rj["roots"][1:] for n, rj in roots_j.items() if len(rj.get("roots", [])) > 1}
    S["roots"].update(
        selected_residual_max=max(abs(v["residual"]) for v in sel_roots.values()),
        selected_KT_ratio_min=min(v["KT_crystal"] / v["KT_liquid"] for v in sel_roots.values()),
        selected_KT_ratio_min_name=low(min(sel_roots, key=lambda n: sel_roots[n]["KT_crystal"] / sel_roots[n]["KT_liquid"])),
        selected_KT_ratio_max=max(v["KT_crystal"] / v["KT_liquid"] for v in sel_roots.values()),
        selected_softer_than_liquid=sorted(low(n) for n, v in sel_roots.items() if v["KT_crystal"] < v["KT_liquid"]),
        selected_KT_positive=sum(1 for v in sel_roots.values() if v["KT_crystal"] > 0), n_selected=len(sel_roots),
        other_residual_max=max([abs(o["residual"]) for v in others.values() for o in v] or [float("nan")]),
        other_KT_negative=sum(1 for v in others.values() for o in v if o["KT_crystal"] < 0),
        n_other=sum(len(v) for v in others.values()),
        other_p_ref_over_pmax_min=min([o["p_ref_over_pmax"] for v in others.values() for o in v] or [float("nan")]),
        other_p_ref_over_pmax_max=max([o["p_ref_over_pmax"] for v in others.values() for o in v] or [float("nan")]),
        per_substance={n: [dict(rho_ratio=o["rho_ratio"], residual=o["residual"], KT_crystal_GPa=o["KT_crystal"] / 1e9,
                                KT_liquid_GPa=o["KT_liquid"] / 1e9, p_ref_over_pmax=o["p_ref_over_pmax"], T_ref_over_Tmax=o["T_ref_over_Tmax"],
                                selected=o["selected"]) for o in rj["roots"]] for n, rj in roots_j.items() if rj.get("roots")},
        adiabat_end={n: dict(ratio=rj["adiabat_end_ratio"], reason=rj["adiabat_end_reason"]) for n, rj in roots_j.items()})
if os.path.exists("results/curve_diagnostics.json"):
    cdj = json.load(open("results/curve_diagnostics.json"))
    cd = {}
    for n, c in cdj.items():
        if "track" not in c:
            continue
        inr = [t for t in c["track"] if t["p"] <= c["p_cap"] * (1 + 1e-9)] or c["track"][:1]
        cd[n] = dict(residual_max=max(t["residual"] for t in c["track"]), KT_crystal_min_GPa=min(t["KT_crystal"] for t in c["track"]) / 1e9,
                     KT_ratio_min=min(t["KT_crystal"] / t["KT_liquid"] for t in c["track"]),
                     KT_ratio_min_in_range=min(t["KT_crystal"] / t["KT_liquid"] for t in inr),
                     table_fraction_max=max(t["rho_s_over_table_end"] for t in c["track"]),
                     other_roots_stable=sum(1 for t in c["track"] for o in t["other_roots"] if o["KT_crystal"] > 0),
                     other_roots_unstable=sum(1 for t in c["track"] for o in t["other_roots"] if o["KT_crystal"] <= 0),
                     other_root_p_over_followed_min=min([o["p"] / t["p"] for t in c["track"] for o in t["other_roots"] if o["KT_crystal"] > 0] or [float("nan")]),
                     end_reason=c["end"]["reason"], end_T_over_Tt=c["end"]["T_end"] / by[n]["Tt"], end_p_MPa=c["end"]["p_end"] / 1e6,
                     end_p_over_cap=c["end"]["p_end"] / c["p_cap"])
    S["branches"] = dict(per_substance=cd, n=len(cd), residual_max=max(v["residual_max"] for v in cd.values()),
                         KT_crystal_positive_everywhere=sum(1 for v in cd.values() if v["KT_crystal_min_GPa"] > 0),
                         continues=sorted(low(n) for n, v in cd.items() if v["end_reason"] == "continues"),
                         table_end=sorted(low(n) for n, v in cd.items() if v["end_reason"] == "end of the tabulated adiabat"),
                         merged=sorted(low(n) for n, v in cd.items() if v["end_reason"] == "branch merges with another root"),
                         solver=sorted(low(n) for n, v in cd.items() if v["end_reason"] == "solver"),
                         unstable=sorted(low(n) for n, v in cd.items() if v["end_reason"] == "crystal mechanically unstable"),
                         end_p_over_cap_min=min(v["end_p_over_cap"] for v in cd.values()),
                         stopped_end_p_min_MPa=min([v["end_p_MPa"] for v in cd.values() if v["end_reason"] != "continues"] or [float("nan")]),
                         softer_than_liquid_in_range=sorted(low(n) for n, v in cd.items() if v["KT_ratio_min_in_range"] < 1),
                         stable_second_branch_p_ratio_min=min([v["other_root_p_over_followed_min"] for v in cd.values() if ok(v["other_root_p_over_followed_min"])] or [float("nan")]))
    S["branches"]["n_continues"] = len(S["branches"]["continues"])
    fl = {}
    for n, c in cdj.items():
        for lab, v in c.get("fsens", {}).items():
            if not v.get("reached_cap", 1):
                e_ = v.get("end", {})
                fl[n + "_" + lab] = dict(name=low(n), change=lab, f=v["f"], KT_crystal_Tt_GPa=v["KT_crystal_Tt"] / 1e9,
                                         KT_crystal_Tt_default_GPa=c["KT_crystal_Tt"] / 1e9, reason=e_.get("reason", ""),
                                         end_above_Tt_K=e_.get("T_end", float("nan")) - by[n]["Tt"], end_p_MPa=e_.get("p_end", float("nan")) / 1e6)
    S["branches"]["f_changed_lost"] = fl
    S["branches"]["f_changed_lost_names"] = sorted({v["name"] for v in fl.values()})
    S["branches"]["f_changed_lost_end_above_Tt_max_K"] = max([v["end_above_Tt_K"] for v in fl.values()] or [float("nan")])

# ---- errors at common pressures --------------------------------------------------------------------------------------
if os.path.exists("results/common_pressures.json"):
    cpj = json.load(open("results/common_pressures.json"))
    cps = {}
    for n, c in cpj.items():
        if n not in solved_names:
            continue
        Ts = by[n].get("melt_T_star", float("nan")) if n in by else float("nan")
        T0 = Ts if ok(Ts) else c["Tt"]            # measured rise from the correlation's own triple point (offset up to 0.7 K)
        for q in c["points"]:
            rise = q["T_exp"] - T0
            Ta = q["T_adiabat"] if q["T_adiabat"] is not None else float("nan")
            cps.setdefault(q["P"], []).append(dict(
                name=n, closure=(q["T_pred"] - c["Tt"]) / rise - 1, adiabat=(Ta - c["Tt"]) / rise - 1,
                tangent=(q["P"] - c["pt"]) / c["slope_pred"] / rise - 1, scaled=(Ta - c["Tt"]) * c["slope_L0"] / c["slope_pred"] / rise - 1))
    S["common_pressures"] = {}
    for P_, lst in sorted(cps.items()):
        d_ = dict(P_MPa=P_ / 1e6, n=len(lst), substances=[e["name"] for e in lst])
        for m in ("closure", "adiabat", "tangent", "scaled"):
            v = [abs(e[m]) for e in lst if ok(e[m])]
            d_[m + "_median_abs_pct"] = 100 * median(v) if v else float("nan")
            d_[m + "_n"] = len(v)
        d_["per_substance"] = {e["name"]: {m: 100 * e[m] for m in ("closure", "adiabat", "tangent", "scaled")} for e in lst}
        S["common_pressures"]["%.0f" % (P_ / 1e6)] = d_

# offset of the melting correlations from the triple point of the equation of state: effect on the rise errors at the cap
off = [(abs((1 + r["curve_shift_err_cap"]) * (r["curve_Tcap"] - r["Tt"]) / (r["curve_Tcap"] - r["melt_T_star"]) - 1 - r["curve_shift_err_cap"]),
        r["name"], r["melt_T_star"] - r["Tt"]) for r in cur if ok(r.get("melt_T_star", float("nan")))]
if off:
    mx = max(off)
    S["curves"]["all"]["offset_effect_max_pp"] = 100 * mx[0]
    S["curves"]["all"]["offset_effect_max_name"] = low(mx[1])
    S["curves"]["all"]["offset_effect_max_K"] = mx[2]
    S["curves"]["all"]["offset_effect_others_max_pp"] = 100 * max([o[0] for o in off if o[1] != mx[1]] or [0.0])

# ---- uncertainty: correlations, alternative equations of state, one family or source left out ------------------------
grid_rho = (-1.0, -0.5, 0.0, 0.5, 1.0)
sc = []
for rbc in grid_rho:
    for rgw in grid_rho:
        its = [dict(u_pred=u_pred_of(r, rbc, rgw)[0], u_meas=bud[r["name"]]["u_meas"], log_ratio=bud[r["name"]]["log_ratio"],
                    melt_class=bud[r["name"]]["melt_class"]) for r in solved]
        sc.append(dict(rho_betaV_cv=rbc, rho_gamma_W=rgw, u_pred_median_pct=100 * median([b["u_pred"] for b in its]),
                       s_model_all_pct=100 * model_scatter(its).get("s_model", float("nan")),
                       s_model_class_A_pct=100 * model_scatter([b for b in its if b["melt_class"] == "A"]).get("s_model", float("nan"))))
v2 = [math.hypot(U_BETA, U_CV * r["cv_over_cvres_ref"]) * (1.0 if r["p_ref"] <= r["eos_pmax"] else OUTSIDE) for r in solved]
u2 = [math.sqrt((abs(r["S_H"]) * U_H) ** 2 + (r["S_gamma"] * g_) ** 2 + (r["S_W"] * U_W * (1.0 if r["p_ref"] <= r["eos_pmax"] else OUTSIDE)) ** 2)
      for r, g_ in zip(solved, v2)]
S["budget_correlations"] = dict(
    grid=sc, u_pred_median_min_pct=min(x["u_pred_median_pct"] for x in sc), u_pred_median_max_pct=max(x["u_pred_median_pct"] for x in sc),
    s_model_all_min_pct=min(x["s_model_all_pct"] for x in sc), s_model_all_max_pct=max(x["s_model_all_pct"] for x in sc),
    s_model_class_A_min_pct=min(x["s_model_class_A_pct"] for x in sc), s_model_class_A_max_pct=max(x["s_model_class_A_pct"] for x in sc),
    u_pred_median_version2_pct=100 * median(u2),
    assumed_inputs_pct=dict(dH=100 * U_H, cv=100 * U_CV, betaV=100 * U_BETA, W=100 * U_W, outside_factor=OUTSIDE))
if "eos_alternatives" in S:
    for k_, v_ in S["eos_alternatives"].items():
        if k_ in bud:
            v_["u_pred_pct"] = bud[k_]["u_pred_pct"]
            v_["within_u_pred"] = int(abs(v_["change_pct"]) <= bud[k_]["u_pred_pct"])
FAMILY = {"Neon": "noble gases", "Argon": "noble gases", "Krypton": "noble gases", "Nitrogen": "diatomics", "CarbonMonoxide": "diatomics",
          "Oxygen": "diatomics", "Fluorine": "diatomics", "Methane": "methane and carbon dioxide", "CarbonDioxide": "methane and carbon dioxide",
          "Ethane": "alkanes", "n-Propane": "alkanes", "n-Butane": "alkanes", "IsoButane": "alkanes", "Isopentane": "alkanes", "n-Pentane": "alkanes",
          "CycloHexane": "alkanes", "Ethylene": "alkenes", "Propylene": "alkenes", "Methanol": "alcohols", "Ethanol": "alcohols"}
REEVES_DATA = {n for n, m in MSRC.items() if "Reeves1964" in m.get("basis_sources", "") and m.get("class") == "B" and n != "IsoButane"}
SOURCE = {r["name"]: ("Reeves1964" if r["name"] in REEVES_DATA else r["name"]) for r in solved}


def loo(groups):
    out = {}
    for g in sorted(set(groups[r["name"]] for r in solved)):
        keep = [r for r in solved if groups[r["name"]] != g]
        d_ = point_stats([math.log(r["slope_pred"] / r["slope_exp"]) for r in keep])
        d_["left_out"] = sorted(r["name"] for r in solved if groups[r["name"]] == g)
        d_["s_model_pct"] = 100 * model_scatter([bud[r["name"]] for r in keep]).get("s_model", float("nan"))
        out[g] = d_
    return out


S["leave_out"] = dict(family=loo(FAMILY), source={k_: v_ for k_, v_ in loo(SOURCE).items() if k_ == "Reeves1964"}, substance=loo({r["name"]: r["name"] for r in solved}))
for kind in ("family", "substance"):
    L = S["leave_out"][kind]
    S["leave_out"][kind + "_range"] = dict(gm=[min(v["gm"] for v in L.values()), max(v["gm"] for v in L.values())],
                                           rms_log=[min(v["rms_log"] for v in L.values()), max(v["rms_log"] for v in L.values())],
                                           median_abs_pct=[min(v["median_abs_pct"] for v in L.values()), max(v["median_abs_pct"] for v in L.values())],
                                           s_model_pct=[min(v["s_model_pct"] for v in L.values()), max(v["s_model_pct"] for v in L.values())],
                                           rms_log_min_without=min(L, key=lambda k_: L[k_]["rms_log"]),
                                           rms_log_max_without=max(L, key=lambda k_: L[k_]["rms_log"]))

# ==== Version 4 ====================================================================================================
# The checks asked for by the review of the paper's v2 (manuscript Version 3), computed by analysis/revision4.py.
S["v4"] = {}
if os.path.exists("results/revision4.json"):
    r4 = json.load(open("results/revision4.json"))
    A4 = {n: v["anchor"] for n, v in r4.items() if "anchor" in v}
    # ---- Proposition 3: what the anchor imposes and what it does not -------------------------------------------------
    jac_dev = [abs(a["jacobian"]["det_numeric"] / a["jacobian"]["det_analytic"] - 1) for a in A4.values()]
    others4 = [o for a in A4.values() for o in a["other_states_at_pt"]]
    S["v4"]["anchor"] = dict(
        n=len(A4), p_res_max=max(abs(a["p_res"]) for a in A4.values()), mu_res_max=max(abs(a["mu_res"]) for a in A4.values()),
        dS_res_max=max(abs(a["dS_res"]) for a in A4.values()),
        KT_rel_diff_max=max(abs(a["KT_rel_diff"]) for a in A4.values()),
        dKdf_rel_diff_max=max(abs(a["dKdf_rel_diff"]) for a in A4.values()),
        dKdf_ideal_rel_diff_max=max(abs(a["dKdf_analytic"] / a["dKdf_ideal"] - 1) for a in A4.values()),
        psi_over_gamma_max=max(abs(a["psi_over_gamma"]) for a in A4.values()),
        dKdf_MPa_min=min(-a["dKdf_analytic"] for a in A4.values()) / 1e6, dKdf_MPa_max=max(-a["dKdf_analytic"] for a in A4.values()) / 1e6,
        f_star_over_f_min=min(a["f_star_over_f"] for a in A4.values()),
        f_star_over_f_min_name=low(min(A4, key=lambda n: A4[n]["f_star_over_f"])),
        f_star_over_f_max=max(a["f_star_over_f"] for a in A4.values()),
        n_stable_assigned=sum(1 for a in A4.values() if a["KT_analytic"] > 0),
        unstable_at_half=sorted(low(n) for n, a in A4.items() if a["f_star"] < 0.5 * a["f"]),
        unstable_at_double=sorted(low(n) for n, a in A4.items() if a["f_star"] < 2.0 * a["f"]),
        n_unstable_at_double=sum(1 for a in A4.values() if a["f_star"] < 2.0 * a["f"]),
        jacobian_rel_diff_max=max(jac_dev),
        gibbs_duhem_max=max(max(abs(a["jacobian"]["gibbs_duhem_liquid"]), abs(a["jacobian"]["gibbs_duhem_crystal"])) for a in A4.values()),
        n_other_states=len(others4), n_other_states_unstable=sum(1 for o in others4 if o["KT_crystal"] < 0),
        other_states_dmu_min=min([o["dmu_vs_anchor"] for o in others4] or [float("nan")]),
        other_states_substances=sorted(low(n) for n, a in A4.items() if a["other_states_at_pt"]),
        per_substance={n: dict(f=a["f"], KT_GPa=a["KT_analytic"] / 1e9, dKdf_GPa=a["dKdf_analytic"] / 1e9, KT_f0_GPa=a["KT_f0"] / 1e9,
                               f_star=a["f_star"], f_star_over_f=a["f_star_over_f"], gamma_s=a["gamma_s"],
                               KT_double_GPa=r4[n]["anchor_KT_by_f"]["double"] / 1e9, KT_half_GPa=r4[n]["anchor_KT_by_f"]["half"] / 1e9,
                               KT_rel_diff=a["KT_rel_diff"], dKdf_rel_diff=a["dKdf_rel_diff"], KT_liquid_GPa=a["KT_liquid"] / 1e9,
                               other_states=[dict(rho_ratio=o["rho_ratio"], KT_GPa=o["KT_crystal"] / 1e9, dmu=o["dmu_vs_anchor"])
                                             for o in a["other_states_at_pt"]]) for n, a in A4.items()})
    # ---- the search for roots of Eq. (7) --------------------------------------------------------------------------
    srch = {n: v["search"] for n, v in r4.items()}
    srchf = {n: v["search_fine"] for n, v in r4.items()}
    same_count = all(len(srch[n]["roots"]) == len(srchf[n]["roots"]) for n in srch)
    ext = [e for s_ in list(srch.values()) + list(srchf.values()) for e in s_["extrema"]]
    below = {n: v["search_below"] for n, v in r4.items()}
    S["v4"]["search"] = dict(
        n=len(srch), n_grid=srch[next(iter(srch))]["n_grid"], n_grid_fine=srchf[next(iter(srchf))]["n_grid"],
        n_table=max(s_["n_table"] for s_ in srch.values()), n_table_fine=max(s_["n_table"] for s_ in srchf.values()),
        lo=srch[next(iter(srch))]["interval"][0], spacing_max=max(s_["spacing"] for s_ in srch.values()),
        spacing_fine_max=max(s_["spacing"] for s_ in srchf.values()),
        same_count=int(same_count),
        roots_rel_diff_max=max(abs(a / b - 1) for n in srch for a, b in zip(srch[n]["roots"], srchf[n]["roots"])),
        n_roots_total=sum(len(s_["roots"]) for s_ in srch.values()),
        hidden_pairs=sum(s_["n_hidden_pairs"] for s_ in list(srch.values()) + list(srchf.values())),
        n_extrema=len(ext), min_abs_F_extrema=min([abs(e["F_refined"]) for e in ext] or [float("nan")]),
        gap_sign_changes=sum(s_["gap_lo_sign_changes"] + s_["gap_hi_sign_changes"] for s_ in list(srch.values()) + list(srchf.values())),
        F_at_rho_l_dev_max=max(abs(s_["F_at_rho_l"] - s_["Hfus_over_RT"]) for s_ in srch.values()),
        F_lo_min=min(s_["F_lo"] for s_ in srch.values()),
        end_positive=sorted(low(n) for n, s_ in srch.items() if s_["F_end"] > 0),
        fluorine=dict(table_end_ratio=srch["Fluorine"]["rho_end_ratio"], F_end=srch["Fluorine"]["F_end"],
                      F_min=min([e["F_refined"] for e in srch["Fluorine"]["extrema"]] + [srch["Fluorine"]["F_end"], srch["Fluorine"]["F_lo"]]))
        if "Fluorine" in srch else {},
        below=dict(n=len(below), n_with_root=sum(1 for b in below.values() if b["roots"]),
                   rho_min_ratio_min=min(b["rho_min_ratio"] for b in below.values()), rho_min_ratio_max=max(b["rho_min_ratio"] for b in below.values()),
                   F_min_min=min(b["F_min"] for b in below.values() if b["F_min"] is not None),
                   n_spinodal=sum(1 for b in below.values() if "spinodal" in b["end_reason"]),
                   n_applicability=sum(1 for b in below.values() if "not positive" in b["end_reason"]),
                   n_no_temperature=sum(1 for b in below.values() if "not found" in b["end_reason"]),
                   per_substance={n: dict(rho_min_ratio=b["rho_min_ratio"], reason=b["end_reason"], F_min=b["F_min"]) for n, b in below.items()}),
        per_substance={n: dict(interval=srch[n]["interval"], spacing=srch[n]["spacing"], spacing_fine=srchf[n]["spacing"],
                               rho_end_ratio=srch[n]["rho_end_ratio"], F_end=srch[n]["F_end"], roots=srch[n]["roots"],
                               n_roots=len(srch[n]["roots"]), n_roots_fine=len(srchf[n]["roots"]),
                               n_extrema=len(srch[n]["extrema"]) + len(srchf[n]["extrema"]),
                               min_abs_F_extrema=min([abs(e["F_refined"]) for e in srch[n]["extrema"] + srchf[n]["extrema"]] or [float("nan")]))
                       for n in srch})
    # ---- the predicted branches for f/2, f and 2f ----------------------------------------------------------------
    br4, folds = {}, {}
    for n, v in r4.items():
        for lab, b in v.get("branches", {}).items():
            e_, ef_ = b["end"], b.get("end_fine")
            br4[n + "_" + lab] = dict(name=low(n), change=lab, f=b["f"], KT_anchor_GPa=b["KT_anchor"] / 1e9, stable_to_cap=b.get("stable_to_cap"),
                                      reached_cap=b.get("reached_cap"), KT_min_to_cap_GPa=(b["KT_min_to_cap"] or float("nan")) / 1e9 if b.get("KT_min_to_cap") is not None else float("nan"),
                                      first_unstable_T=b.get("first_unstable_T"), reason=e_["reason"], label=e_["label"],
                                      end_above_Tt_K=e_["T_end"] - v["Tt"], end_p_MPa=e_["p_end"] / 1e6,
                                      fine_reason=ef_["reason"] if ef_ else None, fine_dT_K=(ef_["T_end"] - e_["T_end"]) if ef_ else None)
            fo = b.get("fold")
            if fo and fo.get("status") == "fold located":
                app = fo["approach"]
                pairs = [a_ for a_ in app if len(a_["states"]) == 2]
                folds[n + "_" + lab] = dict(name=low(n), change=lab, T_fold_above_Tt_K=fo["T_fold"] - v["Tt"], p_fold_MPa=fo["p_fold"] / 1e6,
                                            rho_s_fold_ratio=fo["rho_s_fold_ratio"], n_states_above=fo["n_states_above"],
                                            n_pairs=len(pairs), opposite_signs=int(all(s_["states"][0]["KT_crystal"] * s_["states"][1]["KT_crystal"] < 0 for s_ in pairs)),
                                            KT_closest_MPa=max(abs(s_["KT_crystal"]) for s_ in app[-1]["states"]) / 1e6 if app[-1]["states"] else float("nan"),
                                            det_rel_diff_max=max(abs(s_["det_J"] / s_["det_J_analytic"] - 1) for a_ in app for s_ in a_["states"]))
    prim = {k: v for k, v in br4.items() if v["change"] == "primary"}
    dbl = {k: v for k, v in br4.items() if v["change"] == "double"}
    half = {k: v for k, v in br4.items() if v["change"] == "half"}
    fine_cmp = [v for v in br4.values() if v["fine_reason"] is not None]
    S["v4"]["branches"] = dict(
        per_case=br4, folds=folds, n_folds=len(folds), folds_all_opposite=int(all(f_["opposite_signs"] for f_ in folds.values())),
        folds_none_above=int(all(f_["n_states_above"] == 0 for f_ in folds.values())),
        folds_det_rel_diff_max=max([f_["det_rel_diff_max"] for f_ in folds.values()] or [float("nan")]),
        folds_KT_closest_max_MPa=max([f_["KT_closest_MPa"] for f_ in folds.values()] or [float("nan")]),
        n_primary=len(prim), primary_stable_to_cap=sum(1 for v in prim.values() if v["stable_to_cap"]),
        primary_reasons={r_: sorted(v["name"] for v in prim.values() if v["reason"] == r_) for r_ in sorted({v["reason"] for v in prim.values()})},
        half_stable_to_cap=sum(1 for v in half.values() if v["stable_to_cap"]), n_half=len(half),
        double_stable_to_cap=sum(1 for v in dbl.values() if v["stable_to_cap"]), n_double=len(dbl),
        double_unstable_anchor=sorted(v["name"] for v in dbl.values() if v["KT_anchor_GPa"] <= 0),
        double_fold=sorted(v["name"] for v in dbl.values() if v["reason"] == "branch merges with another root" and not v["stable_to_cap"]),
        double_fold_above_Tt_max_K=max([v["end_above_Tt_K"] for v in dbl.values() if v["reason"] == "branch merges with another root" and not v["stable_to_cap"]] or [float("nan")]),
        double_fold_beyond_cap=sorted(v["name"] for v in dbl.values() if v["reason"] == "branch merges with another root" and v["stable_to_cap"]),
        double_unstable_continues=sorted(v["name"] for v in dbl.values() if v["KT_anchor_GPa"] <= 0 and v["reason"] == "continues"),
        n_fine=len(fine_cmp), fine_same_reason=int(all(v["fine_reason"] == v["reason"] for v in fine_cmp)),
        fine_dT_max_K=max(abs(v["fine_dT_K"]) for v in fine_cmp if v["reason"] != "continues"),
        table_end_primary=sorted(v["name"] for v in prim.values() if v["reason"] == "end of the tabulated adiabat"))
    # ---- the effect of f on the curves, counted only where the changed crystal is stable throughout the compared range
    fs4 = {}
    for side in ("half", "double"):
        vals = {}
        for r in cur:
            b = r4.get(r["name"], {}).get("branches", {}).get(side, {})
            if b.get("stable_to_cap") and ok(r["curve_fsens_rise_" + side]):
                vals[r["name"]] = abs(r["curve_fsens_rise_" + side])
        excl = sorted(low(r["name"]) for r in cur if not r4.get(r["name"], {}).get("branches", {}).get(side, {}).get("stable_to_cap"))
        fs4[side] = dict(n=len(vals), median_pct=100 * median(list(vals.values())) if vals else float("nan"),
                         max_pct=100 * max(vals.values()) if vals else float("nan"), max_name=low(max(vals, key=vals.get)) if vals else "",
                         excluded=excl, n_excluded=len(excl),
                         v3_n=S["curves"]["all"].get(f"fsens_{side}_n"), v3_median_pct=S["curves"]["all"].get(f"fsens_{side}_median_pct"))
    S["v4"]["fsens"] = fs4
    # ---- the liquid states the crystal uses along each compared curve (reference adiabat) ------------------------------
    reach = {n: v["reference_path"] for n, v in r4.items() if "reference_path" in v}
    S["v4"]["reach"] = dict(
        n=len(reach), per_substance={n: dict(p_ref_max_MPa=rp["p_ref_max"] / 1e6, T_ref_max=rp["T_ref_max"], p_ref_max_over_pmax=rp["p_ref_max_over_pmax"],
                                             T_ref_max_over_Tmax=rp["T_ref_max_over_Tmax"], p_cap_over_pmax=rp["liquid_p_max_over_pmax"],
                                             pmax_MPa=r4[n]["eos_pmax"] / 1e6, Tmax=r4[n]["eos_Tmax"]) for n, rp in reach.items()},
        n_p_ref_above_pmax=sum(1 for rp in reach.values() if rp["p_ref_max_over_pmax"] > 1),
        p_ref_over_pmax_max=max(rp["p_ref_max_over_pmax"] for rp in reach.values()),
        p_ref_over_pmax_max_name=low(max(reach, key=lambda n: reach[n]["p_ref_max_over_pmax"])),
        T_ref_over_Tmax_max=max(rp["T_ref_max_over_Tmax"] for rp in reach.values()),
        T_ref_over_Tmax_max_name=low(max(reach, key=lambda n: reach[n]["T_ref_max_over_Tmax"])))

    # ---- the curve comparison restricted to supported paths ---------------------------------------------------------
    # A point of a compared curve at melting pressure P is "supported" by a pair of limits (p_lim, T_lim) when the liquid
    # at P and every reference state the crystal has used up to P (p_ref, T_ref along the curve) lie within them.  Two
    # pairs of limits: CoolProp's software limits of each equation of state, and the extent of the p-rho-T data in its
    # original publication (data/eos_coverage.csv, where available).  At each common pressure the closure, the adiabat
    # rule and the scaled adiabat are compared on the same (paired) supported substances.
    def supported_P(rp, p_lim, T_lim):
        pressures = rp["P_melt"]
        columns = (pressures, rp["p_ref"], rp["T_melt"], rp["T_ref"])
        if any(len(col) != len(pressures) for col in columns):
            raise ValueError("EOS reference path columns have different lengths")
        states = tuple(zip(*columns))
        limits = (p_lim, p_lim, T_lim, T_lim)
        if any(value > limit for value, limit in zip(states[0], limits)):
            return 0.0
        for i, (prev, curr) in enumerate(zip(states, states[1:])):
            crossings = [(limit - a) / (b - a)
                         for a, b, limit in zip(prev, curr, limits) if b > limit]
            if crossings:
                return pressures[i] + min(crossings) * (pressures[i + 1] - pressures[i])
        return pressures[-1]

    COVER = {}
    if os.path.exists("data/eos_coverage.csv"):
        for row_ in csv.DictReader(open("data/eos_coverage.csv", encoding="utf-8")):
            if fnum(row_.get("data_pmax_MPa")) > 0:
                COVER[row_["name"]] = dict(p=fnum(row_["data_pmax_MPa"]) * 1e6, T=fnum(row_["data_Tmax_K"]) if ok(fnum(row_.get("data_Tmax_K"))) else float("inf"))
    limits = {"coolprop": {n: dict(p=r4[n]["eos_pmax"], T=r4[n]["eos_Tmax"]) for n in reach}}
    if COVER:
        limits["data"] = {n: COVER[n] for n in reach if n in COVER}
    sup = {}
    for lim_name, lim in limits.items():
        Psup = {n: supported_P(reach[n], lim[n]["p"], lim[n]["T"]) for n in lim}
        rows_ = {}
        for Pk, d_ in S.get("common_pressures", {}).items():
            P_ = d_["P_MPa"] * 1e6
            keep = [n for n, values in d_["per_substance"].items()
                    if n in Psup and P_ <= Psup[n] * (1 + 1e-9)
                    and all(ok(values[m]) for m in ("closure", "adiabat", "scaled"))]
            e_ = {m: [abs(d_["per_substance"][n][m]) for n in keep if ok(d_["per_substance"][n][m])] for m in ("closure", "adiabat", "scaled")}
            rows_[Pk] = dict(P_MPa=d_["P_MPa"], n_all=d_["n"], n=len(keep), substances=sorted(low(n) for n in keep),
                             **{m + "_median_abs_pct": median(v) if v else float("nan") for m, v in e_.items()},
                             closure_better_than_adiabat=sum(1 for n in keep if abs(d_["per_substance"][n]["closure"]) < abs(d_["per_substance"][n]["adiabat"])),
                             closure_better_than_scaled=sum(1 for n in keep if abs(d_["per_substance"][n]["closure"]) < abs(d_["per_substance"][n]["scaled"])))
        sup[lim_name] = dict(P_supported_MPa={n: v / 1e6 for n, v in Psup.items()}, n_substances=len(Psup),
                             n_unsupported_at_anchor=sum(1 for v in Psup.values() if v <= 0),
                             unsupported_at_anchor=sorted(low(n) for n, v in Psup.items() if v <= 0), by_pressure=rows_)
        used = [v_ for v_ in rows_.values() if v_["n_all"] >= 3 and v_["n"] >= 3]
        if used:
            sup[lim_name]["summary"] = dict(
                P_min_MPa=min(v_["P_MPa"] for v_ in used), P_max_MPa=max(v_["P_MPa"] for v_ in used),
                n_min=min(v_["n"] for v_ in used), n_max=max(v_["n"] for v_ in used),
                closure_min=min(v_["closure_median_abs_pct"] for v_ in used), closure_max=max(v_["closure_median_abs_pct"] for v_ in used),
                adiabat_min=min(v_["adiabat_median_abs_pct"] for v_ in used), adiabat_max=max(v_["adiabat_median_abs_pct"] for v_ in used),
                scaled_min=min(v_["scaled_median_abs_pct"] for v_ in used), scaled_max=max(v_["scaled_median_abs_pct"] for v_ in used),
                closure_beats_adiabat_all=int(all(v_["closure_median_abs_pct"] < v_["adiabat_median_abs_pct"] for v_ in used)),
                better_than_adiabat_min_pct=100 * min(v_["closure_better_than_adiabat"] / v_["n"] for v_ in used),
                better_than_scaled_max_pct=100 * max(v_["closure_better_than_scaled"] / v_["n"] for v_ in used),
                n_pressures=len(used))
    S["v4"]["supported"] = sup

# ---- grouping of the slope determinations by the experiment behind them and by fluid family (Version 4) ------------------
# The 19 measured slopes are not 19 independent experiments: one laboratory's measurements underlie six of the class-B
# correlations, and several class-A correlations rest on measurements from one cryogenic laboratory.  The experiment of each
# slope is recorded in data/melting_sources.csv (column experiment).  A cluster bootstrap resamples experiments (or families)
# instead of substances.
EXPER = {n: (m.get("experiment") or n) for n, m in MSRC.items()}


def cluster_describe(groups, nboot=NBOOT, seed=SEED):
    names = [r["name"] for r in solved]
    logs = {r["name"]: math.log(r["slope_pred"] / r["slope_exp"]) for r in solved}
    cl = {}
    for n in names:
        cl.setdefault(groups.get(n, n), []).append(n)
    keys = sorted(cl)
    rng = random.Random(seed + 7 * len(keys))
    g, r_ = [], []
    for _ in range(nboot):
        s_ = [logs[n] for _k in range(len(keys)) for n in cl[keys[int(rng.random() * len(keys))]]]
        g.append(gm(s_))
        r_.append(rms(s_))
    sizes = sorted((len(v) for v in cl.values()), reverse=True)
    return dict(n_clusters=len(keys), largest=sizes[0], sizes=sizes, gm=gm(list(logs.values())), rms_log=rms(list(logs.values())),
                gm_ci=ci(g), rms_log_ci=ci(r_), clusters={k: sorted(low(n) for n in v) for k, v in cl.items()},
                cluster_gm={k: gm([logs[n] for n in v]) for k, v in cl.items()})


S["v4"]["clusters"] = dict(experiment=cluster_describe(EXPER), family=cluster_describe(FAMILY),
                           substance=dict(gm_ci=S["slope"]["all"]["closure"]["gm_ci"], rms_log_ci=S["slope"]["all"]["closure"]["rms_log_ci"]))

# ---- Table 10 under eligibility rules fixed before the summaries (Version 4), from analysis/volume_evidence.py ------------
if os.path.exists("results/volume_evidence.json"):
    v4v = json.load(open("results/volume_evidence.json")).get("v4")
    if v4v:
        tr_ = v4v["transport"]
        dvd = {x["id"]: x for x in v4v["dV_direct"]}
        v4v.update(
            n_failed=len([x for x in json.load(open("results/volume_evidence.json"))["rows"] if not x["eligible"]]),
            failed_counts={k: len(v) for k, v in v4v["failed"].items()},
            dV_eligible=[x for x in v4v["dV_direct"] if x["eligible"]],
            n_transport=len(tr_), transport_lower_bounds=sum(t["u_total_is_lower_bound"] for t in tr_.values()),
            amplification_min=min(t["amplification"] for t in tr_.values()), amplification_max=max(t["amplification"] for t in tr_.values()),
            amplification_max_name=low(max(tr_, key=lambda n: tr_[n]["amplification"])),
            u_dV_rel_min_pct=100 * min(t["u_dV_rel"] for t in tr_.values()), u_dV_rel_max_pct=100 * max(t["u_dV_rel"] for t in tr_.values()),
            u_dV_rel_max_name=low(max(tr_, key=lambda n: tr_[n]["u_dV_rel"])),
            n_closure_within_u=sum(t["closure_within_u"] for t in tr_.values()),
            n_correlation_within_u=sum(t["correlation_within_u"] for t in tr_.values()),
            closure_within_u=sorted(low(n) for n, t in tr_.items() if t["closure_within_u"]),
            correlation_within_u=sorted(low(n) for n, t in tr_.items() if t["correlation_within_u"]),
            o2=dict(dV=dvd["O2-R78"]["value"], dV_closure=dvd["O2-R78"]["closure"], dV_dev_pct=dvd["O2-R78"]["closure_dev_pct"],
                    Vs_dev_pct=tr_["Oxygen"]["closure_vs_measured_pct"], amplification=tr_["Oxygen"]["amplification"]) if "O2-R78" in dvd and "Oxygen" in tr_ else {},
            n2=dict(dV_dev_pct=dvd["N2-GM57"]["closure_dev_pct"]) if "N2-GM57" in dvd else {},
            co2_excluded_dV_dev_pct=dvd["CO2-C60"]["closure_dev_pct"] if "CO2-C60" in dvd else float("nan"),
            expansion_error_median_pct=100 * v4v["expansion_error_median"])
        for k_ in ("direct", "off_anchor", "all_states", "nearest"):
            v4v[k_]["min_abs_pct"], v4v[k_]["max_abs_pct"] = abs(v4v[k_]["min_pct"]), abs(v4v[k_]["max_pct"])
        rows_ve = {x["id"]: x for x in json.load(open("results/volume_evidence.json"))["rows"]}
        toa = [rows_ve[i]["T"] / rows_ve[i]["Tt"] for i in v4v["off_anchor"]["ids"]]
        v4v["off_anchor_T_min_over_Tt"], v4v["off_anchor_T_max_over_Tt"] = min(toa), max(toa)
        S["v4"]["volume"] = v4v


# the slope as dT/dP, for the plain-language summary (the rise of the melting temperature per unit pressure)
_dTdP = sorted(abs(r["slope_exp"] / r["slope_pred"] - 1) for r in solved)
S["v4"]["plain"] = dict(n=len(_dTdP), median_abs_pct_dTdP=100 * median(_dTdP),
                        c3c5_high_in_dTdP=sorted(low(r["name"]) for r in solved if r["name"] in ("n-Propane", "Propylene", "n-Butane", "Isopentane", "n-Pentane")
                                                 and r["slope_pred"] < r["slope_exp"]))

# comparisons with primary measurements (analysis/literature_checks.py): isobutane at 120 K, methanol against Sun et al.
if os.path.exists("results/literature_checks.json"):
    _lc = json.load(open("results/literature_checks.json"))
    S["v4"]["isobutane120"] = {k: v for k, v in _lc["isobutane"].items() if k != "states"}
    S["v4"]["isobutane120"]["betaV"] = {k: v for k, v in _lc["isobutane"]["betaV"].items() if k != "points"}
    S["v4"]["methanol_sun"] = {k: v for k, v in _lc["methanol"].items() if k != "rows"}


# ==== Version 5: certXiv's review of the paper's v3 (manuscript Version 4) =====================================================
# Nothing below changes a benchmark: the 19 initial slopes and the 18 curves are those of Version 4.  It adds (1) one rule,
# shared with the tables and the replay, for reporting a change of the predicted curve when f is halved or doubled;
# (2) the volume records counted from one inventory, failures included, and the uncertainty of Eq. (1) with each
# component in its own column; (3) paired differences between the closure and the two adiabat controls, overall, by the
# experiment behind each measured slope and by family; (4) for each compared curve, the reference pressure at its end
# against the software cap, the published range and the documented data; (5) the calculations of analysis/revision5.py.
import report_rules  # noqa: E402  (analysis/report_rules.py, standard library)

S["v5"] = {}
_BC5 = S["v4"].get("branches", {}).get("per_case", {})
_PSC = S["curves"]["all"]["per_substance"]
fch5 = {}
for r in cur:
    n_ = r["name"]
    for side in ("half", "double"):
        case = _BC5.get(n_ + "_" + side)
        rep = report_rules.f_change_reportable(case)
        val = _PSC.get(n_, {}).get("fsens_rise_" + side, float("nan"))
        if rep and not ok(val):
            raise SystemExit("%s, %s f: reportable but no value" % (n_, side))
        fch5.setdefault(n_, {})[side] = dict(reportable=int(rep), label=report_rules.f_change_label(case), value_pct=val if rep else None)
S["v5"]["f_change"] = dict(
    per_substance=fch5,
    **{side + "_n_reported": sum(v[side]["reportable"] for v in fch5.values()) for side in ("half", "double")},
    double_not_reported=sorted(low(n_) for n_, v in fch5.items() if not v["double"]["reportable"]),
    double_unstable_at_anchor=sorted(low(n_) for n_, v in fch5.items() if (_BC5.get(n_ + "_double") or {}).get("KT_anchor_GPa", 1) <= 0),
    double_fold=sorted(low(n_) for n_, v in fch5.items() if not v["double"]["reportable"] and (_BC5.get(n_ + "_double") or {}).get("KT_anchor_GPa", -1) > 0),
    printed_in_v4_but_unstable=sorted(low(n_) for n_, v in fch5.items() if not v["double"]["reportable"] and ok(_PSC.get(n_, {}).get("fsens_rise_double", float("nan")))))
if S["v5"]["f_change"]["double_n_reported"] != S["v4"]["fsens"]["double"]["n"] or S["v5"]["f_change"]["half_n_reported"] != S["v4"]["fsens"]["half"]["n"]:
    raise SystemExit("the reporting rule and the f-sensitivity statistics count different cases")

# ---- (2) the volume records ------------------------------------------------------------------------------------------------
U_VL = 0.002                # liquid volume at T_t from the equation of state: an assumed 0.2 % (Table 7 assumes no value for it)
if os.path.exists("results/volume_evidence.json"):
    _ve5 = json.load(open("results/volume_evidence.json"))
    v5v = _ve5.get("v5")
    if v5v:
        comp5 = {}
        for n_, t in v5v["transport"].items():
            r = by[n_]
            cls = r["melt_class"]
            V_tp, v_l = t["V_tp_model"], t["V_liquid"]
            dV = v_l - V_tp
            u_m = t["u_measurement"]
            u_t = t["u_transport"]
            u_vl = U_VL * v_l
            u_dV = math.sqrt((u_m or 0.0) ** 2 + u_t ** 2 + u_vl ** 2)
            u_s = U_MEAS.get(cls, float("nan"))
            u_R = math.sqrt(U_H ** 2 + (u_dV / dV) ** 2 + u_s ** 2)
            R_ = t["slope_ratio_eq1_model"]
            conditional = []
            if u_m is None:
                conditional.append("measurement uncertainty not recorded")
            if t["transport_basis"].startswith("assumed"):
                conditional.append("transport error assumed")
            res_ = t["residual_at_state_pct"]
            comp5[n_] = dict(
                id=t["id"], T=t["T"], T_over_Tt=t["T"] / r["Tt"], value=t["value"], V_tp=V_tp, V_tp_own=t["V_tp_own"], q=t["q"],
                pair_source=t["pair_source"], pair_T=t["pair_T"], same_source=t["same_source"],
                transport_basis=t["transport_basis"], correction=t["correction"], dV=dV, amplification=V_tp / dV,
                u_measurement=u_m, u_transport=u_t, u_transport_v4=t["u_transport_v4"], u_liquid=u_vl, u_dV=u_dV, u_dV_rel=u_dV / dV,
                u_H_rel=U_H, u_slope_rel=u_s, melt_class=cls, u_R_rel=u_R, conditional=int(bool(conditional)), conditional_on=conditional,
                ratio_eq1=R_, ratio_eq1_own=t["slope_ratio_eq1_own"], ratio_eq1_within_2u=int(abs(math.log(R_)) <= 2 * u_R),
                ratio_closure=t["slope_ratio_closure"],
                residual_at_state_pct=res_,
                residual_u_rel_pct=100 * u_m / t["value"] if u_m is not None else None,
                residual_within_2u=int(abs(res_) <= 200 * u_m / t["value"]) if u_m is not None else None)
        n_w = [c for c in comp5.values() if c["residual_within_2u"] is not None]
        inv5 = v5v["inventory"]
        S["v5"]["volume"] = dict(
            inventory={k: v for k, v in inv5.items() if k != "ids"},
            direct=v5v["direct"], off_anchor=v5v["off_anchor"], all_states=v5v["all_states"], nearest=v5v["nearest"],
            transport=comp5, transport_factor=v5v["transport_factor"], transport_factor_median=v5v["transport_factor_median"],
            transport_factor_median_pct=100 * v5v["transport_factor_median"], expansion_ratio=v5v["expansion_ratio"],
            expansion_error_v4=S.get("v4", {}).get("volume", {}).get("expansion_error", {}),
            u_liquid_rel_pct=100 * U_VL, u_H_rel_pct=100 * U_H,
            n_transport=len(comp5), n_conditional=sum(c["conditional"] for c in comp5.values()),
            n_own_pair=sum(1 for c in comp5.values() if c["q"] is not None),
            own_pair=sorted(low(n_) for n_, c in comp5.items() if c["q"] is not None),
            n_ratio_eq1_within_2u=sum(c["ratio_eq1_within_2u"] for c in comp5.values()),
            ratio_eq1_within_2u=sorted(low(n_) for n_, c in comp5.items() if c["ratio_eq1_within_2u"]),
            n_residual_u_recorded=len(n_w), n_residual_within_2u=sum(c["residual_within_2u"] for c in n_w),
            n_residual_outside_2u=len(n_w) - sum(c["residual_within_2u"] for c in n_w),
            residual_within_2u=sorted(low(c_n) for c_n, c in comp5.items() if c["residual_within_2u"]),
            direct_names=sorted(low(_ve5_row["name"]) for _ve5_row in _ve5["rows"] if _ve5_row["id"] in inv5["by_comparison"].get("direct, near the triple point", [])),
            failed_ids=[x["id"] for x in inv5["failed_predictions"]])
        for k_ in ("direct", "off_anchor", "all_states", "nearest"):
            d_ = S["v5"]["volume"][k_]
            d_["min_abs_pct"], d_["max_abs_pct"] = abs(d_["min_pct"]), abs(d_["max_pct"])

# ---- (3) paired differences: the closure against the unscaled and the slope-matched adiabat ------------------------------------
# Slopes: d = |ln(closure/measured)| - |ln(adiabat/measured)| for each of the 19 substances (negative: the closure is closer).
# Curves: d = |error of the closure| - |error of the control| in the temperature rise at the top of the compared range, in
# percentage points, against the unscaled adiabat and against the adiabat with the closure's initial slope (18 curves).
# The slope-matched adiabat has the closure's initial slope by construction, so the slopes have only the first control.
def paired(dvals):
    v_ = list(dvals.values())
    return dict(n=len(v_), n_closure_better=sum(1 for x in v_ if x < 0), n_tied=sum(1 for x in v_ if x == 0),
                median=median(v_) if v_ else float("nan"), mean=sum(v_) / len(v_) if v_ else float("nan"))


def paired_groups(dvals, groups):
    out_ = {}
    for n_, x in dvals.items():
        out_.setdefault(groups.get(n_, n_), {})[n_] = x
    res = {k: dict(paired(v), substances=sorted(low(n_) for n_ in v)) for k, v in out_.items()}
    return dict(groups=res, n_groups=len(res), n_groups_closure_better=sum(1 for g in res.values() if g["median"] < 0),
                n_groups_closure_worse=sum(1 for g in res.values() if g["median"] > 0))


def cluster_ci_median(dvals, groups, nboot=NBOOT, seed=SEED):
    cl = {}
    for n_ in dvals:
        cl.setdefault(groups.get(n_, n_), []).append(n_)
    keys = sorted(cl)
    rng = random.Random(seed + 11 * len(keys) + len(dvals))
    meds = []
    for _ in range(nboot):
        s_ = [dvals[n_] for _k in range(len(keys)) for n_ in cl[keys[int(rng.random() * len(keys))]]]
        meds.append(median(s_))
    return ci(meds)


_d_slope = {r["name"]: 100 * (abs(math.log(r["slope_pred"] / r["slope_exp"])) - abs(math.log(r["slope_L0"] / r["slope_exp"]))) for r in solved}
_d_curve_ad = {n_: abs(v["closure_cap"]) - abs(v["adiabat_cap"]) for n_, v in _PSC.items() if ok(v["closure_cap"]) and ok(v["adiabat_cap"])}
_d_curve_sc = {n_: abs(v["closure_cap"]) - abs(v["scaled_cap"]) for n_, v in _PSC.items() if ok(v["closure_cap"]) and ok(v["scaled_cap"])}
S["v5"]["paired"] = {}
for key_, dv_ in (("slope_vs_adiabat", _d_slope), ("curve_vs_adiabat", _d_curve_ad), ("curve_vs_scaled", _d_curve_sc)):
    p_ = paired(dv_)
    p_.update(per_substance=dv_, median_ci_substance=cluster_ci_median(dv_, {}), median_ci_experiment=cluster_ci_median(dv_, EXPER),
              median_ci_family=cluster_ci_median(dv_, FAMILY), by_experiment=paired_groups(dv_, EXPER), by_family=paired_groups(dv_, FAMILY),
              closure_worse=sorted(low(n_) for n_, x in dv_.items() if x > 0))
    S["v5"]["paired"][key_] = p_
for key_, p_ in S["v5"]["paired"].items():
    # the reduction of the error by the closure, as a positive number: in |ln(s_p/s_m)| for the slopes, in percentage points
    # of the endpoint rise error for the curves
    sc_ = 100.0 if key_ == "slope_vs_adiabat" else 1.0
    p_["median_reduction"] = -p_["median"] / sc_
    for k_ in ("substance", "experiment", "family"):
        lo_, hi_ = p_["median_ci_" + k_]
        p_["median_reduction_ci_" + k_] = [-hi_ / sc_, -lo_ / sc_]
if (S["v5"]["paired"]["slope_vs_adiabat"]["n"], S["v5"]["paired"]["curve_vs_adiabat"]["n"]) != (19, 18):
    raise SystemExit("the frozen benchmarks are 19 slopes and 18 curves")

# ---- (4) for each compared curve: the reference states at its end, the software cap, the published range, the data -------------
_COV5 = {}
if os.path.exists("data/eos_coverage.csv"):
    _COV5 = {row_["name"]: row_ for row_ in csv.DictReader(open("data/eos_coverage.csv", encoding="utf-8"))}
_RC5 = S["v4"].get("reach", {}).get("per_substance", {})
_SU5 = S["v4"].get("supported", {})
cov5 = {}
for r in cur:
    n_ = r["name"]
    if n_ not in _RC5:
        continue
    rc = _RC5[n_]
    cv_ = _COV5.get(n_, {})
    Pcap = r["curve_Pcap_exp"] / 1e6
    psup_c = _SU5.get("coolprop", {}).get("P_supported_MPa", {}).get(n_)
    psup_d = _SU5.get("data", {}).get("P_supported_MPa", {}).get(n_)
    compared_at = sorted(d_["P_MPa"] for d_ in S.get("common_pressures", {}).values() if n_ in d_["per_substance"])
    cov5[n_] = dict(P_end_MPa=Pcap, T_end=r["curve_Tcap"], p_ref_max_MPa=rc["p_ref_max_MPa"], pmax_MPa=rc["pmax_MPa"],
                    p_ref_over_pmax=rc["p_ref_max_over_pmax"],
                    stated_pmax_MPa=fnum(cv_.get("stated_pmax_MPa")), data_pmax_MPa=fnum(cv_.get("data_pmax_MPa")),
                    data_Tmax_K=fnum(cv_.get("data_Tmax_K")), coverage_established=int(ok(fnum(cv_.get("data_pmax_MPa")))),
                    P_supported_coolprop_MPa=psup_c, P_supported_data_MPa=psup_d,
                    end_supported_coolprop=int(psup_c is not None and Pcap <= psup_c * (1 + 1e-9)),
                    end_supported_data=int(psup_d is not None and Pcap <= psup_d * (1 + 1e-9)),
                    n_compared=len(compared_at),
                    n_supported_coolprop=sum(1 for P_ in compared_at if psup_c is not None and P_ <= psup_c * (1 + 1e-9)),
                    n_supported_data=sum(1 for P_ in compared_at if psup_d is not None and P_ <= psup_d * (1 + 1e-9)),
                    beyond_cap=int(rc["p_ref_max_over_pmax"] > 1))
S["v5"]["coverage"] = dict(
    per_substance=cov5, n=len(cov5), n_beyond_cap=sum(c["beyond_cap"] for c in cov5.values()),
    n_established=sum(c["coverage_established"] for c in cov5.values()),
    established=sorted(low(n_) for n_, c in cov5.items() if c["coverage_established"]),
    not_established=sorted(low(n_) for n_, c in cov5.items() if not c["coverage_established"]),
    n_end_supported_coolprop=sum(c["end_supported_coolprop"] for c in cov5.values()),
    n_end_supported_data=sum(c["end_supported_data"] for c in cov5.values()),
    end_supported_data=sorted(low(n_) for n_, c in cov5.items() if c["end_supported_data"]),
    end_supported_coolprop=sorted(low(n_) for n_, c in cov5.items() if c["end_supported_coolprop"]),
    n_comparisons=sum(c["n_compared"] for c in cov5.values()),
    n_comparisons_supported_coolprop=sum(c["n_supported_coolprop"] for c in cov5.values()),
    n_comparisons_supported_data=sum(c["n_supported_data"] for c in cov5.values()),
    n_butane=dict(stated_pmax_MPa=fnum(_COV5.get("n-Butane", {}).get("stated_pmax_MPa")), pmax_MPa=by["n-Butane"]["eos_pmax"] / 1e6))
_SL5 = [r for r in solved if ok(r["p_ref"])]
S["v5"]["coverage"]["slopes_beyond_cap"] = sum(1 for r in _SL5 if r["p_ref"] > r["eos_pmax"])
S["v5"]["coverage"]["n_slopes"] = len(_SL5)

# ---- (5) analysis/revision5.py, and the methanol slope uncertainty ------------------------------------------------------------
if os.path.exists("results/revision5.json"):
    _r5 = json.load(open("results/revision5.json"))
    S["v5"]["isobutane"] = {("dT%g" % row_["dT"]).replace(".", "p"): row_ for row_ in _r5["isobutane_near_tp"]["rows"]}
    S["v5"]["isobutane_Tt"] = _r5["isobutane_near_tp"]["Tt"]
    S["v5"]["isobutane_295K"] = _r5["isobutane_295K"]
    S["v5"]["n_butane"] = _r5["n_butane"]
    for k_ in ("rise_err_closure", "rise_err_adiabat", "rise_err_scaled", "rise_err_tangent"):
        if k_ in _r5["n_butane"]["published_range"]:
            S["v5"]["n_butane"]["published_range"][k_ + "_pct"] = 100 * _r5["n_butane"]["published_range"][k_]
    S["v5"]["xenon"] = _r5["xenon"]
    S["v5"]["xenon"]["secant_dev_pct"] = 100 * (_r5["xenon"]["secant_ratio"] - 1)
    for k_ in ("co2", "propane_30K", "co2_ancsin"):
        if k_ in _r5:
            S["v5"][k_] = _r5[k_]
# ---- (6) the volume records added in Version 5, evaluated under the same rules and kept apart from the 41 of Version 4 -----------
if os.path.exists("results/volume_evidence.json"):
    _vej = json.load(open("results/volume_evidence.json"))
    if "extended" in _vej.get("v5", {}):
        _ext = dict(_vej["v5"]["extended"])
        _ext["rows"] = {x_["id"]: x_ for x_ in _vej.get("rows_v5", [])}
        for k_ in ("direct", "off_anchor", "all_states", "nearest"):
            _ext[k_]["min_abs_pct"], _ext[k_]["max_abs_pct"] = abs(_ext[k_]["min_pct"]), abs(_ext[k_]["max_pct"])
        _ext["added_eligible_names"] = sorted({low(_ext["rows"][i_]["name"]) for i_ in _ext["added_eligible"]})
        _ext["n_added_eligible"] = len(_ext["added_eligible"])
        for x_ in _ext["rows"].values():
            if x_.get("closure_dev_pct") is not None:
                x_["closure_dev_abs_pct"] = abs(x_["closure_dev_pct"])
            x_["T_over_Tt"] = x_["T"] / x_["Tt"]
        _ext["nearest_change_pp"] = _ext["nearest"]["median_abs_pct"] - S["v5"]["volume"]["nearest"]["median_abs_pct"]
        S["v5"]["volume_ext"] = _ext
_meth_dev = [abs(x) for x in MEAS_DEV["U"]]
S["v5"]["methanol_u"] = dict(curvature_pct=6.0, independent_rms_pct=100 * rms_(MEAS_DEV["U"]) if MEAS_DEV["U"] else float("nan"),
                             used_pct=100 * U_MEAS["U"], rule="the larger of the two")


# lists of names quoted in the text, as text ("a, b and c")
def andjoin(xs):
    xs = list(xs)
    return "" if not xs else xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]


def _add_text(o):
    if isinstance(o, dict):
        for k in list(o):
            v = o[k]
            if isinstance(v, list) and v and all(isinstance(x, str) for x in v):
                o[k + "_text"] = andjoin(v)
            else:
                _add_text(v)


_add_text(S["v4"])
_add_text(S["v5"])
if os.path.exists("anc/claims.json"):
    S["v4"]["claims_n"] = len(json.load(open("anc/claims.json", encoding="utf-8"))["claims"])

# per-substance values for the text
S["sub"] = {}
for r in test:
    dd = dict(gamma=r["gamma_l"], betaV=r["betaV"] / 1e6, slope_exp=r["slope_exp"] / 1e6, x_exp_pct=100 * r["x_exp"],
              dS_R=r["dS_R"], slope_over_betaV=r["slope_exp_over_betaV"], slope_exp_forward=r["slope_exp_forward"] / 1e6,
              slope_change_pct=100 * (r["slope_exp"] / r["slope_exp_forward"] - 1))
    if ok(r["slope_pred"]):
        dd.update(slope_pred=r["slope_pred"] / 1e6, ratio=r["slope_pred"] / r["slope_exp"], dev_pct=100 * abs(r["slope_pred"] / r["slope_exp"] - 1),
                  x_pred_pct=100 * r["x_pred"], slope_pred_crc=r["slope_pred_crc"] / 1e6, ratio_crc=r["slope_pred_crc"] / r["slope_exp"],
                  p_ref_over_pmax=r["p_ref"] / r["eos_pmax"], adiabat_ratio=r["slope_L0"] / r["slope_exp"])
    if ok(r["curve_shift_err_cap"]):
        dd.update(rise_pct=100 * r["curve_shift_err_cap"], adiabat_rise_pct=100 * r["adiabat_shift_err_cap"],
                  Tcap_ratio=r["curve_Tcap"] / r["Tt"], Pcap=r["curve_Pcap_exp"] / 1e6, Tcap=r["curve_Tcap"],
                  rise_half_pct=100 * r["curve_shift_err_half"])
    if ok(r.get("slope_indep", float("nan"))):
        dd.update(slope_indep=r["slope_indep"] / 1e6)
        if ok(r["slope_pred"]):
            dd.update(ratio_indep=r["slope_pred"] / r["slope_indep"], dev_indep_pct=100 * abs(r["slope_pred"] / r["slope_indep"] - 1))
    S["sub"][r["name"]] = dd

# ---- console summary -------------------------------------------------------------------------------------------
if __name__ == "__main__":
    json.dump(S, open("results/statistics.json", "w"), indent=1)
    c = S["counts"]
    print(f'selected {c["selected"]}; with melting correlation {c["with_melting_correlation"]}; rejected a priori {c["rejected_by_applicability"]}; '
          f'no solution {c["no_solution"]}; slope test n = {c["slope_test"]}')
    for sname in SETS:
        d = S["slope"][sname]["closure"]
        if d["n"] == 0:
            continue
        a = S["slope"][sname]["adiabat_rule"]
        extra = f'  CI gm [{d["gm_ci"][0]:.2f}, {d["gm_ci"][1]:.2f}] rms [{d["rms_log_ci"][0]:.2f}, {d["rms_log_ci"][1]:.2f}]' if "gm_ci" in d else ""
        print(f'  {sname:16s} n={d["n"]:2d} closure gm {d["gm"]:.3f} rms {d["rms_log"]:.3f} med|dev| {d["median_abs_pct"]:.1f}% within15 {d["within15"]}/{d["n"]}{extra}'
              f'   | adiabat n={a["n"]} gm {a["gm"]:.3f} rms {a["rms_log"]:.3f} within15 {a["within15"]}')
    for sname, d in S["curves"].items():
        print(f'  curves {sname:16s} n={d["n"]:2d} closure median {d["closure_median_abs_pct"]:.1f}% mean {d["closure_mean_abs_pct"]:.1f}%  adiabat median {d["adiabat_median_abs_pct"]:.1f}%')
    print("  null model:", S.get("null_constant_volume_change"))
    print("  model scatter:", S["budget"]["model_scatter_all"], S["budget"]["model_scatter_class_AB"])
    print("  v1:", S.get("v1"))
