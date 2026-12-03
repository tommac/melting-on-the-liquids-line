"""Summary statistics, confidence intervals and the uncertainty budget (version 2).

Reads   results/triple_point.csv, results/eos_alternatives.json, results/blind_aromatics.json,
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
# the consistency screen dP/dT > beta_V.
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
MEAS_DEV = {"A": [], "B": []}
for r in rows:
    vals = [v["slope"] for v in INDEP.get(r["name"], [])]
    r["slope_indep"] = math.exp(sum(math.log(v) for v in vals) / len(vals)) if vals else float("nan")
    if vals and ok(r["slope_exp"]) and r["melt_class_provenance"] in MEAS_DEV:
        MEAS_DEV[r["melt_class_provenance"]] += [math.log(v / r["slope_exp"]) for v in vals]
rms_ = lambda v: math.sqrt(sum(x * x for x in v) / len(v)) if v else float("nan")
U_MEAS["A"] = max(0.02, rms_(MEAS_DEV["A"]))
U_MEAS["B"] = rms_(MEAS_DEV["B"])
U_MEAS["C"] = U_MEAS["B"]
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
             Tcap_over_Tt_max=max(r["curve_Tcap"] / r["Tt"] for r in sel))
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
bud = {}
for r in solved:
    inside = r["p_ref"] <= r["eos_pmax"]
    k_out = 1.0 if inside else OUTSIDE
    # gamma = (beta_V - rho R)/(rho cv_res): the residual heat capacity is the difference between the liquid's
    # heat capacity and the ideal-gas one, so its relative uncertainty is that of cv times cv/cv_res.
    ug = k_out * math.hypot(U_BETA, U_CV * r["cv_over_cvres_ref"])
    uw = k_out * U_W
    parts = dict(dH=abs(r["S_H"]) * U_H, gamma=abs(r["S_gamma"]) * ug, W=abs(r["S_W"]) * uw)
    u_pred = math.sqrt(sum(v * v for v in parts.values()))
    u_meas = U_MEAS.get(r.get("melt_class"), float("nan"))
    bud[r["name"]] = dict(S_H=r["S_H"], S_gamma=r["S_gamma"], S_W=r["S_W"], eos_inside=bool(inside), u_gamma_input=ug,
                          cv_over_cvres=r["cv_over_cvres_ref"], u_dH=parts["dH"], u_gamma=parts["gamma"],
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

# per-substance values for the text
S["sub"] = {}
for r in test:
    dd = dict(gamma=r["gamma_l"], betaV=r["betaV"] / 1e6, slope_exp=r["slope_exp"] / 1e6, x_exp_pct=100 * r["x_exp"],
              dS_R=r["dS_R"], slope_over_betaV=r["slope_exp_over_betaV"])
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
