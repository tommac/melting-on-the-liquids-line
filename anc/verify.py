"""Replay of the paper's results with the Python standard library only (no numpy, no CoolProp, no network).

What it does
  A. Recomputes the central results from first principles with an independent implementation (anc/purefluid.py):
       - the liquid equations of state, evaluated from the published coefficients (data/eos_coefficients.json);
       - Eq. (7), the closure, for every substance of Table 1 and for the two out-of-sample aromatics;
       - the measured initial slopes from the published melting-pressure correlations;
       - the predicted melting temperature at the top of every measured range (Table 2), with the crystal of Eq. (11);
       - the out-of-sample points for benzene and toluene.
     and compares each number with the committed output of the main analysis (results/), which was produced with
     CoolProp, numpy and scipy by different code.
  B. Recomputes every summary statistic (results/statistics.json), including the bootstrap intervals, and every
     table (results/tables.md) from the per-substance results, and checks that the committed files are identical.
  C. Checks that every number injected into the manuscript (paper/numbers.json) follows from those statistics.

Exit status 0 if everything agrees, 1 otherwise.     python anc/verify.py
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "analysis"))

import purefluid  # noqa: E402

TOL_SLOPE = 1e-5          # relative; two implementations of the same equation
TOL_RISE = 2e-4           # absolute, in the rise error (a fraction): 0.02 percentage points
TOL_RISE_ADIABAT = 1e-3   # the main analysis interpolates the adiabat on a coarser grid
TOL_BLIND = 2e-3          # relative, pressure predicted at a given temperature (main analysis interpolates the curve)

failures = []
t_start = time.time()


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def check(label, ok, detail=""):
    if not ok:
        failures.append(label + (": " + detail if detail else ""))
    return ok


def close(a, b, rel=0.0, abs_=0.0):
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))


# ======================================================================================================
# A. independent recomputation
# ======================================================================================================
snap = json.load(open("data/eos_coefficients.json"))["fluids"]
res = {r["name"]: r for r in csv.DictReader(open("results/triple_point.csv"))}
inp = {r["name"]: r for r in csv.DictReader(open("data/fusion_inputs.csv"))}

print("A. Independent recomputation (pure Python) against the committed results of the main analysis")
print("   %-16s %10s %10s %9s %10s %9s   %s" % ("substance", "slope pred", "committed", "rel.dev", "slope meas", "rel.dev", "status"))
n_slope = n_meas = n_rise = 0
max_slope = max_meas = max_rise = max_rise_ad = 0.0
fluids, closures = {}, {}
for name, rec in snap.items():
    fl = purefluid.Fluid(name, rec)
    fluids[name] = fl
    Hf = fnum(inp[name]["Hfus"])
    clo = purefluid.closure(fl, Hf)
    closures[name] = clo
    r = res.get(name)
    if r is None:
        check(name, False, "not in results/triple_point.csv")
        continue
    committed = fnum(r["slope_pred"])
    mine = clo.get("slope", float("nan"))
    dev = abs(mine / committed - 1) if (math.isfinite(mine) and math.isfinite(committed)) else float("nan")
    same_status = math.isfinite(mine) == math.isfinite(committed)
    check(name + " closure status", same_status, "one implementation finds a solution and the other does not")
    if math.isfinite(dev):
        n_slope += 1
        max_slope = max(max_slope, dev)
        check(name + " predicted slope", dev <= TOL_SLOPE, "%.3e" % dev)
        check(name + " volume change", close(clo["x"], fnum(r["x_pred"]), rel=TOL_SLOPE))
    check(name + " gamma", close(clo["gamma_l"], fnum(r["gamma_l"]), rel=1e-9))
    check(name + " adiabat-rule slope", (not math.isfinite(clo["slope_adiabat"])) or close(clo["slope_adiabat"], fnum(r["slope_L0"]), rel=1e-9))
    check(name + " triple-point pressure", abs(clo["p_check"] - fl.pt) <= 1e-6 * max(abs(fl.pt), 1e5),
          "equation of state gives %.6g Pa at the tabulated liquid density, expected %.6g" % (clo["p_check"], fl.pt))
    mdev = float("nan")
    if fl.melting and math.isfinite(fnum(r["slope_exp"])):
        ms = fl.melt_slope()
        mdev = abs(ms / fnum(r["slope_exp"]) - 1)
        n_meas += 1
        max_meas = max(max_meas, mdev)
        check(name + " measured slope", mdev <= 1e-9, "%.3e" % mdev)
        check(name + " consistency screen", int(ms > clo["betaV"]) == int(fnum(r["screen_ok"])))
    print("   %-16s %10s %10s %9s %10s %9s   %s" % (
        name, "%.4f" % (mine / 1e6) if math.isfinite(mine) else "-", "%.4f" % (committed / 1e6) if math.isfinite(committed) else "-",
        "%.1e" % dev if math.isfinite(dev) else "-", "%.4f" % (fl.melt_slope() / 1e6) if fl.melting else "-",
        "%.1e" % mdev if math.isfinite(mdev) else "-", clo["status"]))

print("\n   melting curves: error of the predicted rise of the melting temperature at the top of the measured range")
print("   %-16s %9s %12s %12s %12s %12s" % ("substance", "P (MPa)", "closure (%)", "committed", "adiabat (%)", "committed"))
for name, r in res.items():
    if not math.isfinite(fnum(r["curve_shift_err_cap"])):
        continue
    fl, clo = fluids[name], closures[name]
    Tcap, Pcap = fnum(r["curve_Tcap"]), fnum(r["curve_Pcap_exp"])
    check(name + " cap pressure", close(fl.p_melt(Tcap), Pcap, rel=1e-9))
    try:
        cr = purefluid.Crystal(fl, clo, fnum(r["f"]))
        e = (purefluid.melting_temperature(fl, cr, clo, Pcap, Tcap) - fl.Tt) / (Tcap - fl.Tt) - 1
        ea = (purefluid.adiabat_temperature(fl, Pcap) - fl.Tt) / (Tcap - fl.Tt) - 1
    except ArithmeticError as ex:
        check(name + " melting curve", False, str(ex))
        continue
    n_rise += 1
    max_rise = max(max_rise, abs(e - fnum(r["curve_shift_err_cap"])))
    max_rise_ad = max(max_rise_ad, abs(ea - fnum(r["adiabat_shift_err_cap"])))
    check(name + " rise error", abs(e - fnum(r["curve_shift_err_cap"])) <= TOL_RISE, "%.2e" % abs(e - fnum(r["curve_shift_err_cap"])))
    check(name + " rise error (adiabat rule)", abs(ea - fnum(r["adiabat_shift_err_cap"])) <= TOL_RISE_ADIABAT)
    print("   %-16s %9.1f %12.3f %12.3f %12.3f %12.3f" % (name, Pcap / 1e6, 100 * e, 100 * fnum(r["curve_shift_err_cap"]),
                                                          100 * ea, 100 * fnum(r["adiabat_shift_err_cap"])))

print("\n   out-of-sample points (benzene, toluene): predicted melting temperature at the measured pressure")
blind = json.load(open("results/blind_aromatics.json"))
n_blind, max_blind = 0, 0.0
for name, c in blind.items():
    fl, clo = fluids[name], closures[name]
    cr = purefluid.Crystal(fl, clo, 6)
    for p in c["points"]:
        Tm = purefluid.melting_temperature(fl, cr, clo, p["P_meas"], p["T"])
        dev = abs(Tm / p["T_pred"] - 1)
        n_blind += 1
        max_blind = max(max_blind, dev)
        check("%s at %.0f K" % (name, p["T"]), dev <= TOL_BLIND, "%.2e" % dev)
        print("   %-8s measured %7.1f MPa at %6.2f K: predicted T %7.2f K (committed %7.2f K)" % (name, p["P_meas"] / 1e6, p["T"], Tm, p["T_pred"]))

# ======================================================================================================
# B. summary statistics and tables
# ======================================================================================================
print("\nB. Summary statistics and tables recomputed from results/triple_point.csv")
import summary_stats  # noqa: E402  (computes at import, writes nothing)
import make_tables    # noqa: E402

committed_S = json.load(open("results/statistics.json"))
recomputed_S = json.loads(json.dumps(summary_stats.S))          # same JSON round trip as the committed file
n_leaves = [0]


def compare(a, b, path=""):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                check("statistics " + path + "." + str(k), False, "present in only one of the two")
            else:
                compare(a[k], b[k], path + "." + str(k))
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            check("statistics " + path, False, "list length differs")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                compare(x, y, path + "[%d]" % i)
    else:
        n_leaves[0] += 1
        if isinstance(a, float) or isinstance(b, float):
            try:
                okv = close(float(a), float(b), rel=1e-9, abs_=1e-12)
            except (TypeError, ValueError):
                okv = False
        else:
            okv = a == b
        check("statistics " + path, okv, "%r != %r" % (a, b))


compare(recomputed_S, committed_S)
print("   %d values of results/statistics.json recomputed and compared (bootstrap: %d resamples, seed %d)" % (
    n_leaves[0], committed_S["meta"]["n_boot"], committed_S["meta"]["seed"]))
tables_ok = make_tables.TEXT == open("results/tables.md", encoding="utf-8").read()
check("results/tables.md", tables_ok, "regenerated tables differ from the committed file")
print("   results/tables.md regenerated: %s" % ("identical" if tables_ok else "DIFFERENT"))

# ======================================================================================================
# C. numbers in the manuscript
# ======================================================================================================
print("\nC. Numbers injected into the manuscript")
numbers_path = os.path.join("paper", "numbers.json")
if os.path.exists(numbers_path):
    numbers = json.load(open(numbers_path, encoding="utf-8"))

    def lookup(path):
        cur = recomputed_S
        for k in path.split("."):
            cur = cur[int(k)] if isinstance(cur, list) else cur[k]
        return cur

    def render(v, fmt):
        out = format(v, fmt) if fmt else str(v)
        if fmt.endswith("e"):
            mant, exp = out.split("e")
            return ((mant + "×") if mant != "1" else "") + "10^" + str(int(exp)).replace("-", "−") + "^"
        return out.replace("-", "−") if fmt else out

    bad = 0
    for item in numbers:
        try:
            okv = render(lookup(item["key"]), item["format"]) == item["text"]
        except Exception:                                   # noqa: BLE001
            okv = False
        if not okv:
            bad += 1
            check("manuscript number " + item["key"], False, "text %r is not reproduced" % item["text"])
    manuscript = open(os.path.join("paper", "paper.md"), encoding="utf-8").read() if os.path.exists(os.path.join("paper", "paper.md")) else ""
    sup = {ord(a): b for a, b in zip("\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207b", "0123456789\u2212")}
    flat = manuscript.replace("<sup>", "").replace("</sup>", "").replace("^", "").translate(sup)       # superscripts written out
    missing = [it["text"] for it in numbers if manuscript and it["text"].replace("^", "") not in flat]
    check("manuscript text", not missing, "values not found in paper/paper.md: %s" % missing[:5])
    print("   %d numbers re-derived from the recomputed statistics; %d differ; %d not found in paper/paper.md" % (len(numbers), bad, len(missing)))
else:
    print("   paper/numbers.json not present: skipped")

# ======================================================================================================
print("\nSummary")
print("   predicted slopes recomputed: %d, largest relative deviation %.1e (tolerance %.0e)" % (n_slope, max_slope, TOL_SLOPE))
print("   measured slopes recomputed from the correlations: %d, largest relative deviation %.1e" % (n_meas, max_meas))
print("   melting curves recomputed: %d, largest deviation of the rise error %.4f percentage points (adiabat rule %.3f)" % (
    n_rise, 100 * max_rise, 100 * max_rise_ad))
print("   out-of-sample points recomputed: %d, largest relative deviation of the melting temperature %.1e" % (n_blind, max_blind))
c = recomputed_S["slope"]["screened"]["closure"]
k = recomputed_S["curves"]["screened"]
print("   headline: n = %d, geometric-mean ratio %.3f, r.m.s. log deviation %.3f, %d within 15 %%; median rise error %.1f %% (n = %d)" % (
    c["n"], c["gm"], c["rms_log"], c["within15"], k["closure_median_abs_pct"], k["n"]))
print("   run time %.1f s" % (time.time() - t_start))
if failures:
    print("\n[FAIL] %d check(s) failed:" % len(failures))
    for f_ in failures[:40]:
        print("   - " + f_)
    sys.exit(1)
print("\n[OK] melting-on-the-liquids-line: independent pure-Python replay reproduces Table 1 (%d slopes), Table 2 (%d curves), "
      "the out-of-sample points (%d), all %d summary statistics and every number in the manuscript." % (n_slope, n_rise, n_blind, n_leaves[0]))
