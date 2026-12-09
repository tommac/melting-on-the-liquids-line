"""Replay of the paper's results with the Python standard library only (no numpy, no CoolProp, no network).

What it does
  A. Recomputes the central results from first principles with an independent implementation (anc/purefluid.py):
       - the liquid equations of state, evaluated from the published coefficients (data/eos_coefficients.json);
       - Eq. (7), the closure, for every substance of Table 1 and for the two out-of-sample aromatics;
       - the measured initial slopes from the published melting-pressure correlations (Version 3: the segment of the
         crystal that coexists with the liquid at the triple point, differentiated at T_t), with regression checks for
         ice Ih and methanol, and the forward difference of Versions 1-2 that the paper compares them with;
       - the isothermal bulk moduli of the liquid and of the crystal of Eq. (11) at the selected root;
       - the predicted melting temperature at the top of every measured range (Table 2), with the crystal of Eq. (11);
       - the predicted melting temperatures at 100 and 500 MPa (errors at common pressures);
       - the volume of the crystal of Eq. (11) at the states of the independent volume measurements of Table 10 (zero
         pressure, or the closure's own melting line), and the melting pressures predicted for isobutane near T_t;
       - from those volumes, the crystal-volume results of Section 4.2: the summary over substances, the argon and carbon
         dioxide volumes carried to T_t with their Eq. (1) slopes and enthalpies, the expansion ratios, the volumes carried
         with the sources' own expansion, the neutron-diffraction offsets and methanol's crystal with six degrees of freedom;
       - the out-of-sample points for benzene and toluene.
     and compares each number with the committed output of the main analysis (results/), which was produced with
     CoolProp, numpy and scipy by different code.
  B. Recomputes every summary statistic (results/statistics.json), including the bootstrap intervals, and every
     table (results/tables.md) from the per-substance results, and checks that the committed files are identical.
  C. Checks that every number injected into the manuscript (paper/numbers.json) follows from those statistics.
  D. Version 4, independent recomputation: dK_T/df of the crystal of Eq. (11) at every selected root by a central difference
     in f (and the closed form -rho_s gamma_s^2 R T_t/2), the f at which K_T vanishes, an independent scan for every root
     of Eq. (7) up to the end of the committed search, and the headline statistics (geometric mean, r.m.s. logarithmic
     deviation, number within 15 %, median deviation, median rise error) from the recomputed slopes and curves, without
     the statistics code.
  E. Version 4: the manifest of this revision (anc/manifest.json: substances, input and result files with their sha256,
     the number of checks of each kind that must run); the claim register (anc/claims.json: sentence-level claims, each
     found in the manuscript and tested on the statistics); the submission text and metadata (paper/certxiv_form.json)
     compared field by field with what paper/make_form.py renders from the manuscript; and the recorded replay of the
     release commit, if present (anc/replay-record-<revision>.json), compared with the files it was run on.
     A required check that is skipped, or a file that differs from the manifest, is a failure.

Exit status 0 if everything agrees, 1 otherwise.     python anc/verify.py
Options (used when a revision is released):  --write-manifest   write anc/manifest.json from this run (only if it passes)
                                             --record           write anc/replay-record-<revision>.json (only if it passes)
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


def sha256_file(path_):
    import hashlib
    return hashlib.sha256(open(path_, "rb").read()).hexdigest()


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
rec_pair, rec_rise = {}, {}          # recomputed (predicted, measured) slopes and rise errors, for the headline in Part D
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
        check(name + " measured slope, Versions 1-2", close(fl.melt_slope_forward(), fnum(r["slope_exp_forward"]), rel=1e-9))
        check(name + " consistency screen", int(clo["betaV"] / ms < 1) == int(fnum(r["screen_ok"])))
    if math.isfinite(mine) and fl.melting and math.isfinite(fnum(r["slope_exp"])):
        rec_pair[name] = (mine, fl.melt_slope())
    print("   %-16s %10s %10s %9s %10s %9s   %s" % (
        name, "%.4f" % (mine / 1e6) if math.isfinite(mine) else "-", "%.4f" % (committed / 1e6) if math.isfinite(committed) else "-",
        "%.1e" % dev if math.isfinite(dev) else "-", "%.4f" % (fl.melt_slope() / 1e6) if fl.melting else "-",
        "%.1e" % mdev if math.isfinite(mdev) else "-", clo["status"]))

# ---- Version 3: regression checks of the measured-slope evaluator ---------------------------------------------------------
print("\n   regression checks of the measured initial slope")
w = fluids.get("Water")
if w is not None and w.melting:
    iw, side = w.coexisting_part()
    Hw = fnum(inp["Water"]["Hfus"])
    v_ice = 18.015268e-3 / 916.72          # ice Ih at the triple point (IAPWS R10-06, Feistel and Wagner 2006), m3/mol
    cc = Hw / w.Tt / (1.0 / w.rho0 - v_ice)
    sw = w.melt_slope()
    check("ice Ih: segment selected", iw == 0 and side == -1, "segment %d, side %+d" % (iw, side))
    check("ice Ih: slope against Clausius-Clapeyron", sw < 0 and abs(sw / cc - 1) < 0.005, "%.4f vs %.4f MPa/K" % (sw / 1e6, cc / 1e6))
    print("   water: segment %d of %d (ice Ih), differentiated below T_t: %.3f MPa/K; Clausius-Clapeyron with %.0f J/mol and ice Ih at "
          "916.72 kg/m3: %.3f MPa/K; the forward difference of Versions 1-2 gave %+.3f MPa/K (the ice VI segment)" % (
              iw, len(w.melting["parts"]), sw / 1e6, Hw, cc / 1e6, w.melt_slope_forward() / 1e6))
mfl = fluids.get("Methanol")
if mfl is not None and mfl.melting:
    prt = mfl.melting["parts"][0]
    exact = prt["p_0"] * prt["a"][0] / prt["T_0"]   # polynomial in T/T0 - 1 with t_1 = 1: the only term with a slope at T0
    sm = mfl.melt_slope()
    check("methanol: slope equals p0 a1/T0", abs(sm / exact - 1) < 1e-12, "%.6f vs %.6f" % (sm / 1e6, exact / 1e6))
    check("methanol: Versions 1-2 evaluator biased high", mfl.melt_slope_forward() / sm - 1 > 0.05)
    print("   methanol: %.4f MPa/K (= p0 a1/T0); the forward difference of Versions 1-2 gave %.4f MPa/K (%+.1f %%)" % (
        sm / 1e6, mfl.melt_slope_forward() / 1e6, 100 * (mfl.melt_slope_forward() / sm - 1)))

# ---- Version 3: bulk moduli at the selected root -----------------------------------------------------------------------
roots_committed = json.load(open("results/closure_roots.json")) if os.path.exists("results/closure_roots.json") else {}
n_kt, max_kt = 0, 0.0
for name, rr in roots_committed.items():
    clo = closures.get(name, {})
    if not rr.get("roots") or clo.get("status") != "ok":
        continue
    fl, rs = fluids[name], clo["rho_s"]
    cr = purefluid.Crystal(fl, clo, fnum(res[name]["f"]))
    h = 1e-5
    kt = (cr.state(rs * math.exp(h), fl.Tt)["p"] - cr.state(rs * math.exp(-h), fl.Tt)["p"]) / (2 * h)
    dev = abs(kt / rr["roots"][0]["KT_crystal"] - 1)
    n_kt += 1
    max_kt = max(max_kt, dev)
    check(name + " crystal bulk modulus", dev <= 2e-3, "%.2e" % dev)
    check(name + " liquid bulk modulus", close(clo["KT"], rr["roots"][0]["KT_liquid"], rel=1e-9))
print("   bulk moduli at the selected root: %d crystals of Eq. (11) recomputed, largest relative deviation %.1e" % (n_kt, max_kt))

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
    rec_rise[name] = e
    max_rise = max(max_rise, abs(e - fnum(r["curve_shift_err_cap"])))
    max_rise_ad = max(max_rise_ad, abs(ea - fnum(r["adiabat_shift_err_cap"])))
    check(name + " rise error", abs(e - fnum(r["curve_shift_err_cap"])) <= TOL_RISE, "%.2e" % abs(e - fnum(r["curve_shift_err_cap"])))
    check(name + " rise error (adiabat rule)", abs(ea - fnum(r["adiabat_shift_err_cap"])) <= TOL_RISE_ADIABAT)
    print("   %-16s %9.1f %12.3f %12.3f %12.3f %12.3f" % (name, Pcap / 1e6, 100 * e, 100 * fnum(r["curve_shift_err_cap"]),
                                                          100 * ea, 100 * fnum(r["adiabat_shift_err_cap"])))

# ---- Version 3: predicted melting temperatures at common pressures --------------------------------------------------------
common_committed = json.load(open("results/common_pressures.json")) if os.path.exists("results/common_pressures.json") else {}
n_cp, max_cp = 0, 0.0
for name, c in common_committed.items():
    for q in c["points"]:
        if q["P"] not in (100e6, 500e6) or name not in closures or closures[name].get("status") != "ok":
            continue
        fl, clo = fluids[name], closures[name]
        try:
            Tm = purefluid.melting_temperature(fl, purefluid.Crystal(fl, clo, fnum(res[name]["f"])), clo, q["P"], q["T_pred"])
        except ArithmeticError as ex:
            check(name + " at %.0f MPa" % (q["P"] / 1e6), False, str(ex))
            continue
        lo, hi = fl.Tt, fnum(res[name]["curve_Tcap"])      # measured melting temperature: invert the correlation
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if fl.p_melt(mid) < q["P"] else (lo, mid)
        dev = abs(Tm / q["T_pred"] - 1)
        n_cp += 1
        max_cp = max(max_cp, dev)
        check(name + " predicted T at %.0f MPa" % (q["P"] / 1e6), dev <= TOL_BLIND, "%.2e" % dev)
        check(name + " measured T at %.0f MPa" % (q["P"] / 1e6), close(0.5 * (lo + hi), q["T_exp"], rel=1e-8))
print("   common pressures (100 and 500 MPa): %d predicted melting temperatures recomputed, largest relative deviation %.1e" % (n_cp, max_cp))

# ---- Version 3: the closure's crystal at the states of the independent volume measurements (Table 10) ----------------------
vol_committed = json.load(open("results/volume_evidence.json")) if os.path.exists("results/volume_evidence.json") else {}
n_vol, max_vol, n_volp, max_volp, n_none, n_der = 0, 0.0, 0, 0.0, 0, 0
mine_vol = {}                       # recomputed closure value of every row of Table 10, by id


def crystal_volume_p0(cr, T, rs, p=0.0):
    """Molar volume (cm3/mol) of the crystal of Eq. (11) at pressure p (default zero), by bisection in density within 2 % of rs
    (the committed root; the bracket only says where to look, the root itself is this implementation's)."""
    lo, hi = rs * 0.98, rs * 1.02
    if not cr.state(lo, T)["p"] < p < cr.state(hi, T)["p"]:
        raise ArithmeticError("pressure %.3g Pa not bracketed at %.2f K" % (p, T))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if cr.state(mid, T)["p"] < p else (lo, mid)
        if hi - lo < 1e-13 * mid:
            break
    return 1e6 / (0.5 * (lo + hi))


def melt_state(fl, cr, clo, T, nstep=24):
    """The closure's own melting line at T: (pressure, crystal volume in cm3/mol), marching the coexistence from T_t."""
    guess = (fl.rho0, clo["rho_s"])
    for i in range(1, nstep + 1):
        rl, rs, p = purefluid.coexist(fl, cr, fl.Tt + (T - fl.Tt) * i / nstep, guess)
        guess = (rl, rs)
    return p, 1e6 / rs


print("\n   literature comparisons at independent liquid and melting states")
literature = json.load(open("results/literature_checks.json"))
iso = literature["isobutane"]
fl = fluids["IsoButane"]
clo = closures["IsoButane"]
cr = purefluid.Crystal(fl, clo, fnum(res["IsoButane"]["f"]))
p_closure, _ = melt_state(fl, cr, clo, 120.0)
p_correlation = fl.p_melt(120.0)
n_lit = 0
for name, p in (("closure", p_closure), ("correlation", p_correlation)):
    n_lit += 1
    check("isobutane 120 K " + name, close(p / 1e6, iso[f"p_{name}_MPa"], abs_=0.001))
    with open("data/isobutane_liquid_haynes.csv", encoding="utf-8") as stream:
        pressures = [float(row["P_MPa"]) for row in csv.DictReader(stream) if float(row["T_K"]) == 120.0]
    n_lit += 1
    check("isobutane liquid states " + name, len(pressures) == iso["n_states"]
          and sum(obs * 1e6 > p for obs in pressures) == iso[f"n_beyond_{name}"])
with open("data/melting_fits.csv", encoding="utf-8") as stream:
    fits = {row["name"]: row for row in csv.DictReader(stream)}
methanol = literature["methanol"]
fit = fits["Methanol"]
a, b, T0 = (float(fit[k]) for k in ("a_MPa", "b", "T0_K"))
fl = fluids["Methanol"]
clo = closures["Methanol"]
cr = purefluid.Crystal(fl, clo, fnum(res["Methanol"]["f"]))
slope = a * b / T0 * (fl.Tt / T0) ** (b - 1)
n_lit += 1
check("methanol secondary fit slope", close(slope, methanol["slope_sun_tt"], rel=1e-10))
for row in methanol["rows"]:
    pressure = row["p_MPa"]
    fit_T = T0 * (pressure / a + 1) ** (1 / b)
    closure_T = purefluid.melting_temperature(fl, cr, clo, pressure * 1e6, fit_T)
    n_lit += 1
    check("methanol fit comparison at %.3f MPa" % pressure,
          close(fit_T, row["T_sun"], abs_=1e-7) and close(closure_T, row["T_closure"], abs_=0.002))


no_state_ids = set()                # rows of Table 10 where this replay finds no zero-pressure crystal
if vol_committed:
    for x in vol_committed["rows"] + vol_committed.get("rows_v5", []):
        name = x["name"]
        fl, clo = fluids[name], closures[name]
        cr = purefluid.Crystal(fl, clo, fnum(res[name]["f"]))
        try:
            if x["quantity"] == "dV":
                mine, p_mine = clo["x"] / fl.rho0 * 1e6, None
            elif x["state"] == "triple":
                mine, p_mine = 1e6 / clo["rho_s"], None
            elif x["state"] == "p0" and x["closure"] is None:
                # the main analysis found no zero-pressure state: the crystal's pressure must have a negative maximum there
                rm, T = x["rho_at_p_max"], x["T"]
                pm = [cr.state(rm * s, T)["p"] for s in (0.99, 1.0, 1.01)]
                check(x["id"] + ": no zero-pressure state (largest pressure %.1f MPa)" % (pm[1] / 1e6),
                      pm[1] < 0.0 and pm[1] >= max(pm[0], pm[2]) and close(pm[1], x["p_max"], rel=1e-3))
                if pm[1] < 0.0:
                    no_state_ids.add(x["id"])
                n_none += 1
                continue
            elif x["state"] == "p0":
                mine, p_mine = crystal_volume_p0(cr, x["T"], 1e6 / x["closure"]), None
            else:
                p_mine, mine = melt_state(fl, cr, clo, x["T"])
                check(x["id"] + " melting pressure of the correlation", close(fl.p_melt(x["T"]), x["p_correlation"], rel=1e-9))
        except ArithmeticError as ex:
            check(x["id"] + " crystal volume", False, str(ex))
            continue
        mine_vol[x["id"]] = mine
        dev = abs(mine / x["closure"] - 1)
        n_vol += 1
        max_vol = max(max_vol, dev)
        check(x["id"] + " crystal volume", dev <= 1e-4, "%.2e" % dev)
        if p_mine is not None:
            devp = abs(p_mine / x["p"] - 1)
            n_volp += 1
            max_volp = max(max_volp, devp)
            check(x["id"] + " pressure on the predicted melting line", devp <= TOL_BLIND, "%.2e" % devp)
    ib = vol_committed["isobutane"]
    fl, clo = fluids["IsoButane"], closures["IsoButane"]
    cr = purefluid.Crystal(fl, clo, fnum(res["IsoButane"]["f"]))
    for dT in (2, 5):
        p_mine, _ = melt_state(fl, cr, clo, fl.Tt + dT)
        devp = abs(p_mine / ib["p_closure_plus%dK" % dT] - 1)
        n_volp += 1
        max_volp = max(max_volp, devp)
        check("isobutane: predicted melting pressure at T_t + %d K" % dT, devp <= TOL_BLIND, "%.2e" % devp)
        check("isobutane: correlation at T_t + %d K" % dT, close(fl.p_melt(fl.Tt + dT), ib["p_correlation_plus%dK" % dT], rel=1e-9))
    check("isobutane: crystal volume of the closure", close(1e6 / clo["rho_s"], ib["V_closure"], rel=1e-5))
    if "crystal" in vol_committed:
        # krypton: the crystal of Eq. (11) has a zero-pressure state just above the stated temperature and none just below it
        kr = vol_committed["crystal"]["krypton"]
        fl, clo = fluids["Krypton"], closures["Krypton"]
        cr = purefluid.Crystal(fl, clo, fnum(res["Krypton"]["f"]))
        grid = [clo["rho_s"] * (0.95 + 0.005 * i) for i in range(71)]
        pmax = {dT: max(cr.state(r, kr["T_lowest_p0"] + dT)["p"] for r in grid) for dT in (-0.5, 0.5)}
        check("krypton: lowest temperature with a zero-pressure crystal, %.1f K (largest pressure %.1f MPa 0.5 K below, %.1f MPa 0.5 K above)" % (
            kr["T_lowest_p0"], pmax[-0.5] / 1e6, pmax[0.5] / 1e6), pmax[-0.5] < 0.0 < pmax[0.5])

        # the crystal-volume results of Section 4.2, from the volumes recomputed above and the per-substance results
        C, R = vol_committed["crystal"], {x["id"]: x for x in vol_committed["rows"]}

        def der(label, mine, committed, rel=1e-5, abs_=1e-4):
            global n_der
            n_der += 1
            check("crystal volumes: " + label, close(mine, committed, rel=rel, abs_=abs_), "%r != %r" % (mine, committed))

        V_tp = {k: 1e6 / c["rho_s"] for k, c in closures.items() if c and "rho_s" in c}   # the closure's crystal at T_t
        V_liq = {k: 1e6 / fluids[k].rho0 for k in fluids}                   # the liquid at T_t

        def carried(i):           # a measured volume carried to T_t along the closure crystal's own expansion and compression
            return R[i]["value"] + V_tp[R[i]["name"]] - mine_vol[i]

        def eq1_ratio(k, Vs):     # slope of Eq. (1) with the calorimetric enthalpy and crystal volume Vs, over the measured slope
            return fnum(res[k]["Hfus"]) / (fluids[k].Tt * (V_liq[k] - Vs) * 1e-6) / fnum(res[k]["slope_exp"])

        def eq1_enthalpy(k, Vs):  # enthalpy of fusion (kJ/mol) that Eq. (1) gives with the measured slope and Vs
            return fluids[k].Tt * (V_liq[k] - Vs) * 1e-6 * fnum(res[k]["slope_exp"]) / 1e3

        near = {}                 # per substance, the crystal volume measured without a melting curve nearest T_t
        for x in vol_committed["rows"]:
            if x["quantity"] == "Vs" and x["from_melting_slope"] == "no" and x["id"] in mine_vol:
                if x["name"] not in near or abs(x["T"] - x["Tt"]) < abs(near[x["name"]]["T"] - near[x["name"]]["Tt"]):
                    near[x["name"]] = x
        devs = sorted(100 * (mine_vol[x["id"]] / x["value"] - 1) for x in near.values())
        ad_ = sorted(abs(d) for d in devs)
        med = 0.5 * (ad_[(len(ad_) - 1) // 2] + ad_[len(ad_) // 2])
        check("crystal volumes: number of substances and the nearest value of each", len(near) == C["n_substances"] and
              sorted(v["id"] for v in near.values()) == sorted(v["id"] for v in C["nearest"].values()))
        der("median deviation (%)", med, C["median_abs_pct"])
        der("largest deviation below (%)", devs[0], C["min_pct"])
        der("largest deviation above (%)", devs[-1], C["max_pct"])
        check("crystal volumes: within 1 % and 2 %", (sum(d <= 1.0 for d in ad_), sum(d <= 2.0 for d in ad_)) == (C["n_within1"], C["n_within2"]))
        A, CO = C["argon"], C["co2"]
        der("argon, X-ray volume at T_t", carried("Ar-S73"), A["V_xray_tp"], rel=1e-6)
        der("argon, closure at T_t", V_tp["Argon"], A["V_closure_tp"], rel=1e-6)
        der("argon, Eq. (1) at T_t", V_liq["Argon"] - fnum(res["Argon"]["x_exp"]) * V_liq["Argon"], A["V_correlation_tp"], rel=1e-6)
        der("argon, Eq. (1) slope ratio with the X-ray volume", eq1_ratio("Argon", carried("Ar-S73")), A["slope_ratio_with_xray_volume"])
        der("argon, Eq. (1) slope ratio with the closure's volume", eq1_ratio("Argon", V_tp["Argon"]), A["slope_ratio_closure"])
        mangan = lambda T: 1.72391 - 2.53e-4 * T - 2.87e-6 * T * T          # g/cm3, the authors' fit (Table 10)
        Vfit = R["CO2-M17-195"]["value"] * mangan(195.0) / mangan(fluids["CarbonDioxide"].Tt)
        Vco = carried("CO2-M17-195")
        der("carbon dioxide, volume at 195 K carried to T_t", Vco, CO["V_xray_tp"], rel=1e-6)
        der("carbon dioxide, the authors' fit continued to T_t", Vfit, CO["V_xray_fit_tp"], rel=1e-6)
        der("carbon dioxide, closure at T_t", V_tp["CarbonDioxide"], CO["V_closure_tp"], rel=1e-6)
        der("carbon dioxide, enthalpy from Eq. (1) with the carried volume", eq1_enthalpy("CarbonDioxide", Vco), CO["H_xray"])
        der("carbon dioxide, enthalpy from Eq. (1) with the fit", eq1_enthalpy("CarbonDioxide", Vfit), CO["H_xray_fit"])
        der("carbon dioxide, enthalpy from Eq. (1) with the volume change of Clusius",
            fluids["CarbonDioxide"].Tt * R["CO2-C60"]["value"] * 1e-6 * fnum(res["CarbonDioxide"]["slope_exp"]) / 1e3, CO["H_clusius"])
        der("carbon dioxide, Eq. (1) slope ratio with the carried volume", eq1_ratio("CarbonDioxide", Vco), CO["slope_ratio_with_xray_volume"])
        der("carbon dioxide, Eq. (1) slope ratio with the closure's volume", eq1_ratio("CarbonDioxide", V_tp["CarbonDioxide"]),
            CO["slope_ratio_closure"])
        for k, (a, b) in (("Argon", ("Ar-A72-77", "Ar-A72-40")), ("Krypton", ("Kr-A72-110", "Kr-A72-100")),
                          ("Neon", ("Ne-A72-19p9", "Ne-A72-13p5")), ("CarbonDioxide", ("CO2-M17-195", "CO2-M17-150")),
                          ("n-Propane", ("C3H8-K09-76", "C3H8-K09-59"))):
            der("expansion ratio, " + k, (mine_vol[a] - mine_vol[b]) / (R[a]["value"] - R[b]["value"]), C["expansion_ratio"][k])
        for k, (a, b) in (("Krypton", ("Kr-A72-110", "Kr-A72-100")), ("Neon", ("Ne-A72-19p9", "Ne-A72-13p5"))):
            xa, xb = R[a], R[b]
            own = xa["value"] + (xb["value"] - xa["value"]) * (fluids[k].Tt - xa["T"]) / (xb["T"] - xa["T"])
            der(k + ", closure against the source's own expansion (%)", 100 * (V_tp[k] / own - 1), C["own_expansion"][k]["closure_vs_pct"])
        mh = R["CH4-MHB20"]
        own = (200.2 + 0.03 * fluids["Methane"].Tt + 0.0015 * fluids["Methane"].Tt ** 2) / 4 * 0.602214076
        der("methane, closure against the authors' fit at T_t (%)", 100 * (V_tp["Methane"] / own - 1), C["own_expansion"]["Methane"]["closure_vs_pct"])
        der("neutron diffraction, nitrogen against dilatometry (%)",
            100 * (R["N2-MHB20"]["value"] / (V_liq["Nitrogen"] - R["N2-GM57"]["value"]) - 1), C["neutron"]["N2_vs_dilatometry_pct"])
        der("neutron diffraction, methane against Clausius-Clapeyron (%)", 100 * (carried("CH4-MHB20") / R["CH4-CDC75"]["value"] - 1),
            C["neutron"]["CH4_vs_CC_pct"])
        V6 = crystal_volume_p0(purefluid.Crystal(fluids["Methanol"], closures["Methanol"], 6), R["CH3OH-KDB08"]["T"], 1e6 / C["methanol_f6"]["V"])
        der("methanol, crystal with six degrees of freedom at 160 K", V6, C["methanol_f6"]["V"], rel=1e-5)
        # propane (Section 4.2 and the note to Table 10): the measured volumes carried to T_t, the two groups, the straight lines
        # through the three samples, and the expansivity of the closure's crystal at the triple point
        P, fl = vol_committed["propane"], fluids["n-Propane"]
        bulk, film = ("C3H8-K09-88", "C3H8-K09-76", "C3H8-SL58"), ("C3H8-H21", "C3D8-F26")
        for ids, key in ((bulk, "bulk_at_tp"), (film, "film_diffraction_at_tp")):
            for i, v in zip(ids, P[key]):
                der("propane, %s carried to T_t" % i, carried(i), v, rel=1e-6)
        der("propane, the bulk and film groups differ (%)", 100 * (min(map(carried, bulk)) / max(map(carried, film)) - 1), P["groups_differ_pct"])

        def line_at(ids, x):      # least-squares straight line through (T, V) of the rows ids, evaluated at x; and its slope
            pts = [(R[i]["T"], R[i]["value"]) for i in ids]
            mx, my = sum(q[0] for q in pts) / len(pts), sum(q[1] for q in pts) / len(pts)
            a = sum((q[0] - mx) * (q[1] - my) for q in pts) / sum((q[0] - mx) ** 2 for q in pts)
            return my + a * (x - mx), a

        Vml, _ = line_at(("C3H8-K09-88", "C3H8-K09-94", "C3H8-K09-102"), fl.Tt)
        Vzl, az = line_at(("C3H8-K09-76", "C3H8-K09-67", "C3H8-K09-59"), fl.Tt)
        der("propane, line through the three melting onsets at T_t", Vml, P["K09_melt_linear_tp"], rel=1e-9)
        der("propane, line through the three zero-pressure states at T_t", Vzl, P["K09_zero_linear_tp"], rel=1e-9)
        der("propane, expansivity of the zero-pressure states", az / Vzl, P["alpha_K09_zero"], rel=1e-9, abs_=1e-12)
        der("propane, melting pressure at 88 K from the re-digitised initial slope", (88.0 - fl.Tt) / 9.78e-8, P["p_fortes_88"], rel=1e-9)
        crp = purefluid.Crystal(fl, closures["n-Propane"], fnum(res["n-Propane"]["f"]))
        rs = closures["n-Propane"]["rho_s"]
        Vt = [crystal_volume_p0(crp, fl.Tt + dT, rs, fl.pt) for dT in (-1.0, 0.0, 1.0)]
        der("propane, closure's crystal at T_t and p_t", Vt[1], P["V_closure_tp"], rel=1e-6)
        der("propane, expansivity of the closure's crystal at T_t", (Vt[2] - Vt[0]) / 2.0 / Vt[1], P["alpha_closure"], rel=1e-4, abs_=1e-9)
    print("   independent volumes (Table 10): %d closure values recomputed, largest relative deviation %.1e; %d pressures on the predicted "
          "melting line, largest relative deviation %.1e; %d state(s) without a zero-pressure crystal confirmed; %d crystal-volume "
          "results of Section 4.2 recomputed from them" % (n_vol, max_vol, n_volp, max_volp, n_none, n_der))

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
# D. Version 4: independent recomputation of the checks asked for by the review of v2
# ======================================================================================================
print("\nD. Version 4 checks (independent recomputation)")
r4_committed = json.load(open("results/revision4.json")) if os.path.exists("results/revision4.json") else {}
n_anchor = n_scan = n_head = 0
max_dkdf = max_closed = max_fstar = max_root = 0.0
for name, v in r4_committed.items():
    if "anchor" not in v or closures.get(name, {}).get("status") != "ok":
        continue
    a, fl, clo = v["anchor"], fluids[name], closures[name]
    rs, d_ = clo["rho_s"], 0.25

    def K_of_f(ff):
        return purefluid.crystal_KT(purefluid.Crystal(fl, clo, ff), rs, fl.Tt)
    k0 = K_of_f(a["f"])
    dk = (K_of_f(a["f"] + d_) - K_of_f(a["f"] - d_)) / (2 * d_)
    fstar = a["f"] - k0 / dk
    q = fl.adiabat_state(rs, fl.props(fl.rho0, fl.Tt)["s"], clo["T_ref"])
    closed = -0.5 * rs * q["gam"] ** 2 * fl.R * fl.Tt
    e1, e2, e3 = abs(dk / a["dKdf_analytic"] - 1), abs(fstar / a["f_star"] - 1), abs(dk / closed - 1)
    n_anchor += 1
    max_dkdf, max_closed, max_fstar = max(max_dkdf, e1), max(max_closed, e3), max(max_fstar, e2)
    check(name + " dK_T/df at the anchor", e1 <= 1e-4, "%.2e" % e1)
    check(name + " dK_T/df = -rho_s gamma_s^2 R T_t/2", e3 <= 1e-6, "%.2e" % e3)
    check(name + " f*", e2 <= 1e-3, "%.2e" % e2)
print("   Proposition 3: dK_T/df recomputed by a central difference in f at %d selected roots; largest relative deviation %.1e from "
      "the committed Eq. (11b) and %.1e from -rho_s gamma_s^2 R T_t/2; f* within %.1e" % (n_anchor, max_dkdf, max_closed, max_fstar))
for name, v in r4_committed.items():
    if name not in fluids:
        continue
    srch = v["search"]
    rr = purefluid.closure_roots(fluids[name], fnum(inp[name]["Hfus"]), rho_max_ratio=min(1.8, 0.999 * srch["rho_end_ratio"]))
    n_scan += 1
    check(name + " number of roots of Eq. (7)", len(rr["roots"]) == len(srch["roots"]), "%d here, %d committed" % (len(rr["roots"]), len(srch["roots"])))
    for a_, b_ in zip(rr["roots"], srch["roots"]):
        max_root = max(max_root, abs(a_ / b_ - 1))
        check(name + " root of Eq. (7)", abs(a_ / b_ - 1) <= 1e-5, "%.2e" % abs(a_ / b_ - 1))
print("   roots of Eq. (7): %d substances scanned independently (geometric grid, step 0.2 %%, to the end of the committed search); "
      "the same number of roots in each, densities within %.1e" % (n_scan, max_root))


def _median(xs):
    xs = sorted(xs)
    m = len(xs) // 2
    return xs[m] if len(xs) % 2 else 0.5 * (xs[m - 1] + xs[m])


SC_ = json.load(open("results/statistics.json"))
hc, hk = SC_["slope"]["all"]["closure"], SC_["curves"]["all"]
lg = [math.log(p_ / m_) for p_, m_ in rec_pair.values()]
head_mine = dict(n=len(lg), gm=math.exp(sum(lg) / len(lg)), rms_log=math.sqrt(sum(x * x for x in lg) / len(lg)),
                 within15=sum(1 for p_, m_ in rec_pair.values() if abs(p_ / m_ - 1) <= 0.15),
                 median_abs_pct=100 * _median([abs(p_ / m_ - 1) for p_, m_ in rec_pair.values()]),
                 curve_n=len(rec_rise), curve_median_abs_pct=100 * _median([abs(e_) for e_ in rec_rise.values()]))
for k_, mine_, comm_, tol_ in (("n", head_mine["n"], hc["n"], 0), ("geometric mean", head_mine["gm"], hc["gm"], 1e-5),
                               ("r.m.s. log deviation", head_mine["rms_log"], hc["rms_log"], 1e-4),
                               ("within 15 %", head_mine["within15"], hc["within15"], 0),
                               ("median deviation", head_mine["median_abs_pct"], hc["median_abs_pct"], 1e-3),
                               ("curves n", head_mine["curve_n"], hk["n"], 0),
                               ("median rise error", head_mine["curve_median_abs_pct"], hk["closure_median_abs_pct"], 2e-2)):
    n_head += 1
    check("headline " + k_, abs(mine_ - comm_) <= tol_ * (abs(comm_) if tol_ and k_ not in ("median rise error",) else 1) if tol_ else mine_ == comm_,
          "%r recomputed, %r committed" % (mine_, comm_))
print("   headline recomputed without the statistics code: n = %d, geometric mean %.4f, r.m.s. log %.4f, %d within 15 %%, median %.2f %%; "
      "%d curves, median rise error %.2f %%" % (head_mine["n"], head_mine["gm"], head_mine["rms_log"], head_mine["within15"],
                                               head_mine["median_abs_pct"], head_mine["curve_n"], head_mine["curve_median_abs_pct"]))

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
    n_numbers = len(numbers)
else:
    n_numbers = 0
    manuscript = ""
    check("paper/numbers.json", False, "not present: the numbers of the manuscript cannot be checked")

# ======================================================================================================
# F. Version 5: the volume inventory under the five eligibility rules, failed predictions, and the rule for reporting a
#    change of f, replayed independently of the production code
# ======================================================================================================
print("\nF. Version 5 checks: eligibility, failed predictions, reporting of changes of f, the fresh run")
import eligibility  # noqa: E402  (analysis/eligibility.py, the production rules: tested here on deliberately ineligible records)
import report_rules  # noqa: E402  (analysis/report_rules.py)

# The published Version 4 results (release v4.0.0, results/volume_evidence.json, block "v4"), which the five-rule replay of the
# Version 4 inventory below must reproduce exactly.
V4_PUBLISHED = dict(
    n_values=41, n_eligible=28, failed={"phase": 1, "isotopologue": 2, "preparation": 8, "independence": 6, "state": 3}, no_volume=["Kr-A72-80"],
    direct=dict(n=3, n_substances=3, median_abs_pct=1.52473, min_pct=-0.750433, max_pct=1.737047, n_within1=1, n_within2=3),
    off_anchor=dict(n=22, n_substances=12, median_abs_pct=2.130542, min_pct=-5.137504, max_pct=5.367228, n_within1=6, n_within2=10),
    all_states=dict(n=25, n_substances=14, median_abs_pct=1.737047, min_pct=-5.137504, max_pct=5.367228, n_within1=7, n_within2=13),
    nearest=dict(n=14, n_substances=14, median_abs_pct=1.112943, min_pct=-3.923428, max_pct=3.451753, n_within1=7, n_within2=10),
    nearest_ids=["Ar-S73", "C2H4-VNV79", "C2H5OH-J76", "C3H6-SL58", "C3H8-SL58", "C5H12-NM64", "C6H12-BC23", "CH3OH-KDB08", "CH4-MHB20",
                 "CO2-M17-195", "Kr-A72-110", "N2-MHB20", "Ne-A72-19p9", "O2-R78-Vs"])
BULK = ("single crystal", "powder", "bulk sample", "bulk densities", "polycrystalline sample")


def my_failed_rules(e):
    """This replay's own reading of the five rules as Table 10 states them.  Unlike the production code, which excludes
    preparations by keyword, it requires the preparation to name a bulk sample (single crystal, powder, bulk or
    polycrystalline sample) and not a film; the other four rules test the recorded attributes directly."""
    out_ = []
    if e["coexisting_phase"].strip() != "yes":
        out_.append("phase")
    if e["isotopologue"].strip() != "natural":
        out_.append("isotopologue")
    prep = e["preparation"].strip().lower()
    if not prep.startswith(BULK) or "film" in prep:
        out_.append("preparation")
    if e["from_melting_slope"].strip() != "no":
        out_.append("independence")
    if e["p_state"].strip() not in ("0", "triple") or not math.isfinite(fnum(e["T_K"])):
        out_.append("state")
    return out_


def my_summary(devs_by_id, ids):
    d_ = [devs_by_id[i] for i in ids]
    a_ = sorted(abs(v) for v in d_)
    med_ = 0.5 * (a_[(len(a_) - 1) // 2] + a_[len(a_) // 2]) if a_ else float("nan")
    return dict(n=len(d_), median_abs_pct=med_, min_pct=min(d_) if d_ else float("nan"), max_pct=max(d_) if d_ else float("nan"),
                n_within1=sum(v <= 1.0 for v in a_), n_within2=sum(v <= 2.0 for v in a_))


n_elig = 0
inv_files = [("data/volume_evidence.csv", "4")] + ([("data/volume_evidence_v5.csv", "5")] if os.path.exists("data/volume_evidence_v5.csv") else [])
records = []
for path_, inv_ in inv_files:
    with open(path_, encoding="utf-8") as stream:
        for e in csv.DictReader(stream):
            e["_inventory"] = inv_
            records.append(e)
ids_all = [e["id"] for e in records]
check("volume inventory: every record id exactly once", len(ids_all) == len(set(ids_all)), "duplicated ids")
committed_rows = {x["id"]: x for x in vol_committed.get("rows", []) + vol_committed.get("rows_v5", [])}
check("volume inventory: every record evaluated by the analysis", sorted(committed_rows) == sorted(ids_all))
mine_class, mine_fail, devs_mine = {}, {}, {}
for e in records:
    i_ = e["id"]
    f_mine, f_prod = my_failed_rules(e), eligibility.failed_rules(e)
    mine_fail[i_] = f_mine
    n_elig += 1
    check("eligibility " + i_, f_mine == f_prod == committed_rows.get(i_, {}).get("failed_rules"),
          "replay %s, production %s, committed %s" % (f_mine, f_prod, committed_rows.get(i_, {}).get("failed_rules")))
    Tt_ = fluids[e["name"]].Tt
    if e["quantity"] == "dV":
        cls_ = "volume change at the triple point"
    elif i_ in no_state_ids:
        cls_ = "no volume from the model"
    elif e["state"] == "triple" or abs(fnum(e["T_K"]) / Tt_ - 1) <= 0.02:
        cls_ = "direct, near the triple point"
    else:
        cls_ = "off-anchor"
    mine_class[i_] = cls_
    check("comparison class " + i_, cls_ == committed_rows.get(i_, {}).get("comparison"), "%s, committed %s" % (cls_, committed_rows.get(i_, {}).get("comparison")))
    if e["quantity"] == "Vs" and i_ in mine_vol:
        devs_mine[i_] = 100 * (mine_vol[i_] / fnum(e["value_cm3_mol"]) - 1)


def replay_inventory(inv_set):
    """Selected ids, failure counts, denominators and residual summaries of the records of the given inventories."""
    recs = [e for e in records if e["_inventory"] in inv_set]
    el_ = [e for e in recs if not mine_fail[e["id"]]]
    vs_ = [e for e in el_ if e["quantity"] == "Vs" and mine_class[e["id"]] != "no volume from the model"]
    sel = {c_: sorted(e["id"] for e in el_ if mine_class[e["id"]] == c_) for c_ in sorted({mine_class[e["id"]] for e in el_})}
    near_ = {}
    for e in vs_:
        n_ = e["name"]
        dT_ = abs(fnum(e["T_K"]) - fluids[n_].Tt)
        if n_ not in near_ or dT_ < near_[n_][0]:
            near_[n_] = (dT_, e["id"])
    groups = dict(direct=sel.get("direct, near the triple point", []), off_anchor=sel.get("off-anchor", []),
                  all_states=[e["id"] for e in vs_], nearest=sorted(v_[1] for v_ in near_.values()))
    summ_ = {k_: my_summary(devs_mine, ids_) for k_, ids_ in groups.items()}
    for k_, ids_ in groups.items():
        summ_[k_]["n_substances"] = len({committed_rows[i]["name"] for i in ids_})
    return dict(n_values=len(recs), n_eligible=len(el_), failed={r_: sum(1 for e in recs if r_ in mine_fail[e["id"]]) for r_ in
                                                                  ("phase", "isotopologue", "preparation", "independence", "state")},
                no_volume=sorted(e["id"] for e in el_ if mine_class[e["id"]] == "no volume from the model"),
                n_dV=sum(1 for e in el_ if e["quantity"] == "dV"), n_vs_compared=len(vs_), selected=sel, groups=groups, summaries=summ_)


r4_ = replay_inventory({"4"})
okp = True
for k_ in ("n_values", "n_eligible", "failed", "no_volume"):
    okp &= check("Version 4 inventory against the published Version 4 results: " + k_, r4_[k_] == V4_PUBLISHED[k_], "%r != %r" % (r4_[k_], V4_PUBLISHED[k_]))
for k_ in ("direct", "off_anchor", "all_states", "nearest"):
    for q_, v_ in V4_PUBLISHED[k_].items():
        mv_ = r4_["summaries"][k_][q_]
        okp &= check("Version 4 %s, %s, against the published Version 4 results" % (k_, q_),
                     close(mv_, v_, abs_=5e-6) if isinstance(v_, float) else mv_ == v_, "%r != %r" % (mv_, v_))
okp &= check("Version 4 nearest states against the published Version 4 results", r4_["groups"]["nearest"] == V4_PUBLISHED["nearest_ids"])
inv_c = vol_committed.get("v5", {}).get("inventory", {})
check("Version 5 inventory: denominators", (r4_["n_values"], r4_["n_eligible"], r4_["n_vs_compared"], r4_["n_dV"], len(r4_["no_volume"])) ==
      (inv_c.get("n_records"), inv_c.get("n_eligible"), inv_c.get("n_eligible_vs_compared"), inv_c.get("n_eligible_dV"), inv_c.get("n_eligible_vs_failed")))
check("Version 5 inventory: selected ids by comparison", {k_: v_ for k_, v_ in r4_["selected"].items()} ==
      {k_: v_ for k_, v_ in inv_c.get("by_comparison", {}).items() if not k_.endswith("_text")})
for k_ in ("direct", "off_anchor", "all_states"):
    c_ = vol_committed["v5"][k_]
    check("Version 5 %s: attempted and failed" % k_, (c_["n_attempted"], c_["n_failed"]) ==
          (len(r4_["groups"][k_]) + sum(1 for i in r4_["no_volume"] if (k_ == "all_states") or
                                        ((abs(fnum(committed_rows[i]["T"]) / fluids[committed_rows[i]["name"]].Tt - 1) <= 0.02) == (k_ == "direct"))),
           len([i for i in r4_["no_volume"] if (k_ == "all_states") or
                ((abs(fnum(committed_rows[i]["T"]) / fluids[committed_rows[i]["name"]].Tt - 1) <= 0.02) == (k_ == "direct"))])))
print("   five eligibility rules applied by this replay's own reading and by the production code to %d records: identical; the Version 4 "
      "inventory reproduces the published Version 4 selection, failure counts, denominators and residual summaries%s" % (
          n_elig, "" if okp else " (DIFFERENCES)"))

# deliberately ineligible records: one attribute of an eligible record changed at a time, each must fail exactly that rule
base_ = next(e for e in records if e["id"] == "Ar-S73")
SYN = [({}, []), ({"preparation": "vapour-deposited film"}, ["preparation"]), ({"preparation": "handbook value, original measurement not traced"}, ["preparation"]),
       ({"isotopologue": "C3D8"}, ["isotopologue"]), ({"from_melting_slope": "yes"}, ["independence"]),
       ({"p_state": "melting line, pressure not stated"}, ["state"]), ({"coexisting_phase": "no (low-temperature polymorph)"}, ["phase"]),
       ({"preparation": "estimate (method not stated)", "from_melting_slope": "not stated"}, ["preparation", "independence"])]
n_syn = 0
for change_, expect_ in SYN:
    e_ = dict(base_, **change_)
    n_syn += 1
    check("synthetic record %s" % (change_ or "unchanged"), my_failed_rules(e_) == eligibility.failed_rules(e_) == expect_,
          "replay %s, production %s, expected %s" % (my_failed_rules(e_), eligibility.failed_rules(e_), expect_))
print("   %d synthetic records (an eligible record with one attribute changed): each fails exactly the expected rule in both implementations" % n_syn)

# the rule for reporting a change of the predicted curve when f is halved or doubled (Table 2), tested on this replay's own
# crystal: K_T of the crystal of Eq. (11) at the anchor with f doubled, its sign against the committed branch records, and the
# Table 2 cell; then a crystal made deliberately unstable (f beyond f*), and synthetic branch records
PC_ = recomputed_S["v4"]["branches"]["per_case"]
n_rep = 0
for name in sorted(recomputed_S["v5"]["f_change"]["per_substance"]):
    fl, clo = fluids[name], closures[name]
    f0 = fnum(res[name]["f"])
    for side, ff in (("half", f0 / 2), ("double", 2 * f0)):
        case = PC_.get(name + "_" + side)
        K_ = purefluid.crystal_KT(purefluid.Crystal(fl, clo, ff), clo["rho_s"], fl.Tt) / 1e9
        n_rep += 1
        check("%s, f %s: K_T at the anchor" % (name, side), case is not None and (K_ > 0) == (case["KT_anchor_GPa"] > 0) and
              close(K_, case["KT_anchor_GPa"], rel=1e-3, abs_=1e-3), "%.4f GPa here, %s committed" % (K_, case and case["KT_anchor_GPa"]))
        cell_ = make_tables.fs_cell(name).split(" / ")[0 if side == "half" else 1]
        if K_ <= 0:
            check("%s, f %s: unstable at the anchor, so no number in Table 2" % (name, side),
                  not report_rules.f_change_reportable(case) and cell_ == "unstable at $T_t$", cell_)
        else:
            rep_ = report_rules.f_change_reportable(case)
            check("%s, f %s: Table 2 cell follows the reporting rule" % (name, side),
                  (cell_[:1] in "+-") == rep_ and (rep_ or cell_ == report_rules.f_change_label(case)), cell_)
fl, clo = fluids["Nitrogen"], closures["Nitrogen"]
f0 = fnum(res["Nitrogen"]["f"])
kd = (purefluid.crystal_KT(purefluid.Crystal(fl, clo, f0 + 0.25), clo["rho_s"], fl.Tt) -
      purefluid.crystal_KT(purefluid.Crystal(fl, clo, f0 - 0.25), clo["rho_s"], fl.Tt)) / 0.5
fbad = f0 - purefluid.crystal_KT(purefluid.Crystal(fl, clo, f0), clo["rho_s"], fl.Tt) / kd + 1.0       # one past f*
Kbad = purefluid.crystal_KT(purefluid.Crystal(fl, clo, fbad), clo["rho_s"], fl.Tt) / 1e9
bad_case = dict(KT_anchor_GPa=Kbad, stable_to_cap=1, reached_cap=1, reason="continues", end_above_Tt_K=50.0, first_unstable_T=None)
n_rep += 1
check("a crystal made unstable at the anchor (nitrogen, f = %.2f): K_T < 0 and no number reported" % fbad,
      Kbad < 0 and not report_rules.f_change_reportable(bad_case) and report_rules.f_change_label(bad_case) == "unstable at $T_t$", "%.3f GPa" % Kbad)
SYN_CASES = [(None, False, "not computed"),
             (dict(KT_anchor_GPa=0.3, stable_to_cap=1, reached_cap=1, reason="continues"), True, None),
             (dict(KT_anchor_GPa=0.3, stable_to_cap=0, reached_cap=0, reason="branch merges with another root", end_above_Tt_K=3.86), False,
              "fold 3.9 K above $T_t$"),
             (dict(KT_anchor_GPa=0.3, stable_to_cap=0, reached_cap=0, reason="crystal mechanically unstable", end_above_Tt_K=0.7), False,
              "$K_T^s=0$ 0.7 K above $T_t$"),
             (dict(KT_anchor_GPa=0.3, stable_to_cap=0, reached_cap=1, reason="continues", first_unstable_T=120.0), False, "$K_T^s\\le0$ within the range")]
for case, rep_, lab_ in SYN_CASES:
    n_rep += 1
    check("synthetic branch record %s" % (case and case.get("reason")), report_rules.f_change_reportable(case) == rep_ and
          report_rules.f_change_label(case) == lab_, "%r, %r" % (report_rules.f_change_reportable(case), report_rules.f_change_label(case)))
print("   reporting of changes of f: %d cases checked (this replay's K_T at the anchor for f/2 and 2f, the Table 2 cells, a deliberately "
      "unstable crystal, synthetic branch records)" % n_rep)

# the full analysis run from an empty results directory (analysis/fresh_run.py), recorded for this revision
fr_path = os.path.join(HERE, "fresh-run-%s.json" % json.load(open("paper/submission.json", encoding="utf-8"))["version"])
n_fresh = 0
if os.path.exists(fr_path):
    fr_ = json.load(open(fr_path, encoding="utf-8"))
    for p_, v_ in sorted(fr_["files"].items()):
        n_fresh += 1
        check("fresh run " + p_, v_["identical"] == 1 and v_["committed"] == (sha256_file(p_) if os.path.exists(p_) else None),
              "not identical, or the committed file has changed since the fresh run")
    check("fresh run outcome", fr_["outcome"] == "OK" and not fr_["committed_not_written"])
    print("   fresh run (%s, Python %s, CoolProp %s): %d files written from an empty results directory, each identical to the committed "
          "file" % (fr_["utc"], fr_["python"], fr_["coolprop"], n_fresh))
else:
    check("fresh run", False, "anc/%s is missing: run .venv/bin/python analysis/fresh_run.py" % os.path.basename(fr_path))

# ======================================================================================================
# E. Version 4: manifest of this revision, claim register, submission text and the recorded replay
# ======================================================================================================
import hashlib  # noqa: E402
import platform  # noqa: E402

print("\nE. Manifest, claims and submission text")
MAN_PATH = os.path.join(HERE, "manifest.json")
WRITE_MANIFEST, WRITE_RECORD = "--write-manifest" in sys.argv, "--record" in sys.argv
manifest = json.load(open(MAN_PATH, encoding="utf-8")) if os.path.exists(MAN_PATH) and not WRITE_MANIFEST else None
if not WRITE_MANIFEST:
    check("anc/manifest.json", manifest is not None, "the manifest of this revision is missing")
MANIFEST_FILES = [
    "anc/claims.json", "anc/purefluid.py", "anc/verify.py",
    "analysis/make_tables.py", "analysis/summary_stats.py", "analysis/eligibility.py", "analysis/report_rules.py",
    "analysis/fresh_run.py", "analysis/revision5.py", "analysis/volume_evidence.py",
    "data/eos_coefficients.json", "data/eos_coverage.csv", "data/fusion_independent.csv",
    "data/fusion_inputs.csv", "data/isobutane_liquid_haynes.csv", "data/melting_fits.csv",
    "data/melting_independent.csv", "data/melting_sources.csv", "data/volume_direct.csv",
    "data/volume_evidence.csv",
    "paper/certxiv_form.json", "paper/make_form.py", "paper/numbers.json", "paper/paper.bib",
    "paper/paper.md", "paper/paper.pdf", "paper/paper_src.md", "paper/paper.tex",
    "paper/submission.json", "paper/submitted/certxiv-v2.json", "paper/submitted/certxiv-v3.json",
    "results/blind_aromatics.json", "results/closure_roots.json", "results/common_pressures.json",
    "results/consistency.json", "results/curve_diagnostics.json", "results/eos_alternatives.json",
    "results/isobutane_points.json", "results/literature_checks.json", "results/revision4.json",
    "results/statistics.json", "results/tables.md", "results/triple_point.csv",
    "results/volume_evidence.json", "results/revision5.json", "data/xenon_melting.csv", "data/volume_evidence_v5.csv",
]
if manifest:
    check("manifest file list", set(manifest["files"]) == set(MANIFEST_FILES))



def sha256(path_):
    return hashlib.sha256(open(path_, "rb").read()).hexdigest()


file_hashes = {}
for path_ in MANIFEST_FILES:
    if not os.path.exists(path_):
        check("manifest file " + path_, False, "missing")
        continue
    file_hashes[path_] = sha256(path_)
    if manifest:
        check("manifest file " + path_, file_hashes[path_] == manifest["files"].get(path_), "sha256 differs from anc/manifest.json")
src_head = dict(ln.split(": ", 1) for ln in open("paper/paper_src.md", encoding="utf-8").read().split("---")[1].strip().split("\n") if ": " in ln)
version_line = src_head["version"].strip('"')
if manifest:
    rv = manifest["revision"]
    check("manifest revision", version_line.startswith(rv["manuscript"] + ","), "manuscript says %r, manifest %r" % (version_line, rv["manuscript"]))
    print("   revision: manuscript %s, files %s, %s %s; %d files match their recorded sha256" % (
        rv["manuscript"], rv["files"], rv["certxiv"], rv["certxiv_version"], sum(1 for k_ in file_hashes if file_hashes[k_] == manifest["files"].get(k_))))

# the claim register
sys.path.insert(0, os.path.join(ROOT, "paper"))
import make_form  # noqa: E402  (functions only; it writes nothing when imported)

claims = json.load(open(os.path.join(HERE, "claims.json"), encoding="utf-8"))["claims"]
md_plain = make_form.plain_text(manuscript).replace("\u2019", "'").replace("\u2018", "'")      # typographic apostrophes
n_claims = 0
for c_ in claims:
    present = c_["text"] in md_plain
    try:
        holds = bool(eval(c_["test"], {"__builtins__": {}, "S": recomputed_S, "all": all, "any": any, "abs": abs,    # noqa: S307
                                       "len": len, "min": min, "max": max, "sum": sum}))                                  # (our own register)
    except Exception as ex:                                                        # noqa: BLE001
        holds = False
    n_claims += 1
    check("claim " + c_["id"], present and holds, ("text not found in paper/paper.md" if not present else "") + ("" if holds else " test fails"))
print("   claims: %d sentence-level claims found in the manuscript and tested on the recomputed statistics" % n_claims)

# the submission text and metadata against the manuscript as rendered
form = json.load(open("paper/certxiv_form.json", encoding="utf-8")) if os.path.exists("paper/certxiv_form.json") else {}
check("paper/certxiv_form.json", bool(form), "missing")
fresh = make_form.build_form()
n_text = 0
check("submission field list", set(form) == set(fresh))
for k_ in fresh:
    n_text += 1
    check("submission field " + k_, form.get(k_) == fresh.get(k_), "paper/certxiv_form.json differs from what the manuscript renders")
check("submission version", fresh.get("manuscript_version") == version_line)
sub_ = json.load(open("paper/submission.json", encoding="utf-8"))
ai_ok = ("## Use of AI tools and author responsibility" in manuscript and form.get("ai_models") == sub_["ai_models"]
         and form.get("human_role") == sub_["human_role"] and sub_["human_role"].strip())
check("AI disclosure", bool(ai_ok), "the AI statement or the author's role is missing or differs")
print("   submission: %d fields of paper/certxiv_form.json equal to the text rendered from paper/paper.md (abstract %d, summary %d characters); "
      "AI disclosure present" % (n_text, len(fresh.get("abstract", "")), len(fresh.get("plain_summary", ""))))
sub_dir = os.path.join("paper", "submitted")
if os.path.isdir(sub_dir):                     # records of what certXiv published for earlier versions: differences are reported
    for fn_ in sorted(os.listdir(sub_dir)):
        if fn_.endswith(".json"):
            old_ = json.load(open(os.path.join(sub_dir, fn_), encoding="utf-8"))
            diff_ = [k_ for k_ in ("title", "authors", "abstract", "plain_summary", "ai_models", "human_role") if k_ in old_ and old_[k_] != form.get(k_)]
            print("   %s: fields that differ from this revision's form: %s" % (fn_, ", ".join(diff_) or "none"))


def git_head():
    g_ = os.path.join(ROOT, ".git")
    try:
        head_ = open(os.path.join(g_, "HEAD")).read().strip()
        if not head_.startswith("ref: "):
            return head_
        ref_ = head_[5:]
        if os.path.exists(os.path.join(g_, ref_)):
            return open(os.path.join(g_, ref_)).read().strip()
        for ln_ in open(os.path.join(g_, "packed-refs")):
            if ln_.strip().endswith(" " + ref_):
                return ln_.split()[0]
    except OSError:
        return None
    return None


commit = git_head()
print("   commit replayed: %s" % (commit or "not available (no .git directory)"))
rev_files = manifest["revision"]["files"] if manifest else None
rec_path = os.path.join(HERE, "replay-record-%s.json" % rev_files) if rev_files else None
cohorts = dict(slope_cohort=sorted(rec_pair), curve_cohort=sorted(rec_rise),
               root_search=sorted(r4_committed),
               anchors=sorted(n_ for n_, v_ in r4_committed.items() if "anchor" in v_))
if manifest:
    check("manifest cohorts", manifest["substances"] == cohorts)
if WRITE_RECORD:
    check("recorded replay commit", bool(commit and rec_path), "record from the committed release checkout")


def gitignored():
    """The patterns of the repository's top-level .gitignore: files that a checkout of a commit does not contain."""
    p_ = os.path.join(ROOT, ".gitignore")
    if not os.path.exists(p_):
        return []
    return [ln_.strip() for ln_ in open(p_, encoding="utf-8") if ln_.strip() and not ln_.strip().startswith(("#", "!"))]


def is_ignored(rel_, patterns):
    import fnmatch
    parts_ = rel_.split("/")
    for pat_ in patterns:
        if pat_.endswith("/"):                                   # a directory anywhere in the path
            if any(fnmatch.fnmatch(x_, pat_.rstrip("/")) for x_ in parts_[:-1]):
                return True
        elif "/" in pat_.strip("/"):                             # a path relative to the top level
            if fnmatch.fnmatch(rel_, pat_.lstrip("/")):
                return True
        elif any(fnmatch.fnmatch(x_, pat_.lstrip("/")) for x_ in parts_):
            return True
    return False


def release_tree(exclude):
    """sha256 of every file of the checkout (the .git directory, files the repository ignores, and the record and output of
    the replay itself excluded): the file-level mapping between the commit the replay was recorded on and any later
    checkout (Version 5)."""
    tree_ = {}
    ign_ = gitignored()
    for dir_, subdirs, names_ in os.walk(ROOT):
        subdirs[:] = sorted(d_ for d_ in subdirs if d_ not in (".git", "__pycache__", ".venv"))
        for n_ in sorted(names_):
            rel_ = os.path.relpath(os.path.join(dir_, n_), ROOT).replace(os.sep, "/")
            if n_ in (".DS_Store",) or n_.endswith(".pyc") or rel_ in exclude or is_ignored(rel_, ign_):
                continue
            tree_[rel_] = sha256(os.path.join(dir_, n_))
    return tree_


n_tree = 0
rec_rel = os.path.relpath(rec_path, ROOT).replace(os.sep, "/") if rec_path else None
REPLAY_OWN = {rec_rel, "anc/verification-output.txt"}          # written by and after the recorded replay
if rec_path and os.path.exists(rec_path) and not WRITE_RECORD:
    rec_ = json.load(open(rec_path, encoding="utf-8"))
    if "tree" in rec_:
        here_ = release_tree(REPLAY_OWN)
        diff_t = sorted(p_ for p_, h_ in rec_["tree"].items() if here_.get(p_) != h_)
        extra_t = sorted(p_ for p_ in here_ if p_ not in rec_["tree"])
        n_tree = len(rec_["tree"]) - len(diff_t)
        check("recorded replay: file-level mapping", not diff_t, "files of the replayed commit that differ or are missing here: %s" % diff_t[:10])
        print("   file-level mapping: %d files of the replayed commit %s, every one identical here; files here that the replayed commit did "
              "not have: %s" % (len(rec_["tree"]), (rec_.get("commit") or "")[:12], ", ".join(extra_t) or "none"))
    else:
        check("recorded replay: file-level mapping", False, "the record has no file-level mapping")
    same_ = rec_.get("files") == file_hashes
    check("recorded replay", rec_.get("outcome") == "OK" and same_ and bool(rec_.get("commit")) and rec_.get("revision") == manifest["revision"], "the record is not for these files" if not same_ else "the recorded replay failed")
    print("   recorded replay of revision %s: commit %s, %s, Python %s; outcome %s; run on %s files as these" % (
        rev_files, rec_.get("commit"), rec_.get("utc"), rec_.get("python"), rec_.get("outcome"), "the same" if same_ else "DIFFERENT"))
elif rec_path and not WRITE_RECORD:
    check("recorded replay", False, "generate the revision-specific record from the tagged commit with --record")

counts = dict(predicted_slopes=n_slope, measured_slopes=n_meas, melting_curves=n_rise, bulk_moduli=n_kt, common_pressures=n_cp,
              volume_closure_values=n_vol, volume_melting_pressures=n_volp, volume_no_state=n_none, volume_derived=n_der,
              out_of_sample=n_blind, statistics_values=n_leaves[0], tables=1, manuscript_numbers=n_numbers, anchor_dKdf=n_anchor,
              root_scans=n_scan, literature_comparisons=n_lit, headline_statistics=n_head, claims=n_claims, submission_fields=n_text, manifest_files=len(file_hashes),
              eligibility_records=n_elig, synthetic_records=n_syn, f_reporting=n_rep, fresh_run_files=n_fresh)
if manifest:
    for k_, exp_ in manifest["checks"].items():
        check("required check " + k_, counts.get(k_, 0) == exp_, "%d run, %d required" % (counts.get(k_, 0), exp_))
    missing_kinds = sorted(set(counts) - set(manifest["checks"]))
    check("manifest check list", not missing_kinds, "kinds of check not in the manifest: %s" % missing_kinds)
    print("   required checks: %d kinds, every one run the required number of times" % len(manifest["checks"])
          if not any(f_.startswith("required check") for f_ in failures) else "   required checks: SOME SKIPPED")

# ======================================================================================================
print("\nSummary")
print("   predicted slopes recomputed: %d, largest relative deviation %.1e (tolerance %.0e)" % (n_slope, max_slope, TOL_SLOPE))
print("   measured slopes recomputed from the correlations: %d, largest relative deviation %.1e" % (n_meas, max_meas))
print("   melting curves recomputed: %d, largest deviation of the rise error %.4f percentage points (adiabat rule %.3f)" % (
    n_rise, 100 * max_rise, 100 * max_rise_ad))
print("   out-of-sample points recomputed: %d, largest relative deviation of the melting temperature %.1e" % (n_blind, max_blind))
print("   bulk moduli of the crystal at the selected root: %d, largest relative deviation %.1e" % (n_kt, max_kt))
print("   melting temperatures at 100 and 500 MPa: %d, largest relative deviation %.1e" % (n_cp, max_cp))
print("   closure values of the independent volume evidence: %d volumes (largest relative deviation %.1e), %d melting pressures (%.1e), "
      "%d state(s) without a zero-pressure crystal, %d results derived from them" % (n_vol, max_vol, n_volp, max_volp, n_none, n_der))
c = recomputed_S["slope"]["all"]["closure"]
k = recomputed_S["curves"]["all"]
print("   headline: n = %d, geometric-mean ratio %.3f, r.m.s. log deviation %.3f, %d within 15 %%; median rise error %.1f %% (n = %d)" % (
    c["n"], c["gm"], c["rms_log"], c["within15"], k["closure_median_abs_pct"], k["n"]))
print("   run time %.1f s" % (time.time() - t_start))
if not failures and WRITE_MANIFEST:
    S_ = recomputed_S
    man_ = dict(
        about="Manifest of this revision for anc/verify.py: the substances of each cohort, every input and result file the replay "
              "reads with its sha256, and the number of checks of each kind that must run. Written by 'python anc/verify.py "
              "--write-manifest' at the release; a replay fails if a file differs or a required check is skipped.",
        revision=dict(manuscript=version_line.split(",")[0], files=sub_["version"], certxiv=sub_["published"]["id"],
                      certxiv_version=sub_.get("certxiv_version", "")),
        substances=cohorts,
        files=file_hashes, checks=counts)
    json.dump(man_, open(MAN_PATH, "w", encoding="utf-8"), indent=1)
    print("\nwrote anc/manifest.json (%d files, %d kinds of check)" % (len(file_hashes), len(counts)))
if not failures and WRITE_RECORD and rec_path:
    json.dump(dict(revision=manifest["revision"], commit=commit, utc=time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()),
                   python=platform.python_version(), platform=platform.platform(), outcome="OK", counts=counts, files=file_hashes,
                   tree=release_tree(REPLAY_OWN), run_time_s=round(time.time() - t_start, 1)), open(rec_path, "w", encoding="utf-8"), indent=1)
    print("\nwrote %s" % os.path.relpath(rec_path, ROOT))
if failures:
    print("\n[FAIL] %d check(s) failed:" % len(failures))
    for f_ in failures[:40]:
        print("   - " + f_)
    sys.exit(1)
print("\n[OK] melting-on-the-liquids-line: independent pure-Python replay reproduces Table 1 (%d predicted and %d measured slopes, "
      "ice Ih and methanol regression checks), Table 2 (%d curves), %d crystal bulk moduli, %d melting temperatures at common pressures, "
      "%d closure values of Table 10 (and %d state without a zero-pressure crystal) with %d results derived from them, the out-of-sample "
      "points (%d), all %d summary statistics and every number in the manuscript." % (
          n_slope, n_meas, n_rise, n_kt, n_cp, n_vol, n_none, n_der, n_blind, n_leaves[0]))
