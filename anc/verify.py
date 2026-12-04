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
        check(name + " measured slope, Versions 1-2", close(fl.melt_slope_forward(), fnum(r["slope_exp_forward"]), rel=1e-9))
        check(name + " consistency screen", int(clo["betaV"] / ms < 1) == int(fnum(r["screen_ok"])))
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


if vol_committed:
    for x in vol_committed["rows"]:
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
print("   bulk moduli of the crystal at the selected root: %d, largest relative deviation %.1e" % (n_kt, max_kt))
print("   melting temperatures at 100 and 500 MPa: %d, largest relative deviation %.1e" % (n_cp, max_cp))
print("   closure values of the independent volume evidence: %d volumes (largest relative deviation %.1e), %d melting pressures (%.1e), "
      "%d state(s) without a zero-pressure crystal, %d results derived from them" % (n_vol, max_vol, n_volp, max_volp, n_none, n_der))
c = recomputed_S["slope"]["all"]["closure"]
k = recomputed_S["curves"]["all"]
print("   headline: n = %d, geometric-mean ratio %.3f, r.m.s. log deviation %.3f, %d within 15 %%; median rise error %.1f %% (n = %d)" % (
    c["n"], c["gm"], c["rms_log"], c["within15"], k["closure_median_abs_pct"], k["n"]))
print("   run time %.1f s" % (time.time() - t_start))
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
