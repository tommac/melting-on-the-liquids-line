"""Markdown tables for the paper (Version 3), generated from results/ and data/.

Tables 1-6 as in Version 2 (Table 1 now also gives the disposition of every eligible substance, Table 2 the two
curves with the closure's initial slope and the effect of the crystal's degrees of freedom); Tables 7-13 are new in
Version 3: measured slopes of Versions 1-2 and 3 side by side (7, 8), roots of Eq. (7) and the predicted coexistence
branches (9), independent volume evidence (10), errors at common pressures (11), and the sensitivity of the
uncertainty budget (12, 13).

Pure standard library, so that anc/verify.py can re-create the tables in a sandbox without numpy.
Citations are written as pandoc keys ([@key]) and resolved by paper/build.py.
Run from the repository root:   python analysis/make_tables.py
"""
import csv
import json
import math
import os


def f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def fin(*v):
    return all(math.isfinite(x) for x in v)


rows = list(csv.DictReader(open("results/triple_point.csv")))
inputs = {r["name"]: r for r in csv.DictReader(open("data/fusion_inputs.csv"))}
try:
    msrc = {r["name"]: r for r in csv.DictReader(open("data/melting_sources.csv"))}
except FileNotFoundError:
    msrc = {}
S = json.load(open("results/statistics.json"))
CLS = S["classes"]

DISP = {"CarbonMonoxide": "Carbon monoxide", "CycloHexane": "Cyclohexane", "CarbonDioxide": "Carbon dioxide", "n-Propane": "Propane",
        "SulfurHexafluoride": "Sulfur hexafluoride", "NitrousOxide": "Nitrous oxide", "CarbonylSulfide": "Carbonyl sulfide",
        "HydrogenSulfide": "Hydrogen sulfide", "EthylBenzene": "Ethylbenzene", "IsoButene": "Isobutene", "EthyleneOxide": "Ethylene oxide",
        "Dichloroethane": "1,2-Dichloroethane", "VinylChloride": "Vinyl chloride", "IsoButane": "Isobutane", "HydrogenChloride": "Hydrogen chloride",
        "DimethylEther": "Dimethyl ether", "n-Perfluorohexane": "Perfluorohexane", "n-Perfluorobutane": "Perfluorobutane"}
# Original publications behind the CoolProp keys (keys of paper/references.bib).
CITE = {"Tegeler-JPCRD-1999": "Tegeler1999", "Span-JPCRD-2000": "Span2000", "Span-JPCRD-1996": "Span1996", "Setzmann-JPCRD-1991": "Setzmann1991",
        "Buecker-JPCRD-2006": "Buecker2006a", "Buecker-JPCRD-2006B": "Buecker2006b", "Lemmon-JCED-2006": "Lemmon2006",
        "Lemmon-JCED-2009": "Lemmon2009", "Smukala-JPCRD-2000": "Smukala2000", "Zhou-JPCRD-2014": "Zhou2014",
        "Schroeder-JPCRD-2014": "Schroeder2014", "Schmidt-FPE-1985,Stewart-JPCRD-1991": "Schmidt1985; @Stewart1991",
        "deReuck-BOOK-1993": "deReuck1993", "deReuck-BOOK-1990": "deReuck1990", "Leachman-JPCRD-2009": "Leachman2009",
        "Wagner-JPCRD-2002": "Wagner2002", "Thol-HTHP-2012": "Thol2012", "Abramson-HPR-2011": "Abramson2011",
        "Barreiros-JCT-1982": "Barreiros1982", "Michels-PHYSICA-1962": "Michels1962", "Penoncello-IJT-1995": "Penoncello1995",
        "Reeves-JCP-1964": "Reeves1964", "Sun-BBPC-1988": "Sun1988", "Younglove-NIST-1982": "Younglove1982",
        "Datchi-PRB-2000": "Datchi2000", "IAPWS-Melting-2011": "IAPWS2011",
        "Gedanitz-JCED-2015": "Gedanitz2015", "Thol-CES-2015": "Thol2015", "Thol-JCED-2018-HCl": "Thol2018", "Marx-BOOK-1992": "Marx1992",
        "Gao-JPCRD-2023": "Gao2023", "Thol-MP-2017-Dichloroethane": "Thol2017", "Beckmueller-JPCRD-2022-octane": "Beckmueller2022",
        "Aleksandrov-TE-2011": "Aleksandrov2011"}
UNPUBLISHED = {"Thol-JPCRD-2019-Neon": "unpublished (Thol *et al.*), as distributed with CoolProp [@Bell2014]",
               "Thol-FPE-2019-alkanes-pentane": "unpublished (Thol *et al.*), as distributed with CoolProp [@Bell2014]",
               "Lemmon-PROPYLENE-2013": "unpublished (Lemmon *et al.*), as distributed with CoolProp [@Bell2014]",
               "Bell-NeonMelting-2026": "unpublished (Bell), as distributed with CoolProp [@Bell2014]"}


def d(n):
    return DISP.get(n, n)


def cite(key):
    if key in UNPUBLISHED:
        return UNPUBLISHED[key]
    if key in CITE:
        return f"[@{CITE[key]}]"
    first = key.split(",")[0]                      # several keys (paper, corrigendum, thesis): cite the paper
    return f"[@{CITE[first]}]" if first in CITE else key


def pct(v, signed=False, k=1):
    if not math.isfinite(v):
        return "—"
    return f"{v*100:+.0f}" if signed else f"{v*100:.{k}f}"


def num(v, k=2):
    return "—" if not math.isfinite(v) else f"{v:.{k}f}"


ORDER = ["Neon", "Argon", "Krypton", "Nitrogen", "CarbonMonoxide", "Oxygen", "Fluorine", "Methane", "CarbonDioxide", "CycloHexane",
         "Ethylene", "Ethane", "n-Propane", "Propylene", "n-Butane", "IsoButane", "Isopentane", "n-Pentane", "Methanol", "Ethanol",
         "Hydrogen", "Water"]
out = []

# ---- Table 1: triple-point test ---------------------------------------------------------------------------
test = [r for r in rows if fin(f(r["slope_exp"]))]
test.sort(key=lambda r: ORDER.index(r["name"]))
DSP = S.get("disposition", {}).get("per_substance", {})


def cohorts(name):
    d_ = DSP.get(name, {})
    if d_.get("slope_primary") and d_.get("curve_primary"):
        return "S, C"
    return "S §" if d_.get("slope_primary") else "—"


out.append("**Table 1.** Triple-point test, all " + str(len(test)) + " selected substances that have a melting-pressure correlation. "
           "$\\Delta S_{\\mathrm{fus}}/R$ from calorimetry; $\\gamma$: density-scaling exponent of the liquid at the triple point; "
           "$\\Delta V/V_l$: volume change on melting relative to the liquid volume ('measured' = Clausius–Clapeyron with the measured initial slope, "
           "not a direct density measurement). Slopes $dP/dT$ in MPa/K. *Closure* = Eq. (7); *adiabat* = liquid-only adiabat rule, Corollary 1; "
           "*$R\\ln2$* = Eq. (12). *Class*: provenance of the measured slope (Section 3.3). $p_{\\mathrm{ref}}/p_{\\max}$: pressure of the "
           "reference liquid state relative to the upper pressure limit of the equation of state (values above 1 mean extrapolation). "
           "'Slope measured' is the derivative at $T_t$ of the segment of the melting correlation that coexists with the liquid at the triple point "
           "(Version 3; Table 7 compares it with the values of Versions 1–2). *Cohorts*: S, primary slope cohort (" + str(S["disposition"]["n_slope"]) +
           " substances); C, primary melting-curve cohort (" + str(S["disposition"]["n_curve"]) + "); a dash, excluded for the reason given in the first column.\n")
out.append("| Substance | $T_t$ (K) | $\\Delta S_{\\mathrm{fus}}/R$ | $\\gamma$ | $\\Delta V/V_l$ measured (%) | $\\Delta V/V_l$ closure (%) | slope measured | slope closure | closure / measured | adiabat / measured | $R\\ln2$ / measured | class | $p_{\\mathrm{ref}}/p_{\\max}$ | cohorts |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in test:
    se, sp = f(r["slope_exp"]), f(r["slope_pred"])
    ext = num(f(r["p_ref"]) / f(r["eos_pmax"]), 2) if fin(f(r["p_ref"])) else "—"
    note = ""
    if r["name"] == "Hydrogen":
        note = " (rejected: quantum fluid, $\\gamma<0$)"
    if r["name"] == "Water":
        note = " (rejected: $\\gamma<0$)"
    if r["name"] == "Fluorine":
        note = " (no solution)"
    if r["screen_ok"] == "0" and r["name"] not in ("Water",):
        note = " †"
    if r["Hfus_source"] != "CRC Handbook":
        note += " ‡"
    out.append(f"| {d(r['name'])}{note} | {f(r['Tt']):.2f} | {f(r['dS_R']):.2f} | {f(r['gamma_l']):.2f} | {pct(f(r['x_exp']))} | {pct(f(r['x_pred']))} | "
               f"{se/1e6:.2f} | {num(sp/1e6)} | {num(sp/se)} | {num(f(r['slope_L0'])/se)} | {num(f(r['slope_tallon'])/se)} | {(CLS.get(r['name']) or '—')} | {ext} | {cohorts(r['name'])} |")
out.append("")
out.append("† The published correlation fails the consistency screen of Section 3.3 ($\\beta_V/(dP/dT)\\ge1$: the freezing liquid would become less dense as "
           "the pressure rises); it stays in the primary cohorts, and every statistic is also given without it. "
           "§ " + d("n-Butane") + ": " + DSP.get("n-Butane", {}).get("excluded_curve", "") + "; the melting curve is not compared. "
           "‡ Enthalpy of fusion of the crystal phase that coexists with the liquid (phase rule, Section 3.2); with the CRC value as tabulated the ratio is "
           + ", ".join(f"{num(f(r['slope_pred_crc'])/f(r['slope_exp']))} ({d(r['name']).lower()})" for r in test if r["Hfus_source"] != "CRC Handbook" and fin(f(r["slope_pred_crc"]))) + ".")

# ---- Table 2: melting curves ---------------------------------------------------------------------------------
cur = [r for r in rows if fin(f(r["curve_shift_err_cap"]))]
cur.sort(key=lambda r: ORDER.index(r["name"]))
CPS = S["curves"]["all"].get("per_substance", {})


FCH5 = S.get("v5", {}).get("f_change", {}).get("per_substance", {})


def fs_cell(name):
    """Version 5: a change under halved or doubled f is printed only when the changed crystal is stable from the anchor to
    the comparison pressure (analysis/report_rules.py, applied in summary_stats.py to the branch records of Table 16)."""
    cells = []
    for side in ("half", "double"):
        x_ = FCH5[name][side]
        cells.append(f"{x_['value_pct']:+.1f}" if x_["reportable"] else x_["label"])
    return " / ".join(cells)


out.append("\n**Table 2.** Melting curves predicted with no fitted melting-curve parameters, compared with the measured correlations up to the stated cap "
           "(lowest of: 1 GPa, the pressure limit of the equation of state, the end of the first segment of the melting correlation). "
           "*Rise error*: relative error of the predicted melting-point rise $T_m(P_{\\mathrm{cap}})-T_t$. "
           "*Same initial slope*: two curves that start with the closure's slope, Eq. (7), but take no curvature from Eq. (11): a straight line, "
           "and the liquid's adiabat with its rise scaled to that slope (Section 4.3). *$f$ halved / doubled*: change of the predicted melting temperature "
           "at $P_{\\mathrm{cap}}$ when the crystal's degrees of freedom are halved or doubled, in per cent of the predicted rise, given only when the "
           "changed crystal is mechanically stable ($K_T^s>0$) from the anchor to $P_{\\mathrm{cap}}$; otherwise the reason (Table 16): *unstable at $T_t$*, "
           "$K_T^s\\le0$ already at the anchor; *fold*, the branch merges with a second root at the stated temperature above $T_t$. *Mean $|\\Delta T|/T$*: "
           "mean absolute relative deviation of the predicted melting temperature over the range. " + str(len(cur)) + " substances, the primary curve cohort.\n")
out.append("| Substance | $f$ | $T_{\\mathrm{cap}}/T_t$ | $P_{\\mathrm{cap}}$ (MPa) | rise error, closure (%) | rise error, adiabat rule (%) | same initial slope, straight line (%) | "
           "same initial slope, adiabat shape (%) | $f$ halved / doubled (% of rise) | mean $\\lvert\\Delta T\\rvert/T$, closure (%) | class | measured curve |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in cur:
    note = " †" if r["screen_ok"] == "0" else ""
    c_ = CPS.get(r["name"], {})
    out.append(f"| {d(r['name'])}{note} | {int(f(r['f']))} | {f(r['curve_Tcap'])/f(r['Tt']):.2f} | {f(r['curve_Pcap_exp'])/1e6:.0f} | {pct(f(r['curve_shift_err_cap']), True)} | "
               f"{pct(f(r['adiabat_shift_err_cap']), True)} | {pct(c_.get('tangent_cap', float('nan')) / 100, True)} | {pct(c_.get('scaled_cap', float('nan')) / 100, True)} | "
               f"{fs_cell(r['name'])} | {f(r['curve_Terr_mean'])*100:.2f} | {CLS.get(r['name']) or '—'} | {cite(r['melt_ref'])} |")
_lost = S.get("branches", {}).get("f_changed_lost", {})
_ca = S["curves"]["all"]
out.append("")
out.append(f"Rise errors are counted from $T_t$ for both curves; counted from the temperature at which the measured correlation itself passes through $p_t$ "
           f"(Table 7), they change by {_ca['offset_effect_max_pp']:.1f} percentage points for {_ca['offset_effect_max_name']} and by less than "
           f"{max(_ca['offset_effect_others_max_pp'], 0.05):.1f} for every other substance."
           + " Version 4 printed changes under doubled $f$ for " + S["v5"]["f_change"]["printed_in_v4_but_unstable_text"]
           + ", whose doubled-$f$ crystals are unstable at the anchor; Version 5 prints the reason instead.")

# ---- Table 3: predictions ------------------------------------------------------------------------------------
P = S["predictions"]
pred = [r for r in rows if r["name"] in P["tier1"] + P["tier2"]]
pred.sort(key=lambda r: (r["name"] not in P["tier1"], f(r["Tt"])))
out.append("\n**Table 3.** Predictions for substances without a melting-pressure correlation in the data set: volume change on melting and initial "
           "pressure coefficient of the melting temperature. Only substances whose reference liquid state lies inside the stated range of the equation of "
           "state (*tier 1*) or less than a factor of two above its pressure limit (*tier 2*) are listed; the " + str(len(P["tier3"])) +
           " substances that would need a longer extrapolation are in `results/triple_point.csv` and are not offered as predictions. "
           "Benzene and toluene are tested at high pressure in Section 4.4.\n")
out.append("| Substance | tier | $T_t$ (K) | $\\Delta H_{\\mathrm{fus}}$ (kJ/mol) | $\\Delta S_{\\mathrm{fus}}/R$ | predicted $\\Delta V/V_l$ (%) | predicted $dT_m/dP$ (K/MPa) | $p_{\\mathrm{ref}}/p_{\\max}$ | equation of state |")
out.append("|---|---|---|---|---|---|---|---|---|")
for r in pred:
    out.append(f"| {d(r['name'])} | {1 if r['name'] in P['tier1'] else 2} | {f(r['Tt']):.2f} | {f(r['Hfus'])/1e3:.2f} | {f(r['dS_R']):.2f} | {pct(f(r['x_pred']))} | "
               f"{1e6/f(r['slope_pred']):.3f} | {f(r['p_ref'])/f(r['eos_pmax']):.2f} | {cite(r['eos_ref'])} |")

# ---- Table 4: sources of the liquid equations of state and of the measured melting lines ---------------------
try:
    mind = {}
    for r_ in csv.DictReader(open("data/melting_independent.csv")):
        mind.setdefault(r_["name"], []).append(r_)
except FileNotFoundError:
    mind = {}
out.append("\n**Table 4.** Sources. Equation of state of the liquid and melting-pressure correlation of each test substance, as implemented in CoolProp 8.1.0; "
           "what the slope of the correlation at the triple point rests on, with the provenance class of Section 3.3 (A: supported by low-pressure melting data; "
           "B: extrapolated from above 100 MPa; U: not established); and independent determinations of the initial slope $dP/dT$ in MPa/K "
           "(the value used in this work is in Table 1). $p_{\\max}$ is the pressure limit stored in CoolProp."
           + ((" For methanol (class U) the standard uncertainty assigned to the measured slope, %.0f %%, is the larger of the %.0f %% change of "
               "the slope of its correlation within 0.4 K of the triple point and the %.1f %% deviation of its independent value (Section 4.6)."
               % (S["v5"]["methanol_u"]["used_pct"], S["v5"]["methanol_u"]["curvature_pct"], S["v5"]["methanol_u"]["independent_rms_pct"]))
              if S.get("v5", {}).get("methanol_u") else "") + "\n")
out.append("| Substance | equation of state | $p_{\\max}$ (MPa) | melting-pressure correlation | form | what the slope at the triple point rests on | class | independent slopes (MPa/K) |")
out.append("|---|---|---|---|---|---|---|---|")
for r in test:
    m = msrc.get(r["name"], {})
    basis = m.get("basis", "")
    if m.get("basis_sources"):
        basis += " [" + "; ".join("@" + k for k in m["basis_sources"].split(";")) + "]"
    ind = "; ".join(f"{f(v['slope']):.2f} [@{v['source']}]" for v in mind.get(r["name"], [])) or "—"
    cls = (CLS.get(r["name"]) or "—") + (" †" if r["screen_ok"] == "0" and r["name"] != "Water" else "")
    out.append(f"| {d(r['name'])} | {cite(r['eos_ref'])} | {f(r['eos_pmax'])/1e6:.0f} | {cite(r['melt_ref'])} | {m.get('form_text', r.get('melt_form', ''))} | {basis} | {cls} | {ind} |")

# ---- Table 5: calorimetric inputs ---------------------------------------------------------------------------------
try:
    indep = {r["name"]: r for r in csv.DictReader(open("data/fusion_independent.csv"))}
except FileNotFoundError:
    indep = {}
out.append("\n**Table 5.** Calorimetric input of the test substances and of the two aromatics of Section 4.4: CRC value, the value used, and independent "
           "determinations of the same quantity. For organic compounds these are the entries of the NIST Chemistry WebBook [@NISTWebBook] (number and range); "
           "the WebBook has no condensed-phase tables for the elements and small inorganic molecules, for which one independent value from the literature is given. "
           "The last columns give the nearest solid–solid transition below the triple point and the outcome of the phase rule of Section 3.2; "
           "“none” means that the solid is known to have no such transition at low pressure, a dash that the source consulted lists none.\n")
out.append("| Substance | CRC $\\Delta H_{\\mathrm{fus}}$ (kJ/mol) | used (kJ/mol) | independent determinations (kJ/mol) | nearest solid–solid transition below $T_t$ | outcome of the phase rule |")
out.append("|---|---|---|---|---|---|")
for name in [r["name"] for r in test] + ["Benzene", "Toluene"]:
    i_ = inputs[name]
    a = indep.get(name, {})
    if i_["nist_n"] not in ("", "0"):
        lo, hi = f(i_["nist_min"]) / 1e3, f(i_["nist_max"]) / 1e3
        ind = f"WebBook, {i_['nist_n']} entries: {lo:.3f}–{hi:.3f}" if i_["nist_n"] != "1" else f"WebBook, 1 entry: {lo:.3f}"
    elif a.get("Hfus_alt"):
        ind = f"{f(a['Hfus_alt'])/1e3:.3f} [@{a['source']}]"
    else:
        ind = "—"
    if i_["ss_all"]:
        first = i_["ss_all"].split("; ")[0]
        m_ = __import__("re").match(r"([\d.]+) kJ/mol at ([\d.]+) K", first)
        ss = f"{f(m_.group(2)):.2f} K ({f(m_.group(1)):.2f} kJ/mol), WebBook" if m_ else first
    elif a.get("transition_T"):
        ss = f"{f(a['transition_T']):.1f} K [@{a['transition_source']}]"
    elif a.get("transition_note", "").startswith("no solid"):
        ss = "none"
    else:
        ss = "—"
    out.append(f"| {d(name)} | {f(i_['Hfus_crc'])/1e3:.3f} | {f(i_['Hfus'])/1e3:.3f} | {ind} | {ss} | {i_['phase_rule']} |")

# ---- Table 6: exploratory curvature variant, every substance -------------------------------------------------------
solved = [r for r in test if fin(f(r["slope_pred"]))]
out.append("\n**Table 6.** Exploratory variant, reported for every substance of the slope test: the line is continued quadratically with the liquid's own "
           "isochoric curvature $(\\partial\\gamma/\\partial U)_\\rho$ at the reference state. Ratios of predicted to measured initial slope.\n")
out.append("| Substance | linear closure (Eq. 7) | quadratic variant | change |")
out.append("|---|---|---|---|")
for r in solved:
    a, b = f(r["slope_pred"]) / f(r["slope_exp"]), f(r["slope_pred_quad"]) / f(r["slope_exp"])
    verdict = "—" if not fin(b) else ("closer" if abs(math.log(b)) < abs(math.log(a)) - 0.005 else ("further" if abs(math.log(b)) > abs(math.log(a)) + 0.005 else "same"))
    out.append(f"| {d(r['name'])} | {num(a)} | {num(b)} | {verdict} |")

# =====================================================================================================================
# Version 3
# =====================================================================================================================
BM = S["benchmark"]
BPS = BM["per_substance"]


def sg(v, k=1):
    return "—" if not (isinstance(v, (int, float)) and math.isfinite(v)) else f"{v:+.{k}f}"


def n2(v, k=2):
    return "—" if not (isinstance(v, (int, float)) and math.isfinite(v)) else f"{v:.{k}f}"


# ---- Table 7: measured slopes of Versions 1-2 and Version 3 -----------------------------------------------------------
out.append("\n**Table 7.** Measured initial slopes of the melting line for all " + str(len(BPS)) + " eligible substances: Versions 1–2 (forward difference "
           "of the first segment that contains the temperature, between $1.001\\,T_t$ and $1.003\\,T_t$) and Version 3 (analytic derivative at $T_t$ "
           "of the segment whose pressure at $T_t$ is closest to $p_t$, i.e. of the crystal that coexists with the liquid, taken on the side of $T_t$ on "
           "which that segment is defined). $\\Delta V/V_l$ is the volume change on melting that each slope implies through Eq. (1) with the calorimetric "
           "enthalpy of fusion. *Closure / measured*: ratio of the closure's slope, which is the same in all versions, to each measured slope. "
           "*Offset*: temperature at which the selected segment itself passes through $p_t$, minus $T_t$. Slopes in MPa/K.\n")
out.append("| Substance | segments | segment used | offset (K) | slope, Versions 1–2 | slope, Version 3 | change (%) | $\\Delta V/V_l$, Versions 1–2 (%) | "
           "$\\Delta V/V_l$, Version 3 (%) | closure / measured, Versions 1–2 | closure / measured, Version 3 |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|")
for name in [n for n in ORDER if n in BPS]:
    b_ = BPS[name]
    used = f"{int(b_['segment']) + 1}, {'below' if b_['side'] < 0 else 'above'} $T_t$" + (" (ice Ih)" if name == "Water" else "")
    off = b_["T_star_minus_Tt"]
    out.append(f"| {d(name)} | {int(b_['n_segments'])} | {used} | {('%.3f' % off) if abs(off) >= 5e-4 else '0.000'} | {b_['slope_old']:.3f} | {b_['slope_new']:.3f} | "
               f"{sg(b_['change_pct'])} | {n2(b_['x_old_pct'], 1)} | {n2(b_['x_new_pct'], 1)} | {n2(b_.get('ratio_old', float('nan')))} | {n2(b_.get('ratio_new', float('nan')))} |")
_hy = BPS.get("Hydrogen", {})
out.append("")
out.append("Water: the forward difference of Versions 1–2 differentiated the ice VI segment, which starts at the triple point; the ice Ih segment gives a "
           "negative slope that agrees with the Clausius–Clapeyron value from the enthalpy of fusion and the density of ice Ih within 0.1 % (regression check "
           "of `anc/verify.py`). Methanol: the correlation is a polynomial in $T/T_0-1$ whose slope at $T_0$ is $p_0a_1/T_0$; the forward difference "
           "included the curvature of the higher terms. "
           + (f"Hydrogen: the correlation does not pass through the triple point of the equation of state (it gives {_hy['p_corr_at_Tt_MPa']:.1f} MPa at $T_t$); "
              "the slope is listed for completeness, and hydrogen is outside the domain of the theory." if _hy else ""))

# ---- Table 8: summary statistics, Versions 1-2 and Version 3 -------------------------------------------------------------
COH = {"all": "primary cohort", "screened": "without isobutane", "class_A": "class A", "class_B": "class B"}
MOD = {"closure": "closure, Eq. (7)", "adiabat_rule": "adiabat rule", "Rln2_rule": "$R\\ln2$ rule, Eq. (12)"}
out.append("\n**Table 8.** Summary statistics of the slope test with the measured slopes of Versions 1–2 and of Version 3, for the primary cohort and "
           "the sensitivity subsets. *Geometric mean*: of predicted / measured; *r.m.s.*: root mean square of its logarithm; *median*: median absolute "
           "deviation in per cent; *±15 %*: number within ±15 %. $n$ of the two baselines is larger by one because they need no root of Eq. (7) and so "
           "include fluorine. Below the table: the standard uncertainty assigned to the measured slopes and the method-of-moments estimate of the "
           "scatter attributable to the closure (Section 4.6), with both sets of slopes.\n")
out.append("| cohort | prediction | $n$ | geometric mean, V1–2 | geometric mean, V3 | r.m.s., V1–2 | r.m.s., V3 | median (%), V1–2 | median (%), V3 | ±15 %, V1–2 | ±15 %, V3 |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|")
for ck, cl in COH.items():
    if ck not in BM["stats"]:
        continue
    for mk, ml in MOD.items():
        o_, n_ = BM["stats"][ck]["old"].get(mk), BM["stats"][ck]["new"].get(mk)
        if not o_ or not n_:
            continue
        out.append(f"| {cl} | {ml} | {n_['n']} | {o_['gm']:.3f} | {n_['gm']:.3f} | {o_['rms_log']:.3f} | {n_['rms_log']:.3f} | "
                   f"{o_['median_abs_pct']:.1f} | {n_['median_abs_pct']:.1f} | {o_['within15']} | {n_['within15']} |")
out.append("")
out.append(f"Standard uncertainty of the measured slopes, class A: {BM['u_meas_A_pct']['old']:.1f} % (V1–2), {BM['u_meas_A_pct']['new']:.1f} % (V3); class B: "
           f"{BM['u_meas_B_pct']['old']:.1f} %, {BM['u_meas_B_pct']['new']:.1f} %. Scatter attributable to the closure, all substances: "
           f"{BM['model_scatter_all_pct']['old']:.1f} %, {BM['model_scatter_all_pct']['new']:.1f} %; class A: {BM['model_scatter_class_A_pct']['old']:.1f} %, "
           f"{BM['model_scatter_class_A_pct']['new']:.1f} %. Slopes that changed by more than 1 %: "
           + ", ".join(f"{d(n).lower()} ({BPS[n]['change_pct']:+.1f} %)" for n in BM["changed_more_than_1pct"]) +
           f", and water (sign); every other slope changed by less than {BM['max_abs_change_other_pct']:.1f} %.")

# ---- Table 9: roots of Eq. (7) and the predicted coexistence branches -----------------------------------------------------
RT_ = S["roots"]
BR = S.get("branches", {}).get("per_substance", {})
ROOTS = RT_.get("per_substance", {})
ADEND = RT_.get("adiabat_end", {})
out.append("\n**Table 9.** Roots of Eq. (7) and the coexistence branches of Eq. (11). *Roots*: every solution of Eq. (7) on the tabulated adiabat "
           "(densities up to $1.8\\rho_l$ or the end given in the next column), as $\\rho_s/\\rho_l$ with the isothermal bulk modulus "
           "$K_T^s=(\\partial p/\\partial\\ln\\rho)_T$ of the crystal of Eq. (11) at $T_t$ in parentheses; the first is the selected root. *Residual*: "
           "largest $|F|/RT_t$ at the roots, where $F$ is the difference of the two sides of Eq. (7). $K_T^l$: liquid at the triple point. "
           "$p_{\\mathrm{ref}}/p_{\\max}$, $T_{\\mathrm{ref}}/T_{\\max}$: reference state of the selected root relative to the limits of the equation of state. "
           "*Along the branch*: smallest ratio $K_T^s/K_T^l$ of the coexisting phases over the compared range of Table 2, and where the branch was "
           "followed to (to three times the compared temperature rise) and why it ends there.\n")
out.append("| Substance | roots: $\\rho_s/\\rho_l$ ($K_T^s$, GPa) | residual | $K_T^l$ (GPa) | $p_{\\mathrm{ref}}/p_{\\max}$ | $T_{\\mathrm{ref}}/T_{\\max}$ | "
           "adiabat followed to $\\rho/\\rho_l$ | along the branch: min $K_T^s/K_T^l$ | branch followed to: $P$ (MPa), $T/T_t$ |")
out.append("|---|---|---|---|---|---|---|---|---|")
for name in [n for n in ORDER if n in ROOTS or n in ADEND]:
    rr = ROOTS.get(name, [])
    ae = ADEND.get(name, {})
    aecell = f"{ae.get('ratio', float('nan')):.3f}" + ("" if ae.get("reason") == "requested end of the table" else f" ({ae.get('reason', '')})")
    if not rr:
        out.append(f"| {d(name)} | no root | — | — | — | — | {aecell} | — | — |")
        continue
    sel = [q for q in rr if q["selected"]] + [q for q in rr if not q["selected"]]
    rts = "; ".join(f"{q['rho_ratio']:.3f} ({q['KT_crystal_GPa']:.2f})" for q in sel)
    resid = max(abs(q["residual"]) for q in rr)
    b_ = BR.get(name)
    if b_:
        endtxt = {"continues": "continues", "end of the tabulated adiabat": "end of tabulated adiabat (numerical)"}.get(b_["end_reason"], b_["end_reason"])
        brc = f"{b_['KT_ratio_min_in_range']:.2f}"
        bend = f"{b_['end_p_MPa']:.0f}, {b_['end_T_over_Tt']:.2f}, {endtxt}"
    else:
        brc, bend = "—", "not compared"
    q0 = sel[0]
    rtxt = "<1e-15" if resid < 1e-15 else f"{resid:.0e}"           # an exact zero is below the arithmetic's resolution
    out.append(f"| {d(name)} | {rts} | {rtxt} | {q0['KT_liquid_GPa']:.2f} | {q0['p_ref_over_pmax']:.2f} | {q0['T_ref_over_Tmax']:.2f} | {aecell} | {brc} | {bend} |")

# ---- Table 10: independent volume evidence ---------------------------------------------------------------------------------
VE = S.get("volume_evidence", {})
if VE:
    VR, PP, IB = VE["rows"], VE["propane"], VE["isobutane"]

    CLASS = {"direct, near the triple point": "direct", "off-anchor": "off-anchor", "volume change at the triple point": "$\\Delta v$ at $T_t$",
             "no volume from the model": "no model volume"}

    co2 = VR["CO2-C60"]
    Hco2 = f(next(r for r in rows if r["name"] == "CarbonDioxide")["Hfus"])
    CX = VE.get("crystal", {})
    out.append("\n**Table 10.** Independent evidence on the volume change on melting, $\\Delta v$, and on the molar volume of the crystal, $v_s$, "
               "in cm³/mol: one row for each record of `data/volume_evidence.csv` (*ID*), in the order of the file, followed by the three records added in Version 5 "
               "(`data/volume_evidence_v5.csv`), all generated from the same per-state "
               "records as the summaries of Section 4.2 and Table 17. States at $T_t$ are at the triple-point pressure unless noted. *Reported*: the published value, or the molar volume converted from it. *From a melting slope?*: whether the value was "
               "itself obtained from the slope of a melting curve by Eq. (1). *Closure*: the same quantity for the closure, from Eq. (7) at the triple "
               "point or, for a crystal volume elsewhere, for the crystal of Eq. (11) at the state of the measurement (at zero pressure, or on the "
               "closure's own predicted melting line at the stated temperature); *none*: the crystal has no zero-pressure state at that temperature. "
               "*Eq. (1)*: the volume change, or the crystal volume at the triple point, that the measured slope of Table 1 implies with the enthalpy "
               "of fusion of Table 5. Values marked † were compiled for the second paper of this project [@Maciejewski2026b] from the publications "
               "cited and are used as given there; where a cell or a fit is quoted, it reproduces the value used within its stated uncertainty. "
               "Isobutane: no measurement was found; the last two columns give what the two explanations of its residual predict.\n")
    V4V = S.get("v4", {}).get("volume", {})
    if V4V:
        out.append("*Eligibility (Versions 4 and 5).* A value enters the summaries of Section 4.2 only if it passes all of the following rules. They "
                   "were written for Version 4, after the Version 3 values were known, so they are retrospective; they are unchanged since, and are "
                   "applied mechanically (`analysis/eligibility.py`, and separately in the replay) to the attributes recorded for each value in "
                   "`data/volume_evidence.csv`: " + "; ".join(f"({r_['name']}) {r_['text']}" for r_ in V4V["rules"]) + ". The column *eligible* "
                   "gives the rules a value fails. *Comparison*: *direct*, at the triple point or at zero pressure within "
                   f"{100 * V4V['near_fraction']:.0f} % of $T_t$; *off-anchor*, at the state of the measurement elsewhere; $\\Delta v$ at $T_t$; or "
                   "*no model volume*, where the crystal of Eq. (11) has no state at the measured temperature and pressure. A ± gives the "
                   "uncertainty stated by the source or derived from its stated e.s.d.s (for the two neutron fits the e.s.d.s are taken as "
                   "uncorrelated, an upper bound); values without one have none in our record.\n")
    # Version 5: one row per record of data/volume_evidence.csv, in the order of the file, generated from the per-state records
    # of analysis/volume_evidence.py; every record id must appear exactly once.
    A72 = "zero-pressure volume of a measured isotherm (piston displacement), normalised to X-ray data [@Anderson1972] †; no"
    K09 = "sample of known mass in a cell of known volume [@Konstantinov2009]"
    METH = {
        "N2-GM57": ("Nitrogen", "$\\Delta v$ at $T_t$", "dilatometry along the melting line to 79 kg/cm², extrapolated to $T_t$ [@GrillyMills1957]; no"),
        "CO2-C60": ("Carbon dioxide", "$\\Delta v$ at $T_t$", "listed with the densities of both phases, 1.178 and 1.501 g/cm³, and the authors' own initial "
                    "slope; how the solid density was obtained is not stated in the abstract, and the full text was not accessible [@Clusius1960b]; not stated"),
        "O2-R78": ("Oxygen", "$\\Delta v$ at $T_t$", "X-ray molar volume of the solid, 23.69 ± 0.05 cm³/mol, extrapolated to $T_t$, with the density of "
                   "the liquid [@Roder1978]; no"),
        "Ne-CP": ("Neon", "$v_s$ at $T_t$", "handbook density 1.444 g/cm³, original measurement not traced; the initial slope of the correlation was fixed "
                  "from it and 335 J/mol by Eq. (1) (Table 4); the slope derives from it"),
        "C3H8-K09-88": ("Propane", "$v_s$ on the melting line, 88 K; pressure not stated (see below)", K09 + "; 88 K is its onset of melting at constant volume; no"),
        "C3H8-K09-94": ("Propane", "$v_s$ on the melting line, 94 K", "a denser sample, as above; no"),
        "C3H8-K09-102": ("Propane", "$v_s$ on the melting line, 102 K", "the densest sample, as above; no"),
        "C3H8-K09-76": ("Propane", "$v_s$ at $p=0$, 76 K", "the 88 K sample where the pressure in the cell falls to zero on cooling [@Konstantinov2009]; no"),
        "C3H8-K09-67": ("Propane", "$v_s$ at $p=0$, 67 K", "the 94 K sample, as above; no"),
        "C3H8-K09-59": ("Propane", "$v_s$ at $p=0$, 59 K", "the 102 K sample, as above; no"),
        "C3H8-K09-tp": ("Propane", "$v_s$ at $T_t$", "the authors' estimate; method not stated [@Konstantinov2009]; no"),
        "C3H8-SL58": ("Propane", "$v_s$ at $p\\approx0$, 77 K", "gas condensed into a calibrated flask [@StewartLaRock1958], as quoted in Ref. [@Konstantinov2009]; no"),
        "C3H8-H21": ("Propane", "$v_s$ at $p=0$, 65 K", "vapour-deposited film, 0.797 ± 0.005 g/cm³; quartz-crystal microbalance and interferometry [@Hudson2021]; no"),
        "C3D8-F26": ("Propane-d$_8$", "$v_s$ at $p=0$, 80 K", "neutron powder diffraction on C$_3$D$_8$, cell volume 366.015 Å³, $Z=4$ [@Fortes2026]; no "
                     "(the closure is for C$_3$H$_8$)"),
        "C3H8-F26": ("Propane", "$v_s$ at $T_t$", "784.62 kg/m³ from Eq. (1) with a re-digitised initial slope, $(dT/dP)_0=9.78\\times10^{-8}$ K/Pa, and "
                     "3500 J/mol [@Fortes2026]; **yes**"),
        "O2-R78-Vs": ("Oxygen", "$v_s$ at $T_t$", "the X-ray value of the row O2-R78 [@Roder1978]; no"),
        "N2-MHB20": ("Nitrogen", "$v_s$ at $p=0$, 63.15 K", "neutron powder diffraction, 36–64 K; the authors' fit $V_{\\rm cell}$ = 86.5 + 0.170 $T$ Å³, "
                     "$Z=2$ [@MaynardCasely2020] †; no"),
        "N2-CDC75": ("Nitrogen", "$v_s$ at $T_t$", "volume of the liquid less a volume change of 2.50 cm³/mol obtained from the melting slope [@Cheng1975] †; **yes**"),
        "CH4-MHB20": ("Methane", "$v_s$ at $p=0$, 80 K", "neutron powder diffraction, 22–80 K; the authors' fit $V_{\\rm cell}$ = 200.2 + 0.03 $T$ + "
                      "0.0015 $T^2$ Å³, $Z=4$ [@MaynardCasely2020] †; no"),
        "CH4-CDC75": ("Methane", "$v_s$ at $T_t$", "as for nitrogen, 2.66 cm³/mol [@Cheng1975] †; **yes**"),
        "CO2-M17-195": ("Carbon dioxide", "$v_s$ at $p=0$, 195 K", "the authors' fit $\\rho$ = 1.72391 − 2.53×10$^{-4}T$ − 2.87×10$^{-6}T^2$ g/cm³ to "
                        "their X-ray densities (80–130 K) and literature densities, 80–195 K [@Mangan2017] †; no"),
        "CO2-M17-150": ("Carbon dioxide", "$v_s$ at $p=0$, 150 K", "the same fit [@Mangan2017] †; no"),
        "C2H4-VNV79": ("Ethylene", "$v_s$ at $p=0$, 85 K", "single-crystal X-ray diffraction, $Z=2$ [@vanNes1979] †; no"),
        "CH3OH-KDB08": ("Methanol", "$v_s$ at $p=0$, 160 K", "single-crystal X-ray diffraction, high-temperature ($\\beta$) phase [@Kirchner2008] †; no"),
        "C2H5OH-J76": ("Ethanol", "$v_s$ at $p=0$, 87 K", "single-crystal X-ray diffraction [@Jonsson1976] †; no"),
        "C6H12-BC23": ("Cyclohexane", "$v_s$ at $p=0$, 255 K", "X-ray diffraction of the plastic phase I, $a$ = 8.712(4) Å [@Bernes2023] †; no"),
        "C6H12-KFAR73": ("Cyclohexane", "$v_s$ at $p=0$, 195 K", "X-ray diffraction of the plastic phase I, $a$ = 8.61(2) Å [@Kahn1973] †; no"),
        "Ar-S73": ("Argon", "$v_s$ at $p=0$, 83.0 K", "X-ray lattice parameter, $a$ = 5.46612 Å [@Schwalbe1973] †; no"),
        "Ar-A72-77": ("Argon", "$v_s$ at $p=0$, 77 K", A72),
        "Ar-A72-60": ("Argon", "$v_s$ at $p=0$, 60 K", A72),
        "Ar-A72-40": ("Argon", "$v_s$ at $p=0$, 40 K", A72),
        "Kr-A72-110": ("Krypton", "$v_s$ at $p=0$, 110 K", A72),
        "Kr-A72-100": ("Krypton", "$v_s$ at $p=0$, 100 K", A72),
        "Kr-A72-80": ("Krypton", "$v_s$ at $p=0$, 80 K", A72),
        "Ne-A72-19p9": ("Neon", "$v_s$ at $p=0$, 19.9 K", A72),
        "Ne-A72-13p5": ("Neon", "$v_s$ at $p=0$, 13.5 K", A72),
        "C5H12-NM64": ("n-Pentane", "$v_s$ at $p=0$, about 128 K", "X-ray diffraction of a crystal grown in a sealed capillary, exposures at 123–133 K; "
                       "$V$ = 545 Å³, $Z=4$ [@NormanMathisen1964]; no"),
        "C5H12-BWB99": ("n-Pentane", "$v_s$ at $p=0$, 90 K", "single-crystal X-ray diffraction, $V$ = 553.00(12) Å³, $Z=4$ [@Boese1999]; no"),
        "C3H6-SL58": ("Propylene", "$v_s$ at $p\\approx0$, 77 K", "gas condensed into a calibrated flask and frozen, 0.806 ± 0.003 g/cm³ "
                      "[@StewartLaRock1958]; no"),
        "C3D6-F26": ("Propylene-d$_6$", "$v_s$ at $p=0$, 85 K", "neutron powder diffraction on C$_3$D$_6$ (96 atom % D), $V$ = 685.569(4) Å³, $Z=8$ "
                     "[@Fortes2026]; no (the closure is for C$_3$H$_6$)"),
        "C3H6-H21": ("Propylene", "$v_s$ at $p=0$, 65 K", "vapour-deposited film, 0.782 ± 0.005 g/cm³; quartz-crystal microbalance and interferometry "
                     "[@Hudson2021]; no"),
    }
    METH.update(S.get("v5", {}).get("table10_methods", {}))
    ids_csv = [e_["id"] for e_ in csv.DictReader(open("data/volume_evidence.csv", encoding="utf-8"))]
    missing_ = [i for i in ids_csv if i not in METH or i not in VR]
    if missing_ or len(set(ids_csv)) != len(ids_csv):
        raise SystemExit("Table 10: records without a row or duplicated: %s" % missing_)

    def ndig(u, default):
        if not math.isfinite(f(u)) or f(u) <= 0:
            return default
        return max(1, min(4, 1 - math.floor(math.log10(f(u)))))

    printed_ids = []
    out.append("| ID | Substance | quantity, state | reported | method [source]; from a melting slope? | phase; isotopologue; preparation | eligible; comparison | closure | closure vs reported (%) | Eq. (1), measured slope |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for id_ in ids_csv:
        x_ = VR[id_]
        sub, qty, meth = METH[id_]
        kr = ndig(x_["u"], 3 if id_ == "N2-GM57" else (1 if id_.startswith("C3H8-K09") or id_ == "C3H8-SL58" else 2))
        k_ = 3 if x_["quantity"] == "dV" else 2
        rep = f"{x_['value']:.{kr}f}" + (f" ± {f(x_['u']):.{kr}f}" if math.isfinite(f(x_["u"])) else "")
        clo = "none" if x_["closure"] is None else f"{x_['closure']:.{k_}f}"
        dev = "—" if x_["closure"] is None else sg(x_["closure_dev_pct"])
        if id_ == "CO2-C60":
            eq1 = f"{x_['from_correlation']:.2f} ({x_['from_correlation'] * 8800.0 / Hco2:.2f} with 8.80 kJ/mol [@Lemmon2026])"
        elif x_["quantity"] == "dV" or x_["state"] == "triple":
            eq1 = f"{x_['from_correlation']:.{k_}f}" if math.isfinite(f(x_.get("from_correlation"))) else "—"
        else:
            eq1 = "—"
        ph = "; ".join(x_.get(field, "") for field in ("phase", "isotopologue", "preparation"))
        el = ("yes" if x_.get("eligible") else "no (" + ", ".join(x_.get("failed_rules", [])) + ")") + "; " + CLASS.get(x_.get("comparison"), "")
        out.append(f"| {id_} | {sub} | {qty} | {rep} | {meth} | {ph} | {el} | {clo} | {dev} | {eq1} |")
        printed_ids.append(id_)
    if sorted(printed_ids) != sorted(ids_csv) or len(printed_ids) != len(set(printed_ids)):
        raise SystemExit("Table 10: every record id must appear exactly once")
    # Version 5: the records of data/volume_evidence_v5.csv, under the same rules, after a separating row
    VEX = S.get("v5", {}).get("volume_ext", {})
    METH5 = {
        "CO2-K82": ("Carbon dioxide", "$v_s$ at $T_t$", "X-ray lattice parameters at 5–195 K extrapolated by the authors to $T_t$ "
                    "[@Krupskii1982], as quoted in NIST IR 8608 [@Lemmon2026]; no"),
        "C3H8-BWB99-30": ("Propane", "$v_s$ at $p=0$, 30 K", "single-crystal X-ray diffraction, $V$ = 364.91 Å³, $Z=4$ [@Boese1999] "
                          "(cell from the structure database; the printed density is a misprint [@Fortes2026]); no"),
        "C4H10-BWB99-90": ("n-Butane", "$v_s$ at $p=0$, 90 K", "single-crystal X-ray diffraction of phase I, 17.6 K below its range of "
                           "stability, $V$ = 239.11 Å³, $Z=2$ [@Boese1999]; no"),
    }
    ids5 = [e_["id"] for e_ in csv.DictReader(open("data/volume_evidence_v5.csv", encoding="utf-8"))] if os.path.exists("data/volume_evidence_v5.csv") else []
    if ids5:
        R5 = VEX.get("rows", {})
        miss5 = [i for i in ids5 if i not in METH5 or i not in R5 or i in printed_ids]
        if miss5 or len(set(ids5)) != len(ids5):
            raise SystemExit("Table 10: Version 5 records without a row or duplicated: %s" % miss5)
        out.append("| *added in Version 5* | | | | three records, in a separate file, under the same rules | | | | | |")
        for id_ in ids5:
            x_ = R5[id_]
            sub, qty, meth = METH5[id_]
            kr = ndig(x_["u"], 2)
            rep = f"{x_['value']:.{kr}f}" + (f" ± {f(x_['u']):.{kr}f}" if math.isfinite(f(x_["u"])) else "")
            clo = "none" if x_["closure"] is None else f"{x_['closure']:.2f}"
            dev = "—" if x_["closure"] is None else sg(x_["closure_dev_pct"])
            eq1 = f"{x_['from_correlation']:.2f}" if x_["state"] == "triple" else "—"
            ph = "; ".join(x_.get(field, "") for field in ("phase", "isotopologue", "preparation"))
            el = ("yes" if x_.get("eligible") else "no (" + ", ".join(x_.get("failed_rules", [])) + ")") + "; " + CLASS.get(x_.get("comparison"), "")
            out.append(f"| {id_} | {sub} | {qty} | {rep} | {meth} | {ph} | {el} | {clo} | {dev} | {eq1} |")
            printed_ids.append(id_)
        if len(printed_ids) != len(set(printed_ids)):
            raise SystemExit("Table 10: every record id must appear exactly once")
    out.append(f"| — | Isobutane | $v_s$ at $T_t$ | none found | — | — | — | {IB['V_closure']:.2f} ({IB['rho_closure']:.3f} g/cm³) | — | "
               f"{IB['V_correlation']:.2f} ({IB['rho_correlation']:.3f} g/cm³) |")
    out.append(f"| — | Isobutane | melting pressure at $T_t+2$ K and $T_t+5$ K, MPa | none found below 114 MPa [@Goodwin1979] | — | — | — | "
               f"{IB['p_closure_plus2K_MPa']:.1f}, {IB['p_closure_plus5K_MPa']:.1f} | — | "
               f"{IB['p_correlation_plus2K_MPa']:.1f}, {IB['p_correlation_plus5K_MPa']:.1f} (the correlation) |")
    out.append("")
    out.append(f"*Propane at 88 K.* The source states no pressure for any sample. At 88 K the melting correlation gives {PP['p_corr_88_MPa']:.1f} MPa, "
               f"a straight line with the re-digitised initial slope of Ref. [@Fortes2026] {PP['p_fortes_88_MPa']:.1f} MPa, and the closure's own melting "
               f"line {PP['p_pred_88_MPa']:.1f} MPa; between these pressures the volume of the closure's crystal changes by {PP['V_88_pressure_effect_pct']:.2f} % "
               f"($K_T^s={PP['KT_closure_GPa']:.1f}$ GPa), so the comparison does not depend on which is used. *Extrapolation to the triple point.* "
               f"A straight line through the three melting onsets gives {PP['K09_melt_linear_tp']:.1f} cm³/mol, one through the three zero-pressure "
               f"states {PP['K09_zero_linear_tp']:.1f} cm³/mol (an expansivity of ${PP['alpha_K09_zero_1e4'] / 10:.1f}\\times10^{{-3}}$ K$^{{-1}}$, against "
               f"${PP['alpha_closure_1e4'] / 10:.2f}\\times10^{{-3}}$ K$^{{-1}}$ for the closure's crystal), and the 88 K value carried along the closure crystal's own expansion and "
               f"compression {PP['k09_88_from_closure_tp']:.1f} cm³/mol; the authors' {VR['C3H8-K09-tp']['value']:.1f} cm³/mol lies in this range. Carried "
               f"to the triple point in the same way, the bulk values (cell and flask) give {PP['bulk_tp_min']:.1f}–{PP['bulk_tp_max']:.1f} cm³/mol and the "
               f"film and diffraction values {PP['film_tp_min']:.1f}–{PP['film_tp_max']:.1f} cm³/mol, against {PP['V_closure_tp']:.2f} for the closure and "
               f"{PP['V_correlation_tp']:.2f} from Eq. (1) with the measured slope.")
    if CX:
        A, C, N, K, ER, M6 = CX["argon"], CX["co2"], CX["neutron"], CX["krypton"], CX["expansion_ratio"], CX["methanol_f6"]
        out.append("")
        out.append(f"*Argon and carbon dioxide.* Carried to the triple point along the closure crystal's own expansion, argon's X-ray volume at "
                   f"83.0 K becomes {A['V_xray_tp']:.2f} cm³/mol, against {A['V_closure_tp']:.2f} for the closure and {A['V_correlation_tp']:.2f} from "
                   f"Eq. (1) with the measured slope; with this crystal volume Eq. (1) gives {A['slope_ratio_with_xray_volume']:.2f} times the measured "
                   f"slope, against {A['slope_ratio_closure']:.2f} for the closure. Carbon dioxide's density at 195 K, the upper end of the authors' fit [@Mangan2017], carried in the same way, "
                   f"gives {C['V_xray_tp']:.2f} cm³/mol and the authors' fit continued to the triple point {C['V_xray_fit_tp']:.2f}, against "
                   f"{C['V_closure_tp']:.2f} for the closure, {C['V_correlation_tp']:.2f} from Eq. (1) and {C['V_clusius_tp']:.2f} from the volume "
                   f"change of Ref. [@Clusius1960b]. With the measured slope, Eq. (1) turns the three measured values into enthalpies of fusion of "
                   f"{C['H_xray']:.2f}, {C['H_xray_fit']:.2f} and {C['H_clusius']:.2f} kJ/mol; the calorimetric value used here is "
                   f"{C['H_calorimetric']:.2f} kJ/mol. *Neutron diffraction.* The two volumes of Ref. [@MaynardCasely2020] lie "
                   f"{N['N2_below_dilatometry_pct']:.1f} % below the dilatometric value for nitrogen [@GrillyMills1957] and "
                   f"{N['CH4_below_CC_pct']:.1f} % below the Clausius–Clapeyron value for methane [@Cheng1975], both carried to the triple point. "
                   f"*Expansion of the closure's crystal.* Between the two temperatures of one source, the closure's crystal volume changes "
                   f"{ER['Argon']:.2f} times as much as the measured one for argon, {ER['Neon']:.1f} times for neon, {ER['Krypton']:.1f} times for "
                   f"krypton, {ER['CarbonDioxide']:.1f} times for carbon dioxide and {ER['n-Propane']:.1f} times for propane, so values carried far "
                   f"to the triple point are reliable for argon only. Krypton's crystal has no zero-pressure state below {K['T_lowest_p0']:.0f} K: "
                   f"at 80 K its largest pressure is −{abs(K['p_max_80_MPa']):.0f} MPa, reached at {K['rho_at_p_max_over_rho_s']:.2f} times its "
                   f"triple-point density. For methanol, the same crystal with six degrees of freedom instead of three gives {M6['V']:.2f} cm³/mol "
                   f"at 160 K ({sg(M6['dev_pct'])} %).")

# ---- Table 11: errors at common pressures --------------------------------------------------------------------------------
CPR = S.get("common_pressures", {})
PK = [k for k in sorted(CPR, key=lambda k: float(k)) if CPR[k].get("n", 0) >= 3]
if PK:
    out.append("\n**Table 11.** Error of the predicted rise of the melting temperature at common pressures, in per cent, for every substance of the "
               "primary curve cohort whose compared range reaches that pressure. The predicted rise is $T_m(P)-T_t$; the measured rise is counted from "
               "the temperature at which the correlation itself passes through $p_t$ (the offset, at most "
               + f"{max(abs(v['T_star_minus_Tt']) for k, v in BPS.items() if k in CPS):.2f}" + " K, is in Table 7; at low pressure it would otherwise dominate the "
               "error). The last rows give the median absolute error, with the number of substances, for the closure and for the three comparisons of Table 2.\n")
    out.append("| Substance | " + " | ".join(f"{float(k):.0f} MPa" for k in PK) + " |")
    out.append("|---|" + "---|" * len(PK))
    for name in [n for n in ORDER if any(n in CPR[k]["per_substance"] for k in PK)]:
        out.append(f"| {d(name)} | " + " | ".join(sg(CPR[k]["per_substance"].get(name, {}).get("closure", float("nan")), 0) for k in PK) + " |")
    for key, lab in (("closure", "median, closure"), ("adiabat", "median, adiabat rule"), ("tangent", "median, straight line, same initial slope"),
                     ("scaled", "median, adiabat shape, same initial slope")):
        out.append(f"| {lab} | " + " | ".join(f"{CPR[k][key + '_median_abs_pct']:.1f} ({CPR[k][key + '_n']})" for k in PK) + " |")

# ---- Table 12: correlations between the liquid inputs --------------------------------------------------------------------
BC = S.get("budget_correlations", {})
if BC.get("grid"):
    ra = sorted({g["rho_betaV_cv"] for g in BC["grid"]})
    rb = sorted({g["rho_gamma_W"] for g in BC["grid"]})
    gd = {(g["rho_betaV_cv"], g["rho_gamma_W"]): g for g in BC["grid"]}
    out.append("\n**Table 12.** Sensitivity of the uncertainty budget to correlations between the errors of the liquid inputs, which the equations of state "
               "do not publish. Rows: correlation coefficient between the errors of $\\beta_V$ and $c_v$, which enter $\\gamma$ through the difference "
               "$\\beta_V-\\rho R$; columns: correlation between the errors of $\\gamma_{\\mathrm{ad}}$ and $W_{\\mathrm{ad}}-W_l$. Each cell gives the median "
               "propagated standard uncertainty of the predicted slope and, after the slash, the method-of-moments estimate of the scatter attributable "
               "to the closure for the primary cohort, both in per cent; the assumed input uncertainties are those of Section 4.6.\n")
    out.append("| $\\rho(\\beta_V,c_v)$ | " + " | ".join(f"$\\rho(\\gamma,W)={b:+.1f}$" for b in rb) + " |")
    out.append("|---|" + "---|" * len(rb))
    for a in ra:
        out.append(f"| {a:+.1f} | " + " | ".join(f"{gd[(a, b)]['u_pred_median_pct']:.1f} / {gd[(a, b)]['s_model_all_pct']:.1f}" for b in rb) + " |")

# ---- Table 13: leave one family or source out ----------------------------------------------------------------------------
LO = S.get("leave_out", {})
if LO:
    allc = S["slope"]["all"]["closure"]
    out.append("\n**Table 13.** Slope statistics of the closure with one family of fluids, or the substances whose measured slopes come from one source, "
               "left out of the primary cohort. *Scatter*: method-of-moments estimate of the scatter attributable to the closure (Section 4.6).\n")
    out.append("| left out | $n$ | geometric mean | r.m.s. log. deviation | median (%) | within ±15 % | scatter (%) |")
    out.append("|---|---|---|---|---|---|---|")
    out.append(f"| none (primary cohort) | {allc['n']} | {allc['gm']:.3f} | {allc['rms_log']:.3f} | {allc['median_abs_pct']:.1f} | {allc['within15']} | "
               f"{S['budget']['model_scatter_all']['s_model_pct']:.1f} |")
    for grp, lab in (("family", ""), ("source", "slopes from ")):
        for k, v in LO.get(grp, {}).items():
            nm = ("[@" + k + "]") if grp == "source" else k
            out.append(f"| {lab}{nm} ({', '.join(d(x).lower() for x in v['left_out'])}) | {v['n']} | {v['gm']:.3f} | {v['rms_log']:.3f} | "
                       f"{v['median_abs_pct']:.1f} | {v['within15']} | {v['s_model_pct']:.1f} |")
    sr = LO.get("substance_range", {})
    if sr:
        out.append("")
        out.append(f"Leaving out one substance at a time gives geometric means of {sr['gm'][0]:.3f}–{sr['gm'][1]:.3f} and r.m.s. logarithmic deviations of "
                   f"{sr['rms_log'][0]:.3f} (without {d(sr['rms_log_min_without']).lower()}) to {sr['rms_log'][1]:.3f} (without {d(sr['rms_log_max_without']).lower()}).")

# =====================================================================================================================
# Version 4: the checks asked for by the review of the paper's v2 (Tables 15-20)
# =====================================================================================================================
V4 = S.get("v4", {})

# ---- Table 15: the crystal of Eq. (11) at the anchor (Proposition 3) -----------------------------------------------------
AN4 = V4.get("anchor", {})
if AN4:
    P4 = AN4["per_substance"]
    out.append("\n**Table 15.** The crystal of Eq. (11) at the selected root of Eq. (7) (Proposition 3). $f$: the assigned number of quadratic "
               "degrees of freedom. $K_T^s$: isothermal bulk modulus of the crystal at $(\\rho_s,T_t)$ from Eq. (11a), with the relative difference "
               "from a central difference of the pressure in $\\ln\\rho$ in parentheses. $dK_T^s/df$: its derivative with $c_1$ and $c_0$ refitted to "
               "the anchor for each $f$, from Eq. (11b), with the relative difference from a central difference in $f$ ($f\\pm0.25$, each crystal "
               "refitted) in parentheses. $f^*$: the $f$ at which $K_T^s$ vanishes, Eq. (11c). $K_T^s$ for $f/2$ and $2f$. $K_T^l$: the liquid at the "
               "triple point. *Other states*: further densities at which the crystal with the assigned $f$ has the pressure $p_t$ at $T_t$, searched "
               "on the whole tabulated adiabat, given as $\\rho/\\rho_l$ (with $K_T^s$ in GPa; chemical potential relative to the anchor, "
               "$\\Delta\\mu/RT_t$).\n")
    out.append("| Substance | $f$ | $K_T^s$ (GPa) | $dK_T^s/df$ (MPa) | $f^*$ | $f^*/f$ | $K_T^s$ for $f/2$, $2f$ (GPa) | $K_T^l$ (GPa) | other states at $(T_t,p_t)$ |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for name in [n for n in ORDER if n in P4]:
        a = P4[name]
        oth = "; ".join(f"{o['rho_ratio']:.3f} ({o['KT_GPa']:.0f}; {o['dmu']:+.2f})" for o in a["other_states"]) or "none"
        out.append(f"| {d(name)} | {a['f']} | {a['KT_GPa']:.3f} ({a['KT_rel_diff']:.0e}) | {1e3 * a['dKdf_GPa']:.1f} ({a['dKdf_rel_diff']:.0e}) | "
                   f"{a['f_star']:.2f} | {a['f_star_over_f']:.2f} | {a['KT_half_GPa']:.3f}, {a['KT_double_GPa']:.3f} | {a['KT_liquid_GPa']:.3f} | {oth} |")

# ---- Table 16: the search for roots of Eq. (7) and the ends of the predicted branches ------------------------------------
SR4, BR4 = V4.get("search", {}), V4.get("branches", {})
if SR4:
    PS4, BC4 = SR4["per_substance"], BR4.get("per_case", {})

    def bend(c):
        if c is None:
            return "not compared"
        r_ = c["reason"]
        pre = "unstable at $T_t$; " if c["KT_anchor_GPa"] <= 0 else ""
        if r_ == "continues":
            txt = "reaches the requested temperature"
        elif r_ == "end of the tabulated adiabat":
            txt = f"search limit: end of the adiabat table, {c['end_above_Tt_K']:.1f} K, {c['end_p_MPa']:.0f} MPa"
        elif r_ == "branch merges with another root":
            txt = f"fold, {c['end_above_Tt_K']:.2f} K, {c['end_p_MPa']:.1f} MPa"
        elif r_ == "crystal mechanically unstable":
            txt = f"$K_T^s\\le0$, {c['end_above_Tt_K']:.2f} K, {c['end_p_MPa']:.1f} MPa"
        else:
            txt = "unresolved solver failure"
        if c["KT_anchor_GPa"] > 0 and c.get("stable_to_cap") == 0 and r_ in ("continues", "end of the tabulated adiabat"):
            txt += "; $K_T^s\\le0$ within the compared range"
        return pre + txt

    out.append("\n**Table 16.** The search for roots of Eq. (7) at the triple point and the ends of the predicted coexistence branches. "
               f"*Searched*: the interval of $\\rho/\\rho_l$ (from {SR4['lo']:.3f} to the end of the adiabat table, or {1.8:.1f}) and the grid spacing, "
               f"with {SR4['n_grid']} grid points on a table of {SR4['n_table']} adiabat states and, in parentheses, {SR4['n_grid_fine']} points on "
               f"{SR4['n_table_fine']} states. Every sign change was refined by bisection; every local extremum of the residual $F$ was refined by "
               "a bounded minimisation, so that a pair of roots closer than the grid spacing would show as an extremum of the wrong sign; the "
               "two gaps between the grid and the ends of the interval were scanned separately. *Roots*: number found with the base and the finer "
               "search. *Extrema*: smallest $|F|/RT_t$ at a refined extremum (— where $F$ is monotonic). *Below $\\rho_l$*: the lowest density "
               "reached on the liquid's adiabat continued below $\\rho_l$, and why it stops there (no root was found in any case). "
               "*Branch ends*, for $f/2$, $f$ and $2f$: the label of the end and $T-T_t$ and $P$ there; *reaches the requested temperature*: the "
               "branch was followed to 2.5 (for $f$, 3) times the compared temperature rise of Table 2 without ending. A repeat with ten times "
               "smaller temperature steps and a four times finer density scan gives the same label in every case "
               f"({BR4.get('n_fine', 0)} repeats; largest change of the end temperature {BR4.get('fine_dT_max_K', float('nan')):.3f} K).\n")
    out.append("| Substance | searched: $\\rho/\\rho_l$; spacing | roots | extrema: min $|F|/RT_t$ | below $\\rho_l$: to $\\rho/\\rho_l$; end | branch end, $f/2$ | branch end, $f$ | branch end, $2f$ |")
    out.append("|---|---|---|---|---|---|---|---|")
    BL = SR4.get("below", {}).get("per_substance", {})
    for name in [n for n in ORDER if n in PS4]:
        q = PS4[name]
        b_ = BL.get(name, {})
        rts = f"{q['n_roots']} ({q['n_roots_fine']})"
        ex = "—" if not math.isfinite(f(q["min_abs_F_extrema"])) else f"{q['min_abs_F_extrema']:.2f}"
        blw = f"{b_['rho_min_ratio']:.3f}; {b_['reason']}" if b_ else "—"
        srch_ = f"{q['interval'][0]:.3f}–{q['interval'][1]:.3f}; {q['spacing']:.1e} ({q['spacing_fine']:.1e})"
        if not q["n_roots"]:
            srch_ += f"; table ends at {q['rho_end_ratio']:.4f} with $F/RT_t={q['F_end']:.3f}$"
        out.append(f"| {d(name)} | {srch_} | {rts} | {ex} | {blw} | {bend(BC4.get(name + '_half'))} | {bend(BC4.get(name + '_primary'))} | "
                   f"{bend(BC4.get(name + '_double'))} |")

# ---- Table 17: crystal volumes carried to the triple point, and the uncertainty of Eq. (1) component by component (Version 5) ---
VV5 = S.get("v5", {}).get("volume", {})
if VV5:
    TR5 = VV5["transport"]

    def g2(v_):
        return "0" if v_ == 0 else f"{v_:.2g}"

    out.append("\n**Table 17.** The eligible crystal volume nearest the triple point for each substance (Table 10), carried to $T_t$, and the "
               "uncertainty of the slope that Eq. (1) gives with it, one component per column. *Carried to $T_t$*: along the closure crystal's own "
               "expansion and compression (this keeps the closure's residual unchanged, so it tests nothing; it is needed only to put the measured "
               "volume into Eq. (1) at $T_t$), and, where one source gives the crystal at two temperatures, with the measured expansion instead "
               "(the closure's transport divided by $q$, the ratio of the closure crystal's change of volume between the two temperatures to the "
               "measured change; for argon and propane the pair comes from another source than the state used: "
               + "; ".join(f"{d(n_).lower()}, {t['pair_source']}" for n_, t in TR5.items() if t["q"] is not None and not t["same_source"]) + "). "
               "*u*, in cm³/mol: *measurement*, as recorded in Table 10 (*n.r.*, not recorded); *transport*, the closure's transport $c$ times "
               "$|1-1/q|$, the error of the model's transport relative to the measured expansion (Version 4 used $|q-1|$, relative to the model's); "
               f"without a pair, $q$ is unknown and the median of $|1-1/q|$ over the five pairs, {VV5['transport_factor_median_pct']:.0f} %, is applied "
               "as an assumption; *liquid*, an assumed "
               f"{VV5['u_liquid_rel_pct']:.1f} % of the liquid volume from the equation of state. $u(\\Delta v)$ combines the three. *u*, in per cent: the "
               f"enthalpy of fusion ({VV5['u_H_rel_pct']:.0f} %, Table 7) and the measured initial slope (Section 4.6, by provenance class). "
               "*Eq. (1)/measured*: the slope that Eq. (1) gives with the carried volume and the enthalpy of fusion of Table 5, divided by the "
               "measured initial slope, ± its combined relative standard uncertainty $\\sqrt{u_H^2+(u(\\Delta v)/\\Delta v)^2+u_{\\mathrm{slope}}^2}$; "
               "‡ marks an interval that is conditional on an assumed component (an unrecorded measurement uncertainty or an assumed transport error). "
               "*Closure vs measured*: the closure's crystal volume at the state of the measurement relative to the measured value, ± twice the "
               "measurement uncertainty (this residual is the same at $T_t$ after transport).\n")
    out.append("| Substance | state used | reported $v_s$ | carried to $T_t$: closure's expansion; measured | $\\Delta v$ | $u$: measurement; transport; liquid | "
               "$u(\\Delta v)/\\Delta v$ (%) | $u$: $\\Delta H$; slope (%) | Eq. (1)/measured, closure's expansion | Eq. (1)/measured, measured expansion | "
               "closure/measured slope | closure vs measured $v_s$ (%) |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name in [n for n in ORDER if n in TR5]:
        t = TR5[name]
        um = "n.r." if t["u_measurement"] is None else g2(t["u_measurement"])
        tb = {"measured pair": "pair", "assumed (median of the pairs)": "assumed"}.get(t["transport_basis"], "negligible")
        own = "—" if t["V_tp_own"] is None else f"{t['V_tp_own']:.2f}"
        eq_own = "—" if t["ratio_eq1_own"] is None else f"{t['ratio_eq1_own']:.2f}"
        res = sg(t["residual_at_state_pct"], 2) + ("" if t["residual_u_rel_pct"] is None else f" ± {2 * t['residual_u_rel_pct']:.2g}")
        out.append(f"| {d(name)} | {t['id']}, {t['T']:.1f} K | {t['value']:.2f} | {t['V_tp']:.2f}; {own} | {t['dV']:.2f} | "
                   f"{um}; {g2(t['u_transport'])} ({tb}); {g2(t['u_liquid'])} | {100 * t['u_dV_rel']:.2g} | "
                   f"{100 * t['u_H_rel']:.0f}; {100 * t['u_slope_rel']:.2g} ({t['melt_class']}) | "
                   f"{t['ratio_eq1']:.2f} ± {t['ratio_eq1'] * t['u_R_rel']:.2f}{' ‡' if t['conditional'] else ''} | {eq_own} | "
                   f"{t['ratio_closure']:.2f} | {res} |")
    out.append("")
    out.append(f"Version 4 gave the transport uncertainty as $|c|\\,|q-1|$ with a median factor of {100 * S['v4']['volume']['expansion_error_median']:.0f} %, and "
               "held the enthalpy of fusion, the liquid volume and the measured slope fixed; the intervals above include all five components. "
               f"Eq. (1) with the carried volume reproduces the measured slope within twice its combined uncertainty for {VV5['n_ratio_eq1_within_2u']} of "
               f"the {VV5['n_transport']} substances ({VV5['n_conditional']} of the intervals are conditional). The closure's crystal volume lies within twice "
               f"the recorded measurement uncertainty for {VV5['n_residual_within_2u']} of the {VV5['n_residual_u_recorded']} states with a recorded "
               "uncertainty.")

# ---- Table 18: for each compared curve, the reference states at its end against the software cap, the published range and the
#      documented data (Version 5: one row per endpoint, with the number of supported comparisons) -----------------------------------
CV5 = S.get("v5", {}).get("coverage", {})
if CV5:
    PC5 = CV5["per_substance"]
    out.append("\n**Table 18.** For each compared curve (Table 2), the liquid states that the crystal of Eq. (11) uses up to the end of the "
               "comparison. The crystal at density $\\rho_s$ takes its reference energy, virial and temperature from the liquid's adiabat at the "
               "same density, so that the endpoint calculation at $P_{\\mathrm{cap}}$ uses liquid states up to the largest reference pressure "
               "$p_{\\mathrm{ref}}$ given here. *Software cap*: the pressure limit that CoolProp sets for the equation of state. *Published range*: the "
               "range of validity stated in the original publication of the equation (— not established). *Documented data*: the highest pressure "
               "and temperature of the experimental data used to fit the equation, as the publication marks them (provenance in "
               "`data/eos_coverage.csv`; — not established). *Supported to*: the melting pressure up to which the liquid on the melting line and "
               "every reference state used so far lie within the software limits, and within the documented data (0: already the anchor's "
               "reference state lies outside). *Comparisons supported*: of the common pressures of Table 11 at which the curve is compared, the "
               f"number supported under each set of limits. The reference states of {CV5['n_beyond_cap']} of the {CV5['n']} endpoint calculations "
               f"lie beyond the software pressure cap; documented data are established for {CV5['n_established']} of the equations; "
               f"{CV5['n_end_supported_data']} endpoint lies within them ({CV5['end_supported_data_text']}).\n")
    out.append("| Substance | $P_{\\mathrm{cap}}$ (MPa) | $p_{\\mathrm{ref}}$, max (MPa) | software cap (MPa) | $p_{\\mathrm{ref}}$/cap | published range (MPa) | "
               "documented data: $p$ (MPa), $T$ (K) | supported to (MPa): software; data | comparisons supported: software; data (of $n$) |")
    out.append("|---|---|---|---|---|---|---|---|---|")

    def mp(v_):
        return "—" if v_ is None or not math.isfinite(f(v_)) else f"{f(v_):.0f}"

    for name in [n for n in ORDER if n in PC5]:
        c_ = PC5[name]
        dd = "—" if not c_["coverage_established"] else f"{c_['data_pmax_MPa']:.0f}, {c_['data_Tmax_K']:.0f}"
        out.append(f"| {d(name)} | {c_['P_end_MPa']:.0f} | {c_['p_ref_max_MPa']:.0f} | {c_['pmax_MPa']:.0f} | {c_['p_ref_over_pmax']:.2f} | "
                   f"{mp(c_['stated_pmax_MPa'])} | {dd} | {mp(c_['P_supported_coolprop_MPa'])}; {mp(c_['P_supported_data_MPa'])} | "
                   f"{c_['n_supported_coolprop']}; {c_['n_supported_data']} (of {c_['n_compared']}) |")
    nb_ = CV5["n_butane"]
    out.append("")
    out.append(f"n-Butane (not compared): CoolProp caps its equation at {nb_['pmax_MPa']:.0f} MPa, the upper end of the region in which "
               f"Ref. [@Buecker2006b] states a density uncertainty of 0.02 %; the published range of the equation, and its fitted data, reach "
               f"{nb_['stated_pmax_MPa']:.0f} MPa. The curve is excluded from the benchmark because the software cap leaves a compared range "
               "below 3 % of $T_t$ (Section 3.5); Table 22 compares it up to the published range, outside the benchmark.")

# ---- Table 19: the curve comparison of Table 11 restricted to supported paths -----------------------------------------------
SU4 = V4.get("supported", {})
if SU4:
    out.append("\n**Table 19.** The comparison of Table 11 restricted, pressure by pressure, to the substances whose compared curve is supported up "
               "to that pressure (Table 18), with the closure and the two comparison curves evaluated on the same substances. *n*: substances "
               "compared in Table 11, and those remaining. *Median*: median absolute error of the predicted temperature rise, per cent, for the "
               "closure, the adiabat rule and the adiabat shape with the closure's initial slope (*scaled*). *Closure better*: number of the "
               "remaining substances for which the closure's error is smaller than that of the adiabat rule, and than that of the scaled adiabat.\n")
    out.append("| limits | $P$ (MPa) | $n$: compared; remaining | median: closure; adiabat rule; scaled (%) | closure better than adiabat rule; than scaled |")
    out.append("|---|---|---|---|---|")
    for lim_, lab_ in (("coolprop", "CoolProp limits"), ("data", "original EOS data bounds")):
        if lim_ not in SU4:
            continue
        for Pk, v_ in sorted(SU4[lim_]["by_pressure"].items(), key=lambda kv: kv[1]["P_MPa"]):
            if v_["n_all"] < 3:
                continue
            med = "—" if not v_["n"] else f"{v_['closure_median_abs_pct']:.1f}; {v_['adiabat_median_abs_pct']:.1f}; {v_['scaled_median_abs_pct']:.1f}"
            bet = "—" if not v_["n"] else f"{v_['closure_better_than_adiabat']}; {v_['closure_better_than_scaled']}"
            out.append(f"| {lab_} | {v_['P_MPa']:.0f} | {v_['n_all']}; {v_['n']} | {med} | {bet} |")

# ---- Table 20: the slope statistics with the determinations grouped by experiment and by family ------------------------------
CL4 = V4.get("clusters", {})
if CL4:
    allc = S["slope"]["all"]["closure"]
    out.append("\n**Table 20.** The geometric mean of the ratio of predicted to measured initial slope, and the r.m.s. logarithmic deviation, for "
               f"the primary cohort ($n={allc['n']}$), with 95 % bootstrap intervals that resample substances, the experiments behind the measured "
               "slopes, or families of fluids. Each bootstrap sample draws clusters with replacement and pools all substances of the drawn clusters. "
               "The experiment behind each slope is recorded in `data/melting_sources.csv` and listed below the table.\n")
    out.append("| resampled unit | clusters | largest cluster | geometric mean [95 % interval] | r.m.s. log. deviation [95 % interval] |")
    out.append("|---|---|---|---|---|")
    out.append(f"| substance | {allc['n']} | 1 | {allc['gm']:.3f} [{allc['gm_ci'][0]:.3f}, {allc['gm_ci'][1]:.3f}] | "
               f"{allc['rms_log']:.3f} [{allc['rms_log_ci'][0]:.3f}, {allc['rms_log_ci'][1]:.3f}] |")
    for key_, lab_ in (("experiment", "experiment"), ("family", "family of fluids")):
        c_ = CL4[key_]
        out.append(f"| {lab_} | {c_['n_clusters']} | {c_['largest']} | {c_['gm']:.3f} [{c_['gm_ci'][0]:.3f}, {c_['gm_ci'][1]:.3f}] | "
                   f"{c_['rms_log']:.3f} [{c_['rms_log_ci'][0]:.3f}, {c_['rms_log_ci'][1]:.3f}] |")
    ce = CL4["experiment"]
    out.append("")
    out.append("*Experiments.* " + "; ".join(f"{k_}: {', '.join(v_)} ({ce['cluster_gm'][k_]:.3f})"
                                              for k_, v_ in sorted(((k, v) for k, v in ce["clusters"].items() if not k.endswith("_text")),
                                                                     key=lambda kv: (-len(kv[1]), kv[0]))) + ".")

# ---- Table 21: paired differences between the closure and the two adiabat controls (Version 5) ------------------------------------
PD5 = S.get("v5", {}).get("paired", {})
if PD5:
    SA, CA, CS = PD5["slope_vs_adiabat"], PD5["curve_vs_adiabat"], PD5["curve_vs_scaled"]
    out.append("\n**Table 21.** Paired differences between the closure and the two controls on the frozen benchmarks: the "
               f"{SA['n']} initial slopes of Table 1 and the {CA['n']} curves of Table 2. *Slopes*: $100\\,(|\\ln(s_{{\\mathrm{{closure}}}}/s_{{\\mathrm{{meas}}}})|-"
               "|\\ln(s_{\\mathrm{adiabat}}/s_{\\mathrm{meas}})|)$ for each substance, against the adiabat rule (the slope-matched adiabat has the "
               "closure's slope by construction). *Curves*: $|e_{\\mathrm{closure}}|-|e_{\\mathrm{control}}|$, in percentage points, where $e$ is the "
               "error of the predicted temperature rise at the end of the compared range (Table 2), against the unscaled adiabat (the adiabat rule) "
               "and against the adiabat with the closure's initial slope. A negative difference favours the closure. Each cell: number compared; "
               "number for which the closure is closer; median difference. *All*: with 95 % bootstrap intervals of the median that resample "
               "substances, the experiments behind the measured slopes, or families. Groups: the experiment behind each measured slope (Table 20) "
               "and the family of fluids.\n")
    out.append("| group | slopes, against the adiabat rule | curves, against the adiabat rule | curves, against the slope-matched adiabat |")
    out.append("|---|---|---|---|")

    def pc(x_):
        return f"{x_['n']}; {x_['n_closure_better']}; {x_['median']:+.1f}"

    def pci(x_):
        return (f"{pc(x_)} [{x_['median_ci_substance'][0]:+.1f}, {x_['median_ci_substance'][1]:+.1f}]; by experiment "
                f"[{x_['median_ci_experiment'][0]:+.1f}, {x_['median_ci_experiment'][1]:+.1f}]; by family "
                f"[{x_['median_ci_family'][0]:+.1f}, {x_['median_ci_family'][1]:+.1f}]")

    out.append(f"| all | {pci(SA)} | {pci(CA)} | {pci(CS)} |")
    for key_, lab_ in (("by_experiment", "experiment"), ("by_family", "family")):
        groups_ = sorted(SA[key_]["groups"], key=lambda g: (-SA[key_]["groups"][g]["n"], g))
        for g in groups_:
            cells = []
            for X_ in (SA, CA, CS):
                x_ = X_[key_]["groups"].get(g)
                cells.append("—" if x_ is None else pc(x_))
            out.append(f"| {lab_}: {g} ({SA[key_]['groups'][g]['substances_text'] if 'substances_text' in SA[key_]['groups'][g] else ', '.join(SA[key_]['groups'][g]['substances'])}) | "
                       + " | ".join(cells) + " |")
    out.append("")
    out.append(f"Groups in which the median difference favours the closure: slopes against the adiabat rule, {SA['by_experiment']['n_groups_closure_better']} of "
               f"{SA['by_experiment']['n_groups']} experiments and {SA['by_family']['n_groups_closure_better']} of {SA['by_family']['n_groups']} families; curves "
               f"against the adiabat rule, {CA['by_experiment']['n_groups_closure_better']} of {CA['by_experiment']['n_groups']} and "
               f"{CA['by_family']['n_groups_closure_better']} of {CA['by_family']['n_groups']}; curves against the slope-matched adiabat, "
               f"{CS['by_experiment']['n_groups_closure_better']} of {CS['by_experiment']['n_groups']} and {CS['by_family']['n_groups_closure_better']} of "
               f"{CS['by_family']['n_groups']}.")

# ---- Table 22: comparisons added in Version 5 at the review's request (outside the benchmarks) ----------------------------------
V5 = S.get("v5", {})
if V5.get("isobutane"):
    IBN, XE, NB = V5["isobutane"], V5["xenon"], V5["n_butane"]["published_range"]
    out.append("\n**Table 22.** Comparisons added in Version 5, outside the frozen benchmarks. *Isobutane near its triple point*: the melting "
               "pressure that the closure and the CoolProp correlation give at $T_t+\\Delta T$; their separation, in pressure and, at the "
               "correlation's pressure, in temperature; and the standard uncertainty that one equilibrium point (solid and liquid coexisting at a "
               "measured temperature and pressure) would need for the two predictions to lie four standard uncertainties apart, in pressure, or "
               "in temperature along the steeper line. No such measurement below 114 MPa has been found (Table 10). *Xenon*: the secant between "
               "the two lowest-pressure melting points of Ref. [@Michels1962], measured and on the closure's line (a secant, not an initial slope; "
               "it does not depend on the triple-point temperature). *n-Butane*: the error of the temperature rise at the end of a compared range "
               "that extends to the published range of the equation of state instead of CoolProp's cap (Table 18), for the closure and the controls "
               "of Table 2. *Isobutane at 295 K*: the closure's line far outside the range of the equation of state, beside the pressures at which the "
               "compressed liquid was observed to freeze. *Carbon dioxide*: the inputs quoted in NIST IR 8608 [@Lemmon2026]; the crystal volume "
               "of Ref. [@Krupskii1982] fails the preparation rule of Table 10 only because we could not read how its sample was made.\n")
    out.append("| comparison | closure | other | separation, or error | needed / note |")
    out.append("|---|---|---|---|---|")
    for key_ in sorted(IBN, key=lambda k: IBN[k]["dT"]):
        x_ = IBN[key_]
        out.append(f"| isobutane, $T_t+{x_['dT']:g}$ K = {x_['T']:.2f} K: melting pressure (MPa) | {x_['p_closure_MPa']:.1f} | "
                   f"{x_['p_correlation_MPa']:.1f} (correlation) | {x_['dp_MPa']:.1f} MPa; {x_['dT_at_p_correlation_K']:.2f} K | "
                   f"$u(p)<{x_['u_p_needed_MPa']:.2g}$ MPa or $u(T)<{x_['u_T_needed_K']:.2g}$ K |")
    out.append(f"| xenon: secant between {XE['points'][0]['T']:.3f} K, {XE['points'][0]['p_MPa']:.3f} MPa and {XE['points'][1]['T']:.3f} K, "
               f"{XE['points'][1]['p_MPa']:.3f} MPa (K/MPa) | {XE['secant_closure_K_MPa']:.3f} | {XE['secant_measured_K_MPa']:.3f} (measured) | "
               f"{XE['secant_dev_pct']:+.1f} % | initial slope of the closure {XE['initial_closure_K_MPa']:.3f} K/MPa (Table 3), of the adiabat rule "
               f"{XE['initial_adiabat_K_MPa']:.3f} |")
    out.append(f"| n-butane, to {NB['P_cap_MPa']:.0f} MPa ($T_{{\\mathrm{{cap}}}}/T_t$ = {NB['Tcap_over_Tt']:.3f}): rise error (%) | "
               f"{NB['rise_err_closure_pct']:+.1f} | adiabat rule {NB['rise_err_adiabat_pct']:+.1f}; slope-matched adiabat {NB['rise_err_scaled_pct']:+.1f}; "
               f"straight line {NB['rise_err_tangent_pct']:+.1f} | — | reference states to {NB['p_ref_max_MPa']:.0f} MPa |")
    I295 = V5.get("isobutane_295K", {})
    if I295.get("reached"):
        out.append(f"| isobutane at 295 K: melting pressure (MPa) | {I295['p_end_MPa']:.0f} | freezing on compression reported at 1410 (phase α) "
                   f"or 1550 (phase β) [@Sacharczuk2025] | — | an upper bound for the equilibrium pressure; reference states to "
                   f"{I295['p_ref_end_MPa']:.0f} MPa, cap {I295['eos_pmax_MPa']:.0f} MPa |")
    C2 = V5.get("co2")
    if C2:
        out.append(f"| carbon dioxide, initial slope (MPa/K) with Ancsin's enthalpy of fusion, {C2['H_ancsin']:.0f} J/mol [@Ancsin1992; @Lemmon2026], "
                   f"in place of {C2['H_crc']:.0f} | {C2['slope_closure_ancsin_MPa_K']:.2f} (with {C2['H_crc']:.0f}: {C2['slope_closure_crc_MPa_K']:.2f}) | "
                   f"{C2['slope_ref_MPa_K']:.2f} (reference slope) | ratio {C2['ratio_closure_ancsin']:.3f} ({C2['ratio_closure_crc']:.3f}) | an alternative input, "
                   f"not a change of the benchmark |")
        out.append(f"| carbon dioxide, Eq. (1) with the crystal volume of Ref. [@Krupskii1982], {C2['V_krupskii_cm3']:.2f} cm³/mol (MPa/K) | "
                   f"{C2['slope_eq1_krupskii_ancsin_MPa_K']:.2f} with {C2['H_ancsin']:.0f} J/mol; {C2['slope_eq1_krupskii_crc_MPa_K']:.2f} with {C2['H_crc']:.0f} J/mol | "
                   f"{C2['slope_ref_MPa_K']:.2f} (reference slope); {C2['slope_nist_eq20_MPa_K']:.2f} (NIST IR 8608, Eq. 20) | ratio "
                   f"{C2['ratio_eq1_krupskii_ancsin']:.3f}; {C2['ratio_eq1_krupskii_crc']:.3f} | the closure's crystal is {abs(C2['closure_vs_krupskii_pct']):.1f} % "
                   f"{'larger' if C2['closure_vs_krupskii_pct'] > 0 else 'smaller'}; the NIST melting equation was required to agree with this slope within 1 % |")
    for row_ in V5.get("table22_rows", []):
        out.append(row_)

TEXT = "\n".join(out) + "\n"
if __name__ == "__main__":
    open("results/tables.md", "w").write(TEXT)
    print("\n".join(out)[:3000])
    print("...", len(pred), "prediction rows;", len(cur), "curves;", len(test), "test rows")
