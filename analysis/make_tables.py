"""Markdown tables for the paper (version 2), generated from results/ and data/.

Pure standard library, so that anc/verify.py can re-create the tables in a sandbox without numpy.
Citations are written as pandoc keys ([@key]) and resolved by paper/build.py.
Run from the repository root:   python analysis/make_tables.py
"""
import csv
import json
import math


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
out.append("**Table 1.** Triple-point test, all " + str(len(test)) + " selected substances that have a melting-pressure correlation. "
           "$\\Delta S_{\\mathrm{fus}}/R$ from calorimetry; $\\gamma$: density-scaling exponent of the liquid at the triple point; "
           "$\\Delta V/V_l$: volume change on melting relative to the liquid volume ('measured' = Clausius–Clapeyron with the measured initial slope, "
           "not a direct density measurement). Slopes $dP/dT$ in MPa/K. *Closure* = Eq. (7); *adiabat* = liquid-only adiabat rule, Corollary 1; "
           "*$R\\ln2$* = Eq. (12). *Class*: provenance of the measured slope (Section 3.3). $p_{\\mathrm{ref}}/p_{\\max}$: pressure of the "
           "reference liquid state relative to the upper pressure limit of the equation of state (values above 1 mean extrapolation).\n")
out.append("| Substance | $T_t$ (K) | $\\Delta S_{\\mathrm{fus}}/R$ | $\\gamma$ | $\\Delta V/V_l$ measured (%) | $\\Delta V/V_l$ closure (%) | slope measured | slope closure | closure / measured | adiabat / measured | $R\\ln2$ / measured | class | $p_{\\mathrm{ref}}/p_{\\max}$ |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in test:
    se, sp = f(r["slope_exp"]), f(r["slope_pred"])
    ext = num(f(r["p_ref"]) / f(r["eos_pmax"]), 2) if fin(f(r["p_ref"])) else "—"
    note = ""
    if r["name"] == "Hydrogen":
        note = " (rejected: $\\gamma<0$)"
    if r["name"] == "Water":
        note = " (rejected: $\\gamma<0$)"
    if r["name"] == "Fluorine":
        note = " (no solution)"
    if r["screen_ok"] == "0" and r["name"] not in ("Water",):
        note = " †"
    if r["Hfus_source"] != "CRC Handbook":
        note += " ‡"
    out.append(f"| {d(r['name'])}{note} | {f(r['Tt']):.2f} | {f(r['dS_R']):.2f} | {f(r['gamma_l']):.2f} | {pct(f(r['x_exp']))} | {pct(f(r['x_pred']))} | "
               f"{se/1e6:.2f} | {num(sp/1e6)} | {num(sp/se)} | {num(f(r['slope_L0'])/se)} | {num(f(r['slope_tallon'])/se)} | {(CLS.get(r['name']) or '—')} | {ext} |")
out.append("")
out.append("† The published correlation fails the consistency screen of Section 3.3 (its slope is below the liquid's thermal pressure coefficient). "
           "‡ Enthalpy of fusion of the crystal phase that coexists with the liquid (phase rule, Section 3.2); with the CRC value as tabulated the ratio is "
           + ", ".join(f"{num(f(r['slope_pred_crc'])/f(r['slope_exp']))} ({d(r['name']).lower()})" for r in test if r["Hfus_source"] != "CRC Handbook" and fin(f(r["slope_pred_crc"]))) + ".")

# ---- Table 2: melting curves ---------------------------------------------------------------------------------
cur = [r for r in rows if fin(f(r["curve_shift_err_cap"]))]
cur.sort(key=lambda r: ORDER.index(r["name"]))
out.append("\n**Table 2.** Melting curves predicted without any melting-curve input, compared with the measured correlations up to the stated cap "
           "(lowest of: 1 GPa, the pressure limit of the equation of state, the end of the first segment of the melting correlation). "
           "*Rise error*: relative error of the predicted melting-point rise $T_m(P_{\\mathrm{cap}})-T_t$. "
           "*Mean $|\\Delta T|/T$*: mean absolute relative deviation of the predicted melting temperature over the range. " + str(len(cur)) + " substances.\n")
out.append("| Substance | $f$ | $T_{\\mathrm{cap}}/T_t$ | $P_{\\mathrm{cap}}$ (MPa) | rise error, closure (%) | rise error, adiabat rule (%) | mean $\\lvert\\Delta T\\rvert/T$, closure (%) | class | measured curve |")
out.append("|---|---|---|---|---|---|---|---|---|")
for r in cur:
    note = " †" if r["screen_ok"] == "0" else ""
    out.append(f"| {d(r['name'])}{note} | {int(f(r['f']))} | {f(r['curve_Tcap'])/f(r['Tt']):.2f} | {f(r['curve_Pcap_exp'])/1e6:.0f} | {pct(f(r['curve_shift_err_cap']), True)} | "
               f"{pct(f(r['adiabat_shift_err_cap']), True)} | {f(r['curve_Terr_mean'])*100:.2f} | {CLS.get(r['name']) or '—'} | {cite(r['melt_ref'])} |")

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
           "(the value used in this work is in Table 1). $p_{\\max}$ is the pressure limit stored in CoolProp.\n")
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

TEXT = "\n".join(out) + "\n"
if __name__ == "__main__":
    open("results/tables.md", "w").write(TEXT)
    print("\n".join(out)[:3000])
    print("...", len(pred), "prediction rows;", len(cur), "curves;", len(test), "test rows")
