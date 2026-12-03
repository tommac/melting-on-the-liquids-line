"""Markdown tables for the paper, generated from results/triple_point.csv."""
import csv, math, json
import numpy as np
f = lambda v: float(v) if v not in ("", "nan") else float("nan")
rows = list(csv.DictReader(open("results/triple_point.csv")))
DISP = {"CarbonMonoxide": "Carbon monoxide", "CycloHexane": "Cyclohexane", "CarbonDioxide": "Carbon dioxide", "n-Propane": "Propane",
        "SulfurHexafluoride": "Sulfur hexafluoride", "NitrousOxide": "Nitrous oxide", "CarbonylSulfide": "Carbonyl sulfide",
        "HydrogenSulfide": "Hydrogen sulfide", "EthylBenzene": "Ethylbenzene", "IsoButene": "Isobutene", "EthyleneOxide": "Ethylene oxide",
        "Dichloroethane": "1,2-Dichloroethane", "VinylChloride": "Vinyl chloride", "PropyleneGlycol": "Propylene glycol",
        "MethylOleate": "Methyl oleate", "MethylPalmitate": "Methyl palmitate", "MethylStearate": "Methyl stearate"}
d = lambda n: DISP.get(n, n)
pct = lambda v, s=False: ("—" if not np.isfinite(v) else (f"{v*100:+.0f}" if s else f"{v*100:.1f}"))
num = lambda v, k=2: ("—" if not np.isfinite(v) else f"{v:.{k}f}")
out = []
# ---- Table 1: triple-point test ---------------------------------------------------------------
test = [r for r in rows if np.isfinite(f(r["slope_exp"]))]
order = ["Neon","Argon","Krypton","Nitrogen","CarbonMonoxide","Oxygen","Fluorine","Methane","CarbonDioxide","CycloHexane","Ethylene","Ethane","n-Propane","Propylene","n-Butane","Isopentane","n-Pentane","Methanol","Ethanol","Hydrogen","Water"]
test.sort(key=lambda r: order.index(r["name"]))
out.append("**Table 1.** Triple-point test. $\\Delta S_{\\mathrm{fus}}/R$ from calorimetry; $\\gamma$ is the liquid's density-scaling exponent at the triple point; $\\Delta V/V_l$ is the volume change on melting relative to the liquid volume (measured = Clausius–Clapeyron with the measured initial slope). Slopes $dP/dT$ in MPa/K. *L0* = liquid-only adiabat rule, *closure* = Eq. (7), *$R\\ln2$ rule* = Eq. (12). The last column flags reference liquid states beyond the stated validity range of the equation of state.\n")
out.append("| Substance | $T_t$ (K) | $\\Delta S_{\\mathrm{fus}}/R$ | $\\gamma$ | $\\Delta V/V_l$ measured (%) | $\\Delta V/V_l$ closure (%) | slope measured | slope closure | closure / measured | L0 / measured | $R\\ln2$ rule / measured | EOS extrapolated |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in test:
    se = f(r["slope_exp"]); sp = f(r["slope_pred"])
    ext = "—" if not np.isfinite(f(r["p_ref"])) else ("yes" if f(r["p_ref"]) > f(r["eos_pmax"]) else "no")
    note = ""
    if r["name"] == "Hydrogen": note = " (quantum)"
    if r["name"] == "Water": note = " (network; $\\gamma<0$)"
    out.append(f"| {d(r['name'])}{note} | {f(r['Tt']):.2f} | {f(r['dS_R']):.2f} | {f(r['gamma_l']):.2f} | {pct(f(r['x_exp']))} | {pct(f(r['x_pred']))} | {se/1e6:.2f} | {num(sp/1e6)} | {num(sp/se)} | {num(f(r['slope_L0'])/se)} | {num(f(r['slope_tallon'])/se)} | {ext} |")
# ---- Table 2: melting curves -------------------------------------------------------------------
cur = [r for r in rows if np.isfinite(f(r["curve_shift_err_cap"]))]
cur.sort(key=lambda r: order.index(r["name"]))
out.append("\n**Table 2.** Melting curves predicted without any melting-curve input, compared with measured curves up to the stated cap (lowest of: 1 GPa, the pressure limit of the equation of state, the range of the melting correlation, the first solid–solid–liquid triple point). *Rise error*: relative error of the predicted melting-point rise $T_m(P_{\\mathrm{cap}})-T_t$. *Mean $|\\Delta T|/T$*: mean absolute relative deviation of the predicted melting temperature over the range.\n")
out.append("| Substance | $f$ | $T_{\\mathrm{cap}}/T_t$ | $P_{\\mathrm{cap}}$ (MPa) | rise error, closure (%) | rise error, liquid-only rule (%) | mean $\\lvert\\Delta T\\rvert/T$, closure (%) | source of measured curve (CoolProp key) |")
out.append("|---|---|---|---|---|---|---|---|")
for r in cur:
    out.append(f"| {d(r['name'])} | {int(f(r['f']))} | {f(r['curve_Tcap'])/f(r['Tt']):.2f} | {f(r['curve_Pcap_exp'])/1e6:.0f} | {pct(f(r['curve_shift_err_cap']), True)} | {pct(f(r['adiabat_shift_err_cap']), True)} | {f(r['curve_Terr_mean'])*100:.2f} | {r['melt_ref']} |")
# ---- Table 3: predictions for substances without melting-curve data in the set ------------------
pred = [r for r in rows if not np.isfinite(f(r["slope_exp"])) and np.isfinite(f(r["slope_pred"]))]
pred.sort(key=lambda r: f(r["Tt"]))
out.append("\n**Table 3.** Predictions for substances for which the data set contains no melting-curve information: volume change on melting and initial pressure coefficient of the melting temperature. Rows flagged *yes* rely on equation-of-state extrapolation beyond its stated pressure range and are correspondingly less certain. Plastic (rotator-phase) crystals are identified by $\\Delta S_{\\mathrm{fus}}<2.5R$.\n")
out.append("| Substance | $T_t$ (K) | $\\Delta H_{\\mathrm{fus}}$ (kJ/mol) | $\\Delta S_{\\mathrm{fus}}/R$ | predicted $\\Delta V/V_l$ (%) | predicted $dT_m/dP$ (K/MPa) | EOS extrapolated |")
out.append("|---|---|---|---|---|---|---|")
for r in pred:
    ext = "yes" if f(r["p_ref"]) > f(r["eos_pmax"]) else "no"
    out.append(f"| {d(r['name'])} | {f(r['Tt']):.2f} | {f(r['Hfus'])/1e3:.2f} | {f(r['dS_R']):.2f} | {pct(f(r['x_pred']))} | {1e6/f(r['slope_pred']):.3f} | {ext} |")
open("results/tables.md", "w").write("\n".join(out) + "\n")
print("\n".join(out)[:6000])
print("...", len(pred), "prediction rows")
