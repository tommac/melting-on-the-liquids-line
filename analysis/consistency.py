"""Consistency tests (formerly checks.py; renamed so that sandbox runners that execute every check*.py do not pick it up):
 (1) Clausius-Clapeyron along the predicted melting curve (dP/dT against dS/dV from the model's own phases)
 (2) second-order analytic expansion  slope ~ adiabat slope + lambda * dS_fus / V_l,  lambda = B + 1/2 from liquid derivatives
Writes results/lambda.json and results/consistency.json.  Run:  PYTHONPATH=analysis .venv/bin/python analysis/consistency.py"""
import csv, json
import numpy as np
from hsi import Liquid, build_adiabat, close_triple_point, Crystal, melting_curve

rows = {r["name"]: r for r in csv.DictReader(open("results/triple_point.csv"))}
f = lambda v: float(v) if v not in ("", "nan") else float("nan")
out = {}

print("(1) Clausius-Clapeyron self-consistency of the predicted curve")
cc_err = {}
for name in ("Argon", "Methane", "CarbonDioxide"):
    liq = Liquid(name); ad = build_adiabat(liq, 1.8, 220); tc = close_triple_point(liq, ad, f(rows[name]["Hfus"]))
    mc = melting_curve(liq, Crystal(liq, ad, tc, int(f(rows[name]["f"]))), tc, liq.Tt * (2.5 if name != "CarbonDioxide" else 1.4), n=400)
    T, P, rl, rs, dS, x = mc.T
    num = np.gradient(P, T); cc = dS * liq.R / ((1 / rl) - (1 / rs))
    cc_err[name] = float(np.max(np.abs(num[5:-5] / cc[5:-5] - 1)))
    print(f"   {name:14s} max |dP/dT(numerical)/(dS/dV) - 1| over the curve interior: {cc_err[name]:.1e}  ({len(T)} points)")
out["clausius_clapeyron_max_rel_err"] = cc_err

print("(2) second-order expansion;  lambda = B + 1/2")
lam_all, table = {}, {}
print(f'{"fluid":16s} {"lambda":>7s} {"adiabat":>8s} {"2nd-order":>9s} {"full":>7s} {"measured":>8s}   (MPa/K)')
for name, r in rows.items():
    if not np.isfinite(f(r["slope_pred"])):
        continue
    try:
        liq = Liquid(name); ad = build_adiabat(liq, 1.25, 120)
    except Exception:
        continue
    R, Tt = liq.R, liq.Tt
    xi = np.log(ad.rho / ad.rho[0])
    w = xi <= 0.06                                   # derivatives at xi = 0 from low-order polynomial fits over a small window
    if w.sum() < 8:
        continue
    pw = np.polyfit(xi[w], ad.W[w], 3); pg = np.polyfit(xi[w], ad.gam[w], 2)
    k1, k2 = pw[2], 2 * pw[1]; g0, g1 = pg[2], pg[1]
    B = (k2 / (2 * g0) - k1 * g1 / g0**2 - k1 / 2) / (k1 / g0 + R * Tt)
    lam = float(B + 0.5)
    L0 = f(r["slope_L0"]); dS = f(r["Hfus"]) / Tt
    s2 = L0 + lam * dS * liq.rho0
    lam_all[name] = lam
    if np.isfinite(f(r["slope_exp"])):
        table[name] = dict(lam=lam, adiabat=L0 / 1e6, second_order=s2 / 1e6, full=f(r["slope_pred"]) / 1e6, measured=f(r["slope_exp"]) / 1e6)
        print(f"{name:16s} {lam:7.2f} {L0/1e6:8.3f} {s2/1e6:9.3f} {f(r['slope_pred'])/1e6:7.3f} {f(r['slope_exp'])/1e6:8.3f}")
lt = np.array([v["lam"] for v in table.values()])
print(f"   lambda over the {len(lt)} slope-test fluids: median {np.median(lt):.2f}, interquartile range {np.percentile(lt,25):.2f} to {np.percentile(lt,75):.2f}, min {lt.min():.2f}, max {lt.max():.2f}; positive for {int((lt>0).sum())}")
out["lambda_test"] = table
out["lambda_summary"] = dict(n=int(len(lt)), median=float(np.median(lt)), q25=float(np.percentile(lt, 25)), q75=float(np.percentile(lt, 75)),
                             min=float(lt.min()), max=float(lt.max()), positive=int((lt > 0).sum()),
                             in_1_to_3=int(((lt >= 1) & (lt <= 3)).sum()))
json.dump(lam_all, open("results/lambda.json", "w"), indent=1)
json.dump(out, open("results/consistency.json", "w"), indent=1)
