"""Blind test against Osugi, Shimizu, Yasunami, Moritoki & Onodera, Rev. Phys. Chem. Japan 38, 90-95 (1968):
free-piston-gauge liquid-solid transition pressures (Tables 1-2), 1 kg/cm^2 = 0.0980665 MPa.
   benzene  25 C : 706.5 +/- 0.5 kg/cm^2
   toluene   0 C : 6440.4 +/- 1.2 kg/cm^2 ;  25 C : 8598.9 +/- 1.9 kg/cm^2
Simon-equation parameters quoted there (Table 3): benzene a = 3600 bar, c = 2.60 (Babb 1963); toluene a = 4700 bar, c = 2.0.
None of these numbers, and no melting-curve data of any kind, enter the prediction."""
import csv, json
import numpy as np
from hsi import Liquid, build_adiabat, close_triple_point, Crystal, melting_curve

rows = {r["name"]: r for r in csv.DictReader(open("data/fusion_inputs.csv"))}          # audited inputs (build_inputs.py)
KG = 0.0980665e6
tests = {"Benzene": [(298.15, 706.5 * KG)], "Toluene": [(273.15, 6440.4 * KG), (298.15, 8598.9 * KG)]}
simon = {"Benzene": (3600e5, 2.60, 278.65), "Toluene": (4700e5, 2.0, 178.15)}
out = {}
for name, pts in tests.items():
    liq = Liquid(name); Hf = float(rows[name]["Hfus"])
    ad = build_adiabat(liq, rho_max_ratio=1.9, n=240)
    tc = close_triple_point(liq, ad, Hf)
    cr = Crystal(liq, ad, tc, 6)
    Tend = max(p[0] for p in pts) * 1.10
    mc = melting_curve(liq, cr, tc, Tend, n=140)
    a, c, T0 = simon[name]
    rec = dict(Tt=liq.Tt, Hfus=Hf, eos_pmax=liq.pmax, x_pred=tc.x, slope_pred=tc.slope, slope_L0=tc.slope_L0,
               slope_simon=a * c / T0, simon=dict(a=a, c=c, T0=T0), T=mc[:, 0].tolist(), P=mc[:, 1].tolist(),
               ad_T=ad.T.tolist(), ad_P=ad.p.tolist(), points=[])
    print(f"{name}: predicted initial slope {tc.slope/1e6:.3f} MPa/K; Simon-fit initial slope {a*c/T0/1e6:.3f}; liquid-only rule {tc.slope_L0/1e6:.3f}")
    for T, pe in pts:
        pp = float(np.interp(T, mc[:, 0], mc[:, 1])); Tp = float(np.interp(pe, mc[:, 1], mc[:, 0]))
        pa = float(np.interp(T, ad.T, ad.p)); Ta = float(np.interp(pe, ad.p, ad.T))
        rec["points"].append(dict(T=T, P_meas=pe, P_pred=pp, T_pred=Tp, P_adiabat=pa, T_adiabat=Ta))
        print(f"   T={T:.2f} K: measured {pe/1e6:.1f} MPa; predicted {pp/1e6:.1f} MPa ({100*(pp/pe-1):+.1f}%); "
              f"T_pred at measured P {Tp:.1f} K ({100*(Tp/T-1):+.2f}% in T, {100*((Tp-liq.Tt)/(T-liq.Tt)-1):+.1f}% in the shift); "
              f"adiabat rule {pa/1e6:.1f} MPa ({100*(pa/pe-1):+.1f}%), shift {100*((Ta-liq.Tt)/(T-liq.Tt)-1):+.1f}%")
    out[name] = rec
json.dump(out, open("results/blind_aromatics.json", "w"))
