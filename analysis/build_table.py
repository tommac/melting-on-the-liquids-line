"""Build the triple-point table from reference equations of state (CoolProp)
and calorimetric enthalpies of fusion (chemicals / CRC Handbook)."""
import csv, math, warnings
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import get_global_param_string, get_fluid_param_string
from chemicals import Hfus, Tm, MW
warnings.filterwarnings("ignore")

rows = []
for name in sorted(get_global_param_string("FluidsList").split(",")):
    try:
        AS = CP.AbstractState("HEOS", name)
        R = AS.gas_constant()
        Tt, Tc, pc = AS.Ttriple(), AS.T_critical(), AS.p_critical()
        cas = get_fluid_param_string(name, "CAS")
        formula = get_fluid_param_string(name, "formula")
        AS.update(CP.QT_INPUTS, 0, Tt)
        pt, rl = AS.p(), AS.rhomolar()
        sl, hl = AS.smolar(), AS.hmolar()
        sres_l = AS.smolar_residual() / R
        cvres_l = (AS.cvmolar() - (AS.cp0molar() - R)) / R
        AS.update(CP.QT_INPUTS, 1, Tt)
        rv, sv, hv = AS.rhomolar(), AS.smolar(), AS.hmolar()
        sres_v = AS.smolar_residual() / R
        dSvap = (sv - sl) / R
        try: omega = AS.acentric_factor()
        except Exception: omega = float("nan")
        try: tm = Tm(cas)
        except Exception: tm = None
        try: hf = Hfus(cas)
        except Exception: hf = None
        rows.append(dict(name=name, cas=cas, formula=formula, Tt=Tt, Tc=Tc, pc=pc, omega=omega,
                         pt=pt, rho_l=rl, rho_v=rv, dSvap_R=dSvap, sres_l=sres_l, sres_v=sres_v,
                         cvres_l=cvres_l, Tm_crc=tm, Hfus=hf))
    except Exception as e:
        print("skip", name, str(e)[:70])

with open("data/triple_point_table_raw.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(len(rows), "fluids written")
n_h = sum(1 for r in rows if r["Hfus"])
print("with Hfus:", n_h)
for r in rows:
    tm = r["Tm_crc"]; d = (r["Tt"] - tm) if tm else float("nan")
    print(f'{r["name"][:22]:22s} {r["formula"][:12]:12s} Tt={r["Tt"]:8.2f} Tm={tm if tm else float("nan"):8.2f} d={d:7.2f} Tt/Tc={r["Tt"]/r["Tc"]:.3f} pt={r["pt"]:.3e} sresL={r["sres_l"]:7.3f} Hfus={r["Hfus"]}')
