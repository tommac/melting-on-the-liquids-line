"""Snapshot of the published equation-of-state coefficients and melting-pressure correlations that the paper uses,
written to data/eos_coefficients.json.  The snapshot is what anc/purefluid.py (pure standard library) evaluates
when the central results are replayed without CoolProp.

Coefficients are copied unchanged from the fluid files of CoolProp 8.1.0 (MIT licence), which reproduce the original
publications cited in the paper.  Run:  .venv/bin/python analysis/export_eos.py
"""
import csv
import json

import CoolProp
import CoolProp.CoolProp as CP
from CoolProp.CoolProp import get_fluid_param_string

rows = [r for r in csv.DictReader(open("data/fusion_inputs.csv")) if r["selected"] == "1"]
names = [r["name"] for r in rows if r["has_melting_line"] == "1"] + ["Benzene", "Toluene"]
out = {"_source": f"CoolProp {CoolProp.__version__} fluid files (JSON); see paper/references.bib for the original publications",
       "fluids": {}}
for name in names:
    j = json.loads(get_fluid_param_string(name, "JSON"))[0]
    eos = j["EOS"][0]
    AS = CP.AbstractState("HEOS", name)
    Tt = AS.Ttriple()
    AS.update(CP.QT_INPUTS, 0, Tt)
    ml = j.get("ANCILLARIES", {}).get("melting_line")
    out["fluids"][name] = dict(
        eos_ref=eos.get("BibTeX_EOS", ""), R=eos["gas_constant"], T_reducing=eos["STATES"]["reducing"]["T"],
        rho_reducing=eos["STATES"]["reducing"]["rhomolar"], alphar=eos["alphar"], Tt=Tt, pt=AS.p(), rho_l_triple=AS.rhomolar(),
        p_max=AS.pmax(), T_max=AS.Tmax(),
        melting_line=None if not ml else dict(ref=ml.get("BibTeX", ""), form=ml.get("type", ""), parts=ml["parts"]))
json.dump(out, open("data/eos_coefficients.json", "w"), indent=1)
print("wrote data/eos_coefficients.json:", len(out["fluids"]), "fluids;",
      sorted({t["type"] for f in out["fluids"].values() for t in f["alphar"]}))
