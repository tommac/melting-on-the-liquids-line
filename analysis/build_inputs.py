"""Curated calorimetric inputs (version 2 of the study).

Reads   data/triple_point_table_raw.csv          liquid triple-point data from CoolProp (written by build_table.py)
        data/nist_webbook_phase_change.json      extract of the NIST WebBook phase-change tables (nist_webbook_fetch.py)
Writes  data/fusion_inputs.csv                   one row per pure fluid, with provenance of T_m and of the enthalpy of fusion

Three rules, all applied mechanically here and nowhere else.

SELECTION RULE (unchanged in wording from v1, now implemented literally)
    A fluid enters the study if the CRC Handbook lists (i) a melting point within 1.5 K of the lower temperature
    limit of the CoolProp equation of state, so that this limit is the real solid-liquid-vapour triple point, and
    (ii) a MEASURED enthalpy of fusion.  v1 called chemicals.Tm / chemicals.Hfus without naming a method; that
    silently took the melting point from another database for most fluids and fell back on the Joback
    group-contribution ESTIMATE of the enthalpy of fusion for 15 fluids.  Both are requested explicitly now.

PHASE RULE (new in v2; written down before any v2 run)
    The enthalpy of fusion must belong to the crystal that coexists with the liquid at the triple point.  The CRC
    value is used unless the NIST WebBook lists BOTH a solid-solid transition less than 5 K below the triple
    point AND a phase-resolved enthalpy of fusion differing from the CRC value by more than 5 %; in that case the
    phase-resolved value of the most recent calorimetric study listed is used.

UNCERTAINTY RULE
    The spread of the independent calorimetric determinations listed in the WebBook is recorded per substance.
    It is used only to choose ONE common relative uncertainty for the sensitivity analysis (see uncertainty.py).
"""
from __future__ import annotations

import csv
import json
import re
import statistics
import warnings

import CoolProp.CoolProp as CP
from CoolProp.CoolProp import get_fluid_param_string
from chemicals.phase_change import Hfus, Hfus_methods

try:
    from chemicals import Tm, Tm_methods
except ImportError:                                      # older layouts of the package
    from chemicals.phase_change import Tm, Tm_methods

warnings.filterwarnings("ignore")

DT_TRIPLE = 1.5          # K, selection rule (i)
DT_TRANSITION = 5.0      # K, phase rule: how close below the triple point a solid-solid transition must lie
REL_LUMP = 0.05          # phase rule: relative disagreement between CRC and the phase-resolved value

raw = list(csv.DictReader(open("data/triple_point_table_raw.csv")))
nist = json.load(open("data/nist_webbook_phase_change.json"))["substances"]


def num(s):
    m = re.match(r"\s*(-?\d+(?:\.\d*)?)", s or "")
    return float(m.group(1)) if m else float("nan")


def year(ref):
    m = re.search(r"(19|20)\d\d", ref or "")
    return int(m.group(0)) if m else 0


def crc_values(cas):
    """(T_m, dH_fus) from the CRC Handbook tables shipped with `chemicals`, or None where the CRC has no entry."""
    tm = hf = None
    try:
        ms = Tm_methods(cas)
        for m in ("CRC_INORG", "CRC_ORG"):
            if m in ms:
                tm = Tm(cas, method=m)
                break
    except Exception:
        pass
    try:
        if "CRC" in Hfus_methods(cas):
            hf = Hfus(cas, method="CRC")
    except Exception:
        pass
    return tm, hf


def v1_method(cas, hf_v1):
    """Which source the unnamed call of v1 actually returned."""
    try:
        for m in Hfus_methods(cas):
            v = Hfus(cas, method=m)
            if v is not None and hf_v1 is not None and abs(v - hf_v1) < 1e-6:
                return m
    except Exception:
        pass
    return ""


def webbook(name, Tt):
    """Fusion entries (crystal -> liquid) and solid-solid transitions of the NIST WebBook extract."""
    rec = nist.get(name, {"tables": {}})
    fus, ss = [], []
    for e in rec["tables"].get("Enthalpy of fusion", []):
        fus.append(dict(dH=num(e.get("ΔfusH (kJ/mol)")) * 1e3, T=num(e.get("Temperature (K)")), ref=e.get("Reference", ""),
                        note=e.get("Comment", ""), table="fusion"))
    for e in rec["tables"].get("Enthalpy of phase transition", []):
        d = dict(dH=num(e.get("ΔHtrs (kJ/mol)")) * 1e3, T=num(e.get("Temperature (K)")), ref=e.get("Reference", ""),
                 note=f'{e.get("Initial Phase", "")} -> {e.get("Final Phase", "")}', table="transition")
        final = e.get("Final Phase", "")
        if final == "liquid":
            fus.append(d)
        elif final.startswith("crystal"):
            ss.append(d)
    # entries that refer to the melting of the stable crystal: within 3 K of the triple point
    fus = [f for f in fus if f["dH"] == f["dH"] and abs(f["T"] - Tt) < 3.0]
    ss = [s for s in ss if s["dH"] == s["dH"]]
    return fus, ss


rows = []
for r in raw:
    name, cas = r["name"], r["cas"]
    if not re.fullmatch(r"\d+-\d\d-\d", cas):
        continue                                            # mixtures, ortho/para species
    Tt = float(r["Tt"])
    tm_crc, hf_crc = crc_values(cas)
    hf_v1 = float(r["Hfus"]) if r["Hfus"] else None
    tm_v1 = float(r["Tm_crc"]) if r["Tm_crc"] not in ("", "None") else None
    in_v1 = bool(hf_v1 and tm_v1 is not None and abs(Tt - tm_v1) < DT_TRIPLE)
    selected = bool(hf_crc and tm_crc is not None and abs(Tt - tm_crc) < DT_TRIPLE)
    fus, ss = webbook(name, Tt)
    near = [s for s in ss if 0 < Tt - s["T"] < DT_TRANSITION]
    near.sort(key=lambda s: Tt - s["T"])
    # ---- phase rule -----------------------------------------------------------------------------
    hf_used, source, rule = hf_crc, "CRC Handbook" if hf_crc else "", "CRC value kept"
    if not hf_crc:
        rule = "no measured value"
    elif near:
        # phase-resolved value: the entry of the most recent study that also resolves the transition
        resolved = [f for f in fus if any(f["ref"] == s["ref"] for s in near)]
        if resolved:
            best = max(resolved, key=lambda f: year(f["ref"]))
            if abs(best["dH"] - hf_crc) / hf_crc > REL_LUMP:
                hf_used, source = best["dH"], f'NIST WebBook: {best["ref"]}'
                rule = (f'CRC value {hf_crc/1e3:.3f} kJ/mol includes the transition at {near[0]["T"]:.2f} K '
                        f'({near[0]["dH"]/1e3:.3f} kJ/mol); phase-resolved value used')
            else:
                rule = f'transition at {near[0]["T"]:.2f} K; CRC value is already phase-resolved'
        else:
            rule = f'transition at {near[0]["T"]:.2f} K listed, no phase-resolved fusion entry; CRC value kept'
    # ---- spread of the independent determinations of the SAME quantity -------------------------------
    vals = [f["dH"] for f in fus]
    if hf_used and vals:
        same = [v for v in vals if abs(v - hf_used) / hf_used < 0.25]      # drop lumped / obviously different entries
    else:
        same = []
    try:
        AS = CP.AbstractState("HEOS", name)
        has_melt = bool(AS.has_melting_line())
        j = json.loads(get_fluid_param_string(name, "JSON"))[0]
        eos_ref = j["EOS"][0].get("BibTeX_EOS", "")
        melt_ref = j.get("ANCILLARIES", {}).get("melting_line", {}).get("BibTeX", "") if has_melt else ""
    except Exception:
        has_melt, eos_ref, melt_ref = False, "", ""
    rows.append(dict(
        name=name, cas=cas, formula=r["formula"], Tt=Tt,
        Tm_crc=tm_crc if tm_crc is not None else "", Hfus_crc=hf_crc if hf_crc else "",
        Tm_v1=tm_v1 if tm_v1 is not None else "", Hfus_v1=hf_v1 if hf_v1 else "", Hfus_v1_method=v1_method(cas, hf_v1),
        in_v1=int(in_v1), selected=int(selected),
        Hfus=hf_used if (selected and hf_used) else "", Hfus_source=source if selected else "", phase_rule=rule if selected else "",
        nist_n=len(same), nist_min=min(same) if same else "", nist_max=max(same) if same else "",
        nist_median=statistics.median(same) if same else "",
        nist_entries="; ".join(f'{f["dH"]/1e3:g} kJ/mol at {f["T"]:g} K ({f["ref"]})' for f in fus),
        ss_nearest_T=near[0]["T"] if near else "", ss_nearest_dH=near[0]["dH"] if near else "",
        ss_all="; ".join(f'{s["dH"]/1e3:g} kJ/mol at {s["T"]:g} K, {s["note"]} ({s["ref"]})' for s in ss),
        has_melting_line=int(has_melt), eos_ref=eos_ref, melt_ref=melt_ref,
        nist_url=nist.get(name, {}).get("url", "")))

with open("data/fusion_inputs.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

sel = [r for r in rows if r["selected"]]
v1 = [r for r in rows if r["in_v1"]]
print(f"{len(rows)} pure fluids; v1 rule as implemented: {len(v1)}; v2 rule: {len(sel)}")
print("  dropped (v1 used a Joback estimate):", ", ".join(r["name"] for r in v1 if not r["selected"] and r["Hfus_v1_method"] == "JOBACK"))
print("  dropped (other):", ", ".join(f'{r["name"]} [{"no CRC melting point" if r["Tm_crc"] == "" else "T mismatch"}]'
                                       for r in v1 if not r["selected"] and r["Hfus_v1_method"] != "JOBACK"))
print("  added (CRC melting point matches; v1 used another database):", ", ".join(r["name"] for r in sel if not r["in_v1"]))
print("  with a melting-pressure correlation:", sum(r["has_melting_line"] for r in sel))
print("phase rule changed the input for:")
for r in sel:
    if r["Hfus_source"] != "CRC Handbook":
        print(f'   {r["name"]}: {r["Hfus_crc"]/1e3:.3f} -> {r["Hfus"]/1e3:.3f} kJ/mol ({r["Hfus_source"]}); {r["phase_rule"]}')
print("transition within 5 K, CRC value kept:")
for r in sel:
    if r["ss_nearest_T"] != "" and r["Hfus_source"] == "CRC Handbook":
        print(f'   {r["name"]}: {r["phase_rule"]}')
sp = [(r["nist_max"] - r["nist_min"]) / r["Hfus"] for r in sel if r["nist_n"] >= 2]
dv = [abs(r["nist_median"] - r["Hfus"]) / r["Hfus"] for r in sel if r["nist_n"] >= 1]
print(f"spread of independent WebBook determinations, {len(sp)} substances with two or more entries: "
      f"median relative range {100*statistics.median(sp):.1f} %, 90th percentile {100*sorted(sp)[int(0.9*len(sp))]:.1f} %")
print(f"|input - median of WebBook entries| / input, {len(dv)} substances: median {100*statistics.median(dv):.2f} %, max {100*max(dv):.1f} %")
print(f"selected substances without any WebBook fusion entry: {sum(1 for r in sel if r['nist_n'] == 0)}")
