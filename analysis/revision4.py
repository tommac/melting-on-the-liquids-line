"""Version 4 of the study: the checks asked for by certXiv's review of the paper's v2 (manuscript Version 3).

  1. Proposition 3 and the stability of the crystal of Eq. (11): at each selected root, what the construction imposes
     (pressure, chemical potential, entropy of fusion) and what it does not (K_T of the crystal); K_T analytically and
     by central difference; dK_T/df analytically and by a central difference in f with c1 and c0 refitted; the f above
     which the anchor crystal is unstable; other crystal states at (Tt, pt); the coexistence Jacobian at the anchor.
  5. The search for the roots of Eq. (7) made explicit: interval, resolution, both ends, refined extrema, a repeat
     with a twice finer adiabat table and a four times finer grid, and densities below the liquid's.  The predicted
     branches for f/2, f and 2f: K_T of the crystal along them, where and why each ends (with explicit labels), a repeat
     with ten times smaller temperature steps and a four times finer density scan, and at a fold both solutions and
     the coexistence Jacobian.
  4. The liquid reference states the crystal uses along each compared curve: the highest temperature and pressure on
     the reference adiabat, with the curve's melting pressure at which each is reached.

Inputs: data/fusion_inputs.csv, results/triple_point.csv, results/closure_roots.json, results/melting_curves.json
(written by run_all.py, which this script does not change).  Output: results/revision4.json.
Run from the repository root:   PYTHONPATH=analysis .venv/bin/python analysis/revision4.py
"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
import warnings

import numpy as np

from hsi import (Liquid, build_adiabat, close_triple_point, Crystal, melting_curve, anchor_report, closure_root_search,
                 closure_roots_below, crystal_KT_analytic, melting_branch_end_v4, branch_fold_report)

warnings.filterwarnings("ignore")
inp = {r["name"]: r for r in csv.DictReader(open("data/fusion_inputs.csv")) if r["selected"] == "1"}
tp = {r["name"]: r for r in csv.DictReader(open("results/triple_point.csv"))}
roots_v3 = json.load(open("results/closure_roots.json"))
curves_v3 = json.load(open("results/melting_curves.json"))
ONLY = set(sys.argv[1:])


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(float(o)) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


FINE = dict(dT_min=1e-4, n_scan=360, step0=1 / 400, step_max=1 / 200)
out = {}
t_start = time.time()
for name in roots_v3:                               # the 20 substances with an applicable liquid and a melting line
    if ONLY and name not in ONLY:
        continue
    t0 = time.time()
    liq = Liquid(name)
    Hf = float(inp[name]["Hfus"])
    f = int(float(tp[name]["f"]))
    ad = build_adiabat(liq, rho_max_ratio=1.8, n=220)
    ad_fine = build_adiabat(liq, rho_max_ratio=1.8, n=440)
    tc = close_triple_point(liq, ad, Hf)
    rec = dict(f=f, Tt=liq.Tt, pt=liq.pt, rho_l=liq.rho0, eos_pmax=liq.pmax, eos_Tmax=liq.AS.Tmax())
    # ---- 5. root search at the triple point --------------------------------------------------------------------
    rec["search"] = closure_root_search(liq, ad, Hf)
    rec["search_fine"] = closure_root_search(liq, ad_fine, Hf, n_grid=1600)
    rec["search_below"] = closure_roots_below(liq, Hf)
    if tc is None:
        out[name] = rec
        print(f"{name:16s} no root; F/RT at the end of the table {rec['search']['F_end']:.3f} "
              f"(table ends at {rec['search']['rho_end_ratio']:.3f} rho_l)  [{time.time() - t0:.0f} s]")
        continue
    # ---- 1. the anchor --------------------------------------------------------------------------------------------
    rec["anchor"] = anchor_report(liq, ad, tc, f)
    rec["anchor_KT_by_f"] = {lab: float(crystal_KT_analytic(Crystal(liq, ad, tc, ff), tc.rho_s, liq.Tt))
                             for lab, ff in (("half", 0.5 * f), ("primary", f), ("double", 2.0 * f))}
    # ---- 5. the predicted branches for f/2, f, 2f; 4. reference states along the compared curve ------------------
    if name in curves_v3:
        cv = curves_v3[name]
        Tcap = cv["Tcap"]
        p_cap = liq.p_melt_exp(Tcap)
        rec.update(T_cap=Tcap, p_cap=p_cap)
        # reference states of the crystal along the primary curve (as compared, up to the cap pressure)
        T_, P_, rs_ = (np.array(cv[k]) for k in ("T", "P", "rho_s"))
        keep = P_ <= p_cap * (1 + 1e-9)
        last = int(np.max(np.where(keep)[0]))
        if last + 1 < len(P_):                           # include the state at the cap pressure itself
            rs_cap = float(np.interp(p_cap, P_, rs_))
            T_cap_pred = float(np.interp(p_cap, P_, T_))
            Ts_, Ps_, Rs_ = list(T_[keep]) + [T_cap_pred], list(P_[keep]) + [p_cap], list(rs_[keep]) + [rs_cap]
        else:
            Ts_, Ps_, Rs_ = list(T_[keep]), list(P_[keep]), list(rs_[keep])
        T_ref = [float(ad.h(r)) for r in Rs_]
        p_ref = [float(ad.p_ad(r)) for r in Rs_]
        rec["reference_path"] = dict(P_melt=Ps_, T_melt=Ts_, rho_s_ratio=[r / liq.rho0 for r in Rs_], T_ref=T_ref,
                                     p_ref=p_ref, T_ref_max=max(T_ref), p_ref_max=max(p_ref),
                                     p_ref_max_over_pmax=max(p_ref) / liq.pmax, T_ref_max_over_Tmax=max(T_ref) / liq.AS.Tmax(),
                                     liquid_p_max_over_pmax=p_cap / liq.pmax)
        branches = {}
        for lab, ff, ext in (("half", 0.5 * f, 2.5), ("primary", float(f), 3.0), ("double", 2.0 * f, 2.5)):
            crf = Crystal(liq, ad, tc, ff)
            T_lim = liq.Tt + ext * (Tcap - liq.Tt)
            mc = melting_curve(liq, crf, tc, liq.Tt + 2.5 * (Tcap - liq.Tt), n=150)
            br = dict(f=ff, KT_anchor=float(crystal_KT_analytic(crf, tc.rho_s, liq.Tt)))
            if len(mc):
                K = np.array([crystal_KT_analytic(crf, rs, T) for T, rs in zip(mc[:, 0], mc[:, 3])])
                inside = mc[:, 1] <= p_cap
                br.update(curve_points=int(len(mc)), reached_cap=int(mc[-1, 1] >= p_cap),
                          KT_min_to_cap=float(np.min(K[inside])) if inside.any() else None,
                          KT_min_to_cap_T=float(mc[inside][int(np.argmin(K[inside])), 0]) if inside.any() else None)
                neg = np.where(inside & (K <= 0))[0]
                br["first_unstable_T"] = float(mc[neg[0], 0]) if len(neg) else None
                br["first_unstable_P"] = float(mc[neg[0], 1]) if len(neg) else None
                br["stable_to_cap"] = int(br["reached_cap"] and not len(neg) and br["KT_anchor"] > 0)
            end = melting_branch_end_v4(liq, crf, tc, T_lim)
            br["end"] = end
            if end["reason"] != "continues" or lab == "primary":
                end_f = melting_branch_end_v4(liq, crf, tc, T_lim, **FINE)
                br["end_fine"] = dict(reason=end_f["reason"], label=end_f["label"], T_end=end_f["T_end"],
                                      p_end=end_f["p_end"], KT_crystal_end=end_f["KT_crystal_end"], n_steps=end_f["n_steps"])
            if end["reason"] == "branch merges with another root":
                br["fold"] = branch_fold_report(liq, crf, end)
            branches[lab] = br
        rec["branches"] = branches
    out[name] = rec
    a = rec["anchor"]
    print(f"{name:16s} f={f} K_T={a['KT_analytic']/1e6:8.1f} MPa (fd {a['KT_rel_diff']:+.1e})  dK/df={a['dKdf_analytic']/1e6:8.1f} "
          f"(fd {a['dKdf_rel_diff']:+.1e}, psi/gam-1 {a['psi_over_gamma']:+.1e})  f*={a['f_star']:6.2f}  roots {rec['search']['roots']} "
          f"fine {rec['search_fine']['roots']}  below: {rec['search_below']['roots']} to {rec['search_below']['rho_min_ratio']:.3f} "
          f"({rec['search_below']['end_reason']})  [{time.time() - t0:.0f} s]")
    for lab, br in rec.get("branches", {}).items():
        e = br["end"]
        print(f"     {lab:8s} f={br['f']:4.1f} K_anchor={br['KT_anchor']/1e6:8.1f}  stable_to_cap={br.get('stable_to_cap')} "
              f"Kmin={br.get('KT_min_to_cap') and br['KT_min_to_cap']/1e6}  end: {e['reason']} at {e['T_end']:.3f} K"
              + (f"; fine: {br['end_fine']['reason']} at {br['end_fine']['T_end']:.3f} K" if "end_fine" in br else "")
              + (f"; fold {br['fold'].get('status')} T_fold={br['fold'].get('T_fold')}" if "fold" in br else ""))

if ONLY:
    prev = json.load(open("results/revision4.json")) if __import__("os").path.exists("results/revision4.json") else {}
    prev.update(_clean(out))
    out_all = prev
else:
    out_all = _clean(out)
json.dump(out_all, open("results/revision4.json", "w"), indent=1)
print(f"{len(out)} substances, {time.time() - t_start:.0f} s")
