"""Figures for the paper.  Reads results/ (written by run_all.py and blind_aromatics.py)."""
import csv
import json
import math
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

from hsi import Liquid

OUT = "paper/figures"
os.makedirs(OUT, exist_ok=True)
# Two themes; categorical slots 1-3 of the reference palette, each checked with validate_palette.js on its surface.
THEMES = {
    "light": dict(SURF="#fcfcfb", INK="#0b0b0b", INK2="#52514e", GRID="#e4e3df", EDGE="#c9c8c3", BAND="#ecebe7", LINK="#d5d4cf",
                  C1="#2a78d6", C2="#eb6834", C3="#1baf7a", NEUT="#8a8984"),
    "dark": dict(SURF="#1a1a19", INK="#f0efec", INK2="#c3c2b7", GRID="#30302d", EDGE="#4b4b46", BAND="#2b2b28", LINK="#484843",
                 C1="#3987e5", C2="#d95926", C3="#199e70", NEUT="#8f8e86"),
}
SURF = INK = INK2 = GRID = EDGE = BAND = LINK = C1 = C2 = C3 = NEUT = None
SUFFIX = ""


def set_theme(name):
    global SURF, INK, INK2, GRID, EDGE, BAND, LINK, C1, C2, C3, NEUT, SUFFIX
    t = THEMES[name]
    SURF, INK, INK2, GRID, EDGE, BAND, LINK = t["SURF"], t["INK"], t["INK2"], t["GRID"], t["EDGE"], t["BAND"], t["LINK"]
    C1, C2, C3, NEUT = t["C1"], t["C2"], t["C3"], t["NEUT"]
    SUFFIX = "" if name == "light" else "_dark"
    plt.rcParams.update({
        "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
        "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 8.5, "axes.edgecolor": EDGE, "axes.linewidth": 0.6, "axes.labelcolor": INK2,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlecolor": INK,
        "legend.frameon": False, "legend.fontsize": 8, "text.color": INK, "savefig.dpi": 220,
    })


DISP ={"CarbonMonoxide": "Carbon monoxide", "CycloHexane": "Cyclohexane", "CarbonDioxide": "Carbon dioxide",
        "n-Propane": "Propane", "IsoButane": "Isobutane"}
disp = lambda n: DISP.get(n, n)


def f(v):
    try:
        return float(v)
    except Exception:
        return float("nan")


TEXT = ("name", "formula", "eos_ref", "melt_ref", "melt_form", "Hfus_source")
rows = {r["name"]: {k: (f(v) if k not in TEXT else v) for k, v in r.items()}
        for r in csv.DictReader(open("results/triple_point.csv"))}
curves = json.load(open("results/melting_curves.json"))
stats = json.load(open("results/statistics.json"))


def save(fig, name):
    fig.savefig(f"{OUT}/{name}{SUFFIX}.png", bbox_inches="tight")
    if not SUFFIX:
        fig.savefig(f"{OUT}/{name}.svg", bbox_inches="tight")
    plt.close(fig)
    print("wrote", name + SUFFIX)


# ------------------------------------------------------------------------------------------------
# Fig. 1  The crystal on the liquid's line: virial-energy plane at the crystal's density
# ------------------------------------------------------------------------------------------------
def fig1():
    names = ["Argon", "Methane", "CarbonDioxide", "n-Propane"]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    for ax, name in zip(axes.flat, names):
        r = rows[name]
        liq = Liquid(name)
        R, Tt = liq.R, liq.Tt
        l0 = liq.props(liq.rho0, Tt)
        rs = liq.rho0 / (1 - r["x_exp"])                      # measured crystal density (Clausius-Clapeyron)
        dV = 1 / liq.rho0 - 1 / rs
        us, Ws = l0["u"] - (r["Hfus"] - liq.pt * dV), liq.pt / rs - R * Tt
        Tad = liq.T_adiabat(rs, l0["s"], Tt, 6 * Tt)
        a = liq.props(rs, Tad)
        try:
            Tf = brentq(lambda T: liq.props(rs, T)["p"] - liq.p_melt_exp(T), Tt * 1.002, Tad * 1.6)
        except Exception:
            Tf = Tad
        Ts = np.linspace(Tt, 2.3 * Tad, 140)
        U, W, ok = [], [], []
        for T in Ts:
            try:
                q = liq.props(rs, T)
                U.append(q["u"]); W.append(q["W"]); ok.append(T)
            except Exception:
                pass
        U, W, ok = np.array(U) / 1e3, np.array(W) / 1e3, np.array(ok)
        st = ok >= Tf
        ax.plot(U[~st], W[~st], color=C1, lw=1.2, ls=(0, (2, 2)), alpha=0.75)
        ax.plot(U[st], W[st], color=C1, lw=2, solid_capstyle="round", label="liquid isochore (equation of state)")
        uu = np.array([us, a["u"]]) / 1e3
        ax.plot(uu, (a["W"] + a["gam"] * (uu * 1e3 - a["u"])) / 1e3, color=INK2, lw=1.0, ls=(0, (5, 3)),
                label="straight line, slope $\\gamma$")
        ax.plot([a["u"] / 1e3], [a["W"] / 1e3], "o", ms=6.5, color=C1, mec=SURF, mew=1.5, label="reference liquid state")
        ax.plot([us / 1e3], [Ws / 1e3], "D", ms=6.5, color=C2, mec=SURF, mew=1.5, label="crystal (measured)")
        ax.set_title(disp(name), loc="left")
        ax.text(0.97, 0.06, f"$\\rho_s$ = {rs/1e3:.2f} mol/L\n$\\gamma$ = {a['gam']:.2f}\n"
                            f"$\\Delta V/V$: predicted {r['x_pred']*100:.1f} %, measured {r['x_exp']*100:.1f} %",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=7.6, color=INK2, linespacing=1.35)
        ax.set_xlabel("potential (residual) energy $U$  [kJ/mol]")
        ax.set_ylabel("virial $W = P/\\rho - RT$  [kJ/mol]")
    h, l = axes.flat[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.035), handlelength=2.2, columnspacing=1.4)
    fig.tight_layout()
    save(fig, "fig1_wu_line")


# ------------------------------------------------------------------------------------------------
# Fig. 2  Initial melting slope: predicted vs measured
# ------------------------------------------------------------------------------------------------
def fig2():
    sel = [r for r in rows.values() if np.isfinite(r["slope_exp"]) and np.isfinite(r["slope_pred"]) and r["applicable"] == 1]
    bad = [r for r in sel if r["screen_ok"] == 0]
    sel = [r for r in sel if r["screen_ok"] != 0]
    fig, ax = plt.subplots(figsize=(4.9, 4.6))
    lim = (1.2, 22)
    xs = np.array(lim)
    ax.fill_between(xs, xs * 0.85, xs * 1.15, color=BAND, lw=0, zorder=0, label="±15 % band")
    ax.plot(xs, xs, color=INK2, lw=0.9, zorder=1)
    x = np.array([r["slope_exp"] for r in sel]) / 1e6
    series = [("slope_tallon", "R ln 2 rule (Tallon)", C3, "^"), ("slope_L0", "liquid-only adiabat rule", C2, "s"),
              ("slope_pred", "one-line closure (this work)", C1, "o")]
    for key, lab, col, mk in series:
        y = np.array([r[key] for r in sel]) / 1e6
        ax.plot(x, y, mk, ms=6.2, color=col, mec=SURF, mew=1.3, ls="none", label=lab, zorder=3 if key == "slope_pred" else 2)
    for r in bad:                                  # measured correlation fails the consistency screen: hollow markers
        for key, lab, col, mk in series:
            ax.plot([r["slope_exp"] / 1e6], [r[key] / 1e6], mk, ms=6.2, color=SURF, mec=col, mew=1.3, ls="none", zorder=2)
    if bad:
        ax.plot([], [], "o", ms=6.2, color=SURF, mec=INK2, mew=1.3, ls="none", label="measured slope fails screen")
    LAB = {"n-Pentane": (1.08, 1.0, "left"), "Ethane": (0.93, 1.07, "right"), "CarbonDioxide": (0.94, 1.10, "right"),
           "CycloHexane": (1.08, 0.94, "left"), "n-Propane": (1.07, 0.93, "left"), "IsoButane": (1.09, 1.0, "left")}
    for r in sel + bad:
        if r["name"] in LAB:
            dx, dy, ha = LAB[r["name"]]
            ax.annotate(disp(r["name"]), (r["slope_exp"] / 1e6, r["slope_pred"] / 1e6),
                        xytext=(r["slope_exp"] / 1e6 * dx, r["slope_pred"] / 1e6 * dy), fontsize=7.3, color=INK2, ha=ha, va="center")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(*lim); ax.set_ylim(*lim)
    ticks = [1.5, 2, 3, 5, 7, 10, 15, 20]
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks]); ax.set_yticklabels([str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("measured initial slope of the melting line  $dP/dT$  [MPa/K]")
    ax.set_ylabel("predicted  $dP/dT$  [MPa/K]")
    h, l = ax.get_legend_handles_labels()
    order = [3, 2, 1, 0] + list(range(4, len(h)))
    ax.legend([h[i] for i in order], [l[i] for i in order], loc="upper left", handletextpad=0.5)
    ax.set_aspect("equal")
    save(fig, "fig2_slopes")


# ------------------------------------------------------------------------------------------------
# Fig. 3  Melting curves: measured vs predicted (no melting-curve input)
# ------------------------------------------------------------------------------------------------
ORDER = ["Neon", "Argon", "Krypton", "Nitrogen", "CarbonMonoxide", "Oxygen", "Methane", "CarbonDioxide", "CycloHexane",
         "Ethylene", "Ethane", "n-Propane", "Propylene", "IsoButane", "Isopentane", "n-Pentane", "Methanol", "Ethanol"]


def fig3():
    names = [n for n in ORDER if n in curves]
    ncol = 5
    nrow = math.ceil((len(names) + 1) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(9.2, 1.95 * nrow + 0.3))
    axes = axes.flat
    for ax, name in zip(axes, names):
        c = curves[name]
        Tcap = c["Tcap"]
        Pe = np.array(c["exp_P"]) / 1e6
        Te = np.array(c["exp_T"])
        pmax = Pe[-1] * 1.18
        T, P = np.array(c["T"]), np.array(c["P"]) / 1e6
        Ta, Pa = np.array(c["ad_T"]), np.array(c["ad_P"]) / 1e6
        m = P <= pmax
        ma = Pa <= pmax
        ax.plot(Pa[ma], Ta[ma], color=C2, lw=1.5, ls=(0, (4, 2)))
        ax.plot(P[m], T[m], color=C1, lw=2)
        ax.plot(Pe, Te, color=INK, lw=1.3)
        ax.set_title(disp(name) + (" †" if rows[name]["screen_ok"] == 0 else ""), loc="left", fontsize=8.3)
        e = rows[name]["curve_shift_err_cap"]
        ax.text(0.96, 0.07, f"{e*100:+.0f} %", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.6, color=INK2)
        ax.tick_params(labelsize=7)
        ax.set_xlim(0, pmax)
        ax.margins(y=0.06)
    lax = axes[len(names)]
    lax.axis("off")
    lax.plot([], [], color=INK, lw=1.3, label="measured")
    lax.plot([], [], color=C1, lw=2, label="one-line closure")
    lax.plot([], [], color=C2, lw=1.5, ls=(0, (4, 2)), label="liquid-only\nadiabat rule")
    lax.legend(loc="center left", handlelength=2.4, labelspacing=0.9)
    for ax in list(axes)[len(names) + 1:]:
        ax.axis("off")
    fig.supxlabel("pressure  [MPa]", fontsize=9, color=INK2, y=0.01)
    fig.supylabel("melting temperature  [K]", fontsize=9, color=INK2, x=0.005)
    fig.tight_layout(w_pad=0.6, h_pad=0.9)
    save(fig, "fig3_melting_curves")


# ------------------------------------------------------------------------------------------------
# Fig. 4  Error of the predicted pressure-induced melting-point rise
# ------------------------------------------------------------------------------------------------
def fig4():
    sel = [rows[n] for n in ORDER if n in curves and np.isfinite(rows[n]["curve_shift_err_cap"])]
    sel.sort(key=lambda r: abs(r["curve_shift_err_cap"]), reverse=True)
    fig, ax = plt.subplots(figsize=(6.4, 0.27 * len(sel) + 1.1))
    y = np.arange(len(sel))
    for i, r in enumerate(sel):
        a, b = r["adiabat_shift_err_cap"] * 100, r["curve_shift_err_cap"] * 100
        ax.plot([a, b], [i, i], color=LINK, lw=1.6, zorder=1, solid_capstyle="round")
    ax.plot([r["adiabat_shift_err_cap"] * 100 for r in sel], y, "s", ms=6.2, color=C2, mec=SURF, mew=1.3, ls="none",
            label="liquid-only adiabat rule", zorder=2)
    ax.plot([r["curve_shift_err_cap"] * 100 for r in sel], y, "o", ms=6.6, color=C1, mec=SURF, mew=1.3, ls="none",
            label="one-line closure (this work)", zorder=3)
    ax.axvline(0, color=INK2, lw=0.9, zorder=0)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{disp(r['name'])}{' †' if r['screen_ok'] == 0 else ''}  ({r['curve_Tcap']/r['Tt']:.2f} $T_t$, {r['curve_Pcap_exp']/1e6:.0f} MPa)" for r in sel], fontsize=7.8)
    ax.set_xlabel("error of the predicted melting-point rise $T_m(P)-T_t$ at the top of the measured range  [%]")
    ax.grid(axis="y", visible=False)
    ax.set_ylim(-0.7, len(sel) - 0.3)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, columnspacing=2.0)
    save(fig, "fig4_shift_errors")


# ------------------------------------------------------------------------------------------------
# Fig. 5  Blind test: benzene and toluene (Osugi et al. 1968)
# ------------------------------------------------------------------------------------------------
def fig5():
    b = json.load(open("results/blind_aromatics.json"))
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1))
    for ax, name in zip(axes, ["Benzene", "Toluene"]):
        c = b[name]
        Tm = max(p["T"] for p in c["points"]) * 1.03
        Pm = max(p["P_meas"] for p in c["points"]) / 1e6 * 1.22
        T, P = np.array(c["T"]), np.array(c["P"]) / 1e6
        Ta, Pa = np.array(c["ad_T"]), np.array(c["ad_P"]) / 1e6
        s = c["simon"]
        Ts = np.linspace(c["Tt"], Tm, 100)
        ax.plot(s["a"] / 1e6 * ((Ts / s["T0"]) ** s["c"] - 1), Ts, color=NEUT, lw=1.0, label="Simon fit to measurements")
        ax.plot(Pa[Pa <= Pm], Ta[Pa <= Pm], color=C2, lw=1.5, ls=(0, (4, 2)), label="liquid-only adiabat rule")
        ax.plot(P[P <= Pm], T[P <= Pm], color=C1, lw=2, label="one-line closure (prediction)")
        ax.plot([p["P_meas"] / 1e6 for p in c["points"]], [p["T"] for p in c["points"]], "D", ms=6.5, color=INK, mec=SURF, mew=1.4,
                ls="none", label="measured (Osugi et al. 1968)")
        ax.set_title(name, loc="left")
        ax.set_xlabel("pressure  [MPa]")
        ax.set_ylabel("melting temperature  [K]")
        ax.set_xlim(0, Pm)
    axes[1].legend(loc="lower right", fontsize=7.6)
    fig.tight_layout()
    save(fig, "fig5_blind_aromatics")


# ------------------------------------------------------------------------------------------------
# Fig. 6  ln(predicted / measured slope) with the propagated input uncertainties
# ------------------------------------------------------------------------------------------------
def fig6():
    bud = stats["budget"]["per_substance"]
    XMAX = 50.0
    names = sorted(bud, key=lambda n: bud[n]["log_ratio"])
    fig, ax = plt.subplots(figsize=(6.4, 0.27 * len(names) + 1.2))
    for i, n in enumerate(names):
        b = bud[n]
        um = b["u_meas"] if b["u_meas"] == b["u_meas"] else 0.0
        tot = math.hypot(b["u_pred"], um)
        if 100 * (math.exp(b["log_ratio"]) - 1) > 50.0:
            pass
        ax.plot([100 * (math.exp(b["log_ratio"] - tot) - 1), 100 * (math.exp(b["log_ratio"] + tot) - 1)], [i, i], color=LINK, lw=1.6,
                solid_capstyle="round", zorder=1)
        ax.plot([100 * (math.exp(b["log_ratio"] - b["u_pred"]) - 1), 100 * (math.exp(b["log_ratio"] + b["u_pred"]) - 1)], [i, i], color=C1, lw=3.2,
                solid_capstyle="butt", zorder=2, alpha=0.55)
        hollow = rows[n]["screen_ok"] == 0
        val = 100 * (math.exp(b["log_ratio"]) - 1)
        if val > XMAX:                                    # off the frame: marker at the edge, value written out
            ax.annotate(f"{val:+.0f} %", (XMAX - 1.5, i), xytext=(XMAX - 9, i), fontsize=7.6, color=INK2, ha="right", va="center",
                        arrowprops=dict(arrowstyle="->", color=INK2, lw=0.9))
            continue
        ax.plot([val], [i], "o", ms=6.4, color=SURF if hollow else C1, mec=C1 if hollow else SURF, mew=1.3, zorder=3)
    ax.axvline(0, color=INK2, lw=0.9, zorder=0)
    ax.axvspan(-15, 15, color=BAND, lw=0, zorder=-1)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([f"{disp(n)}{' †' if rows[n]['screen_ok'] == 0 else ''}  ({bud[n]['melt_class'] or '–'})" for n in names], fontsize=7.8)
    ax.set_xlabel("predicted / measured initial slope of the melting line $-$ 1  [%]")
    ax.grid(axis="y", visible=False)
    ax.set_ylim(-0.7, len(names) - 0.3)
    ax.set_xlim(-50, XMAX)
    ax.plot([], [], color=C1, lw=3.2, alpha=0.55, label="propagated input uncertainty of the prediction")
    ax.plot([], [], color=LINK, lw=1.6, label="combined with the uncertainty of the measured slope")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=1, handlelength=2.2)
    save(fig, "fig6_budget")


if __name__ == "__main__":
    for theme in ("light", "dark"):
        set_theme(theme)
        fig1(); fig2(); fig3(); fig4(); fig5(); fig6()
