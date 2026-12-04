"""One-line closure for melting ("crystal on the liquid's virial-energy line").

All thermodynamic input for the LIQUID comes from a multiparameter reference equation of state
(CoolProp, Helmholtz-energy formulations).  The CRYSTAL is never simulated or fitted to
melting-curve data; it is described by

    a_s(rho, T) = g(rho) + c1*h(rho) + R*T*[ (f/2)*ln(h(rho)/T) + c0 ]          (residual Helmholtz energy)

where g(rho) and h(rho) are *liquid* functions read off the configurational adiabat (line of constant
residual entropy) through the triple-point liquid:

    h(rho) = T_ad(rho)          temperature on that adiabat
    g(rho) = u_ad(rho)          residual internal energy on that adiabat

and the two constants (c0, c1) are fixed by ONE calorimetric number, the enthalpy of fusion at the
triple point (plus the trivial conditions of equal pressure and chemical potential there).

Units: SI, molar (J/mol, mol/m^3, Pa, K).
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
import CoolProp.CoolProp as CP
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, fsolve

warnings.filterwarnings("ignore")


class Liquid:
    """Thin wrapper around a CoolProp Helmholtz EOS exposing residual ("excess") quantities."""

    def __init__(self, name: str):
        self.name = name
        self.AS = CP.AbstractState("HEOS", name)
        self.R = self.AS.gas_constant()
        self.Tt = self.AS.Ttriple()
        self.Tc = self.AS.T_critical()
        self.AS.update(CP.QT_INPUTS, 0, self.Tt)
        self.rho0 = self.AS.rhomolar()      # saturated liquid density at the triple point
        self.pt = self.AS.p()               # triple-point pressure
        try:
            self.pmax = self.AS.pmax()
        except Exception:
            self.pmax = float("nan")
        self.has_melt = bool(self.AS.has_melting_line())

    # -- residual properties at (rho, T) ---------------------------------------------------------
    def props(self, rho: float, T: float) -> dict:
        AS, R = self.AS, self.R
        AS.update(CP.DmolarT_INPUTS, rho, T)
        a = R * T * AS.alphar()                       # residual Helmholtz energy
        u = R * T * AS.tau() * AS.dalphar_dTau()      # residual internal energy  (= potential energy)
        p = AS.p()
        W = p / rho - R * T                           # molar virial
        cv = AS.cvmolar() - (AS.cp0molar() - R)       # residual isochoric heat capacity
        dpdT = AS.first_partial_deriv(CP.iP, CP.iT, CP.iDmolar)
        KT = rho * AS.first_partial_deriv(CP.iP, CP.iDmolar, CP.iT)
        gam = (dpdT - rho * R) / (rho * cv)           # density-scaling exponent (dW/dU)_rho
        return dict(a=a, u=u, W=W, p=p, s=(u - a) / T, cv=cv, gam=gam, betaV=dpdT, KT=KT, mu=a + W)

    def T_adiabat(self, rho: float, s0: float, Tlo: float, Thi: float) -> float:
        f = lambda T: self.props(rho, T)["s"] - s0
        return brentq(f, Tlo, Thi, xtol=1e-9, rtol=1e-12)

    # -- experimental melting line (correlation shipped with the reference EOS) --------------------
    def p_melt_exp(self, T: float) -> float:
        return self.AS.melting_line(CP.iP, CP.iT, T)

    def melt_slope_exp(self) -> float:
        """Measured initial slope dP/dT of the melting line at the triple point (Version 3).

        The correlation segment of the crystal that coexists with the liquid at the triple point (Tt, pt) is
        selected (coexisting_melt_segment) and differentiated analytically at Tt, on the side of Tt on which that
        segment is defined: above Tt for every fluid of the paper except water, below it for ice Ih."""
        seg, side = coexisting_melt_segment(melting_segments(self.name), self.Tt, self.pt)
        return melt_segment_dpdT(seg, self.Tt)

    def melt_slope_forward(self) -> float:
        """The evaluator of Versions 1 and 2, kept only to report what the correction changed: a forward difference
        of CoolProp's melting_line over [1.001 Tt, 1.003 Tt].  It is the slope near 1.002 Tt of whichever segment
        CoolProp uses above Tt (for water that is ice VI)."""
        d = self.Tt * 1e-3
        return (self.p_melt_exp(self.Tt + 3 * d) - self.p_melt_exp(self.Tt + d)) / (2 * d)


@dataclass
class AdiabatTable:
    rho: np.ndarray
    T: np.ndarray
    u: np.ndarray
    W: np.ndarray
    gam: np.ndarray
    p: np.ndarray

    def __post_init__(self):
        x = np.log(self.rho)
        self._h = CubicSpline(x, np.log(self.T))
        self._g = CubicSpline(x, self.u)
        self._W = CubicSpline(x, self.W)
        self._gam = CubicSpline(x, self.gam)
        self._p = CubicSpline(x, self.p)

    def h(self, rho):
        return np.exp(self._h(np.log(rho)))

    def g(self, rho):
        return self._g(np.log(rho))

    def W_ad(self, rho):
        return self._W(np.log(rho))

    def gamma(self, rho):
        return self._gam(np.log(rho))

    def p_ad(self, rho):
        return self._p(np.log(rho))


def build_adiabat(liq: Liquid, rho_max_ratio: float = 1.6, n: int = 160) -> AdiabatTable:
    """Trace the configurational adiabat through the triple-point liquid towards higher density."""
    l0 = liq.props(liq.rho0, liq.Tt)
    s0 = l0["s"]
    rhos, Ts, us, Ws, gs, ps = [liq.rho0], [liq.Tt], [l0["u"]], [l0["W"]], [l0["gam"]], [l0["p"]]
    Tprev = liq.Tt
    for rho in np.linspace(liq.rho0, liq.rho0 * rho_max_ratio, n)[1:]:
        try:
            T = liq.T_adiabat(rho, s0, Tprev * 0.999, Tprev * 1.6)
            q = liq.props(rho, T)
        except Exception:
            break
        if not all(np.isfinite([q["u"], q["W"], q["gam"]])) or q["gam"] <= 0 or q["cv"] <= 0:
            break
        rhos.append(rho); Ts.append(T); us.append(q["u"]); Ws.append(q["W"]); gs.append(q["gam"]); ps.append(q["p"])
        Tprev = T
    return AdiabatTable(*map(np.array, (rhos, Ts, us, Ws, gs, ps)))


@dataclass
class TripleClosure:
    rho_s: float          # predicted crystal density at the triple point
    dV: float             # predicted volume of fusion  (m^3/mol)
    x: float              # dV / V_liquid
    slope: float          # predicted initial melting slope dP/dT (Pa/K)
    slope_L0: float       # liquid-only adiabat rule  beta_V + K_T/(gamma*T)
    T_ad: float           # temperature of the reference liquid state at rho_s
    p_ad: float           # pressure of that reference state
    gam_s: float          # gamma at rho_s
    u_s: float            # crystal residual internal energy


def close_triple_point(liq: Liquid, ad: AdiabatTable, Hfus: float) -> TripleClosure | None:
    """Solve the one-line closure at the triple point:  crystal energy from calorimetry -> crystal density."""
    R, Tt, rl, pt = liq.R, liq.Tt, liq.rho0, liq.pt
    l0 = liq.props(rl, Tt)

    def F(rho):
        Ws = pt / rho - R * Tt
        us = l0["u"] - (Hfus - pt * (1 / rl - 1 / rho))
        return ad.g(rho) + (Ws - ad.W_ad(rho)) / ad.gamma(rho) - us

    grid = np.linspace(rl * 1.001, ad.rho[-1] * 0.999, 400)
    vals = np.array([F(r) for r in grid])
    idx = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
    if len(idx) == 0:
        return None
    rs = brentq(F, grid[idx[0]], grid[idx[0] + 1], xtol=1e-9)
    dV = 1 / rl - 1 / rs
    us = l0["u"] - (Hfus - pt * dV)
    L0 = l0["betaV"] + l0["KT"] / (l0["gam"] * Tt)
    return TripleClosure(rho_s=rs, dV=dV, x=dV * rl, slope=Hfus / (Tt * dV), slope_L0=L0,
                         T_ad=float(ad.h(rs)), p_ad=float(ad.p_ad(rs)), gam_s=float(ad.gamma(rs)), u_s=us)


class Crystal:
    """Harmonic crystal living on the liquid's scaling functions g(rho), h(rho)."""

    def __init__(self, liq: Liquid, ad: AdiabatTable, tc: TripleClosure, f: float):
        self.liq, self.ad, self.f = liq, ad, f
        R, Tt = liq.R, liq.Tt
        rs = tc.rho_s
        Ws = liq.pt / rs - R * Tt
        self.c1 = ((Ws - ad.W_ad(rs)) / ad.gamma(rs) - 0.5 * f * R * Tt) / ad.h(rs)
        self.c0 = 0.0
        l0 = liq.props(liq.rho0, Tt)
        mu_l = R * Tt * math.log(liq.rho0) + l0["mu"]
        mu_s = R * Tt * math.log(rs) + self.mu(rs, Tt)
        self.c0 = (mu_l - mu_s) / (R * Tt)

    def a(self, rho, T):
        R, f, ad = self.liq.R, self.f, self.ad
        return ad.g(rho) + self.c1 * ad.h(rho) + R * T * (0.5 * f * np.log(ad.h(rho) / T) + self.c0)

    def u(self, rho, T):
        return self.ad.g(rho) + self.c1 * self.ad.h(rho) + 0.5 * self.f * self.liq.R * T

    def W(self, rho, T):
        ad = self.ad
        return ad.W_ad(rho) + ad.gamma(rho) * (self.c1 * ad.h(rho) + 0.5 * self.f * self.liq.R * T)

    def p(self, rho, T):
        return rho * (self.liq.R * T + self.W(rho, T))

    def mu(self, rho, T):
        return self.a(rho, T) + self.W(rho, T)

    def s(self, rho, T):
        R, f = self.liq.R, self.f
        return R * (0.5 * f - 0.5 * f * np.log(self.ad.h(rho) / T) - self.c0)


def melting_curve(liq: Liquid, cr: Crystal, tc: TripleClosure, T_end: float, n: int = 60):
    """March along the predicted melting line from the triple point up to T_end."""
    R = liq.R
    out = []
    guess = np.array([liq.rho0, tc.rho_s])
    rho_cap = cr.ad.rho[-1] * 0.995
    for T in np.linspace(liq.Tt, T_end, n):
        def eqs(z):
            rl, rs = z
            if rs >= rho_cap or rl <= 0 or rs <= rl:
                return [1e3, 1e3]
            l = liq.props(rl, T)
            e1 = (l["p"] - cr.p(rs, T)) / (rl * R * T)
            e2 = (R * T * math.log(rl / rs) + l["mu"] - cr.mu(rs, T)) / (R * T)
            return [e1, e2]
        try:
            sol, info, ier, _ = fsolve(eqs, guess, full_output=True, xtol=1e-11)
        except Exception:
            break
        if ier != 1 or max(abs(v) for v in info["fvec"]) > 1e-7:
            break
        rl, rs = sol
        l = liq.props(rl, T)
        dS = (l["s"] - cr.s(rs, T)) + R * math.log(rs / rl)
        out.append((T, l["p"], rl, rs, dS / R, (1 / rl - 1 / rs) * rl))
        guess = sol + (sol - guess) * 0.5 if len(out) > 1 else sol
        guess = sol
    return np.array(out)


# ================================================================================================
# Additions for version 2 of the study.  Nothing above this line was changed in Version 2.  Version 3 changed one
# method above it, Liquid.melt_slope_exp (now the analytic slope of the coexisting segment, computed with the helpers
# that follow melting_segments below), and added Liquid.melt_slope_forward, the forward difference of Versions 1-2;
# nothing else above this line differs.
# ================================================================================================

def melting_segments(name: str) -> list:
    """Segments of the melting-pressure correlation shipped with CoolProp, as stored in its fluid file."""
    import json
    j = json.loads(CP.get_fluid_param_string(name, "JSON"))[0]
    ml = j.get("ANCILLARIES", {}).get("melting_line")
    if not ml:
        return []
    return [dict(p, form=ml.get("type", ""), ref=ml.get("BibTeX", "")) for p in ml["parts"]]


# -- the measured initial slope (Version 3) ------------------------------------------------------------------------
def melt_segment_p(seg: dict, T: float) -> float:
    """Pressure (Pa) of one segment of a melting-pressure correlation in the three forms CoolProp uses:
        Simon                p = p0 + a ((T/T0)^c - 1)
        polynomial_in_Tr     p = p0 (1 + sum_i a_i ((T/T0)^t_i - 1))
        polynomial_in_Theta  p = p0 (1 + sum_i a_i (T/T0 - 1)^t_i)        (defined for T >= T0 only)"""
    form, T0, p0 = seg["form"], seg["T_0"], seg["p_0"]
    if form == "Simon":
        return p0 + seg["a"] * ((T / T0) ** seg["c"] - 1.0)
    if form == "polynomial_in_Tr":
        return p0 * (1.0 + sum(a * ((T / T0) ** t - 1.0) for a, t in zip(seg["a"], seg["t"])))
    if form == "polynomial_in_Theta":
        th = T / T0 - 1.0
        if th < 0:
            raise ValueError("polynomial_in_Theta below its T_0")
        return p0 * (1.0 + sum(a * th ** t for a, t in zip(seg["a"], seg["t"])))
    raise ValueError(f"melting-line form {form} is not implemented")


def melt_segment_dpdT(seg: dict, T: float) -> float:
    """Analytic dP/dT of one segment (Pa/K).  At T = T0 a polynomial_in_Theta term contributes a_i p0/T0 if t_i = 1
    and nothing if t_i > 1 (Python evaluates 0.0 ** 0 as 1)."""
    form, T0, p0 = seg["form"], seg["T_0"], seg["p_0"]
    if form == "Simon":
        return seg["a"] * seg["c"] * (T / T0) ** (seg["c"] - 1.0) / T0
    if form == "polynomial_in_Tr":
        return p0 * sum(a * t * (T / T0) ** (t - 1.0) for a, t in zip(seg["a"], seg["t"])) / T0
    if form == "polynomial_in_Theta":
        th = T / T0 - 1.0
        if th < 0 or any(t < 1 for t in seg["t"]):
            raise ValueError("polynomial_in_Theta: derivative undefined here")
        return p0 * sum(a * t * th ** (t - 1.0) for a, t in zip(seg["a"], seg["t"])) / T0
    raise ValueError(f"melting-line form {form} is not implemented")


def coexisting_melt_segment(segs: list, Tt: float, pt: float, tol: float = 1e-6):
    """The segment of a melting-pressure correlation that belongs to the crystal coexisting with the liquid at the
    triple point (Tt, pt), and the side of Tt on which it is defined (+1: T > Tt, -1: T < Tt).

    A segment qualifies when Tt lies in its temperature range (end points included, relative tolerance tol); of the
    qualifying segments the one whose pressure at Tt is closest to pt is taken.  For water this is ice Ih, whose
    segment runs from 273.16 K down to 251.165 K; CoolProp's melting_line() switches to the ice VI segment just
    above Tt, which is what the forward-difference evaluator of Versions 1 and 2 differentiated."""
    best = None
    for s in segs:
        lo, hi = sorted((float(s["T_min"]), float(s["T_max"])))
        if not (lo - tol * Tt <= Tt <= hi + tol * Tt):
            continue
        try:
            dp = abs(melt_segment_p(s, Tt) - pt)
        except ValueError:
            continue
        side = 1 if (Tt - lo) <= (hi - Tt) else -1
        if best is None or dp < best[0]:
            best = (dp, s, side)
    if best is None:
        raise ValueError("no melting-line segment contains the triple-point temperature")
    return best[1], best[2]


def melt_slope_report(liq: Liquid) -> dict:
    """What the measured initial slope rests on: the coexisting segment, the side on which it is differentiated,
    its pressure at Tt, the temperature T* at which the segment passes through the triple-point pressure (its own
    triple point), the slope there, and the forward-difference value of Versions 1 and 2."""
    segs = melting_segments(liq.name)
    seg, side = coexisting_melt_segment(segs, liq.Tt, liq.pt)
    T = liq.Tt
    for _ in range(60):                                   # Newton: melt_segment_p(T*) = pt
        try:
            dT = (melt_segment_p(seg, T) - liq.pt) / melt_segment_dpdT(seg, T)
        except ValueError:                                # polynomial_in_Theta cannot go below its T_0
            T = seg["T_0"]
            break
        T -= dT
        if seg["form"] == "polynomial_in_Theta" and T < seg["T_0"]:
            T = seg["T_0"]
            break
        if abs(dT) < 1e-12 * liq.Tt:
            break
    return dict(segment=segs.index(seg), n_segments=len(segs), side=side, form=seg["form"],
                slope=melt_segment_dpdT(seg, liq.Tt), p_seg_at_Tt=melt_segment_p(seg, liq.Tt),
                T_star=T, slope_at_T_star=melt_segment_dpdT(seg, T), slope_forward=liq.melt_slope_forward())


def adiabat_identity_error(ad: AdiabatTable) -> float:
    """Check of the exact identity dU = W dln(rho) along a configurational adiabat (Eq. 4 of the paper).

    Returns max |U_ad - U_l - int W_ad dln(rho)| divided by the energy span of the table: a measure of how
    well the tabulated adiabat (root finding + splines) respects thermodynamics."""
    x = np.log(ad.rho)
    integral = ad._W.antiderivative()(x) - ad._W.antiderivative()(x[0])
    span = max(abs(ad.u[-1] - ad.u[0]), 1e-30)
    return float(np.max(np.abs(ad.u - ad.u[0] - integral)) / span)


def close_triple_point_perturbed(liq: Liquid, ad: AdiabatTable, Hfus: float, eps_gamma: float = 0.0,
                                 eps_W: float = 0.0, kappa=None) -> TripleClosure | None:
    """The closure of Eq. (7) with the two liquid functions it depends on multiplied by constant factors.

    At the triple point Eq. (7) involves the liquid only through W_ad(rho) (U_ad is its integral, Eq. 4) and
    gamma_ad(rho).  The equation is solved here with

        gamma_ad -> (1 + eps_gamma) * gamma_ad
        W_ad - W_l -> (1 + eps_W) * (W_ad - W_l),      U_ad - U_l = int W_ad dln(rho)   (kept consistent)

    which is how equation-of-state uncertainty is propagated (uncertainty.py).  With both factors zero it
    reproduces close_triple_point() up to the accuracy of the identity checked by adiabat_identity_error().

    kappa, if given, is a callable rho -> (d gamma / dU)_rho at the adiabat state: the isochoric curvature of
    the liquid's W-U line.  The line is then continued quadratically,
        W = W_ad + gamma (U - U_ad) + (kappa/2) (U - U_ad)^2,
    which is the exploratory variant reported in Appendix D of the paper."""
    R, Tt, rl, pt = liq.R, liq.Tt, liq.rho0, liq.pt
    l0 = liq.props(rl, Tt)
    x = np.log(ad.rho)
    W0 = ad.W[0]
    Wp = CubicSpline(x, W0 + (1.0 + eps_W) * (ad.W - W0))
    anti = Wp.antiderivative()
    Up = lambda rho: l0["u"] + (anti(np.log(rho)) - anti(x[0]))
    gam = lambda rho: (1.0 + eps_gamma) * ad.gamma(rho)

    def F(rho):
        Ws = pt / rho - R * Tt
        us = l0["u"] - (Hfus - pt * (1 / rl - 1 / rho))
        du = us - Up(rho)
        W_line = Wp(np.log(rho)) + gam(rho) * du
        if kappa is not None:
            W_line = W_line + 0.5 * kappa(rho) * du * du
        return W_line - Ws

    grid = np.linspace(rl * 1.001, ad.rho[-1] * 0.999, 400)
    vals = np.array([F(r) for r in grid])
    idx = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
    if len(idx) == 0:
        return None
    rs = brentq(F, grid[idx[0]], grid[idx[0] + 1], xtol=1e-9)
    dV = 1 / rl - 1 / rs
    us = l0["u"] - (Hfus - pt * dV)
    L0 = l0["betaV"] + l0["KT"] / (l0["gam"] * Tt)
    return TripleClosure(rho_s=rs, dV=dV, x=dV * rl, slope=Hfus / (Tt * dV), slope_L0=L0,
                         T_ad=float(ad.h(rs)), p_ad=float(ad.p_ad(rs)), gam_s=float(gam(rs)), u_s=us)


def isochoric_curvature(liq: Liquid, ad: AdiabatTable, n: int = 60):
    """(d gamma / dU)_rho of the liquid at the adiabat state, as a function of density (callable).

    Central difference in temperature at fixed density, step 0.5 %; cubic spline in ln(rho)."""
    rhos = np.linspace(ad.rho[0], ad.rho[-1], n)
    k = []
    for rho in rhos:
        T = float(ad.h(rho))
        a, b = liq.props(rho, T * 0.995), liq.props(rho, T * 1.005)
        k.append((b["gam"] - a["gam"]) / (b["u"] - a["u"]))
    sp = CubicSpline(np.log(rhos), np.array(k))
    return lambda rho: float(sp(np.log(rho)))


def closure_roots(liq: Liquid, ad: AdiabatTable, Hfus: float) -> list:
    """All roots of Eq. (7) on the tabulated adiabat, as densities relative to the triple-point liquid.

    close_triple_point() takes the smallest one.  Further roots can appear far up the adiabat, where the equation
    of state is used far outside its range; they are reported, not used."""
    R, Tt, rl, pt = liq.R, liq.Tt, liq.rho0, liq.pt
    l0 = liq.props(rl, Tt)

    def F(rho):
        Ws = pt / rho - R * Tt
        us = l0["u"] - (Hfus - pt * (1 / rl - 1 / rho))
        return ad.g(rho) + (Ws - ad.W_ad(rho)) / ad.gamma(rho) - us

    grid = np.linspace(rl * 1.001, ad.rho[-1] * 0.999, 400)
    vals = np.array([F(r) for r in grid])
    idx = np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
    return [float(brentq(F, grid[i], grid[i + 1], xtol=1e-9) / rl) for i in idx]


# ================================================================================================
# Additions for Version 3: roots, bulk moduli and the fate of the predicted branch.  They call the
# functions above and change none of them.
# ================================================================================================

def closure_function(liq: Liquid, ad: AdiabatTable, Hfus: float):
    """F(rho) of Eq. (7) in J/mol, exactly as in close_triple_point() and closure_roots()."""
    R, Tt, rl, pt = liq.R, liq.Tt, liq.rho0, liq.pt
    u_l = liq.props(rl, Tt)["u"]

    def F(rho):
        Ws = pt / rho - R * Tt
        us = u_l - (Hfus - pt * (1 / rl - 1 / rho))
        return float(ad.g(rho) + (Ws - ad.W_ad(rho)) / ad.gamma(rho) - us)
    return F


def closure_at(liq: Liquid, ad: AdiabatTable, Hfus: float, rho_s: float) -> TripleClosure:
    """The TripleClosure that close_triple_point() would return if rho_s were the selected root."""
    R, Tt, rl, pt = liq.R, liq.Tt, liq.rho0, liq.pt
    l0 = liq.props(rl, Tt)
    dV = 1 / rl - 1 / rho_s
    L0 = l0["betaV"] + l0["KT"] / (l0["gam"] * Tt)
    return TripleClosure(rho_s=rho_s, dV=dV, x=dV * rl, slope=Hfus / (Tt * dV), slope_L0=L0, T_ad=float(ad.h(rho_s)),
                         p_ad=float(ad.p_ad(rho_s)), gam_s=float(ad.gamma(rho_s)), u_s=l0["u"] - (Hfus - pt * dV))


def crystal_KT(cr: Crystal, rho: float, T: float, h: float = 1e-5) -> float:
    """Isothermal bulk modulus K_T = (dP/d ln rho)_T of the crystal of Eq. (11) (central difference)."""
    return float((cr.p(rho * math.exp(h), T) - cr.p(rho * math.exp(-h), T)) / (2 * h))


def adiabat_extent(liq: Liquid, rho_max_ratio: float = 1.8, n: int = 220) -> dict:
    """Where build_adiabat() stops and why: the same loop, with the reason recorded."""
    l0 = liq.props(liq.rho0, liq.Tt)
    s0, Tprev, last = l0["s"], liq.Tt, liq.rho0
    for rho in np.linspace(liq.rho0, liq.rho0 * rho_max_ratio, n)[1:]:
        try:
            T = liq.T_adiabat(rho, s0, Tprev * 0.999, Tprev * 1.6)
            q = liq.props(rho, T)
        except Exception:
            return dict(end_ratio=last / liq.rho0, reason="temperature on the adiabat not found")
        if not all(np.isfinite([q["u"], q["W"], q["gam"]])):
            return dict(end_ratio=last / liq.rho0, reason="non-finite liquid properties")
        if q["gam"] <= 0:
            return dict(end_ratio=last / liq.rho0, reason="gamma not positive", T_end=T)
        if q["cv"] <= 0:
            return dict(end_ratio=last / liq.rho0, reason="residual heat capacity not positive", T_end=T)
        last, Tprev = rho, T
    return dict(end_ratio=last / liq.rho0, reason="requested end of the table", T_end=Tprev)


def closure_root_table(liq: Liquid, ad: AdiabatTable, Hfus: float, f: float) -> list:
    """Every root of Eq. (7) on the tabulated adiabat (closure_roots(); the first is the one close_triple_point()
    selects), each with the residual of Eq. (7) at the computed root divided by R*Tt (a sign change across a pole of
    1/gamma would show a large residual), its reference state on the adiabat and the equation-of-state limits, and the
    isothermal bulk moduli at the triple point of the crystal of Eq. (11) built on that root and of the liquid."""
    F = closure_function(liq, ad, Hfus)
    l0 = liq.props(liq.rho0, liq.Tt)
    out = []
    for k, ratio in enumerate(closure_roots(liq, ad, Hfus)):
        rs = ratio * liq.rho0
        tc = closure_at(liq, ad, Hfus, rs)
        cr = Crystal(liq, ad, tc, f)
        ref = liq.props(rs, tc.T_ad)
        out.append(dict(index=k, selected=int(k == 0), rho_ratio=ratio, residual=F(rs) / (liq.R * liq.Tt),
                        slope=tc.slope, x=tc.x, T_ref=tc.T_ad, p_ref=tc.p_ad, gamma_ref=tc.gam_s,
                        p_ref_over_pmax=tc.p_ad / liq.pmax, T_ref_over_Tmax=tc.T_ad / liq.AS.Tmax(),
                        KT_crystal=crystal_KT(cr, rs, liq.Tt), KT_liquid=l0["KT"], KT_liquid_ref=ref["KT"],
                        p_crystal_minus_pt=float(cr.p(rs, liq.Tt)) - liq.pt))
    return out


def _liquid_density(liq: Liquid, p: float, T: float, rho_lo: float, rho_hi: float):
    """Liquid density at (p, T) from the equation of state in (rho, T) form (a (p, T) flash in CoolProp refuses states
    below its own melting line), searched between rho_lo and rho_hi; None if p is outside that range."""
    f = lambda r: liq.props(r, T)["p"] - p
    try:
        a = f(rho_lo)
    except Exception:
        return None
    if not np.isfinite(a) or a > 0:
        return None
    hi = rho_lo
    while hi < rho_hi:                                    # expand the bracket upward until the pressure is passed
        hi = min(hi * 1.05, rho_hi)
        try:
            b = f(hi)
        except Exception:
            return None
        if not np.isfinite(b):
            return None
        if b > 0:
            try:
                return brentq(f, hi / 1.05, hi, xtol=1e-10 * rho_lo)
            except Exception:
                return None
    return None


def coexistence_roots(liq: Liquid, cr: Crystal, T: float, n: int = 90, extra=()) -> list:
    """All coexistence states of the crystal of Eq. (11) with the liquid at temperature T: crystal densities rho_s on
    the tabulated adiabat at which the liquid at the crystal's pressure has the crystal's chemical potential.  Scan
    of rho_s (liquid density from the equation of state at the crystal's pressure, on the liquid side of the
    saturation curve), sign changes of the chemical-potential difference refined by bisection.  Each root: rho_s,
    rho_l, p, the remaining chemical-potential difference /(R T), and the two isothermal bulk moduli.  extra: further
    crystal densities added to the scan (next to a state that is already known, so that it is bracketed)."""
    R = liq.R
    if T < liq.Tc:
        liq.AS.update(CP.QT_INPUTS, 0, T)
        rho_lo = liq.AS.rhomolar()
    else:
        rho_lo = liq.AS.rhomolar_critical()
    rho_hi = 3.0 * liq.rho0
    hi = cr.ad.rho[-1] * 0.995

    def dmu(rs):
        p = float(cr.p(rs, T))
        if not np.isfinite(p) or p <= 0:
            return None
        rl = _liquid_density(liq, p, T, rho_lo, rho_hi)
        if rl is None:
            return None
        l = liq.props(rl, T)
        return (R * T * math.log(rl / rs) + l["mu"] - float(cr.mu(rs, T))) / (R * T), rl, p

    grid = np.array(sorted(set(np.linspace(liq.rho0 * 1.0005, hi, n)) | {float(r) for r in extra if liq.rho0 < r < hi}))
    n = len(grid)
    vals = [dmu(r) for r in grid]
    out = []
    for i in range(n - 1):
        a, b = vals[i], vals[i + 1]
        if a is None or b is None or a[0] * b[0] > 0:
            continue
        try:
            rs = brentq(lambda r: dmu(r)[0], grid[i], grid[i + 1], xtol=1e-10 * grid[i])
        except Exception:
            continue
        d, rl, p = dmu(rs)
        out.append(dict(rho_s=rs, rho_l=rl, p=p, residual=d, KT_crystal=crystal_KT(cr, rs, T),
                        KT_liquid=liq.props(rl, T)["KT"], rho_s_over_table_end=rs / cr.ad.rho[-1]))
    return out


def melting_branch_end(liq: Liquid, cr: Crystal, tc: TripleClosure, T_lim: float, dT_min: float = 1e-3) -> dict:
    """Follow the predicted melting line (the equations of melting_curve()) from the triple point with an adaptive
    step up to T_lim and classify where it ends.  'continues': T_lim reached.  Otherwise the last converged state
    and a scan of all coexistence states just above it (coexistence_roots) decide:
      'end of the tabulated adiabat'   the crystal density reaches the end of the table on which g and h are
                                       defined: a limit of the construction, not of the branch (numerical);
      'branch merges with another root' the scan finds no coexistence state near the followed one, which has met
                                       a second root (a fold: physical loss of the branch within the model);
      'crystal mechanically unstable'  K_T of the crystal is no longer positive (physical);
      'solver'                         the scan still finds the state but the step-by-step solver did not
                                       (numerical termination)."""
    R = liq.R
    rho_cap = cr.ad.rho[-1] * 0.995

    def solve(T, guess):
        def eqs(z):
            rl, rs = z
            if rs >= rho_cap or rl <= 0 or rs <= rl:
                return [1e3, 1e3]
            l = liq.props(rl, T)
            return [(l["p"] - cr.p(rs, T)) / (rl * R * T), (R * T * math.log(rl / rs) + l["mu"] - cr.mu(rs, T)) / (R * T)]
        try:
            sol, info, ier, _ = fsolve(eqs, guess, full_output=True, xtol=1e-11)
        except Exception:
            return None
        if ier != 1 or max(abs(v) for v in info["fvec"]) > 1e-7:
            return None
        return sol

    T, z = liq.Tt, np.array([liq.rho0, tc.rho_s])
    step = (T_lim - liq.Tt) / 100
    path = [(T, liq.pt, z[0], z[1])]
    while T < T_lim:
        Tn = min(T + step, T_lim)
        sol = solve(Tn, z)
        if sol is None:
            step /= 2
            if step < dT_min:
                break
            continue
        T, z = Tn, sol
        path.append((T, float(liq.props(z[0], T)["p"]), z[0], z[1]))
        step = min(step * 1.5, (T_lim - liq.Tt) / 50)
    T_last, p_last, rl_last, rs_last = path[-1]
    out = dict(T_end=T_last, p_end=p_last, rho_s_end_ratio=rs_last / liq.rho0, rho_s_over_table_end=rs_last / cr.ad.rho[-1],
               KT_crystal_end=crystal_KT(cr, rs_last, T_last), KT_liquid_end=float(liq.props(rl_last, T_last)["KT"]),
               p_end_over_pmax=p_last / liq.pmax, n_steps=len(path))
    if T_last >= T_lim:
        out["reason"] = "continues"
        return out
    if rs_last >= 0.98 * rho_cap:
        out["reason"] = "end of the tabulated adiabat"
        return out
    if out["KT_crystal_end"] <= 0:
        out["reason"] = "crystal mechanically unstable"
        return out
    Tn = T_last + max(4 * dT_min, 1e-4 * T_last)
    roots = coexistence_roots(liq, cr, Tn, extra=(rs_last * 0.999, rs_last * 1.001))
    near = [r for r in roots if abs(r["rho_s"] / rs_last - 1) < 0.02]
    out["roots_beyond"] = [r["rho_s"] / liq.rho0 for r in roots]
    out["reason"] = "solver" if near else "branch merges with another root"
    return out


def melting_curve_track(liq: Liquid, cr: Crystal, mc, n_points: int = 8) -> list:
    """Along a predicted melting curve (rows of melting_curve()), at n_points rows spread evenly over it: the followed
    coexistence state with the larger residual of its two equations, the bulk moduli of crystal and liquid, the crystal
    density relative to the end of the tabulated adiabat, pressure and temperature relative to the limits of the
    equation of state, and every other coexistence state of the same crystal at that temperature (coexistence_roots)."""
    R = liq.R
    idx = sorted({int(i) for i in np.linspace(0, len(mc) - 1, n_points).round()})
    out = []
    for i in idx:
        T, p, rl, rs = (float(v) for v in mc[i, :4])
        l = liq.props(rl, T)
        res = max(abs((l["p"] - float(cr.p(rs, T))) / (rl * R * T)),
                  abs((R * T * math.log(rl / rs) + l["mu"] - float(cr.mu(rs, T))) / (R * T)))
        others = []
        if T > liq.Tt * 1.001:
            others = [dict(rho_s_ratio=r["rho_s"] / liq.rho0, p=r["p"], KT_crystal=r["KT_crystal"], KT_liquid=r["KT_liquid"])
                      for r in coexistence_roots(liq, cr, T, extra=(rs * 0.999, rs * 1.001)) if abs(r["rho_s"] / rs - 1) > 0.01]
        out.append(dict(T=T, p=p, rho_s_ratio=rs / liq.rho0, rho_l_ratio=rl / liq.rho0, residual=res,
                        KT_crystal=crystal_KT(cr, rs, T), KT_liquid=float(l["KT"]), rho_s_over_table_end=rs / cr.ad.rho[-1],
                        p_over_pmax=p / liq.pmax, T_over_Tmax=T / liq.AS.Tmax(), other_roots=others))
    return out
