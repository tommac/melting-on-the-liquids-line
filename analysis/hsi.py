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
        """Measured initial slope dP/dT of the melting line at the triple point."""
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
# Additions for version 2 of the study.  Nothing above this line was changed.
# ================================================================================================

def melting_segments(name: str) -> list:
    """Segments of the melting-pressure correlation shipped with CoolProp, as stored in its fluid file."""
    import json
    j = json.loads(CP.get_fluid_param_string(name, "JSON"))[0]
    ml = j.get("ANCILLARIES", {}).get("melting_line")
    if not ml:
        return []
    return [dict(p, form=ml.get("type", ""), ref=ml.get("BibTeX", "")) for p in ml["parts"]]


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
