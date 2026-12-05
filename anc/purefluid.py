"""Independent, dependency-free evaluation of the liquid equations of state and of the closure of Eq. (7).

Pure Python standard library.  It shares no code with analysis/hsi.py: the residual Helmholtz energy is evaluated
term by term from the published coefficients (data/eos_coefficients.json), the configurational adiabat is solved
by Newton iteration at every density that is needed (no interpolation tables, no splines), and Eq. (7) is solved by
bisection.  anc/verify.py uses it to recompute the central table of the paper in a sandbox that has neither numpy
nor CoolProp.

Molar SI units throughout (J/mol, mol/m^3, Pa, K).
"""
from __future__ import annotations

import math


class Fluid:
    """Residual part of a multiparameter Helmholtz-energy equation of state, alpha_r(delta, tau)."""

    def __init__(self, name: str, rec: dict):
        self.name = name
        self.R = rec["R"]
        self.Tr = rec["T_reducing"]
        self.rhor = rec["rho_reducing"]
        self.Tt = rec["Tt"]
        self.pt = rec["pt"]
        self.rho0 = rec["rho_l_triple"]
        self.p_max = rec["p_max"]
        self.T_max = rec["T_max"]
        self.melting = rec.get("melting_line")
        self.terms = []                       # (kind, tuple of parameters)
        for blk in rec["alphar"]:
            kind = blk["type"]
            n = blk["n"]
            for i in range(len(n)):
                if kind == "ResidualHelmholtzPower":
                    l = blk["l"][i]
                    self.terms.append(("sep", (n[i], blk["d"][i], blk["t"][i], 1.0 if l > 0 else 0.0, l, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)))
                elif kind == "ResidualHelmholtzExponential":
                    self.terms.append(("sep", (n[i], blk["d"][i], blk["t"][i], blk["g"][i], blk["l"][i], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)))
                elif kind == "ResidualHelmholtzDoubleExponential":
                    self.terms.append(("sep", (n[i], blk["d"][i], blk["t"][i], blk["gd"][i], blk["ld"][i], 0.0, 0.0, 0.0, 0.0, blk["gt"][i], blk["lt"][i])))
                elif kind == "ResidualHelmholtzGaussian":
                    self.terms.append(("sep", (n[i], blk["d"][i], blk["t"][i], 0.0, 0.0, blk["eta"][i], blk["epsilon"][i], blk["beta"][i], blk["gamma"][i], 0.0, 0.0)))
                elif kind == "ResidualHelmholtzNonAnalytic":
                    self.terms.append(("nonanalytic", (n[i], blk["a"][i], blk["b"][i], blk["beta"][i], blk["A"][i], blk["B"][i], blk["C"][i], blk["D"][i])))
                else:
                    raise ValueError(f"term type {kind} is not implemented")

    # ---- alpha_r and its derivatives up to second order ------------------------------------------------
    @staticmethod
    def _nonanalytic_value(p, delta, tau):
        n, a, b, beta, A, B, C, D = p
        dm = (delta - 1.0) ** 2
        theta = (1.0 - tau) + A * dm ** (1.0 / (2.0 * beta))
        Delta = theta * theta + B * dm ** a
        psi = math.exp(-C * dm - D * (tau - 1.0) ** 2)
        return n * Delta ** b * delta * psi

    def alphar(self, delta: float, tau: float):
        """Returns (a, a_d, a_t, a_dd, a_dt, a_tt): alpha_r and its partial derivatives in delta and tau."""
        a = ad = at = add = adt = att = 0.0
        ld, lt = math.log(delta), math.log(tau)
        for kind, p in self.terms:
            if kind == "sep":
                # term = n delta^d tau^t exp(u1(delta) + u2(tau)),
                # u1 = -g delta^l - eta (delta - eps)^2,   u2 = -beta (tau - gam)^2 - gt tau^lt
                n, d, t, g, l, eta, eps, beta, gam, gt, lt_ = p
                u1 = u1d = u1dd = 0.0
                if g != 0.0:
                    dl = math.exp(l * ld)
                    u1 -= g * dl
                    u1d -= g * l * dl / delta
                    u1dd -= g * l * (l - 1.0) * dl / (delta * delta)
                if eta != 0.0:
                    u1 -= eta * (delta - eps) ** 2
                    u1d -= 2.0 * eta * (delta - eps)
                    u1dd -= 2.0 * eta
                u2 = u2t = u2tt = 0.0
                if beta != 0.0:
                    u2 -= beta * (tau - gam) ** 2
                    u2t -= 2.0 * beta * (tau - gam)
                    u2tt -= 2.0 * beta
                if gt != 0.0:
                    tl = math.exp(lt_ * lt)
                    u2 -= gt * tl
                    u2t -= gt * lt_ * tl / tau
                    u2tt -= gt * lt_ * (lt_ - 1.0) * tl / (tau * tau)
                v = n * math.exp(d * ld + t * lt + u1 + u2)
                A_ = d / delta + u1d                 # d ln(term) / d delta
                B_ = t / tau + u2t                   # d ln(term) / d tau
                a += v
                ad += v * A_
                at += v * B_
                add += v * (A_ * A_ - d / (delta * delta) + u1dd)
                att += v * (B_ * B_ - t / (tau * tau) + u2tt)
                adt += v * A_ * B_
            else:
                # Critical-region terms of Span and Wagner (carbon dioxide).  They are smaller than 1e-10 in
                # the dense liquid; derivatives by central differences are more than accurate enough.
                f = lambda x, y: self._nonanalytic_value(p, x, y)
                h, k = 1e-4 * delta, 1e-4 * tau
                f0 = f(delta, tau)
                fp, fm, gp, gm = f(delta + h, tau), f(delta - h, tau), f(delta, tau + k), f(delta, tau - k)
                a += f0
                ad += (fp - fm) / (2 * h)
                at += (gp - gm) / (2 * k)
                add += (fp - 2 * f0 + fm) / (h * h)
                att += (gp - 2 * f0 + gm) / (k * k)
                adt += (f(delta + h, tau + k) - f(delta + h, tau - k) - f(delta - h, tau + k) + f(delta - h, tau - k)) / (4 * h * k)
        return a, ad, at, add, adt, att

    # ---- residual thermodynamic properties at (rho, T) -------------------------------------------------
    def props(self, rho: float, T: float) -> dict:
        R = self.R
        delta, tau = rho / self.rhor, self.Tr / T
        a, ad, at, add, adt, att = self.alphar(delta, tau)
        p = rho * R * T * (1.0 + delta * ad)
        u = R * T * tau * at                              # residual internal energy
        s = R * (tau * at - a)                            # residual entropy
        cv = -R * tau * tau * att                         # residual isochoric heat capacity
        dpdT = rho * R * (1.0 + delta * ad - delta * tau * adt)
        KT = rho * R * T * (1.0 + 2.0 * delta * ad + delta * delta * add)     # rho (dp/drho)_T
        W = p / rho - R * T
        gam = (dpdT - rho * R) / (rho * cv)
        return dict(p=p, u=u, s=s, cv=cv, betaV=dpdT, KT=KT, W=W, gam=gam, a=R * T * a)

    # ---- configurational adiabat through the triple-point liquid ---------------------------------------
    def adiabat_state(self, rho: float, s0: float, T_guess: float) -> dict:
        """State of density rho on the line of residual entropy s0 (Newton iteration in temperature)."""
        T = T_guess
        for _ in range(60):
            q = self.props(rho, T)
            if q["cv"] <= 0:
                raise ArithmeticError("residual heat capacity not positive")
            step = (q["s"] - s0) * T / q["cv"]            # (ds/dT)_rho = cv/T
            step = max(-0.3 * T, min(0.3 * T, step))
            T -= step
            if abs(step) < 1e-11 * T:
                break
        else:
            raise ArithmeticError("adiabat iteration did not converge")
        q = self.props(rho, T)
        q["T"] = T
        return q

    # ---- measured melting line (published correlation) ---------------------------------------------------
    def p_melt(self, T: float) -> float:
        ml = self.melting
        part = ml["parts"][0]
        for prt in ml["parts"]:
            lo, hi = sorted((prt["T_min"], prt["T_max"]))
            if lo <= T <= hi:
                part = prt
                break
        if ml["form"] == "Simon":
            return part["p_0"] + part["a"] * ((T / part["T_0"]) ** part["c"] - 1.0)
        if ml["form"] == "polynomial_in_Tr":
            return part["p_0"] * (1.0 + sum(ai * ((T / part["T_0"]) ** ti - 1.0) for ai, ti in zip(part["a"], part["t"])))
        if ml["form"] == "polynomial_in_Theta":
            return part["p_0"] * (1.0 + sum(ai * (T / part["T_0"] - 1.0) ** ti for ai, ti in zip(part["a"], part["t"])))
        raise ValueError(ml["form"])

    @staticmethod
    def _seg_p(form: str, part: dict, T: float) -> float:
        T0, p0 = part["T_0"], part["p_0"]
        if form == "Simon":
            return p0 + part["a"] * ((T / T0) ** part["c"] - 1.0)
        if form == "polynomial_in_Tr":
            return p0 * (1.0 + sum(ai * ((T / T0) ** ti - 1.0) for ai, ti in zip(part["a"], part["t"])))
        if form == "polynomial_in_Theta":
            if T < T0:
                raise ValueError("below T_0")
            return p0 * (1.0 + sum(ai * (T / T0 - 1.0) ** ti for ai, ti in zip(part["a"], part["t"])))
        raise ValueError(form)

    @staticmethod
    def _seg_dpdT(form: str, part: dict, T: float) -> float:
        T0, p0 = part["T_0"], part["p_0"]
        if form == "Simon":
            return part["a"] * part["c"] * (T / T0) ** (part["c"] - 1.0) / T0
        if form == "polynomial_in_Tr":
            return p0 / T0 * sum(ai * ti * (T / T0) ** (ti - 1.0) for ai, ti in zip(part["a"], part["t"]))
        if form == "polynomial_in_Theta":
            if T < T0 or min(part["t"]) < 1:
                raise ValueError("derivative undefined")
            th = T / T0 - 1.0
            return p0 / T0 * sum(ai * ti * (th ** (ti - 1.0) if ti != 1 else 1.0) for ai, ti in zip(part["a"], part["t"]))
        raise ValueError(form)

    def coexisting_part(self) -> tuple:
        """(index, side) of the segment of the melting correlation that passes through the triple point: Tt inside its
        temperature range, pressure at Tt closest to pt.  side = +1 if the segment lies above Tt, -1 if below."""
        ml, best = self.melting, None
        for i, prt in enumerate(ml["parts"]):
            lo, hi = sorted((prt["T_min"], prt["T_max"]))
            if not (lo - 1e-6 * self.Tt <= self.Tt <= hi + 1e-6 * self.Tt):
                continue
            try:
                gap = abs(self._seg_p(ml["form"], prt, self.Tt) - self.pt)
            except ValueError:
                continue
            if best is None or gap < best[0]:
                best = (gap, i, 1 if self.Tt - lo <= hi - self.Tt else -1)
        if best is None:
            raise ArithmeticError("no segment of the melting correlation contains the triple point")
        return best[1], best[2]

    def melt_slope(self) -> float:
        """Initial slope of the measured melting line (Version 3): analytic derivative at Tt of the segment that passes
        through the triple point, which is the one-sided derivative on the side where that segment is defined."""
        i, side = self.coexisting_part()
        return self._seg_dpdT(self.melting["form"], self.melting["parts"][i], self.Tt)

    def melt_slope_forward(self) -> float:
        """The forward difference of Versions 1 and 2 over [1.001 Tt, 1.003 Tt], kept for the comparison table."""
        d = self.Tt * 1e-3
        return (self.p_melt(self.Tt + 3 * d) - self.p_melt(self.Tt + d)) / (2 * d)


def closure(fl: Fluid, Hfus: float, rho_max_ratio: float = 1.8, step: float = 0.004) -> dict | None:
    """Solve Eq. (7) at the triple point.  Returns None when the adiabat cannot be followed or no root exists."""
    R, Tt, rl, pt = fl.R, fl.Tt, fl.rho0, fl.pt
    l0 = fl.props(rl, Tt)
    out = dict(gamma_l=l0["gam"], betaV=l0["betaV"], KT=l0["KT"], p_check=l0["p"], cv_l=l0["cv"],
               slope_adiabat=l0["betaV"] + l0["KT"] / (l0["gam"] * Tt) if l0["gam"] > 0 else float("nan"))
    if l0["gam"] <= 0 or l0["cv"] <= 0:
        out["status"] = "rejected (gamma or residual heat capacity not positive)"
        return out
    s0 = l0["s"]

    def F(rho, T_guess):
        q = fl.adiabat_state(rho, s0, T_guess)
        if q["gam"] <= 0:
            raise ArithmeticError("gamma not positive on the adiabat")
        Ws = pt / rho - R * Tt
        us = l0["u"] - (Hfus - pt * (1.0 / rl - 1.0 / rho))
        return q["u"] + (Ws - q["W"]) / q["gam"] - us, q

    prev_rho, T = rl, Tt
    prev_F = None
    rho = rl * 1.001
    while rho <= rl * rho_max_ratio:
        try:
            val, q = F(rho, T * (rho / prev_rho) ** max(l0["gam"], 1.0))
        except ArithmeticError:
            out["status"] = "no solution (adiabat could not be followed)"
            return out
        if prev_F is not None and prev_F * val < 0:
            lo, hi, Flo, Tlo = prev_rho, rho, prev_F, T
            for _ in range(80):                               # bisection
                mid = 0.5 * (lo + hi)
                vm, qm = F(mid, Tlo)
                if Flo * vm <= 0:
                    hi = mid
                else:
                    lo, Flo, Tlo = mid, vm, qm["T"]
                if hi - lo < 1e-13 * mid:
                    break
            rs = 0.5 * (lo + hi)
            _, qs = F(rs, Tlo)
            dV = 1.0 / rl - 1.0 / rs
            out.update(status="ok", rho_s=rs, x=dV * rl, slope=Hfus / (Tt * dV), T_ref=qs["T"], p_ref=qs["p"], gamma_ref=qs["gam"])
            return out
        prev_rho, prev_F, T = rho, val, q["T"]
        rho *= 1.0 + step
    out["status"] = "no solution (no root below the density limit)"
    return out



def closure_roots(fl: Fluid, Hfus: float, rho_max_ratio: float = 1.8, step: float = 0.002) -> dict:
    """Version 4: every sign change of the residual of Eq. (7) on a geometric grid from 1.001 rho_l to rho_max_ratio rho_l,
    each refined by bisection, and why the scan ends.  Independent of the main analysis's root search (no table, no spline)."""
    R, Tt, rl, pt = fl.R, fl.Tt, fl.rho0, fl.pt
    l0 = fl.props(rl, Tt)
    if l0["gam"] <= 0 or l0["cv"] <= 0:
        return dict(roots=[], end="rejected", rho_end_ratio=1.0)
    s0 = l0["s"]

    def F(rho, T_guess):
        q = fl.adiabat_state(rho, s0, T_guess)
        if q["gam"] <= 0:
            raise ArithmeticError("gamma not positive on the adiabat")
        us = l0["u"] - (Hfus - pt * (1.0 / rl - 1.0 / rho))
        return q["u"] + (pt / rho - R * Tt - q["W"]) / q["gam"] - us, q["T"]

    roots, prev = [], None
    rho, T, end = rl * 1.001, Tt, "end of the scan"
    while rho <= rl * rho_max_ratio * (1 + 1e-12):
        try:
            val, Tn = F(rho, T * (rho / (prev[0] if prev else rl)) ** max(l0["gam"], 1.0))
        except ArithmeticError:
            end = "adiabat could not be followed"
            break
        if prev is not None and prev[1] * val < 0:
            lo, hi, Flo, Tlo = prev[0], rho, prev[1], prev[2]
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                vm, Tm = F(mid, Tlo)
                if Flo * vm <= 0:
                    hi = mid
                else:
                    lo, Flo, Tlo = mid, vm, Tm
                if hi - lo < 1e-13 * mid:
                    break
            roots.append(0.5 * (lo + hi) / rl)
        prev = (rho, val, Tn)
        T = Tn
        rho *= 1.0 + step
    return dict(roots=roots, end=end, rho_end_ratio=(prev[0] / rl) if prev else 1.0)


def crystal_KT(cr: "Crystal", rho: float, T: float, h: float = 1e-5) -> float:
    """Isothermal bulk modulus (dp/dln rho)_T of the crystal of Eq. (11), by central difference."""
    return (cr.state(rho * math.exp(h), T)["p"] - cr.state(rho * math.exp(-h), T)["p"]) / (2 * h)

# ================================================================================================
# Melting curve: crystal of Eq. (11) built from the liquid's functions, coexistence by Newton iteration
# ================================================================================================
class Crystal:
    """a_s(rho, T) = g(rho) + c1 h(rho) + R T [ (f/2) ln(h(rho)/T) + c0 ],  h = T_ad, g = U_ad  (Eq. 11)."""

    def __init__(self, fl: Fluid, clo: dict, f: float):
        self.fl, self.f = fl, f
        R, Tt = fl.R, fl.Tt
        l0 = fl.props(fl.rho0, Tt)
        self.s0 = l0["s"]
        rs = clo["rho_s"]
        q = fl.adiabat_state(rs, self.s0, clo["T_ref"])
        Ws = fl.pt / rs - R * Tt
        self.c1 = ((Ws - q["W"]) / q["gam"] - 0.5 * f * R * Tt) / q["T"]
        self.c0 = 0.0
        self._Tg = (rs, q["T"], q["gam"])               # last adiabat solution, used as the next starting guess
        mu_l = R * Tt * math.log(fl.rho0) + l0["a"] + l0["W"]
        self.c0 = (mu_l - self.state(rs, Tt)["mu"]) / (R * Tt)

    def state(self, rho: float, T: float) -> dict:
        fl, R, f = self.fl, self.fl.R, self.f
        r0, T0, g0 = self._Tg
        q = fl.adiabat_state(rho, self.s0, T0 * (rho / r0) ** g0)
        self._Tg = (rho, q["T"], q["gam"])
        h = q["T"]
        a = q["u"] + self.c1 * h + R * T * (0.5 * f * math.log(h / T) + self.c0)
        W = q["W"] + q["gam"] * (self.c1 * h + 0.5 * f * R * T)
        return dict(p=rho * (R * T + W), mu=a + W + R * T * math.log(rho))


def coexist(fl: Fluid, cr: Crystal, T: float, guess):
    """Densities (rho_l, rho_s) of liquid and model crystal in equilibrium at temperature T."""
    R = fl.R

    def res(rl, rs):
        l = fl.props(rl, T)
        s = cr.state(rs, T)
        return ((l["p"] - s["p"]) / (rl * R * T),
                (R * T * math.log(rl) + l["a"] + l["W"] - s["mu"]) / (R * T), l["p"])

    rl, rs = guess
    for _ in range(60):
        e1, e2, p = res(rl, rs)
        h1, h2 = 1e-6 * rl, 1e-6 * rs
        a1, a2, _ = res(rl + h1, rs)
        b1, b2, _ = res(rl, rs + h2)
        j11, j21, j12, j22 = (a1 - e1) / h1, (a2 - e2) / h1, (b1 - e1) / h2, (b2 - e2) / h2
        det = j11 * j22 - j12 * j21
        d1 = (e1 * j22 - e2 * j12) / det
        d2 = (j11 * e2 - j21 * e1) / det
        d1 = max(-0.05 * rl, min(0.05 * rl, d1))
        d2 = max(-0.05 * rs, min(0.05 * rs, d2))
        rl, rs = rl - d1, rs - d2
        if abs(d1) < 1e-11 * rl and abs(d2) < 1e-11 * rs:
            break
    else:
        raise ArithmeticError("coexistence iteration did not converge")
    e1, e2, p = res(rl, rs)
    if abs(e1) > 1e-8 or abs(e2) > 1e-8 or rs <= rl:
        raise ArithmeticError("coexistence iteration converged to a wrong root")
    return rl, rs, p


def melting_temperature(fl: Fluid, cr: Crystal, clo: dict, P: float, T_hint: float, nstep: int = 40) -> float:
    """Predicted melting temperature at pressure P: march along the coexistence line, then bisect."""
    Tt = fl.Tt
    guess = (fl.rho0, clo["rho_s"])
    T_prev, p_prev, g_prev = Tt, fl.pt, guess
    dT = (T_hint - Tt) / nstep
    T = Tt
    for _ in range(4 * nstep):
        T += dT
        rl, rs, p = coexist(fl, cr, T, guess)
        guess = (rl, rs)
        if p >= P:
            lo, hi, glo = T_prev, T, g_prev
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                rl, rs, pm = coexist(fl, cr, mid, glo)
                if pm < P:
                    lo, glo = mid, (rl, rs)
                else:
                    hi = mid
                if hi - lo < 1e-10 * mid:
                    break
            return 0.5 * (lo + hi)
        T_prev, p_prev, g_prev = T, p, guess
    raise ArithmeticError("pressure not reached on the predicted melting line")


def adiabat_temperature(fl: Fluid, P: float) -> float:
    """Temperature at which the configurational adiabat through the triple-point liquid reaches pressure P."""
    l0 = fl.props(fl.rho0, fl.Tt)
    s0 = l0["s"]
    lo, Tlo = fl.rho0, fl.Tt
    hi, T = lo, Tlo
    while True:
        prev = (hi, T)
        hi *= 1.01
        q = fl.adiabat_state(hi, s0, T * 1.01 ** max(l0["gam"], 1.0))
        T = q["T"]
        if q["p"] >= P:
            lo, Tlo = prev
            break
        if hi > 2.5 * fl.rho0:
            raise ArithmeticError("pressure not reached on the adiabat")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        q = fl.adiabat_state(mid, s0, Tlo)
        if q["p"] < P:
            lo, Tlo = mid, q["T"]
        else:
            hi = mid
        if hi - lo < 1e-13 * mid:
            break
    return fl.adiabat_state(0.5 * (lo + hi), s0, Tlo)["T"]
