---
title: "Melting on the Liquid's Line"
subtitle: "A parameter-free link between the heat, the volume and the pressure dependence of melting, tested on reference equations of state"
author: "Draft manuscript, 2 December 2026 — prepared with Claude (Anthropic); author list to be completed"
lang: en
---

## Abstract

Predicting how a melting point moves under pressure normally requires either high-pressure experiments or knowledge of the crystal: the Clausius–Clapeyron equation needs the volume change on melting, and the Simon–Glatzel equation is a fit to melting data. Here we show that, for a broad class of molecular substances, neither is needed. Starting from the hidden-scale-invariance picture of simple liquids, we derive a closure, the statement that *the crystal lies on the liquid's isochoric virial–energy line*, which converts one calorimetric number (the enthalpy of fusion) and the liquid's equation of state into the crystal's density, the volume change on melting, the initial slope of the melting line and the melting curve itself. The closure has no adjustable parameters. We test it against measured melting lines for every pure fluid for which a reference equation of state, a true triple point, a tabulated enthalpy of fusion and a melting-pressure correlation are jointly available. For 18 classical substances, from neon to ethanol, the predicted initial slope has a geometric-mean ratio to experiment of 0.98 and a root-mean-square logarithmic deviation of 0.14; 13 of 18 fall within ±15 %. Melting curves predicted up to 1 GPa reproduce the measured pressure-induced rise of the melting temperature with a median error of 7 %, against 25 % for the liquid-only rule that the melting line follows a configurational adiabat. Two blind tests on aromatics, benzene and toluene, against 1968 free-piston-gauge data give melting temperatures within 1–3.5 % at pressures up to 843 MPa. The closure fails, as the underlying theory says it must, for quantum hydrogen and for water, and it degrades systematically for flexible chain molecules. We state plainly what is and is not new, list 52 falsifiable predictions, and provide all code.

## In plain language

Squeeze a liquid and its freezing point shifts. How far it shifts depends on how much the material shrinks when it freezes, and that shrinkage is awkward to measure because it requires knowing the density of the solid right at its melting point. This paper shows that the liquid already carries the answer. A liquid's pressure and its internal energy rise and fall together along a nearly straight line, and the solid sits on the continuation of that same line. Measure how much heat it takes to melt the solid, slide down the liquid's line by that amount of energy, and you can read off the solid's density. From there the shift of the melting point with pressure follows, all the way up to roughly ten thousand atmospheres. For 18 substances with trustworthy measurements the method gets the initial shift right to about 10–15 % and the solid's density to about 1 %, with nothing adjusted to fit. It does not work for water or for liquid hydrogen, and it does not tell you the melting point itself.

## 1. The problem

A pure substance melts where the Gibbs energies of crystal and liquid are equal. Thermodynamics tells us exactly how that point moves with pressure,

$$\frac{dP}{dT}\bigg|_{\mathrm{melt}}=\frac{\Delta S_{\mathrm{fus}}}{\Delta V_{\mathrm{fus}}}=\frac{\Delta H_{\mathrm{fus}}}{T\,\Delta V_{\mathrm{fus}}},\tag{1}$$

but only if both the heat and the volume change of fusion are known. The heat is easy: a differential scanning calorimeter delivers $\Delta H_{\mathrm{fus}}$ and $T_m$ for a few milligrams of almost anything. The volume change is hard. It needs the density of the crystal at its melting point, which for most compounds has never been measured, and it changes along the melting line in a way Eq. (1) does not predict. In practice melting curves are therefore *fitted*, most often with the Simon–Glatzel form $P=P_0+a[(T/T_0)^c-1]$ [1, 2], whose two constants must be supplied by high-pressure measurements on each substance.

There are older rules that try to do without the crystal. Lindemann's criterion [3] and its descendants connect melting to vibration amplitudes; the "$R\ln 2$" rule of Stishov and Tallon [4, 5] relates the entropy and volume of fusion of simple substances through the liquid's thermal-pressure coefficient. They work for argon-like matter and fail for molecules (Section 4.2).

A more recent and much deeper line of work is the *isomorph theory* of Dyre and co-workers [6–10]. It observes that in many liquids the potential energy $U$ and the virial $W$ fluctuate in almost perfect proportion, traces this to an approximate "hidden scale invariance" of the potential-energy function, and concludes, among many other things, that the melting line should run approximately parallel to the lines of constant excess entropy of the liquid. Pedersen *et al.* turned this into a quantitative theory of freezing for the Lennard-Jones model, using simulations of both phases at one coexistence point [10], and Singh *et al.* did the same for noble elements with *ab initio* potentials [11]. On the experimental side, Fragiadakis and Roland compared the density-scaling exponent of the dynamics with the exponent of the melting line for 43 liquids and found that the two coincide only for a few near-spherical molecules [12].

This paper asks a practical question that, to our knowledge, has not been answered in that literature: *can the same physics be turned into a closed recipe that uses only what is routinely measurable — a liquid equation of state and a heat of fusion — and does it survive contact with real molecular substances?* The answer is a qualified yes, and the qualification is quantified below.

**What is new here, and what is not.** The hidden-scale-invariance relation between virial and energy (Proposition 1) and the first-order statement that the melting line is parallel to a liquid adiabat (Corollary 1) are established results of isomorph theory and are not ours. What we add is (i) the *calorimetric closure*, Eq. (7), which determines the crystal's density from the enthalpy of fusion using stable-liquid data only; (ii) its analytic consequence that the melting line is *steeper* than the liquid adiabat by an amount proportional to the entropy of fusion, Eq. (10), which explains the inequality found empirically in Ref. [12]; (iii) a crystal free energy built entirely from the liquid's functions, Eq. (11), giving full melting curves; and (iv) a test of all of this, with no fitted parameters, on reference equations of state for real substances. We have searched for prior statements of (i)–(iv) and found none, but the search was not exhaustive; specialists in the isomorph community should be consulted before any priority claim is made.

## 2. Theory

### 2.1 Residual quantities

All quantities are molar. For a state $(\rho,T)$ we use the *residual* (excess over the ideal gas at the same density and temperature) internal energy $U\equiv u^{\mathrm{res}}$, which is the mean intermolecular potential energy, and the *virial*

$$W\equiv \frac{P}{\rho}-RT.\tag{2}$$

Both are exact thermodynamic functions, available from any Helmholtz-energy equation of state. Their ratio of temperature derivatives along an isochore defines the density-scaling exponent

$$\gamma(\rho,T)\equiv\left(\frac{\partial W}{\partial U}\right)_{\!\rho}=\frac{(\partial P/\partial T)_\rho-\rho R}{\rho\,c_v^{\mathrm{res}}},\tag{3}$$

where $c_v^{\mathrm{res}}$ is the residual isochoric heat capacity. The second form is a known identity [8]. Along a *configurational adiabat*, a line of constant residual entropy $s^{\mathrm{res}}$, two further identities hold:

$$dU=W\,d\ln\rho,\qquad d\ln T=\gamma\,d\ln\rho\qquad(s^{\mathrm{res}}=\text{const}).\tag{4}$$

The first is the first law with the ideal-gas part removed; the second follows from $ds^{\mathrm{res}}=0$ and Eq. (3).

### 2.2 One line for every configuration

**Proposition 1 (known; Refs. [8, 9]).** Suppose the potential energy of a configuration $\mathbf R$ of $N$ molecules at density $\rho$ can be written

$$\mathcal U(\mathbf R)=h(\rho)\,\tilde\Phi(\tilde{\mathbf R})+N g(\rho),\tag{5}$$

where $\tilde{\mathbf R}=\rho^{1/3}\mathbf R$ are reduced coordinates. Then every configuration at that density, whatever its structure, satisfies

$$\mathcal W(\mathbf R)=\gamma(\rho)\,[\,\mathcal U(\mathbf R)-N g(\rho)\,]+N\rho g'(\rho),\qquad \gamma(\rho)=\frac{d\ln h}{d\ln\rho}.\tag{6}$$

*Proof.* The virial is the derivative of the potential energy with respect to $\ln\rho$ at fixed reduced coordinates, $\mathcal W=(\partial\mathcal U/\partial\ln\rho)_{\tilde{\mathbf R}}$. Differentiating Eq. (5) gives $\mathcal W=\rho h'\tilde\Phi+N\rho g'$, and eliminating $\tilde\Phi$ with Eq. (5) gives Eq. (6). $\square$

Equation (6) is the configuration-space analogue of the Grüneisen equation of state [13, 20]. Its content is that at a given density there is *one straight line* in the $(U,W)$ plane, with slope $\gamma(\rho)$, and that liquid, glass and crystal all sit on it. For the Lennard-Jones model, strong virial–energy correlation in both the liquid and the crystal was reported from simulation by Bailey *et al.* [6]. Equation (5) is exact for inverse-power-law potentials and a good approximation for systems dominated by van der Waals interactions; it is not expected to hold for hydrogen-bonded networks, for strongly directional bonding, or when quantum delocalisation matters [8, 9].

For a real substance the line can be read off the liquid's equation of state. Take the configurational adiabat through the triple-point liquid, and call its temperature, energy, virial and exponent at density $\rho$ $T_{\mathrm{ad}}(\rho)$, $U_{\mathrm{ad}}(\rho)$, $W_{\mathrm{ad}}(\rho)$ and $\gamma_{\mathrm{ad}}(\rho)$. By Eq. (4), $T_{\mathrm{ad}}\propto h$, and one may choose $g\equiv U_{\mathrm{ad}}$ (the decomposition (5) is invariant under $g\to g+a\,h$, $\tilde\Phi\to\tilde\Phi-aN$, so this is a choice of gauge, not an assumption). The line at density $\rho$ is then

$$W=W_{\mathrm{ad}}(\rho)+\gamma_{\mathrm{ad}}(\rho)\,[\,U-U_{\mathrm{ad}}(\rho)\,].\tag{6'}$$

Because the melting line turns out to be steeper than the adiabat (Section 2.4), these reference states lie in the stable liquid, above the melting temperature at their density. The only exceptions among the substances tested are methanol and ethane, where the two lines are nearly parallel at the triple point and the reference states are marginally inside the solid region there. No liquid state extrapolated downward in temperature is needed.

### 2.3 The calorimetric closure

At a point $(T,P)$ on the melting line let the liquid have density $\rho_l$ and the crystal $\rho_s$, with $\Delta V=1/\rho_l-1/\rho_s$. Calorimetry fixes where the crystal sits in the $(U,W)$ plane. For rigid molecules the kinetic and intramolecular energies cancel between the phases, so

$$U_s=U_l-\Delta H_{\mathrm{fus}}+P\,\Delta V,\qquad W_s=\frac{P}{\rho_s}-RT .$$

**Proposition 2 (closure).** If the crystal lies on the liquid's line (6′) at its own density, then $\rho_s$ is the solution of

$$\boxed{\;U_l-\Delta H_{\mathrm{fus}}+P\,\Delta V\;=\;U_{\mathrm{ad}}(\rho_s)+\frac{P/\rho_s-RT-W_{\mathrm{ad}}(\rho_s)}{\gamma_{\mathrm{ad}}(\rho_s)}\;}\tag{7}$$

Every term on the right is a property of the stable liquid; the only crystal information on the left is the enthalpy of fusion. Using Eq. (4) to write $U_{\mathrm{ad}}(\rho_s)=U_l+\int_{\rho_l}^{\rho_s}W_{\mathrm{ad}}\,d\ln\rho$, the closure takes the equivalent form

$$\Delta U_{\mathrm{fus}}=\frac{W_{\mathrm{ad}}(\rho_s)-W_s}{\gamma_{\mathrm{ad}}(\rho_s)}-\int_{\rho_l}^{\rho_s}W_{\mathrm{ad}}(\rho)\,d\ln\rho .\tag{8}$$

In words: *compress the liquid along its adiabat to the crystal's density, then freeze it at constant density; the pressure released in the second step is $\gamma\rho$ times the energy released.* It is a Grüneisen relation for the latent change itself. Given $\rho_s$, Eq. (1) yields the slope of the melting line.

### 2.4 Why the melting line is steeper than the adiabat

Write $x=\ln(\rho_s/\rho_l)$ and expand Eq. (8) at a triple point of negligible pressure. With $k_1=dW_{\mathrm{ad}}/d\ln\rho$, $k_2=d^2W_{\mathrm{ad}}/d(\ln\rho)^2$ and $\gamma'=d\gamma_{\mathrm{ad}}/d\ln\rho$, all evaluated in the triple-point liquid,

$$\Delta U_{\mathrm{fus}}=\frac{K_\sigma}{\rho_l\gamma}\,x\,\big[1+Bx+O(x^2)\big],\qquad B=\frac{k_2/2\gamma-k_1\gamma'/\gamma^2-k_1/2}{k_1/\gamma+RT},\tag{9}$$

where $K_\sigma=K_T+\gamma T\beta_V$ is the bulk modulus along the adiabat, $K_T$ the isothermal bulk modulus and $\beta_V=(\partial P/\partial T)_\rho$.

**Corollary 1 (first order; known).** As $x\to0$, $\;dP/dT|_{\mathrm{melt}}\to\beta_V+K_T/(\gamma T)$, which is the slope of the configurational adiabat: the melting line is parallel to the liquid isomorph [8, 10]. We call this the *liquid-only adiabat rule* and use it as a baseline.

**Corollary 2 (second order).** Keeping the next term and using $\Delta V=(x/\rho_l)(1-x/2+\dots)$,

$$\frac{dP}{dT}\bigg|_{\mathrm{melt}}=\underbrace{\beta_V+\frac{K_T}{\gamma T}}_{\text{adiabat}}\;+\;\lambda\,\frac{\Delta S_{\mathrm{fus}}}{V_l}+O(x^2),\qquad\lambda=B+\tfrac12 .\tag{10}$$

The correction is the entropy of fusion per unit liquid volume times a dimensionless liquid property $\lambda$. For the fluids whose equations of state give stable third derivatives, $\lambda$ is positive and of order 1–3 (argon 2.0, methane 2.5, nitrogen 3.0, krypton 1.3, cyclohexane 1.7, propane 2.0). The melting line is therefore steeper in the $(T,P)$ plane than the adiabat, or equivalently its density exponent $\Gamma\equiv d\ln T_m/d\ln\rho_l$ is smaller than $\gamma$. This is the inequality that Fragiadakis and Roland found for 35 of 43 liquids [12] (their $\gamma$ is the exponent that collapses dynamical data, which isomorph theory identifies with Eq. (3)); Eq. (10) attributes it to the finite density jump between the phases and predicts its size. Equation (10) is given for insight. Because $x$ reaches 0.25 and because third derivatives of fitted equations of state are noisy, all numbers below come from the full closure, Eq. (7).

### 2.5 A crystal made from the liquid's functions

To follow the melting line away from the triple point one needs the crystal's free energy. The form consistent with Eq. (5) and with harmonic vibrations in $f$ rigid-body degrees of freedom is

$$a_s^{\mathrm{res}}(\rho,T)=g(\rho)+c_1\,h(\rho)+RT\Big[\tfrac f2\ln\frac{h(\rho)}{T}+c_0\Big],\tag{11}$$

with $h=T_{\mathrm{ad}}$ and $g=U_{\mathrm{ad}}$ taken from the liquid as above. It is a Mie–Grüneisen solid whose cold curve and Grüneisen parameter, $\gamma_G=\gamma/2+1/3$ for atoms, are dictated by the liquid. The constants $c_1$ and $c_0$ follow from the triple point: $c_1$ from the crystal energy $U_s=g+c_1h+\tfrac f2RT$, and $c_0$ from equality of chemical potentials.

**Proposition 3.** The crystal density obtained from Eq. (11) at the triple point is the solution of Eq. (7) and does not depend on $f$.

*Proof.* From Eq. (11), $U_s=g+c_1h+\tfrac f2RT$ and

$$W_s=\rho\,\frac{\partial a_s^{\mathrm{res}}}{\partial\rho}=W_{\mathrm{ad}}+\gamma\,\big[c_1h+\tfrac f2RT\big]=W_{\mathrm{ad}}+\gamma\,(U_s-g),$$

which is Eq. (6′); the terms in $f$ cancel identically. $\square$

The melting line is then the locus where liquid (from the equation of state) and crystal (from Eq. (11)) have equal pressure and chemical potential. We set $f=3$ for atoms and for rotator-phase ("plastic") crystals, identified by Timmermans' criterion $\Delta S_{\mathrm{fus}}<2.5R$ [19], $f=5$ for linear and $f=6$ for non-linear molecules. (The rule is applied mechanically; it assigns $f=3$ to methanol, whose entropy of fusion is $2.2R$.) This choice barely matters: halving or doubling $f$ moves the predicted melting temperature at the top of the tested range by a median of 0.2 % (maximum 4.6 %).

### 2.6 What would falsify it

The closure makes four commitments that data can break. (a) The crystal point computed from measured $\Delta H_{\mathrm{fus}}$ and measured $\Delta V_{\mathrm{fus}}$ must fall on the liquid's line (Fig. 1). (b) The slope predicted from $\Delta H_{\mathrm{fus}}$ alone must equal the measured initial slope of the melting line (Table 1). (c) The curve must be right far from the triple point, where no information was supplied (Table 2). (d) It must *fail* where Eq. (5) is known not to apply. An objective applicability test is available before any comparison is made: $\gamma>0$ and $c_v^{\mathrm{res}}>0$ along the reference adiabat.

## 3. Data and method

**Liquids.** Multiparameter Helmholtz-energy equations of state as implemented in CoolProp 8.1.0 [14]; the original publication for each fluid is identified by its CoolProp key in the supplementary table `results/triple_point.csv`. These equations are fitted to fluid-phase measurements only and contain no information about the crystal.

**Calorimetry.** Enthalpies of fusion at the melting point from the *CRC Handbook of Chemistry and Physics* as distributed in the `chemicals` package, version 1.5.2 [15].

**Measured melting lines.** The melting-pressure correlations that accompany the reference equations of state (sources in Table 2). They are empirical fits to melting-pressure measurements and are used here only for comparison. The "measured" initial slope is the derivative of that correlation at the triple point, and the "measured" volume change is that slope inserted in Eq. (1). For the four fluids taken from Reeves, Scott and Babb [16] the correlation is a two-parameter Simon fit to high-pressure points, so its initial slope is an extrapolation and is less certain than the others.

**Independent high-pressure points.** Liquid–solid transition pressures of benzene at 25 °C and toluene at 0 and 25 °C measured with a controlled-clearance free-piston gauge by Osugi *et al.* [17]. Neither fluid has a melting correlation in the data set, so these are blind tests.

**Selection rule.** Fixed before outcomes were inspected: every pure fluid in CoolProp whose equation of state extends down to the real triple point ($|T_t-T_m^{\mathrm{CRC}}|<1.5$ K) and for which the CRC lists an enthalpy of fusion. This gives 76 substances. Of these, 21 have a melting correlation. Hydrogen and water have $\gamma<0$ at the triple point and are outside the domain of the theory by the test of Section 2.6; for fluorine the adiabat cannot be traced with the available equation of state (valid to 20 MPa) and no solution exists. That leaves 18 substances for the slope test. Melting curves are compared up to the lowest of 1 GPa, the pressure limit of the equation of state, the range of the melting correlation, and the first solid–solid–liquid triple point (beyond which a different crystal coexists with the liquid); n-butane, whose usable range is under 3 % in temperature, drops out, leaving 17.

**Numerics.** The adiabat is traced on 220 densities up to $1.8\rho_l$ by root-finding on $s^{\mathrm{res}}$ and interpolated with cubic splines in $\ln\rho$. Equation (7) is solved by bracketing and Brent's method. The melting curve is obtained by solving the two coexistence conditions with a quasi-Newton method, marching in temperature. Along the predicted argon curve the numerical $dP/dT$ agrees with $\Delta S/\Delta V$ computed from the model's own phases to 4 parts in $10^6$, confirming thermodynamic consistency. Nothing is fitted anywhere.

## 4. Results

### 4.1 The crystal is on the line

Figure 1 shows the central claim directly for four dissimilar substances. The blue curve is the liquid's isochore at the *measured* crystal density, taken from the equation of state; the dashed line is its tangent at the reference state, extended down in energy; the orange diamond is the crystal, placed using only the calorimetric enthalpy of fusion and the measured volume change. The extrapolation is long: the crystal lies between 1 kJ/mol (methane) and 13 kJ/mol (carbon dioxide) below the reference liquid state. Read as a prediction of the crystal's density at the triple point, the closure is within a median of 0.9 % of the measured value over the 18 substances of Table 1 (mean 1.2 %, worst case n-pentane at 4.2 %).

![**Figure 1.** The virial–energy plane at the measured density of the crystal. Solid blue: stable liquid along that isochore (reference equation of state); dotted blue: its metastable continuation below the freezing temperature, shown for orientation and not used; blue circle: the reference liquid state on the configurational adiabat through the triple-point liquid; dashed grey: straight line through it with the liquid's slope $\gamma$; orange diamond: the crystal at the triple point from calorimetry and the measured volume change. The closure asserts that the diamond lies on the dashed line.](figures/fig1_wu_line.png)

### 4.2 Volume of fusion and initial slope

**Table 1.** Triple-point test. $\Delta S_{\mathrm{fus}}/R$ from calorimetry; $\gamma$ is the liquid's density-scaling exponent at the triple point; $\Delta V/V_l$ is the volume change on melting relative to the liquid volume (measured = Clausius–Clapeyron with the measured initial slope). Slopes $dP/dT$ in MPa/K. *L0* = liquid-only adiabat rule, *closure* = Eq. (7), *$R\ln2$ rule* = Eq. (12). The last column flags reference liquid states beyond the stated validity range of the equation of state.

| Substance | $T_t$ (K) | $\Delta S_{\mathrm{fus}}/R$ | $\gamma$ | $\Delta V/V_l$ measured (%) | $\Delta V/V_l$ closure (%) | slope measured | slope closure | closure / measured | L0 / measured | $R\ln2$ rule / measured | EOS extrapolated |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Neon | 24.56 | 1.61 | 7.61 | 13.0 | 12.1 | 6.38 | 6.86 | 1.08 | 0.75 | 0.95 | no |
| Argon | 83.81 | 1.69 | 5.75 | 12.5 | 11.3 | 3.99 | 4.41 | 1.11 | 0.83 | 0.95 | no |
| Krypton | 115.77 | 1.70 | 6.12 | 12.4 | 12.8 | 3.32 | 3.24 | 0.97 | 0.79 | 0.92 | yes |
| Nitrogen | 63.15 | 1.35 | 5.67 | 7.7 | 7.8 | 4.55 | 4.47 | 0.98 | 0.84 | 1.08 | no |
| Carbon monoxide | 68.16 | 1.47 | 4.75 | 8.4 | 8.9 | 4.43 | 4.18 | 0.94 | 0.88 | 1.00 | yes |
| Oxygen | 54.36 | 0.97 | 4.69 | 3.8 | 4.0 | 8.71 | 8.19 | 0.94 | 0.95 | 1.47 | yes |
| Fluorine | 53.48 | 1.15 | 5.84 | 4.2 | — | 10.19 | — | — | 0.82 | 1.13 | — |
| Methane | 90.69 | 1.25 | 6.49 | 7.5 | 7.4 | 3.90 | 3.96 | 1.02 | 0.82 | 1.17 | no |
| Carbon dioxide | 216.59 | 5.01 | 3.11 | 23.7 | 21.4 | 4.70 | 5.20 | 1.11 | 0.54 | 0.43 | yes |
| Cyclohexane | 279.47 | 1.15 | 7.02 | 4.7 | 4.6 | 1.94 | 1.94 | 1.00 | 0.90 | 1.57 | no |
| Ethylene | 103.99 | 3.87 | 5.09 | 10.6 | 10.3 | 7.12 | 7.27 | 1.02 | 0.73 | 0.45 | yes |
| Ethane | 90.37 | 3.62 | 6.22 | 10.5 | 8.1 | 6.22 | 8.03 | 1.29 | 1.01 | 0.61 | no |
| Propane | 85.53 | 4.92 | 6.64 | 6.3 | 7.2 | 10.78 | 9.40 | 0.87 | 0.70 | 0.36 | no |
| Propylene | 87.95 | 4.11 | 4.98 | 6.1 | 6.7 | 10.29 | 9.24 | 0.90 | 0.83 | 0.40 | no |
| n-Butane | 134.90 | 4.15 | 6.18 | 7.3 | 8.8 | 5.98 | 4.95 | 0.83 | 0.74 | 0.46 | yes |
| Isopentane | 112.65 | 5.50 | 5.92 | 6.1 | 7.2 | 8.23 | 6.98 | 0.85 | 0.76 | 0.40 | no |
| n-Pentane | 143.47 | 7.04 | 6.80 | 8.2 | 11.9 | 7.60 | 5.21 | 0.69 | 0.54 | 0.32 | yes |
| Methanol | 175.61 | 2.20 | 2.49 | 8.6 | 7.4 | 6.00 | 6.99 | 1.17 | 1.08 | 0.50 | no |
| Ethanol | 159.10 | 3.73 | 5.27 | 8.3 | 7.5 | 7.37 | 8.16 | 1.11 | 0.63 | 0.39 | yes |
| Hydrogen (quantum) | 13.96 | 1.03 | -8.23 | 10.8 | — | 3.04 | — | — | 0.06 | 0.96 | — |
| Water (network; $\gamma<0$) | 273.16 | 2.65 | -0.21 | 10.8 | — | 11.34 | — | — | -3.02 | — | — |

Table 1 and Fig. 2 give the triple-point test. Over the 18 classical substances the closure's predicted slope has a geometric-mean ratio to experiment of 0.98, a root-mean-square logarithmic deviation of 0.14 and a median absolute deviation of 10 %; 13 of 18 lie within ±15 %. The test spans a factor of 5.6 in slope (1.9 to 10.8 MPa/K) and a factor of 6 in relative volume change (3.8 % for oxygen to 24 % for carbon dioxide). The liquid-only adiabat rule is biased low by 21 % (geometric mean 0.79, 5 of 19 within ±15 %), as Eq. (10) predicts. The $R\ln2$ rule,

$$\Delta S_{\mathrm{fus}}=R\ln 2+\beta_V\,\Delta V_{\mathrm{fus}},\tag{12}$$

performs as designed for the noble gases and collapses for molecules whose melting releases orientational entropy (geometric mean 0.67, r.m.s. 0.65). Restricting the closure to the ten fluids whose reference state lies inside the stated pressure range of the equation of state changes the r.m.s. deviation only from 0.14 to 0.13, so extrapolation of the equations of state is not the main source of error.

![**Figure 2.** Initial slope of the melting line at the triple point: prediction against measurement for 18 classical substances (19 for the two baselines, which do not require a solution of Eq. (7)). Blue circles: closure, Eq. (7), using only the liquid equation of state and the enthalpy of fusion. Orange squares: liquid-only adiabat rule, Corollary 1. Green triangles: the $R\ln 2$ rule, Eq. (12). The band is ±15 %.](figures/fig2_slopes.png)

Three rows deserve comment.

*Ethane* is the largest overestimate (ratio 1.29). Ethane has three solid phases within 0.7 K of its triple point, and the CRC value used by our selection rule, 2.72 kJ/mol, is the sum over all of them. The crystal that actually coexists with the liquid at the triple point is the plastic phase I, for which the NIST Chemistry WebBook lists $\Delta H_{\mathrm{fus}}=0.583$ kJ/mol (Atake and Chihara) [18]. With that value the closure gives 6.49 MPa/K against the measured 6.22, a ratio of 1.04. We report the CRC-based number in the table because the rule was fixed in advance, and note that this correction was made after seeing the result.

*n-Pentane* is the largest underestimate (ratio 0.69), and the other C3–C5 hydrocarbons lean the same way (0.83–0.90). Two things contribute. Their "measured" initial slopes are Simon-fit extrapolations from high-pressure points [16]. More fundamentally, part of the enthalpy of fusion of a flexible molecule is *intramolecular*: the liquid contains gauche conformers and the crystal does not. That energy does not couple to the virial, so feeding the whole $\Delta H_{\mathrm{fus}}$ into Eq. (7) overestimates the volume change. The sign of the error is the one this argument predicts; we have not attempted a quantitative correction.

*Methanol and ethanol* are hydrogen-bonded, and isomorph theory gives no reason to expect success. The closure nonetheless lands within 17 % and 11 %. We regard this as an empirical fact worth reporting, not as support for the theory in associated liquids.

The same data give the exponent comparison of Section 2.4 directly. For 17 of the 19 fluids the measured melting-line exponent $\Gamma$ is smaller than the liquid's $\gamma$ (argon 3.5 against 5.8, methane 4.1 against 6.5, carbon dioxide 0.9 against 3.1), and the closure reproduces $\Gamma$ (argon 2.8, methane 3.9, carbon dioxide 0.7).

### 4.3 Melting curves to 1 GPa

**Table 2.** Melting curves predicted without any melting-curve input, compared with measured curves up to the stated cap (lowest of: 1 GPa, the pressure limit of the equation of state, the range of the melting correlation, the first solid–solid–liquid triple point). *Rise error*: relative error of the predicted melting-point rise $T_m(P_{\mathrm{cap}})-T_t$. *Mean $|\Delta T|/T$*: mean absolute relative deviation of the predicted melting temperature over the range.

| Substance | $f$ | $T_{\mathrm{cap}}/T_t$ | $P_{\mathrm{cap}}$ (MPa) | rise error, closure (%) | rise error, liquid-only rule (%) | mean $\lvert\Delta T\rvert/T$, closure (%) | source of measured curve (CoolProp key) |
|---|---|---|---|---|---|---|---|
| Neon | 3 | 4.45 | 993 | -1 | +42 | 0.36 | Bell-NeonMelting-2026 |
| Argon | 3 | 3.03 | 999 | -13 | +14 | 6.22 | Tegeler-JPCRD-1999 |
| Krypton | 3 | 1.46 | 200 | +4 | +24 | 0.65 | Michels-PHYSICA-1962 |
| Nitrogen | 3 | 3.02 | 998 | +14 | +33 | 5.22 | Span-JPCRD-2000 |
| Carbon monoxide | 3 | 1.29 | 100 | +12 | +18 | 1.29 | Barreiros-JCT-1982 |
| Oxygen | 3 | 1.16 | 80 | +3 | +16 | 0.30 | Younglove-NIST-1982 |
| Methane | 3 | 2.81 | 996 | -1 | +25 | 0.78 | Abramson-HPR-2011 |
| Carbon dioxide | 5 | 1.51 | 799 | -18 | +84 | 3.47 | Span-JPCRD-1996 |
| Cyclohexane | 3 | 1.43 | 250 | -4 | +7 | 0.54 | Penoncello-IJT-1995 |
| Ethylene | 6 | 1.06 | 47 | -1 | +36 | 0.06 | Smukala-JPCRD-2000 |
| Ethane | 6 | 2.05 | 900 | -7 | +16 | 5.03 | Buecker-JPCRD-2006 |
| Propane | 6 | 1.97 | 999 | -8 | +21 | 1.51 | Reeves-JCP-1964 |
| Propylene | 6 | 1.25 | 275 | +27 | +34 | 2.50 | Reeves-JCP-1964 |
| Isopentane | 6 | 1.88 | 999 | +18 | +27 | 5.30 | Reeves-JCP-1964 |
| n-Pentane | 6 | 1.60 | 779 | +41 | +79 | 9.87 | Reeves-JCP-1964 |
| Methanol | 3 | 1.40 | 798 | +5 | +17 | 0.38 | deReuck-BOOK-1993 |
| Ethanol | 6 | 1.20 | 279 | -4 | +31 | 0.47 | Sun-BBPC-1988 |

![**Figure 3.** Melting curves of 17 substances. Black: measured (melting-pressure correlations, Table 2). Blue: predicted from the liquid equation of state and the triple-point enthalpy of fusion, with no melting-curve input. Orange dashed: the liquid-only adiabat rule. The number in each panel is the error of the predicted rise of the melting temperature at the top of the range.](figures/fig3_melting_curves.png)

Figure 3 and Table 2 compare predicted and measured melting curves. Because all curves share the triple point, the fair measure of success is the error in the pressure-induced *rise* $T_m(P)-T_t$, not in $T_m$ itself. At the top of each measured range the closure's median error in the rise is 7 % (mean 11 %); 8 of 17 substances are within 5 % and 13 within 15 %. The liquid-only adiabat rule has a median error of 25 % and overestimates the rise for every substance. Expressed in temperature, the mean deviation of the predicted melting temperature over the whole range has a median of 1.3 % and a maximum of 9.9 %.

The best cases are remarkable given that nothing was fitted: neon to 4.4 times its triple-point temperature and 1 GPa within 1 %, methane to 2.8 $T_t$ and 1 GPa within 1 %. The worst are again the flexible hydrocarbons (n-pentane +41 %, propylene +27 %, isopentane +18 %) and carbon dioxide (−18 %), whose reference states lie furthest beyond the pressure range of its equation of state. Argon, the best-characterised substance in the set, is off by −13 %: its initial slope is overestimated by 11 % and the error persists along the curve. For argon the hidden-scale-invariance premise is as good as it gets, so we take this as a measure of the intrinsic accuracy of a *linear* virial–energy line; Fig. 1 shows the slight curvature of the isochore.

![**Figure 4.** Error of the predicted rise of the melting temperature at the top of each measured range (temperature and pressure of that point in parentheses), for the closure and for the liquid-only adiabat rule.](figures/fig4_shift_errors.png)

### 4.4 Blind tests: benzene and toluene

Neither benzene nor toluene has a melting correlation in the data set. Osugi *et al.* [17] measured their freezing pressures with a free-piston gauge to better than one part in $10^3$. Using only the equations of state and the CRC enthalpies of fusion (9.87 and 6.64 kJ/mol), the closure predicts:

| | measured [17] | predicted | error in $P$ | error in $T_m$ at the measured $P$ | liquid-only rule, error in $P$ |
|---|---|---|---|---|---|
| Benzene, 25 °C | 69.3 MPa | 61.0 MPa | −12 % | +0.9 % (+2.5 K) | −33 % |
| Toluene, 0 °C | 631.6 MPa | 595.6 MPa | −6 % | +1.9 % (+5.2 K) | −14 % |
| Toluene, 25 °C | 843.3 MPa | 770.4 MPa | −9 % | +3.4 % (+10.2 K) | −16 % |

For toluene these points lie 95 and 120 K above the triple point and beyond the 500 MPa limit of its equation of state. The predicted initial slopes are 3.02 MPa/K for benzene and 5.44 MPa/K for toluene; the Simon parameters quoted in Ref. [17] (benzene from Babb [2]) correspond to 3.36 and 5.28 MPa/K.

![**Figure 5.** Blind tests. Black diamonds: free-piston-gauge freezing pressures of Osugi *et al.* (1968) [17]. Grey: Simon fits to melting measurements quoted in that paper. Blue: closure prediction. Orange dashed: liquid-only adiabat rule.](figures/fig5_blind_aromatics.png)

### 4.5 Where it fails

*Hydrogen.* The residual heat capacity and $\gamma$ of liquid hydrogen at its triple point are negative ($\gamma=-8.2$): zero-point motion, not the classical potential-energy landscape, controls the liquid. The applicability test of Section 2.6 rejects it. Neon, which is mildly quantum, passes the test and is predicted well.

*Water.* $\gamma=-0.2$ at the triple point, reflecting the density anomaly; the test rejects it, and ice is in any case less dense than the liquid, which no single-line picture with positive $\gamma$ can produce.

*Fluorine, and three of the 55 fluids without melting data* (R12, RC318, n-dodecane): the adiabat could not be traced or Eq. (7) had no root within $1.8\rho_l$. We list these as "no prediction" and do not tune the numerics to recover them.

*Flexible chains.* The systematic underestimate of the slope for C3–C5 hydrocarbons (Section 4.2) means that predictions for longer chains in Table 3 should be read as lower bounds on $dP/dT$.

### 4.6 Robustness

*Reference state.* The closure should not depend on which liquid state on the isochore anchors the line. Replacing the adiabat state by the liquid at the crystal's density *and* temperature (a metastable compressed liquid) changes the predicted volume change by a few percent for most fluids (geometric-mean ratio to experiment 1.04, r.m.s. 0.18, median 8 %). The isochoric lines are therefore straight to within the accuracy we claim and not better.

*Enthalpy of fusion.* A ±5 % change in $\Delta H_{\mathrm{fus}}$ changes the predicted volume of fusion by about ±4 % and the predicted slope by only ±1 to ±3 %, as Eq. (10) leads one to expect: to first order the slope is a property of the liquid alone.

*Crystal degrees of freedom.* See Section 2.5.

## 5. Discussion

**What the result says.** The pressure dependence of melting is, to a useful approximation, written in the liquid. The crystal enters through a single scalar, its energy relative to the liquid, and its density then follows from the liquid's own virial–energy line. This is a stronger statement than "the melting line is parallel to an isomorph", which is the first-order limit and is quantitatively poor for molecular substances (bias −21 % in slope, +25 % in the rise of $T_m$). The improvement comes entirely from taking the density jump between the phases seriously.

**Relation to classical rules.** Simon and Glatzel's equation has two constants per substance, traditionally interpreted through the internal pressure and the Grüneisen parameter [2]. The present construction computes the curve those constants describe. Equation (12) is recovered in spirit, a linear relation between entropy and volume of fusion with a liquid coefficient, but with the constant $R\ln2$ replaced by a structure that accommodates rotational melting, which is why carbon dioxide and ethylene are handled where Eq. (12) fails by a factor of two.

**What it does not do.** It does not predict the melting temperature or the enthalpy of fusion. Nothing in the liquid can: in this data set the residual entropy of the liquid at its triple point ranges from $-3.2R$ (neon) and $-3.55R$ (argon, krypton, xenon alike) to $-25R$ (methyl oleate), and the reduced triple-point temperature $T_t/T_c$ from 0.21 to 0.71, with no liquid-state quantity taking a common value. The melting temperature is set by a competition of free energies in which errors of 1 kJ/mol matter, and it depends on how a specific molecule packs. The closure takes $T_m$ and $\Delta H_{\mathrm{fus}}$ as given and predicts everything pressure does next.

**A recipe for a new compound.** (1) Measure $T_m$ and $\Delta H_{\mathrm{fus}}$ by calorimetry. (2) Obtain a liquid equation of state, measured or from a molecular-based model. (3) Trace the configurational adiabat through the liquid at $T_m$ and solve Eq. (7) for the crystal density. This gives the density of a crystal that may never have been examined by diffraction, the volume change on melting, and $dT_m/dP$. (4) Build Eq. (11) and solve for the melting curve. (5) Check applicability first: $\gamma>0$, $c_v^{\mathrm{res}}>0$, and treat flexible chains and hydrogen-bonded networks with caution. Table 3 applies steps 1–3 to 52 substances for which our data set contains no melting-curve information. They are offered as predictions to be checked.

**Limitations.** The test set is 18 substances and is dominated by small molecules, because that is where reference equations of state and melting data coexist. "Measured" initial slopes inherit the quality of old melting correlations. Equations of state are used beyond their stated pressure range for about half the fluids; the evidence that this is not the dominant error (Section 4.2) is indirect. We have not propagated equation-of-state uncertainties. Enthalpies of fusion that lump neighbouring solid–solid transitions, as for ethane, silently corrupt the input. The accuracy, 10–15 % in slope and volume and 7 % in the rise of the melting point, is useful where nothing else is available and is not competitive with a fit where melting data exist. Finally, the linear line is an approximation even for argon; a controlled treatment of its curvature is the obvious next step.

## 6. Conclusion

The crystal of a molecular substance at its melting point sits, to within about a percent in density, on the straight line that its own liquid draws in the virial–energy plane. That single geometric fact, combined with a calorimetric heat of fusion, yields the volume change on melting, the slope of the melting line and the melting curve to the gigapascal range without adjustable parameters and without any measurement on the crystal. The first-order version of the idea belongs to isomorph theory; the closure that makes it quantitative for real substances, the explanation of why melting lines are steeper than liquid adiabats, and the test against reference data are the contributions of this work. The result holds for noble gases, diatomics, small rigid molecules and, unexpectedly, two alcohols; it degrades for flexible chains and fails for hydrogen and water, in the directions the theory anticipates.

## Data and code availability

Everything needed to reproduce every number, table and figure is in the accompanying repository: `analysis/hsi.py` (the model), `analysis/run_all.py` (all substances), `analysis/blind_aromatics.py`, `analysis/checks.py`, `analysis/make_tables.py`, `analysis/make_figures.py`, and the outputs in `results/`. The software environment is recorded in `requirements.txt`.

## References

1. F. E. Simon and G. Glatzel, *Z. Anorg. Allg. Chem.* **178**, 309 (1929).
2. S. E. Babb Jr., "Parameters in the Simon equation relating pressure and melting temperature", *Rev. Mod. Phys.* **35**, 400 (1963).
3. F. A. Lindemann, *Phys. Z.* **11**, 609 (1910).
4. S. M. Stishov, "The thermodynamics of melting of simple substances", *Sov. Phys. Usp.* **17**, 625 (1975).
5. J. L. Tallon, "The entropy change on melting of simple substances", *Phys. Lett. A* **76**, 139 (1980).
6. N. P. Bailey, U. R. Pedersen, N. Gnan, T. B. Schrøder and J. C. Dyre, "Pressure-energy correlations in liquids. I. Results from computer simulations", *J. Chem. Phys.* **129**, 184507 (2008).
7. N. Gnan, T. B. Schrøder, U. R. Pedersen, N. P. Bailey and J. C. Dyre, "Pressure-energy correlations in liquids. IV. 'Isomorphs' in liquid phase diagrams", *J. Chem. Phys.* **131**, 234504 (2009).
8. J. C. Dyre, "Hidden scale invariance in condensed matter", *J. Phys. Chem. B* **118**, 10007 (2014).
9. T. B. Schrøder and J. C. Dyre, "Simplicity of condensed matter at its core: generic definition of a Roskilde-simple system", *J. Chem. Phys.* **141**, 204502 (2014).
10. U. R. Pedersen, L. Costigliola, N. P. Bailey, T. B. Schrøder and J. C. Dyre, "Thermodynamics of freezing and melting", *Nat. Commun.* **7**, 12386 (2016).
11. A. N. Singh, J. C. Dyre and U. R. Pedersen, "Solid–liquid coexistence of neon, argon, krypton, and xenon studied by simulations", *J. Chem. Phys.* **154**, 134501 (2021).
12. D. Fragiadakis and C. M. Roland, "Connection between dynamics and thermodynamics of liquids on the melting line", *Phys. Rev. E* **83**, 031504 (2011); arXiv:1103.0500.
13. E. Grüneisen, "Theorie des festen Zustandes einatomiger Elemente", *Ann. Phys.* **344**, 257 (1912).
14. I. H. Bell, J. Wronski, S. Quoilin and V. Lemort, "Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp", *Ind. Eng. Chem. Res.* **53**, 2498 (2014). Version 8.1.0 used here; original equation-of-state and melting-line sources are identified per fluid by their CoolProp keys in `results/triple_point.csv` and Table 2.
15. C. Bell and contributors, *chemicals: Chemical properties component of Chemical Engineering Design Library (ChEDL)*, version 1.5.2, https://github.com/CalebBell/chemicals; enthalpies of fusion from the *CRC Handbook of Chemistry and Physics*.
16. L. E. Reeves, G. J. Scott and S. E. Babb Jr., "Melting curves of pressure-transmitting fluids", *J. Chem. Phys.* **40**, 3662 (1964).
17. J. Osugi, K. Shimizu, K. Yasunami, M. Moritoki and A. Onodera, "Liquid–solid transition at high pressure III. Benzene, monochlorobenzene and toluene at 25 °C", *Rev. Phys. Chem. Japan* **38**, 90 (1968).
18. NIST Chemistry WebBook, SRD 69, ethane, phase change data, https://webbook.nist.gov/cgi/cbook.cgi?ID=C74840&Mask=4 (entry attributed to Atake and Chihara, 1976).
19. J. Timmermans, "Plastic crystals: a historical review", *J. Phys. Chem. Solids* **18**, 1 (1961).
20. F. Hummel, G. Kresse, J. C. Dyre and U. R. Pedersen, "Hidden scale invariance of metals", *Phys. Rev. B* **92**, 174116 (2015); arXiv:1504.03627.

## Appendix A. Predictions

**Table 3.** Predictions for substances for which the data set contains no melting-curve information: volume change on melting and initial pressure coefficient of the melting temperature. Rows flagged *yes* rely on equation-of-state extrapolation beyond its stated pressure range and are correspondingly less certain. Plastic (rotator-phase) crystals are identified by $\Delta S_{\mathrm{fus}}<2.5R$.

| Substance | $T_t$ (K) | $\Delta H_{\mathrm{fus}}$ (kJ/mol) | $\Delta S_{\mathrm{fus}}/R$ | predicted $\Delta V/V_l$ (%) | predicted $dT_m/dP$ (K/MPa) | EOS extrapolated |
|---|---|---|---|---|---|---|
| 1-Butene | 87.80 | 3.96 | 5.42 | 6.8 | 0.103 | yes |
| Vinyl chloride | 119.31 | 4.92 | 4.96 | 8.6 | 0.105 | yes |
| Isohexane | 119.60 | 6.27 | 6.31 | 7.2 | 0.146 | no |
| R218 | 125.45 | 0.48 | 0.46 | 0.9 | 0.231 | yes |
| R41 | 129.82 | 1.43 | 1.32 | 5.2 | 0.160 | yes |
| R161 | 130.00 | 4.02 | 3.72 | 6.3 | 0.103 | yes |
| Isobutene | 132.40 | 5.92 | 5.38 | 10.3 | 0.168 | yes |
| Carbonyl sulfide | 134.30 | 4.73 | 4.24 | 12.0 | 0.151 | yes |
| cis-2-Butene | 134.30 | 7.31 | 6.55 | 11.6 | 0.151 | yes |
| R32 | 136.34 | 4.51 | 3.97 | 11.4 | 0.126 | yes |
| R142b | 142.72 | 3.88 | 3.27 | 5.9 | 0.151 | yes |
| n-Perfluorobutane | 144.00 | 7.66 | 6.40 | 12.4 | 0.271 | yes |
| Ethylene oxide | 160.65 | 5.17 | 3.87 | 8.7 | 0.115 | no |
| R143a | 161.34 | 6.19 | 4.61 | 15.1 | 0.249 | yes |
| Xenon | 161.40 | 2.27 | 1.69 | 12.7 | 0.400 | no |
| R11 | 162.68 | 6.89 | 5.09 | 6.2 | 0.114 | yes |
| Tetrahydrofuran | 164.76 | 8.54 | 6.23 | 12.0 | 0.163 | yes |
| Novec649 | 165.00 | 12.79 | 9.32 | 11.2 | 0.232 | yes |
| R123 | 166.00 | 7.63 | 5.53 | 9.3 | 0.174 | yes |
| trans-2-Butene | 167.60 | 9.76 | 7.00 | 17.6 | 0.230 | yes |
| R141b | 169.68 | 5.00 | 3.54 | 6.8 | 0.184 | no |
| R245fa | 171.05 | 7.99 | 5.62 | 11.4 | 0.199 | yes |
| Chlorine | 172.17 | 6.40 | 4.47 | 17.3 | 0.189 | yes |
| R116 | 173.10 | 2.69 | 1.87 | 9.7 | 0.508 | yes |
| R115 | 173.57 | 1.86 | 1.29 | 3.9 | 0.323 | yes |
| n-Hexane | 177.83 | 13.08 | 8.85 | 14.6 | 0.225 | yes |
| Toluene | 178.00 | 6.64 | 4.49 | 7.3 | 0.184 | yes |
| Ethylbenzene | 178.20 | 9.18 | 6.20 | 8.4 | 0.178 | yes |
| Acetone | 178.50 | 5.77 | 3.89 | 7.6 | 0.150 | no |
| Cyclopentane | 179.70 | 0.61 | 0.41 | 1.0 | 0.254 | no |
| Nitrous oxide | 182.33 | 6.54 | 4.31 | 21.7 | 0.215 | yes |
| n-Heptane | 182.55 | 14.03 | 9.24 | 13.9 | 0.233 | yes |
| Hydrogen sulfide | 187.70 | 2.38 | 1.53 | 8.2 | 0.222 | yes |
| R1123 | 195.15 | 9.07 | 5.59 | 22.1 | 0.280 | yes |
| Ammonia | 195.50 | 5.66 | 3.48 | 14.6 | 0.117 | yes |
| Propylene glycol | 213.00 | 8.18 | 4.62 | 5.5 | 0.099 | no |
| n-Octane | 216.37 | 20.73 | 11.52 | 17.7 | 0.277 | yes |
| n-Nonane | 219.70 | 15.47 | 8.47 | 12.8 | 0.300 | yes |
| R1130(E) | 223.31 | 9.53 | 5.13 | 16.1 | 0.265 | yes |
| Sulfur hexafluoride | 223.56 | 5.02 | 2.70 | 17.0 | 0.600 | yes |
| m-Xylene | 225.30 | 11.60 | 6.19 | 14.9 | 0.334 | yes |
| R113 | 236.93 | 2.47 | 1.25 | 4.0 | 0.426 | no |
| 1,2-Dichloroethane | 237.52 | 8.84 | 4.48 | 11.0 | 0.219 | yes |
| n-Decane | 243.50 | 28.72 | 14.19 | 20.6 | 0.323 | yes |
| n-Undecane | 247.54 | 22.20 | 10.79 | 11.8 | 0.264 | yes |
| o-Xylene | 247.99 | 13.60 | 6.60 | 14.3 | 0.301 | yes |
| Methyl oleate | 253.47 | 49.54 | 23.51 | 10.3 | 0.174 | yes |
| Neopentane | 256.60 | 3.10 | 1.45 | 8.0 | 0.762 | yes |
| Benzene | 278.67 | 9.87 | 4.26 | 13.4 | 0.331 | yes |
| p-Xylene | 286.40 | 17.12 | 7.19 | 17.8 | 0.364 | yes |
| Methyl palmitate | 302.71 | 44.16 | 17.54 | 11.7 | 0.251 | yes |
| Methyl stearate | 311.84 | 49.34 | 19.03 | 11.7 | 0.260 | yes |

## Appendix B. Derivation of Eq. (10)

Let $\xi=\ln(\rho/\rho_l)$ along the reference adiabat and expand

$$W_{\mathrm{ad}}(\xi)=-RT+k_1\xi+\tfrac12k_2\xi^2,\qquad \gamma_{\mathrm{ad}}(\xi)=\gamma+\gamma'\xi,$$

with $P_t\approx0$ so that $W_s=W_l=-RT$. Then

$$\frac{W_{\mathrm{ad}}(x)+RT}{\gamma_{\mathrm{ad}}(x)}=\frac{k_1}{\gamma}\,x+\Big[\frac{k_2}{2\gamma}-\frac{k_1\gamma'}{\gamma^2}\Big]x^2,\qquad \int_0^xW_{\mathrm{ad}}\,d\xi=-RTx+\tfrac12k_1x^2 .$$

Equation (8) gives

$$\Delta U_{\mathrm{fus}}=x\Big(\frac{k_1}{\gamma}+RT\Big)+x^2\Big[\frac{k_2}{2\gamma}-\frac{k_1\gamma'}{\gamma^2}-\frac{k_1}{2}\Big].$$

Differentiating $W=P/\rho-RT$ along the adiabat with Eq. (4) gives $k_1=K_\sigma/\rho_l-\gamma RT$ at zero pressure, where $K_\sigma$, the derivative $dP/d\ln\rho$ at constant $s^{\mathrm{res}}$, equals $K_T+\gamma T\beta_V$; hence $k_1/\gamma+RT=K_\sigma/(\rho_l\gamma)$. With $\Delta V=(1-e^{-x})/\rho_l$ and $\Delta H_{\mathrm{fus}}\approx\Delta U_{\mathrm{fus}}$ at zero pressure,

$$\frac{\Delta H_{\mathrm{fus}}}{T\,\Delta V}=\frac{K_\sigma}{\gamma T}\,\big[1+(B+\tfrac12)\,x\big].$$

Since $K_\sigma/(\gamma T)=\beta_V+K_T/(\gamma T)$ and, to leading order, $x=\rho_l\,\Delta H_{\mathrm{fus}}\,\gamma/K_\sigma$, the correction equals $(B+\tfrac12)\,\rho_l\,\Delta S_{\mathrm{fus}}$, which is Eq. (10).
