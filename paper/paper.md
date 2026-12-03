# Melting on the Liquid’s Line

**A parameter-free link between the heat, the volume and the pressure dependence of melting, tested on reference equations of state**

Tom Maciejewski, Independent Researcher

Version 2, 3 December 2026

Preprint, not peer reviewed

## Abstract

The slope of a melting line follows from the Clausius–Clapeyron equation only if the volume change on melting is known, which requires the density of the crystal at its melting point. We test a closure that removes this requirement for liquids with strong virial–potential-energy correlations: *the crystal is placed on the liquid’s isochoric virial–energy line*. With the calorimetric enthalpy of fusion and the liquid’s equation of state as the only inputs, and no adjustable parameter, it gives the volume change on melting, the initial slope of the melting line and, through a crystal free energy built from the same liquid functions, the melting curve. To first order the closure reduces to the known statement that the melting line is parallel to the liquid’s configurational adiabat. We apply it to every pure fluid for which a reference equation of state reaching the triple point, a measured enthalpy of fusion and a melting-pressure correlation are jointly available (22 substances); hydrogen and water are rejected beforehand by an applicability test and fluorine has no solution, leaving 19. For the 18 whose measured slope passes a thermodynamic consistency screen, the ratio of predicted to measured initial slope has a geometric mean of 0.97 (95 % bootstrap interval 0.91–1.03) and a root-mean-square logarithmic deviation of 0.13 (0.08–0.18); the one substance that fails the screen, isobutane, is off by a factor of 2.1. Where the measured slope rests on melting data near the triple point ($`n=12`$) the deviation is 0.06 and all predictions are within ±15 %; for five C3–C5 hydrocarbons, whose measured slopes are extrapolated from above 100 MPa, it is 0.22 and every prediction is low. Directly measured volume changes are reproduced within 1 % for nitrogen and carbon dioxide but not for oxygen. Melting curves predicted up to 1 GPa reproduce the measured rise of the melting temperature with a median error of 8 % ($`n=17`$; interval 4–14 %), against 25 % for the adiabat rule; for benzene and toluene, tested out of sample, the predicted rise is too large by 5–13 % at up to 843 MPa. The propagated uncertainty of the inputs is 6 % in the median. The closure does not predict melting temperatures or enthalpies of fusion. We state which parts are known, which are new to our knowledge, and which analysis choices were made after seeing results.

## In plain language

Squeeze a liquid and its freezing point shifts. How far it shifts depends on how much the material shrinks when it freezes, and that shrinkage is awkward to measure because it requires the density of the solid right at its melting point. This paper tests the idea that the liquid already carries the answer. A liquid’s pressure and its internal energy rise and fall together along a nearly straight line, and the solid is assumed to sit on the continuation of that line. Measure how much heat it takes to melt the solid, slide down the liquid’s line by that amount of energy, and you can read off the solid’s density; from there the shift of the melting point with pressure follows. For 18 substances, from neon to ethanol, this gets the initial shift right to about 9 % in the typical case, with nothing adjusted to fit, and it follows measured melting curves up to roughly ten thousand atmospheres with a typical error of 8 % in the rise of the melting point. It is worse for chain-like molecules, it does not apply to water or to liquid hydrogen, and it does not tell you the melting point itself.

## 1. The problem

A pure substance melts where the Gibbs energies of crystal and liquid are equal. Thermodynamics tells us exactly how that point moves with pressure,

``` math
\frac{dP}{dT}\bigg|_{\mathrm{melt}}=\frac{\Delta S_{\mathrm{fus}}}{\Delta V_{\mathrm{fus}}}=\frac{\Delta H_{\mathrm{fus}}}{T\,\Delta V_{\mathrm{fus}}},\tag{1}
```

but only if both the heat and the volume change of fusion are known. The heat is accessible: a calorimeter delivers $`\Delta H_{\mathrm{fus}}`$ and $`T_m`$ for a few milligrams of almost anything. The volume change is harder. It needs the density of the crystal at its melting point, which for most compounds has not been measured, and it changes along the melting line in a way Eq. (1) does not predict. In practice melting curves are therefore *fitted*, most often with the Simon–Glatzel form $`P=P_0+a[(T/T_0)^c-1]`$ \[1, 2\], whose two constants must be supplied by high-pressure measurements on each substance.

Several lines of work try to do without measurements on each substance, and the present paper is a continuation of them.

*Lindemann-type laws.* Lindemann’s criterion \[3\], in the differential form due to Gilvarry \[4\], ties the melting line to the Grüneisen parameter $`\gamma_G`$ of the solid, $`d\ln T_m/d\ln\rho=2(\gamma_G-\tfrac13)`$. Stacey and Irvine \[5\] gave this law a thermodynamic basis that is the direct precursor of what follows. They assumed that the Mie–Grüneisen equation also describes the pressure change when a material is melted at constant volume, with the latent heat $`L`$ appearing as potential energy, so that $`L/\Delta V\approx K/2\gamma_G`$; from a cycle of melting at constant pressure and refreezing at constant volume they obtained corrections for thermal expansion and for the finite volume change, $`L/\Delta V=(K/2\gamma_G)[1+(\gamma_G+1)\Delta V/V]+\gamma_GC_VT_m/V`$ (their Eq. 28). Their relation uses the bulk modulus and Grüneisen parameter of the solid and was aimed at extrapolating the melting curve of iron to core pressures; they remarked that an alternative cycle would express the same quantities through liquid properties, without developing it. Stevenson \[6\] wrote the law for a liquid, $`d\ln T_m/d\ln\rho=(\gamma_GC_V-1)/(C_V-\tfrac32)`$, with the liquid’s thermodynamic Grüneisen parameter and its heat capacity per atom in units of $`k_B`$.

*Entropy–volume rules.* Oriani split the entropy of fusion into an expansion term and a disordering term \[7\]. Stishov and co-workers found that $`\Delta S_{\mathrm{fus}}/R`$ of argon and sodium tends to about $`\ln 2`$ as the volume jump vanishes \[8, 9\], and Tallon wrote $`\Delta S_{\mathrm{fus}}=R\ln2+\alpha K_T\,\Delta V_{\mathrm{fus}}`$ for argon, sodium and caesium \[10\]. For molecular liquids the product $`ac`$ of the Simon constants has been identified with the internal pressure of the liquid and with $`\Delta H_{\mathrm{fus}}/\Delta V_{\mathrm{fus}}`$ (Zhokhovskii and Bogdanov; Skripov and Faizullin; reviewed in Ref. \[11\]), linear correlations between the volume change and the enthalpy of fusion have been reported for non-hydrogen-bonded aromatic compounds \[12\], and an engineering rule estimates the density of an organic solid from the density of its liquid at the triple point to about 6 % \[13\]. A recent theory of melting lines takes the liquid’s thermal pressure coefficient as the initial slope and the ratio of the phase volumes as an input \[14\].

*Isomorph theory.* In many model liquids the potential energy $`U`$ and the virial $`W`$ fluctuate in almost perfect proportion \[15–17\]. Dyre and co-workers traced this to an approximate “hidden scale invariance” of the potential-energy function and developed its consequences \[18–20\], one of which is that the melting line runs approximately parallel to the lines of constant excess entropy of the liquid. Three results of that literature are used here. First, the correlation survives crystallisation: in simulations of the Lennard-Jones system the state points of the crystal fall on the same virial–energy line as those of the liquid \[15\]. Second, the assumption that the scaling functions $`h(\rho)`$ and $`g(\rho)`$ of Eq. (5) below are the same in crystal and liquid was made explicitly by Pedersen *et al.* to estimate the driving force for crystallisation of two molecular glass formers from experimental data, with the remark that the Lennard-Jones system shows small differences \[21\]. Third, Pedersen *et al.* built a quantitative theory of the melting line of the Lennard-Jones model from first-order expansions about isomorphs of both phases, which takes simulations of the two phases at one coexistence point as input \[22\]; Singh *et al.* applied it to the noble elements with *ab initio* potentials and noted that it had not been tested for molecular fluids \[23\]. The exponent $`\gamma`$ of Eq. (3) has been evaluated from experimental data and equations of state before, for liquid metals \[24\], argon \[23\] and other fluids \[25, 26\]. Fragiadakis and Roland compared the density-scaling exponent of the *dynamics* with the exponent $`\Gamma`$ of the melting line for 43 liquids, using measured melting curves and equations of state \[27\].

This paper asks a practical question: *can the same physics be turned into a closed recipe that uses only what is routinely measurable, a liquid equation of state and a heat of fusion, and does it survive contact with real molecular substances?* The answer is a qualified yes, and the qualification is quantified below.

**What is new here, and what is not.** Most of the ingredients are known. The relation between virial and energy (Proposition 1) is an established result of isomorph theory. The premise that the crystal shares the liquid’s scaling functions has been stated before \[21\] and has simulation support for the Lennard-Jones model \[15\]. A Grüneisen relation for the latent heat, with melting split into a step at constant volume and a relaxation, is Stacey and Irvine’s idea \[5\]. The first-order result (Corollary 1) is known in three forms: as the isomorph statement that the melting line is parallel to a liquid adiabat \[18, 19\], as Stevenson’s law for liquids \[6\], and, for the solid, as the Lindemann–Gilvarry law with Stacey and Irvine’s thermal-expansion correction; a correction of relative order $`\Delta V/V`$ appears in their Eq. (28). What we have not found in the literature is (i) the *closure equation* (7), solved for the crystal’s density from the calorimetric enthalpy of fusion with the liquid’s equation of state as the only other input and without expanding in the density jump; (ii) the second-order coefficient $`\lambda`$ of Eq. (10) expressed through derivatives of the liquid’s own adiabat; (iii) the use of a crystal free energy with the liquid’s functions and calorimetrically fixed constants, Eq. (11), to predict whole melting curves; and (iv) a test of any of this on reference equations of state for a set of molecular substances. The literature search behind this statement covered the Roskilde group’s papers on freezing and melting, the geophysical literature on Lindemann-type laws, the thermodynamic-similarity literature on the Simon equation and recent papers on melting lines. It was not carried out by a specialist in any of these fields (see the statement on the use of AI tools), it cannot exclude that (i)–(iv) exist elsewhere, and the claim of novelty should be read with that limit.

## 2. Theory

### 2.1 Residual quantities

All quantities are molar. For a state $`(\rho,T)`$ we use the *residual* (excess over the ideal gas at the same density and temperature) internal energy $`U\equiv u^{\mathrm{res}}`$, which for a classical system is the mean intermolecular potential energy, and the *virial*

``` math
W\equiv \frac{P}{\rho}-RT.\tag{2}
```

Both are thermodynamic functions available from any Helmholtz-energy equation of state. Their ratio of temperature derivatives along an isochore defines the density-scaling exponent

``` math
\gamma(\rho,T)\equiv\left(\frac{\partial W}{\partial U}\right)_{\!\rho}=\frac{(\partial P/\partial T)_\rho-\rho R}{\rho\,c_v^{\mathrm{res}}},\tag{3}
```

where $`c_v^{\mathrm{res}}`$ is the residual isochoric heat capacity; the second form is a known identity \[18, 19\]. Along a *configurational adiabat*, a line of constant residual entropy $`s^{\mathrm{res}}`$, two further identities hold:

``` math
dU=W\,d\ln\rho,\qquad d\ln T=\gamma\,d\ln\rho\qquad(s^{\mathrm{res}}=\text{const}).\tag{4}
```

The first is the first law with the ideal-gas part removed; the second follows from $`ds^{\mathrm{res}}=0`$ and Eq. (3). On the tabulated adiabats used below the first identity is satisfied to a relative accuracy of 3×10⁻⁵ or better, which checks both the equations of state and our numerics.

### 2.2 One line for every configuration

**Proposition 1 (known; Refs. \[19, 20\]).** Suppose the potential energy of a configuration $`\mathbf R`$ of $`N`$ molecules at density $`\rho`$ can be written

``` math
\mathcal U(\mathbf R)=h(\rho)\,\tilde\Phi(\tilde{\mathbf R})+N g(\rho),\tag{5}
```

where $`\tilde{\mathbf R}=\rho^{1/3}\mathbf R`$ are reduced coordinates. Then every configuration at that density, whatever its structure, satisfies

``` math
\mathcal W(\mathbf R)=\gamma(\rho)\,[\,\mathcal U(\mathbf R)-N g(\rho)\,]+N\rho g'(\rho),\qquad \gamma(\rho)=\frac{d\ln h}{d\ln\rho}.\tag{6}
```

*Proof.* The virial is the derivative of the potential energy with respect to $`\ln\rho`$ at fixed reduced coordinates, $`\mathcal W=(\partial\mathcal U/\partial\ln\rho)_{\tilde{\mathbf R}}`$. Differentiating Eq. (5) gives $`\mathcal W=\rho h'\tilde\Phi+N\rho g'`$, and eliminating $`\tilde\Phi`$ with Eq. (5) gives Eq. (6). $`\square`$

Equation (6) is the configuration-space analogue of the Mie–Grüneisen equation of state \[24, 28\]. Its content is that at a given density there is *one straight line* in the $`(U,W)`$ plane, with slope $`\gamma(\rho)`$, and that liquid, glass and crystal configurations all lie on it. For the Lennard-Jones model this was observed in simulation \[15\]. It is not exact: in the general theory $`\gamma`$ depends on the phase as well as on the density \[20, 29\], and at the Lennard-Jones coexistence point studied in Ref. \[22\] the exponents of liquid and crystal differ by one per cent. Equation (5) is exact for inverse-power-law potentials (with $`g\equiv0`$; Eq. (6) and the closure of Section 2.3 are then exact as well) and is an approximation otherwise; it is not expected to hold for hydrogen-bonded networks, for strongly directional bonding, or when quantum delocalisation matters \[19, 20\].

For a real substance the line can be read off the liquid’s equation of state. Take the configurational adiabat through the triple-point liquid, and call its temperature, energy, virial and exponent at density $`\rho`$ $`T_{\mathrm{ad}}(\rho)`$, $`U_{\mathrm{ad}}(\rho)`$, $`W_{\mathrm{ad}}(\rho)`$ and $`\gamma_{\mathrm{ad}}(\rho)`$. By Eq. (4), $`T_{\mathrm{ad}}\propto h`$, and one may choose $`g\equiv U_{\mathrm{ad}}`$ (the decomposition (5) is invariant under $`g\to g+a\,h`$, $`\tilde\Phi\to\tilde\Phi-aN`$, so this is a choice of gauge, not an assumption). The line at density $`\rho`$ is then

``` math
W=W_{\mathrm{ad}}(\rho)+\gamma_{\mathrm{ad}}(\rho)\,[\,U-U_{\mathrm{ad}}(\rho)\,].\tag{6'}
```

For a real liquid the isochore is not exactly straight, so Eq. (6′) is a tangent construction: the line through the reference state on the adiabat with the slope the liquid has there. Because the melting line is steeper than the adiabat for almost all substances (Section 2.4), the reference states lie in the stable liquid, above the melting temperature at their density; no liquid state extrapolated downward in temperature is needed. (For ethane and methanol the two lines are nearly parallel at the triple point, Section 4.2, and the reference state is marginally inside the solid region.) The reference state is, however, at a higher pressure than the triple point, and for part of the test set it lies above the stated pressure limit of the equation of state (Table 1).

### 2.3 The calorimetric closure

At a point $`(T,P)`$ on the melting line let the liquid have density $`\rho_l`$ and the crystal $`\rho_s`$, with $`\Delta V=1/\rho_l-1/\rho_s`$. Calorimetry fixes where the crystal sits in the $`(U,W)`$ plane. If the kinetic and intramolecular energies are the same in the two phases at the same temperature (classical, rigid molecules),

``` math
U_s=U_l-\Delta H_{\mathrm{fus}}+P\,\Delta V,\qquad W_s=\frac{P}{\rho_s}-RT .
```

**Proposition 2 (closure).** If the crystal lies on the liquid’s line (6′) at its own density, then $`\rho_s`$ is a solution of

``` math
\boxed{\;U_l-\Delta H_{\mathrm{fus}}+P\,\Delta V\;=\;U_{\mathrm{ad}}(\rho_s)+\frac{P/\rho_s-RT-W_{\mathrm{ad}}(\rho_s)}{\gamma_{\mathrm{ad}}(\rho_s)}\;}\tag{7}
```

Every term on the right is a property of the liquid; the only crystal information on the left is the enthalpy of fusion. Using Eq. (4) to write $`U_{\mathrm{ad}}(\rho_s)=U_l+\int_{\rho_l}^{\rho_s}W_{\mathrm{ad}}\,d\ln\rho`$, the closure takes the equivalent form

``` math
\Delta U_{\mathrm{fus}}=\frac{W_{\mathrm{ad}}(\rho_s)-W_s}{\gamma_{\mathrm{ad}}(\rho_s)}-\int_{\rho_l}^{\rho_s}W_{\mathrm{ad}}(\rho)\,d\ln\rho .\tag{8}
```

In words: *compress the liquid along its adiabat to the crystal’s density, then freeze it at constant density; the virial released in the second step is $`\gamma`$ times the energy released.* Given $`\rho_s`$, Eq. (1) yields the slope of the melting line. Equation (8) shows that the closure involves the liquid only through two functions on one adiabat, $`W_{\mathrm{ad}}(\rho)`$ and $`\gamma_{\mathrm{ad}}(\rho)`$; this is what makes the propagation of equation-of-state uncertainty in Section 4.6 simple. Equation (7) is the statement under test. It is a hypothesis about the crystal, motivated by Proposition 1; it is not derived from thermodynamics.

### 2.4 Why the melting line is steeper than the adiabat

Write $`x=\ln(\rho_s/\rho_l)`$ and expand Eq. (8) at a triple point of negligible pressure. With $`k_1=dW_{\mathrm{ad}}/d\ln\rho`$, $`k_2=d^2W_{\mathrm{ad}}/d(\ln\rho)^2`$ and $`\gamma'=d\gamma_{\mathrm{ad}}/d\ln\rho`$, all evaluated in the triple-point liquid,

``` math
\Delta U_{\mathrm{fus}}=\frac{K_\sigma}{\rho_l\gamma}\,x\,\big[1+Bx+O(x^2)\big],\qquad B=\frac{k_2/2\gamma-k_1\gamma'/\gamma^2-k_1/2}{k_1/\gamma+RT},\tag{9}
```

where $`K_\sigma=K_T+\gamma T\beta_V`$ is the bulk modulus along the configurational adiabat, $`K_T`$ the isothermal bulk modulus and $`\beta_V=(\partial P/\partial T)_\rho`$ the thermal pressure coefficient (Appendix B).

**Corollary 1 (first order; known).** As $`x\to0`$,

``` math
\frac{dP}{dT}\bigg|_{\mathrm{melt}}\to\beta_V+\frac{K_T}{\gamma T},\qquad\text{equivalently}\qquad \frac{d\ln T_m}{d\ln\rho_l}\to\gamma ,
```

which is the slope of the configurational adiabat: the melting line is parallel to the liquid isomorph. This is the isomorph statement \[18, 19\]. Written with the thermodynamic Grüneisen parameter of the liquid it is Stevenson’s law \[6\]; with the properties of the solid and $`\gamma\to2\gamma_G`$ it is Stacey and Irvine’s form of the Lindemann law, $`T_m^{-1}dT_m/dP=2\gamma_G/[K(1+2\gamma_G\alpha T_m)]`$ \[5\], and with $`\gamma=2(\gamma_G-\tfrac13)`$, the relation for a harmonic solid \[24, 27\], it is the Lindemann–Gilvarry law \[4\]. We call this the *liquid-only adiabat rule* and use it as a baseline.

**Corollary 2 (second order).** Keeping the next term and using $`\Delta V=(x/\rho_l)(1-x/2+\dots)`$,

``` math
\frac{dP}{dT}\bigg|_{\mathrm{melt}}=\underbrace{\beta_V+\frac{K_T}{\gamma T}}_{\text{adiabat}}\;+\;\lambda\,\frac{\Delta S_{\mathrm{fus}}}{V_l}+O(x^2),\qquad\lambda=B+\tfrac12 .\tag{10}
```

The correction is the entropy of fusion per unit liquid volume times a dimensionless liquid property $`\lambda`$. Evaluated from the equations of state for the 19 substances of the slope test, $`\lambda`$ has a median of 1.9 (interquartile range 1.2–2.7) and is positive for 18 of them; it involves third derivatives of fitted equations of state and is noisy (range −6 to 12). Where $`\lambda>0`$ the melting line is steeper in the $`(T,P)`$ plane than the adiabat, or equivalently its density exponent $`\Gamma\equiv d\ln T_m/d\ln\rho_l`$ is smaller than $`\gamma`$. An inequality of this sign was reported by Fragiadakis and Roland: of 43 liquids, eight (the rare gases, nitrogen, oxygen, methane, ethane and neopentane) have equal exponents within the uncertainty and 35 have $`\gamma>\Gamma`$ \[27\]. Their $`\gamma`$ is the exponent that collapses dynamical data, not Eq. (3); they attribute the difference to the orientation dependence of the intermolecular potential, and they report no correlation between $`\gamma-\Gamma`$ and the entropy of fusion. Equation (10) is therefore not an explanation of their finding. It shows that an inequality of the same sign follows from the closure, as it does for solids from the finite-volume terms of Stacey and Irvine \[5\] and of Poirier \[30\]; simulations of the Lennard-Jones system are not unanimous on the sign \[31, 32\]. Equation (10) is given for insight. Because $`x`$ reaches 0.24 and because of the noise in $`\lambda`$, all numbers below come from the full closure, Eq. (7).

### 2.5 A crystal made from the liquid’s functions

To follow the melting line away from the triple point one needs the crystal’s free energy. The form consistent with Eq. (5) and with harmonic vibrations in $`f`$ rigid-body degrees of freedom is

``` math
a_s^{\mathrm{res}}(\rho,T)=g(\rho)+c_1\,h(\rho)+RT\Big[\tfrac f2\ln\frac{h(\rho)}{T}+c_0\Big],\tag{11}
```

with $`h=T_{\mathrm{ad}}`$ and $`g=U_{\mathrm{ad}}`$ taken from the liquid as above. It is a Mie–Grüneisen solid whose cold curve and Grüneisen parameter are dictated by the liquid. The constants $`c_1`$ and $`c_0`$ follow from the triple point: $`c_1`$ from the crystal energy $`U_s=g+c_1h+\tfrac f2RT`$, and $`c_0`$ from equality of chemical potentials.

**Proposition 3.** The crystal density obtained from Eq. (11) at the triple point is the solution of Eq. (7) and does not depend on $`f`$.

*Proof.* From Eq. (11), $`U_s=g+c_1h+\tfrac f2RT`$ and

``` math
W_s=\rho\,\frac{\partial a_s^{\mathrm{res}}}{\partial\rho}=W_{\mathrm{ad}}+\gamma\,\big[c_1h+\tfrac f2RT\big]=W_{\mathrm{ad}}+\gamma\,(U_s-g),
```

which is Eq. (6′); the terms in $`f`$ cancel identically. $`\square`$

The melting line is then the locus where liquid (from the equation of state) and crystal (from Eq. (11)) have equal pressure and chemical potential. We set $`f=3`$ for atoms and for rotator-phase (“plastic”) crystals, identified by $`\Delta S_{\mathrm{fus}}<2.5R`$ (a limit of about 20 J K⁻¹ mol⁻¹ is commonly attributed to Timmermans \[33\]), $`f=5`$ for linear and $`f=6`$ for non-linear molecules. (The rule is applied mechanically; it assigns $`f=3`$ to methanol, whose entropy of fusion is $`2.2R`$.) The choice matters little: halving or doubling $`f`$ moves the predicted melting temperature at the top of the tested range by a median of 0.2 % (maximum 4.6 %).

### 2.6 What would falsify it

The closure makes commitments that data can break. (a) The slope predicted from $`\Delta H_{\mathrm{fus}}`$ and the liquid alone must equal the measured initial slope of the melting line (Table 1); equivalently, the crystal point constructed from measured $`\Delta H_{\mathrm{fus}}`$ and measured $`\Delta V_{\mathrm{fus}}`$ must fall on the liquid’s line (Fig. 1). (b) The curve must be right far from the triple point, where no information was supplied (Table 2). (c) An applicability test is available before any comparison is made: $`\gamma>0`$ and $`c_v^{\mathrm{res}}>0`$ in the triple-point liquid and along the reference adiabat. Substances that fail it are outside the domain of the theory and are reported as such, not as successes.

## 3. Data and method

### 3.1 Liquids

Multiparameter Helmholtz-energy equations of state as implemented in CoolProp 8.1.0 \[34\]. The original publication for each test fluid is given in Table 4 (Appendix C); three of them (neon, propylene, n-pentane) are unpublished formulations that are distributed with the library. These equations are fitted to fluid-phase measurements and contain no information about the crystal. Each has a stated upper pressure limit $`p_{\max}`$; the reference state of Eq. (6′) lies above it for part of the set, which we flag for every substance.

### 3.2 Calorimetry

Enthalpies of fusion at the melting point are taken from the *CRC Handbook of Chemistry and Physics* \[35\] as distributed in the `chemicals` package \[36\], requested explicitly from that source. Two rules are applied to every substance by one script (`analysis/build_inputs.py`).

*Measured values only.* A substance without a CRC enthalpy of fusion is not used. (The first version of this work called the package without naming a source, which silently substituted the Joback group-contribution estimate for 15 fluids; none of them was in the tested set, but they contaminated the table of predictions. See Section 3.8.)

*Phase rule.* The enthalpy of fusion must belong to the crystal that coexists with the liquid at the triple point. The CRC value is used unless the NIST Chemistry WebBook \[37\] lists both a solid–solid transition less than 5 K below the triple point and a phase-resolved enthalpy of fusion differing from the CRC value by more than 5 %; in that case the phase-resolved value of the most recent calorimetric study listed is used. Among the 66 selected substances the rule changes one input: ethane, whose three solid phases lie within 0.7 K of the triple point. The CRC value, 2.72 kJ/mol, includes the II→I transition at 89.81 K (2.28 kJ/mol); the enthalpy of fusion of phase I is 0.583 kJ/mol \[37, 38\], confirmed by a later study that resolved a third solid phase ($`582\pm2`$ J/mol \[39\]). Two further substances (n-nonane and 1,1,1-trifluoroethane) have a transition within 5 K, but their CRC values are already phase-resolved. The WebBook has no condensed-phase tables for the elements and the small inorganic molecules of the set. For those, the CRC value was compared with one independent value from the literature (Table 5, Appendix C; 10 substances). The values agree within 2.5 % (median 1.1 %); the largest difference is for carbon dioxide, where the handbook value lies above the one adopted in a recent NIST evaluation \[40\]. None of them includes a solid–solid transition: the nearest transitions lie 6.6 K (carbon monoxide), 7.9 K (fluorine), 10.6 K (oxygen) and 27.5 K (nitrogen) below the triple point \[41–43\]. Replacing the CRC values by the independent ones changes the predicted slopes by at most 1.3 %.

The WebBook also shows how well these inputs are known. For the 46 selected substances with two or more independent calorimetric entries the median relative range of the entries is 1.1 %, and the value we use differs from the median of the entries by 0.07 % in the median (largest 2.8 %). We adopt a standard uncertainty of 2 % for $`\Delta H_{\mathrm{fus}}`$.

### 3.3 Measured melting lines

The measured side of the comparison is the melting-pressure correlation that CoolProp ships with each fluid: an empirical fit to melting-pressure measurements, used here only for comparison. The “measured” initial slope is the derivative of that correlation at the triple point, and the “measured” volume change is that slope inserted in Eq. (1); it is not a direct density measurement. The correlations are of unequal quality at the triple point, and we use three devices to keep that visible.

*Provenance classes.* For each correlation we established from the literature what its slope at the triple point rests on (Table 4, Appendix C). *Class A* (12 substances with a prediction, and fluorine): the slope is supported by melting-pressure measurements at low pressure, either because the documented basis of the correlation includes measurements below 40 MPa or because an independent low-pressure determination agrees with it within 10 %. *Class B* (propane, propylene, n-butane, isobutane, isopentane, n-pentane): the correlation is a two-constant Simon equation whose constants come from measurements above 100 MPa, so the slope at the triple point is an extrapolation. For five of these the constants are those of Reeves, Scott and Babb \[44\], whose measurements on propane and n-butane extended from about 200 to 1000 MPa with a temperature uncertainty of at least 1 K \[45, 46\]; for isobutane they are a graphical estimate through three points at 114, 305 and 372 MPa that were communicated privately \[47\]. *Class U* (methanol): we could not establish the basis. Two class-A correlations need a remark. For neon the leading term of the correlation shipped with CoolProp is fixed by the Clausius–Clapeyron equation itself, from a heat of fusion of 335 J/mol and a solid density of 1.444 g/cm³, so its slope is a measurement of the volume change, not of the melting pressure. For methane the correlation is a Simon fit to diamond-anvil measurements at 290–700 K \[48\], and we count its slope at 90.7 K as supported only because two independent equations based on measurements at 91–96 K give the same value within 0.5 % \[49, 50\].

*Consistency screen.* Along the melting line the density of the liquid changes as $`d\ln\rho_l/dT=(dP/dT-\beta_V)/K_T`$. A melting-line slope below the liquid’s thermal pressure coefficient $`\beta_V`$ would mean that the freezing liquid becomes *less* dense as the pressure rises. We therefore require $`dP/dT|_{\mathrm{melt}}>\beta_V`$ of every measured slope. The screen uses only the correlation and the liquid’s equation of state, not the closure. For the substances that pass, the ratio lies between 1.6 and 3.4. One correlation fails: isobutane, with $`dP/dT=2.33`$ MPa/K against $`\beta_V=2.63`$ MPa/K (ratio 0.89); its published form has the unusual exponent 6.12 and covers only 13 K. We report results for isobutane, mark them (†), and give every summary statistic with and without it.

*Independent values.* For 14 substances we found other determinations of the initial slope, from other fits or other data than the correlation used here (22 values; last column of Table 4). For class A they differ from the slopes used here by 2.6 % r.m.s. (largest 6.5 %; 18 values for 11 substances); for class B by −10 % to +53 % (4 values for 3 substances). For three substances the volume change has been measured without use of the melting curve: nitrogen by dilatometry \[51\], carbon dioxide from the densities of the coexisting phases \[52\] and oxygen from the X-ray molar volume of the solid \[43\]. Both kinds of independent value are compared with the closure in Section 4.2.

### 3.4 Independent high-pressure points

Liquid–solid transition pressures of benzene at 25 °C and toluene at 0 and 25 °C measured with a controlled-clearance free-piston gauge by Osugi *et al.* \[53\]. Neither fluid has a melting correlation in the data set and no melting data for them were used at any stage, but the comparison was made by the same analysis that had already been run on the main set, so it is an out-of-sample test, not a preregistered one.

### 3.5 Selection

Every pure fluid in CoolProp for which the CRC Handbook lists (i) a melting point within 1.5 K of the lower temperature limit of the equation of state, so that this limit is the solid–liquid–vapour triple point, and (ii) a measured enthalpy of fusion. This gives 66 substances, of which 22 have a melting correlation. Hydrogen and water have $`\gamma<0`$ at the triple point and are outside the domain of the theory by the test of Section 2.6. For fluorine the equation of state is valid only to 20 MPa and the adiabat cannot be followed beyond 1.5 % compression; Eq. (7) has no solution. That leaves 19 substances for the slope test, 18 of which pass the screen of Section 3.3.

Melting curves are compared up to the lowest of 1 GPa, the pressure limit of the equation of state, and the end of the first segment of the melting correlation (a second segment means that another crystal coexists with the liquid). n-Butane drops out because its usable range is under 3 % in temperature, leaving 18 curves, 17 without isobutane.

### 3.6 Numerics

The adiabat is traced on 220 densities up to $`1.8\rho_l`$ by root-finding on $`s^{\mathrm{res}}`$ and interpolated with cubic splines in $`\ln\rho`$. Equation (7) is solved by bracketing and Brent’s method, and the smallest root above $`\rho_l`$ is taken. For 6 of the 19 test substances a second root exists far up the adiabat (the lowest at $`1.22\rho_l`$, against a largest first root of $`1.27\rho_l`$), where the equations of state are used far outside their range and return temperatures of thousands of kelvin; it is not used. The melting curve is obtained by solving the two coexistence conditions with a quasi-Newton method, marching in temperature. Along the predicted curves of argon, methane and carbon dioxide the numerical $`dP/dT`$ agrees with $`\Delta S/\Delta V`$ computed from the model’s own phases to 4×10⁻⁶ or better. A second implementation that shares no code with the first (pure Python, no interpolation tables, Newton iteration on the adiabat at every density, bisection for Eq. (7)) reproduces the predicted slopes of Table 1 to a relative accuracy of $`10^{-6}`$ and the rise errors of Table 2 to 0.001 percentage points; it is provided as `anc/verify.py` and needs only the Python standard library. Nothing is fitted anywhere.

### 3.7 Statistics and uncertainty

Agreement between a predicted slope $`s_{\mathrm{p}}`$ and a measured slope $`s_{\mathrm{m}}`$ is summarised by the geometric mean of $`s_{\mathrm{p}}/s_{\mathrm{m}}`$ (bias), the root mean square of $`\ln(s_{\mathrm{p}}/s_{\mathrm{m}})`$ (scatter including bias), the median of $`|s_{\mathrm{p}}/s_{\mathrm{m}}-1|`$ and the number within ±15 %. The number of substances $`n`$ is stated with every figure. Confidence intervals are 95 % percentile intervals from 10000 bootstrap resamples of the substances (fixed seed); with $`n`$ below 20 they are wide, and they describe sampling variability of this set of substances, not a population of all liquids. The closure and the adiabat rule are compared on the same substances with the exact Wilcoxon signed-rank test on $`|\ln(s_{\mathrm{p}}/s_{\mathrm{m}})|`$.

Uncertainty of the *prediction* is propagated linearly from three inputs through sensitivity coefficients computed for each substance: the enthalpy of fusion and the two liquid functions that enter Eq. (8), $`\gamma_{\mathrm{ad}}`$ and $`W_{\mathrm{ad}}-W_l`$, each multiplied by a constant factor. The assumed standard uncertainties, the direct test with a second equation of state, and the uncertainty assigned to the *measured* slopes are given with the results in Section 4.6.

### 3.8 Changes made after the first version

The first version of this analysis (2 December 2026, archived with the code) tested 18 substances. Five things were changed afterwards, and two of them were prompted by results.

1.  *Sources of the inputs* (found by auditing the code, not by results). The melting point and enthalpy of fusion are now requested explicitly from the CRC tables. This removes 16 substances from the selected set (15 whose enthalpy of fusion was an estimate, and sulfur hexafluoride, which has no CRC melting point) and adds 6 whose CRC melting point matches the triple point. One of the added substances, isobutane, has a melting correlation and joins the test set.
2.  *Phase rule* (prompted by a result). In the first version ethane was the largest overestimate (ratio 1.29); the cause was traced to the lumped CRC enthalpy of fusion and reported as a remark. The rule of Section 3.2 was then written down and applied to all 66 substances; it changes ethane only. With the CRC value as tabulated the summary statistics of the 18 screened substances are 0.98 (geometric mean) and 0.14 (r.m.s. logarithmic deviation), against 0.97 and 0.13 with the rule.
3.  *Consistency screen and provenance classes of the measured slopes* (prompted by a result). The screen of Section 3.3 was introduced after isobutane, newly admitted by change 1, disagreed by a factor of two. It does not use the closure, but it was not specified in advance; statistics are given with and without isobutane. The provenance classes were assigned from the source publications after the deviations were known, so the unclassified statistics are the primary ones.
4.  *Predictions* (not prompted by a result). The list of predictions is restricted to substances whose reference state lies within, or less than a factor of two above, the pressure limit of the equation of state; the first version listed 52 substances, 14 of them with estimated enthalpies of fusion and many with reference states far outside the range of the equation of state.
5.  *Smaller corrections* (found by auditing). The comparison range of the propylene curve (the first version stopped at 109.6 K because of a coding slip; it now runs to the end of the first segment of the correlation, which raises that rise error from 27 % to 40 %); the out-of-sample result, which the first version quoted as an error in melting temperature and which is now also quoted as an error in the rise; the attribution of several statements about prior work; and the reference list, which is now generated from registry records.

The first version reported a geometric-mean ratio of 0.98, an r.m.s. logarithmic deviation of 0.14 and 13 of 18 within ±15 %, and a median rise error of 7 % for 17 curves. All numbers in the present version are regenerated by the code from the audited inputs.

## 4. Results

### 4.1 The crystal is on the line

Figure 1 shows the construction for four dissimilar substances. The blue curve is the liquid’s isochore at the *measured* crystal density, taken from the equation of state; the dashed line is its tangent at the reference state, extended down in energy; the orange diamond is the crystal, placed using the calorimetric enthalpy of fusion and the measured volume change (measured in the sense of Section 3.3). The extrapolation is long: the crystal lies between 1 kJ/mol (methane) and 13 kJ/mol (carbon dioxide) below the reference liquid state. The figure and the slope test of Section 4.2 show the same comparison in two ways; they are not independent evidence.

![**Figure 1.** The virial–energy plane at the measured density of the crystal. Solid blue: stable liquid along that isochore (reference equation of state); dotted blue: its metastable continuation below the freezing temperature, shown for orientation and not used; blue circle: the reference liquid state on the configurational adiabat through the triple-point liquid; dashed grey: straight line through it with the liquid’s slope $`\gamma`$; orange diamond: the crystal at the triple point from calorimetry and the volume change obtained from the measured melting slope. The closure asserts that the diamond lies on the dashed line.](figures/fig1_wu_line.png)

**Figure 1.** The virial–energy plane at the measured density of the crystal. Solid blue: stable liquid along that isochore (reference equation of state); dotted blue: its metastable continuation below the freezing temperature, shown for orientation and not used; blue circle: the reference liquid state on the configurational adiabat through the triple-point liquid; dashed grey: straight line through it with the liquid’s slope $`\gamma`$; orange diamond: the crystal at the triple point from calorimetry and the volume change obtained from the measured melting slope. The closure asserts that the diamond lies on the dashed line.

### 4.2 Volume of fusion and initial slope

**Table 1.** Triple-point test, all 22 selected substances that have a melting-pressure correlation. $`\Delta S_{\mathrm{fus}}/R`$ from calorimetry; $`\gamma`$: density-scaling exponent of the liquid at the triple point; $`\Delta V/V_l`$: volume change on melting relative to the liquid volume (‘measured’ = Clausius–Clapeyron with the measured initial slope, not a direct density measurement). Slopes $`dP/dT`$ in MPa/K. *Closure* = Eq. (7); *adiabat* = liquid-only adiabat rule, Corollary 1; *$`R\ln2`$* = Eq. (12). *Class*: provenance of the measured slope (Section 3.3). $`p_{\mathrm{ref}}/p_{\max}`$: pressure of the reference liquid state relative to the upper pressure limit of the equation of state (values above 1 mean extrapolation).

| Substance | $`T_t`$ (K) | $`\Delta S_{\mathrm{fus}}/R`$ | $`\gamma`$ | $`\Delta V/V_l`$ measured (%) | $`\Delta V/V_l`$ closure (%) | slope measured | slope closure | closure / measured | adiabat / measured | $`R\ln2`$ / measured | class | $`p_{\mathrm{ref}}/p_{\max}`$ |
|----|----|----|----|----|----|----|----|----|----|----|----|----|
| Neon | 24.56 | 1.61 | 7.61 | 13.0 | 12.1 | 6.38 | 6.86 | 1.08 | 0.75 | 0.95 | A | 0.19 |
| Argon | 83.81 | 1.69 | 5.75 | 12.5 | 11.3 | 3.99 | 4.41 | 1.11 | 0.83 | 0.95 | A | 0.31 |
| Krypton | 115.77 | 1.70 | 6.12 | 12.4 | 12.8 | 3.32 | 3.24 | 0.97 | 0.79 | 0.92 | A | 2.64 |
| Nitrogen | 63.15 | 1.35 | 5.67 | 7.7 | 7.8 | 4.55 | 4.47 | 0.98 | 0.84 | 1.08 | A | 0.07 |
| Carbon monoxide | 68.16 | 1.47 | 4.75 | 8.4 | 8.9 | 4.43 | 4.18 | 0.94 | 0.88 | 1.00 | A | 1.91 |
| Oxygen | 54.36 | 0.97 | 4.69 | 3.8 | 4.0 | 8.71 | 8.19 | 0.94 | 0.95 | 1.47 | A | 1.46 |
| Fluorine (no solution) | 53.48 | 1.15 | 5.84 | 4.2 | — | 10.19 | — | — | 0.82 | 1.13 | A | — |
| Methane | 90.69 | 1.25 | 6.49 | 7.5 | 7.4 | 3.90 | 3.96 | 1.02 | 0.82 | 1.17 | A | 0.19 |
| Carbon dioxide | 216.59 | 5.01 | 3.11 | 23.7 | 21.4 | 4.70 | 5.20 | 1.11 | 0.54 | 0.43 | A | 1.51 |
| Cyclohexane | 279.47 | 1.15 | 7.02 | 4.7 | 4.6 | 1.94 | 1.94 | 1.00 | 0.90 | 1.57 | A | 0.87 |
| Ethylene | 103.99 | 3.87 | 5.09 | 10.6 | 10.3 | 7.12 | 7.27 | 1.02 | 0.73 | 0.45 | A | 1.51 |
| Ethane ‡ | 90.37 | 0.78 | 6.22 | 2.2 | 2.2 | 6.22 | 6.49 | 1.04 | 1.01 | 4.63 | A | 0.09 |
| Propane | 85.53 | 4.92 | 6.64 | 6.3 | 7.2 | 10.78 | 9.40 | 0.87 | 0.70 | 0.36 | B | 0.45 |
| Propylene | 87.95 | 4.11 | 4.98 | 6.1 | 6.7 | 10.29 | 9.24 | 0.90 | 0.83 | 0.40 | B | 0.36 |
| n-Butane | 134.90 | 4.15 | 6.18 | 7.3 | 8.8 | 5.98 | 4.95 | 0.83 | 0.74 | 0.46 | B | 43.91 |
| Isobutane † | 113.73 | 4.80 | 7.78 | 21.9 | 10.6 | 2.33 | 4.78 | 2.06 | 2.13 | 1.32 | B | 21.40 |
| Isopentane | 112.65 | 5.50 | 5.92 | 6.1 | 7.2 | 8.23 | 6.98 | 0.85 | 0.76 | 0.40 | B | 0.47 |
| n-Pentane | 143.47 | 7.04 | 6.80 | 8.2 | 11.9 | 7.60 | 5.21 | 0.69 | 0.54 | 0.32 | B | 1.20 |
| Methanol | 175.61 | 2.20 | 2.49 | 8.6 | 7.4 | 6.00 | 6.99 | 1.17 | 1.08 | 0.50 | U | 0.36 |
| Ethanol | 159.10 | 3.73 | 5.27 | 8.3 | 7.5 | 7.37 | 8.16 | 1.11 | 0.63 | 0.39 | A | 1.41 |
| Hydrogen (rejected: $`\gamma<0`$) | 13.96 | 1.03 | -8.23 | 10.8 | — | 3.04 | — | — | 0.06 | 0.96 | — | — |
| Water (rejected: $`\gamma<0`$) | 273.16 | 2.65 | -0.21 | 10.8 | — | 11.34 | — | — | -3.02 | — | — | — |

† The published correlation fails the consistency screen of Section 3.3 (its slope is below the liquid’s thermal pressure coefficient). ‡ Enthalpy of fusion of the crystal phase that coexists with the liquid (phase rule, Section 3.2); with the CRC value as tabulated the ratio is 1.29 (ethane).

Table 1 and Fig. 2 give the triple-point test. The test spans a factor of 5.6 in slope (1.9 to 10.8 MPa/K) and a factor of 11 in relative volume change (2.2 % for ethane to 24 % for carbon dioxide).

*All screened substances* ($`n=18`$). The closure’s predicted slope has a geometric-mean ratio to the measured slope of 0.97 (95 % interval 0.91–1.03), an r.m.s. logarithmic deviation of 0.13 (0.08–0.18) and a median absolute deviation of 9 %; 14 of 18 lie within ±15 %. The largest deviation is n-pentane (ratio 0.69). Expressed as volume change the median deviation is 8 %, and expressed as crystal density it is 0.8 % (largest 4.2 %, n-pentane); the density figure is small only because the volume change is itself a small fraction of the volume.

*Including isobutane* ($`n=19`$): geometric mean 1.01 (0.93–1.12), r.m.s. logarithmic deviation 0.21 (0.09–0.32), 14 of 19 within ±15 %. A single substance moves the r.m.s. from 0.13 to 0.21. For isobutane the closure predicts 4.8 MPa/K and a volume change of 11 %; the published correlation gives 2.3 MPa/K, which with the calorimetric entropy of fusion implies a volume change of 22 % and a liquid that expands along its own melting line. We consider the correlation the more likely source of the discrepancy, but the matter can only be settled by a measurement of the melting pressure or of the crystal density of isobutane near its triple point, and we count it as an open disagreement.

*Baselines.* The liquid-only adiabat rule is biased low (geometric mean 0.78, r.m.s. 0.30, 5 of 19 within ±15 %; $`n`$ is larger by one because the rule needs no solution of Eq. (7) and so includes fluorine). On the 18 substances where both exist the closure is closer for 15, and the difference in r.m.s. deviation is −0.18 (interval −0.25 to −0.11; Wilcoxon $`p=0.0002`$). The $`R\ln2`$ rule of Tallon \[10\], with the thermal pressure coefficient of the liquid,

``` math
\Delta S_{\mathrm{fus}}=R\ln 2+\beta_V\,\Delta V_{\mathrm{fus}},\tag{12}
```

works for the rare gases and fails for molecules whose melting releases orientational entropy (geometric mean 0.75, r.m.s. 0.73). As a null model that uses no liquid information at all, assuming the same relative volume change for every substance (the geometric mean of the others, 7.7 %) gives an r.m.s. logarithmic deviation of 0.53.

![**Figure 2.** Initial slope of the melting line at the triple point: prediction against measurement. Blue circles: closure, Eq. (7), using only the liquid equation of state and the enthalpy of fusion ($`n=19`$). Orange squares: liquid-only adiabat rule, Corollary 1. Green triangles: the $`R\ln 2`$ rule, Eq. (12). Hollow symbols: isobutane, whose measured slope fails the consistency screen of Section 3.3. The band is ±15 %.](figures/fig2_slopes.png)

**Figure 2.** Initial slope of the melting line at the triple point: prediction against measurement. Blue circles: closure, Eq. (7), using only the liquid equation of state and the enthalpy of fusion ($`n=19`$). Orange squares: liquid-only adiabat rule, Corollary 1. Green triangles: the $`R\ln 2`$ rule, Eq. (12). Hollow symbols: isobutane, whose measured slope fails the consistency screen of Section 3.3. The band is ±15 %.

*By provenance of the measured slope.* For the 12 substances of class A the geometric mean is 1.02 (0.99–1.06) and the r.m.s. logarithmic deviation 0.06 (0.04–0.08); all 12 are within ±15 %, the largest deviation being carbon dioxide (ratio 1.11). For the 5 screened substances of class B the geometric mean is 0.82 and the r.m.s. 0.22: every one of them is underestimated. For methanol (class U) the ratio is 1.17.

*Against independent slopes.* Repeating the comparison with the independent values of Table 4 (geometric mean per substance) in place of the CoolProp correlations gives, for the 10 class-A substances that have one, a geometric mean of 1.03 (1.00–1.06) and an r.m.s. logarithmic deviation of 0.06 (0.04–0.08), with 10 of 10 within ±15 %: the result for class A does not depend on which measured slope is used. For class B the independent information does not settle in which direction the extrapolated slopes err. Direct measurements on isopentane at 0.3–13 MPa \[54\] give 7.40 MPa/K, 10 % below the extrapolated value, and the closure is within 6 % of it (ratio 0.94). A re-digitisation of the original figure for propane gives 10.22 MPa/K \[55\] (ratio 0.92). For propylene, two re-analyses of the same data set give 14.3 and 15.7 MPa/K \[55, 56\], 40–50 % above the Simon constants shipped with CoolProp; against those the closure is low by almost 40 % (ratio 0.62).

*Against direct volume changes.* The closure gives a volume change of 2.52 cm³/mol for nitrogen, where dilatometry gives 2.525 (−0.4 %), and 8.00 cm³/mol for carbon dioxide, where the densities of the coexisting phases give 8.05 (−0.6 %). For oxygen it gives 0.99 cm³/mol against an X-ray value of 0.80 ± 0.03 (+23 %); the X-ray value is itself 14 % below the volume change that the melting curve implies, a discrepancy between two measurements that was noted in Ref. \[43\] and that we cannot resolve. The carbon dioxide case shows what the slope test can and cannot do: the predicted volume change agrees with the direct one, yet the predicted slope is 11 % above the measured slope, because the measured slope, the measured volume change and the handbook enthalpy of fusion are not mutually consistent (the first two imply 8.2 kJ/mol by Eq. (1), against 9.02 in the CRC table and 8.80 in a recent NIST evaluation \[40\]).

*By equation-of-state range.* For the 10 substances whose reference state lies inside the pressure range of the equation of state the r.m.s. deviation is 0.10; for the 8 screened substances with an extrapolated reference state it is 0.16. The difference is within the bootstrap intervals, and the two groups differ in other respects as well.

Three rows deserve comment.

*Ethane* has the smallest volume change of the set (2.2 %), because the crystal that melts is the plastic phase I. With the enthalpy of fusion of that phase the closure gives 6.49 MPa/K against the measured 6.22 (ratio 1.04); with the lumped CRC value it gives 8.03 (ratio 1.29). Ethane is also one of two substances for which the measured melting line is not steeper than the adiabat.

*n-Pentane* is the largest underestimate (ratio 0.69), and the other four screened C3–C5 hydrocarbons lean the same way. Two things can contribute, and the present data cannot separate them. Their measured initial slopes are extrapolations (class B). And part of the enthalpy of fusion of a flexible molecule is *intramolecular*: the liquid contains gauche conformers and the crystal does not. That energy does not couple to the virial, so feeding the whole $`\Delta H_{\mathrm{fus}}`$ into Eq. (7) overestimates the volume change. The sign of the error is the one this argument predicts, but propane and propylene, which have no conformers, are underestimated as well (0.87 and 0.90), and for n-pentane and isopentane the deviation persists at high pressure, where the measurements are direct (Section 4.3). We have not attempted a quantitative correction.

*Methanol and ethanol* are hydrogen-bonded, and isomorph theory gives no reason to expect success. The closure nonetheless lands within 17 % and 11 %. We regard this as an empirical observation on two substances, not as support for the theory in associated liquids.

The same data give the exponent comparison of Section 2.4. For 17 of the 19 applicable substances with a screened measured slope the melting-line exponent $`\Gamma`$ is smaller than the liquid’s $`\gamma`$ (argon 3.5 against 5.7, methane 4.1 against 6.5, carbon dioxide 0.9 against 3.1); the exceptions are ethane and methanol. The closure gives 2.8, 3.9 and 0.7 for the three examples.

### 4.3 Melting curves to 1 GPa

**Table 2.** Melting curves predicted without any melting-curve input, compared with the measured correlations up to the stated cap (lowest of: 1 GPa, the pressure limit of the equation of state, the end of the first segment of the melting correlation). *Rise error*: relative error of the predicted melting-point rise $`T_m(P_{\mathrm{cap}})-T_t`$. *Mean $`|\Delta T|/T`$*: mean absolute relative deviation of the predicted melting temperature over the range. 18 substances.

| Substance | $`f`$ | $`T_{\mathrm{cap}}/T_t`$ | $`P_{\mathrm{cap}}`$ (MPa) | rise error, closure (%) | rise error, adiabat rule (%) | mean $`\lvert\Delta T\rvert/T`$, closure (%) | class | measured curve |
|----|----|----|----|----|----|----|----|----|
| Neon | 3 | 4.45 | 993 | -1 | +42 | 0.36 | A | unpublished (Bell), as distributed with CoolProp \[34\] |
| Argon | 3 | 3.03 | 999 | -13 | +14 | 6.22 | A | \[57\] |
| Krypton | 3 | 1.46 | 200 | +4 | +24 | 0.65 | A | \[58\] |
| Nitrogen | 3 | 3.02 | 998 | +14 | +33 | 5.22 | A | \[59\] |
| Carbon monoxide | 3 | 1.29 | 100 | +12 | +18 | 1.29 | A | \[60\] |
| Oxygen | 3 | 1.16 | 80 | +3 | +16 | 0.30 | A | \[61\] |
| Methane | 3 | 2.81 | 996 | -1 | +25 | 0.78 | A | \[48\] |
| Carbon dioxide | 5 | 1.51 | 799 | -18 | +84 | 3.47 | A | \[62\] |
| Cyclohexane | 3 | 1.43 | 250 | -4 | +7 | 0.54 | A | \[63\] |
| Ethylene | 6 | 1.06 | 47 | -1 | +36 | 0.06 | A | \[64\] |
| Ethane | 3 | 2.05 | 900 | +10 | +16 | 1.60 | A | \[65\] |
| Propane | 6 | 1.97 | 999 | -8 | +21 | 1.51 | B | \[44\] |
| Propylene | 6 | 1.47 | 622 | +40 | +48 | 5.98 | B | \[44\] |
| Isobutane † | 6 | 1.10 | 35 | -37 | -41 | 2.23 | B | \[66\] |
| Isopentane | 6 | 1.88 | 999 | +18 | +27 | 5.30 | B | \[44\] |
| n-Pentane | 6 | 1.60 | 779 | +41 | +79 | 9.87 | B | \[44\] |
| Methanol | 3 | 1.40 | 798 | +5 | +17 | 0.38 | U | \[67\] |
| Ethanol | 6 | 1.20 | 279 | -4 | +31 | 0.47 | A | \[68\] |

![**Figure 3.** Melting curves of 18 substances. Black: measured (melting-pressure correlations, Table 2). Blue: predicted from the liquid equation of state and the triple-point enthalpy of fusion, with no melting-curve input. Orange dashed: the liquid-only adiabat rule. The number in each panel is the error of the predicted rise of the melting temperature at the top of the range. † measured correlation fails the consistency screen.](figures/fig3_melting_curves.png)

**Figure 3.** Melting curves of 18 substances. Black: measured (melting-pressure correlations, Table 2). Blue: predicted from the liquid equation of state and the triple-point enthalpy of fusion, with no melting-curve input. Orange dashed: the liquid-only adiabat rule. The number in each panel is the error of the predicted rise of the melting temperature at the top of the range. † measured correlation fails the consistency screen.

Figure 3 and Table 2 compare predicted and measured melting curves. Because all curves share the triple point, the measure of success is the error in the pressure-induced *rise* $`T_m(P)-T_t`$, not in $`T_m`$ itself. At the top of each measured range the closure’s median absolute error in the rise is 8 % (interval 4–14 %; mean 12 %; $`n=17`$, isobutane excluded); 8 substances are within 5 % and 13 within 15 %. With isobutane ($`n=18`$) the median is 9 %. The liquid-only adiabat rule has a median error of 25 % (17–36 %), overestimates the rise for 17 of 17 substances, and is further from the measurement than the closure for 17 of 17 (Wilcoxon $`p=0.00002`$). Expressed in temperature, the mean deviation of the predicted melting temperature over the whole range has a median of 1.3 % and a maximum of 9.9 %. For class A alone ($`n=12`$) the median rise error is 4 %.

The best cases are neon, followed to 4.5 times its triple-point temperature and 993 MPa with a rise error of −1 %, and methane (2.8 $`T_t`$, 996 MPa, −1 %). The worst are n-pentane (+41 %), propylene (+40 %) and isopentane (+18 %), then carbon dioxide (−18 %), nitrogen (+14 %) and argon (−13 %). The propylene correlation consists of two Simon segments, attributed to two solid forms \[44\], that do not join (620 and 716 MPa at 129 K); the comparison runs to the end of the first segment, and at half that range the rise error is +26 %. For isobutane the only measured points are the three behind its correlation \[47\], at 3 to 11 times the pressure limit of its equation of state; against them the rise errors are −12 %, +29 % and +42 %, while the entry in Table 2 compares with the extrapolated part of the correlation. Argon is the best-characterised substance in the set and the one for which the premise of Eq. (5) should hold best, so its error is a measure of the intrinsic accuracy of a *linear* virial–energy line; Fig. 1 shows the curvature of the isochore.

![**Figure 4.** Error of the predicted rise of the melting temperature at the top of each measured range (temperature and pressure of that point in parentheses), for the closure and for the liquid-only adiabat rule. † measured correlation fails the consistency screen.](figures/fig4_shift_errors.png)

**Figure 4.** Error of the predicted rise of the melting temperature at the top of each measured range (temperature and pressure of that point in parentheses), for the closure and for the liquid-only adiabat rule. † measured correlation fails the consistency screen.

### 4.4 Out-of-sample test: benzene and toluene

Neither benzene nor toluene has a melting correlation in the data set. Osugi *et al.* measured their freezing pressures with a free-piston gauge to better than one part in $`10^3`$ \[53\] (the toluene point at 0 °C in the preceding paper of the series \[69\]). Using only the equations of state and the CRC enthalpies of fusion (9.87 and 6.64 kJ/mol), the closure predicts:

|  | measured \[53\] | predicted | error in $`P`$ | error in $`T_m`$ at the measured $`P`$ | error in the rise $`T_m-T_t`$ | adiabat rule, error in the rise |
|----|----|----|----|----|----|----|
| Benzene, 25 °C | 69.3 MPa | 61.0 MPa | -12 % | +0.9 % (+2.6 K) | +13 % | +47 % |
| Toluene, 0 °C | 631.6 MPa | 595.6 MPa | -6 % | +1.9 % (+5.2 K) | +5 % | +14 % |
| Toluene, 25 °C | 843.3 MPa | 770.4 MPa | -9 % | +3.4 % (+10.2 K) | +9 % | +17 % |

For toluene these points lie 95 and 120 K above the triple point and beyond the 500 MPa limit of its equation of state. The predicted melting temperatures at the measured pressures are high by 0.9–3.4 %, which corresponds to an overestimate of the *rise* by 5–13 %; the adiabat rule overestimates it by 14–47 %. The predicted initial slopes are 3.02 MPa/K for benzene and 5.44 MPa/K for toluene; the Simon parameters quoted in Ref. \[53\] (those for benzene taken there from Babb \[2\]) correspond to 3.36 and 5.28 MPa/K.

![**Figure 5.** Out-of-sample test. Black diamonds: free-piston-gauge freezing pressures of Osugi *et al.* (1968) \[53\]. Grey: Simon fits to melting measurements quoted in that paper. Blue: closure prediction. Orange dashed: liquid-only adiabat rule.](figures/fig5_blind_aromatics.png)

**Figure 5.** Out-of-sample test. Black diamonds: free-piston-gauge freezing pressures of Osugi *et al.* (1968) \[53\]. Grey: Simon fits to melting measurements quoted in that paper. Blue: closure prediction. Orange dashed: liquid-only adiabat rule.

### 4.5 Where it does not apply, and where it fails

*Hydrogen.* The residual heat capacity and $`\gamma`$ of liquid hydrogen at its triple point are negative ($`\gamma=−8.2`$): the residual properties of the equation of state are dominated by quantum effects, not by a classical potential-energy landscape. The applicability test rejects it. Neon, which is mildly quantum, passes the test and is predicted within 8 %; the closure’s assumption that kinetic energies cancel between the phases is weakest for the lightest substances.

*Water.* $`\gamma=−0.2`$ at the triple point, reflecting the density anomaly; the test rejects it, and ice is in any case less dense than the liquid, which no single-line picture with positive $`\gamma`$ can produce.

*No solution.* For fluorine, and for octafluorocyclobutane and n-dodecane among the substances without melting data, the adiabat cannot be followed with the available equation of state or Eq. (7) has no root below $`1.8\rho_l`$ (for n-dodecane the extrapolated equation of state returns temperatures above $`10^5`$ K). We list these as “no prediction” and do not tune the numerics to recover them.

*Chain molecules.* The underestimate of the slope for the C4 and C5 alkanes at the triple point (ratios 0.83, 0.85, 0.69) and the overestimate of the rise for the two pentanes at high pressure are failures of the closure as it stands, whatever their cause.

### 4.6 Uncertainty budget

*Sensitivity.* The logarithmic sensitivity of the predicted slope to the enthalpy of fusion is small, $`\partial\ln s_{\mathrm{p}}/\partial\ln\Delta H_{\mathrm{fus}}`$ = 0.13 in the median (range −0.08 to 0.52), as Eq. (10) leads one to expect: to first order the slope is a property of the liquid alone. The sensitivity to the two liquid functions is of order one: −1.04 (−1.68 to −0.63) for $`\gamma_{\mathrm{ad}}`$ and 0.83 (0.45 to 1.08) for $`W_{\mathrm{ad}}-W_l`$.

*Assumed input uncertainties.* 2 % for $`\Delta H_{\mathrm{fus}}`$ (Section 3.2). For the liquid, the equations of state claim uncertainties of 1 % (methane), 2 % (cyclohexane) and 1–2 % (ethanol) for heat capacities and 0.03–0.2 % for densities \[50, 70, 71\]. We take 1.5 % for the isochoric heat capacity, 1 % for the thermal pressure coefficient and 1.5 % for $`W_{\mathrm{ad}}-W_l`$ when the reference state is inside the stated range of the equation of state, and twice these values when it is above $`p_{\max}`$. The exponent $`\gamma`$ contains the *residual* heat capacity, the difference between the heat capacity of the liquid and that of the ideal gas, so its relative uncertainty is that of $`c_v`$ multiplied by $`c_v/c_v^{\mathrm{res}}`$. At the reference states this factor lies between 1.9 and 8.9 (largest for cyclohexane), which makes the uncertainty of $`\gamma_{\mathrm{ad}}`$ 7 % in the median and 3–15 % over the set. These are judgements, not statistical estimates, and the factor of two for extrapolation is arbitrary. With them, the propagated standard uncertainty of the predicted slope is 6 % in the median (range 3–20 %).

*A direct test.* CoolProp contains two independently published equations of state for three substances of the test set: neon (the unpublished formulation of Thol *et al.* and that of Katti *et al.* \[72\]), n-pentane (the unpublished formulation of Thol *et al.* and that of Span and Wagner \[73\]) and methanol \[67, 74\]. Solving Eq. (7) with the second one changes the predicted slope by +7.5 % (neon), +0.4 % (n-pentane) and +8.2 % (methanol), while $`\gamma`$ at the triple point changes by +16 %, −8 % and −8 %. The propagated estimates for the three substances are 4 %, 17 % and 4 %: for neon and methanol the observed change is about twice the estimate, so the assumed liquid uncertainties are, if anything, too small for older or less constrained equations of state.

*Measured slopes.* The scatter of the independent determinations (Section 3.3) is taken as the standard uncertainty of the measured slopes: 2.6 % for class A and 27 % for class B. For methanol (class U) we take 6 %, the variation of the slope of its correlation within 0.4 K of the triple point; all slopes are evaluated at $`1.002\,T_t`$.

*What is left.* Figure 6 shows each ratio with its propagated uncertainties. Of the 19 substances, 12 agree within one combined standard uncertainty and 16 within two; for independent Gaussian errors one would expect 13 and 18. The sum of squared normalised deviations is 14.0 for the 12 class-A substances and 20.8 for the 18 screened ones, and a method-of-moments estimate of the additional scatter that must be attributed to the closure is about 2 % in both cases. With the uncertainties assumed here, then, most of the scatter of class A is of the size expected from the uncertainty of the liquid’s exponent $`\gamma_{\mathrm{ad}}`$ alone, and the comparison with class B is uninformative because the measured slopes are too uncertain. This does not make the closure exact. Argon, the best-characterised substance, is over-predicted by 11 %, which is 2.3 combined standard uncertainties, and deviations of the same sign and size appear for neon, carbon dioxide and ethanol: where the inputs are best known, a model error of about 10 % is visible. The test as a whole cannot resolve a model error much below 5 %.

![**Figure 6.** Ratio of predicted to measured initial slope for every substance of the slope test, with the provenance class of the measured slope in parentheses. Thick blue bars: propagated standard uncertainty of the prediction (enthalpy of fusion and the two liquid functions). Thin grey bars: combined with the standard uncertainty assigned to the measured slope. The band is ±15 %. † measured correlation fails the consistency screen (off the frame; the value is written out).](figures/fig6_budget.png)

**Figure 6.** Ratio of predicted to measured initial slope for every substance of the slope test, with the provenance class of the measured slope in parentheses. Thick blue bars: propagated standard uncertainty of the prediction (enthalpy of fusion and the two liquid functions). Thin grey bars: combined with the standard uncertainty assigned to the measured slope. The band is ±15 %. † measured correlation fails the consistency screen (off the frame; the value is written out).

### 4.7 Robustness

*Reference state.* The closure should not depend on which liquid state on the isochore anchors the line. Replacing the adiabat state by the liquid at the crystal’s density *and* temperature (a metastable compressed liquid) gives, for the same 18 substances, a geometric-mean ratio of 0.95 and an r.m.s. logarithmic deviation of 0.18. The isochoric lines are therefore straight to within the accuracy we claim and not better.

*Curvature.* Continuing the line quadratically, with the liquid’s own isochoric curvature at the reference state, does not help systematically (Appendix D): it moves 9 of 18 substances closer to the measurement and 9 further away, and it fails badly for oxygen and methanol, where the curvature derived from the equation of state is unreliable. We report it as a negative result.

*Crystal degrees of freedom.* See Section 2.5.

## 5. Discussion

**What the result says.** For small, rigid, weakly quantum molecules the pressure dependence of melting is, to a useful approximation, written in the liquid. The crystal enters through a single scalar, its energy relative to the liquid, and its density then follows from the liquid’s own virial–energy line. This is a stronger statement than “the melting line is parallel to an isomorph”, which is the first-order limit and is quantitatively poor for molecular substances (bias −22 % in slope, median error 25 % in the rise of $`T_m`$). The improvement comes from taking the density jump between the phases into account.

**Relation to classical rules.** Simon and Glatzel’s equation has two constants per substance; their product $`ac`$ has been identified with the internal pressure of the liquid and with $`\Delta H_{\mathrm{fus}}/\Delta V_{\mathrm{fus}}`$ \[11\]. In the present notation that rule reads $`\Delta H_{\mathrm{fus}}/\Delta V_{\mathrm{fus}}\approx T\beta_V`$, whereas the first-order closure gives $`T\beta_V+K_T/\gamma`$; the second term is not small, since the measured slopes of the screened substances are 1.6 to 3.4 times $`\beta_V`$. The construction is the liquid-state counterpart of Stacey and Irvine’s: where they apply the Grüneisen relation of the solid to the latent heat, with $`K`$ and $`\gamma_G`$ of the solid, Eq. (8) applies the virial–energy relation of the liquid, uses residual quantities so that the ideal-gas pressure is treated exactly, and keeps the full adiabat instead of the first terms in $`\Delta V/V`$. Equation (12) is Tallon’s relation with the thermal pressure coefficient evaluated in the liquid. Its constant $`R\ln2`$ describes the melting of spherical particles; the closure replaces it by a structure that accommodates rotational melting, which is why carbon dioxide and ethylene are handled where Eq. (12) fails by a factor of two.

**What it does not do.** It does not predict the melting temperature or the enthalpy of fusion. In this data set the residual entropy of the liquid at its triple point ranges from $`−3.2R`$ (neon) and about $`-3.55R`$ (argon, krypton, xenon) to $`−13R`$ (n-dodecane), and the reduced triple-point temperature $`T_t/T_c`$ from 0.21 to 0.71; we found no liquid-state quantity that takes a common value at the triple point. The closure takes $`T_m`$ and $`\Delta H_{\mathrm{fus}}`$ as given and predicts what pressure does next.

**A recipe for a new compound.** (1) Measure $`T_m`$ and $`\Delta H_{\mathrm{fus}}`$ by calorimetry, making sure the enthalpy belongs to the crystal that melts. (2) Obtain a liquid equation of state. (3) Check applicability: $`\gamma>0`$, $`c_v^{\mathrm{res}}>0`$; treat flexible chains and hydrogen-bonded liquids with caution. (4) Trace the configurational adiabat through the liquid at $`T_m`$ and solve Eq. (7) for the crystal density. This gives the volume change on melting and $`dT_m/dP`$. (5) Build Eq. (11) and solve for the melting curve. Table 3 (Appendix A) applies steps 1–4 to 15 substances for which the data set contains no melting correlation and whose reference state requires at most a modest extrapolation of the equation of state. On the evidence of Section 4.2 the predicted slopes should be expected to be right to about 9 % in the typical case and to be too low for chain molecules.

**Limitations.** (i) The test set is 19 substances and is dominated by small molecules, because that is where reference equations of state and melting data coexist; the confidence intervals are correspondingly wide. (ii) The measured side is a set of correlations of unequal quality, not primary data: for six hydrocarbons the triple-point slope is an extrapolation from above 100 MPa (for isobutane it is also inconsistent with the liquid’s own equation of state), for methanol its basis is not established, and for neon it was itself fixed by the Clausius–Clapeyron equation. Only three direct volume changes were found, and one of them disagrees with the melting curve. (iii) Equations of state are used beyond their stated pressure range for 9 of the 19 substances; the evidence that this is not the dominant error is indirect, and the two-equation test shows changes of up to 8 %. (iv) The uncertainties of the liquid functions are assumed, not derived from the covariance of the equations of state, which is not published. (v) Several analysis choices were made after seeing results (Section 3.8). (vi) The enthalpy of fusion must be phase-resolved; a value that includes a neighbouring solid–solid transition, as the handbook value for ethane does, silently corrupts the input. (vii) The claim that Eqs. (7), (10) and (11) and the test are new rests on an automated literature search that no specialist has checked (Section 1). (viii) The accuracy is useful where nothing else is available and is not competitive with a fit where melting data exist. (ix) The linear line is an approximation even for argon, and the obvious correction, the liquid’s own curvature, does not improve it.

## 6. Conclusion

For 18 substances from neon to ethanol, placing the crystal on the straight line that its own liquid draws in the virial–energy plane, at the energy fixed by the calorimetric heat of fusion, reproduces the initial slope of the melting line with a geometric-mean ratio of 0.97 and an r.m.s. logarithmic deviation of 0.13, and the rise of the melting temperature up to 1 GPa with a median error of 8 %, without adjustable parameters and without any measurement on the crystal. One further substance disagrees by a factor of two against a correlation that fails an independent consistency check. The idea of a Grüneisen relation for the latent heat and the first-order result are known; the closure equation, its second-order coefficient and the test on reference equations of state are, to our knowledge, new. Where the measured slope rests on melting data near the triple point (12 substances) all predictions are within ±15 %. The result holds best for rare gases, diatomics and small rigid molecules, holds unexpectedly for two alcohols, degrades for chain molecules, and does not apply to hydrogen and water.

## Data and code availability

Every number, table and figure in this paper is generated by code. `analysis/build_inputs.py` applies the selection and phase rules and writes the calorimetric inputs; `analysis/hsi.py` is the model; `analysis/run_all.py` treats all substances; `analysis/blind_aromatics.py` and `analysis/consistency.py` produce the out-of-sample and consistency tests; `analysis/summary_stats.py` computes every statistic quoted in the text; `analysis/make_tables.py`, `analysis/make_figures.py` and `paper/build.py` assemble the manuscript, in which no number is typed by hand. Inputs are in `data/`, outputs in `results/`, and the software environment is recorded in `requirements.txt`. `anc/verify.py` is an independent implementation that needs only the Python standard library: it evaluates the equations of state term by term from the coefficients in `data/eos_coefficients.json`, recomputes Tables 1 and 2 and the out-of-sample points, and re-derives every statistic and every number quoted in this text. The first version of the paper, its code and its results are kept in `archive/v1/`. The repository is public at <https://github.com/tommac/melting-on-the-liquids-line>; the state that corresponds to this version of the paper carries the tag `v2.0.0`. The code is released under the MIT License and the text, figures and tables under CC BY 4.0; data taken from other sources, and their terms, are listed in `NOTICE.md`. The extract of the NIST Chemistry WebBook that `analysis/build_inputs.py` reads is not redistributed; `analysis/nist_webbook_fetch.py` recreates it, and the audited input table derived from it, `data/fusion_inputs.csv`, is in the repository.

## Use of AI tools and author responsibility

The derivations, the analysis code, the audit of the data, the literature search and the text of this paper were produced with an AI system, Claude (Anthropic), run in Claude Code, working at the direction of the author. The author posed the question and directed the work, and takes responsibility for everything in the paper. The derivations, code, data audit and literature search were carried out by the AI system and were not independently re-derived or re-checked by the author. The bibliography was generated from Crossref records, and the statements about prior work on which Section 1 rests were checked by the same system against the text or the abstract of the cited papers, not by a specialist in the field.

## Funding and competing interests

This work received no external funding. The author is the founding editor of certXiv, the journal to which this paper is submitted; the submission is subject to the same automated reference check, code replay and AI review as any other.

## References

1. F. Simon and G. Glatzel, ‘Bemerkungen zur Schmelzdruckkurve’, *Z. Anorg. Allg. Chem.* **178**, 309 (1929); https://doi.org/10.1002/zaac.19291780123.

2. S. E. Babb, ‘Parameters in the Simon Equation Relating Pressure and Melting Temperature’, *Rev. Mod. Phys.* **35**, 400 (1963); https://doi.org/10.1103/revmodphys.35.400.

3. F. A. Lindemann, ‘Über die Berechnung molekularer Eigenfrequenzen’, *Phys. Z.* **11**, 609 (1910); no DOI.

4. J. J. Gilvarry, ‘The Lindemann and Grüneisen Laws’, *Phys. Rev.* **102**, 308 (1956); https://doi.org/10.1103/physrev.102.308.

5. F. D. Stacey and R. D. Irvine, ‘Theory of Melting: Thermodynamic Basis of Lindemann’s Law’, *Aust. J. Phys.* **30**, 631 (1977); https://doi.org/10.1071/ph770631.

6. D. J. Stevenson, ‘Applications of liquid state physics to the Earth’s core’, *Phys. Earth Planet. Inter.* **22**, 42 (1980); https://doi.org/10.1016/0031-9201(80)90099-0.

7. R. A. Oriani, ‘The Entropies of Melting of Metals’, *J. Chem. Phys.* **19**, 93 (1951); https://doi.org/10.1063/1.1747997.

8. S. M. Stishov, I. N. Makarenko, V. A. Ivanov and A. M. Nikolaenko, ‘On the entropy of melting’, *Phys. Lett. A* **45**, 18 (1973); https://doi.org/10.1016/0375-9601(73)90485-4.

9. S. M. Stishov, ‘The thermodynamics of melting of simple substances’, *Sov. Phys. Usp.* **17**, 625 (1975); https://doi.org/10.1070/pu1975v017n05abeh004361.

10. J. L. Tallon, ‘The entropy change on melting of simple substances’, *Phys. Lett. A* **76**, 139 (1980); https://doi.org/10.1016/0375-9601(80)90594-0.

11. I. M. Abdulagatov, J. W. Magee, N. G. Polikhronidi and R. G. Batyrova, ‘Chapter 16. Internal Pressure and Internal Energy of Saturated and Compressed Phases’, in *Enthalpy and Internal Energy*, 411 (Royal Society of Chemistry, 2017); https://doi.org/10.1039/9781788010214-00411.

12. M. I. Yagofarov, A. A. Sokolov and B. N. Solomonov, ‘The relationships between enthalpy and volume changes of aromatic compounds on melting at Tm and 298.15 K’, *J. Chem. Thermodyn.* **188**, 107152 (2024); https://doi.org/10.1016/j.jct.2023.107152.

13. B. T. Goodman, W. V. Wilding, J. L. Oscarson and R. L. Rowley, ‘A Note on the Relationship between Organic Solid Density and Liquid Density at the Triple Point’, *J. Chem. Eng. Data* **49**, 1512 (2004); https://doi.org/10.1021/je034220e.

14. K. Trachenko, ‘Theory of melting lines’, *Phys. Rev. E* **109**, 034122 (2024); https://doi.org/10.1103/physreve.109.034122.

15. N. P. Bailey, U. R. Pedersen, N. Gnan, T. B. Schrøder and J. C. Dyre, ‘Pressure-energy correlations in liquids. I. Results from computer simulations’, *J. Chem. Phys.* **129**, 184507 (2008); https://doi.org/10.1063/1.2982247.

16. N. P. Bailey, U. R. Pedersen, N. Gnan, T. B. Schrøder and J. C. Dyre, ‘Pressure-energy correlations in liquids. II. Analysis and consequences’, *J. Chem. Phys.* **129**, 184508 (2008); https://doi.org/10.1063/1.2982249.

17. T. B. Schrøder, N. P. Bailey, U. R. Pedersen, N. Gnan and J. C. Dyre, ‘Pressure-energy correlations in liquids. III. Statistical mechanics and thermodynamics of liquids with hidden scale invariance’, *J. Chem. Phys.* **131**, 234503 (2009); https://doi.org/10.1063/1.3265955.

18. N. Gnan, T. B. Schrøder, U. R. Pedersen, N. P. Bailey and J. C. Dyre, ‘Pressure-energy correlations in liquids. IV. “Isomorphs” in liquid phase diagrams’, *J. Chem. Phys.* **131**, 234504 (2009); https://doi.org/10.1063/1.3265957.

19. J. C. Dyre, ‘Hidden Scale Invariance in Condensed Matter’, *J. Phys. Chem. B* **118**, 10007 (2014); https://doi.org/10.1021/jp501852b.

20. T. B. Schrøder and J. C. Dyre, ‘Simplicity of condensed matter at its core: Generic definition of a Roskilde-simple system’, *J. Chem. Phys.* **141**, 204502 (2014); https://doi.org/10.1063/1.4901215.

21. U. Pedersen, K. Adrjanowicz, K. Niss and N. Bailey, ‘Variation along liquid isomorphs of the driving force for crystallization’, *SciPost Phys.* **2**, 022 (2017); https://doi.org/10.21468/scipostphys.2.3.022.

22. U. R. Pedersen, L. Costigliola, N. P. Bailey, T. B. Schrøder and J. C. Dyre, ‘Thermodynamics of freezing and melting’, *Nat. Commun.* **7**, 12386 (2016); https://doi.org/10.1038/ncomms12386.

23. A. N. Singh, J. C. Dyre and U. R. Pedersen, ‘Solid–liquid coexistence of neon, argon, krypton, and xenon studied by simulations’, *J. Chem. Phys.* **154**, 134501 (2021); https://doi.org/10.1063/5.0045398.

24. F. Hummel, G. Kresse, J. C. Dyre and U. R. Pedersen, ‘Hidden scale invariance of metals’, *Phys. Rev. B* **92**, 174116 (2015); https://doi.org/10.1103/physrevb.92.174116.

25. P. Mausbach, A. Köster, G. Rutkai, M. Thol and J. Vrabec, ‘Comparative study of the Grüneisen parameter for 28 pure fluids’, *J. Chem. Phys.* **144**, 244505 (2016); https://doi.org/10.1063/1.4954282.

26. I. H. Bell, R. Fingerhut, J. Vrabec and L. Costigliola, ‘Connecting entropy scaling and density scaling’, *J. Chem. Phys.* **157**, 074501 (2022); https://doi.org/10.1063/5.0097088.

27. D. Fragiadakis and C. M. Roland, ‘Connection between dynamics and thermodynamics of liquids on the melting line’, *Phys. Rev. E* **83**, 031504 (2011); https://doi.org/10.1103/physreve.83.031504.

28. E. Grüneisen, ‘Theorie des festen Zustandes einatomiger Elemente’, *Ann. Phys.* **344**, 257 (1912); https://doi.org/10.1002/andp.19123441202.

29. U. R. Pedersen, ‘Direct calculation of the solid-liquid Gibbs free energy difference in a single equilibrium simulation’, *J. Chem. Phys.* **139**, 104102 (2013); https://doi.org/10.1063/1.4818747.

30. J.-P. Poirier, *Introduction to the Physics of the Earth’s Interior* (Cambridge University Press, 2000); https://doi.org/10.1017/cbo9781139164467.

31. L. Costigliola, T. B. Schrøder and J. C. Dyre, ‘Freezing and melting line invariants of the Lennard-Jones system’, *Phys. Chem. Chem. Phys.* **18**, 14678 (2016); https://doi.org/10.1039/c5cp06363a.

32. P. Mausbach, A. Köster and J. Vrabec, ‘Liquid state isomorphism, Rosenfeld-Tarazona temperature scaling, and Riemannian thermodynamic geometry’, *Phys. Rev. E* **97**, 052149 (2018); https://doi.org/10.1103/physreve.97.052149.

33. J. Timmermans, ‘Plastic crystals: A historical review’, *J. Phys. Chem. Solids* **18**, 1 (1961); https://doi.org/10.1016/0022-3697(61)90076-2.

34. I. H. Bell, J. Wronski, S. Quoilin and V. Lemort, ‘Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and the Open-Source Thermophysical Property Library CoolProp’, *Ind. Eng. Chem. Res.* **53**, 2498 (2014); https://doi.org/10.1021/ie4033999.

35. W. M. Haynes, *CRC Handbook of Chemistry and Physics*, 95 ed. (CRC Press, Boca Raton, 2014); https://doi.org/10.1201/b17118.

36. C. Bell and Contributors, *chemicals: Chemical properties component of Chemical Engineering Design Library (ChEDL)*, version 1.5.2 (2026); https://github.com/CalebBell/chemicals.

37. P. J. Linstrom and W. G. Mallard, *NIST Chemistry WebBook, NIST Standard Reference Database 69*, National Institute of Standards and Technology (2026); phase change data retrieved 2 December 2026; https://doi.org/10.18434/T4D303.

38. T. Atake and H. Chihara, ‘CALORIMETRIC STUDY OF THE PHASE CHANGES IN SOLID ETHANE’, *Chem. Lett.* **5**, 683 (1976); https://doi.org/10.1246/cl.1976.683.

39. F. Pavese, ‘Some thermodynamic properties of ethane between its double solid-to-solid transition and its triple-point temperature’, *J. Chem. Thermodyn.* **10**, 369 (1978); https://doi.org/10.1016/0021-9614(78)90070-8.

40. E. Lemmon, *NIST 2025 Reference Equation of State for Fluid Carbon Dioxide*, NIST IR 8608 (National Institute of Standards and Technology, 2026); https://doi.org/10.6028/nist.ir.8608.

41. F. D. Rossini, D. D. Wagman, W. H. Evans, S. Levine and I. Jaffe, *Circular of the Bureau of Standards no. 500*, NBS Circular 500 (National Bureau of Standards, 1952); Selected Values of Chemical Thermodynamic Properties; https://doi.org/10.6028/nbs.circ.500.

42. S. I. Ivlev, A. J. Karttunen, M. Hoelzel, M. Conrad and F. Kraus, ‘The Crystal Structures of α‐ and β‐F2 Revisited’, *Chemistry – A European Journal* **25**, 3310 (2019); https://doi.org/10.1002/chem.201805298.

43. H. M. Roder, ‘The molar volume (density) of solid oxygen in equilibrium with vapor’, *J. Phys. Chem. Ref. Data* **7**, 949 (1978); https://doi.org/10.1063/1.555582.

44. L. E. Reeves, G. J. Scott and S. E. Babb, ‘Melting Curves of Pressure-Transmitting Fluids’, *J. Chem. Phys.* **40**, 3662 (1964); https://doi.org/10.1063/1.1725068.

45. R. D. Goodwin and W. M. Haynes, *Thermophysical properties of propane from 85 to 700 K at pressures to 70 MPa*, NBS Monograph 170 (National Bureau of Standards, 1982); https://doi.org/10.6028/nbs.mono.170.

46. W. M. Haynes and R. D. Goodwin, *Thermophysical properties of normal butane from 135 to 700 K at pressures to 70 MPa*, NBS Monograph 169 (National Bureau of Standards, 1982); https://doi.org/10.6028/nbs.mono.169.

47. R. D. Goodwin, *Isobutane*, NBSIR 79-1612 (National Bureau of Standards, 1979); https://doi.org/10.6028/nbs.ir.79-1612.

48. E. H. Abramson, ‘Melting curves of argon and methane’, *High Press. Res.* **31**, 549 (2011); https://doi.org/10.1080/08957959.2011.629617.

49. R. Prydz and R. D. Goodwin, ‘Experimental melting and vapor pressures of methane’, *J. Chem. Thermodyn.* **4**, 127 (1972); https://doi.org/10.1016/s0021-9614(72)80016-8.

50. U. Setzmann and W. Wagner, ‘A New Equation of State and Tables of Thermodynamic Properties for Methane Covering the Range from the Melting Line to 625 K at Pressures up to 1000 MPa’, *J. Phys. Chem. Ref. Data* **20**, 1061 (1991); https://doi.org/10.1063/1.555898.

51. E. R. Grilly and R. L. Mills, ‘Volume Change on Melting ofN2up to 3500 kg/cm2’, *Phys. Rev.* **105**, 1140 (1957); https://doi.org/10.1103/physrev.105.1140.

52. K. Clusius, U. Piesbergen and E. Varde, ‘Ergebnisse der Tieftemperaturforschung XXXI. Die Schmelzkurven von Kohlendioxyd und Distickstoffoxyd bis 250 Atm. und ihr Volumensprung am Schmelzpunkt’, *Helvetica Chimica Acta* **43**, 1290 (1960); https://doi.org/10.1002/hlca.19600430514.

53. J. Osugi, K. Shimizu, K. Yasunami, M. Moritoki and A. Onodera, ‘Liquid-solid transition at high pressure III: benzene, monochlorobenzene and toluene at 25 °C’, *Rev. Phys. Chem. Jpn.* **38**, 90 (1968); http://hdl.handle.net/2433/46921.

54. M. S. Sadaghiani, A. Siahvashi, B. W. E. Norris, S. Z. S. Al Ghafri, A. Arami-Niya and E. F. May, ‘Prediction of solid formation conditions in mixed refrigerants with iso-pentane and methane at high pressures and cryogenic temperatures’, *Energy* **250**, 123789 (2022); https://doi.org/10.1016/j.energy.2022.123789.

55. A. D. Fortes, C. M. Howard and S. F. Parker, ‘Structure and spectroscopy of propane and propene in the solid state from neutron powder diffraction and inelastic neutron scattering’, *IUCrJ* **13**, 689 (2026); https://doi.org/10.1107/s2052252526007797.

56. U. Overhoff, *Development of a new equation of state for the fluid region of propene for temperatures from the melting line to 575 K with pressures to 1000 MPa as well as software for the computation of thermodynamic properties of fluids*, Ruhr-Universität Bochum (2006); in German; title as catalogued.

57. Ch. Tegeler, R. Span and W. Wagner, ‘A New Equation of State for Argon Covering the Fluid Region for Temperatures From the Melting Line to 700 K at Pressures up to 1000 MPa’, *J. Phys. Chem. Ref. Data* **28**, 779 (1999); https://doi.org/10.1063/1.556037.

58. A. Michels and C. Prins, ‘The melting lines of argon, krypton and xenon up to 1500 atm; representation of the results by a law of corresponding states’, *Physica* **28**, 101 (1962); https://doi.org/10.1016/0031-8914(62)90096-4.

59. R. Span, E. W. Lemmon, R. T. Jacobsen, W. Wagner and A. Yokozeki, ‘A Reference Equation of State for the Thermodynamic Properties of Nitrogen for Temperatures from 63.151 to 1000 K and Pressures to 2200 MPa’, *J. Phys. Chem. Ref. Data* **29**, 1361 (2000); https://doi.org/10.1063/1.1349047.

60. S. F. Barreiros, J. C. G. Calado and M. Nunes da Ponte, ‘The melting curve of carbon monoxide’, *J. Chem. Thermodyn.* **14**, 1197 (1982); https://doi.org/10.1016/0021-9614(82)90044-1.

61. B. A. Younglove, ‘Thermophysical properties of fluids. I. Argon, ethylene, parahydrogen, nitrogen, nitrogen trifluoride, and oxygen’, *J. Phys. Chem. Ref. Data* **11, Suppl. 1**, 1 (1982); no DOI.

62. R. Span and W. Wagner, ‘A New Equation of State for Carbon Dioxide Covering the Fluid Region from the Triple-Point Temperature to 1100 K at Pressures up to 800 MPa’, *J. Phys. Chem. Ref. Data* **25**, 1509 (1996); https://doi.org/10.1063/1.555991.

63. S. G. Penoncello, R. T. Jacobsen and A. R. H. Goodwin, ‘A thermodynamic property formulation for cyclohexane’, *Int. J. Thermophys.* **16**, 519 (1995); https://doi.org/10.1007/bf01441918.

64. J. Smukala, R. Span and W. Wagner, ‘New Equation of State for Ethylene Covering the Fluid Region for Temperatures From the Melting Line to 450 K at Pressures up to 300 MPa’, *J. Phys. Chem. Ref. Data* **29**, 1053 (2000); https://doi.org/10.1063/1.1329318.

65. D. Bücker and W. Wagner, ‘A Reference Equation of State for the Thermodynamic Properties of Ethane for Temperatures from the Melting Line to 675 K and Pressures up to 900 MPa’, *J. Phys. Chem. Ref. Data* **35**, 205 (2006); https://doi.org/10.1063/1.1859286.

66. D. Bücker and W. Wagner, ‘Reference Equations of State for the Thermodynamic Properties of Fluid Phase n-Butane and Isobutane’, *J. Phys. Chem. Ref. Data* **35**, 929 (2006); https://doi.org/10.1063/1.1901687.

67. K. M. de Reuck and R. J. B. Craven, *Methanol: International Thermodynamic Tables of the Fluid State, Vol. 12* (Blackwell Scientific Publications, Oxford, 1993).

68. T. F. Sun, J. A. Schouten, N. J. Trappeniers and S. N. Biswas, ‘Accurate Measurement of the Melting Line of Methanol and Ethanol at Pressures up to 270 MPa’, *Ber. Bunsenges. Phys. Chem.* **92**, 652 (1988); https://doi.org/10.1002/bbpc.198800153.

69. J. Osugi, K. Shimizu, K. Yasunami and A. Onodera, ‘Liquid-solid transition at high pressure II: monochlorobenzene and toluene at 0 °C’, *Rev. Phys. Chem. Jpn.* **37**, 10 (1967); no DOI.

70. Y. Zhou, J. Liu, S. G. Penoncello and E. W. Lemmon, ‘An Equation of State for the Thermodynamic Properties of Cyclohexane’, *J. Phys. Chem. Ref. Data* **43**, 043105 (2014); https://doi.org/10.1063/1.4900538.

71. J. A. Schroeder, S. G. Penoncello and J. S. Schroeder, ‘A Fundamental Equation of State for Ethanol’, *J. Phys. Chem. Ref. Data* **43**, 043102 (2014); https://doi.org/10.1063/1.4895394.

72. R. Katti, R. T. Jacobsen, R. B. Stewart and M. Jahangiri, ‘Thermodynamic Properties of Neon for Temperatures from the Triple Point to 700 K at Pressures to 700 MPa’, in *Adv. Cryog. Eng.*, 1189 (Springer US, 1986); https://doi.org/10.1007/978-1-4613-2213-9_132.

73. R. Span and W. Wagner, ‘Equations of State for Technical Applications. II. Results for Nonpolar Fluids’, *Int. J. Thermophys.* **24**, 41 (2003); https://doi.org/10.1023/a:1022310214958.

74. L. Piazza and R. Span, ‘An equation of state for methanol including the association term of SAFT’, *Fluid Phase Equilib.* **349**, 12 (2013); https://doi.org/10.1016/j.fluid.2013.03.024.

75. E. W. Lemmon and R. Span, ‘Short Fundamental Equations of State for 20 Industrial Fluids’, *J. Chem. Eng. Data* **51**, 785 (2006); https://doi.org/10.1021/je050186n.

76. M. Thol, F. H. Dubberke, E. Baumhögger, R. Span and J. Vrabec, ‘Speed of Sound Measurements and a Fundamental Equation of State for Hydrogen Chloride’, *J. Chem. Eng. Data* **63**, 2533 (2018); https://doi.org/10.1021/acs.jced.7b01031.

77. M. Thol, G. Rutkai, A. Köster, M. Kortmann, R. Span and J. Vrabec, ‘Fundamental equation of state for ethylene oxide based on a hybrid dataset’, *Chemical Engineering Science* **121**, 87 (2015); https://doi.org/10.1016/j.ces.2014.07.051.

78. H. Gedanitz, M. J. Davila and E. W. Lemmon, ‘Speed of Sound Measurements and a Fundamental Equation of State for Cyclopentane’, *J. Chem. Eng. Data* **60**, 1331 (2015); https://doi.org/10.1021/je5010164.

79. V. Marx, A. Pruß and W. Wagner, *Neue Zustandsgleichungen für R 12, R 22, R 11 und R 113* (VDI-Verlag, Düsseldorf, 1992); Fortschritt-Berichte VDI, Reihe 19, Nr. 57; cited as given in the bibliography of CoolProp.

80. K. Gao, J. Wu, I. H. Bell, A. H. Harvey and E. W. Lemmon, ‘A Reference Equation of State with an Associating Term for the Thermodynamic Properties of Ammonia’, *J. Phys. Chem. Ref. Data* **52**, 013102 (2023); https://doi.org/10.1063/5.0128269.

81. R. Beckmüller, R. Span, E. W. Lemmon and M. Thol, ‘A Fundamental Equation of State for the Calculation of Thermodynamic Properties ofn-Octane’, *J. Phys. Chem. Ref. Data* **51**, 043103 (2022); https://doi.org/10.1063/5.0104661.

82. M. Thol, G. Rutkai, A. Köster, S. Miroshnichenko, W. Wagner, J. Vrabec and R. Span, ‘Equation of state for 1,2-dichloroethane based on a hybrid data set’, *Mol. Phys.* **115**, 1166 (2016); https://doi.org/10.1080/00268976.2016.1262557.

83. I. S. Aleksandrov, A. A. Gerasimov and B. A. Grigor’ev, ‘Using fundamental equations of state for calculating the thermodynamic properties of normal undecane’, *Thermal Engineering* **58**, 691 (2011); https://doi.org/10.1134/s0040601511080027.

84. M. Thol, E. W. Lemmon and R. Span, ‘Equation of state for benzene for temperatures from the melting line up to 725 K with pressures up to 500 MPa’, *High Temp. High Press.* **41**, 81 (2012); no DOI.

85. R. K. Crawford and W. B. Daniels, ‘Experimental Determination of the P—T Melting Curves of Kr, Ne, and He’, *J. Chem. Phys.* **55**, 5651 (1971); https://doi.org/10.1063/1.1675734.

86. W. H. Hardy, R. K. Crawford and W. B. Daniels, ‘Experimental Determination of the P–T Melting Curve of Argon’, *J. Chem. Phys.* **54**, 1005 (1971); https://doi.org/10.1063/1.1674931.

87. A. G. M. Ferreira and L. Q. Lobo, ‘The fusion curves of xenon, krypton, and argon’, *J. Chem. Thermodyn.* **40**, 618 (2008); https://doi.org/10.1016/j.jct.2007.11.007.

88. R. D. Goodwin, ‘Carbon Monoxide Thermophysical Properties from 68 to 1000 K at Pressures to 100 MPa’, *J. Phys. Chem. Ref. Data* **14**, 849 (1985); https://doi.org/10.1063/1.555742.

89. R. Schmidt and W. Wagner, ‘A new form of the equation of state for pure substances and its application to oxygen’, *Fluid Phase Equilib.* **19**, 175 (1985); https://doi.org/10.1016/0378-3812(85)87016-3.

90. R. B. Stewart, R. T. Jacobsen and W. Wagner, ‘Thermodynamic Properties of Oxygen from the Triple Point to 300 K with Pressures to 80 MPa’, *J. Phys. Chem. Ref. Data* **20**, 917 (1991); https://doi.org/10.1063/1.555897.

91. L. A. Weber, ‘P-V-T, thermodynamic and related properties of oxygen from the triple point to 300 K at pressures to 33 MN/m2’, *J. Res. Natl. Bur. Stand. A* **74A**, 93 (1970); https://doi.org/10.6028/jres.074a.011.

92. K. M. de Reuck, *Fluorine: International Thermodynamic Tables of the Fluid State, Vol. 11* (Blackwell Scientific Publications, Oxford, 1990).

93. R. Prydz and G. C. Straty, *The thermodynamic properties of compressed gaseous and liquid fluorine*, NBS Technical Note 392 (National Bureau of Standards, 1970); https://doi.org/10.6028/nbs.tn.392.

94. A. Siahvashi, S. Z. S. Al-Ghafri, J. H. Oakley, T. J. Hughes, B. F. Graham and E. F. May, ‘Visual Measurements of Solid–Liquid Equilibria and Induction Times for Cyclohexane + Octadecane Mixtures at Pressures to 5 MPa’, *J. Chem. Eng. Data* **62**, 2896 (2017); https://doi.org/10.1021/acs.jced.7b00171.

95. M. Jahangiri, R. T. Jacobsen, R. B. Stewart and R. D. McCarty, ‘Thermodynamic Properties of Ethylene from the Freezing Line to 450 K at Pressures to 260 MPa’, *J. Phys. Chem. Ref. Data* **15**, 593 (1986); https://doi.org/10.1063/1.555753.

96. G. C. Straty and R. Tsumura, ‘Phase transition and melting pressures of solid ethane’, *J. Chem. Phys.* **64**, 859 (1976); https://doi.org/10.1063/1.432236.

97. R. D. Goodwin, *Thermophysical properties of ethane, from 90 to 600 K at pressures to 700 bar*, NBS Technical Note 684 (National Bureau of Standards, 1976); https://doi.org/10.6028/nbs.tn.684.

98. E. W. Lemmon, M. O. McLinden and W. Wagner, ‘Thermodynamic Properties of Propane. III. A Reference Equation of State for Temperatures from the Melting Line to 650 K and Pressures up to 1000 MPa’, *J. Chem. Eng. Data* **54**, 3141 (2009); https://doi.org/10.1021/je900217v.

99. S. H. Gelles, ‘Solidification of n-Pentane at High Hydrostatic Pressure’, *J. Chem. Phys.* **48**, 526 (1968); https://doi.org/10.1063/1.1667972.

100. J. W. Leachman, R. T. Jacobsen, S. G. Penoncello and E. W. Lemmon, ‘Fundamental Equations of State for Parahydrogen, Normal Hydrogen, and Orthohydrogen’, *J. Phys. Chem. Ref. Data* **38**, 721 (2009); https://doi.org/10.1063/1.3160306.

101. F. Datchi, P. Loubeyre and R. LeToullec, ‘Extended and accurate determination of the melting curves of argon, helium, ice(H2O),and hydrogen(H2)’, *Phys. Rev. B* **61**, 6535 (2000); https://doi.org/10.1103/physrevb.61.6535.

102. W. Wagner and A. Pruß, ‘The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance for General and Scientific Use’, *J. Phys. Chem. Ref. Data* **31**, 387 (2002); https://doi.org/10.1063/1.1461829.

103. International Association for the Properties of Water and Steam, *Revised Release on the Pressure along the Melting and Sublimation Curves of Ordinary Water Substance, IAPWS R14-08(2011)* (2011); http://www.iapws.org/relguide/MeltSub.html.

104. K. Clusius, P. Flubacher, U. Piesbergen., K. Schleich and A. Sperandio, ‘Ergebnisse der Tieftemperaturforschung XXVII. Vergleich der Atom- und Schmelzwärmen sowie der Entropien der kondensierten Isotope 20Ne und 22Ne1’, *Zeitschrift für Naturforschung A* **15**, 1 (1960); https://doi.org/10.1515/zna-1960-0102.

105. P. Flubacher, A. J. Leadbetter and J. A. Morrison, ‘A Low Temperature Adiabatic Calorimeter for Condensed Substances. Thermodynamic Properties of Argon’, *Proceedings of the Physical Society* **78**, 1449 (1961); https://doi.org/10.1088/0370-1328/78/6/346.

106. R. H. Beaumont, H. Chihara and J. A. Morrison, ‘Thermodynamic Properties of Krypton. Vibrational and Other Properties of Solid Argon and Solid Krypton’, *Proceedings of the Physical Society* **78**, 1462 (1961); https://doi.org/10.1088/0370-1328/78/6/347.

107. K. Clusius, A. Sperandio and U. Piesbergen, ‘Ergebnisse der Tieftemperaturforschung XXIV. Vergleich der Mol-, Umwandlungs- und Schmelzwärmen sowie der Entropien der kondensierten Isotope 14N2 und 15N2’, *Zeitschrift für Naturforschung A* **14**, 793 (1959); https://doi.org/10.1515/zna-1959-0905.

108. H. M. Roder and L. A. Weber, *ASRDI Oxygen Technology Survey, Volume I: Thermophysical Properties* (National Aeronautics and Space Administration, Washington, D.C., 1972); NASA SP-3071; https://ntrs.nasa.gov/citations/19730005225.

## Appendix A. Predictions

**Table 3.** Predictions for substances without a melting-pressure correlation in the data set: volume change on melting and initial pressure coefficient of the melting temperature. Only substances whose reference liquid state lies inside the stated range of the equation of state (*tier 1*) or less than a factor of two above its pressure limit (*tier 2*) are listed; the 27 substances that would need a longer extrapolation are in `results/triple_point.csv` and are not offered as predictions. Benzene and toluene are tested at high pressure in Section 4.4.

| Substance | tier | $`T_t`$ (K) | $`\Delta H_{\mathrm{fus}}`$ (kJ/mol) | $`\Delta S_{\mathrm{fus}}/R`$ | predicted $`\Delta V/V_l`$ (%) | predicted $`dT_m/dP`$ (K/MPa) | $`p_{\mathrm{ref}}/p_{\max}`$ | equation of state |
|----|----|----|----|----|----|----|----|----|
| Isohexane | 1 | 119.60 | 6.27 | 6.31 | 7.2 | 0.146 | 0.50 | \[75\] |
| Hydrogen chloride | 1 | 159.07 | 2.00 | 1.51 | 8.0 | 0.184 | 0.44 | \[76\] |
| Ethylene oxide | 1 | 160.65 | 5.17 | 3.87 | 8.7 | 0.115 | 0.93 | \[77\] |
| Xenon | 1 | 161.40 | 2.27 | 1.69 | 12.7 | 0.400 | 0.78 | \[75\] |
| Acetone | 1 | 178.50 | 5.77 | 3.89 | 7.6 | 0.150 | 0.69 | \[75\] |
| Cyclopentane | 1 | 179.70 | 0.61 | 0.41 | 1.0 | 0.254 | 0.19 | \[78\] |
| R113 | 1 | 236.93 | 2.47 | 1.25 | 4.0 | 0.426 | 0.77 | \[79\] |
| Toluene | 2 | 178.00 | 6.64 | 4.49 | 7.3 | 0.184 | 1.10 | \[75\] |
| Ammonia | 2 | 195.50 | 5.66 | 3.48 | 14.6 | 0.117 | 1.08 | \[80\] |
| n-Octane | 2 | 216.37 | 20.73 | 11.52 | 17.7 | 0.277 | 1.80 | \[81\] |
| n-Nonane | 2 | 219.70 | 15.47 | 8.47 | 12.8 | 0.300 | 1.29 | \[75\] |
| 1,2-Dichloroethane | 2 | 237.52 | 8.84 | 4.48 | 11.0 | 0.219 | 1.34 | \[82\] |
| n-Undecane | 2 | 247.54 | 22.20 | 10.79 | 11.8 | 0.264 | 1.37 | \[83\] |
| Neopentane | 2 | 256.60 | 3.10 | 1.45 | 8.0 | 0.762 | 1.28 | \[75\] |
| Benzene | 2 | 278.67 | 9.87 | 4.26 | 13.4 | 0.331 | 1.85 | \[84\] |

## Appendix B. Derivation of Eq. (10)

Let $`\xi=\ln(\rho/\rho_l)`$ along the reference adiabat and expand

``` math
W_{\mathrm{ad}}(\xi)=-RT+k_1\xi+\tfrac12k_2\xi^2,\qquad \gamma_{\mathrm{ad}}(\xi)=\gamma+\gamma'\xi,
```

with $`P_t\approx0`$ so that $`W_s=W_l=-RT`$. Then

``` math
\frac{W_{\mathrm{ad}}(x)+RT}{\gamma_{\mathrm{ad}}(x)}=\frac{k_1}{\gamma}\,x+\Big[\frac{k_2}{2\gamma}-\frac{k_1\gamma'}{\gamma^2}\Big]x^2,\qquad \int_0^xW_{\mathrm{ad}}\,d\xi=-RTx+\tfrac12k_1x^2 .
```

Equation (8) gives

``` math
\Delta U_{\mathrm{fus}}=x\Big(\frac{k_1}{\gamma}+RT\Big)+x^2\Big[\frac{k_2}{2\gamma}-\frac{k_1\gamma'}{\gamma^2}-\frac{k_1}{2}\Big].
```

Differentiating $`W=P/\rho-RT`$ along the adiabat with Eq. (4) gives $`k_1=K_\sigma/\rho_l-\gamma RT`$ at zero pressure, where $`K_\sigma`$, the derivative $`dP/d\ln\rho`$ at constant $`s^{\mathrm{res}}`$, equals $`K_T+\gamma T\beta_V`$; hence $`k_1/\gamma+RT=K_\sigma/(\rho_l\gamma)`$. With $`\Delta V=(1-e^{-x})/\rho_l`$ and $`\Delta H_{\mathrm{fus}}\approx\Delta U_{\mathrm{fus}}`$ at zero pressure,

``` math
\frac{\Delta H_{\mathrm{fus}}}{T\,\Delta V}=\frac{K_\sigma}{\gamma T}\,\big[1+(B+\tfrac12)\,x\big].
```

Since $`K_\sigma/(\gamma T)=\beta_V+K_T/(\gamma T)`$ and, to leading order, $`x=\rho_l\,\Delta H_{\mathrm{fus}}\,\gamma/K_\sigma`$, the correction equals $`(B+\tfrac12)\,\rho_l\,\Delta S_{\mathrm{fus}}`$, which is Eq. (10).

## Appendix C. Sources and inputs

**Table 4.** Sources. Equation of state of the liquid and melting-pressure correlation of each test substance, as implemented in CoolProp 8.1.0; what the slope of the correlation at the triple point rests on, with the provenance class of Section 3.3 (A: supported by low-pressure melting data; B: extrapolated from above 100 MPa; U: not established); and independent determinations of the initial slope $`dP/dT`$ in MPa/K (the value used in this work is in Table 1). $`p_{\max}`$ is the pressure limit stored in CoolProp.

| Substance | equation of state | $`p_{\max}`$ (MPa) | melting-pressure correlation | form | what the slope at the triple point rests on | class | independent slopes (MPa/K) |
|----|----|----|----|----|----|----|----|
| Neon | unpublished (Thol *et al.*), as distributed with CoolProp \[34\] | 1000 | unpublished (Bell), as distributed with CoolProp \[34\] | two-term polynomial in $`T/T_t-1`$ (unpublished, CoolProp) | leading term fixed by the Clausius–Clapeyron equation from a heat of fusion of 335 J/mol and a solid density of 1.444 g/cm³; independent Simon fits to melting pressures agree within 6 % \[2, 85\] | A | 6.49 \[85\]; 6.74 \[2\] |
| Argon | \[57\] | 1000 | \[57\] | two-term polynomial in $`T/T_t`$ | melting pressures of Hardy et al., 98–273 K (58–1141 MPa), and the triple point; low-pressure sets agree within 2 % \[57, 86\] | A | 3.97 \[85\]; 4.02 \[2\] |
| Krypton | \[75\] | 200 | \[58\] | Simon | 15 melting pressures, 116–157 K (0.6–152 MPa) \[85, 87\] | A | 3.30 \[85\]; 3.44 \[87\] |
| Nitrogen | \[59\] | 2200 | \[59\] | one term in $`T/T_t`$ | melting pressures from 63 K upward (Grilly and Mills; Mills; Cheng et al.), consistent within 0.3 % \[51, 59\] | A | 4.56 \[51\] |
| Carbon monoxide | \[75\] | 100 | \[60\] | Simon | dedicated melting-curve study; an independent Simon fit to 16 points at 1–25 MPa agrees within 0.4 % \[88\] | A | 4.44 \[88\] |
| Oxygen | \[89, 90\] | 80 | \[61\] | Simon | 21 melting pressures at 1.2–16 MPa (54.5–56.2 K) and data at 36–350 MPa \[43, 91\] | A | — |
| Fluorine | \[92\] | 20 | \[92\] | one term in $`T/T_t`$ | 14 melting pressures at 1.3–13.7 MPa (53.6–54.8 K) \[93\] | A | 10.21 \[93\] |
| Methane | \[50\] | 1000 | \[48\] | Simon | fit to diamond-anvil data at 290–700 K; two independent equations based on data at 91–96 K give the same slope within 0.5 % \[49, 50\] | A | 3.90 \[49\]; 3.91 \[50\] |
| Carbon dioxide | \[62\] | 800 | \[62\] | two-term polynomial in $`T/T_t-1`$ | melting pressures at 0.5–24 MPa (217–222 K) and 0.9–284 MPa (217–266 K); stated uncertainty 1.5 % below 225 K \[52, 62\] | A | 4.65 \[52\] |
| Cyclohexane | \[70\] | 250 | \[63\] | Simon | basis of the correlation not established; two independent low-pressure determinations (to 100 MPa and at 1.3–5.3 MPa) are 5–7 % lower \[2, 94\] | A | 1.85 \[2\]; 1.81 \[94\] |
| Ethylene | \[64\] | 300 | \[64\] | one term in $`T/T_t`$, two segments | melting pressures at 1.6–36.6 MPa (104–109 K) and at 0–9.6 MPa \[95\] | A | 7.11 \[95\]; 7.00 \[2\] |
| Ethane | \[65\] | 900 | \[65\] | two-term polynomial in $`T/T_t`$ | 14 melting pressures from near the triple point to 95.5 K (32 MPa) \[96, 97\] | A | 6.17 \[97\]; 6.14 \[2\] |
| Propane | \[98\] | 1000 | \[44\] | Simon | Simon constants of Reeves et al. from measurements at about 200–1000 MPa; temperature uncertainty at least 1 K \[44, 45\] | B | 10.22 \[55\] |
| Propylene | unpublished (Lemmon *et al.*), as distributed with CoolProp \[34\] | 1000 | \[44\] | Simon, two disjoint segments | Simon constants of Reeves et al. (measured to 1000 MPa; two solid forms); re-analyses of the same points give 14–16 MPa/K \[44, 55, 56\] | B | 14.27 \[56\]; 15.70 \[55\] |
| n-Butane | \[66\] | 12 | \[66\] | one term in $`T/T_t`$ (Simon form) | Simon constants of Reeves et al. from measurements at about 200–1000 MPa \[44, 46\] | B | — |
| Isobutane | \[66\] | 35 | \[66\] | one term in $`T/T_t`$, exponent 6.12 | graphical two-constant estimate through three points at 114, 305 and 372 MPa communicated privately; Reeves et al. report a second solid form \[44, 47\] | B † | — |
| Isopentane | \[75\] | 1000 | \[44\] | Simon | Simon constants of Reeves et al. (measured to 1000 MPa); direct measurements at 0.3–13 MPa give a slope 10 % lower \[44, 54\] | B | 7.40 \[54\] |
| n-Pentane | unpublished (Thol *et al.*), as distributed with CoolProp \[34\] | 780 | \[44\] | Simon | Simon constants of Reeves et al.; lowest measured point near 400 MPa \[44, 99\] | B | — |
| Methanol | \[67\] | 800 | \[67\] | three-term polynomial in $`T/T_t-1`$ | basis not established by us; the slope of this form changes by 6 % within 0.4 K of the triple point | U | — |
| Ethanol | \[71\] | 280 | \[68\] | Simon | ultrasonic melting measurements up to 200 MPa (0.1 K, 0.8 MPa) \[68\] | A | — |
| Hydrogen | \[100\] | 2000 | \[101\] | Simon | not examined (substance outside the domain of the theory) | — | — |
| Water | \[102\] | 1000 | \[103\] | polynomial segments | not examined (substance outside the domain of the theory) | — | — |

**Table 5.** Calorimetric input of the test substances and of the two aromatics of Section 4.4: CRC value, the value used, and independent determinations of the same quantity. For organic compounds these are the entries of the NIST Chemistry WebBook \[37\] (number and range); the WebBook has no condensed-phase tables for the elements and small inorganic molecules, for which one independent value from the literature is given. The last columns give the nearest solid–solid transition below the triple point and the outcome of the phase rule of Section 3.2; “none” means that the solid is known to have no such transition at low pressure, a dash that the source consulted lists none.

| Substance | CRC $`\Delta H_{\mathrm{fus}}`$ (kJ/mol) | used (kJ/mol) | independent determinations (kJ/mol) | nearest solid–solid transition below $`T_t`$ | outcome of the phase rule |
|----|----|----|----|----|----|
| Neon | 0.328 | 0.328 | 0.332 \[104\] | none | CRC value kept |
| Argon | 1.180 | 1.180 | 1.190 \[105\] | none | CRC value kept |
| Krypton | 1.640 | 1.640 | 1.640 \[106\] | none | CRC value kept |
| Nitrogen | 0.710 | 0.710 | 0.721 \[107\] | 35.6 K \[41\] | CRC value kept |
| Carbon monoxide | 0.833 | 0.833 | 0.837 \[41\] | 61.5 K \[41\] | CRC value kept |
| Oxygen | 0.440 | 0.440 | 0.445 \[108\] | 43.8 K \[43\] | CRC value kept |
| Fluorine | 0.510 | 0.510 | — | 45.6 K \[42\] | CRC value kept |
| Methane | 0.940 | 0.940 | WebBook, 1 entry: 0.939 | 20.53 K (0.09 kJ/mol), WebBook | CRC value kept |
| Carbon dioxide | 9.020 | 9.020 | 8.802 \[40\] | none | CRC value kept |
| Cyclohexane | 2.680 | 2.680 | WebBook, 5 entries: 2.423–2.728 | 186.09 K (6.69 kJ/mol), WebBook | CRC value kept |
| Ethylene | 3.350 | 3.350 | WebBook, 3 entries: 3.350–3.351 | — | CRC value kept |
| Ethane | 2.720 | 0.583 | WebBook, 2 entries: 0.580–0.583 | 89.81 K (2.28 kJ/mol), WebBook | CRC value 2.720 kJ/mol includes the transition at 89.81 K (2.282 kJ/mol); phase-resolved value used |
| Propane | 3.500 | 3.500 | WebBook, 3 entries: 3.510–3.524 | — | CRC value kept |
| Propylene | 3.003 | 3.003 | WebBook, 4 entries: 2.930–3.003 | — | CRC value kept |
| n-Butane | 4.660 | 4.660 | WebBook, 3 entries: 4.372–4.661 | 107.55 K (2.07 kJ/mol), WebBook | CRC value kept |
| Isobutane | 4.540 | 4.540 | WebBook, 4 entries: 4.490–4.560 | — | CRC value kept |
| Isopentane | 5.150 | 5.150 | WebBook, 4 entries: 5.113–5.155 | — | CRC value kept |
| n-Pentane | 8.400 | 8.400 | WebBook, 4 entries: 8.376–8.415 | — | CRC value kept |
| Methanol | 3.215 | 3.215 | WebBook, 5 entries: 3.159–3.215 | 157.34 K (0.64 kJ/mol), WebBook | CRC value kept |
| Ethanol | 4.931 | 4.931 | WebBook, 7 entries: 4.626–5.021 | 111.40 K (3.14 kJ/mol), WebBook | CRC value kept |
| Hydrogen | 0.120 | 0.120 | 0.117 \[41\] | — | CRC value kept |
| Water | 6.010 | 6.010 | 6.010 \[41\] | — | CRC value kept |
| Benzene | 9.870 | 9.870 | WebBook, 9 entries: 8.950–10.000 | — | CRC value kept |
| Toluene | 6.640 | 6.640 | WebBook, 4 entries: 6.548–6.636 | — | CRC value kept |

## Appendix D. Quadratic continuation of the line

The isochores of real liquids are curved in the $`(U,W)`$ plane. A natural refinement of Eq. (6′) continues the line with the liquid’s own curvature at the reference state,

``` math
W=W_{\mathrm{ad}}+\gamma_{\mathrm{ad}}\,(U-U_{\mathrm{ad}})+\tfrac12\kappa\,(U-U_{\mathrm{ad}})^2,\qquad \kappa=\Big(\frac{\partial\gamma}{\partial U}\Big)_{\!\rho},
```

with $`\kappa`$ obtained from the equation of state by a central difference in temperature. The rule was fixed before the comparison and is applied to every substance of the slope test (Table 6). It improves argon, neon, carbon dioxide and ethanol, worsens methane and propane, and fails for oxygen and methanol; over the 18 screened substances the r.m.s. logarithmic deviation is 0.61, against 0.13 for the linear closure. Second temperature derivatives of $`\gamma`$ are third derivatives of the Helmholtz energy and are not controlled by the data to which these equations of state were fitted.

**Table 6.** Exploratory variant, reported for every substance of the slope test: the line is continued quadratically with the liquid’s own isochoric curvature $`(\partial\gamma/\partial U)_\rho`$ at the reference state. Ratios of predicted to measured initial slope.

| Substance       | linear closure (Eq. 7) | quadratic variant | change  |
|-----------------|------------------------|-------------------|---------|
| Neon            | 1.08                   | 0.98              | closer  |
| Argon           | 1.11                   | 1.05              | closer  |
| Krypton         | 0.97                   | 0.98              | closer  |
| Nitrogen        | 0.98                   | 0.99              | closer  |
| Carbon monoxide | 0.94                   | 1.01              | closer  |
| Oxygen          | 0.94                   | 12.52             | further |
| Methane         | 1.02                   | 0.93              | further |
| Carbon dioxide  | 1.11                   | 0.98              | closer  |
| Cyclohexane     | 1.00                   | 0.98              | further |
| Ethylene        | 1.02                   | 1.08              | further |
| Ethane          | 1.04                   | 1.07              | further |
| Propane         | 0.87                   | 0.78              | further |
| Propylene       | 0.90                   | 0.95              | closer  |
| n-Butane        | 0.83                   | 0.79              | further |
| Isobutane       | 2.06                   | 2.43              | further |
| Isopentane      | 0.85                   | 0.90              | closer  |
| n-Pentane       | 0.69                   | 0.65              | further |
| Methanol        | 1.17                   | 0.77              | further |
| Ethanol         | 1.11                   | 0.98              | closer  |
