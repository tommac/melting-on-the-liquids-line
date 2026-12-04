# Melting on the Liquid’s Line

**A parameter-free link between the heat, the volume and the pressure dependence of melting, tested on reference equations of state**

Tom Maciejewski, Independent Researcher

Version 3, 4 December 2026

Preprint, not peer reviewed

## Abstract

The slope of a melting line follows from the Clausius–Clapeyron equation only if the volume change on melting is known, which requires the density of the crystal at its melting point. We test a closure that predicts this density for liquids with strong virial–potential-energy correlations: *the crystal is placed on the liquid’s isochoric virial–energy line*. Its inputs are one known coexistence point (here the triple point), the enthalpy of fusion of the crystal phase that coexists with the liquid there, and the liquid’s equation of state; nothing is adjusted. It gives the crystal density, hence the volume change and the initial slope of the melting line, and, through a crystal free energy built from the same liquid functions, the melting curve. To first order it reduces to the known rule that the melting line is parallel to the liquid’s configurational adiabat. Of 22 pure fluids with a reference equation of state reaching the triple point, a measured enthalpy of fusion and a melting-pressure correlation, hydrogen and water fail an applicability test and fluorine has no solution. For the other 19, with the measured slopes taken from the correlation of the coexisting crystal phase, the ratio of predicted to measured slope has a geometric mean of 1.02 (95 % bootstrap interval 0.93–1.13) and a root-mean-square logarithmic deviation of 0.21 (0.09–0.33); 14 are within ±15 %. The largest deviation, a factor of 2.1 for isobutane, is against a correlation that fails a thermodynamic consistency screen (without it, 0.13). Where the measured slope rests on data near the triple point ($`n=12`$) the deviation is 0.06; the five other C3–C5 hydrocarbons, whose slopes are extrapolated from above 100 MPa, are all predicted low. Crystal volumes measured without a melting curve, available for 12 of the substances, differ from the predicted ones by a median of 1.1 % at the state of the measurement. For argon and carbon dioxide, the measured crystal volumes agree with the measured slopes and show the predicted crystal to be 1.5 and 2–3 % too large, which accounts for the overestimate of their slopes by 10.8 and 11.3 %; for isobutane, where the closure and the correlation imply crystal volumes 15 % apart, we found none. Melting curves of 18 substances, compared up to endpoint pressures of 35–999 MPa (median 789 MPa), reproduce the rise of the melting temperature with a median error of 9 % (4–16 %), against 26 % for the adiabat rule; the adiabat’s own shape scaled to the predicted initial slope does nearly as well (11 %), so the gain lies mainly in the slope. For benzene and toluene, out of sample, the predicted rise is 5–13 % too large at up to 843 MPa. The propagated uncertainty of a predicted slope is 6 % in the median, conditional on the assumed input uncertainties, and 2–8 % for unknown correlations between them. The closure does not predict melting temperatures or enthalpies of fusion. We state what is known and what is new to our knowledge, which analysis choices were made after seeing results, and what an independent replay of the code recomputes.

## In plain language

Squeeze a liquid and its freezing point shifts. How far it shifts depends on how much the material shrinks when it freezes, and that shrinkage is awkward to measure because it requires the density of the solid right at its melting point. This paper tests the idea that the liquid already carries the answer. A liquid’s pressure and its internal energy rise and fall together along a nearly straight line, and the solid is assumed to sit on the continuation of that line. Measure how much heat it takes to melt the solid, slide down the liquid’s line by that amount of energy, and you can read off the solid’s density; from there the shift of the melting point with pressure follows. For 19 substances, from neon to ethanol, this gets the initial shift right to about 10 % in the typical case, with nothing adjusted to fit; for one of them, isobutane, it is off by a factor of two, and it is not yet known whether the prediction or the measurement is wrong. It follows measured melting curves up to as much as ten thousand atmospheres with a typical error of 9 % in the rise of the melting point, but most of that success comes from getting the initial shift right, not from the predicted bending of the curve. It is worse for chain-like molecules, it does not apply to water or to liquid hydrogen, and it does not tell you the melting point itself.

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

For a real substance the line can be read off the liquid’s equation of state. Take the configurational adiabat through the liquid at a known coexistence point, here the triple point $`(T_t,p_t)`$, where the liquid’s density and energy follow from the equation of state; this adiabat is the *anchor* of everything that follows. Call its temperature, energy, virial and exponent at density $`\rho`$ $`T_{\mathrm{ad}}(\rho)`$, $`U_{\mathrm{ad}}(\rho)`$, $`W_{\mathrm{ad}}(\rho)`$ and $`\gamma_{\mathrm{ad}}(\rho)`$. By Eq. (4), $`T_{\mathrm{ad}}\propto h`$, and one may choose $`g\equiv U_{\mathrm{ad}}`$ (the decomposition (5) is invariant under $`g\to g+a\,h`$, $`\tilde\Phi\to\tilde\Phi-aN`$, so this is a choice of gauge, not an assumption). The line at density $`\rho`$ is then

``` math
W=W_{\mathrm{ad}}(\rho)+\gamma_{\mathrm{ad}}(\rho)\,[\,U-U_{\mathrm{ad}}(\rho)\,].\tag{6'}
```

For a real liquid the isochore is not exactly straight, so Eq. (6′) is a tangent construction: the line through the reference state on the adiabat with the slope the liquid has there. Because the melting line is steeper than the adiabat for almost all substances (Section 2.4), the reference states lie in the stable liquid, above the melting temperature at their density; no liquid state extrapolated downward in temperature is needed. (For ethane and methanol the two lines are nearly parallel at the triple point, Section 4.2, and the reference state is marginally inside the solid region.) The reference state is, however, at a higher pressure than the triple point, and for part of the test set it lies above the stated pressure limit of the equation of state (Table 1).

### 2.3 The calorimetric closure

At a point $`(T,P)`$ on the melting line let the liquid have density $`\rho_l`$ and the crystal $`\rho_s`$, with $`\Delta V=1/\rho_l-1/\rho_s`$. Calorimetry fixes where the crystal sits in the $`(U,W)`$ plane. If the kinetic and intramolecular energies are the same in the two phases at the same temperature (classical, rigid molecules),

``` math
U_s=U_l-\Delta H_{\mathrm{fus}}+P\,\Delta V,\qquad W_s=\frac{P}{\rho_s}-RT .
```

**Proposition 2 (closure).** Let the line (6′) be constructed on the configurational adiabat through the liquid at a known coexistence point $`(T,P)`$, here the triple point. If the crystal that coexists with the liquid at that point lies on the line at its own density, then its density $`\rho_s`$ is a root of

``` math
\boxed{\;U_l-\Delta H_{\mathrm{fus}}+P\,\Delta V\;=\;U_{\mathrm{ad}}(\rho_s)+\frac{P/\rho_s-RT-W_{\mathrm{ad}}(\rho_s)}{\gamma_{\mathrm{ad}}(\rho_s)}\;}\tag{7}
```

where $`U_l`$ and $`\rho_l`$ are the energy and density of the liquid at $`(T,P)`$ and $`\Delta H_{\mathrm{fus}}`$ is the enthalpy of fusion of that crystal phase. Every term on the right is a property of the liquid; the only crystal information on the left is the enthalpy of fusion. The anchor is fixed once: $`U_{\mathrm{ad}}`$, $`W_{\mathrm{ad}}`$ and $`\gamma_{\mathrm{ad}}`$ belong to the adiabat through the triple-point liquid, and Eq. (7) is solved only at the triple point. Away from it the melting curve follows from the crystal free energy of Section 2.5, built on the same adiabat, not from re-anchoring the line at each temperature. Eq. (7) can have more than one root; which one is selected, and why, is stated in Section 3.6. Using Eq. (4) to write $`U_{\mathrm{ad}}(\rho_s)=U_l+\int_{\rho_l}^{\rho_s}W_{\mathrm{ad}}\,d\ln\rho`$, the closure takes the equivalent form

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

**Proposition 3.** Let $`\rho_s`$ be the selected root of Eq. (7), and fix $`c_1`$ and $`c_0`$ there. Then, for every $`f`$, the crystal of Eq. (11) has the pressure $`p_t`$ at density $`\rho_s`$ and temperature $`T_t`$ and coexists there with the liquid: the crystal density at the triple point is the selected root and does not depend on $`f`$.

*Proof.* From Eq. (11), $`U_s=g+c_1h+\tfrac f2RT`$ and

``` math
W_s=\rho\,\frac{\partial a_s^{\mathrm{res}}}{\partial\rho}=W_{\mathrm{ad}}+\gamma\,\big[c_1h+\tfrac f2RT\big]=W_{\mathrm{ad}}+\gamma\,(U_s-g),
```

which is Eq. (6′); the terms in $`f`$ cancel identically. With $`c_1`$ fixed by $`U_s(\rho_s,T_t)=U_l-\Delta H_{\mathrm{fus}}+p_t\Delta V`$, Eq. (7) states that $`W_s(\rho_s,T_t)=p_t/\rho_s-RT_t`$, i.e. that the crystal’s pressure at $`\rho_s`$ is $`p_t`$; $`c_0`$ makes the chemical potentials equal. $`\square`$

What does depend on $`f`$ is the stability of that crystal. Its isothermal bulk modulus $`K_T^s=(\partial p/\partial\ln\rho)_T`$ contains the derivative of $`\gamma_{\mathrm{ad}}`$ multiplied by $`\tfrac f2RT`$, and Eq. (7) alone does not guarantee that it is positive. We therefore report it at every root and along every predicted curve (Section 3.6, Table 9).

The melting line is then the locus where liquid (from the equation of state) and crystal (from Eq. (11)) have equal pressure and chemical potential. We set $`f=3`$ for atoms and for rotator-phase (“plastic”) crystals, identified by $`\Delta S_{\mathrm{fus}}<2.5R`$ (a limit of about 20 J K⁻¹ mol⁻¹ is commonly attributed to Timmermans \[33\]), $`f=5`$ for linear and $`f=6`$ for non-linear molecules. (The rule is applied mechanically; it assigns $`f=3`$ to methanol, whose entropy of fusion is $`2.2R`$.) Where the predicted curve exists for both choices, the choice matters little. Halving $`f`$ moves the predicted melting temperature at the top of the compared range by a median of 0.2 % of the predicted rise (largest 2.1 %, neon; $`n=18`$), and doubling it by 0.5 % (largest 5.8 %, nitrogen; $`n=15`$; Table 2). For argon, methane and neon, however, the crystal with doubled $`f`$ becomes mechanically unstable, or its coexistence branch merges with a second solution, within 5 K of the triple point: there the existence of the predicted curve, and not only its position, depends on $`f`$.

### 2.6 What would falsify it

The closure makes commitments that data can break. (a) The slope predicted from $`\Delta H_{\mathrm{fus}}`$ and the liquid alone must equal the measured initial slope of the melting line (Table 1); equivalently, the crystal point constructed from measured $`\Delta H_{\mathrm{fus}}`$ and measured $`\Delta V_{\mathrm{fus}}`$ must fall on the liquid’s line (Fig. 1). (b) The curve must be right far from the triple point, where no information was supplied (Table 2). (c) The model must be internally consistent: the crystal of Eq. (11) must be mechanically stable, $`K_T^s>0`$, at the selected root and along the predicted curve (Table 9). (d) An applicability test is available before any comparison is made: $`\gamma>0`$ and $`c_v^{\mathrm{res}}>0`$ in the triple-point liquid and along the reference adiabat. Substances that fail it are outside the domain of the theory and are reported as such, not as successes.

## 3. Data and method

### 3.1 Liquids

Multiparameter Helmholtz-energy equations of state as implemented in CoolProp 8.1.0 \[34\]. The original publication for each test fluid is given in Table 4 (Appendix C); three of them (neon, propylene, n-pentane) are unpublished formulations that are distributed with the library. These equations are fitted to fluid-phase measurements and contain no information about the crystal. Each has a stated upper pressure limit $`p_{\max}`$; the reference state of Eq. (6′) lies above it for part of the set, which we flag for every substance.

### 3.2 Calorimetry

Enthalpies of fusion at the melting point are taken from the *CRC Handbook of Chemistry and Physics* \[35\] as distributed in the `chemicals` package \[36\], requested explicitly from that source. Two rules are applied to every substance by one script (`analysis/build_inputs.py`).

*Measured values only.* A substance without a CRC enthalpy of fusion is not used. (The first version of this work called the package without naming a source, which silently substituted the Joback group-contribution estimate for 15 fluids; none of them was in the tested set, but they contaminated the table of predictions. See Section 3.8.)

*Phase rule.* The enthalpy of fusion must belong to the crystal that coexists with the liquid at the triple point. The CRC value is used unless the NIST Chemistry WebBook \[37\] lists both a solid–solid transition less than 5 K below the triple point and a phase-resolved enthalpy of fusion differing from the CRC value by more than 5 %; in that case the phase-resolved value of the most recent calorimetric study listed is used. Among the 66 selected substances the rule changes one input: ethane, whose three solid phases lie within 0.7 K of the triple point. The CRC value, 2.72 kJ/mol, includes the II→I transition at 89.81 K (2.28 kJ/mol); the enthalpy of fusion of phase I is 0.583 kJ/mol \[37, 38\], confirmed by a later study that resolved a third solid phase ($`582\pm2`$ J/mol \[39\]). Two further substances (n-nonane and 1,1,1-trifluoroethane) have a transition within 5 K, but their CRC values are already phase-resolved. The WebBook has no condensed-phase tables for the elements and the small inorganic molecules of the set. For those, the CRC value was compared with one independent value from the literature (Table 5, Appendix C; 10 substances). The values agree within 2.5 % (median 1.1 %); the largest difference is for carbon dioxide, where the handbook value lies above the one adopted in a recent NIST evaluation \[40\]. None of them includes a solid–solid transition: the nearest transitions lie 6.6 K (carbon monoxide), 7.9 K (fluorine), 10.6 K (oxygen) and 27.5 K (nitrogen) below the triple point \[41–43\]. Replacing the CRC values by the independent ones changes the predicted slopes by at most 1.3 %.

The WebBook also shows how well these inputs are known. For the 46 selected substances with two or more independent calorimetric entries the median relative range of the entries is 1.1 %, and the value we use differs from the median of the entries by 0.07 % in the median (largest 2.8 %). We adopt a standard uncertainty of 2 % for $`\Delta H_{\mathrm{fus}}`$.

### 3.3 Measured melting lines

The measured side of the comparison is the melting-pressure correlation that CoolProp ships with each fluid: an empirical fit to melting-pressure measurements, used here only for comparison. The “measured” initial slope is the derivative of that correlation at the triple point, and the “measured” volume change is that slope inserted in Eq. (1); it is not a direct density measurement. Some correlations consist of segments for different crystal phases (four for water, from ice Ih to ice VII; two for ethylene and propylene), and the slope must belong to the crystal that coexists with the liquid at the triple point. We therefore take the segment whose pressure at $`T_t`$ is closest to $`p_t`$ and differentiate it analytically at $`T_t`$, on the side of $`T_t`$ on which it is defined (below $`T_t`$ for ice Ih, whose melting temperature falls with pressure). *Versions 1 and 2 did not do this.* They took a forward difference between $`1.001\,T_t`$ and $`1.003\,T_t`$ on the first segment that contains the temperature. For water that is the ice VI segment, which begins at the triple point, so the “measured” slope had the wrong sign (+11.3 instead of −13.5 MPa/K); water is outside the domain of the theory (Section 3.5) and entered no statistic. For methanol, whose correlation is strongly curved at the triple point, the forward difference was 6.00 MPa/K instead of 5.68; neon and isobutane changed by −1.2 % and −1.0 %, and every other slope by less than 0.4 %. Table 7 (Appendix E) lists the old and corrected slopes and the volume changes they imply, and Table 8 the summary statistics with both. Both implementations of Section 3.6 use the corrected rule, and the replay checks it on two cases: for ice Ih the slope agrees within 0.06 % with the Clausius–Clapeyron value from the enthalpy of fusion and the density of ice Ih at the triple point, 916.72 kg/m³ \[44\], and for methanol it equals the analytic derivative $`p_0a_1/T_0`$ of its correlation. The correlations reach $`p_t`$ within 0.02 K of the triple-point temperature of the equation of state, except those of isopentane (0.15 K below it), ethanol (0.73 K) and hydrogen; where this matters, rises of the melting temperature are counted from the correlation’s own triple point (Section 4.3). The correlations are of unequal quality at the triple point, and we use three devices to keep that visible.

*Provenance classes.* For each correlation we established from the literature what its slope at the triple point rests on (Table 4, Appendix C). *Class A* (12 substances with a prediction, and fluorine): the slope is supported by melting-pressure measurements at low pressure, either because the documented basis of the correlation includes measurements below 40 MPa or because an independent low-pressure determination agrees with it within 10 %. *Class B* (propane, propylene, n-butane, isobutane, isopentane, n-pentane): the correlation is a two-constant Simon equation whose constants come from measurements above 100 MPa, so the slope at the triple point is an extrapolation. For five of these the constants are those of Reeves, Scott and Babb \[45\], whose measurements on propane and n-butane extended from about 200 to 1000 MPa with a temperature uncertainty of at least 1 K \[46, 47\]; for isobutane they are a graphical estimate through three points at 114, 305 and 372 MPa that were communicated privately \[48\]. *Class U* (methanol): we could not establish the basis. Two class-A correlations need a remark. For neon the leading term of the correlation shipped with CoolProp is fixed by the Clausius–Clapeyron equation itself, from a heat of fusion of 335 J/mol and a solid density of 1.444 g/cm³, so its slope is a measurement of the volume change, not of the melting pressure. For methane the correlation is a Simon fit to diamond-anvil measurements at 290–700 K \[49\], and we count its slope at 90.7 K as supported only because two independent equations based on measurements at 91–96 K give the same value within 0.5 % \[50, 51\].

*Consistency screen.* Along the melting line the density of the liquid changes as $`d\ln\rho_l/dP=(1-\beta_V/(dP/dT))/K_T`$, where $`\beta_V`$ is the liquid’s thermal pressure coefficient. A ratio $`\beta_V/(dP/dT)\ge1`$ would mean that the freezing liquid becomes *less* dense as the pressure rises. We therefore require $`\beta_V/(dP/dT|_{\mathrm{melt}})<1`$ of every measured slope. For a positive slope this is the condition $`dP/dT>\beta_V`$ used in Version 2, which would wrongly have failed the negative slope of ice Ih; a negative slope passes. The screen uses only the correlation and the liquid’s equation of state, not the closure. For the substances that pass with a positive slope, $`(dP/dT)/\beta_V`$ lies between 1.6 and 3.4. One correlation fails: isobutane, with $`dP/dT=2.30`$ MPa/K against $`\beta_V=2.63`$ MPa/K (ratio 0.88); its published form has the unusual exponent 6.12 and covers only 13 K. Isobutane is part of the primary cohorts (Section 3.5); we mark it (†) and give every summary statistic also without it.

*Independent values.* For 14 substances we found other determinations of the initial slope, from other fits or other data than the correlation used here (22 values; last column of Table 4). For class A they differ from the slopes used here by 2.8 % r.m.s. (largest 7.0 %; 18 values for 11 substances); for class B by −10 % to +53 % (4 values for 3 substances). The second kind of independent value is a volume measured on the crystal (Table 10, Appendix G, which also states for each value whether it derives from a melting slope); such values exist for 12 of the 19 substances. For nitrogen the volume change on melting was measured by dilatometry \[52\], and for oxygen it follows from the X-ray molar volume of the solid \[43\]. For carbon dioxide the abstract of Ref. \[53\] lists it with the densities of both phases but does not say how the density of the solid was obtained, and we could not read the full text; Version 2 counted this value as measured without the melting curve, which we cannot confirm. Crystal volumes from X-ray or neutron diffraction, or from the zero-pressure end of measured isotherms, were compiled for the second paper of this project \[54\] for argon \[55, 56\], krypton and neon \[56\], nitrogen and methane \[57\], carbon dioxide \[58\], ethylene \[59\], methanol \[60\], ethanol \[61\] and cyclohexane \[62, 63\]. We use 20 of its values as given, two of which, for nitrogen and methane, derive from melting slopes \[64\]; we leave out one X-ray cell of nitrogen at 46 K, because it comes from a study at high pressure \[65\] and we could not confirm its pressure. For neon the only crystal density we found at the triple point is the one from which the slope of the correlation was itself derived. For propane, a class-B substance, crystal volumes measured without a melting curve exist at 59–102 K in a constant-volume cell \[66\], at 77 K in a flask \[67\], at 65 K in a vapour-deposited film \[68\] and at 80 K by neutron diffraction on C$`_3`$D$`_8`$ \[69\]; the density of C$`_3`$H$`_8`$ at the triple point given in Ref. \[69\] is derived from a melting slope. For isobutane we found no crystal density and no melting pressure below 114 MPa. The closure is compared with each value at the state of the measurement: through its volume change at the triple point, or through the volume of the crystal of Eq. (11) at the same temperature, at zero pressure or on the closure’s own predicted melting line. To set values measured at different temperatures side by side, we also carry them to the triple point, either with the expansion and compression of the closure’s crystal or, where a source gives two temperatures, with the source’s own expansion; both are assumptions, and Table 10 shows where the first fails. Both kinds of independent value are compared with the closure in Section 4.2.

### 3.4 Independent high-pressure points

Liquid–solid transition pressures of benzene at 25 °C and toluene at 0 and 25 °C measured with a controlled-clearance free-piston gauge by Osugi *et al.* \[70\]. Neither fluid has a melting correlation in the data set and no melting data for them were used at any stage, but the comparison was made by the same analysis that had already been run on the main set, so it is an out-of-sample test, not a preregistered one.

### 3.5 Selection and cohorts

Every pure fluid in CoolProp for which the CRC Handbook lists (i) a melting point within 1.5 K of the lower temperature limit of the equation of state, so that this limit is the solid–liquid–vapour triple point, and (ii) a measured enthalpy of fusion. This gives 66 substances, of which 22 have a melting correlation: these are the eligible substances of the tests, and Table 1 gives the disposition of each. Hydrogen and water have $`\gamma<0`$ at the triple point and are outside the domain of the theory by the test of Section 2.6. For fluorine the equation of state is valid only to 20 MPa and the adiabat cannot be followed beyond 1.5 % compression; Eq. (7) has no solution. The other 19 substances form the *primary slope cohort*. Version 2 took as primary the 18 of them that pass the screen of Section 3.3; in this version isobutane, which fails it, is part of the primary cohort, and the statistics without it are one of three sensitivity analyses, together with the provenance classes of Section 3.3 and the subset whose reference state lies inside the pressure range of the equation of state.

Melting curves are compared up to the lowest of 1 GPa, the pressure limit of the equation of state, and the end of the first segment of the melting correlation (a second segment means that another crystal coexists with the liquid). These endpoint pressures range from 35 MPa (isobutane) to 999 MPa (propane), with a median of 789 MPa (Table 2). n-Butane drops out because its equation of state ends at 12 MPa and the usable range is under 3 % in temperature, leaving 18 curves: the *primary curve cohort*, 17 without isobutane.

### 3.6 Numerics

The adiabat is traced on 220 densities up to $`1.8\rho_l`$ by root-finding on $`s^{\mathrm{res}}`$ and interpolated with cubic splines in $`\ln\rho`$; for oxygen, methanol and fluorine it ends earlier, where the equation of state returns no temperature on the adiabat or $`\gamma`$ stops being positive (Table 9). Equation (7) is solved on that table by bracketing and Brent’s method. Every root is reported with its residual, the isothermal bulk modulus of the crystal of Eq. (11) built at that root, and the position of its reference state relative to the limits of the equation of state (Table 9, Appendix F), and the smallest root above $`\rho_l`$ is selected. For 6 of the 19 substances a second root exists (the lowest at $`1.22\rho_l`$, against a largest selected root of $`1.27\rho_l`$). At every one of these second roots the crystal has a negative bulk modulus, i.e. is mechanically unstable, and its reference state lies 11 to 2376 times above the pressure limit of the equation of state. The selected roots all give a crystal with a positive bulk modulus, larger than the liquid’s except for isobutane (ratio 0.66). The selection rule dates from Version 1; the bulk moduli show that it picks the only mechanically stable root.

The melting curve is obtained by solving the two coexistence conditions with a quasi-Newton method, marching in temperature. Along each curve we record the residual of the coexistence conditions (at most 9×10⁻¹² of $`RT`$), the bulk moduli of both phases and every other solution of the coexistence conditions at eight temperatures, and we follow the branch beyond the compared range, to three times its temperature rise, to see how it ends (Table 9). A numerical end (the end of the tabulated adiabat, or a failure of the solver) is distinguished from a physical one (the crystal’s bulk modulus reaching zero, or the branch merging with another solution). Within the compared ranges the crystal is mechanically stable everywhere and no branch ends: 16 of the 18 branches continue beyond three times the compared rise, and those of carbon dioxide and neon stop at the end of the tabulated adiabat, above 3355 MPa, which is a numerical limit. The other solutions found along the curves are all mechanically unstable. The model crystal is, however, softer than the coexisting liquid in part of the compared range for isobutane and krypton. Along the predicted curves of argon, methane and carbon dioxide the numerical $`dP/dT`$ agrees with $`\Delta S/\Delta V`$ computed from the model’s own phases to 4×10⁻⁶ or better.

A second implementation that shares no code with the first (pure Python, no interpolation tables, Newton iteration on the adiabat at every density, bisection for Eq. (7)) reproduces the predicted slopes of Table 1 to a relative accuracy of $`10^{-6}`$, the measured slopes to $`10^{-15}`$, the rise errors of Table 2 to 0.001 percentage points, the bulk moduli of both phases at the selected roots to $`2\times10^{-5}`$, the predicted melting temperatures at 100 and 500 MPa to $`10^{-4}`$, and the closure’s crystal volumes and melting pressures of Table 10 to $`10^{-6}`$, together with the crystal-volume results of Section 4.2 that follow from them; it is provided as `anc/verify.py` and needs only the Python standard library. It shares the inputs with the main analysis, and for the summary statistics it re-runs the same code; Table 14 (Appendix J) lists, claim by claim, what it recomputes independently and what it does not. Nothing is fitted anywhere.

### 3.7 Statistics and uncertainty

Agreement between a predicted slope $`s_{\mathrm{p}}`$ and a measured slope $`s_{\mathrm{m}}`$ is summarised by the geometric mean of $`s_{\mathrm{p}}/s_{\mathrm{m}}`$ (bias), the root mean square of $`\ln(s_{\mathrm{p}}/s_{\mathrm{m}})`$ (scatter including bias), the median of $`|s_{\mathrm{p}}/s_{\mathrm{m}}-1|`$ and the number within ±15 %. The number of substances $`n`$ is stated with every figure; unless said otherwise it refers to the primary cohorts of Section 3.5. Confidence intervals are 95 % percentile intervals from 10000 bootstrap resamples of the substances (fixed seed); with $`n`$ below 20 they are wide, and they describe sampling variability of this set of substances, not a population of all liquids. The closure and the adiabat rule are compared on the same substances with the exact Wilcoxon signed-rank test on $`|\ln(s_{\mathrm{p}}/s_{\mathrm{m}})|`$.

Uncertainty of the *prediction* is propagated linearly from three inputs through sensitivity coefficients computed for each substance: the enthalpy of fusion and the two liquid functions that enter Eq. (8), $`\gamma_{\mathrm{ad}}`$ and $`W_{\mathrm{ad}}-W_l`$, each multiplied by a constant factor. The uncertainty of $`\gamma_{\mathrm{ad}}`$ is in turn propagated jointly from those of the thermal pressure coefficient and the heat capacity: by Eq. (3), $`\gamma=(\beta_V-\rho R)/(\rho c_v^{\mathrm{res}})`$, so a relative error of $`\beta_V`$ is amplified by $`\beta_V/(\beta_V-\rho R)`$, one of $`c_v`$ by $`c_v/c_v^{\mathrm{res}}`$, and the two may be correlated. The equations of state do not publish the covariances of their coefficients. We therefore treat the correlations between the input errors as unknown, set them to zero for the central estimate, and show how the result moves over their whole range (Table 12), with a second equation of state where one exists, and with one family of fluids or one source of measured slopes left out at a time (Table 13). The assumed standard uncertainties and the uncertainty assigned to the *measured* slopes are given with the results in Section 4.6.

### 3.8 Changes made after the first version

The first version of this analysis (2 December 2026, archived with the code) tested 18 substances. Five things were changed afterwards, and two of them were prompted by results.

1.  *Sources of the inputs* (found by auditing the code, not by results). The melting point and enthalpy of fusion are now requested explicitly from the CRC tables. This removes 16 substances from the selected set (15 whose enthalpy of fusion was an estimate, and sulfur hexafluoride, which has no CRC melting point) and adds 6 whose CRC melting point matches the triple point. One of the added substances, isobutane, has a melting correlation and joins the test set.
2.  *Phase rule* (prompted by a result). In the first version ethane was the largest overestimate (ratio 1.29); the cause was traced to the lumped CRC enthalpy of fusion and reported as a remark. The rule of Section 3.2 was then written down and applied to all 66 substances; it changes ethane only. With the CRC value as tabulated the summary statistics of the primary cohort are 1.03 (geometric mean) and 0.22 (r.m.s. logarithmic deviation), against 1.02 and 0.21 with the rule.
3.  *Consistency screen and provenance classes of the measured slopes* (prompted by a result). The screen of Section 3.3 was introduced after isobutane, newly admitted by change 1, disagreed by a factor of two. It does not use the closure, but it was not specified in advance; statistics are given with and without isobutane (in Version 2 those without it were the primary ones, in Version 3 those with it). The provenance classes were assigned from the source publications after the deviations were known, so the unclassified statistics are the primary ones.
4.  *Predictions* (not prompted by a result). The list of predictions is restricted to substances whose reference state lies within, or less than a factor of two above, the pressure limit of the equation of state; the first version listed 52 substances, 14 of them with estimated enthalpies of fusion and many with reference states far outside the range of the equation of state.
5.  *Smaller corrections* (found by auditing). The comparison range of the propylene curve (the first version stopped at 109.6 K because of a coding slip; it now runs to the end of the first segment of the correlation, which raises that rise error from 27 % to 40 %); the out-of-sample result, which the first version quoted as an error in melting temperature and which is now also quoted as an error in the rise; the attribution of several statements about prior work; and the reference list, which is now generated from registry records.

The first version reported a geometric-mean ratio of 0.98, an r.m.s. logarithmic deviation of 0.14 and 13 of 18 within ±15 %, and a median rise error of 7 % for 17 curves. All numbers in the present version are regenerated by the code from the audited inputs.

### 3.9 Changes in Version 3

Version 3 revises Version 2, which is certXiv v1 of this paper (see *Data and code availability*), in response to a review of that version. No change was made because a prediction agreed or disagreed with a measurement; one corrects an error in the measured side of the comparison, the others report more of what the analysis already computed.

1.  *Measured slopes* (an error in Versions 1 and 2). Both implementations now differentiate the segment of the melting correlation that belongs to the crystal coexisting with the liquid at the triple point, analytically and at $`T_t`$ (Section 3.3). This changes the measured slope of water in sign, those of methanol (−5.3 %), neon and isobutane by more than 1 %, and every other one by less than 0.4 %. The old and corrected slopes, the volume changes they imply and the affected summary statistics are in Tables 7 and 8 (Appendix E); the primary statistics move from 1.010 to 1.016 (geometric mean) and from 0.208 to 0.213 (r.m.s. logarithmic deviation).
2.  *Primary cohorts.* All 19 solved substances for the slopes and all 18 eligible curves; Version 2 excluded isobutane from the primary statistics (Section 3.5). The disposition of every eligible substance is in Table 1.
3.  *Roots and branches.* Propositions 2 and 3 now state the anchor of the adiabat and refer to a selected root. Every root of Eq. (7) is reported with its residual and the bulk moduli of both phases, and the predicted coexistence branches are followed beyond the compared range and their ends classified as numerical or physical (Section 3.6, Table 9).
4.  *Independent volume evidence* in one table, with the method behind each value and whether it derives from a melting slope (Table 10): crystal volumes of propane measured without a melting curve and, compiled for the second paper of this project \[54\], crystal volumes of ten more substances from diffraction and from measured isotherms. Version 2 described the volume change of carbon dioxide as measured without the melting curve; its source does not say how it was obtained, that description is withdrawn (Section 3.3), and measured crystal densities now show the closure’s crystal of carbon dioxide to be too large (Section 4.2). The compiled volumes were added after the rest of Version 3 had been computed; the summary over substances (the measurement nearest the triple point) and the second way of carrying volumes to the triple point (with the source’s own expansion) were chosen after their values were known.
5.  *Curvature.* Two curves that share the closure’s initial slope but not its curvature, errors at common pressures, and the effect of the crystal’s degrees of freedom in units of the predicted rise (Section 4.3, Tables 2 and 11).
6.  *Uncertainty.* Joint propagation through $`\beta_V-\rho R`$ and $`c_v^{\mathrm{res}}`$, with the sensitivity to unknown correlations, to a second equation of state and to leaving out one family of fluids or one source of measured slopes (Section 4.6, Tables 12 and 13).
7.  *Provenance.* The certXiv version, the manuscript version, the code revision and the recorded replay are tied together, and what the replay recomputes is listed claim by claim (Table 14).

## 4. Results

### 4.1 The crystal is on the line

Figure 1 shows the construction for four dissimilar substances. The blue curve is the liquid’s isochore at the *measured* crystal density, taken from the equation of state; the dashed line is its tangent at the reference state, extended down in energy; the orange diamond is the crystal, placed using the calorimetric enthalpy of fusion and the measured volume change (measured in the sense of Section 3.3). The extrapolation is long: the crystal lies between 1 kJ/mol (methane) and 13 kJ/mol (carbon dioxide) below the reference liquid state. The figure and the slope test of Section 4.2 show the same comparison in two ways; they are not independent evidence.

![**Figure 1.** The virial–energy plane at the measured density of the crystal. Solid blue: stable liquid along that isochore (reference equation of state); dotted blue: its metastable continuation below the freezing temperature, shown for orientation and not used; blue circle: the reference liquid state on the configurational adiabat through the triple-point liquid; dashed grey: straight line through it with the liquid’s slope $`\gamma`$; orange diamond: the crystal at the triple point from calorimetry and the volume change obtained from the measured melting slope. The closure asserts that the diamond lies on the dashed line.](figures/fig1_wu_line.png)

**Figure 1.** The virial–energy plane at the measured density of the crystal. Solid blue: stable liquid along that isochore (reference equation of state); dotted blue: its metastable continuation below the freezing temperature, shown for orientation and not used; blue circle: the reference liquid state on the configurational adiabat through the triple-point liquid; dashed grey: straight line through it with the liquid’s slope $`\gamma`$; orange diamond: the crystal at the triple point from calorimetry and the volume change obtained from the measured melting slope. The closure asserts that the diamond lies on the dashed line.

### 4.2 Volume of fusion and initial slope

**Table 1.** Triple-point test, all 22 selected substances that have a melting-pressure correlation. $`\Delta S_{\mathrm{fus}}/R`$ from calorimetry; $`\gamma`$: density-scaling exponent of the liquid at the triple point; $`\Delta V/V_l`$: volume change on melting relative to the liquid volume (‘measured’ = Clausius–Clapeyron with the measured initial slope, not a direct density measurement). Slopes $`dP/dT`$ in MPa/K. *Closure* = Eq. (7); *adiabat* = liquid-only adiabat rule, Corollary 1; *$`R\ln2`$* = Eq. (12). *Class*: provenance of the measured slope (Section 3.3). $`p_{\mathrm{ref}}/p_{\max}`$: pressure of the reference liquid state relative to the upper pressure limit of the equation of state (values above 1 mean extrapolation). ‘Slope measured’ is the derivative at $`T_t`$ of the segment of the melting correlation that coexists with the liquid at the triple point (Version 3; Table 7 compares it with the values of Versions 1–2). *Cohorts*: S, primary slope cohort (19 substances); C, primary melting-curve cohort (18); a dash, excluded for the reason given in the first column.

| Substance | $`T_t`$ (K) | $`\Delta S_{\mathrm{fus}}/R`$ | $`\gamma`$ | $`\Delta V/V_l`$ measured (%) | $`\Delta V/V_l`$ closure (%) | slope measured | slope closure | closure / measured | adiabat / measured | $`R\ln2`$ / measured | class | $`p_{\mathrm{ref}}/p_{\max}`$ | cohorts |
|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| Neon | 24.56 | 1.61 | 7.61 | 13.1 | 12.1 | 6.30 | 6.86 | 1.09 | 0.76 | 0.96 | A | 0.19 | S, C |
| Argon | 83.81 | 1.69 | 5.75 | 12.5 | 11.3 | 3.98 | 4.41 | 1.11 | 0.83 | 0.95 | A | 0.31 | S, C |
| Krypton | 115.77 | 1.70 | 6.12 | 12.5 | 12.8 | 3.32 | 3.24 | 0.98 | 0.79 | 0.92 | A | 2.64 | S, C |
| Nitrogen | 63.15 | 1.35 | 5.67 | 7.7 | 7.8 | 4.54 | 4.47 | 0.98 | 0.84 | 1.08 | A | 0.07 | S, C |
| Carbon monoxide | 68.16 | 1.47 | 4.75 | 8.4 | 8.9 | 4.42 | 4.18 | 0.95 | 0.88 | 1.01 | A | 1.91 | S, C |
| Oxygen | 54.36 | 0.97 | 4.69 | 3.8 | 4.0 | 8.70 | 8.19 | 0.94 | 0.95 | 1.47 | A | 1.46 | S, C |
| Fluorine (no solution) | 53.48 | 1.15 | 5.84 | 4.2 | — | 10.17 | — | — | 0.82 | 1.14 | A | — | — |
| Methane | 90.69 | 1.25 | 6.49 | 7.5 | 7.4 | 3.89 | 3.96 | 1.02 | 0.82 | 1.17 | A | 0.19 | S, C |
| Carbon dioxide | 216.59 | 5.01 | 3.11 | 23.8 | 21.4 | 4.68 | 5.20 | 1.11 | 0.55 | 0.43 | A | 1.51 | S, C |
| Cyclohexane | 279.47 | 1.15 | 7.02 | 4.7 | 4.6 | 1.93 | 1.94 | 1.00 | 0.90 | 1.57 | A | 0.87 | S, C |
| Ethylene | 103.99 | 3.87 | 5.09 | 10.6 | 10.3 | 7.11 | 7.27 | 1.02 | 0.73 | 0.45 | A | 1.51 | S, C |
| Ethane ‡ | 90.37 | 0.78 | 6.22 | 2.3 | 2.2 | 6.21 | 6.49 | 1.05 | 1.01 | 4.64 | A | 0.09 | S, C |
| Propane | 85.53 | 4.92 | 6.64 | 6.3 | 7.2 | 10.77 | 9.40 | 0.87 | 0.70 | 0.36 | B | 0.45 | S, C |
| Propylene | 87.95 | 4.11 | 4.98 | 6.1 | 6.7 | 10.25 | 9.24 | 0.90 | 0.84 | 0.41 | B | 0.36 | S, C |
| n-Butane | 134.90 | 4.15 | 6.18 | 7.3 | 8.8 | 5.96 | 4.95 | 0.83 | 0.74 | 0.46 | B | 43.91 | S § |
| Isobutane † | 113.73 | 4.80 | 7.78 | 22.1 | 10.6 | 2.30 | 4.78 | 2.08 | 2.15 | 1.33 | B | 21.40 | S, C |
| Isopentane | 112.65 | 5.50 | 5.92 | 6.1 | 7.2 | 8.23 | 6.98 | 0.85 | 0.76 | 0.40 | B | 0.47 | S, C |
| n-Pentane | 143.47 | 7.04 | 6.80 | 8.2 | 11.9 | 7.59 | 5.21 | 0.69 | 0.54 | 0.32 | B | 1.20 | S, C |
| Methanol | 175.61 | 2.20 | 2.49 | 9.1 | 7.4 | 5.68 | 6.99 | 1.23 | 1.14 | 0.53 | U | 0.36 | S, C |
| Ethanol | 159.10 | 3.73 | 5.27 | 8.3 | 7.5 | 7.35 | 8.16 | 1.11 | 0.63 | 0.39 | A | 1.41 | S, C |
| Hydrogen (rejected: quantum fluid, $`\gamma<0`$) | 13.96 | 1.03 | -8.23 | 10.8 | — | 3.04 | — | — | 0.06 | 0.96 | — | — | — |
| Water (rejected: $`\gamma<0`$) | 273.16 | 2.65 | -0.21 | -9.1 | — | -13.47 | — | — | 2.54 | — | — | — | — |

† The published correlation fails the consistency screen of Section 3.3 ($`\beta_V/(dP/dT)\ge1`$: the freezing liquid would become less dense as the pressure rises); it stays in the primary cohorts, and every statistic is also given without it. § n-Butane: compared range shorter than 3 % of T_t (equation of state limited to 12 MPa); the melting curve is not compared. ‡ Enthalpy of fusion of the crystal phase that coexists with the liquid (phase rule, Section 3.2); with the CRC value as tabulated the ratio is 1.29 (ethane).

Table 1 and Fig. 2 give the triple-point test; Table 1 also gives the disposition of each of the 22 eligible substances. The test spans a factor of 5.6 in slope (1.9 to 10.8 MPa/K) and a factor of 11 in relative volume change (2.3 % for ethane to 24 % for carbon dioxide).

*Primary cohort* ($`n=19`$; hydrogen and water fail the applicability test and fluorine has no root). The closure’s predicted slope has a geometric-mean ratio to the measured slope of 1.02 (95 % interval 0.93–1.13), an r.m.s. logarithmic deviation of 0.21 (0.09–0.33) and a median absolute deviation of 10 %; 14 of 19 lie within ±15 %. The largest deviation is isobutane (ratio 2.08). Expressed as volume change the median deviation is 10 %, and expressed as crystal density it is 0.9 % (largest 12.8 %, isobutane); the density figure is small only because the volume change is itself a small fraction of the volume. With the measured slopes of Versions 1–2 the same statistics were 1.01, 0.21 and 14 of 19 (Table 8).

*Without isobutane* ($`n=18`$): geometric mean 0.98 (0.92–1.03), r.m.s. logarithmic deviation 0.13 (0.08–0.19), 14 of 18 within ±15 %. A single substance moves the r.m.s. from 0.13 to 0.21. For isobutane the closure predicts 4.8 MPa/K and a volume change of 11 %; the published correlation gives 2.3 MPa/K, which with the calorimetric entropy of fusion implies a volume change of 22 % and a liquid that expands along its own melting line. We consider the correlation the more likely source of the discrepancy, but the matter can only be settled by a measurement of the melting pressure or of the crystal density of isobutane near its triple point, and we count it as an open disagreement (see *Against independent volumes* below).

*Baselines.* The liquid-only adiabat rule is biased low (geometric mean 0.83, r.m.s. 0.34, 5 of 20 within ±15 %; $`n`$ is larger by one because the rule needs no solution of Eq. (7) and so includes fluorine). On the 19 substances where both exist the closure is closer for 16, and the difference in r.m.s. deviation is −0.13 (interval −0.22 to −0.07; Wilcoxon $`p=0.0001`$). The $`R\ln2`$ rule of Tallon \[10\], with the thermal pressure coefficient of the liquid,

``` math
\Delta S_{\mathrm{fus}}=R\ln 2+\beta_V\,\Delta V_{\mathrm{fus}},\tag{12}
```

works for the rare gases and fails for molecules whose melting releases orientational entropy (geometric mean 0.77, r.m.s. 0.71). As a null model that uses no liquid information at all, assuming the same relative volume change for every substance (the geometric mean of the others, 7.8 %) gives an r.m.s. logarithmic deviation of 0.53.

![**Figure 2.** Initial slope of the melting line at the triple point: prediction against measurement. Blue circles: closure, Eq. (7), using only the liquid equation of state and the enthalpy of fusion ($`n=19`$). Orange squares: liquid-only adiabat rule, Corollary 1. Green triangles: the $`R\ln 2`$ rule, Eq. (12). Hollow symbols: isobutane, whose measured slope fails the consistency screen of Section 3.3. The band is ±15 %.](figures/fig2_slopes.png)

**Figure 2.** Initial slope of the melting line at the triple point: prediction against measurement. Blue circles: closure, Eq. (7), using only the liquid equation of state and the enthalpy of fusion ($`n=19`$). Orange squares: liquid-only adiabat rule, Corollary 1. Green triangles: the $`R\ln 2`$ rule, Eq. (12). Hollow symbols: isobutane, whose measured slope fails the consistency screen of Section 3.3. The band is ±15 %.

*By provenance of the measured slope.* For the 12 substances of class A the geometric mean is 1.03 (0.99–1.06) and the r.m.s. logarithmic deviation 0.06 (0.04–0.08); all 12 are within ±15 %, the largest deviation being carbon dioxide (ratio 1.11). For the 5 screened substances of class B the geometric mean is 0.82 and the r.m.s. 0.22: every one of them is underestimated. For methanol (class U) the ratio is 1.23; with the slope of Versions 1–2 it was 1.17.

*Against independent slopes.* Repeating the comparison with the independent values of Table 4 (geometric mean per substance) in place of the CoolProp correlations gives, for the 10 class-A substances that have one, a geometric mean of 1.03 (1.00–1.06) and an r.m.s. logarithmic deviation of 0.06 (0.04–0.08), with 10 of 10 within ±15 %: the result for class A does not depend on which measured slope is used. For class B the independent information does not settle in which direction the extrapolated slopes err. Direct measurements on isopentane at 0.3–13 MPa \[71\] give 7.40 MPa/K, 10 % below the extrapolated value, and the closure is within 6 % of it (ratio 0.94). A re-digitisation of the original figure for propane gives 10.22 MPa/K \[69\] (ratio 0.92). For propylene, two re-analyses of the same data set give 14.3 and 15.7 MPa/K \[69, 72\], 40–50 % above the Simon constants shipped with CoolProp; against those the closure is low by almost 40 % (ratio 0.62).

*Against independent volumes (Table 10).* The closure predicts the density of the crystal, and a crystal volume measured without a melting curve tests that prediction directly. Such volumes, from X-ray or neutron diffraction, from the zero-pressure end of measured isotherms or, for propane, from samples of known mass in a cell of known volume, exist for 12 of the 19 substances. At the state of the measurement nearest the triple point of each (for propane, the authors’ own estimate at the triple point), with no extrapolation by us, the crystal of the closure differs from the measured one by a median of 1.1 %; it is within 1 % for 6 substances and within 2 % for 9, and the largest differences are for carbon dioxide (3.5 % too large) and propane (4.0 % too small, against the bulk measurements). That is a strict test, because the volume change is a small difference of two volumes: an error of 1 % in the crystal volume changes the predicted volume change, and the slope, by $`v_s/\Delta v`$ per cent, about 8 % for argon and 4 % for carbon dioxide. Errors of one or two per cent in the crystal volume are thus enough to produce the scatter of the slope test.

Where the closure and Eq. (1) with the measured slope imply crystal volumes that differ by more than the measurements scatter, a crystal volume decides between them. For argon the X-ray lattice parameter at 83.0 K \[55\], just below the triple point, gives 24.63 cm³/mol at the triple point: 1.5 % less than the closure’s 25.01, and within 0.1 % of the 24.66 that Eq. (1) gives with the measured slope. With the X-ray volume, Eq. (1) reproduces the measured slope (ratio 0.99, against 1.11 for the closure): the residual of argon, the simplest substance of the test, lies in the closure. Carbon dioxide behaves in the same way. Its densities, measured by X-ray diffraction at 80–130 K and fitted together with literature densities up to 195 K \[58\], put the crystal at the triple point 2.3–3.4 % below the closure, depending on how they are carried there, and within 0.8 % of Eq. (1); these volumes, the measured slope and the calorimetric enthalpy of fusion are consistent by Eq. (1) (8.8–9.1 kJ/mol against 9.02). The volume change listed in Ref. \[53\] agrees with the closure (−0.6 %), but with the same slope it implies an enthalpy of fusion of 8.2 kJ/mol. Version 2 took that value as support for the closure and left the 11 % residual of the slope unexplained; we now attribute it to the closure. For neon the isotherm volumes at 13.5 and 19.9 K \[56\], carried to the triple point with their own expansion, give 13.95 cm³/mol, within 0.1 % of the handbook density from which the slope of the correlation was derived. That density is thereby confirmed by an independent measurement, and the closure’s crystal is 1.8 % too large, as its slope residual (ratio 1.09) implies. For krypton the same carry gives 29.92 cm³/mol, which the closure and Eq. (1) both match within 0.2 %; the difference at 110 K (−2.0 %) comes from the expansion of the crystal of Eq. (11), 3.2 times the measured one, and below 87 K that crystal has no zero-pressure state at all. Of the five substances for which one source gives two temperatures, the expansion of the closure’s crystal is close to the measured one for argon only (Table 10).

For nitrogen the closure gives a volume change of 2.52 cm³/mol, where dilatometry gives 2.525 (−0.4 %). The neutron-diffraction volume of the crystal \[57\] is 1.7 % smaller than the dilatometric one, and the methane volume of the same study, continued to the triple point with the authors’ fit, is 1.4 % below the Clausius–Clapeyron value \[64\]; an offset of the absolute scale of the powder instrument would explain both, and we do not correct for it. For oxygen the closure gives a volume change of 0.99 cm³/mol against an X-ray value of 0.80 ± 0.03 (+23 %), a difference of only −0.8 % in the volume of the crystal; the X-ray value is itself 14 % below the volume change that the melting curve implies, a discrepancy between two measurements that was noted in Ref. \[43\] and that we cannot resolve. For ethylene, methanol, ethanol and cyclohexane the X-ray volume nearest the triple point agrees with the closure’s crystal within 1 %; for methanol this depends on the crystal’s degrees of freedom (+0.7 % with $`f=3`$, −0.1 % with $`f=6`$).

For propane, a class-B substance, several crystal volumes measured without a melting curve exist, and they fall into two groups. At the states of the measurements, with no extrapolation, the closure’s crystal is 2.4–3.6 % smaller than the volumes measured in the constant-volume cell, from 59 to 102 K, at zero pressure and on the melting line. Carried to the triple point with the closure crystal’s own expansion, the two bulk measurements, cell and flask, give 57.8–58.1 cm³/mol, 3.6–4.1 % above the closure’s 55.79 cm³/mol, while the film and the diffraction on C$`_3`$D$`_8`$ give 55.3–55.9 cm³/mol, within 0.9 % of it. The source of the 88 K value states no pressure, but the comparison does not depend on it (Table 10). The two groups are 3.3 % apart, whereas the closure and Eq. (1) with the measured slope (56.35 cm³/mol) differ by 1.0 %. These data therefore test the closure’s crystal volume at the level of a few per cent, and at that level they disagree among themselves; they cannot decide whether the residual of the propane slope (ratio 0.87) lies in the closure or in the extrapolated correlation. The density of C$`_3`$H$`_8`$ at the triple point given in Ref. \[69\], 784.62 kg/m³, is derived from a melting slope and is not independent evidence.

For isobutane the two explanations of the largest residual make different predictions. The closure puts the crystal at 70.2 cm³/mol (0.828 g/cm³) and the melting pressure 5 K above the triple point at 24 MPa; Eq. (1) with the correlation’s slope puts the crystal at 61.2 cm³/mol (0.950 g/cm³), and the correlation gives 13 MPa. A crystal density near 114 K, or a single melting pressure within a few kelvin of the triple point, would decide between them; we found neither.

*By equation-of-state range.* For the 10 substances whose reference state lies inside the pressure range of the equation of state the r.m.s. deviation is 0.11; for the 9 with an extrapolated reference state it is 0.29, and 0.16 without isobutane, whose reference state lies 21 times above the pressure limit of its equation of state. Without isobutane the difference is within the bootstrap intervals, and the two groups differ in other respects as well.

Three rows deserve comment.

*Ethane* has the smallest volume change of the set (2.3 %), because the crystal that melts is the plastic phase I. With the enthalpy of fusion of that phase the closure gives 6.49 MPa/K against the measured 6.21 (ratio 1.05); with the lumped CRC value it gives 8.03 (ratio 1.29). Ethane is also one of two substances for which the measured melting line is not steeper than the adiabat.

*n-Pentane* is the largest underestimate (ratio 0.69), and the other four screened C3–C5 hydrocarbons lean the same way. Two things can contribute, and the present data cannot separate them. Their measured initial slopes are extrapolations (class B). And part of the enthalpy of fusion of a flexible molecule is *intramolecular*: the liquid contains gauche conformers and the crystal does not. That energy does not couple to the virial, so feeding the whole $`\Delta H_{\mathrm{fus}}`$ into Eq. (7) overestimates the volume change. The sign of the error is the one this argument predicts, but propane and propylene, which have no conformers, are underestimated as well (0.87 and 0.90), and for n-pentane and isopentane the deviation persists at high pressure, where the measurements are direct (Section 4.3). We have not attempted a quantitative correction.

*Methanol and ethanol* are hydrogen-bonded, and isomorph theory gives no reason to expect success. The closure overestimates both slopes, by 23 % and 11 % (for methanol the corrected measured slope raised the deviation from 1.17 to 1.23 in ratio). We regard this as an empirical observation on two substances, not as support for the theory in associated liquids.

The same data give the exponent comparison of Section 2.4. For 17 of the 19 applicable substances with a screened measured slope the melting-line exponent $`\Gamma`$ is smaller than the liquid’s $`\gamma`$ (argon 3.5 against 5.7, methane 4.1 against 6.5, carbon dioxide 0.9 against 3.1); the exceptions are ethane and methanol. The closure gives 2.8, 3.9 and 0.7 for the three examples.

### 4.3 Melting curves to 1 GPa

**Table 2.** Melting curves predicted without any melting-curve input, compared with the measured correlations up to the stated cap (lowest of: 1 GPa, the pressure limit of the equation of state, the end of the first segment of the melting correlation). *Rise error*: relative error of the predicted melting-point rise $`T_m(P_{\mathrm{cap}})-T_t`$. *Same initial slope*: two curves that start with the closure’s slope, Eq. (7), but take no curvature from Eq. (11): a straight line, and the liquid’s adiabat with its rise scaled to that slope (Section 4.3). *$`f`$ halved / doubled*: change of the predicted melting temperature at $`P_{\mathrm{cap}}`$ when the crystal’s degrees of freedom are halved or doubled, in per cent of the predicted rise. *Mean $`|\Delta T|/T`$*: mean absolute relative deviation of the predicted melting temperature over the range. 18 substances, the primary curve cohort.

| Substance | $`f`$ | $`T_{\mathrm{cap}}/T_t`$ | $`P_{\mathrm{cap}}`$ (MPa) | rise error, closure (%) | rise error, adiabat rule (%) | same initial slope, straight line (%) | same initial slope, adiabat shape (%) | $`f`$ halved / doubled (% of rise) | mean $`\lvert\Delta T\rvert/T`$, closure (%) | class | measured curve |
|----|----|----|----|----|----|----|----|----|----|----|----|
| Neon | 3 | 4.45 | 993 | -1 | +42 | +71 | -0 | -2.1 / lost ¶ | 0.36 | A | unpublished (Bell), as distributed with CoolProp \[34\] |
| Argon | 3 | 3.03 | 999 | -13 | +14 | +33 | -14 | -1.2 / lost ¶ | 6.22 | A | \[73\] |
| Krypton | 3 | 1.46 | 200 | +4 | +24 | +16 | +0 | -0.4 / -0.9 | 0.65 | A | \[74\] |
| Nitrogen | 3 | 3.02 | 998 | +14 | +33 | +75 | +13 | -0.7 / +5.8 | 5.22 | A | \[75\] |
| Carbon monoxide | 3 | 1.29 | 100 | +12 | +18 | +23 | +10 | -0.0 / -0.4 | 1.29 | A | \[76\] |
| Oxygen | 3 | 1.16 | 80 | +3 | +16 | +13 | +17 | -0.2 / +0.7 | 0.30 | A | \[77\] |
| Methane | 3 | 2.81 | 996 | -1 | +25 | +53 | +1 | -1.0 / lost ¶ | 0.78 | A | \[49\] |
| Carbon dioxide | 5 | 1.51 | 799 | -18 | +84 | +38 | -10 | -0.9 / +2.8 | 3.47 | A | \[78\] |
| Cyclohexane | 3 | 1.43 | 250 | -4 | +7 | +8 | -5 | -0.1 / +0.9 | 0.54 | A | \[79\] |
| Ethylene | 6 | 1.06 | 47 | -1 | +36 | +1 | -3 | -0.0 / +0.0 | 0.06 | A | \[80\] |
| Ethane | 3 | 2.05 | 900 | +10 | +16 | +46 | +13 | -0.1 / +0.4 | 1.60 | A | \[81\] |
| Propane | 6 | 1.97 | 999 | -8 | +21 | +28 | -3 | -0.5 / +1.5 | 1.51 | B | \[45\] |
| Propylene | 6 | 1.47 | 622 | +40 | +48 | +64 | +37 | -0.0 / +0.1 | 5.98 | B | \[45\] |
| Isobutane † | 6 | 1.10 | 35 | -37 | -41 | -37 | -39 | -0.0 / -0.1 | 2.23 | B | \[82\] |
| Isopentane | 6 | 1.88 | 999 | +18 | +27 | +44 | +14 | -0.0 / +0.0 | 5.30 | B | \[45\] |
| n-Pentane | 6 | 1.60 | 779 | +41 | +79 | +72 | +40 | -0.3 / +1.2 | 9.87 | B | \[45\] |
| Methanol | 3 | 1.40 | 798 | +5 | +17 | +63 | +8 | -0.2 / +0.5 | 0.38 | U | \[83\] |
| Ethanol | 6 | 1.20 | 279 | -4 | +31 | +7 | -26 | -0.0 / +0.0 | 0.47 | A | \[84\] |

Rise errors are counted from $`T_t`$ for both curves; counted from the temperature at which the measured correlation itself passes through $`p_t`$ (Table 7), they change by 2.2 percentage points for ethanol and by less than 0.2 for every other substance. ¶ With $`f`$ doubled the predicted coexistence branch of argon, methane and neon ends between 0.7 and 5.2 K above the triple point (the crystal’s bulk modulus falls to zero or the branch merges with a second root; Table 9), so no change at $`P_{\mathrm{cap}}`$ can be given.

![**Figure 3.** Melting curves of 18 substances. Black: measured (melting-pressure correlations, Table 2). Blue: predicted from the liquid equation of state and the triple-point enthalpy of fusion, with no melting-curve input. Orange dashed: the liquid-only adiabat rule. The number in each panel is the error of the predicted rise of the melting temperature at the top of the range. † measured correlation fails the consistency screen.](figures/fig3_melting_curves.png)

**Figure 3.** Melting curves of 18 substances. Black: measured (melting-pressure correlations, Table 2). Blue: predicted from the liquid equation of state and the triple-point enthalpy of fusion, with no melting-curve input. Orange dashed: the liquid-only adiabat rule. The number in each panel is the error of the predicted rise of the melting temperature at the top of the range. † measured correlation fails the consistency screen.

Figure 3 and Table 2 compare predicted and measured melting curves for the 18 substances of the primary curve cohort. Because all curves share the triple point, the measure of success is the error in the pressure-induced *rise* $`T_m(P)-T_t`$, not in $`T_m`$ itself. At the top of each measured range, at pressures between 35 and 999 MPa, the closure’s median absolute error in the rise is 9 % (interval 4–16 %; mean 13 %); 8 substances are within 5 % and 13 within 15 %. Without isobutane ($`n=17`$) the median is 8 %. The liquid-only adiabat rule has a median error of 26 % (18–37 %), overestimates the rise for 17 of 18 substances, and is further from the measurement than the closure for 18 of 18 (Wilcoxon $`p`$ = 8×10⁻⁶). Expressed in temperature, the mean deviation of the predicted melting temperature over the whole range has a median of 1.4 % and a maximum of 9.9 %. For class A alone ($`n=12`$) the median rise error is 4 %.

*How much of this is curvature?* The comparison with the adiabat rule mixes two things: the closure starts the curve with a different slope (Section 4.2), and it bends it differently. To separate them, Table 2 adds two curves that start with the closure’s initial slope, Eq. (7), but take no curvature from Eq. (11): a straight line, and the liquid’s adiabat with its rise scaled by the ratio of the two initial slopes. At the top of the measured ranges the straight line has a median error of 38 %, and the closure is closer for 16 of 18 substances (Wilcoxon $`p`$ = 4×10⁻⁵): the curves are not straight, and Eq. (11) bends them the right way. The scaled adiabat, however, has a median error of 11 %, and the closure is closer than it for only 9 of 18 ($`p=0.87`$). Most of the closure’s advantage over the adiabat rule therefore comes from the initial slope; the curvature that Eq. (11) predicts is about as good as the liquid adiabat’s own, not better. The errors at common pressures (Table 11, Appendix H) show the same: the closure’s median error is 8 % at 10 MPa ($`n=18`$), 7 % at 100 MPa ($`n=14`$) and 11 % at 500 MPa ($`n=11`$); the straight line falls behind above 100 MPa (33 % at 500 MPa), while the scaled adiabat stays within a few per cent of the closure at every pressure (8 % at 500 MPa). There the measured rise is counted from the correlation’s own triple point, which removes the offsets of Section 3.3 (up to 0.73 K for ethanol); counted from $`T_t`$ instead, the rise errors at the top of the ranges change by at most 2.2 percentage points (ethanol).

*Crystal degrees of freedom.* Where the predicted curve exists both for halved and for doubled $`f`$, the predicted melting temperature at the top of the range moves by a median of 0.2 % and 0.5 % of the predicted rise, at most 5.8 % (nitrogen); for argon, methane and neon the curve with doubled $`f`$ ends close to the triple point (Section 2.5, Table 2).

The best cases are neon, followed to 4.5 times its triple-point temperature and 993 MPa with a rise error of −1 %, and methane (2.8 $`T_t`$, 996 MPa, −1 %). The worst are n-pentane (+41 %), propylene (+40 %) and isopentane (+18 %), then carbon dioxide (−18 %), nitrogen (+14 %) and argon (−13 %). The propylene correlation consists of two Simon segments, attributed to two solid forms \[45\], that do not join (620 and 716 MPa at 129 K); the comparison runs to the end of the first segment, and at half that range the rise error is +26 %. For isobutane the only measured points are the three behind its correlation \[48\], at 3 to 11 times the pressure limit of its equation of state; against them the rise errors are −12 %, +29 % and +42 %, while the entry in Table 2 compares with the extrapolated part of the correlation. Argon is the best-characterised substance in the set and the one for which the premise of Eq. (5) should hold best, so its error is a measure of the intrinsic accuracy of a *linear* virial–energy line; Fig. 1 shows the curvature of the isochore.

![**Figure 4.** Error of the predicted rise of the melting temperature at the top of each measured range (temperature and pressure of that point in parentheses), for the closure and for the liquid-only adiabat rule. † measured correlation fails the consistency screen.](figures/fig4_shift_errors.png)

**Figure 4.** Error of the predicted rise of the melting temperature at the top of each measured range (temperature and pressure of that point in parentheses), for the closure and for the liquid-only adiabat rule. † measured correlation fails the consistency screen.

### 4.4 Out-of-sample test: benzene and toluene

Neither benzene nor toluene has a melting correlation in the data set. Osugi *et al.* measured their freezing pressures with a free-piston gauge to better than one part in $`10^3`$ \[70\] (the toluene point at 0 °C in the preceding paper of the series \[85\]). Using only the equations of state and the CRC enthalpies of fusion (9.87 and 6.64 kJ/mol), the closure predicts:

|  | measured \[70\] | predicted | error in $`P`$ | error in $`T_m`$ at the measured $`P`$ | error in the rise $`T_m-T_t`$ | adiabat rule, error in the rise |
|----|----|----|----|----|----|----|
| Benzene, 25 °C | 69.3 MPa | 61.0 MPa | -12 % | +0.9 % (+2.6 K) | +13 % | +47 % |
| Toluene, 0 °C | 631.6 MPa | 595.6 MPa | -6 % | +1.9 % (+5.2 K) | +5 % | +14 % |
| Toluene, 25 °C | 843.3 MPa | 770.4 MPa | -9 % | +3.4 % (+10.2 K) | +9 % | +17 % |

For toluene these points lie 95 and 120 K above the triple point and beyond the 500 MPa limit of its equation of state. The predicted melting temperatures at the measured pressures are high by 0.9–3.4 %, which corresponds to an overestimate of the *rise* by 5–13 %; the adiabat rule overestimates it by 14–47 %. The predicted initial slopes are 3.02 MPa/K for benzene and 5.44 MPa/K for toluene; the Simon parameters quoted in Ref. \[70\] (those for benzene taken there from Babb \[2\]) correspond to 3.36 and 5.28 MPa/K.

![**Figure 5.** Out-of-sample test. Black diamonds: free-piston-gauge freezing pressures of Osugi *et al.* (1968) \[70\]. Grey: Simon fits to melting measurements quoted in that paper. Blue: closure prediction. Orange dashed: liquid-only adiabat rule.](figures/fig5_blind_aromatics.png)

**Figure 5.** Out-of-sample test. Black diamonds: free-piston-gauge freezing pressures of Osugi *et al.* (1968) \[70\]. Grey: Simon fits to melting measurements quoted in that paper. Blue: closure prediction. Orange dashed: liquid-only adiabat rule.

### 4.5 Where it does not apply, and where it fails

*Hydrogen.* The residual heat capacity and $`\gamma`$ of liquid hydrogen at its triple point are negative ($`\gamma=−8.2`$): the residual properties of the equation of state are dominated by quantum effects, not by a classical potential-energy landscape. The applicability test rejects it. Neon, which is mildly quantum, passes the test and is predicted within 9 %; the closure’s assumption that kinetic energies cancel between the phases is weakest for the lightest substances.

*Water.* $`\gamma=−0.2`$ at the triple point, reflecting the density anomaly; the test rejects it, and ice Ih is in any case less dense than the liquid (its melting slope is negative, Table 7), which no single-line picture with positive $`\gamma`$ can produce.

*No solution.* For fluorine, and for octafluorocyclobutane and n-dodecane among the substances without melting data, the adiabat cannot be followed with the available equation of state or Eq. (7) has no root below $`1.8\rho_l`$ (for n-dodecane the extrapolated equation of state returns temperatures above $`10^5`$ K). We list these as “no prediction” and do not tune the numerics to recover them.

*Chain molecules.* The underestimate of the slope for the C4 and C5 alkanes at the triple point (ratios 0.83, 0.85, 0.69) and the overestimate of the rise for the two pentanes at high pressure are failures of the closure as it stands, whatever their cause.

### 4.6 Uncertainty budget

*Sensitivity.* The logarithmic sensitivity of the predicted slope to the enthalpy of fusion is small, $`\partial\ln s_{\mathrm{p}}/\partial\ln\Delta H_{\mathrm{fus}}`$ = 0.13 in the median (range −0.08 to 0.52), as Eq. (10) leads one to expect: to first order the slope is a property of the liquid alone. The sensitivity to the two liquid functions is of order one: −1.04 (−1.68 to −0.63) for $`\gamma_{\mathrm{ad}}`$ and 0.83 (0.45 to 1.08) for $`W_{\mathrm{ad}}-W_l`$.

*Assumed input uncertainties.* 2 % for $`\Delta H_{\mathrm{fus}}`$ (Section 3.2). For the liquid, the equations of state claim uncertainties of 1 % (methane), 2 % (cyclohexane) and 1–2 % (ethanol) for heat capacities and 0.03–0.2 % for densities \[51, 86, 87\]. We take 1.5 % for the isochoric heat capacity, 1 % for the thermal pressure coefficient and 1.5 % for $`W_{\mathrm{ad}}-W_l`$ when the reference state is inside the stated range of the equation of state, and twice these values when it is above $`p_{\max}`$. The exponent $`\gamma=(\beta_V-\rho R)/(\rho c_v^{\mathrm{res}})`$ contains two differences. The *residual* heat capacity, the heat capacity of the liquid minus that of the ideal gas, multiplies the relative uncertainty of $`c_v`$ by $`c_v/c_v^{\mathrm{res}}`$, which lies between 1.9 and 8.9 at the reference states (largest for cyclohexane); the thermal pressure coefficient minus its ideal-gas part multiplies that of $`\beta_V`$ by $`\beta_V/(\beta_V-\rho R)`$, between 1.03 and 1.19. Propagated jointly, with uncorrelated input errors, this makes the uncertainty of $`\gamma_{\mathrm{ad}}`$ 7 % in the median and 3–15 % over the set. These are judgements, not statistical estimates, and the factor of two for extrapolation is arbitrary. With them, the propagated standard uncertainty of the predicted slope is 6 % in the median (range 3–20 %; Version 2, which propagated only the heat capacity into $`\gamma_{\mathrm{ad}}`$, gave 6 %). *This figure is conditional on the assumed input uncertainties*: it scales with them, and it depends on correlations between the input errors that the equations of state do not publish. Over the full range of such correlations (Table 12, Appendix I) the median lies between 2 and 8 %.

*A direct test.* CoolProp contains two independently published equations of state for three substances of the test set: neon (the unpublished formulation of Thol *et al.* and that of Katti *et al.* \[88\]), n-pentane (the unpublished formulation of Thol *et al.* and that of Span and Wagner \[89\]) and methanol \[83, 90\]. Solving Eq. (7) with the second one changes the predicted slope by +7.5 % (neon), +0.4 % (n-pentane) and +8.2 % (methanol), while $`\gamma`$ at the triple point changes by +16 %, −8 % and −8 %. The propagated estimates for the three substances are 4 %, 17 % and 4 %: for neon and methanol the observed change is about twice the estimate, outside one propagated standard uncertainty, so the assumed liquid uncertainties are, if anything, too small for older or less constrained equations of state.

*Measured slopes.* The scatter of the independent determinations (Section 3.3) is taken as the standard uncertainty of the measured slopes: 2.8 % for class A and 28 % for class B. For methanol (class U) we take 6 %, the variation of the slope of its correlation within 0.4 K of the triple point.

*What is left.* Figure 6 shows each ratio with its propagated uncertainties. Of the 19 substances, 12 agree within one combined standard uncertainty and 16 within two; for independent Gaussian errors one would expect 13 and 18. The sum of squared normalised deviations is 14.5 for the 12 class-A substances and 29.3 for the 19 of the primary cohort, and a method-of-moments estimate of the additional scatter that must be attributed to the closure is 2.5 % and 5.6 % (4.0 % without isobutane). Like the propagated uncertainty, these estimates are conditional on the assumed input errors: over the range of correlations of Table 12 the scatter attributed to the closure lies between 0 and 8 % for the primary cohort and between 0 and 5 % for class A. Leaving out one family of fluids moves it between 2.6 and 7.0 %, and the r.m.s. logarithmic deviation between 0.09 (without the alkanes) and 0.23 (without the diatomics); leaving out the five substances whose measured slopes come from the constants of Reeves, Scott and Babb \[45\] gives 1.09 and 0.21 (Table 13). With the uncertainties assumed here, then, most of the scatter of class A is of the size expected from the uncertainty of the liquid’s exponent $`\gamma_{\mathrm{ad}}`$ alone, and the comparison with class B is uninformative because the measured slopes are too uncertain. This does not make the closure exact. Argon, the best-characterised substance, is over-predicted by 11 %, which is 2.3 combined standard uncertainties, and deviations of the same sign and size appear for neon, carbon dioxide and ethanol: where the inputs are best known, a model error of about 10 % is visible. The test as a whole cannot resolve a model error much below 5 %.

![**Figure 6.** Ratio of predicted to measured initial slope for every substance of the primary slope cohort, with the provenance class of the measured slope in parentheses. Thick blue bars: propagated standard uncertainty of the prediction (enthalpy of fusion and the two liquid functions). Thin grey bars: combined with the standard uncertainty assigned to the measured slope. The band is ±15 %. † measured correlation fails the consistency screen (off the frame; the value is written out).](figures/fig6_budget.png)

**Figure 6.** Ratio of predicted to measured initial slope for every substance of the primary slope cohort, with the provenance class of the measured slope in parentheses. Thick blue bars: propagated standard uncertainty of the prediction (enthalpy of fusion and the two liquid functions). Thin grey bars: combined with the standard uncertainty assigned to the measured slope. The band is ±15 %. † measured correlation fails the consistency screen (off the frame; the value is written out).

### 4.7 Robustness

*Reference state.* The closure should not depend on which liquid state on the isochore anchors the line. Replacing the adiabat state by the liquid at the crystal’s density *and* temperature (a metastable compressed liquid) gives, for the same 19 substances, a geometric-mean ratio of 1.00 and an r.m.s. logarithmic deviation of 0.29, against 1.02 and 0.21 (0.18 against 0.13 without isobutane). The isochoric lines are therefore straight to within the accuracy we claim and not better.

*Curvature.* Continuing the line quadratically, with the liquid’s own isochoric curvature at the reference state, does not help systematically (Appendix D): it moves 10 of 18 substances closer to the measurement and 8 further away, and it fails badly for oxygen and methanol, where the curvature derived from the equation of state is unreliable. We report it as a negative result.

*Crystal degrees of freedom.* See Sections 2.5 and 4.3.

## 5. Discussion

**What the result says.** For small, rigid, weakly quantum molecules the pressure dependence of melting is, to a useful approximation, written in the liquid. The crystal enters through a single scalar, its energy relative to the liquid, and its density then follows from the liquid’s own virial–energy line. This is a stronger statement than “the melting line is parallel to an isomorph”, which is the first-order limit and is quantitatively poor for molecular substances (bias −17 % in slope, median error 26 % in the rise of $`T_m`$). The improvement comes from taking the density jump between the phases into account, and for the melting curves it comes mostly through the initial slope: the liquid’s adiabat, scaled to the closure’s initial slope, follows the measured curves about as well as the crystal of Eq. (11) does (Section 4.3). Crystal volumes measured without a melting curve put a scale on the remaining error: the closure places the crystal within one or two per cent of its measured volume, and because the volume change is a small difference of two volumes, an error of that size is what limits the predicted slope. For argon and carbon dioxide the measured crystal volumes and the measured slopes agree with each other and not with the closure (Section 4.2).

**Relation to classical rules.** Simon and Glatzel’s equation has two constants per substance; their product $`ac`$ has been identified with the internal pressure of the liquid and with $`\Delta H_{\mathrm{fus}}/\Delta V_{\mathrm{fus}}`$ \[11\]. In the present notation that rule reads $`\Delta H_{\mathrm{fus}}/\Delta V_{\mathrm{fus}}\approx T\beta_V`$, whereas the first-order closure gives $`T\beta_V+K_T/\gamma`$; the second term is not small, since the measured slopes of the substances that pass the screen are 1.6 to 3.4 times $`\beta_V`$. The construction is the liquid-state counterpart of Stacey and Irvine’s: where they apply the Grüneisen relation of the solid to the latent heat, with $`K`$ and $`\gamma_G`$ of the solid, Eq. (8) applies the virial–energy relation of the liquid, uses residual quantities so that the ideal-gas pressure is treated exactly, and keeps the full adiabat instead of the first terms in $`\Delta V/V`$. Equation (12) is Tallon’s relation with the thermal pressure coefficient evaluated in the liquid. Its constant $`R\ln2`$ describes the melting of spherical particles; the closure replaces it by a structure that accommodates rotational melting, which is why carbon dioxide and ethylene are handled where Eq. (12) fails by a factor of two.

**What it does not do.** It does not predict the melting temperature or the enthalpy of fusion. In this data set the residual entropy of the liquid at its triple point ranges from $`−3.2R`$ (neon) and about $`-3.55R`$ (argon, krypton, xenon) to $`−13R`$ (n-dodecane), and the reduced triple-point temperature $`T_t/T_c`$ from 0.21 to 0.71; we found no liquid-state quantity that takes a common value at the triple point. The closure takes $`T_m`$ and $`\Delta H_{\mathrm{fus}}`$ as given and predicts what pressure does next.

**A recipe for a new compound.** (1) Measure $`T_m`$ and $`\Delta H_{\mathrm{fus}}`$ by calorimetry, making sure the enthalpy belongs to the crystal that melts. (2) Obtain a liquid equation of state. (3) Check applicability: $`\gamma>0`$, $`c_v^{\mathrm{res}}>0`$; treat flexible chains and hydrogen-bonded liquids with caution. (4) Trace the configurational adiabat through the liquid at $`T_m`$ and solve Eq. (7) for the crystal density. This gives the volume change on melting and $`dT_m/dP`$. (5) Build Eq. (11) and solve for the melting curve. Table 3 (Appendix A) applies steps 1–4 to 15 substances for which the data set contains no melting correlation and whose reference state requires at most a modest extrapolation of the equation of state. On the evidence of Section 4.2 the predicted slopes should be expected to be right to about 10 % in the typical case and to be too low for chain molecules.

**Limitations.** (i) The primary cohort is 19 substances and is dominated by small molecules, because that is where reference equations of state and melting data coexist; the confidence intervals are correspondingly wide. (ii) The measured side is a set of correlations of unequal quality, not primary data: for six hydrocarbons the triple-point slope is an extrapolation from above 100 MPa (for isobutane it is also inconsistent with the liquid’s own equation of state), for methanol its basis is not established, and for neon it was itself fixed by the Clausius–Clapeyron equation. Independent crystal volumes exist for 12 of the 19 substances, most of them at temperatures below the triple point, so that a comparison at the triple point needs an extrapolation; some are themselves derived from a melting slope or of undocumented method, the two neutron-diffraction values appear to share an offset of the absolute scale, and those of propane disagree among themselves by 3 %, more than the difference between the closure and the correlation that they would have to resolve (Table 10). (iii) Equations of state are used beyond their stated pressure range for 9 of the 19 substances; the evidence that this is not the dominant error is indirect, and the two-equation test shows changes of up to 8 %. (iv) The uncertainties of the liquid functions are assumed, not derived from the covariance of the equations of state, which is not published; the propagated uncertainty and the scatter attributed to the closure are conditional on them and on their unknown correlations (Table 12). (v) Several analysis choices were made after seeing results (Section 3.8). (vi) The enthalpy of fusion must be phase-resolved; a value that includes a neighbouring solid–solid transition, as the handbook value for ethane does, silently corrupts the input. (vii) The claim that Eqs. (7), (10) and (11) and the test are new rests on an automated literature search that no specialist has checked (Section 1). (viii) The accuracy is useful where nothing else is available and is not competitive with a fit where melting data exist. (ix) The linear line is an approximation even for argon, and the obvious correction, the liquid’s own curvature, does not improve it. (x) The curvature of the melting curve predicted by Eq. (11) is no better than that of the liquid’s adiabat scaled to the same initial slope, so the curves test the initial slope more than they test Eq. (11). (xi) The crystal of Eq. (11) is softer than the coexisting liquid in part of the range for krypton and isobutane, and with doubled $`f`$ it becomes unstable close to the triple point for argon, methane and neon. Its thermal expansion at zero pressure is close to the measured one for argon but 1.8 and 3.2 times too large for neon and krypton, and only 0.5 and 0.4 times the measured one for carbon dioxide and propane (Table 10); its elastic properties are compared with crystal data in Ref. \[54\], not here. (xii) Versions 1 and 2 evaluated the measured slopes incorrectly for water and methanol (Section 3.9); the error was found by a review of Version 2, not by our own checks, and the replay now tests the corrected rule.

## 6. Conclusion

For 19 substances from neon to ethanol, placing the crystal on the straight line that its own liquid draws in the virial–energy plane, at the energy fixed by the calorimetric heat of fusion at a known coexistence point, reproduces the initial slope of the melting line with a geometric-mean ratio of 1.02 and an r.m.s. logarithmic deviation of 0.21, without adjustable parameters and without any measurement on the crystal. Most of that deviation is one substance, isobutane, which disagrees by a factor of two with a correlation that fails an independent consistency check; without it the deviation is 0.13, and where the measured slope rests on melting data near the triple point (12 substances) all predictions are within ±15 %. Crystal volumes measured without a melting curve, for 12 of the substances, agree with the predicted ones to a median of 1.1 %; for argon and carbon dioxide they side with the measured slopes, so the residuals of those two slopes are errors of the closure. The predicted melting curves reproduce the rise of the melting temperature at endpoint pressures between 35 and 999 MPa with a median error of 9 %, mostly because their initial slope is right. The idea of a Grüneisen relation for the latent heat and the first-order result are known; the closure equation, its second-order coefficient and the test on reference equations of state are, to our knowledge, new. The result holds best for rare gases, diatomics and small rigid molecules, holds to about 25 % for two alcohols, degrades for chain molecules, and does not apply to hydrogen and water. The claim is specific enough for another laboratory to test: a measurement of the crystal density or of the melting pressure of isobutane near its triple point would decide the largest disagreement (Table 10), and Table 3 gives predictions for substances without melting data.

## Data and code availability

Every number, table and figure in this paper is generated by code. `analysis/build_inputs.py` applies the selection and phase rules and writes the calorimetric inputs; `analysis/hsi.py` is the model; `analysis/run_all.py` treats all substances; `analysis/blind_aromatics.py` and `analysis/consistency.py` produce the out-of-sample and consistency tests; `analysis/volume_evidence.py` computes the closure’s values for the independent volumes of Table 10, which are transcribed in `data/volume_evidence.csv`; `analysis/summary_stats.py` computes every statistic quoted in the text; `analysis/make_tables.py`, `analysis/make_figures.py` and `paper/build.py` assemble the manuscript, in which no number is typed by hand. Inputs are in `data/`, outputs in `results/`, and the software environment is recorded in `requirements.txt`. `anc/verify.py` is an independent implementation that needs only the Python standard library: it evaluates the equations of state term by term from the coefficients in `data/eos_coefficients.json`, recomputes Tables 1 and 2, the bulk moduli at the selected roots, the melting temperatures at 100 and 500 MPa, the out-of-sample points and the closure’s crystal volumes and melting pressures of Table 10 with the results derived from them, re-runs the statistics code on the per-substance results and checks every number quoted in this text; Table 14 lists what it recomputes independently and what it does not. The first version of the paper, its code and its results are kept in `archive/v1/`. The repository is public at <https://github.com/tommac/melting-on-the-liquids-line>; the state that corresponds to this version of the paper (Version 3) carries the tag `v3.0.0`, and `anc/verification-output.txt` is the output of the replay at that state. Version 2 of the paper is certXiv v1 of certxiv:2612.00020, published on 4 December 2026: its code is the commit `d07191abb7050736a3d2ad41380e246b08d5e39d`, tagged `v2.0.0`, and certXiv’s replay of that commit (run `job-d8f21f59e3dd`) completed with every check passed. Version 3 is the revision of that article (certXiv v2). The code is released under the MIT License and the text, figures and tables under CC BY 4.0; data taken from other sources, and their terms, are listed in `NOTICE.md`. The extract of the NIST Chemistry WebBook that `analysis/build_inputs.py` reads is not redistributed; `analysis/nist_webbook_fetch.py` recreates it, and the audited input table derived from it, `data/fusion_inputs.csv`, is in the repository.

## Use of AI tools and author responsibility

The derivations, the analysis code, the audit of the data, the literature search and the text of this paper were produced with an AI system, Claude (Anthropic), run in Claude Code, working at the direction of the author. The author posed the question and directed the work. The derivations, code, data audit and literature search were carried out by the AI system and were not independently re-derived or re-checked by the author. The bibliography was generated from Crossref records, and the statements about prior work on which Section 1 rests were checked by the same system against the text or the abstract of the cited papers, not by a specialist in the field.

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

44. R. Feistel and W. Wagner, ‘A New Equation of State for H2O Ice Ih’, *J. Phys. Chem. Ref. Data* **35**, 1021 (2006); https://doi.org/10.1063/1.2183324.

45. L. E. Reeves, G. J. Scott and S. E. Babb, ‘Melting Curves of Pressure-Transmitting Fluids’, *J. Chem. Phys.* **40**, 3662 (1964); https://doi.org/10.1063/1.1725068.

46. R. D. Goodwin and W. M. Haynes, *Thermophysical properties of propane from 85 to 700 K at pressures to 70 MPa*, NBS Monograph 170 (National Bureau of Standards, 1982); https://doi.org/10.6028/nbs.mono.170.

47. W. M. Haynes and R. D. Goodwin, *Thermophysical properties of normal butane from 135 to 700 K at pressures to 70 MPa*, NBS Monograph 169 (National Bureau of Standards, 1982); https://doi.org/10.6028/nbs.mono.169.

48. R. D. Goodwin, *Isobutane*, NBSIR 79-1612 (National Bureau of Standards, 1979); https://doi.org/10.6028/nbs.ir.79-1612.

49. E. H. Abramson, ‘Melting curves of argon and methane’, *High Press. Res.* **31**, 549 (2011); https://doi.org/10.1080/08957959.2011.629617.

50. R. Prydz and R. D. Goodwin, ‘Experimental melting and vapor pressures of methane’, *J. Chem. Thermodyn.* **4**, 127 (1972); https://doi.org/10.1016/s0021-9614(72)80016-8.

51. U. Setzmann and W. Wagner, ‘A New Equation of State and Tables of Thermodynamic Properties for Methane Covering the Range from the Melting Line to 625 K at Pressures up to 1000 MPa’, *J. Phys. Chem. Ref. Data* **20**, 1061 (1991); https://doi.org/10.1063/1.555898.

52. E. R. Grilly and R. L. Mills, ‘Volume Change on Melting ofN2up to 3500 kg/cm2’, *Phys. Rev.* **105**, 1140 (1957); https://doi.org/10.1103/physrev.105.1140.

53. K. Clusius, U. Piesbergen and E. Varde, ‘Ergebnisse der Tieftemperaturforschung XXXI. Die Schmelzkurven von Kohlendioxyd und Distickstoffoxyd bis 250 Atm. und ihr Volumensprung am Schmelzpunkt’, *Helvetica Chimica Acta* **43**, 1290 (1960); https://doi.org/10.1002/hlca.19600430514.

54. T. Maciejewski, *The Solid in the Liquid* (2026); version 1.0.1, not peer reviewed; the compiled crystal volumes are in data/solid_measurements.json; https://github.com/tommac/the-solid-in-the-liquid/tree/v1.0.1.

55. L. A. Schwalbe, *Equilibrium vacancy concentration measurements in solid argon*, COO-1198-996 (University of Illinois, 1973); thesis; https://www.osti.gov/biblio/4365972.

56. M. S. Anderson, *Experimental equations of state for solid neon, argon, krypton, and xenon*, Iowa State University (1972); Ames Laboratory report IS-T-537; https://www.osti.gov/biblio/4658659.

57. H. E. Maynard-Casely, J. R. Hester and H. E. A. Brand, ‘Re-examining the crystal structure behaviour of nitrogen and methane’, *IUCrJ* **7**, 844 (2020); https://doi.org/10.1107/s2052252520007460.

58. T. P. Mangan, C. G. Salzmann, J. M. C. Plane and B. J. Murray, ‘CO2 ice structure and density under Martian atmospheric conditions’, *Icarus* **294**, 201 (2017); https://doi.org/10.1016/j.icarus.2017.03.012.

59. G. J. H. Nes and A. Vos, ‘Single-crystal structures and electron density distributions of ethane, ethylene and acetylene. III. Single-crystal X-ray structure determination of ethylene at 85 K’, *Acta Crystallographica Section B Structural Crystallography and Crystal Chemistry* **35**, 2593 (1979); https://doi.org/10.1107/s0567740879009961.

60. M. T. Kirchner, D. Das and R. Boese, ‘Cocrystallization with Acetylene: Molecular Complex with Methanol’, *Crystal Growth & Design* **8**, 763 (2008); https://doi.org/10.1021/cg0701877.

61. P. G. Jönsson, ‘Hydrogen bond studies. CXIII. The crystal structure of ethanol at 87 K’, *Acta Crystallographica Section B Structural Crystallography and Crystal Chemistry* **32**, 232 (1976); https://doi.org/10.1107/s0567740876002653.

62. S. Bernès and S. Camargo, ‘Cyclohexane plastic phase I: single-crystal diffraction images and new structural model’, *IUCrData* **8**, x230114 (2023); https://doi.org/10.1107/s2414314623001141.

63. R. Kahn, R. Fourme, D. André and M. Renaud, ‘Crystal structure of cyclohexane I and II’, *Acta Crystallographica Section B Structural Crystallography and Crystal Chemistry* **29**, 131 (1973); https://doi.org/10.1107/s0567740873002074.

64. V. M. Cheng, W. B. Daniels and R. K. Crawford, ‘Melting parameters of methane and nitrogen from 0 to 10 kbar’, *Phys. Rev. B* **11**, 3972 (1975); https://doi.org/10.1103/physrevb.11.3972.

65. A. F. Schuch and R. L. Mills, ‘Crystal Structures of the Three Modifications of Nitrogen 14 and Nitrogen 15 at High Pressure’, *J. Chem. Phys.* **52**, 6000 (1970); https://doi.org/10.1063/1.1672899.

66. V. A. Konstantinov, V. P. Revyakin and V. V. Sagan, ‘Isochoric thermal conductivity of solid n-alkanes: propane C3H8’, *Low Temperature Physics* **35**, 577 (2009); https://doi.org/10.1063/1.3170934.

67. J. W. Stewart and R. I. La Rock, ‘Compression and Densities of Four Solidified Hydrocarbons and Carbon Tetrafluoride at 77°K’, *J. Chem. Phys.* **28**, 425 (1958); https://doi.org/10.1063/1.1744150.

68. R. L. Hudson, P. A. Gerakines, Y. Y. Yarnall and R. T. Coones, ‘Infrared spectra and optical constants of astronomical ices: III. Propane, propylene, and propyne’, *Icarus* **354**, 114033 (2021); https://doi.org/10.1016/j.icarus.2020.114033.

69. A. D. Fortes, C. M. Howard and S. F. Parker, ‘Structure and spectroscopy of propane and propene in the solid state from neutron powder diffraction and inelastic neutron scattering’, *IUCrJ* **13**, 689 (2026); https://doi.org/10.1107/s2052252526007797.

70. J. Osugi, K. Shimizu, K. Yasunami, M. Moritoki and A. Onodera, ‘Liquid-solid transition at high pressure III: benzene, monochlorobenzene and toluene at 25 °C’, *Rev. Phys. Chem. Jpn.* **38**, 90 (1968); http://hdl.handle.net/2433/46921.

71. M. S. Sadaghiani, A. Siahvashi, B. W. E. Norris, S. Z. S. Al Ghafri, A. Arami-Niya and E. F. May, ‘Prediction of solid formation conditions in mixed refrigerants with iso-pentane and methane at high pressures and cryogenic temperatures’, *Energy* **250**, 123789 (2022); https://doi.org/10.1016/j.energy.2022.123789.

72. U. Overhoff, *Development of a new equation of state for the fluid region of propene for temperatures from the melting line to 575 K with pressures to 1000 MPa as well as software for the computation of thermodynamic properties of fluids*, Ruhr-Universität Bochum (2006); in German; title as catalogued.

73. Ch. Tegeler, R. Span and W. Wagner, ‘A New Equation of State for Argon Covering the Fluid Region for Temperatures From the Melting Line to 700 K at Pressures up to 1000 MPa’, *J. Phys. Chem. Ref. Data* **28**, 779 (1999); https://doi.org/10.1063/1.556037.

74. A. Michels and C. Prins, ‘The melting lines of argon, krypton and xenon up to 1500 atm; representation of the results by a law of corresponding states’, *Physica* **28**, 101 (1962); https://doi.org/10.1016/0031-8914(62)90096-4.

75. R. Span, E. W. Lemmon, R. T. Jacobsen, W. Wagner and A. Yokozeki, ‘A Reference Equation of State for the Thermodynamic Properties of Nitrogen for Temperatures from 63.151 to 1000 K and Pressures to 2200 MPa’, *J. Phys. Chem. Ref. Data* **29**, 1361 (2000); https://doi.org/10.1063/1.1349047.

76. S. F. Barreiros, J. C. G. Calado and M. Nunes da Ponte, ‘The melting curve of carbon monoxide’, *J. Chem. Thermodyn.* **14**, 1197 (1982); https://doi.org/10.1016/0021-9614(82)90044-1.

77. B. A. Younglove, ‘Thermophysical properties of fluids. I. Argon, ethylene, parahydrogen, nitrogen, nitrogen trifluoride, and oxygen’, *J. Phys. Chem. Ref. Data* **11, Suppl. 1**, 1 (1982); no DOI.

78. R. Span and W. Wagner, ‘A New Equation of State for Carbon Dioxide Covering the Fluid Region from the Triple-Point Temperature to 1100 K at Pressures up to 800 MPa’, *J. Phys. Chem. Ref. Data* **25**, 1509 (1996); https://doi.org/10.1063/1.555991.

79. S. G. Penoncello, R. T. Jacobsen and A. R. H. Goodwin, ‘A thermodynamic property formulation for cyclohexane’, *Int. J. Thermophys.* **16**, 519 (1995); https://doi.org/10.1007/bf01441918.

80. J. Smukala, R. Span and W. Wagner, ‘New Equation of State for Ethylene Covering the Fluid Region for Temperatures From the Melting Line to 450 K at Pressures up to 300 MPa’, *J. Phys. Chem. Ref. Data* **29**, 1053 (2000); https://doi.org/10.1063/1.1329318.

81. D. Bücker and W. Wagner, ‘A Reference Equation of State for the Thermodynamic Properties of Ethane for Temperatures from the Melting Line to 675 K and Pressures up to 900 MPa’, *J. Phys. Chem. Ref. Data* **35**, 205 (2006); https://doi.org/10.1063/1.1859286.

82. D. Bücker and W. Wagner, ‘Reference Equations of State for the Thermodynamic Properties of Fluid Phase n-Butane and Isobutane’, *J. Phys. Chem. Ref. Data* **35**, 929 (2006); https://doi.org/10.1063/1.1901687.

83. K. M. de Reuck and R. J. B. Craven, *Methanol: International Thermodynamic Tables of the Fluid State, Vol. 12* (Blackwell Scientific Publications, Oxford, 1993).

84. T. F. Sun, J. A. Schouten, N. J. Trappeniers and S. N. Biswas, ‘Accurate Measurement of the Melting Line of Methanol and Ethanol at Pressures up to 270 MPa’, *Ber. Bunsenges. Phys. Chem.* **92**, 652 (1988); https://doi.org/10.1002/bbpc.198800153.

85. J. Osugi, K. Shimizu, K. Yasunami and A. Onodera, ‘Liquid-solid transition at high pressure II: monochlorobenzene and toluene at 0 °C’, *Rev. Phys. Chem. Jpn.* **37**, 10 (1967); no DOI.

86. Y. Zhou, J. Liu, S. G. Penoncello and E. W. Lemmon, ‘An Equation of State for the Thermodynamic Properties of Cyclohexane’, *J. Phys. Chem. Ref. Data* **43**, 043105 (2014); https://doi.org/10.1063/1.4900538.

87. J. A. Schroeder, S. G. Penoncello and J. S. Schroeder, ‘A Fundamental Equation of State for Ethanol’, *J. Phys. Chem. Ref. Data* **43**, 043102 (2014); https://doi.org/10.1063/1.4895394.

88. R. Katti, R. T. Jacobsen, R. B. Stewart and M. Jahangiri, ‘Thermodynamic Properties of Neon for Temperatures from the Triple Point to 700 K at Pressures to 700 MPa’, in *Adv. Cryog. Eng.*, 1189 (Springer US, 1986); https://doi.org/10.1007/978-1-4613-2213-9_132.

89. R. Span and W. Wagner, ‘Equations of State for Technical Applications. II. Results for Nonpolar Fluids’, *Int. J. Thermophys.* **24**, 41 (2003); https://doi.org/10.1023/a:1022310214958.

90. L. Piazza and R. Span, ‘An equation of state for methanol including the association term of SAFT’, *Fluid Phase Equilib.* **349**, 12 (2013); https://doi.org/10.1016/j.fluid.2013.03.024.

91. E. W. Lemmon and R. Span, ‘Short Fundamental Equations of State for 20 Industrial Fluids’, *J. Chem. Eng. Data* **51**, 785 (2006); https://doi.org/10.1021/je050186n.

92. M. Thol, F. H. Dubberke, E. Baumhögger, R. Span and J. Vrabec, ‘Speed of Sound Measurements and a Fundamental Equation of State for Hydrogen Chloride’, *J. Chem. Eng. Data* **63**, 2533 (2018); https://doi.org/10.1021/acs.jced.7b01031.

93. M. Thol, G. Rutkai, A. Köster, M. Kortmann, R. Span and J. Vrabec, ‘Fundamental equation of state for ethylene oxide based on a hybrid dataset’, *Chemical Engineering Science* **121**, 87 (2015); https://doi.org/10.1016/j.ces.2014.07.051.

94. H. Gedanitz, M. J. Davila and E. W. Lemmon, ‘Speed of Sound Measurements and a Fundamental Equation of State for Cyclopentane’, *J. Chem. Eng. Data* **60**, 1331 (2015); https://doi.org/10.1021/je5010164.

95. V. Marx, A. Pruß and W. Wagner, *Neue Zustandsgleichungen für R 12, R 22, R 11 und R 113* (VDI-Verlag, Düsseldorf, 1992); Fortschritt-Berichte VDI, Reihe 19, Nr. 57; cited as given in the bibliography of CoolProp.

96. K. Gao, J. Wu, I. H. Bell, A. H. Harvey and E. W. Lemmon, ‘A Reference Equation of State with an Associating Term for the Thermodynamic Properties of Ammonia’, *J. Phys. Chem. Ref. Data* **52**, 013102 (2023); https://doi.org/10.1063/5.0128269.

97. R. Beckmüller, R. Span, E. W. Lemmon and M. Thol, ‘A Fundamental Equation of State for the Calculation of Thermodynamic Properties ofn-Octane’, *J. Phys. Chem. Ref. Data* **51**, 043103 (2022); https://doi.org/10.1063/5.0104661.

98. M. Thol, G. Rutkai, A. Köster, S. Miroshnichenko, W. Wagner, J. Vrabec and R. Span, ‘Equation of state for 1,2-dichloroethane based on a hybrid data set’, *Mol. Phys.* **115**, 1166 (2016); https://doi.org/10.1080/00268976.2016.1262557.

99. I. S. Aleksandrov, A. A. Gerasimov and B. A. Grigor’ev, ‘Using fundamental equations of state for calculating the thermodynamic properties of normal undecane’, *Thermal Engineering* **58**, 691 (2011); https://doi.org/10.1134/s0040601511080027.

100. M. Thol, E. W. Lemmon and R. Span, ‘Equation of state for benzene for temperatures from the melting line up to 725 K with pressures up to 500 MPa’, *High Temp. High Press.* **41**, 81 (2012); no DOI.

101. R. K. Crawford and W. B. Daniels, ‘Experimental Determination of the P—T Melting Curves of Kr, Ne, and He’, *J. Chem. Phys.* **55**, 5651 (1971); https://doi.org/10.1063/1.1675734.

102. W. H. Hardy, R. K. Crawford and W. B. Daniels, ‘Experimental Determination of the P–T Melting Curve of Argon’, *J. Chem. Phys.* **54**, 1005 (1971); https://doi.org/10.1063/1.1674931.

103. A. G. M. Ferreira and L. Q. Lobo, ‘The fusion curves of xenon, krypton, and argon’, *J. Chem. Thermodyn.* **40**, 618 (2008); https://doi.org/10.1016/j.jct.2007.11.007.

104. R. D. Goodwin, ‘Carbon Monoxide Thermophysical Properties from 68 to 1000 K at Pressures to 100 MPa’, *J. Phys. Chem. Ref. Data* **14**, 849 (1985); https://doi.org/10.1063/1.555742.

105. R. Schmidt and W. Wagner, ‘A new form of the equation of state for pure substances and its application to oxygen’, *Fluid Phase Equilib.* **19**, 175 (1985); https://doi.org/10.1016/0378-3812(85)87016-3.

106. R. B. Stewart, R. T. Jacobsen and W. Wagner, ‘Thermodynamic Properties of Oxygen from the Triple Point to 300 K with Pressures to 80 MPa’, *J. Phys. Chem. Ref. Data* **20**, 917 (1991); https://doi.org/10.1063/1.555897.

107. L. A. Weber, ‘P-V-T, thermodynamic and related properties of oxygen from the triple point to 300 K at pressures to 33 MN/m2’, *J. Res. Natl. Bur. Stand. A* **74A**, 93 (1970); https://doi.org/10.6028/jres.074a.011.

108. K. M. de Reuck, *Fluorine: International Thermodynamic Tables of the Fluid State, Vol. 11* (Blackwell Scientific Publications, Oxford, 1990).

109. R. Prydz and G. C. Straty, *The thermodynamic properties of compressed gaseous and liquid fluorine*, NBS Technical Note 392 (National Bureau of Standards, 1970); https://doi.org/10.6028/nbs.tn.392.

110. A. Siahvashi, S. Z. S. Al-Ghafri, J. H. Oakley, T. J. Hughes, B. F. Graham and E. F. May, ‘Visual Measurements of Solid–Liquid Equilibria and Induction Times for Cyclohexane + Octadecane Mixtures at Pressures to 5 MPa’, *J. Chem. Eng. Data* **62**, 2896 (2017); https://doi.org/10.1021/acs.jced.7b00171.

111. M. Jahangiri, R. T. Jacobsen, R. B. Stewart and R. D. McCarty, ‘Thermodynamic Properties of Ethylene from the Freezing Line to 450 K at Pressures to 260 MPa’, *J. Phys. Chem. Ref. Data* **15**, 593 (1986); https://doi.org/10.1063/1.555753.

112. G. C. Straty and R. Tsumura, ‘Phase transition and melting pressures of solid ethane’, *J. Chem. Phys.* **64**, 859 (1976); https://doi.org/10.1063/1.432236.

113. R. D. Goodwin, *Thermophysical properties of ethane, from 90 to 600 K at pressures to 700 bar*, NBS Technical Note 684 (National Bureau of Standards, 1976); https://doi.org/10.6028/nbs.tn.684.

114. E. W. Lemmon, M. O. McLinden and W. Wagner, ‘Thermodynamic Properties of Propane. III. A Reference Equation of State for Temperatures from the Melting Line to 650 K and Pressures up to 1000 MPa’, *J. Chem. Eng. Data* **54**, 3141 (2009); https://doi.org/10.1021/je900217v.

115. S. H. Gelles, ‘Solidification of n-Pentane at High Hydrostatic Pressure’, *J. Chem. Phys.* **48**, 526 (1968); https://doi.org/10.1063/1.1667972.

116. J. W. Leachman, R. T. Jacobsen, S. G. Penoncello and E. W. Lemmon, ‘Fundamental Equations of State for Parahydrogen, Normal Hydrogen, and Orthohydrogen’, *J. Phys. Chem. Ref. Data* **38**, 721 (2009); https://doi.org/10.1063/1.3160306.

117. F. Datchi, P. Loubeyre and R. LeToullec, ‘Extended and accurate determination of the melting curves of argon, helium, ice(H2O),and hydrogen(H2)’, *Phys. Rev. B* **61**, 6535 (2000); https://doi.org/10.1103/physrevb.61.6535.

118. W. Wagner and A. Pruß, ‘The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance for General and Scientific Use’, *J. Phys. Chem. Ref. Data* **31**, 387 (2002); https://doi.org/10.1063/1.1461829.

119. International Association for the Properties of Water and Steam, *Revised Release on the Pressure along the Melting and Sublimation Curves of Ordinary Water Substance, IAPWS R14-08(2011)* (2011); http://www.iapws.org/relguide/MeltSub.html.

120. K. Clusius, P. Flubacher, U. Piesbergen., K. Schleich and A. Sperandio, ‘Ergebnisse der Tieftemperaturforschung XXVII. Vergleich der Atom- und Schmelzwärmen sowie der Entropien der kondensierten Isotope 20Ne und 22Ne1’, *Zeitschrift für Naturforschung A* **15**, 1 (1960); https://doi.org/10.1515/zna-1960-0102.

121. P. Flubacher, A. J. Leadbetter and J. A. Morrison, ‘A Low Temperature Adiabatic Calorimeter for Condensed Substances. Thermodynamic Properties of Argon’, *Proceedings of the Physical Society* **78**, 1449 (1961); https://doi.org/10.1088/0370-1328/78/6/346.

122. R. H. Beaumont, H. Chihara and J. A. Morrison, ‘Thermodynamic Properties of Krypton. Vibrational and Other Properties of Solid Argon and Solid Krypton’, *Proceedings of the Physical Society* **78**, 1462 (1961); https://doi.org/10.1088/0370-1328/78/6/347.

123. K. Clusius, A. Sperandio and U. Piesbergen, ‘Ergebnisse der Tieftemperaturforschung XXIV. Vergleich der Mol-, Umwandlungs- und Schmelzwärmen sowie der Entropien der kondensierten Isotope 14N2 und 15N2’, *Zeitschrift für Naturforschung A* **14**, 793 (1959); https://doi.org/10.1515/zna-1959-0905.

124. H. M. Roder and L. A. Weber, *ASRDI Oxygen Technology Survey, Volume I: Thermophysical Properties* (National Aeronautics and Space Administration, Washington, D.C., 1972); NASA SP-3071; https://ntrs.nasa.gov/citations/19730005225.

## Appendix A. Predictions

**Table 3.** Predictions for substances without a melting-pressure correlation in the data set: volume change on melting and initial pressure coefficient of the melting temperature. Only substances whose reference liquid state lies inside the stated range of the equation of state (*tier 1*) or less than a factor of two above its pressure limit (*tier 2*) are listed; the 27 substances that would need a longer extrapolation are in `results/triple_point.csv` and are not offered as predictions. Benzene and toluene are tested at high pressure in Section 4.4.

| Substance | tier | $`T_t`$ (K) | $`\Delta H_{\mathrm{fus}}`$ (kJ/mol) | $`\Delta S_{\mathrm{fus}}/R`$ | predicted $`\Delta V/V_l`$ (%) | predicted $`dT_m/dP`$ (K/MPa) | $`p_{\mathrm{ref}}/p_{\max}`$ | equation of state |
|----|----|----|----|----|----|----|----|----|
| Isohexane | 1 | 119.60 | 6.27 | 6.31 | 7.2 | 0.146 | 0.50 | \[91\] |
| Hydrogen chloride | 1 | 159.07 | 2.00 | 1.51 | 8.0 | 0.184 | 0.44 | \[92\] |
| Ethylene oxide | 1 | 160.65 | 5.17 | 3.87 | 8.7 | 0.115 | 0.93 | \[93\] |
| Xenon | 1 | 161.40 | 2.27 | 1.69 | 12.7 | 0.400 | 0.78 | \[91\] |
| Acetone | 1 | 178.50 | 5.77 | 3.89 | 7.6 | 0.150 | 0.69 | \[91\] |
| Cyclopentane | 1 | 179.70 | 0.61 | 0.41 | 1.0 | 0.254 | 0.19 | \[94\] |
| R113 | 1 | 236.93 | 2.47 | 1.25 | 4.0 | 0.426 | 0.77 | \[95\] |
| Toluene | 2 | 178.00 | 6.64 | 4.49 | 7.3 | 0.184 | 1.10 | \[91\] |
| Ammonia | 2 | 195.50 | 5.66 | 3.48 | 14.6 | 0.117 | 1.08 | \[96\] |
| n-Octane | 2 | 216.37 | 20.73 | 11.52 | 17.7 | 0.277 | 1.80 | \[97\] |
| n-Nonane | 2 | 219.70 | 15.47 | 8.47 | 12.8 | 0.300 | 1.29 | \[91\] |
| 1,2-Dichloroethane | 2 | 237.52 | 8.84 | 4.48 | 11.0 | 0.219 | 1.34 | \[98\] |
| n-Undecane | 2 | 247.54 | 22.20 | 10.79 | 11.8 | 0.264 | 1.37 | \[99\] |
| Neopentane | 2 | 256.60 | 3.10 | 1.45 | 8.0 | 0.762 | 1.28 | \[91\] |
| Benzene | 2 | 278.67 | 9.87 | 4.26 | 13.4 | 0.331 | 1.85 | \[100\] |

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
| Neon | unpublished (Thol *et al.*), as distributed with CoolProp \[34\] | 1000 | unpublished (Bell), as distributed with CoolProp \[34\] | two-term polynomial in $`T/T_t-1`$ (unpublished, CoolProp) | leading term fixed by the Clausius–Clapeyron equation from a heat of fusion of 335 J/mol and a solid density of 1.444 g/cm³; independent Simon fits to melting pressures agree within 6 % \[2, 101\] | A | 6.49 \[101\]; 6.74 \[2\] |
| Argon | \[73\] | 1000 | \[73\] | two-term polynomial in $`T/T_t`$ | melting pressures of Hardy et al., 98–273 K (58–1141 MPa), and the triple point; low-pressure sets agree within 2 % \[73, 102\] | A | 3.97 \[101\]; 4.02 \[2\] |
| Krypton | \[91\] | 200 | \[74\] | Simon | 15 melting pressures, 116–157 K (0.6–152 MPa) \[101, 103\] | A | 3.30 \[101\]; 3.44 \[103\] |
| Nitrogen | \[75\] | 2200 | \[75\] | one term in $`T/T_t`$ | melting pressures from 63 K upward (Grilly and Mills; Mills; Cheng et al.), consistent within 0.3 % \[52, 75\] | A | 4.56 \[52\] |
| Carbon monoxide | \[91\] | 100 | \[76\] | Simon | dedicated melting-curve study; an independent Simon fit to 16 points at 1–25 MPa agrees within 0.4 % \[104\] | A | 4.44 \[104\] |
| Oxygen | \[105, 106\] | 80 | \[77\] | Simon | 21 melting pressures at 1.2–16 MPa (54.5–56.2 K) and data at 36–350 MPa \[43, 107\] | A | — |
| Fluorine | \[108\] | 20 | \[108\] | one term in $`T/T_t`$ | 14 melting pressures at 1.3–13.7 MPa (53.6–54.8 K) \[109\] | A | 10.21 \[109\] |
| Methane | \[51\] | 1000 | \[49\] | Simon | fit to diamond-anvil data at 290–700 K; two independent equations based on data at 91–96 K give the same slope within 0.5 % \[50, 51\] | A | 3.90 \[50\]; 3.91 \[51\] |
| Carbon dioxide | \[78\] | 800 | \[78\] | two-term polynomial in $`T/T_t-1`$ | melting pressures at 0.5–24 MPa (217–222 K) and 0.9–284 MPa (217–266 K); stated uncertainty 1.5 % below 225 K \[53, 78\] | A | 4.65 \[53\] |
| Cyclohexane | \[86\] | 250 | \[79\] | Simon | basis of the correlation not established; two independent low-pressure determinations (to 100 MPa and at 1.3–5.3 MPa) are 5–7 % lower \[2, 110\] | A | 1.85 \[2\]; 1.81 \[110\] |
| Ethylene | \[80\] | 300 | \[80\] | one term in $`T/T_t`$, two segments | melting pressures at 1.6–36.6 MPa (104–109 K) and at 0–9.6 MPa \[111\] | A | 7.11 \[111\]; 7.00 \[2\] |
| Ethane | \[81\] | 900 | \[81\] | two-term polynomial in $`T/T_t`$ | 14 melting pressures from near the triple point to 95.5 K (32 MPa) \[112, 113\] | A | 6.17 \[113\]; 6.14 \[2\] |
| Propane | \[114\] | 1000 | \[45\] | Simon | Simon constants of Reeves et al. from measurements at about 200–1000 MPa; temperature uncertainty at least 1 K \[45, 46\] | B | 10.22 \[69\] |
| Propylene | unpublished (Lemmon *et al.*), as distributed with CoolProp \[34\] | 1000 | \[45\] | Simon, two disjoint segments | Simon constants of Reeves et al. (measured to 1000 MPa; two solid forms); re-analyses of the same points give 14–16 MPa/K \[45, 69, 72\] | B | 14.27 \[72\]; 15.70 \[69\] |
| n-Butane | \[82\] | 12 | \[82\] | one term in $`T/T_t`$ (Simon form) | Simon constants of Reeves et al. from measurements at about 200–1000 MPa \[45, 47\] | B | — |
| Isobutane | \[82\] | 35 | \[82\] | one term in $`T/T_t`$, exponent 6.12 | graphical two-constant estimate through three points at 114, 305 and 372 MPa communicated privately; Reeves et al. report a second solid form \[45, 48\] | B † | — |
| Isopentane | \[91\] | 1000 | \[45\] | Simon | Simon constants of Reeves et al. (measured to 1000 MPa); direct measurements at 0.3–13 MPa give a slope 10 % lower \[45, 71\] | B | 7.40 \[71\] |
| n-Pentane | unpublished (Thol *et al.*), as distributed with CoolProp \[34\] | 780 | \[45\] | Simon | Simon constants of Reeves et al.; lowest measured point near 400 MPa \[45, 115\] | B | — |
| Methanol | \[83\] | 800 | \[83\] | three-term polynomial in $`T/T_t-1`$ | basis not established by us; the slope of this form changes by 6 % within 0.4 K of the triple point | U | — |
| Ethanol | \[87\] | 280 | \[84\] | Simon | ultrasonic melting measurements up to 200 MPa (0.1 K, 0.8 MPa) \[84\] | A | — |
| Hydrogen | \[116\] | 2000 | \[117\] | Simon | not examined (substance outside the domain of the theory) | — | — |
| Water | \[118\] | 1000 | \[119\] | polynomial segments | not examined (substance outside the domain of the theory) | — | — |

**Table 5.** Calorimetric input of the test substances and of the two aromatics of Section 4.4: CRC value, the value used, and independent determinations of the same quantity. For organic compounds these are the entries of the NIST Chemistry WebBook \[37\] (number and range); the WebBook has no condensed-phase tables for the elements and small inorganic molecules, for which one independent value from the literature is given. The last columns give the nearest solid–solid transition below the triple point and the outcome of the phase rule of Section 3.2; “none” means that the solid is known to have no such transition at low pressure, a dash that the source consulted lists none.

| Substance | CRC $`\Delta H_{\mathrm{fus}}`$ (kJ/mol) | used (kJ/mol) | independent determinations (kJ/mol) | nearest solid–solid transition below $`T_t`$ | outcome of the phase rule |
|----|----|----|----|----|----|
| Neon | 0.328 | 0.328 | 0.332 \[120\] | none | CRC value kept |
| Argon | 1.180 | 1.180 | 1.190 \[121\] | none | CRC value kept |
| Krypton | 1.640 | 1.640 | 1.640 \[122\] | none | CRC value kept |
| Nitrogen | 0.710 | 0.710 | 0.721 \[123\] | 35.6 K \[41\] | CRC value kept |
| Carbon monoxide | 0.833 | 0.833 | 0.837 \[41\] | 61.5 K \[41\] | CRC value kept |
| Oxygen | 0.440 | 0.440 | 0.445 \[124\] | 43.8 K \[43\] | CRC value kept |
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
| Neon            | 1.09                   | 1.00              | closer  |
| Argon           | 1.11                   | 1.05              | closer  |
| Krypton         | 0.98                   | 0.98              | closer  |
| Nitrogen        | 0.98                   | 0.99              | closer  |
| Carbon monoxide | 0.95                   | 1.01              | closer  |
| Oxygen          | 0.94                   | 12.54             | further |
| Methane         | 1.02                   | 0.93              | further |
| Carbon dioxide  | 1.11                   | 0.99              | closer  |
| Cyclohexane     | 1.00                   | 0.98              | further |
| Ethylene        | 1.02                   | 1.08              | further |
| Ethane          | 1.05                   | 1.07              | further |
| Propane         | 0.87                   | 0.78              | further |
| Propylene       | 0.90                   | 0.95              | closer  |
| n-Butane        | 0.83                   | 0.80              | further |
| Isobutane       | 2.08                   | 2.45              | further |
| Isopentane      | 0.85                   | 0.90              | closer  |
| n-Pentane       | 0.69                   | 0.65              | further |
| Methanol        | 1.23                   | 0.82              | closer  |
| Ethanol         | 1.11                   | 0.98              | closer  |

## Appendix E. Measured slopes of Versions 1–2 and Version 3

**Table 7.** Measured initial slopes of the melting line for all 22 eligible substances: Versions 1–2 (forward difference of the first segment that contains the temperature, between $`1.001\,T_t`$ and $`1.003\,T_t`$) and Version 3 (analytic derivative at $`T_t`$ of the segment whose pressure at $`T_t`$ is closest to $`p_t`$, i.e. of the crystal that coexists with the liquid, taken on the side of $`T_t`$ on which that segment is defined). $`\Delta V/V_l`$ is the volume change on melting that each slope implies through Eq. (1) with the calorimetric enthalpy of fusion. *Closure / measured*: ratio of the closure’s slope, which is the same in all versions, to each measured slope. *Offset*: temperature at which the selected segment itself passes through $`p_t`$, minus $`T_t`$. Slopes in MPa/K.

| Substance | segments | segment used | offset (K) | slope, Versions 1–2 | slope, Version 3 | change (%) | $`\Delta V/V_l`$, Versions 1–2 (%) | $`\Delta V/V_l`$, Version 3 (%) | closure / measured, Versions 1–2 | closure / measured, Version 3 |
|----|----|----|----|----|----|----|----|----|----|----|
| Neon | 1 | 1, above $`T_t`$ | -0.004 | 6.378 | 6.301 | -1.2 | 13.0 | 13.1 | 1.08 | 1.09 |
| Argon | 1 | 1, above $`T_t`$ | 0.000 | 3.990 | 3.985 | -0.1 | 12.5 | 12.5 | 1.11 | 1.11 |
| Krypton | 1 | 1, above $`T_t`$ | -0.023 | 3.325 | 3.321 | -0.1 | 12.4 | 12.5 | 0.97 | 0.98 |
| Nitrogen | 1 | 1, above $`T_t`$ | 0.000 | 4.549 | 4.542 | -0.2 | 7.7 | 7.7 | 0.98 | 0.98 |
| Carbon monoxide | 1 | 1, above $`T_t`$ | -0.022 | 4.433 | 4.423 | -0.2 | 8.4 | 8.4 | 0.94 | 0.95 |
| Oxygen | 1 | 1, above $`T_t`$ | -0.002 | 8.710 | 8.697 | -0.2 | 3.8 | 3.8 | 0.94 | 0.94 |
| Fluorine | 1 | 1, above $`T_t`$ | 0.000 | 10.194 | 10.170 | -0.2 | 4.2 | 4.2 | — | — |
| Methane | 1 | 1, above $`T_t`$ | 0.000 | 3.900 | 3.894 | -0.1 | 7.5 | 7.5 | 1.02 | 1.02 |
| Carbon dioxide | 1 | 1, above $`T_t`$ | 0.000 | 4.696 | 4.676 | -0.4 | 23.7 | 23.8 | 1.11 | 1.11 |
| Cyclohexane | 1 | 1, above $`T_t`$ | 0.000 | 1.936 | 1.934 | -0.1 | 4.7 | 4.7 | 1.00 | 1.00 |
| Ethylene | 2 | 1, above $`T_t`$ | 0.000 | 7.123 | 7.108 | -0.2 | 10.6 | 10.6 | 1.02 | 1.02 |
| Ethane | 1 | 1, above $`T_t`$ | 0.000 | 6.218 | 6.207 | -0.2 | 2.2 | 2.3 | 1.04 | 1.05 |
| Propane | 1 | 1, above $`T_t`$ | 0.000 | 10.777 | 10.771 | -0.1 | 6.3 | 6.3 | 0.87 | 0.87 |
| Propylene | 2 | 1, above $`T_t`$ | 0.000 | 10.288 | 10.251 | -0.4 | 6.1 | 6.1 | 0.90 | 0.90 |
| n-Butane | 1 | 1, above $`T_t`$ | 0.000 | 5.979 | 5.965 | -0.2 | 7.3 | 7.3 | 0.83 | 0.83 |
| Isobutane | 1 | 1, above $`T_t`$ | 0.000 | 2.326 | 2.302 | -1.0 | 21.9 | 22.1 | 2.06 | 2.08 |
| Isopentane | 1 | 1, above $`T_t`$ | -0.150 | 8.235 | 8.225 | -0.1 | 6.1 | 6.1 | 0.85 | 0.85 |
| n-Pentane | 1 | 1, above $`T_t`$ | 0.000 | 7.596 | 7.586 | -0.1 | 8.2 | 8.2 | 0.69 | 0.69 |
| Methanol | 1 | 1, above $`T_t`$ | 0.000 | 5.996 | 5.677 | -5.3 | 8.6 | 9.1 | 1.17 | 1.23 |
| Ethanol | 1 | 1, above $`T_t`$ | -0.730 | 7.371 | 7.347 | -0.3 | 8.3 | 8.3 | 1.11 | 1.11 |
| Hydrogen | 1 | 1, above $`T_t`$ | -12.453 | 3.045 | 3.040 | -0.2 | 10.8 | 10.8 | — | — |
| Water | 4 | 1, below $`T_t`$ (ice Ih) | 0.000 | 11.336 | -13.466 | -218.8 | 10.8 | -9.1 | — | — |

Water: the forward difference of Versions 1–2 differentiated the ice VI segment, which starts at the triple point; the ice Ih segment gives a negative slope that agrees with the Clausius–Clapeyron value from the enthalpy of fusion and the density of ice Ih within 0.1 % (regression check of `anc/verify.py`). Methanol: the correlation is a polynomial in $`T/T_0-1`$ whose slope at $`T_0`$ is $`p_0a_1/T_0`$; the forward difference included the curvature of the higher terms. Hydrogen: the correlation does not pass through the triple point of the equation of state (it gives 23.6 MPa at $`T_t`$); the slope is listed for completeness, and hydrogen is outside the domain of the theory.

**Table 8.** Summary statistics of the slope test with the measured slopes of Versions 1–2 and of Version 3, for the primary cohort and the sensitivity subsets. *Geometric mean*: of predicted / measured; *r.m.s.*: root mean square of its logarithm; *median*: median absolute deviation in per cent; *±15 %*: number within ±15 %. $`n`$ of the two baselines is larger by one because they need no root of Eq. (7) and so include fluorine. Below the table: the standard uncertainty assigned to the measured slopes and the method-of-moments estimate of the scatter attributable to the closure (Section 4.6), with both sets of slopes.

| cohort | prediction | $`n`$ | geometric mean, V1–2 | geometric mean, V3 | r.m.s., V1–2 | r.m.s., V3 | median (%), V1–2 | median (%), V3 | ±15 %, V1–2 | ±15 %, V3 |
|----|----|----|----|----|----|----|----|----|----|----|
| primary cohort | closure, Eq. (7) | 19 | 1.010 | 1.016 | 0.208 | 0.213 | 10.2 | 9.8 | 14 | 14 |
| primary cohort | adiabat rule | 20 | 0.825 | 0.829 | 0.338 | 0.339 | 19.5 | 19.4 | 5 | 5 |
| primary cohort | $`R\ln2`$ rule, Eq. (12) | 20 | 0.770 | 0.774 | 0.712 | 0.709 | 52.1 | 50.6 | 6 | 6 |
| without isobutane | closure, Eq. (7) | 18 | 0.971 | 0.976 | 0.130 | 0.135 | 8.8 | 9.3 | 14 | 14 |
| without isobutane | adiabat rule | 19 | 0.785 | 0.789 | 0.301 | 0.300 | 18.2 | 18.0 | 5 | 5 |
| without isobutane | $`R\ln2`$ rule, Eq. (12) | 19 | 0.749 | 0.753 | 0.728 | 0.724 | 54.3 | 54.2 | 6 | 6 |
| class A | closure, Eq. (7) | 12 | 1.025 | 1.028 | 0.063 | 0.065 | 5.0 | 5.0 | 12 | 12 |
| class A | adiabat rule | 13 | 0.797 | 0.799 | 0.277 | 0.275 | 18.1 | 17.9 | 4 | 4 |
| class A | $`R\ln2`$ rule, Eq. (12) | 13 | 0.995 | 0.997 | 0.622 | 0.621 | 17.1 | 17.3 | 6 | 6 |
| class B | closure, Eq. (7) | 6 | 0.958 | 0.961 | 0.355 | 0.357 | 16.2 | 16.1 | 2 | 2 |
| class B | adiabat rule | 6 | 0.849 | 0.852 | 0.463 | 0.465 | 28.0 | 27.9 | 0 | 0 |
| class B | $`R\ln2`$ rule, Eq. (12) | 6 | 0.475 | 0.477 | 0.879 | 0.878 | 59.6 | 59.5 | 0 | 0 |

Standard uncertainty of the measured slopes, class A: 2.6 % (V1–2), 2.8 % (V3); class B: 27.4 %, 27.6 %. Scatter attributable to the closure, all substances: 4.1 %, 5.6 %; class A: 2.1 %, 2.5 %. Slopes that changed by more than 1 %: isobutane (-1.0 %), methanol (-5.3 %), neon (-1.2 %), and water (sign); every other slope changed by less than 0.4 %.

## Appendix F. Roots of Eq. (7) and the predicted coexistence branches

**Table 9.** Roots of Eq. (7) and the coexistence branches of Eq. (11). *Roots*: every solution of Eq. (7) on the tabulated adiabat (densities up to $`1.8\rho_l`$ or the end given in the next column), as $`\rho_s/\rho_l`$ with the isothermal bulk modulus $`K_T^s=(\partial p/\partial\ln\rho)_T`$ of the crystal of Eq. (11) at $`T_t`$ in parentheses; the first is the selected root. *Residual*: largest $`|F|/RT_t`$ at the roots, where $`F`$ is the difference of the two sides of Eq. (7). $`K_T^l`$: liquid at the triple point. $`p_{\mathrm{ref}}/p_{\max}`$, $`T_{\mathrm{ref}}/T_{\max}`$: reference state of the selected root relative to the limits of the equation of state. *Along the branch*: smallest ratio $`K_T^s/K_T^l`$ of the coexisting phases over the compared range of Table 2, and where the branch was followed to (to three times the compared temperature rise) and why it ends there.

| Substance | roots: $`\rho_s/\rho_l`$ ($`K_T^s`$, GPa) | residual | $`K_T^l`$ (GPa) | $`p_{\mathrm{ref}}/p_{\max}`$ | $`T_{\mathrm{ref}}/T_{\max}`$ | adiabat followed to $`\rho/\rho_l`$ | along the branch: min $`K_T^s/K_T^l`$ | branch followed to: $`P`$ (MPa), $`T/T_t`$ |
|----|----|----|----|----|----|----|----|----|
| Neon | 1.137 (0.49) | 2e-15 | 0.25 | 0.19 | 0.08 | 1.800 | 1.00 | 3355, 9.45, end of tabulated adiabat (numerical) |
| Argon | 1.128 (1.22) | 2e-14 | 0.52 | 0.31 | 0.08 | 1.800 | 1.12 | 5551, 7.09, continues |
| Krypton | 1.146 (0.60) | 2e-14 | 0.59 | 2.64 | 0.36 | 1.800 | 0.63 | 641, 2.37, continues |
| Nitrogen | 1.084 (0.83) | 3e-14 | 0.51 | 0.07 | 0.05 | 1.800 | 1.21 | 4022, 7.06, continues |
| Carbon monoxide | 1.097 (0.72) | \<1e-15 | 0.50 | 1.91 | 0.22 | 1.800 | 1.10 | 294, 1.86, continues |
| Oxygen | 1.042 (1.96); 1.217 (-29.63) | 1e-13 | 1.18 | 1.46 | 0.03 | 1.252 (temperature on the adiabat not found) | 1.47 | 256, 1.48, continues |
| Fluorine | no root | — | — | — | — | 1.015 (temperature on the adiabat not found) | — | — |
| Methane | 1.079 (1.27) | 5e-15 | 0.69 | 0.19 | 0.23 | 1.800 | 1.13 | 4413, 6.44, continues |
| Carbon dioxide | 1.273 (5.25) | \<1e-15 | 0.56 | 1.51 | 0.25 | 1.800 | 1.74 | 5430, 2.37, end of tabulated adiabat (numerical) |
| Cyclohexane | 1.049 (2.35) | 3e-13 | 1.03 | 0.87 | 0.56 | 1.800 | 1.62 | 898, 2.28, continues |
| Ethylene | 1.115 (2.20) | 3e-14 | 1.36 | 1.51 | 0.38 | 1.800 | 1.30 | 147, 1.18, continues |
| Ethane | 1.022 (2.61); 1.619 (-18.69) | 1e-13 | 1.81 | 0.09 | 0.15 | 1.800 | 1.21 | 2845, 4.16, continues |
| Propane | 1.078 (4.70) | 5e-14 | 2.37 | 0.45 | 0.21 | 1.800 | 1.32 | 5141, 3.92, continues |
| Propylene | 1.072 (3.12) | 1e-14 | 2.24 | 0.36 | 0.22 | 1.800 | 1.25 | 1497, 2.40, continues |
| n-Butane | 1.097 (3.09); 1.689 (-42.74) | 2e-13 | 1.79 | 43.91 | 0.41 | 1.800 | — | not compared |
| Isobutane | 1.119 (1.36); 1.500 (-35.65) | 6e-13 | 2.06 | 21.40 | 0.42 | 1.800 | 0.66 | 172, 1.31, continues |
| Isopentane | 1.077 (4.02); 1.609 (-36.90) | 3e-14 | 2.25 | 0.47 | 0.35 | 1.800 | 1.19 | 2812, 3.64, continues |
| n-Pentane | 1.135 (4.15) | 6e-14 | 1.82 | 1.20 | 0.50 | 1.800 | 1.43 | 1878, 2.81, continues |
| Methanol | 1.080 (2.41) | \<1e-15 | 1.93 | 0.36 | 0.34 | 1.617 (gamma not positive) | 1.25 | 6683, 2.20, continues |
| Ethanol | 1.081 (4.00); 1.550 (-124.14) | 2e-13 | 1.93 | 1.41 | 0.33 | 1.800 | 1.05 | 909, 1.60, continues |

## Appendix G. Independent evidence on the volume change

**Table 10.** Independent evidence on the volume change on melting, $`\Delta v`$, and on the molar volume of the crystal, $`v_s`$, in cm³/mol. *Reported*: the published value, or the molar volume converted from it. *From a melting slope?*: whether the value was itself obtained from the slope of a melting curve by Eq. (1). *Closure*: the same quantity for the closure, from Eq. (7) at the triple point or, for a crystal volume elsewhere, for the crystal of Eq. (11) at the state of the measurement (at zero pressure, or on the closure’s own predicted melting line at the stated temperature); *none*: the crystal has no zero-pressure state at that temperature. *Eq. (1)*: the volume change, or the crystal volume at the triple point, that the measured slope of Table 1 implies with the enthalpy of fusion of Table 5. Values marked † were compiled for the second paper of this project \[54\] from the publications cited and are used as given there; where a cell or a fit is quoted, it reproduces the value used within its stated uncertainty. Isobutane: no measurement was found; the last two columns give what the two explanations of its residual predict.

| Substance | quantity, state | reported | method \[source\]; from a melting slope? | closure | closure vs reported (%) | Eq. (1), measured slope |
|----|----|----|----|----|----|----|
| Argon | $`v_s`$ at $`p=0`$, 83.0 K | 24.59 | X-ray lattice parameter, $`a`$ = 5.46612 Å \[55\] †; no | 24.96 | +1.5 | — |
| Argon | $`v_s`$ at $`p=0`$, 77, 60 and 40 K | 24.284, 23.627, 23.035 | zero-pressure volumes of measured isotherms (piston displacement), normalised to X-ray data \[56\] †; no | 24.65, 23.95, 23.30 | +1.5, +1.4, +1.2 | — |
| Krypton | $`v_s`$ at $`p=0`$, 110, 100 and 80 K | 29.686, 29.283, 28.655 | as above \[56\] †; no | 29.09, 27.78, none | -2.0, -5.1, — | — |
| Neon | $`v_s`$ at $`T_t`$ | 13.97 | handbook density 1.444 g/cm³, original measurement not traced; the initial slope of the correlation was fixed from it and 335 J/mol by Eq. (1) (Table 4); the slope derives from it | 14.20 | +1.6 | 14.03 |
| Neon | $`v_s`$ at $`p=0`$, 19.9 and 13.5 K | 13.759, 13.490 | zero-pressure volumes of measured isotherms (piston displacement) \[56\] †; no | 13.66, 13.18 | -0.7, -2.3 | — |
| Nitrogen | $`\Delta v`$ at $`T_t`$ | 2.525 | dilatometry along the melting line to 79 kg/cm², extrapolated to $`T_t`$ \[52\]; no | 2.516 | -0.4 | 2.475 |
| Nitrogen | $`v_s`$ at $`p=0`$, 63.15 K | 29.28 | neutron powder diffraction, 36–64 K; the authors’ fit $`V_{\mathrm{cell}}`$ = 86.5 + 0.170 $`T`$ Å³, $`Z=2`$ \[57\] †; no | 29.79 | +1.7 | — |
| Nitrogen | $`v_s`$ at $`T_t`$ | 29.72 | volume of the liquid less a volume change of 2.50 cm³/mol obtained from the melting slope \[64\] †; **yes** | 29.79 | +0.2 | 29.83 |
| Oxygen | $`\Delta v`$ at $`T_t`$ | 0.80 ± 0.03 | X-ray molar volume of the solid, 23.69 ± 0.05 cm³/mol, extrapolated to $`T_t`$, with the density of the liquid \[43\]; no | 0.99 | +23.5 | 0.93 |
| Oxygen | $`v_s`$ at $`T_t`$ | 23.69 ± 0.05 | the same X-ray value \[43\]; no | 23.51 | -0.8 | 23.57 |
| Methane | $`v_s`$ at $`p=0`$, 80 K | 31.95 | neutron powder diffraction, 22–80 K; the authors’ fit $`V_{\mathrm{cell}}`$ = 200.2 + 0.03 $`T`$ + 0.0015 $`T^2`$ Å³, $`Z=4`$ \[57\] †; no | 32.36 | +1.3 | — |
| Methane | $`v_s`$ at $`T_t`$ | 32.87 | as for nitrogen, 2.66 cm³/mol \[64\] †; **yes** | 32.92 | +0.1 | 32.87 |
| Carbon dioxide | $`\Delta v`$ at $`T_t`$ | 8.05 | listed with the densities of both phases, 1.178 and 1.501 g/cm³, and the authors’ own initial slope; how the solid density was obtained is not stated in the abstract, and the full text was not accessible \[53\]; not stated | 8.00 | -0.6 | 8.91 (8.69 with 8.80 kJ/mol \[40\]) |
| Carbon dioxide | $`v_s`$ at $`p=0`$, 195 and 150 K | 28.11, 27.14 | the authors’ fit $`\rho`$ = 1.72391 − 2.53×10$`^{-4}T`$ − 2.87×10$`^{-6}T^2`$ g/cm³ to their X-ray densities (80–130 K) and literature densities, 80–195 K \[58\] †; no | 29.08, 28.60 | +3.5, +5.4 | — |
| Ethylene | $`v_s`$ at $`p=0`$, 85 K | 37.39 | single-crystal X-ray diffraction, $`Z=2`$ \[59\] †; no | 37.45 | +0.2 | — |
| Methanol | $`v_s`$ at $`p=0`$, 160 K | 32.33 | single-crystal X-ray diffraction, high-temperature ($`\beta`$) phase \[60\] †; no | 32.55 | +0.7 | — |
| Ethanol | $`v_s`$ at $`p=0`$, 87 K | 44.96 | single-crystal X-ray diffraction \[61\] †; no | 45.06 | +0.2 | — |
| Cyclohexane | $`v_s`$ at $`p=0`$, 255 and 195 K | 99.53, 96.09 | X-ray diffraction of the plastic phase I, $`a`$ = 8.712(4) Å \[62\] and 8.61(2) Å \[63\] †; no | 100.46, 98.46 | +0.9, +2.5 | — |
| Propane | $`v_s`$ on the melting line at 88 K; pressure not stated (see below) | 57.6 | sample of known mass in a cell of known volume; 88 K is its onset of melting at constant volume \[66\]; no | 55.60 | -3.5 | — |
| Propane | $`v_s`$ on the melting line at 94 and 102 K | 57.0, 56.4 | the two denser samples, as above; no | 55.12, 54.50 | -3.3, -3.4 | — |
| Propane | $`v_s`$ at $`p=0`$, 76 K | 57.6 | the 88 K sample where the pressure in the cell falls to zero on cooling \[66\]; no | 55.50 | -3.6 | — |
| Propane | $`v_s`$ at $`p=0`$, 67 and 59 K | 57.0, 56.4 | the two denser samples, as above; no | 55.25, 55.04 | -3.1, -2.4 | — |
| Propane | $`v_s`$ at $`T_t`$ | 58.1 | the authors’ estimate; method not stated \[66\]; no | 55.79 | -4.0 | 56.35 |
| Propane | $`v_s`$ at $`p\approx0`$, 77 K | 57.8 | gas condensed into a calibrated flask \[67\], as quoted in Ref. \[66\]; no | 55.53 | -3.9 | — |
| Propane | $`v_s`$ at $`p=0`$, 65 K | 55.33 ± 0.35 | vapour-deposited film, 0.797 ± 0.005 g/cm³; quartz-crystal microbalance and interferometry \[68\]; no | 55.19 | -0.2 | — |
| Propane-d$`_8`$ | $`v_s`$ at $`p=0`$, 80 K | 55.1 | neutron powder diffraction on C$`_3`$D$`_8`$, cell volume 366.015 Å³, $`Z=4`$ \[69\]; no (the closure is for C$`_3`$H$`_8`$) | 55.62 | +0.9 | — |
| Propane | $`v_s`$ at $`T_t`$ | 56.2 | 784.62 kg/m³ from Eq. (1) with a re-digitised initial slope, $`(dT/dP)_0=9.78\times10^{-8}`$ K/Pa, and 3500 J/mol \[69\]; **yes** | 55.79 | -0.7 | 56.35 |
| Isobutane | $`v_s`$ at $`T_t`$ | none found | — | 70.16 (0.828 g/cm³) | — | 61.17 (0.950 g/cm³) |
| Isobutane | melting pressure at $`T_t+2`$ K and $`T_t+5`$ K, MPa | none found below 114 MPa \[48\] | — | 9.6, 23.9 | — | 4.8, 12.9 (the correlation) |

*Propane at 88 K.* The source states no pressure for any sample. At 88 K the melting correlation gives 26.8 MPa, a straight line with the re-digitised initial slope of Ref. \[69\] 25.3 MPa, and the closure’s own melting line 23.6 MPa; between these pressures the volume of the closure’s crystal changes by 0.06 % ($`K_T^s=4.7`$ GPa), so the comparison does not depend on which is used. *Extrapolation to the triple point.* A straight line through the three melting onsets gives 57.8 cm³/mol, one through the three zero-pressure states 58.3 cm³/mol (an expansivity of $`1.2\times10^{-3}`$ K$`^{-1}`$, against $`0.57\times10^{-3}`$ K$`^{-1}`$ for the closure’s crystal), and the 88 K value carried along the closure crystal’s own expansion and compression 57.8 cm³/mol; the authors’ 58.1 cm³/mol lies in this range. Carried to the triple point in the same way, the bulk values (cell and flask) give 57.8–58.1 cm³/mol and the film and diffraction values 55.3–55.9 cm³/mol, against 55.79 for the closure and 56.35 from Eq. (1) with the measured slope.

*Argon and carbon dioxide.* Carried to the triple point along the closure crystal’s own expansion, argon’s X-ray volume at 83.0 K becomes 24.63 cm³/mol, against 25.01 for the closure and 24.66 from Eq. (1) with the measured slope; with this crystal volume Eq. (1) gives 0.99 times the measured slope, against 1.11 for the closure. Carbon dioxide’s density at 195 K, the upper end of the authors’ fit \[58\], carried in the same way, gives 28.37 cm³/mol and the authors’ fit continued to the triple point 28.68, against 29.34 for the closure, 28.44 from Eq. (1) and 29.30 from the volume change of Ref. \[53\]. With the measured slope, Eq. (1) turns the three measured values into enthalpies of fusion of 9.09, 8.78 and 8.15 kJ/mol; the calorimetric value used here is 9.02 kJ/mol. *Neutron diffraction.* The two volumes of Ref. \[57\] lie 1.7 % below the dilatometric value for nitrogen \[52\] and 1.1 % below the Clausius–Clapeyron value for methane \[64\], both carried to the triple point. *Expansion of the closure’s crystal.* Between the two temperatures of one source, the closure’s crystal volume changes 1.08 times as much as the measured one for argon, 1.8 times for neon, 3.2 times for krypton, 0.5 times for carbon dioxide and 0.4 times for propane, so values carried far to the triple point are reliable for argon only. Krypton’s crystal has no zero-pressure state below 87 K: at 80 K its largest pressure is −28 MPa, reached at 1.18 times its triple-point density. For methanol, the same crystal with six degrees of freedom instead of three gives 32.29 cm³/mol at 160 K (-0.1 %).

## Appendix H. Errors at common pressures

**Table 11.** Error of the predicted rise of the melting temperature at common pressures, in per cent, for every substance of the primary curve cohort whose compared range reaches that pressure. The predicted rise is $`T_m(P)-T_t`$; the measured rise is counted from the temperature at which the correlation itself passes through $`p_t`$ (the offset, at most 0.73 K, is in Table 7; at low pressure it would otherwise dominate the error). The last rows give the median absolute error, with the number of substances, for the closure and for the three comparisons of Table 2.

| Substance | 10 MPa | 20 MPa | 50 MPa | 100 MPa | 200 MPa | 500 MPa |
|----|----|----|----|----|----|----|
| Neon | -4 | -2 | -0 | +0 | +1 | -0 |
| Argon | -10 | -10 | -11 | -12 | -12 | -13 |
| Krypton | +2 | +2 | +3 | +3 | — | — |
| Nitrogen | +2 | +2 | +3 | +4 | +6 | +11 |
| Carbon monoxide | +6 | +7 | +9 | — | — | — |
| Oxygen | +5 | +5 | +4 | — | — | — |
| Methane | -2 | -2 | -2 | -2 | -3 | -2 |
| Carbon dioxide | -11 | -11 | -12 | -14 | -15 | -17 |
| Cyclohexane | -1 | -1 | -2 | -2 | -3 | — |
| Ethylene | -2 | -2 | — | — | — | — |
| Ethane | -4 | -4 | -3 | -1 | +0 | +4 |
| Propane | +14 | +14 | +12 | +10 | +7 | -1 |
| Propylene | +12 | +12 | +14 | +17 | +23 | +36 |
| Isobutane | -47 | -43 | — | — | — | — |
| Isopentane | +18 | +17 | +17 | +17 | +16 | +16 |
| n-Pentane | +45 | +45 | +45 | +44 | +43 | +41 |
| Methanol | -12 | -10 | -7 | -4 | -2 | +0 |
| Ethanol | -11 | -11 | -11 | -10 | -8 | — |
| median, closure | 8.2 (18) | 8.5 (18) | 7.6 (16) | 7.2 (14) | 6.8 (13) | 10.7 (11) |
| median, adiabat rule | 23.6 (18) | 23.6 (18) | 22.4 (16) | 24.8 (14) | 28.0 (13) | 26.5 (11) |
| median, straight line, same initial slope | 8.3 (18) | 8.2 (18) | 7.9 (16) | 8.5 (14) | 14.3 (13) | 32.7 (11) |
| median, adiabat shape, same initial slope | 9.8 (18) | 10.6 (18) | 11.3 (16) | 11.6 (14) | 10.2 (13) | 7.6 (11) |

## Appendix I. Sensitivity of the uncertainty budget

**Table 12.** Sensitivity of the uncertainty budget to correlations between the errors of the liquid inputs, which the equations of state do not publish. Rows: correlation coefficient between the errors of $`\beta_V`$ and $`c_v`$, which enter $`\gamma`$ through the difference $`\beta_V-\rho R`$; columns: correlation between the errors of $`\gamma_{\mathrm{ad}}`$ and $`W_{\mathrm{ad}}-W_l`$. Each cell gives the median propagated standard uncertainty of the predicted slope and, after the slash, the method-of-moments estimate of the scatter attributable to the closure for the primary cohort, both in per cent; the assumed input uncertainties are those of Section 4.6.

| $`\rho(\beta_V,c_v)`$ | $`\rho(\gamma,W)=-1.0`$ | $`\rho(\gamma,W)=-0.5`$ | $`\rho(\gamma,W)=+0.0`$ | $`\rho(\gamma,W)=+0.5`$ | $`\rho(\gamma,W)=+1.0`$ |
|----|----|----|----|----|----|
| -1.0 | 8.4 / 0.0 | 7.8 / 2.8 | 7.2 / 4.1 | 6.5 / 5.2 | 5.7 / 6.1 |
| -0.5 | 7.8 / 2.7 | 7.2 / 3.9 | 6.6 / 4.9 | 5.9 / 5.8 | 5.0 / 6.6 |
| +0.0 | 7.1 / 4.0 | 6.6 / 4.8 | 5.9 / 5.6 | 5.2 / 6.4 | 4.1 / 7.1 |
| +0.5 | 6.4 / 5.0 | 5.8 / 5.7 | 5.2 / 6.3 | 4.5 / 6.9 | 3.1 / 7.5 |
| +1.0 | 5.5 / 5.9 | 5.0 / 6.4 | 4.4 / 6.9 | 3.7 / 7.4 | 2.1 / 7.9 |

**Table 13.** Slope statistics of the closure with one family of fluids, or the substances whose measured slopes come from one source, left out of the primary cohort. *Scatter*: method-of-moments estimate of the scatter attributable to the closure (Section 4.6).

| left out | $`n`$ | geometric mean | r.m.s. log. deviation | median (%) | within ±15 % | scatter (%) |
|----|----|----|----|----|----|----|
| none (primary cohort) | 19 | 1.016 | 0.213 | 9.8 | 14 | 5.6 |
| alcohols (ethanol, methanol) | 17 | 0.999 | 0.218 | 8.8 | 13 | 2.6 |
| alkanes (cyclohexane, ethane, isobutane, isopentane, n-butane, n-pentane, propane) | 12 | 1.033 | 0.093 | 7.3 | 11 | 5.6 |
| alkenes (ethylene, propylene) | 17 | 1.023 | 0.224 | 10.8 | 12 | 6.6 |
| diatomics (carbon monoxide, nitrogen, oxygen) | 16 | 1.028 | 0.231 | 10.9 | 11 | 7.0 |
| methane and carbon dioxide (carbon dioxide, methane) | 17 | 1.011 | 0.223 | 9.8 | 12 | 5.9 |
| noble gases (argon, krypton, neon) | 16 | 1.009 | 0.229 | 10.5 | 11 | 5.4 |
| slopes from \[45\] (isopentane, propylene, n-butane, n-pentane, propane) | 14 | 1.095 | 0.212 | 5.6 | 12 | 7.2 |

Leaving out one substance at a time gives geometric means of 0.976–1.038 and r.m.s. logarithmic deviations of 0.135 (without isobutane) to 0.219 (without cyclohexane).

## Appendix J. What the replay recomputes

**Table 14.** Provenance of each result. *Recomputed independently*: by `anc/verify.py` with its own implementation (`anc/purefluid.py`, Python standard library), compared with the committed output of the main analysis. *Shared inputs*: data that both implementations read, so that an error in them would not be detected. *Reused code*: parts of the main analysis that the replay runs as they are. *Judgements*: choices made by us, not computed.

| result | recomputed independently | shared inputs | reused code | judgements |
|----|----|----|----|----|
| liquid properties at the triple point and on the adiabat ($`\gamma`$, $`\beta_V`$, $`K_T`$, $`U`$, $`W`$) | yes: each equation of state evaluated term by term from its coefficients | the coefficients, exported from CoolProp 8.1.0 (`data/eos_coefficients.json`) | none | which equation of state is used for each fluid (the one CoolProp ships) |
| predicted crystal density, volume change and initial slope (Table 1; benzene and toluene) | yes: adiabat by Newton iteration at every density, Eq. (7) by bisection | coefficients; $`\Delta H_{\mathrm{fus}}`$, $`T_t`$, $`p_t`$ (`data/fusion_inputs.csv`) | none | phase rule for $`\Delta H_{\mathrm{fus}}`$ (changes ethane); smallest root selected |
| measured initial slopes (Tables 1, 7) and the consistency screen | yes, with its own selection of the coexisting segment; regression checks for ice Ih and methanol | correlation coefficients (same file); density of ice Ih for the check | none | that CoolProp’s correlations represent the measurements; provenance classes A, B, U (Table 4) |
| predicted melting curves at the top of each measured range; adiabat rule (Table 2) | yes: crystal of Eq. (11), coexistence solved by its own iteration | as above; $`f`$ | none | the range rule (1 GPa, limit of the equation of state, end of the first segment); the rule for $`f`$ |
| bulk moduli of both phases at the selected root (Table 9) | yes | as above | none | — |
| other roots of Eq. (7), bulk moduli along the curves, ends of the branches (Table 9) | no | — | main analysis only | classification of the ends as numerical or physical |
| melting temperatures at common pressures (Table 11) | at 100 and 500 MPa; not at 10, 20, 50 and 200 MPa | as above | main analysis for the other pressures | rise counted from the correlation’s own triple point |
| curves with the closure’s initial slope (Tables 2, 11); effect of $`f`$ (Table 2) | no: computed from recomputed quantities by the statistics code | — | `analysis/summary_stats.py`; main analysis for halved and doubled $`f`$ | the two comparison curves; halving and doubling as the range of $`f`$ |
| out-of-sample points for benzene and toluene (Section 4.4) | yes | the measured points of Ref. \[70\], typed from the paper | none | — |
| summary statistics, bootstrap intervals and tests (all statistics in the text; Tables 8, 11–13) | re-computed by running the same statistics code on the committed per-substance results, whose central values the rows above check | per-substance results; assumed input uncertainties | `analysis/summary_stats.py`, `analysis/make_tables.py` | the cohorts and subsets; the assumed uncertainties; zero correlation as the central case |
| sensitivity coefficients of the uncertainty budget; second equations of state (Section 4.6) | no | — | main analysis (CoolProp) | which liquid functions are perturbed |
| $`\lambda`$ of Eq. (10), exponents $`\Gamma`$, quadratic variant (Appendix D), Eq. (4) identity check | no | — | main analysis | — |
| independent slopes and volumes (Tables 4, 10), isobutane points | not computations: values from the cited sources, typed into `data/`; 20 crystal volumes of Table 10 as compiled for Ref. \[54\] | — | — | which values count as independent; whether a value derives from a melting slope; which compiled values are used (one nitrogen cell left out) |
| closure values of Table 10: crystal of Eq. (11) at zero pressure and on its own melting line, or the absence of a zero-pressure state; melting pressures of isobutane near $`T_t`$; the crystal-volume results of Section 4.2 derived from them (volumes carried to $`T_t`$, Eq. (1) slopes and enthalpies, expansion ratios, the summary over substances) | yes | as above; for carbon dioxide the density fit of Ref. \[58\] | none | carrying measured volumes to $`T_t`$ with the closure crystal’s own expansion and compression, or with the source’s own; the measurement nearest $`T_t`$ as the summary |
| every number in the text | each is checked against the recomputed statistics (`paper/numbers.json`) | — | `paper/build.py` writes the list | — |
