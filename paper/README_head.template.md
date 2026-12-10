# Melting on the Liquid's Line

A link between the heat of fusion, the volume change on melting and the pressure dependence of the melting
point, with no fitted melting-curve parameters, tested on reference equations of state for real substances.

**Read the paper (Version 5):** [paper/paper.pdf](paper/paper.pdf), [paper/paper.md](paper/paper.md) (Markdown),
[paper/paper.html](paper/paper.html) (open in a browser) or [paper/paper.tex](paper/paper.tex) (LaTeX source).
Version 1 is kept in [archive/v1/](archive/v1/).

**Version 2** was published in certXiv on 4 December 2026 as [certxiv:2612.00020](https://certxiv.org/abs/certxiv:2612.00020)
(certXiv v1, not peer reviewed); the tag `v2.0.0` marks its files. **Version 3** (certXiv v2) and **Version 4**
(certXiv v3), both published on 5 December 2026, revised it in response to certXiv's reviews; the tags `v3.0.0` and
`v4.0.0` mark their files. **Version 5** revises Version 4 in response to certXiv's review of that version and is
prepared as certXiv v4; the tag `v5.0.2` marks its files (`v5.0.0` and `v5.0.1` mark earlier builds that were not
submitted; `v5.0.1` differs in one sentence about certXiv's submission form).

## The claim in one paragraph

At a given density, a liquid's virial `W = P/ρ − RT` and its potential energy `U` lie on a nearly straight
line whose slope is the density-scaling exponent `γ`. The closure tested here places the crystal at the melting
point on the continuation of that line. So: take the liquid's equation of state, slide down the line by the
measured enthalpy of fusion, and read off the crystal's density. That gives the volume change on melting, the
slope of the melting line (Clausius–Clapeyron) and, with a crystal free energy built from the same liquid
functions, the whole melting curve. No melting-curve parameter is fitted.

## What the data say

| Test | Result |
|---|---|
| Initial slope of the melting line, all {{slope.all.closure.n}} solved substances (primary cohort) | geometric-mean ratio predicted/measured {{slope.all.closure.gm|.2f}} (95 % interval {{slope.all.closure.gm_ci.0|.2f}}–{{slope.all.closure.gm_ci.1|.2f}}); r.m.s. log deviation {{slope.all.closure.rms_log|.2f}} ({{slope.all.closure.rms_log_ci.0|.2f}}–{{slope.all.closure.rms_log_ci.1|.2f}}); {{slope.all.closure.within15}} of {{slope.all.closure.n}} within ±15 % |
| Same without isobutane, whose published melting correlation implies a decrease in liquid density along coexistence (isobutane alone: ratio {{sub.IsoButane.ratio|.2f}}) | {{slope.screened.closure.gm|.2f}}; {{slope.screened.closure.rms_log|.2f}}; {{slope.screened.closure.within15}} of {{slope.screened.closure.n}} |
| Same, {{slope.class_A.closure.n}} substances whose measured slope rests on data near the triple point (class A) | {{slope.class_A.closure.gm|.2f}}; {{slope.class_A.closure.rms_log|.2f}}; {{slope.class_A.closure.within15}} of {{slope.class_A.closure.n}} |
| Liquid-only "adiabat rule" (first order; known), primary cohort | {{slope.all.adiabat_rule.gm|.2f}}; {{slope.all.adiabat_rule.rms_log|.2f}}; {{slope.all.adiabat_rule.within15}} of {{slope.all.adiabat_rule.n}} |
| Melting curves, {{curves.all.n}} substances (primary cohort), endpoint pressures {{curves.all.Pcap_min_MPa|.0f}}–{{curves.all.Pcap_max_MPa|.0f}} MPa, no melting-curve input | median error of the predicted melting-point rise at the endpoint {{curves.all.closure_median_abs_pct|.0f}} % (interval {{curves.all.closure_median_abs_pct_ci.0|.0f}}–{{curves.all.closure_median_abs_pct_ci.1|.0f}} %); adiabat rule {{curves.all.adiabat_median_abs_pct|.0f}} %; the adiabat's shape scaled to the closure's initial slope {{curves.all.scaled_cap_median_abs_pct|.0f}} %, so most of the gain is the initial slope; {{v5.coverage.n_beyond_cap}} of the {{v5.coverage.n}} endpoints use liquid reference states beyond the software pressure cap |
| Independent crystal volumes (Table 10 of the paper) | {{v5.volume.inventory.n_records}} candidate records, {{v5.volume.inventory.n_eligible}} eligible under rules written after the values were known; at the eligible state nearest the triple point of each of {{v5.volume.nearest.n}} substances, median difference {{v5.volume.nearest.median_abs_pct|.1f}} %, but only {{v5.volume.direct.n}} of these states within 2 % of the triple point; krypton at 80 K is a failed prediction (no zero-pressure crystal); for argon and carbon dioxide the measured crystal volumes side with the measured slopes (predicted crystal {{volume_evidence.crystal.argon.closure_excess_pct|.1f}} and {{volume_evidence.crystal.co2.closure_excess_min_pct|.0f}}–{{volume_evidence.crystal.co2.closure_excess_max_pct|.0f}} % too large); propane's values fall into two groups {{volume_evidence.propane.groups_differ_pct|.0f}} % apart; none found for isobutane |
| Out-of-sample: benzene 25 °C, toluene 0 and 25 °C (Osugi et al. 1968) | predicted rise of the melting point too large by {{blind.rise_min|.0f}}–{{blind.rise_max|.0f}} % at 69–843 MPa (melting temperature high by {{blind.errT_min|.1f}}–{{blind.errT_max|.1f}} %) |
| Propagated input uncertainty of a predicted slope | median {{budget.u_pred_median_pct|.0f}} % with the assumed input uncertainties and no correlation between them; {{budget_correlations.u_pred_median_min_pct|.0f}}–{{budget_correlations.u_pred_median_max_pct|.0f}} % for any correlations between them (−1 to +1); a second published equation of state changes the slope by {{eos_alternatives._summary.min_abs_pct|.1f}}–{{eos_alternatives._summary.max_abs_pct|.0f}} % (3 fluids) |
| Hydrogen, water; fluorine | fail the liquid-derivative screen (γ < 0 at the triple point); no fluorine root found over the searched interval |
| C4–C5 alkanes | slopes underestimated (ratios {{sub.n-Butane.ratio|.2f}}, {{sub.Isopentane.ratio|.2f}}, {{sub.n-Pentane.ratio|.2f}}); rise at high pressure overestimated (up to {{sub.n-Pentane.rise_pct|+.0f}} %) |

## What this is and is not

- Every number above and in the paper is regenerated by the code here from audited public reference data. The text
  of the paper contains placeholders that are filled from `results/statistics.json`; nothing is typed by hand.
- It **builds on established work**. The virial–energy line is isomorph theory (Dyre and co-workers); the idea of a
  Grüneisen relation for the latent heat is Stacey and Irvine's (1977); the first-order result (melting line parallel
  to a liquid adiabat) is known in three forms (isomorph theory, Stevenson 1980, Lindemann–Gilvarry); the assumption
  that crystal and liquid share the same scaling functions was made explicitly by Pedersen et al. (2017). What was
  **not found** in the literature: the closure equation solved for the crystal density from the heat of fusion, the
  second-order coefficient written with the liquid's own derivatives, melting curves from a crystal built on the
  liquid's functions, and a test on reference equations of state for molecular substances. The literature search
  was automated and has **not been checked by a specialist**.
- It does **not** predict melting points or heats of fusion. It takes both as input.
- Typical accuracy is about 10 % in the initial slope for small rigid molecules. It is worse for chain molecules and
  does not apply to hydrogen or water.

## What changed in version 5

This revision answers certXiv's review of version 4 (certXiv v3). The benchmarks are frozen: the same {{slope.all.closure.n}}
initial slopes and {{curves.all.n}} curves, with the same inputs and predictions. The closure's initial slope is closer to the
reference slope than the liquid-only adiabat rule's in {{v5.paired.slope_vs_adiabat.n_closure_better}} of {{v5.paired.slope_vs_adiabat.n}} paired comparisons. Section 3.11 of the paper lists the
changes; in short:

1. **One set of records** behind Tables 2, 10, 16 and 17. Every volume record appears exactly once in Table 10, and a
   change of the curve with halved or doubled f is printed only where the changed branch is stable from the anchor to
   the top of the compared range.
2. **Transport** of volumes to the triple point with the corrected factor |c|·|1−1/q|, separate uncertainty columns,
   and intervals marked conditional where a component is unknown.
3. **Paired differences** against the unscaled and the slope-matched adiabat, by source and by family, and the
   coverage of each curve endpoint: software cap, published range and documented data.
4. **Comparisons outside the benchmarks**: crystal volumes of carbon dioxide (Krupskii et al.), propane at 30 K and
   n-butane at 90 K (Boese et al.); a xenon secant; isobutane near its triple point and at 295 K; n-butane to 69 MPa.
5. **Replay**: the five eligibility rules applied independently, with deliberately ineligible records and an unstable
   branch; the whole analysis run from an empty results directory (`analysis/fresh_run.py`), which found one stale
   output; and a record of the release replay that maps every file of the release by its hash.

## What changed in version 4

This revision addresses the certXiv v2 referee report. The primary benchmarks retain 19 initial slopes and 18 melting curves. The revision corrects the derivation of the solid bulk modulus, checks the derivative at each selected anchor, and reports the finite density and temperature searches used to assess the branches. It adds the 120 K isobutane liquid-state comparison, the methanol comparison with the secondary compilation of the ultrasonic data, and the eligible n-pentane and propylene crystal-volume measurements. Tables 18 and 19 give the per-fluid reference-adiabat limits and paired comparisons within the documented coverage. The manifest and recorded replay identify the exact files and checks for this revision.

## What changed in version 3

Version 3 answers certXiv's review of version 2. One change corrects an error; the others report more of what the
analysis already computed. The paper's Section 3.9 lists them; in short:

1. **Measured slopes corrected.** Both implementations now differentiate the segment of the melting correlation that
   belongs to the crystal coexisting with the liquid at the triple point, at the triple point. Versions 1–2 took a
   forward difference on the first segment, which gave water (ice VI instead of ice Ih) the wrong sign and methanol a
   slope {{benchmark.methanol.change_pct|.1f}} % too high. Old and new slopes are in Tables 7–8 of the paper; the replay checks ice Ih and methanol.
2. **Primary cohorts** are all {{slope.all.closure.n}} solved substances and all {{curves.all.n}} eligible curves; the subsets are sensitivity analyses.
3. **Every root** of the closure equation, with residuals, bulk moduli and the limits of the equations of state; the
   predicted coexistence branches are followed beyond the compared range.
4. **Independent volume evidence** in one table, with what each value rests on (`analysis/volume_evidence.py`): crystal volumes of
   {{volume_evidence.crystal.n_substances}} substances, {{volume_evidence.crystal.n_compiled}} of them as compiled for the project's second paper,
   [The Solid in the Liquid](https://github.com/tommac/the-solid-in-the-liquid) (tag v1.0.1). For argon and carbon dioxide they show
   the residual of the slope to be the closure's error.
5. **Curvature tested**: two curves with the closure's initial slope, errors at common pressures, and the effect of the
   crystal's degrees of freedom.
6. **Uncertainty** propagated jointly, with its sensitivity to correlations, to a second equation of state and to
   leaving out one family or source.
7. **Provenance**: certXiv version, manuscript version, code revision and replay tied together; what the replay
   recomputes is listed claim by claim.

## What changed in version 2 (from version 1)

1. **Inputs audited.** v1 called `chemicals.Hfus` / `chemicals.Tm` without naming a source. For {{inputs.n_joback}} fluids that
   silently returned a Joback group-contribution *estimate* of the enthalpy of fusion, and for most fluids the melting
   point came from another database than the CRC Handbook. Both are now requested explicitly
   (`analysis/build_inputs.py`). Selected substances: {{inputs.n_v1}} → {{inputs.n_selected}} ({{inputs.n_dropped}} dropped, {{inputs.n_added}} added). None of the 18
   substances tested in v1 was affected; the table of predictions was.
2. **Phase rule for the heat of fusion.** The enthalpy must belong to the crystal that coexists with the liquid. All
   selected substances were checked against the NIST Chemistry WebBook; the rule changes one input, ethane
   (2.72 → 0.583 kJ/mol), whose ratio moves from {{sub.Ethane.ratio_crc|.2f}} to {{sub.Ethane.ratio|.2f}}. Elements and small inorganic molecules, which the
   WebBook does not cover, were checked against the literature (`data/fusion_independent.csv`).
3. **Measured side examined.** Each melting correlation is classified by what its triple-point slope rests on
   (`data/melting_sources.csv`), and every measured slope must exceed the liquid's thermal pressure coefficient
   (otherwise the freezing liquid would expand under pressure). Isobutane, newly admitted by change 1, fails this
   screen: its correlation is a two-constant estimate through three points above 114 MPa. Statistics are given with
   and without it, and separately for the hydrocarbons whose slopes are extrapolated from above about 200 MPa.
4. **Uncertainty.** Bootstrap confidence intervals with n stated everywhere, exact paired tests against the
   liquid-only rule, a null model, the sensitivity of each prediction to the heat of fusion and to the two liquid
   functions, a direct test with a second published equation of state for three fluids, and an estimate of the
   closure's intrinsic scatter.
5. **References** regenerated from Crossref records (`paper/make_bib.py`). Several statements about prior work were
   corrected and the novelty claim was narrowed (see above).
6. **Predictions** reduced from 52 to {{predictions.n_listed}}: only substances whose reference state lies within, or less than a factor
   of two above, the pressure limit of the equation of state.
7. **Independent replay.** `anc/verify.py` recomputes both main tables, the out-of-sample points, all statistics and
   every number in the manuscript with the Python standard library alone, using a second implementation
   (`anc/purefluid.py`) that shares no code with the main analysis.
8. The exploratory "curvature" variant was run with a rule fixed in advance and is reported as a negative result.
9. The headline numbers of v1 were: geometric mean {{v1.gm|.2f}}, r.m.s. log deviation {{v1.rms_log|.2f}}, {{v1.within15}} of {{v1.n}} within ±15 %,
   median rise error {{v1.curve_median_abs_pct|.0f}} % ({{v1.curve_n}} curves). The out-of-sample result was quoted in v1 as an error in melting
   *temperature*; the error in the *rise* of the melting point, the measure used everywhere else, is larger.

## Reproduce

Quick check with no dependencies (about 12 s):

```bash
python3 anc/verify.py
```

Full pipeline:

```bash
uv venv --python 3.13 .venv
uv pip install --python .venv/bin/python -r requirements.txt
.venv/bin/python analysis/build_table.py                              # liquid triple-point table for all fluids
.venv/bin/python analysis/nist_webbook_fetch.py                       # NIST WebBook extract (network); not redistributed in the public repository
.venv/bin/python analysis/build_inputs.py                             # audited calorimetric inputs and substance selection
PYTHONPATH=analysis .venv/bin/python analysis/run_all.py              # closure, sensitivities, melting curves
PYTHONPATH=analysis .venv/bin/python analysis/volume_evidence.py      # closure against independent crystal volumes (Table 10)
PYTHONPATH=analysis .venv/bin/python analysis/blind_aromatics.py      # benzene / toluene out-of-sample points
PYTHONPATH=analysis .venv/bin/python analysis/consistency.py          # Clausius-Clapeyron check, second-order formula
.venv/bin/python analysis/export_eos.py                               # coefficients for the dependency-free replay
PYTHONPATH=analysis .venv/bin/python analysis/revision4.py            # checks added in Version 4 (Tables 15, 16, 18)
PYTHONPATH=analysis .venv/bin/python analysis/literature_checks.py    # literature checks of Version 4
PYTHONPATH=analysis .venv/bin/python analysis/revision5.py            # comparisons added in Version 5 (Table 22)
PYTHONPATH=analysis .venv/bin/python analysis/summary_stats.py        # results/statistics.json
PYTHONPATH=analysis .venv/bin/python analysis/make_tables.py          # results/tables.md
PYTHONPATH=analysis .venv/bin/python analysis/make_figures.py         # paper/figures (light and dark)
.venv/bin/python paper/make_bib.py                                    # references.bib from Crossref (network; its output is kept)
.venv/bin/python paper/build.py                                       # paper.md, paper.html, paper.tex, paper.pdf (pandoc, tectonic)
```

The steps from `run_all.py` to `make_tables.py` can also be run in one go, from an empty results directory, with every
output compared byte for byte with the committed file (a few minutes; the record is written to `anc/fresh-run-<version>.json`):

```bash
.venv/bin/python analysis/fresh_run.py
```

## Layout

| Path | Contents |
|---|---|
| `analysis/hsi.py` | The model: liquid wrapper, configurational adiabat, closure Eq. (7), crystal free energy Eq. (11), melting-curve solver |
| `analysis/build_inputs.py` | Selection rule, phase rule and audit of the enthalpies of fusion → `data/fusion_inputs.csv` |
| `analysis/run_all.py` | Applies the closure to every selected fluid → `results/triple_point.csv`, `results/melting_curves.json`, `results/eos_alternatives.json`, and (version 3) `results/closure_roots.json`, `results/curve_diagnostics.json`, `results/common_pressures.json` |
| `analysis/blind_aromatics.py` | Out-of-sample test against Osugi et al. (1968) |
| `analysis/volume_evidence.py` | The closure's crystal at the states of independent volume measurements (`data/volume_evidence.csv`; the records added in Version 5 in `data/volume_evidence_v5.csv`) → `results/volume_evidence.json` |
| `analysis/eligibility.py` | The five eligibility rules for the volume records and the comparison classes |
| `analysis/revision4.py`, `analysis/report_rules.py` | Checks added in Version 4 (roots, branches, coverage) and the rule for reporting a change of $f$ |
| `analysis/revision5.py` | Comparisons added in Version 5: isobutane near its triple point and at 295 K, n-butane to 69 MPa, xenon, carbon dioxide → `results/revision5.json` |
| `analysis/fresh_run.py` | The whole analysis from an empty results directory, compared with the committed results |
| `analysis/consistency.py` | Clausius–Clapeyron self-consistency, second-order formula (replaces `checks.py` of v1) |
| `analysis/summary_stats.py` | All statistics, confidence intervals and the uncertainty budget → `results/statistics.json` |
| `analysis/make_tables.py`, `analysis/make_figures.py` | Tables and figures of the paper |
| `anc/verify.py`, `anc/purefluid.py` | Independent replay with the standard library only |
| `data/` | Inputs: liquid triple-point table (CoolProp), audited enthalpies of fusion, provenance of the melting correlations, equation-of-state coefficients |
| `results/` | Machine-readable outputs behind every table and figure |
| `paper/` | Manuscript source (`paper_src.md`), build script, reference list, assembled outputs, figures |
| `paper/make_release.py` | Assembles the public release: the files of this paper only, with licence and attribution files |
| `archive/v1/` | The first version of the paper, its results and scripts |

## Data sources

- Liquid equations of state and melting-pressure correlations: CoolProp 8.1.0; the original publications are cited in
  Table 4 of the paper.
- Enthalpies of fusion: *CRC Handbook of Chemistry and Physics*, via `chemicals` 1.5.2; checked against the NIST
  Chemistry WebBook (SRD 69) and, for elements and small inorganic molecules, the sources in `data/fusion_independent.csv`.
- Benzene/toluene freezing pressures: J. Osugi et al., *Rev. Phys. Chem. Japan* **38**, 90 (1968).
