# Third-party material in this repository

The licences in `LICENSE` and `LICENSE-CODE` cover the work of the authors. The files below contain data taken or
derived from other sources, which keep their own terms.

| File | Source | Terms |
|---|---|---|
| `data/eos_coefficients.json`, `data/triple_point_table_raw.csv` (liquid columns) | Coefficients and limits of the published equations of state and melting-pressure correlations, exported from CoolProp 8.1.0 (`analysis/export_eos.py`, `analysis/build_table.py`). The original publication of every equation is cited in Table 4 of the paper. | CoolProp: MIT License, Copyright (c) 2012-2018 Ian H. Bell and other CoolProp developers |
| `data/triple_point_table_raw.csv` (`Tm`, `Hfus` columns), `data/fusion_inputs.csv` (`Tm_crc`, `Hfus_crc`) | Melting points and enthalpies of fusion of the *CRC Handbook of Chemistry and Physics*, read through the `chemicals` package, version 1.5.2. | `chemicals`: MIT License, Copyright (C) 2016-2021 Caleb Bell and contributors. The handbook is the source of the values. |
| The `nist_*` and `ss_*` columns of `data/fusion_inputs.csv` | Values with their literature attributions for the substances of this study, taken on 2 December 2026 from the phase-change pages of the NIST Chemistry WebBook, NIST Standard Reference Database 69 (https://doi.org/10.18434/T4D303). The extract those columns were built from (`data/nist_webbook_phase_change.json`) is not redistributed; `analysis/nist_webbook_fetch.py` recreates it. | Data compilation copyright by the U.S. Secretary of Commerce on behalf of the United States of America. Not covered by this repository's licences. |
| `data/melting_independent.csv`, `data/volume_direct.csv`, `data/volume_evidence.csv`, `data/isobutane_points.csv`, `data/fusion_independent.csv`, `data/melting_sources.csv` | Individual measured values transcribed from the publications named in each row (bibliography keys of `paper/references.bib`). | Facts from the cited publications. |
| `paper/crossref_cache.json`, `paper/references.bib` | Bibliographic records from the Crossref REST API. | Crossref metadata is made available without copyright restrictions. |
| `LICENSE`, `paper/LICENSE-CC-BY-4.0.txt` | Legal code of the Creative Commons Attribution 4.0 International licence, from creativecommons.org. | Creative Commons |
