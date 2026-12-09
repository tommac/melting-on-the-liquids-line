"""Eligibility of the independent volume records (data/volume_evidence.csv) and the class of each comparison.

The five rules were written for Version 4, after the Version 3 values were known (they are retrospective), and are
unchanged since.  They are kept in this small module, with no dependencies, so that analysis/volume_evidence.py applies
them and anc/verify.py can test them on deliberately ineligible records; verify.py also applies its own, separately
written copy of the rules to every record and compares the two.
"""

RULES = [
    ("phase", "the crystal that coexists with the liquid at the triple point", lambda e: e["coexisting_phase"] == "yes"),
    ("isotopologue", "natural isotopic composition", lambda e: e["isotopologue"] == "natural"),
    ("preparation", "a bulk sample (single crystal, powder or condensed bulk sample) of traceable origin, not a film",
     lambda e: not any(w in e["preparation"] for w in ("film", "handbook", "estimate", "not stated", "derived from"))),
    ("independence", "not derived from a melting slope or a melting curve, by the stated method", lambda e: e["from_melting_slope"] == "no"),
    ("state", "temperature and pressure of the measured state known (zero or saturation pressure, or the triple point)",
     lambda e: e["p_state"] in ("0", "triple")),
]
NEAR = 0.02     # a state within 2 % of T_t (at zero or saturation pressure) counts as "near the triple point"

COMPARISON_DIRECT = "direct, near the triple point"
COMPARISON_OFF_ANCHOR = "off-anchor"
COMPARISON_DV = "volume change at the triple point"
COMPARISON_NONE = "no volume from the model"


def failed_rules(e):
    """Names of the rules that the record e (a row of data/volume_evidence.csv, as a dict of strings) fails."""
    return [name for name, _, test in RULES if not test(e)]


def comparison_class(quantity, state, T, Tt, has_model_volume):
    """Kind of comparison: a volume change at T_t, a crystal volume near T_t (at T_t, or at zero pressure within NEAR of
    T_t), a crystal volume elsewhere (off-anchor), or none because the crystal of Eq. (11) has no state there."""
    if not has_model_volume:
        return COMPARISON_NONE
    if quantity == "dV":
        return COMPARISON_DV
    if state == "triple" or abs(T / Tt - 1) <= NEAR:
        return COMPARISON_DIRECT
    return COMPARISON_OFF_ANCHOR
