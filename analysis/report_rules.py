"""Reporting rules shared by analysis/summary_stats.py, analysis/make_tables.py and anc/verify.py (Version 5).

When the crystal's degrees of freedom are halved or doubled, the predicted melting temperature at the top of the compared
range changes.  That change is reported as a number only when the changed crystal is mechanically stable against
uniform compression (K_T^s > 0) from the anchor to the comparison pressure: stable at T_t, the branch reaches the
comparison pressure, and K_T^s stays positive on the way.  Otherwise a label says why there is no number.  Version 4
counted the summary statistics this way but still printed numbers in Table 2 for three branches that are unstable at the
anchor; this module makes the statistics, the tables and the replay use one rule.

A "case" is one record of statistics["v4"]["branches"]["per_case"] (one substance and one value of f), with the keys
KT_anchor_GPa, stable_to_cap, reached_cap, reason, end_above_Tt_K and first_unstable_T.  Pure standard library.
"""

FOLD = "branch merges with another root"
UNSTABLE = "crystal mechanically unstable"


def f_change_reportable(case):
    """True when a change of the predicted melting temperature under this f may be reported as a number."""
    return bool(case) and case.get("KT_anchor_GPa") is not None and case["KT_anchor_GPa"] > 0 and case.get("stable_to_cap") == 1


def f_change_label(case):
    """Why no number is reported for this case (Table 2), or None when one is."""
    if f_change_reportable(case):
        return None
    if not case:
        return "not computed"
    if case["KT_anchor_GPa"] <= 0:
        return "unstable at $T_t$"
    if case.get("reason") == FOLD and not case.get("stable_to_cap"):
        return "fold %.1f K above $T_t$" % case["end_above_Tt_K"]
    if case.get("reason") == UNSTABLE and not case.get("stable_to_cap"):
        return "$K_T^s=0$ %.1f K above $T_t$" % case["end_above_Tt_K"]
    if case.get("first_unstable_T") is not None:
        return "$K_T^s\\le0$ within the range"
    return "ends below $P_{\\mathrm{cap}}$"


def f_change_cell(case, value_pct):
    """Table 2 cell for one change of f: the change in per cent of the predicted rise, or the label."""
    lab = f_change_label(case)
    return ("%+.1f" % value_pct) if lab is None else lab
