"""Collect the values that go into certXiv's submission form.  Python standard library only.

    python3 paper/make_form.py            writes paper/certxiv_form.json

Nothing is typed by hand: the abstract comes from the built manuscript (paper/paper.md), the numbers of the short
summary from results/statistics.json, the statements from paper/submission.json and the reference list from
paper/paper.bib.  The corresponding author's e-mail address is NOT part of this file: the author types it into the
form, together with the verification code.
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

md = open(os.path.join(HERE, "paper.md"), encoding="utf-8").read()
S = json.load(open(os.path.join(ROOT, "results", "statistics.json"), encoding="utf-8"))
sub = json.load(open(os.path.join(HERE, "submission.json"), encoding="utf-8"))
src = open(os.path.join(HERE, "paper_src.md"), encoding="utf-8").read()
head = dict(ln.split(": ", 1) for ln in src.split("---")[1].strip().split("\n") if ": " in ln)

abstract = re.search(r"## Abstract\n\n(.*?)\n\n## ", md, re.S).group(1).strip()
assert "\n" not in abstract, "the abstract is expected to be one paragraph"
abstract = re.sub(r"\$`([^`]*)`\$", lambda m: m.group(1).replace("=", " = "), abstract)     # $`n=12`$ -> n = 12
abstract = re.sub(r"\*([^*]+)\*", r"\1", abstract)                                           # emphasis markers
assert not re.search(r"[*`$\\{}]|@@", abstract), "markup left in the abstract"

sl, cu = S["slope"]["screened"]["closure"], S["curves"]["screened"]
summary = (
    "When a liquid is squeezed its freezing point moves, and how far it moves depends on how much the material shrinks "
    "on freezing, which is hard to measure. This paper tests a way to obtain that shrinkage from properties of the liquid "
    "and the heat of melting alone, with nothing adjusted to fit: for %d substances from neon to ethanol it gets the initial "
    "shift of the melting point right to about %.0f %% in the typical case, and it follows measured melting curves up to "
    "roughly ten thousand atmospheres with a typical error of %.0f %% in the rise of the melting point. It is worse for "
    "chain-like molecules, does not apply to water or liquid hydrogen, and does not predict the melting point itself."
    % (sl["n"], sl["median_abs_pct"], cu["closure_median_abs_pct"]))
assert len(summary) <= 1200, len(summary)

form = {
    "submitter_track": sub["form"]["track"],
    "title": head["title"].strip('"') + ": " + head["subtitle"].strip('"'),
    "authors": ", ".join(f'{a["given"]} {a["family"]}' for a in sub["authors"]),
    "author_affiliation": sub.get("affiliation", ""),
    "author_orcid": sub["authors"][0].get("orcid", ""),
    "primary_category": sub["form"]["subject"],
    "requested_tcb": sub["form"]["tier"],
    "abstract": abstract,
    "plain_summary": summary,
    "keywords": ", ".join(sub["keywords"]),
    "source_repo_url": sub["repository"],
    "doi": "",
    "prior_venue_note": "",
    "bibtex_text": open(os.path.join(HERE, "paper.bib"), encoding="utf-8").read(),
    "ai_models": sub["ai_models"],
    "human_role": sub["human_role"],
    "age_13_confirmed": True,
    "files": {"pdf": "paper.pdf", "source": "paper.tex"},
}
assert "," not in form["ai_models"], "the form splits the AI field at commas"
json.dump(form, open(os.path.join(HERE, "certxiv_form.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
if __name__ == "__main__":
    for k, v in form.items():
        if k != "files":
            v = str(v)
            print(f"{k:18s} {len(v):6d} chars  {v[:110]!r}{'...' if len(v) > 110 else ''}")
