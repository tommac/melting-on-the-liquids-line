"""Collect the values that go into certXiv's submission form.  Python standard library only.

    python3 paper/make_form.py            writes paper/certxiv_form.json

Nothing is typed by hand: the abstract and the plain-language summary are taken from the built manuscript
(paper/paper.md), the statements from paper/submission.json and the reference list from paper/paper.bib.  Version 4:
the summary is the manuscript's own section "In plain language", whose numbers are those of the primary cohorts, so
that the form and the paper cannot disagree; anc/verify.py compares them.  The corresponding author's e-mail address
is NOT part of this file: the author types it into the form, together with the verification code.
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SUMMARY_MAX = 1200                     # certXiv's limit for the plain-language summary


def plain_text(par):
    """Markdown paragraph of paper.md -> the plain text the form takes (math and emphasis markers removed)."""
    par = re.sub(r"\$`([^`]*)`\$", lambda m: m.group(1).replace("=", " = "), par)     # $`n=12`$ -> n = 12
    par = re.sub(r"\*([^*]+)\*", r"\1", par)                                           # emphasis markers
    return " ".join(par.split())


def section(md, title):
    m = re.search(r"## " + re.escape(title) + r"\n\n(.*?)\n\n## ", md, re.S)
    if not m:
        raise SystemExit(f"section {title!r} not found in paper.md")
    par = m.group(1).strip()
    assert "\n\n" not in par, f"the section {title!r} is expected to be one paragraph"
    return par


def rendered_abstract(md):
    a = plain_text(section(md, "Abstract"))
    assert not re.search(r"[*`$\\{}]|@@", a), "markup left in the abstract"
    return a


def rendered_summary(md):
    s = plain_text(section(md, "In plain language"))
    assert not re.search(r"[*`$\\{}]|@@", s), "markup left in the plain-language summary"
    assert len(s) <= SUMMARY_MAX, f"plain-language summary has {len(s)} characters, the form allows {SUMMARY_MAX}"
    return s


def front_matter(src):
    return dict(ln.split(": ", 1) for ln in src.split("---")[1].strip().split("\n") if ": " in ln)


def build_form():
    md = open(os.path.join(HERE, "paper.md"), encoding="utf-8").read()
    sub = json.load(open(os.path.join(HERE, "submission.json"), encoding="utf-8"))
    head = front_matter(open(os.path.join(HERE, "paper_src.md"), encoding="utf-8").read())
    form = {
        "submitter_track": sub["form"]["track"],
        "title": head["title"].strip('"') + ": " + head["subtitle"].strip('"'),
        "authors": ", ".join(f'{a["given"]} {a["family"]}' for a in sub["authors"]),
        "author_affiliation": sub.get("affiliation", ""),
        "author_orcid": sub["authors"][0].get("orcid", ""),
        "primary_category": sub["form"]["subject"],
        "requested_tcb": sub["form"]["tier"],
        "abstract": rendered_abstract(md),
        "plain_summary": rendered_summary(md),
        "keywords": ", ".join(sub["keywords"]),
        "source_repo_url": sub["repository"],
        "doi": "",
        "prior_venue_note": "",
        "bibtex_text": open(os.path.join(HERE, "paper.bib"), encoding="utf-8").read(),
        "ai_models": sub["ai_models"],
        "human_role": sub["human_role"],
        "age_13_confirmed": True,
        "manuscript_version": head["version"].strip('"'),
        "files": {"pdf": "paper.pdf", "source": "paper.tex"},
    }
    # The form splits the AI field at commas into a list of models: one entry per model, each starting with its name.
    models_ = [m_.strip() for m_ in form["ai_models"].split(",")]
    assert all(re.match(r"^[A-Z][\w.-]*( [\w.-]+)* \([A-Z][A-Za-z]+\)", m_) for m_ in models_), \
        "the form splits the AI field at commas: one entry per model, each starting with the model's name, e.g. 'Claude (Anthropic): ...'"
    return form


if __name__ == "__main__":
    form = build_form()
    json.dump(form, open(os.path.join(HERE, "certxiv_form.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k, v in form.items():
        if k != "files":
            v = str(v)
            print(f"{k:18s} {len(v):6d} chars  {v[:110]!r}{'...' if len(v) > 110 else ''}")
