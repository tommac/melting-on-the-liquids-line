"""Assemble the public release of "Melting on the Liquid's Line".  Python standard library only.

    python3 paper/make_release.py [OUT_DIR] [--manifest]      default OUT_DIR: release/melting-on-the-liquids-line

Copies the files that belong to this paper, and nothing else, into OUT_DIR:

  * only the paths listed in INCLUDE (work on other papers that shares the working folder is left out);
  * README.md cut at the end of the part about this paper, with a section on licences; requirements.txt
    without packages used only elsewhere;
  * archive/v1/analysis/checks.py is stored as checks.py.txt, because replay services execute every file named
    check*.py or verify*.py and that script needs CoolProp (the release's own replay script is anc/verify.py);
  * LICENSE (CC BY 4.0), LICENSE-CODE (MIT) and CITATION.cff are written from paper/submission.json, which records
    the authors' decisions; without that file they are not written, because they are never guessed;
  * the extract of the NIST Chemistry WebBook is left out unless submission.json says otherwise;
  * NOTICE.md lists the third-party data the repository contains.

The script prints a summary (files, bytes, SHA-256 over the tree) and refuses to write into a non-empty directory
that it did not create itself.  A .git directory inside OUT_DIR is left alone, so the release can be a repository.
"""
import hashlib
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = os.path.abspath(ARGS[0]) if ARGS else os.path.join(ROOT, "release", "melting-on-the-liquids-line")
MARK = ".release-of-melting-on-the-liquids-line"
NIST_EXTRACT = "data/nist_webbook_phase_change.json"

INCLUDE = [
    "analysis/hsi.py", "analysis/build_table.py", "analysis/nist_webbook_fetch.py", "analysis/build_inputs.py",
    "analysis/run_all.py", "analysis/blind_aromatics.py", "analysis/consistency.py", "analysis/export_eos.py",
    "analysis/volume_evidence.py", "analysis/eligibility.py", "analysis/revision4.py", "analysis/literature_checks.py",
    "analysis/report_rules.py", "analysis/revision5.py", "analysis/fresh_run.py",
    "analysis/summary_stats.py", "analysis/make_tables.py", "analysis/make_figures.py",
    "anc",
    "data/triple_point_table_raw.csv", NIST_EXTRACT, "data/fusion_inputs.csv",
    "data/fusion_independent.csv", "data/melting_sources.csv", "data/melting_independent.csv",
    "data/volume_direct.csv", "data/volume_evidence.csv", "data/isobutane_points.csv", "data/eos_coefficients.json",
    "data/isobutane_liquid_haynes.csv", "data/melting_fits.csv", "data/eos_coverage.csv",
    "data/volume_evidence_v5.csv", "data/xenon_melting.csv",
    "results",
    "paper/paper_src.md", "paper/build.py", "paper/make_bib.py", "paper/make_release.py", "paper/numeric.csl", "paper/cite_keys.lua",
    "paper/references.bib", "paper/paper.bib", "paper/bib_extra.json", "paper/bib_manual_extra.bib",
    "paper/crossref_cache.json", "paper/README_head.template.md", "paper/submission.json", "paper/LICENSE-CC-BY-4.0.txt",
    "paper/numbers.json", "paper/paper.md", "paper/paper.html", "paper/paper.tex", "paper/paper.pdf",
    "paper/make_form.py", "paper/certxiv_form.json", "paper/submitted",
    "paper/figures", "paper/web",
    "archive/v1",
]
RENAME = {"archive/v1/analysis/checks.py": "archive/v1/analysis/checks.py.txt"}
SKIP_NAMES = {".DS_Store", "__pycache__"}

MIT = """MIT License

Copyright (c) {year} {holder}

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

README_LICENCE = """
## Licence

Copyright (c) {year} {holder}.

- Text, figures and tables (`paper/`, `results/`, `archive/v1/paper/`, `archive/v1/results/`): Creative Commons
  Attribution 4.0 International, see `LICENSE`.
- Code (`analysis/`, `anc/`, `paper/*.py`, `archive/v1/analysis/`): MIT License, see `LICENSE-CODE`.
- Data taken or derived from other sources keep their own terms, see `NOTICE.md`.
"""

NIST_ROW = {
    True: "| `data/nist_webbook_phase_change.json`, and the `nist_*` and `ss_*` columns of `data/fusion_inputs.csv` | Enthalpies of fusion and of solid-solid transitions with their literature attributions, extracted on 2 December 2026 from the phase-change pages of the NIST Chemistry WebBook, NIST Standard Reference Database 69 (https://doi.org/10.18434/T4D303) by `analysis/nist_webbook_fetch.py`. | Data compilation copyright by the U.S. Secretary of Commerce on behalf of the United States of America; reproduced as a small extract for verification, with attribution. Not covered by this repository's licences. |",
    False: "| The `nist_*` and `ss_*` columns of `data/fusion_inputs.csv` | Values with their literature attributions for the substances of this study, taken on 2 December 2026 from the phase-change pages of the NIST Chemistry WebBook, NIST Standard Reference Database 69 (https://doi.org/10.18434/T4D303). The extract those columns were built from (`data/nist_webbook_phase_change.json`) is not redistributed; `analysis/nist_webbook_fetch.py` recreates it. | Data compilation copyright by the U.S. Secretary of Commerce on behalf of the United States of America. Not covered by this repository's licences. |",
}

NOTICE = """# Third-party material in this repository

The licences in `LICENSE` and `LICENSE-CODE` cover the work of the authors. The files below contain data taken or
derived from other sources, which keep their own terms.

| File | Source | Terms |
|---|---|---|
| `data/eos_coefficients.json`, `data/triple_point_table_raw.csv` (liquid columns) | Coefficients and limits of the published equations of state and melting-pressure correlations, exported from CoolProp 8.1.0 (`analysis/export_eos.py`, `analysis/build_table.py`). The original publication of every equation is cited in Table 4 of the paper. | CoolProp: MIT License, Copyright (c) 2012-2018 Ian H. Bell and other CoolProp developers |
| `data/triple_point_table_raw.csv` (`Tm`, `Hfus` columns), `data/fusion_inputs.csv` (`Tm_crc`, `Hfus_crc`) | Melting points and enthalpies of fusion of the *CRC Handbook of Chemistry and Physics*, read through the `chemicals` package, version 1.5.2. | `chemicals`: MIT License, Copyright (C) 2016-2021 Caleb Bell and contributors. The handbook is the source of the values. |
{nist_row}
| `data/melting_independent.csv`, `data/volume_direct.csv`, `data/volume_evidence.csv`, `data/isobutane_points.csv`, `data/fusion_independent.csv`, `data/melting_sources.csv` | Individual measured values transcribed from the publications named in each row (bibliography keys of `paper/references.bib`). | Facts from the cited publications. |
| `paper/crossref_cache.json`, `paper/references.bib` | Bibliographic records from the Crossref REST API. | Crossref metadata is made available without copyright restrictions. |
| `LICENSE`, `paper/LICENSE-CC-BY-4.0.txt` | Legal code of the Creative Commons Attribution 4.0 International licence, from creativecommons.org. | Creative Commons |
"""

ARCHIVE_NOTE = """# Archive

`v1/` is the first version of the paper, its code and its results as they stood on 2 December 2026, before the
audit of the inputs that led to version 2. It is kept so that every change can be compared; the list of changes is
in the top-level `README.md`. Version 1 was not published.

One file is stored under a different name: `v1/analysis/checks.py` is kept as `v1/analysis/checks.py.txt`, because
replay services run every file called `check*.py` and that script needs CoolProp. Its content is unchanged.
"""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def quote(text):
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def citation_cff(sub, title):
    def people(indent):
        out = []
        for a in sub["authors"]:
            out.append(f'{indent}- family-names: {quote(a["family"])}')
            out.append(f'{indent}  given-names: {quote(a["given"])}')
            if a.get("affiliation"):
                out.append(f'{indent}  affiliation: {quote(a["affiliation"])}')
            if a.get("orcid"):
                out.append(f'{indent}  orcid: {quote("https://orcid.org/" + a["orcid"])}')
        return out
    cff = ["cff-version: 1.2.0", 'message: "If you use this work, please cite the paper."', f"title: {quote(title)}",
           f'version: {quote(sub.get("version", "2.0.0"))}', f'date-released: {quote(sub.get("date", "2026-12-02"))}']
    if sub.get("repository"):
        cff.append(f'repository-code: {quote(sub["repository"])}')
    cff += ["license: CC-BY-4.0", "authors:"] + people("  ")
    if sub.get("doi"):
        cff.append(f'doi: {quote(sub["doi"])}')
    if sub.get("keywords"):
        cff += ["keywords:"] + [f"  - {quote(k)}" for k in sub["keywords"]]
    pub = sub.get("published")                       # where the paper appeared: venue, id, url, date
    cff += ["preferred-citation:", "  type: " + ("article" if pub else "generic"), f"  title: {quote(title)}", "  authors:"]
    cff += people("    ") + [f'  year: {sub.get("year", "2026")}', f'  notes: {quote(sub.get("citation_note", "Preprint"))}']
    if pub:
        cff += [f'  journal: {quote(pub["venue"])}', f'  date-published: {quote(pub["date"])}', f'  url: {quote(pub["url"])}',
                "  identifiers:", "    - type: url", f'      value: {quote(pub["url"])}',
                f'      description: {quote(pub["venue"] + " article " + pub["id"])}']
    elif sub.get("article_url"):
        cff.append(f'  url: {quote(sub["article_url"])}')
    if sub.get("doi"):
        cff.append(f'  doi: {quote(sub["doi"])}')
    return "\n".join(cff) + "\n"


def main():
    sub_path = os.path.join(HERE, "submission.json")
    sub = json.load(open(sub_path, encoding="utf-8")) if os.path.exists(sub_path) else {}
    with_nist = bool(sub.get("include_nist_extract", False))

    if os.path.exists(OUT):
        if os.listdir(OUT) and not os.path.exists(os.path.join(OUT, MARK)):
            sys.exit(f"refusing to write into {OUT}: it is not empty and was not created by this script")
        for name in os.listdir(OUT):
            if name == ".git":
                continue
            p = os.path.join(OUT, name)
            shutil.rmtree(p) if os.path.isdir(p) and not os.path.islink(p) else os.remove(p)
    os.makedirs(OUT, exist_ok=True)
    open(os.path.join(OUT, MARK), "w").write("generated by paper/make_release.py; do not edit by hand\n")

    files, missing = [], []

    def put(rel_src, rel_dst):
        src, dst = os.path.join(ROOT, rel_src), os.path.join(OUT, RENAME.get(rel_dst, rel_dst))
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(src, dst)
        files.append(os.path.relpath(dst, OUT))

    for item in INCLUDE:
        if item == NIST_EXTRACT and not with_nist:
            continue
        src = os.path.join(ROOT, item)
        if os.path.isdir(src):
            for d, dirs, names in os.walk(src):
                dirs[:] = sorted(x for x in dirs if x not in SKIP_NAMES)
                for n in sorted(names):
                    if n in SKIP_NAMES or n.endswith(".pyc"):
                        continue
                    rel = os.path.relpath(os.path.join(d, n), ROOT)
                    put(rel, rel)
        elif os.path.exists(src):
            put(item, item)
        else:
            missing.append(item)

    def write(rel, text):
        p = os.path.join(OUT, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "w", encoding="utf-8").write(text)
        files.append(rel)

    pending = []
    licensed = bool(sub.get("copyright_holder")) and sub.get("code_license", "MIT") == "MIT"
    year = sub.get("year", "2026")

    # README: the part about this paper only (it ends at a rule followed by a new top-level heading), without
    # layout-table rows whose path is not part of the release
    readme = open(os.path.join(ROOT, "README.md"), encoding="utf-8").read()
    cut = readme.find("\n---\n\n# ")
    readme = readme[:cut] if cut >= 0 else readme

    def released(row):
        first = row.split("|")[1].split("`")[1]
        return os.path.exists(os.path.join(OUT, first.rstrip("/")))
    readme = "\n".join(ln for ln in readme.split("\n") if not ln.startswith("| `") or released(ln))
    readme = readme.rstrip("\n") + "\n"
    if licensed:
        readme += README_LICENCE.format(year=year, holder=sub["copyright_holder"])
    write("README.md", readme)

    # requirements: drop packages that are needed only by work outside this release
    req, drop_next = [], False
    for line in open(os.path.join(ROOT, "requirements.txt"), encoding="utf-8").read().splitlines():
        if line.startswith("#") and "only needed for" in line:
            drop_next = True
            continue
        if drop_next and line.strip() and not line.startswith("#"):
            drop_next = False
            continue
        req.append(line)
    write("requirements.txt", "\n".join(req).rstrip("\n") + "\n")
    write(".gitignore", f".venv/\n__pycache__/\n*.pyc\n.DS_Store\n{MARK}\n" + ("" if with_nist else NIST_EXTRACT + "\n"))
    write("NOTICE.md", NOTICE.format(nist_row=NIST_ROW[with_nist]))
    write("archive/README.md", ARCHIVE_NOTE)

    if licensed:
        write("LICENSE", open(os.path.join(HERE, "LICENSE-CC-BY-4.0.txt"), encoding="utf-8").read())
        write("LICENSE-CODE", MIT.format(year=year, holder=sub["copyright_holder"]))
    else:
        pending.append("LICENSE, LICENSE-CODE (paper/submission.json: copyright_holder)")
    if sub.get("authors"):
        src_md = open(os.path.join(HERE, "paper_src.md"), encoding="utf-8").read()
        head = dict(ln.split(": ", 1) for ln in src_md.split("---")[1].strip().split("\n") if ": " in ln)
        title = head["title"].strip('"') + ": " + head["subtitle"].strip('"')
        write("CITATION.cff", citation_cff(sub, title))
    else:
        pending.append("CITATION.cff (paper/submission.json: authors)")

    files.sort()
    tree, total, lines = hashlib.sha256(), 0, []
    for rel in files:
        p = os.path.join(OUT, rel)
        digest, size = sha256(p), os.path.getsize(p)
        total += size
        tree.update(f"{digest}  {rel}\n".encode())
        lines.append(f"{digest}  {size:>9}  {rel}")
    print(f"release written to {OUT}")
    print(f"{len(files)} files, {total/1e6:.1f} MB, tree SHA-256 {tree.hexdigest()}")
    by_dir = {}
    for rel in files:
        top = rel.split("/")[0] if "/" in rel else "."
        by_dir.setdefault(top, [0, 0])
        by_dir[top][0] += 1
        by_dir[top][1] += os.path.getsize(os.path.join(OUT, rel))
    for top in sorted(by_dir):
        print(f"   {top:<10} {by_dir[top][0]:>4} files {by_dir[top][1]/1e3:>9.0f} kB")
    print("NIST WebBook extract:", "included" if with_nist else "left out")
    if missing:
        print("MISSING (listed in INCLUDE but not found):", ", ".join(missing))
    if pending:
        print("NOT WRITTEN, waiting for the authors' decision:", "; ".join(pending))
    risky = [f for f in files if os.path.basename(f).endswith(".py") and os.path.basename(f).startswith(("check", "verify")) and f != "anc/verify.py"]
    if risky:
        print("WARNING: scripts that a replay service would execute besides anc/verify.py:", risky)
    if "--manifest" in sys.argv:
        print("\n".join(lines))


if __name__ == "__main__":
    main()
