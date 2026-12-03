"""Fetch the phase-change tables of the NIST Chemistry WebBook (SRD 69) for every substance of the study
and store a minimal extract (fusion and solid-solid transition entries) in data/nist_webbook_phase_change.json.

Needs network access.  It is NOT part of the offline reproduction chain: the extract it writes is committed, and
every later step reads that file.  Run from the repository root:

    .venv/bin/python analysis/nist_webbook_fetch.py            # fetch what is missing in the cache
    .venv/bin/python analysis/nist_webbook_fetch.py --parse    # re-parse cached pages only

Pages are cached in a directory outside the repository (default: $TMPDIR/nist_webbook_cache) so that the
WebBook is queried once per substance, slowly.
"""
from __future__ import annotations

import csv
import html
import json
import os
import re
import sys
import tempfile
import time
import urllib.request

URL = "https://webbook.nist.gov/cgi/cbook.cgi?ID=C{cas}&Mask=4&Units=SI"
CACHE = os.environ.get("NIST_CACHE", os.path.join(tempfile.gettempdir(), "nist_webbook_cache"))
OUT = "data/nist_webbook_phase_change.json"
KEEP = ("Enthalpy of fusion", "Entropy of fusion", "Enthalpy of phase transition", "Entropy of phase transition",
        "Temperature of phase transition")


def substances():
    """Every fluid of the raw table that has a CAS number (mixtures and ortho/para species are skipped)."""
    out = []
    for r in csv.DictReader(open("data/triple_point_table_raw.csv")):
        if re.fullmatch(r"\d+-\d\d-\d", r["cas"]):
            out.append((r["name"], r["cas"]))
    return out


def fetch(cas: str) -> str:
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"C{cas.replace('-', '')}.html")
    if os.path.exists(path) and os.path.getsize(path) > 2000:
        return open(path, encoding="utf-8", errors="replace").read()
    req = urllib.request.Request(URL.format(cas=cas.replace("-", "")), headers={"User-Agent": "Mozilla/5.0 (phase-change data check)"})
    for attempt in range(4):                          # the server answers 504 now and then
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                text = fh.read().decode("utf-8", errors="replace")
            break
        except Exception:                             # noqa: BLE001
            if attempt == 3:
                raise
            time.sleep(8.0)
    open(path, "w", encoding="utf-8").write(text)
    time.sleep(2.0)                                   # be gentle with the server
    return text


def clean(cell: str) -> str:
    cell = re.sub(r"<sup>(.*?)</sup>", r"^\1", cell, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", cell))).strip()


def parse(text: str) -> dict:
    rec = {"title": "", "tables": {}, "points": {}}
    m = re.search(r"<title>(.*?)</title>", text, re.S)
    if m:
        rec["title"] = clean(m.group(1))
    for m in re.finditer(r'<table[^>]*aria-label="([^"]*)"[^>]*>(.*?)</table>', text, re.S):
        label, body = m.group(1), m.group(2)
        rows = []
        for row in re.findall(r"<tr[^>]*>(.*?)</tr>", body, re.S):
            cells = [clean(c) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S)]
            if cells:
                rows.append(cells)
        if label == "One dimensional data":
            for cells in rows:
                if cells[0] in ("Tfus", "Ttriple", "Ptriple") and len(cells) >= 5:
                    rec["points"].setdefault(cells[0], []).append(
                        dict(value=cells[1], units=cells[2], reference=cells[4], comment=cells[5] if len(cells) > 5 else ""))
        elif label in KEEP and rows:
            head, data = rows[0], rows[1:]
            rec["tables"].setdefault(label, []).extend(dict(zip(head, cells)) for cells in data)
    return rec


def main():
    parse_only = "--parse" in sys.argv
    out = {"_source": "NIST Chemistry WebBook, NIST Standard Reference Database Number 69, phase change data pages "
                      "(https://webbook.nist.gov, doi:10.18434/T4D303)",
           "_retrieved": time.strftime("%Y-%m-%d"), "_url_pattern": URL, "substances": {}}
    if os.path.exists(OUT):
        out["_retrieved"] = json.load(open(OUT)).get("_retrieved", out["_retrieved"]) if parse_only else out["_retrieved"]
    for name, cas in substances():
        path = os.path.join(CACHE, f"C{cas.replace('-', '')}.html")
        if parse_only and not os.path.exists(path):
            print("no cached page for", name)
            continue
        try:
            rec = parse(fetch(cas))
        except Exception as e:                        # noqa: BLE001
            print("FAILED", name, cas, e)
            continue
        rec["cas"] = cas
        rec["url"] = URL.format(cas=cas.replace("-", ""))
        out["substances"][name] = rec
        nf = len(rec["tables"].get("Enthalpy of fusion", []))
        nt = len(rec["tables"].get("Enthalpy of phase transition", []))
        print(f"{name:22s} {cas:12s} fusion entries {nf:2d}  transition entries {nt:2d}")
    json.dump(out, open(OUT, "w"), indent=1, ensure_ascii=False)
    print("wrote", OUT, len(out["substances"]), "substances")


if __name__ == "__main__":
    main()
