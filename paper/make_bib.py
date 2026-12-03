"""Build paper/references.bib from registry records, so that no bibliographic field is typed from memory.

For every key with a DOI the record is fetched from Crossref (authors, title, journal, volume, first page or article
number, year).  Works that have no DOI are written by hand below, each with the place where it was checked.
Needs network access; it is not part of the offline reproduction chain (the .bib file it writes is committed).

    .venv/bin/python paper/make_bib.py
"""
import html
import json
import os
import re
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "crossref_cache.json")

DOI = {
    # melting equations and rules
    "Simon1929": "10.1002/zaac.19291780123", "Babb1963": "10.1103/RevModPhys.35.400", "Gilvarry1956": "10.1103/PhysRev.102.308",
    "Gruneisen1912": "10.1002/andp.19123441202", "StaceyIrvine1977": "10.1071/PH770631", "Stevenson1980": "10.1016/0031-9201(80)90099-0",
    "Stishov1975": "10.1070/PU1975v017n05ABEH004361", "Tallon1980": "10.1016/0375-9601(80)90594-0", "Oriani1951": "10.1063/1.1747997",
    "Timmermans1961": "10.1016/0022-3697(61)90076-2", "Trachenko2024": "10.1103/PhysRevE.109.034122",
    # hidden scale invariance and isomorph theory
    "Bailey2008a": "10.1063/1.2982247", "Bailey2008b": "10.1063/1.2982249", "Schroder2009": "10.1063/1.3265955", "Gnan2009": "10.1063/1.3265957",
    "Dyre2014": "10.1021/jp501852b", "Schroder2014": "10.1063/1.4901215", "Pedersen2013": "10.1063/1.4818747", "Pedersen2016": "10.1038/ncomms12386",
    "Pedersen2017": "10.21468/SciPostPhys.2.3.022", "Costigliola2016": "10.1039/C5CP06363A", "Hummel2015": "10.1103/PhysRevB.92.174116",
    "Singh2021": "10.1063/5.0045398", "Fragiadakis2011": "10.1103/PhysRevE.83.031504", "Mausbach2016": "10.1063/1.4954282",
    "Mausbach2018": "10.1103/PhysRevE.97.052149", "Khrapak2022": "10.1063/5.0096947", "Bell2022": "10.1063/5.0097088",
    # software and data
    "Bell2014": "10.1021/ie4033999", "CRC95": "10.1201/b17118", "Frenkel2005": "10.1021/ci050067b", "Atake1976": "10.1246/cl.1976.683",
    # equations of state
    "Tegeler1999": "10.1063/1.556037", "Span2000": "10.1063/1.1349047", "Span1996": "10.1063/1.555991", "Setzmann1991": "10.1063/1.555898",
    "Buecker2006a": "10.1063/1.1859286", "Buecker2006b": "10.1063/1.1901687", "Lemmon2006": "10.1021/je050186n", "Lemmon2009": "10.1021/je900217v",
    "Smukala2000": "10.1063/1.1329318", "Zhou2014": "10.1063/1.4900538", "Schroeder2014": "10.1063/1.4895394", "Schmidt1985": "10.1016/0378-3812(85)87016-3",
    "Stewart1991": "10.1063/1.555897", "Leachman2009": "10.1063/1.3160306", "Wagner2002": "10.1063/1.1461829", "Katti1986": "10.1007/978-1-4613-2213-9_132",
    "Piazza2013": "10.1016/j.fluid.2013.03.024", "Span2003": "10.1023/A:1022310214958",
    # melting-pressure measurements and correlations
    "Abramson2011": "10.1080/08957959.2011.629617", "Barreiros1982": "10.1016/0021-9614(82)90044-1", "Michels1962": "10.1016/0031-8914(62)90096-4",
    "Penoncello1995": "10.1007/BF01441918", "Reeves1964": "10.1063/1.1725068", "Sun1988": "10.1002/bbpc.198800153", "Datchi2000": "10.1103/PhysRevB.61.6535",
}
# keys added after the literature searches (kept separate so that the provenance of each addition is visible)
EXTRA = os.path.join(HERE, "bib_extra.json")
if os.path.exists(EXTRA):
    DOI.update(json.load(open(EXTRA)))

MANUAL = r"""
@article{Lindemann1910,
  author = {Lindemann, F. A.},
  title = {{{\"U}ber die Berechnung molekularer Eigenfrequenzen}},
  journal = {Phys. Z.}, volume = {11}, pages = {609--612}, year = {1910},
  note = {no DOI}
}
@article{Osugi1968,
  author = {Osugi, Jiro and Shimizu, Kiyoshi and Yasunami, Kazuo and Moritoki, Masato and Onodera, Akifumi},
  title = {{Liquid-solid transition at high pressure III: benzene, monochlorobenzene and toluene at 25 {\textdegree}C}},
  journal = {Rev. Phys. Chem. Jpn.}, volume = {38}, pages = {90--95}, year = {1968},
  url = {http://hdl.handle.net/2433/46921}
}
@misc{NISTWebBook,
  author = {Linstrom, P. J. and Mallard, W. G.},
  title = {{NIST Chemistry WebBook, NIST Standard Reference Database 69}},
  publisher = {{National Institute of Standards and Technology}}, year = {2026},
  note = {phase change data retrieved 2 December 2026},
  doi = {10.18434/T4D303}
}
@misc{chemicals,
  author = {Bell, Caleb and {Contributors}},
  title = {{chemicals: Chemical properties component of Chemical Engineering Design Library (ChEDL)}},
  year = {2026}, version = {1.5.2},
  url = {https://github.com/CalebBell/chemicals}
}
@article{Younglove1982,
  author = {Younglove, B. A.},
  title = {{Thermophysical properties of fluids. I. Argon, ethylene, parahydrogen, nitrogen, nitrogen trifluoride, and oxygen}},
  journal = {J. Phys. Chem. Ref. Data}, volume = {11, Suppl. 1}, pages = {1--353}, year = {1982},
  note = {no DOI}
}
@article{Thol2012,
  author = {Thol, M. and Lemmon, E. W. and Span, R.},
  title = {{Equation of state for benzene for temperatures from the melting line up to 725 K with pressures up to 500 MPa}},
  journal = {High Temp. High Press.}, volume = {41}, pages = {81--97}, year = {2012},
  note = {no DOI}
}
@book{deReuck1990,
  author = {de Reuck, K. M.},
  title = {{Fluorine: International Thermodynamic Tables of the Fluid State, Vol. 11}},
  publisher = {Blackwell Scientific Publications}, address = {Oxford}, year = {1990}
}
@book{deReuck1993,
  author = {de Reuck, K. M. and Craven, R. J. B.},
  title = {{Methanol: International Thermodynamic Tables of the Fluid State, Vol. 12}},
  publisher = {Blackwell Scientific Publications}, address = {Oxford}, year = {1993}
}
@misc{IAPWS2011,
  author = {{International Association for the Properties of Water and Steam}},
  title = {{Revised Release on the Pressure along the Melting and Sublimation Curves of Ordinary Water Substance, IAPWS R14-08(2011)}},
  year = {2011},
  url = {http://www.iapws.org/relguide/MeltSub.html}
}
"""
MANUAL_EXTRA = os.path.join(HERE, "bib_manual_extra.bib")

ABBREV = {
    "The Journal of Chemical Physics": "J. Chem. Phys.", "Journal of Physical and Chemical Reference Data": "J. Phys. Chem. Ref. Data",
    "Physical Review E": "Phys. Rev. E", "Physical Review B": "Phys. Rev. B", "Physical Review": "Phys. Rev.", "Physical Review Letters": "Phys. Rev. Lett.",
    "Reviews of Modern Physics": "Rev. Mod. Phys.", "Nature Communications": "Nat. Commun.", "The Journal of Physical Chemistry B": "J. Phys. Chem. B",
    "Journal of Chemical & Engineering Data": "J. Chem. Eng. Data", "Journal of Chemical &amp; Engineering Data": "J. Chem. Eng. Data",
    "Industrial & Engineering Chemistry Research": "Ind. Eng. Chem. Res.", "Industrial &amp; Engineering Chemistry Research": "Ind. Eng. Chem. Res.",
    "Zeitschrift für anorganische und allgemeine Chemie": "Z. Anorg. Allg. Chem.", "Annalen der Physik": "Ann. Phys.",
    "Australian Journal of Physics": "Aust. J. Phys.", "Physics of the Earth and Planetary Interiors": "Phys. Earth Planet. Inter.",
    "Soviet Physics Uspekhi": "Sov. Phys. Usp.", "Physics Letters A": "Phys. Lett. A", "Journal of Physics and Chemistry of Solids": "J. Phys. Chem. Solids",
    "Physical Chemistry Chemical Physics": "Phys. Chem. Chem. Phys.", "SciPost Physics": "SciPost Phys.", "Chemistry Letters": "Chem. Lett.",
    "Journal of Chemical Information and Modeling": "J. Chem. Inf. Model.", "Fluid Phase Equilibria": "Fluid Phase Equilib.",
    "International Journal of Thermophysics": "Int. J. Thermophys.", "High Pressure Research": "High Press. Res.",
    "The Journal of Chemical Thermodynamics": "J. Chem. Thermodyn.", "Physica": "Physica",
    "Berichte der Bunsengesellschaft für physikalische Chemie": "Ber. Bunsenges. Phys. Chem.", "Advances in Cryogenic Engineering": "Adv. Cryog. Eng.",
    "Journal of the American Chemical Society": "J. Am. Chem. Soc.", "Physics Reports": "Phys. Rep.", "Chemical Reviews": "Chem. Rev.",
    "Journal of Research of the National Bureau of Standards Section A: Physics and Chemistry": "J. Res. Natl. Bur. Stand. A",
    "Journal of Low Temperature Physics": "J. Low Temp. Phys.", "Calphad": "CALPHAD", "Cryogenics": "Cryogenics",
    "Proceedings of the National Academy of Sciences": "Proc. Natl. Acad. Sci. U.S.A.", "Acta Crystallographica Section B": "Acta Crystallogr. B",
    "Philosophical Magazine": "Philos. Mag.", "Contemporary Physics": "Contemp. Phys.", "Molecular Physics": "Mol. Phys.",
}


def fetch(doi, cache):
    if doi in cache:
        return cache[doi]
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    for attempt in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "reference-check-script/1.0"}), timeout=40) as fh:
                rec = json.load(fh)["message"]
            break
        except Exception as e:                                        # noqa: BLE001
            if attempt == 4:
                raise SystemExit(f"could not resolve {doi}: {e}")
            time.sleep(6 + 4 * attempt)
    cache[doi] = {k: rec.get(k) for k in ("DOI", "title", "author", "container-title", "volume", "page", "article-number", "issued", "type", "publisher", "editor")}
    time.sleep(1.0)
    return cache[doi]


REPORT_SERIES = {"nbs.tn": "NBS Technical Note", "nbs.mono": "NBS Monograph", "nbs.circ": "NBS Circular", "nbs.ir": "NBSIR", "nist.ir": "NIST IR"}
REPORT_NOTE = {"Rossini1952": "Selected Values of Chemical Thermodynamic Properties"}
AUTHOR_FIX = {"PrydzStraty1970": "Prydz, Rolf and Straty, G. C."}      # the registered record of NBS Technical Note 392 lists only the first author


def report_number(doi):
    """Series and number of an NBS/NIST report, read off its DOI (10.6028/NBS.TN.684 -> NBS Technical Note 684)."""
    m = re.match(r"10\.6028/((?:nbs|nist)\.[a-z]+)\.(.+)$", doi.lower())
    return f"{REPORT_SERIES[m.group(1)]} {m.group(2)}" if m and m.group(1) in REPORT_SERIES else ""


def tex(s):
    s = html.unescape(s or "")
    s = re.sub(r"<mml:math.*?</mml:math>", lambda m: re.sub(r"<[^>]+>", "", m.group(0)), s, flags=re.S)
    s = re.sub(r"</?(i|b|sub|sup|scp|em)>", "", s)
    s = re.sub(r"\s+", " ", s).strip()
    s = s.replace("PolikhronidI", "Polikhronidi")                      # capitalisation slip in the registry record
    return s.replace("&", r"\&").replace("%", r"\%").replace("“", "``").replace("”", "''").replace("–", "--")


def entry(key, rec):
    typ = rec.get("type")
    def given(g):
        g = g or ""
        return ". ".join(g) + "." if g.isalpha() and g.isupper() and len(g) <= 3 else g          # "FD" -> "F. D."
    authors = " and ".join(f'{a.get("family", a.get("name", ""))}, {given(a.get("given"))}'.strip().rstrip(",") for a in (rec.get("author") or rec.get("editor") or []))
    authors = AUTHOR_FIX.get(key, authors)
    year = (rec.get("issued", {}).get("date-parts") or [[None]])[0][0]
    title = re.sub(r"\s*:\s*$", "", tex((rec.get("title") or [""])[0]))     # two report titles are registered with a dangling colon
    journal = (rec.get("container-title") or [""])[0]
    journal = ABBREV.get(html.unescape(journal), html.unescape(journal))
    pages = (rec.get("page") or rec.get("article-number") or "").replace("-", "--")
    f = [f"  author = {{{tex(authors)}}}", f"  title = {{{{{title}}}}}"]
    if typ == "journal-article":
        kind = "article"
        f += [f"  journal = {{{tex(journal)}}}", f"  volume = {{{rec.get('volume') or ''}}}", f"  pages = {{{pages}}}"]
    elif typ == "report":
        kind = "techreport"
        f += [f"  institution = {{{{{tex(rec.get('publisher') or '')}}}}}"]
        if report_number(rec["DOI"]):
            f.append(f"  number = {{{report_number(rec['DOI'])}}}")
        if key in REPORT_NOTE:
            f.append(f"  note = {{{REPORT_NOTE[key]}}}")
    elif typ in ("book", "monograph", "edited-book", "reference-book"):
        kind = "book"
        f += [f"  publisher = {{{{{tex(rec.get('publisher') or '')}}}}}"]
        if key == "CRC95":
            f[0] = "  editor = {Haynes, W. M.}"
            f[1] = "  title = {{CRC Handbook of Chemistry and Physics}}"
            f += ["  edition = {95}", "  address = {Boca Raton}"]
    else:
        kind = "incollection"
        f += [f"  booktitle = {{{{{tex(journal)}}}}}", f"  pages = {{{pages}}}", f"  publisher = {{{{{tex(rec.get('publisher') or '')}}}}}"]
        if rec.get("volume"):
            f.append(f"  volume = {{{rec['volume']}}}")
    f += [f"  year = {{{year}}}", f"  doi = {{{rec['DOI']}}}"]
    return f"@{kind}{{{key},\n" + ",\n".join(f) + "\n}"


def main():
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    out = ["% Generated by paper/make_bib.py from Crossref records (retrieved 2026-12-02); do not edit by hand.\n"]
    for key in sorted(DOI):
        rec = fetch(DOI[key], cache)
        json.dump(cache, open(CACHE, "w"), indent=0)
        out.append(entry(key, rec))
        print(f"{key:18s} {(rec.get('title') or ['?'])[0][:90]}")
    out.append("\n% ---- works without a DOI, entered by hand ----" + MANUAL)
    if os.path.exists(MANUAL_EXTRA):
        out.append(open(MANUAL_EXTRA).read())
    open(os.path.join(HERE, "references.bib"), "w", encoding="utf-8").write("\n".join(out) + "\n")
    print("wrote references.bib:", len(DOI), "entries from Crossref +", MANUAL.count("@") + (open(MANUAL_EXTRA).read().count("@") if os.path.exists(MANUAL_EXTRA) else 0), "manual")


if __name__ == "__main__":
    main()
