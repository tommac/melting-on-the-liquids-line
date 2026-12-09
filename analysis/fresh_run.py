"""Version 5: run the full analysis from an empty results directory and compare every output with the committed one.

The replay (anc/verify.py) checks the committed results with an independent, dependency-free implementation; this script
checks that the committed results are what the analysis code produces from the committed inputs alone.  It copies
analysis/, anc/ and data/ (and the archived output of Version 1, whose figures the statistics restate) to a new temporary
directory with an empty results/, runs every step of the analysis in order
with one interpreter (the project's .venv, which has CoolProp, numpy and scipy), and compares each file the run writes
(results/* and data/eos_coefficients.json) byte for byte with the committed file.  It writes the outcome, with the sha256 of
every compared file on both sides, to anc/fresh-run-<revision>.json; anc/verify.py checks that this record exists, that every
file was identical, and that the committed files it names are the ones in the checkout.

Run from the repository root:   .venv/bin/python analysis/fresh_run.py            (a few minutes)

It lives in analysis/, not anc/: certXiv's replay executes the Python files in anc/, and this one needs CoolProp.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
STEPS = ["run_all", "volume_evidence", "blind_aromatics", "consistency", "export_eos", "revision4", "literature_checks",
         "revision5", "summary_stats", "make_tables"]
COMPARED_DATA = ["data/eos_coefficients.json"]          # an input of the replay that the analysis writes
EXTRA_INPUTS = ["archive/v1/results/triple_point.csv"]   # read by summary_stats.py to restate what Version 1 reported


def sha256(path_):
    return hashlib.sha256(open(path_, "rb").read()).hexdigest()


def main():
    os.chdir(ROOT)
    py = sys.executable
    sub_ = json.load(open("paper/submission.json", encoding="utf-8"))
    rec_path = os.path.join(ROOT, "anc", "fresh-run-%s.json" % sub_["version"])
    work = tempfile.mkdtemp(prefix="fresh-run-")
    for d_ in ("analysis", "anc", "data"):
        shutil.copytree(d_, os.path.join(work, d_), ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "exploratory", "crossphase",
                                                                                    "water", "disorder"))
    for f_ in EXTRA_INPUTS:
        os.makedirs(os.path.dirname(os.path.join(work, f_)), exist_ok=True)
        shutil.copy2(f_, os.path.join(work, f_))
    os.makedirs(os.path.join(work, "results"))
    env = dict(os.environ, PYTHONPATH="analysis", PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
    steps = []
    ok = True
    for s_ in STEPS:
        t0 = time.time()
        r_ = subprocess.run([py, os.path.join("analysis", s_ + ".py")], cwd=work, env=env, capture_output=True, text=True)
        steps.append(dict(step=s_, seconds=round(time.time() - t0, 1), exit=r_.returncode))
        print("%-18s %5.1f s  exit %d" % (s_, time.time() - t0, r_.returncode))
        if r_.returncode != 0:
            ok = False
            print(r_.stdout[-2000:], r_.stderr[-2000:])
            break
    written = sorted(os.path.join("results", f_) for f_ in os.listdir(os.path.join(work, "results")))
    files = {}
    for path_ in written + COMPARED_DATA:
        fresh_ = os.path.join(work, path_)
        committed_ = os.path.join(ROOT, path_)
        files[path_] = dict(fresh=sha256(fresh_) if os.path.exists(fresh_) else None,
                            committed=sha256(committed_) if os.path.exists(committed_) else None)
        files[path_]["identical"] = int(files[path_]["fresh"] is not None and files[path_]["fresh"] == files[path_]["committed"])
    committed_results = sorted(os.path.join("results", f_) for f_ in os.listdir("results") if not f_.startswith("."))
    not_written = [p_ for p_ in committed_results if p_ not in files]
    versions = subprocess.run([py, "-c", "import CoolProp, numpy, scipy; print(CoolProp.__version__, numpy.__version__, scipy.__version__)"],
                              capture_output=True, text=True).stdout.split()
    ok = ok and all(v_["identical"] for v_ in files.values()) and not not_written
    rec = dict(about="analysis/fresh_run.py: the full analysis run from an empty results directory with the committed inputs, and each "
                     "output compared byte for byte with the committed file.",
               revision=sub_["version"], utc=time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), python=platform.python_version(),
               platform=platform.platform(), coolprop=versions[0] if versions else None, numpy=versions[1] if len(versions) > 1 else None,
               scipy=versions[2] if len(versions) > 2 else None, steps=steps, files=files, committed_not_written=not_written,
               outcome="OK" if ok else "FAIL")
    json.dump(rec, open(rec_path, "w", encoding="utf-8"), indent=1)
    for p_, v_ in files.items():
        print("%-40s %s" % (p_, "identical" if v_["identical"] else "DIFFERENT"))
    if not_written:
        print("committed but not written by the run:", not_written)
    shutil.rmtree(work, ignore_errors=True)
    print("\n%s  wrote %s" % ("[OK]" if ok else "[FAIL]", os.path.relpath(rec_path, ROOT)))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
