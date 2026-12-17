"""Re-run the corrected notebooks in order and regenerate every figure and result file.

Run from the repo root:
    python corrected/scripts/run_all.py            # everything (several hours)
    python corrected/scripts/run_all.py --fast     # skip the slow notebooks 11, 12, 15, 16, 17
    python corrected/scripts/run_all.py 06 14      # only notebooks whose names start with these
    python corrected/scripts/run_all.py --check    # also compare regenerated results with the saved ones

Notebooks are executed in place with the "python3" kernel and saved with their new
outputs. The run stops at the first notebook that raises an error. With --check, every
CSV in corrected/results/ that existed before the run is compared with its new version
(numbers to a relative tolerance of 1e-6); any difference makes the script exit with an error.
"""
import argparse
import csv
import glob
import math
import os
import subprocess
import sys
import time

import nbformat
from nbclient import NotebookClient

SLOW = ("11", "12", "15", "16", "17")      # each takes from several minutes to over an hour
CELL_TIMEOUT = 4 * 3600                     # seconds per cell; notebook 16's grid check is the longest


def read_csvs(folder):
    return {os.path.basename(p): list(csv.reader(open(p, newline="")))
            for p in glob.glob(os.path.join(folder, "*.csv"))}


def same_cell(a, b):
    try:
        x, y = float(a), float(b)
    except ValueError:
        return a == b
    if math.isnan(x) or math.isnan(y):
        return math.isnan(x) and math.isnan(y)
    return math.isclose(x, y, rel_tol=1e-6, abs_tol=2e-6)     # values are saved rounded to 5-6 decimals


def compare(before, after):
    problems = []
    for name, old in before.items():
        new = after.get(name)
        if new is None:
            problems.append(f"{name}: missing after the run")
        elif len(new) != len(old) or any(len(r) != len(s) for r, s in zip(old, new)):
            problems.append(f"{name}: shape changed")
        else:
            bad = sum(1 for r, s in zip(old, new) for a, b in zip(r, s) if not same_cell(a, b))
            if bad:
                problems.append(f"{name}: {bad} values differ")
    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("only", nargs="*", help="run only notebooks whose names start with these")
    parser.add_argument("--fast", action="store_true", help=f"skip the slow notebooks {', '.join(SLOW)}")
    parser.add_argument("--check", action="store_true", help="compare regenerated results with the saved ones")
    args = parser.parse_args()

    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    nbdir = os.path.join(repo, "corrected", "notebooks")
    notebooks = sorted(glob.glob(os.path.join(nbdir, "*.ipynb")))
    if args.only:
        notebooks = [p for p in notebooks if os.path.basename(p).startswith(tuple(args.only))]
    if args.fast:
        notebooks = [p for p in notebooks if not os.path.basename(p).startswith(SLOW)]
    if not notebooks:
        sys.exit("no notebooks selected")
    results = os.path.join(repo, "corrected", "results")
    os.makedirs(results, exist_ok=True)
    before = read_csvs(results)

    for path in notebooks:
        start = time.time()
        print(f"running {os.path.basename(path)} ...", flush=True)
        nb = nbformat.read(path, as_version=4)
        NotebookClient(nb, timeout=CELL_TIMEOUT, kernel_name="python3", record_timing=False,
                       resources={"metadata": {"path": nbdir}}).execute()
        nbformat.write(nb, path)
        print(f"  done in {time.time() - start:.0f} s", flush=True)

    subprocess.run([sys.executable, os.path.join(repo, "corrected", "scripts", "extract_results.py")],
                   cwd=repo, check=True)
    print(f"finished {len(notebooks)} notebooks")
    if args.check:
        problems = compare(before, read_csvs(results))
        for p in problems:
            print("RESULT CHANGED:", p)
        if problems:
            sys.exit(1)
        print(f"all {len(before)} saved result files reproduced")


if __name__ == "__main__":
    main()
