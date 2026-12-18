"""Compares the result files in the working tree with those of the last commit.

Usage: python3 scripts/check_results.py [relative tolerance, default 1e-6]
Run after ./run_all.sh. Numbers may differ by floating-point rounding between platforms. Any other
difference in results/metrics, results/final_metrics.json or the table CSV files is reported, and
the exit status is then 1.

Author: Thai Huu Loc Tran
"""
import json, math, os, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOL = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-6


def committed(path):
    return subprocess.check_output(["git", "show", "HEAD:" + path], cwd=ROOT).decode()


def differences(new, old, where, out):
    if isinstance(new, dict) and isinstance(old, dict):
        for k in sorted(set(new) | set(old)):
            differences(new.get(k), old.get(k), where + "/" + k, out)
    elif isinstance(new, list) and isinstance(old, list) and len(new) == len(old):
        for i, (a, b) in enumerate(zip(new, old)):
            differences(a, b, f"{where}[{i}]", out)
    elif isinstance(new, (int, float)) and isinstance(old, (int, float)) and not isinstance(new, bool):
        if not math.isclose(new, old, rel_tol=TOL, abs_tol=1e-12):
            out.append((where, old, new))
    elif new != old:
        out.append((where, old, new))


files = ["results/final_metrics.json"] + sorted("results/metrics/" + f for f in os.listdir(ROOT + "/results/metrics") if f.endswith(".json"))
tables = sorted("results/" + f for f in os.listdir(ROOT + "/results") if f.endswith(".csv"))
bad = 0
for f in files:
    out = []
    differences(json.load(open(os.path.join(ROOT, f))), json.loads(committed(f)), "", out)
    print(f"{f}: {len(out)} differences")
    for w, a, b in out[:10]:
        print(f"   {w}: committed {a}, now {b}")
    bad += len(out)
for f in tables:
    same = open(os.path.join(ROOT, f)).read() == committed(f)
    print(f"{f}: {'identical' if same else 'DIFFERENT'}")
    bad += not same
sys.exit(1 if bad else 0)
