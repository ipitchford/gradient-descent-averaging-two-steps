"""Negative controls for obstruction.py: each corrupted input or false bound must be
rejected, in a separate isolated optimized interpreter."""

from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PY = [sys.executable, "-I", "-B", "-O"]
VERIFY = ROOT / "obstruction.py"


def run(cmd, message):
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=30)
    if message is None:
        if p.returncode != 0 or p.stdout.splitlines()[-1:] != ["PASS"]:
            sys.exit("baseline failed: " + p.stderr)
        print("valid baseline accepted")
    else:
        if (
            p.returncode != 1
            or not p.stderr.startswith("FAIL: ")
            or message not in p.stderr
        ):
            sys.exit(f"wrong outcome for {message!r}: code {p.returncode}, {p.stderr}")
        print("rejected:", p.stderr.strip())


def main():
    run([*PY, VERIFY], None)
    good = json.loads((ROOT / "obstruction.json").read_text(encoding="utf-8"))
    changes = [
        (("steps", 1), "249/100", "step mismatch"),
        (("scalar", "bound"), "1/8", "benchmark comparison"),
        (("scalar", "A", 0), "1", "trajectory A"),
        (("scalar", "B", 1), "-8/26", "trajectory B"),
        (("scalar", "breakpoint"), "28/52", "trajectory B"),
        (("scalar", "mass_B"), "1/2", "simplex separation"),
        (("scalar", "mass_B"), "3/5", "simplex separation"),
        (("higher", "1", "edges", 1, 2), "-9/49", "multiplier sign"),
        (("higher", "3", "edges", 0, 0), 1, "invalid edge"),
        (("higher", "4", "edges", 2, 2), "418/4140", "function values do not cancel"),
        (("higher", "3", "T"), "9/19.0", "Invalid literal"),
        (("higher", "4", "T"), "1/5", "negative PSD pivot"),
        (("higher", "3", "T"), "1/2", "planar attainment"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp) / "mutant.json"
        for path, value, reason in changes:
            data = deepcopy(good)
            parent = data
            for key in path[:-1]:
                parent = parent[key]
            parent[path[-1]] = value
            file.write_text(json.dumps(data), encoding="utf-8")
            run([*PY, VERIFY, file], reason)
    # These challenges reach the arithmetic routines directly, bypassing
    # input cross-checks. Each proposed scalar bound is just below sharp.
    tests = [
        ("scalar_upper(STEPS[:3],Q(499,1000))", "missing scalar implication"),
        ("scalar_upper(STEPS,Q(5,26)-Q(1,10**10))", "missing scalar implication"),
        ("psd([[Q(0),Q(1)],[Q(1),Q(2)]])", "nonzero row at zero pivot"),
        ("psd([[Q(1),Q(2)],[Q(2),Q(3)]])", "negative PSD pivot"),
    ]
    for expression, reason in tests:
        code = (
            "import runpy,sys\n"
            "scope=runpy.run_path('obstruction.py')\n"
            f"try: exec({expression!r},scope)\n"
            "except ValueError as err: sys.exit('FAIL: '+str(err))"
        )
        run([*PY, "-c", code], reason)
    print(f"PASS: {len(changes) + len(tests)} negative controls")


if __name__ == "__main__":
    main()
