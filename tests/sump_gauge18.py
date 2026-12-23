"""Regression for SUMP variables disconnected from all structural parameters."""
import csv
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

pkg = Path(__file__).resolve().parents[1]
src = pkg / "tests" / "data" / "fixed_clean"
exe = pkg / "XtalRefine.exe"
backend = "gpu" if "--gpu" in sys.argv else "cpu"
model = (src / "m.ins").read_text(encoding="ascii")
obs = (src / "m.hkl").read_bytes()


def run(case, extra, mapped=False):
    text = model.replace("FVAR 1.0", "FVAR 1.0 0.5 0.3\n" + extra)
    if mapped:
        text = text.replace("10.31 11.0 10.03", "10.31 21.0 10.03")
    with tempfile.TemporaryDirectory(prefix="XTR-SUMP-") as td:
        d = Path(td)
        (d / "s.ins").write_text(text, encoding="ascii")
        (d / "s.hkl").write_bytes(obs)
        subprocess.run(
            [exe, "s.ins", "--output", "r", "--cycles", "10", "--backend",
             backend, "--no-map", "--fast-io"],
            cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60, check=True
        )
        cols = {r["parameter"] for r in csv.DictReader((d / "r.parameters.csv").read_text().splitlines())}
        values = re.search(r"^FVAR (.*)$", (d / "r.res").read_text(), re.M)
        fv = [float(v) for v in values.group(1).split()]
        summary = json.loads((d / "r.uncertainty-summary.json").read_bytes())
        print(case, cols, fv, summary["covariance_valid"])
        return cols, fv, summary["covariance_valid"]


if __name__ == "__main__":
    row = "SUMP 0.7 0.01 1 2 1 3"
    cols, fv, ok = run("identical columns", row)
    assert ok and "SUM(FVAR2+FVAR3)" in cols and not {"FVAR2", "FVAR3"} & cols
    assert abs(fv[1] + fv[2] - .7) < 1e-9 and abs(fv[1] - fv[2] - .2) < 1e-12
    cols, fv, ok = run("distinguished by second row", row + "\nSUMP 0.4 0.01 1 3")
    assert ok and {"FVAR2", "FVAR3"} <= cols and abs(fv[2] - .4) < 1e-9
    cols, fv, ok = run("structural link", row, True)
    assert {"FVAR2", "FVAR3"} <= cols
    cols, fv, ok = run("non-identical proportional columns", "SUMP 0.7 0.01 1 2 2 3")
    assert not ok and {"FVAR2", "FVAR3"} <= cols
    print("SUMP gauge checks passed", backend)
