"""Reproduce the synthetic map, RESI and SHEL regressions on Windows.

Use --gpu to also require CUDA. Set SHELXL_EXE to repeat the external
reflection comparisons. All files are generated in a temporary directory.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
ENGINE = ROOT / "XtalRefine.exe"
EXTERNAL = os.environ.get("SHELXL_EXE")


def run(folder, *args, expected=0):
    proc = subprocess.run(args, cwd=folder, stdin=subprocess.DEVNULL,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
    log = proc.stdout.decode("utf-8", "replace")
    assert proc.returncode == expected, (args, proc.returncode, log[-700:])
    return log


def make(folder, model, hkl):
    folder.mkdir()
    (folder/"m.ins").write_text(model, encoding="ascii")
    (folder/"m.hkl").write_bytes(hkl)


def indices(folder):
    # Only P -1. Match either representative of a Friedel pair.
    rows = []
    for line in (folder/"m.fcf").read_text().splitlines():
        if re.match(r"^\s*-?\d+\s+-?\d+\s+-?\d+\s+", line):
            h = tuple(map(int, line.split()[:3]))
            rows.append(min(h, tuple(-i for i in h)))
    assert len(rows) == len(set(rows)) and rows
    return set(rows)


def residues(root, control, hkl):
    help_text = run(root, ENGINE, "--help")
    assert "RESI number [class] or RESI class number" in help_text
    assert "nonzero RESI rejected" not in help_text
    for i, block in enumerate(("RESI 1 LIG", "RESI LIG 1", "RESI 1", "RESI -1",
                               "RESI 1\nRESI 0\nRESI 1")):
        folder = root/("resi" + str(i))
        text = control.replace("C1 2", block+"\nC1 2").replace("HKLF 4", "RESI 0\nHKLF 4")
        make(folder, text, hkl)
        log = run(folder, ENGINE, "m.ins", "--backend", "cpu", "--no-map",
                  expected=0 if i < 3 else 2)
        if i < 3:
            res = (folder/"m.res").read_text()
            assert block in res and "RESI 0" in res and re.search(r"(?m)^C1\s+2\s+", res)
            run(folder, ENGINE, "m.res", "--backend", "cpu", "--no-map",
                "--hkl", "m.hkl", "--cycles", "0", "--output", "reread")
        else:
            assert "nonnegative" in log or "single contiguous" in log
    print("PASS RESI help, accepted blocks, reset, round trip and rejected blocks")


def check_shell(root, control, hkl, engines):
    base = set()
    # At 1.20 A the four tied representatives have two different decisions.
    same = {(-4, -6, 0), (0, -6, -5)}
    opposite = {(-4, 6, 0), (0, -6, 5)}
    cases = [("99 1.19999", 869, same | opposite),
             ("99 1.20", 867, opposite), ("1.20 99", 867, opposite),
             ("99 1.20001", 865, set()), ("99 1.21", 849, set()),
             ("1.20 0.80", 1762, same), ("99 1.20", 867, opposite)]
    for i, (shell, count, keep) in enumerate(cases):
        text = control.replace("FVAR 1", "SHEL "+shell+"\nFVAR 1")
        data = hkl
        if i == len(cases)-1:
            # Two isolated domain series to exercise HKLF 5 selection.
            text = text.replace("HKLF 4", "BASF .25\nHKLF 5")
            lines = hkl.splitlines()
            data = b"\n".join(line + b"%4d" % (0 if n+1 == len(lines) else 1+n%2)
                               for n, line in enumerate(lines)) + b"\n"
        for backend in engines + (["xl"] if EXTERNAL else []):
            folder = root/("shell" + str(i) + backend)
            make(folder, text, data)
            if backend == "xl":
                run(folder, EXTERNAL, "m")
                assert "Version" in (folder/"m.lst").read_text(errors="replace")
            else:
                run(folder, ENGINE, "m.ins", "--backend", backend, "--no-map")
            result = indices(folder)
            assert len(result) == count and result & (same | opposite) == keep, (
                shell, backend, len(result), result & (same | opposite))
            if backend == "cpu":
                base = result
            assert result == base, (shell, backend, result ^ base)

    # Change only the cell and selection. This tests index membership,
    # and carries no physical interpretation for the synthetic intensities.
    probes = [
        ("1.54184 10.8264 12.6941 7 90 90 115", "SHEL 99 1", 1540,
         "e13cd84c9f335df10617232fc1d398f13a956e73dfa23feeb434a494cde2bccd"),
        (".56 9.2891 8.8837 10.9941 74.51 83.857 79.457", "SHEL 99 1.372122343", 693,
         "02b0527dbbc8326ab91dccc38bd309ea2c4ecf8043809354b2cf516e1cb5db5b"),
        (".56 15.5052 12.0984 15.0962 89.075 80.202 74.337", "SHEL 99 1.991215", 718,
         "fce27bf43255e390dd985ba3658b2f1a2391a9d54b2ef18898c41e2bd907dcc5"),
        ("1 5 5 5 90 90 90", "SHEL 99 1", 248,
         "c9d36bf574267c11dda64879b4c26e9b3a9ce03b2f74750615c9fb14733aedeb"),
        ("1 10 10 10 90 90 90", "OMIT -2 60", 2065,
         "5ab98330ec5c2058027226008a6a896cdcd1d76888d3165ad8e9e3bb77f9ddca"),
        (".71073 6 6 6 90 90 90", "OMIT -2 90", 2628,
         "e77a4d5bfec4773786ff8f54eb6549df0c6f572fc129c3aef212cb6a814184b6"),
    ]
    for i, (cell, limit, count, digest) in enumerate(probes):
        text = re.sub(r"(?m)^CELL .*$", "CELL "+cell, control)
        text = text.replace("FVAR 1", limit+"\nFVAR 1")
        for backend in engines + (["xl"] if EXTERNAL else []):
            folder = root/("cell" + str(i) + backend)
            make(folder, text, hkl)
            if backend == "xl":
                run(folder, EXTERNAL, "m")
            else:
                run(folder, ENGINE, "m.ins", "--backend", backend, "--no-map", "--fast-io")
            ids = sorted(indices(folder))
            assert len(ids) == count and hashlib.sha256(str(ids).encode("ascii")).hexdigest() == digest, (
                cell, limit, backend, len(ids))
    print("PASS compact I/O, SHEL and OMIT, cubic, monoclinic and triclinic LIST 6 sets")
    print("PASS HKLF 4/5 SHEL high, low, reversed, either side and exact LIST 6 indices")
    print("PASS SHELXL reflection checks" if EXTERNAL else "SKIP SHELXL (unset SHELXL_EXE)")


def check_map(root, normal, hkl, engine):
    reference = None
    for sign, limit in ((2, 20), (2, 0), (2, 1), (2, 100), (-2, 1), (-2, 20)):
        folder = root / ("map%d_%d_%s" % (sign, limit, engine))
        make(folder, normal.replace("FMAP 2", "FMAP "+str(sign)), hkl)
        run(folder, ENGINE, "m.ins", "--backend", engine, "--peaks", str(limit), "--cif")
        res = (folder/"m.res").read_text()
        cif = (folder/"m.cif").read_text()
        lst = (folder/"m.lst").read_text()
        with (folder/"m.peaks.csv").open(encoding="utf-8-sig") as stream:
            rows = list(csv.reader(stream))[1:]
        values = [float(r[-1]) for r in rows]
        assert [r[0] for r in rows[:2]] == ["maximum", "minimum"]
        if reference is None:
            reference = values[:2]
            assert abs(reference[0] - .82334) < .00002
        for i, (remark, key, title) in enumerate((("Peak", "max", "Highest peak"),
                                                   ("Hole", "min", "Deepest hole"))):
            value = values[i]
            assert abs(value-reference[i]) < 1e-7
            for s, prefix, tol in ((res, "REM "+remark+" =", 1e-7),
                                   (cif, "_refine_diff_density_"+key, 1e-7),
                                   (lst, title, .00501)):
                assert abs(float(re.search(prefix+r"\s+(\S+)", s)[1])-value) < tol
        heights = values[2:]
        q = [float(line.split()[-1]) for line in res.splitlines() if re.match(r"Q\d+\s", line)]
        assert len(q) == len(heights) <= limit
        assert all(abs(a-b) < .0000051 for a, b in zip(q, heights))
        assert heights == sorted(heights, key=abs, reverse=True)
        assert all(values[1] <= v <= values[0] for v in heights)
        if limit:
            assert heights and heights[0] == (values[0] if sign > 0 else max(values[:2], key=abs))
    print("PASS", engine, "FMAP 2/-2, Q order and extrema in CSV/RES/LST/CIF", reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", action="store_true", help="also require the GPU backend")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    backends = ["cpu"] + (["gpu"] if args.gpu else [])
    with TemporaryDirectory() as name:
        temp = Path(name)
        run(temp, sys.executable, ROOT/"scripts/generate_comparison.py", temp/"generated")
        data = temp/"generated"
        base = (data/"control.ins").read_text()
        obs = (data/"control.hkl").read_bytes()
        residues(temp, base, obs)
        check_shell(temp, base, obs, backends)
        for device in backends:
            check_map(temp, (data/"normal.ins").read_text(), obs, device)

