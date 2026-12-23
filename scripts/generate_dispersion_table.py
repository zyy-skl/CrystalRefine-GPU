"""Generate built-in anomalous dispersion table (anomalous_dispersion.csv).

Combines:
1. International Tables Vol. C Table 4.2.6.8 characteristic X-ray anode values
   (InKa 0.51359, AgKa 0.56086, MoKa 0.71073, GaKa 1.34139, CuKa 1.54178 A)
   for all 98 neutral elements H..Cf (Z = 1..98), queried from the CIF output of a local SHELXL installation.
2. Edge-preserving Cromer-Liberman (1970, 1981) grid via Gemmi 0.7.5 for Z = 1..92
   (H..U) on the NIST absorption_nist.csv energy grid (repeated edge energies
   retain pre-edge and post-edge limits without interpolating across jumps).
"""
from pathlib import Path
import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile

HC_EV_ANGSTROM = 12398.419843320026

SYMBOLS_98 = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf"
).split()

ANODES = [
    ("InK\\a", 0.51359),
    ("AgK\\a", 0.56086),
    ("MoK\\a", 0.71073),
    ("GaK\\a", 1.34139),
    ("CuK\\a", 1.54178),
]


def query_shelxl_anodes(shelxl_exe):
    result = {}
    hkl_text = (
        "   1   0   0   10.00    1.00\n"
        "   2   0   0   20.00    1.00\n"
        "   3   0   0   15.00    1.00\n"
        "   0   0   0    0.00    0.00\n"
    )
    batch_size = 20
    with tempfile.TemporaryDirectory() as tmp:
        tmpdir = Path(tmp)
        (tmpdir / "t.hkl").write_text(hkl_text, encoding="ascii")
        for rad_code, wl in ANODES:
            table = {}
            for start in range(0, len(SYMBOLS_98), batch_size):
                batch = SYMBOLS_98[start : start + batch_size]
                atoms = "\n".join(
                    f"{sym}1 {idx + 1} {0.02 * (idx + 1):.4f} 0.1000 0.2000 11.0 0.05"
                    for idx, sym in enumerate(batch)
                )
                ins = (
                    f"TITL dispersion_table\n"
                    f"CELL {wl:.5f} 25 25 25 90 90 90\n"
                    f"ZERR 1 0 0 0 0 0 0\n"
                    f"LATT 1\n"
                    f"SFAC {' '.join(batch)}\n"
                    f"UNIT {' '.join(['1'] * len(batch))}\n"
                    f"L.S. 1\n"
                    f"ACTA\n"
                    f"{atoms}\n"
                    f"HKLF 4\n"
                    f"END\n"
                )
                (tmpdir / "t.ins").write_text(ins, encoding="ascii")
                proc = subprocess.run(
                    [str(shelxl_exe), "t"],
                    cwd=str(tmpdir),
                    capture_output=True,
                    text=True,
                )
                if proc.returncode != 0 or not (tmpdir / "t.cif").exists():
                    raise RuntimeError(f"SHELXL failed for {rad_code}: {proc.stdout}")
                cif_text = (tmpdir / "t.cif").read_text(encoding="latin1")
                for sym in batch:
                    m = re.search(
                        rf"'{re.escape(sym)}'\s+'{re.escape(sym)}'\s+([+-]?\d+\.\d+)\s+([+-]?\d+\.\d+)",
                        cif_text,
                    )
                    if not m:
                        raise RuntimeError(f"Missing {sym} at {rad_code} in SHELXL CIF")
                    table[sym] = (float(m.group(1)), float(m.group(2)))
            assert len(table) == 98
            result[rad_code] = (wl, table)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--gemmi-directory",
        type=Path,
        default=None,
    )
    parser.add_argument(
        "--shelxl",
        type=Path,
        required=True, help="Path to a separately installed SHELXL executable",
    )
    parser.add_argument(
        "--nist-csv",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "absorption_nist.csv",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "anomalous_dispersion.csv",
    )
    args = parser.parse_args()
    if args.gemmi_directory and args.gemmi_directory.exists():
        sys.path.insert(0, str(args.gemmi_directory))
    import gemmi

    if gemmi.__version__ != "0.7.5":
        raise RuntimeError("This script targets Gemmi 0.7.5")
    anode_tables = query_shelxl_anodes(args.shelxl.resolve())

    nist_energies = {}
    with args.nist_csv.open("r", encoding="ascii") as f:
        for line in f:
            if line.startswith("#") or line.startswith("symbol,") or not line.strip():
                continue
            sym, _mass, e_mev, _mu = line.strip().split(",")
            nist_energies.setdefault(sym, []).append(float(e_mev) * 1.0e6)
    assert len(nist_energies) == 92

    grid_rows = 0
    anode_rows = 0
    with args.output.open("w", newline="", encoding="ascii") as f:
        f.write("# Anomalous dispersion f' and f'' table for XtalRefine (no runtime Python dependency)\n")
        f.write("# ANODE,rad_type,wavelength_A,symbol,fp,fpp : International Tables Vol C Table 4.2.6.8 (H..Cf, Z=1..98)\n")
        f.write("# GRID,symbol,energy_eV,fp,fpp : Edge-preserving Cromer-Liberman (1970, 1981) via Gemmi " + gemmi.__version__ + " (H..U, Z=1..92)\n")
        w = csv.writer(f, lineterminator="\n")
        for rad_code, (wl, tbl) in anode_tables.items():
            for sym in SYMBOLS_98:
                fp, fpp = tbl[sym]
                w.writerow(["ANODE", rad_code, f"{wl:.5f}", sym, f"{fp:.4f}", f"{fpp:.4f}"])
                anode_rows += 1
        for z in range(1, 93):
            sym = SYMBOLS_98[z - 1]
            energies = nist_energies[sym]
            # Filter to standard crystallographic photon energy window [1.5 keV .. 125 keV] (~0.10 A .. 8.2 A)
            # and locate Cromer-Liberman's exact orbital binding energy at each absorption jump via bisection.
            raw_unique = []
            edge_hints = []
            for idx, e in enumerate(energies):
                if not (1500.0 <= e <= 125000.0):
                    continue
                if idx + 1 < len(energies) and abs(energies[idx + 1] - e) <= 1e-9 * e:
                    edge_hints.append(e)
                elif idx > 0 and abs(energies[idx - 1] - e) <= 1e-9 * e:
                    continue
                else:
                    raw_unique.append(e)
            exact_edges = []
            if z > 2:
                for eh in edge_hints:
                    lo, hi = eh * 0.97, eh * 1.03
                    fpp_lo = gemmi.cromer_liberman(z, lo)[1]
                    fpp_hi = gemmi.cromer_liberman(z, hi)[1]
                    if fpp_hi > fpp_lo * 1.08:
                        for _ in range(32):
                            mid = 0.5 * (lo + hi)
                            if gemmi.cromer_liberman(z, mid)[1] > 0.5 * (fpp_lo + fpp_hi):
                                hi = mid
                            else:
                                lo = mid
                        exact_edges.append(0.5 * (lo + hi))
                    else:
                        raw_unique.append(eh)
            nodes = sorted(raw_unique + exact_edges)
            edge_set = set(exact_edges)
            expanded = []
            import math
            for idx, e in enumerate(nodes):
                if idx > 0:
                    prev = nodes[idx - 1]
                    if e > prev * 1.0001:
                        ratio = e / prev
                        if ratio > 1.08:
                            steps = max(2, int(math.ceil(math.log(ratio) / math.log(1.06))))
                            for s in range(1, steps):
                                mid = prev * (ratio ** (s / float(steps)))
                                expanded.append((mid, mid))
                if e in edge_set:
                    expanded.append((e, e * (1.0 - 1.0e-5)))
                    expanded.append((e, e * (1.0 + 1.0e-5)))
                else:
                    expanded.append((e, e))
            for e_tab, e_eval in expanded:
                if z <= 2:
                    fp, fpp = 0.0, 0.0
                else:
                    fp, fpp = gemmi.cromer_liberman(z, e_eval)
                w.writerow(["GRID", sym, f"{e_tab:.8g}", f"{fp:.5f}", f"{fpp:.5f}"])
                grid_rows += 1

    print(
        json.dumps(
            {
                "passed": True,
                "anode_rows": anode_rows,
                "grid_rows": grid_rows,
                "output": str(args.output),
                "size_bytes": args.output.stat().st_size,
            }
        )
    )


if __name__ == "__main__":
    main()
