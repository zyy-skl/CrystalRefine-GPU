"""Generate small synthetic SHELX-format probes. Python 3.8+, standard library.

Run from the source checkout with a fresh output directory. No refinement
software is invoked. All variants share the observations for the same model.
"""
import argparse
import csv
import math
from pathlib import Path

CELL = (8.0, 9.0, 10.0)
# Symbol, fractional coordinates, U11, U22, U33. Off-diagonal Uij are zero.
SITES = (
    ('I', (.135, .180, .270), (.022, .022, .022)),
    ('C', (.380, .180, .270), (.024, .031, .028)),
    ('C', (.535, .278, .290), (.036, .027, .034)),
)
DISP = {'I': (-.47, 1.81), 'C': (.003, .002)}


def reflections(table):
    """Friedel half-sphere for synthetic P -1, orthogonal cell metric."""
    a, b, c = CELL
    for h in range(-10, 11):
        for k in range(-12, 13):
            for l in range(14):
                if (l, k, h) <= (0, 0, 0):
                    continue
                rec = (h/a, k/b, l/c)
                s2 = sum(t*t for t in rec)/4
                if 4*s2 > 1/.83**2:
                    continue
                fc = 0j
                for atom, (x,y,z), adp in SITES:
                    row = table[atom]
                    f = row[8] + sum(row[i]*math.exp(-row[i+4]*s2) for i in range(4))
                    dw = math.exp(-2*math.pi**2 * sum(t*t*u for t,u in zip(rec, adp)))
                    fc += 2*(f + complex(*DISP[atom]))*dw*math.cos(2*math.pi*(h*x+k*y+l*z))
                intensity = abs(fc)**2
                sigma = 2 + .02*intensity
                # Deterministic synthetic perturbation, not an instrument model.
                value = intensity + sigma*math.sin(37*h + 83*k + 151*l)*math.sqrt(2)
                line = f'{h:4}{k:4}{l:4}{value:8.2f}{sigma:8.2f}'
                assert len(line) == 28
                yield line
    yield f'{0:4}{0:4}{0:4}{0:8.2f}{0:8.2f}'


def instructions(cycles, iodine_x, restraint=''):
    return f"""TITL Synthetic P -1 difference density and ADP test
CELL 0.71073 8 9 10 90 90 90
ZERR 2 .001 .001 .001 0 0 0
LATT 1
SFAC I C
DISP I -0.47 1.81 0
DISP C 0.003 0.002 0
UNIT 2 4
MERG 2
L.S. {cycles}
WGHT 0 0
LIST 6
FMAP 2
PLAN 20
FVAR 1
{restraint}I1 1 {iodine_x:.5f} .180 .270 11 .022
C1 2 .380 .180 .270 11 .024 .031 .028 0 0 0
C2 2 .535 .278 .290 11 .036 .027 .034 0 0 0
HKLF 4
END
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New directory for synthetic inputs')
    args = parser.parse_args()
    source = Path(__file__).resolve().parents[1]/'scattering.csv'
    with source.open(encoding='utf-8-sig') as stream:
        table = {r[0]: list(map(float, r[1:])) for r in csv.reader(stream)
                 if r and r[0] in DISP}
    hkl = ('\n'.join(reflections(table))+'\n').encode('ascii')
    args.output.mkdir(parents=True, exist_ok=False)
    for label, model in (
        ('control', instructions(0, .135)),
        ('offset', instructions(0, .1365)),
        # Control for the output scale printed in a SHELXL 2025/1 offset run.
        ('matched', instructions(0, .1365).replace('FVAR 1\n', 'FVAR .99321\n')),
        ('cutoff', instructions(0, .1365).replace('FVAR 1\n', 'SHEL 99 1.20\nFVAR .99321\n')),
        ('coarse', instructions(0, .1365).replace('FVAR 1\n', 'SHEL 99 1.21\nFVAR .99321\n')),
        ('normal', instructions(12, .135, 'RIGU .004 .004 C1 C2\n')),
        ('tight', instructions(12, .135, 'RIGU .0001 .0001 C1 C2\n')),
        ('floor', instructions(12, .135, 'RIGU .001 .001 C1 C2\n')),
    ):
        stem = args.output/label
        stem.with_suffix('.ins').write_bytes(model.encode('ascii'))
        stem.with_suffix('.hkl').write_bytes(hkl)


if __name__ == '__main__':
    main()
