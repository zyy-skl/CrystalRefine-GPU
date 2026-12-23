"""Compare the human-readable listing to independent per-parameter output."""
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parents[1]
backend = 'gpu' if '--gpu' in sys.argv else 'cpu'
if not __debug__:
    raise RuntimeError('Run without -O so checks remain enabled.')


def check(model, n):
    source = root / ('examples/twin.ins' if model == 'twin' else 'tests/data/' + model + '/m.ins')
    with TemporaryDirectory(prefix='XTR listing ') as folder:
        stem = Path(folder) / 'out'
        output = subprocess.check_output([str(root / 'XtalRefine.exe'), str(source), '--backend',
                                          backend, '--cycles', str(n), '--output', str(stem)],
                                         cwd=folder, timeout=90).decode('utf-8-sig')
        listing = stem.with_suffix('.lst').read_text('utf-8-sig')
        with stem.with_suffix('.parameters.csv').open(encoding='utf-8-sig', newline='') as f:
            params = list(csv.DictReader(f))
    assert listing.count('Least-squares cycle ') == n
    if n == 0:
        assert 'evaluation only' in listing and 'Mean shift/esd =' not in listing
        return
    assert listing.count('Max. shift =') == listing.count('Max. dU =') == n
    if model == 'rank':
        assert 'Largest raw parameter shift =' in listing
        assert 'Shift/esd unavailable' in listing and 'Mean shift/esd =' not in listing
        return
    ratios = [(float(p['last_shift']) / float(p['standard_uncertainty']), p['xl_parameter'])
              for p in params if p['standard_uncertainty'] and float(p['standard_uncertainty']) > 0]
    worst, label = max(ratios, key=lambda r: abs(r[0]))
    mean = sum(abs(value) for value, _ in ratios) / len(ratios)
    for text in (listing, output):
        lines = re.findall(r'^Mean shift/esd =\s*(\S+)\s+Maximum =\s*(\S+) for (.+)$', text, re.M)
        assert len(lines) == 1, lines
        avg, maximum, name = lines[0]
        assert name.strip() == label and math.isclose(float(maximum), worst, abs_tol=5.01e-6)
        assert math.isclose(float(avg), mean, abs_tol=5.01e-6)
        if abs(worst) >= 0.005:
            above = sum(abs(value) >= 0.005 for value, _ in ratios)
            assert 'Shift check: %d of %d parameters' % (above, len(ratios)) in text
            assert 'Shift diagnostics: ' + label in text
    assert listing.count('Mean shift/final esd =') == n - 1
    if model == 'boundary':
        assert worst < 0 and 'boundary_review' in listing and 'undamped parameter' in listing
    if model == 'twin' and n == 20:
        assert 'Shift check:' not in listing


for case, count in [('twin', 0), ('twin', 4), ('twin', 20), ('boundary', 4), ('rank', 1)]:
    check(case, count)
    print('PASS', backend, case, count)

