"""Regenerate high-symmetry factual tables with pinned Gemmi 0.7.5.

Development tool only. The refinement executable needs no Gemmi runtime.
Run generate_spacegroups.py first only when regenerating the low-symmetry
subset as well; this tool preserves the existing 374 low-symmetry rows.
"""
from pathlib import Path
import argparse
import collections
import json
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--package-directory', type=Path,
                    default=Path(__file__).resolve().parents[1])
parser.add_argument('--gemmi-directory', type=Path,
                    help='Optional directory containing the Gemmi Python package')
parser.add_argument('--metadata-directory', type=Path,
                    help='Optional directory for reproducibility metadata')
args = parser.parse_args()
if args.gemmi_directory:
    sys.path.insert(0, str(args.gemmi_directory))
import gemmi
if gemmi.__version__ != '0.7.5':
    raise RuntimeError('Reproduction requires Gemmi 0.7.5')

table = args.package_directory / 'spacegroups.dat'
low = [row for row in table.read_text(encoding='utf-8-sig').splitlines()
       if int(row.split('|')[0]) <= 74]
assert len(low) == 374, 'Expected the retained 374 low-symmetry settings'
rows, facts = [], []
for group in gemmi.spacegroup_table():
    if group.number < 75 or group.ext == 'R':
        continue
    operations = group.operations()
    setting = group.qualifier + ((':' + group.ext) if group.ext != '\0' else '')
    rows.append('|'.join([str(group.number), group.hm, group.hall, setting,
                          ';'.join(op.triplet() for op in operations)]))
    bits = ''.join('1' if operations.is_systematically_absent([h, k, l]) else '0'
                   for h in range(-4, 5) for k in range(-4, 5)
                   for l in range(-4, 5) if h or k or l)
    facts.append(dict(number=group.number, hm=group.hm, hall=group.hall,
                      setting=setting, operations=len(operations),
                      system=group.crystal_system_str(),
                      centering=group.centring_type(), absence_bits=bits))
assert len(rows) == 183 and len({f['number'] for f in facts}) == 156
table.write_text('\n'.join(low + rows) + '\n', encoding='ascii')
(args.package_directory / 'examples').mkdir(exist_ok=True)
(args.package_directory / 'examples/higher_reference.dat').write_text(
    '\n'.join(str(f['number']) + '|' + f['hm'] + '|' + f['setting'] + '|'
              + str(f['operations']) + '|' + f['absence_bits'] for f in facts)
    + '\n', encoding='ascii')
summary = dict(passed=True, gemmi_version=gemmi.__version__,
               old_rows_preserved=len(low), new_rows=len(rows), new_groups=156,
               total_rows=len(low) + len(rows),
               systems=dict(collections.Counter(f['system'] for f in facts)),
               scope='Conventional settings75..230, includingP trigonal andR:H; R:R excluded')
if args.metadata_directory:
    args.metadata_directory.mkdir(parents=True, exist_ok=True)
    (args.metadata_directory / 'settings.json').write_text(json.dumps(facts, indent=2))
    (args.metadata_directory / 'table-generation.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
