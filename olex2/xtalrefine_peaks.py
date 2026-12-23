"""Compatibility for the default SOF on Q peaks from previous CRG versions.

Only operate on the private Olex2 export. Real atom records, user occupancies,
intentional split sites, stale maps and unverified input never get a fallback.
"""
import hashlib
import json
import math
import re


def _blocks(text):
    """Simple atom and instruction records only. Do not guess complex models."""
    if re.search(r'(?im)^\s*(?:PART|RESI|AFIX|HFIX|FRAG|EXYZ|EADP|SUMP|ABIN|TWIN|BASF|MOVE|EQIV|SPEC|SAME|BIND|FREE)\b', text):
        raise ValueError('explicit site or connectivity model')
    rows = {}
    body, sep, tail = text.partition('\nEND')
    for i, line in enumerate(body.splitlines()):
        fields = line.split('!', 1)[0].split()
        if fields:
            rows.setdefault(fields[0].upper(), []).append((i, fields))
    if not sep or len(rows.get('HKLF', [])) != 1:
        raise ValueError('incomplete model')
    return rows, tail


def _one(rows, k):
    [(n, row)] = rows[k]
    return n, row[1:]


def _group(rows):
    from cctbx import sgtbx
    g = sgtbx.space_group()
    [latt] = _one(rows, 'LATT')[1]
    lat = int(latt)
    if lat > 0:
        g.expand_inv(sgtbx.tr_vec((0, 0, 0)))
    g.expand_conventional_centring_type('*PIRFABC'[abs(lat)])
    for i, fields in rows.get('SYMM', []):
        g.expand_smx(sgtbx.rt_mx(''.join(fields[1:])))
    return g


def _same(p, q, tol):
    return all(abs(a-b-round(a-b)) <= tol for a, b in zip(p, q))


def _atoms(rows, sf):
    for label, group in rows.items():
        for i, a in group:
            if len(a) < 7 or not a[1].isdigit() or not (1 <= int(a[1]) <= len(sf)):
                continue
            if not re.fullmatch(r'[A-Z]{1,2}\d+[A-Z0-9]*', label):
                if label in ('LATT','L.S.','UNIT','WGHT','CELL','ZERR','PLAN','REM','HKLF','FVAR','SHEL','BOND'):
                    continue
                raise ValueError('unsupported atom label')
            xyz = tuple(float(x) for x in a[2:5])
            if not all(math.isfinite(x) and abs(x) < 5 for x in xyz):
                raise ValueError('encoded coordinates')
            yield i, label, a, xyz


def _promote(text, previous):
    old, tail = _blocks(previous)
    cur, _ = _blocks(text)
    def elems(rows):
        return [x.upper() for x in _one(rows, 'SFAC')[1]]
    before, now = elems(old), elems(cur)
    if not before or now[:len(before)] != before or len(now) not in (len(before), len(before)+1):
        return text, None
    if not all(re.fullmatch('[A-Z]{1,2}', e) for e in now) or len(set(now)) != len(now):
        return text, None
    old_atoms = list(_atoms(old, before))
    atoms = list(_atoms(cur, now))
    if not old_atoms or len(atoms) != len(old_atoms)+1 or len({a[1] for a in atoms}) != len(atoms):
        return text, None
    prior = {key: (a[1], xyz) for i, key, a, xyz in old_atoms}
    [(i, key, a, xyz)] = [t for t in atoms if t[1] not in prior]
    match = re.fullmatch(r'([A-Z]{1,2})([1-9][0-9]*)', key)
    if (not match or match[1] != now[int(a[1])-1] or match[1] in ('H','D','Q') or
            len(a) != 7 or not 10.0 < float(a[5]) <= 11.0 or float(a[6]) != .05):
        return text, None
    if len(text.splitlines()[i].split()) != 7:
        return text, None
    qname = 'Q'+match[2]
    [q] = [s.split() for s in tail.splitlines() if s.split() and s.split()[0].upper() == qname]
    if len(q) != 8 or float(q[6]) != .05 or not _same(tuple(map(float,q[2:5])), xyz, 5.1e-7):
        return text, None
    if _one(old,'CELL')[1] != _one(cur,'CELL')[1]:
        if list(map(float,_one(old,'CELL')[1])) != list(map(float,_one(cur,'CELL')[1])):
            return text, None
    group = _group(cur)
    if group != _group(old):
        return text, None
    images = [op * xyz for op in group.all_ops()]
    order = sum(_same(p, xyz, 2.e-13) for p in images)
    if order < 2 or len(images) % order or min(abs(float(q[5])-11),abs(float(q[5])-10.-1./order))>1.e-9:
        return text, None
    update_sof = float(a[5]) == 11.
    if not update_sof and (abs(float(a[5])-10.-1./order)>5.01e-6 or abs(float(q[5])-10.-1./order)>1.e-9):
        return text, None
    for _, other, b, pos in atoms:
        if other == key:
            continue
        old_sf, old_pos = prior[other]
        if b[1] != old_sf or not _same(pos,old_pos,5.1e-7):
            return text, None
        if any(_same(pos,p,1.e-4) for p in images):
            return text, None
    sof = format(10.+1./order, '.12g')
    note = 'XTR: %s -> %s, site order %d.' % (qname,a[0],order)
    lines = text.splitlines(keepends=True)
    def replace(line, col, value):
        parts = list(re.finditer(r'\S+', lines[line]))
        lines[line] = lines[line][:parts[col].start()] + value + lines[line][parts[col].end():]
    if update_sof:
        replace(i, 5, sof)
        note += ' Full site SOF 11 -> %s.' % sof
    # Only Olex2's new-element placeholder, never a declared composition.
    ni, unit = _one(cur, 'UNIT')
    original_unit = _one(old, 'UNIT')[1]
    count = len(images)//order
    if (len(now)==len(before)+1 and int(a[1])==len(now) and len(unit)==len(now)
            and list(map(float,unit[:-1]))==list(map(float,original_unit))
            and float(unit[-1])==1 and count>1 and len(lines[ni].split())==len(unit)+1):
        replace(ni, len(unit), str(count))
        note += ' UNIT %s 1 -> %d.' % (match[1],count)
    elif not update_sof:
        return text, None
    return ''.join(lines), note + ' Check identity, SOF and UNIT.'


def from_olex(text, target, prior_res, hkl, digest):
    """Use only Q records tied to the immediately preceding, signed RES/HKL."""
    if not prior_res or not re.search(r'(?im)^[ \t]*REM Refined with (?:XtalRefine|CrystalRefine-GPU) ', text):
        return text, None
    if not re.search(r'(?im)^[ \t]*[a-z]{1,2}[1-9]\d*\s+\d+\s+(?:[-+.\d]+\s+){3}(?:11(?:\.0+)?|10\.\d+)\s+0?\.050*[ \t]*$', text):
        return text, None
    try:
        with open(target+'.reflection-summary.json', encoding='utf-8-sig') as fh:
            check = json.load(fh)
        if not isinstance(check, dict) or check.get('res_sha256') != prior_res or check.get('abin'):
            return text, None
        with open(target+'.res','rb') as fh:
            raw = fh.read()
        if hashlib.sha256(raw).hexdigest() != prior_res:
            return text, None
        previous = raw.decode('utf-8-sig')
        signature = r'(?m)^REM Refined with (?:XtalRefine|CrystalRefine-GPU) ' + re.escape(str(check['version'])) + r'\r?$'
        if not re.search(signature, previous) or not re.search(signature, text):
            return text, None
        fixed, note = _promote(text, previous)
        if note and digest(hkl) == check['hkl_sha256']:
            return fixed, note
    except (OSError, ValueError, KeyError, TypeError, ImportError, IndexError, RuntimeError, OverflowError):
        pass  # standard engine validation remains authoritative
    return text, None

