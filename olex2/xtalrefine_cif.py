"""CIF 1.1 experimental metadata from the active Olex2 structure.

Model-derived quantities belong to the current refinement. Experimental and
publication metadata belong to the Olex2 editor, including its explicit clears.
"""
import os
import re
import hashlib
import json
from iotbx import cif

PREFIXES = ('_chemical_', '_exptl_', '_diffrn_', '_cell_measurement_',
            '_publ_', '_journal_', '_citation_', '_database_', '_computing_',
            '_audit_author_', '_audit_contact_author_', '_olex2_')
MASK_PREFIXES = ('_smtbx_masks_', '_platon_squeeze_')
OWNED_SHELX_KEYS = frozenset((
    '_shelx_res_file', '_shelx_res_checksum',
    '_shelx_hkl_file', '_shelx_hkl_checksum',
    '_shelx_fab_file', '_shelx_fab_checksum',
))
LEGACY_ARCHIVE_KEYS = frozenset((
    '_iucr_refine_instructions_details', '_iucr_refine_reflections_details',
))
PROTECTED = frozenset((
    '_chemical_formula_sum', '_chemical_formula_weight',
    '_cell_formula_units_z',
    '_exptl_crystal_density_diffrn', '_exptl_crystal_f_000',
    '_diffrn_radiation_wavelength', '_computing_structure_refinement',
    '_exptl_absorpt_coefficient_mu',
    '_diffrn_reflns_number', '_diffrn_reflns_av_r_equivalents',
    '_diffrn_reflns_av_uneti/neti',
    '_diffrn_reflns_theta_min', '_diffrn_reflns_theta_max',
    '_diffrn_reflns_theta_full',
    '_diffrn_measured_fraction_theta_max', '_diffrn_measured_fraction_theta_full',
    '_diffrn_reflns_laue_measured_fraction_max',
    '_diffrn_reflns_laue_measured_fraction_full',
    '_diffrn_reflns_point_group_measured_fraction_max',
    '_diffrn_reflns_point_group_measured_fraction_full',
    '_diffrn_reflns_limit_h_min', '_diffrn_reflns_limit_h_max',
    '_diffrn_reflns_limit_k_min', '_diffrn_reflns_limit_k_max',
    '_diffrn_reflns_limit_l_min', '_diffrn_reflns_limit_l_max',
)) | OWNED_SHELX_KEYS | LEGACY_ARCHIVE_KEYS
EXTRA = frozenset(('_atom_sites_solution_primary', '_atom_sites_solution_secondary',
                   '_atom_sites_solution_hydrogens', '_refine_special_details',
                   '_reflns_special_details'))
MISSING = (None, '', '?')
REFINEMENT_BEGIN = '[XTR_REFINEMENT_DETAILS_BEGIN]'
REFINEMENT_END = '[XTR_REFINEMENT_DETAILS_END]'
SELECTION_BEGIN = '[XTR_REFLECTION_SELECTION_BEGIN]'
SELECTION_END = '[XTR_REFLECTION_SELECTION_END]'
SNAPSHOT_SCHEMA = 2
_TAIL_ARCHIVE_RE = re.compile(
    r'\n_shelx_hkl_file\s*\n;\n(.*?)\n;[ \t]*\n_shelx_hkl_checksum[ \t]+(\d+)'
    r'(?:[ \t]*\n_shelx_fab_file\s*\n;\n(.*?)\n;[ \t]*\n_shelx_fab_checksum[ \t]+(\d+))?\s*$',
    re.DOTALL
)
_EMBEDDED_ARCHIVE_RE = re.compile(
    r'\n(?:_shelx_(?:res|hkl|fab)_file|_iucr_refine_(?:instructions|reflections)_details)\s*\n;\n.*?\n;'
    r'(?:[ \t]*\n_shelx_(?:res|hkl|fab)_checksum[ \t]+\S+)?[ \t]*(?=\n|$)',
    re.DOTALL
)
_ABIN_RES_RE = re.compile(r'^\s*ABIN(?:\s+1(?:\.0+)?\s+0(?:\.0+)?)?\s*(?:!.*)?$', re.IGNORECASE | re.MULTILINE)
_NON_SHELX_BYTES = bytes(i for i in range(256) if i <= 32 or i > 126)


def shelx_checksum(text):
    raw_bytes = (text or '').encode('ascii', 'ignore').translate(None, _NON_SHELX_BYTES)
    total = sum(raw_bytes)
    return (((total % 714025) * 1366 + 150889) % 714025) % 100000


def _strip_hklsrc_rem(res_text):
    return re.sub(r'^\s*REM\s+<HklSrc\s+"[^"]*"\s*>\r?\n?', '', res_text or '', flags=re.I | re.M)


def _clean_hkl_for_archive(raw_hkl):
    if not raw_hkl:
        return ''
    norm = raw_hkl.replace('\r\n', '\n').replace('\r', '\n')
    out = []
    for line in norm.split('\n'):
        tokens = line.split()
        if not tokens:
            continue
        if tokens[0].startswith('_'):
            break
        out.append(line)
        if len(tokens) in (5, 6):
            try:
                if int(tokens[0]) == 0 and int(tokens[1]) == 0 and int(tokens[2]) == 0:
                    break
            except ValueError:
                pass
        if len(line) >= 12:
            try:
                if int(line[0:4].strip()) == 0 and int(line[4:8].strip()) == 0 and int(line[8:12].strip()) == 0:
                    break
            except ValueError:
                pass
    return '\n'.join(out)


def _escape_fab_for_archive(raw_fab):
    if not raw_fab:
        return ''
    norm = raw_fab.replace('\r\n', '\n').replace('\r', '\n').rstrip('\n')
    if not norm:
        return ''
    if not (norm.startswith(';') or '\n;' in norm):
        return norm
    lines = norm.split('\n')
    for i, ln in enumerate(lines):
        if ln.startswith(';'):
            lines[i] = ')' + ln[1:]
    return '\n'.join(lines)


def _format_shelx_archive_res(res_text):
    norm = _strip_hklsrc_rem(res_text).replace('\r\n', '\n').replace('\r', '\n').strip('\n')
    out = []
    for ln in norm.split('\n'):
        bang = ln.find('!')
        body = (ln[:bang] if bang >= 0 else ln).strip()
        if body.upper().startswith('DISP ') and not body.endswith('='):
            parts = body.split()
            if len(parts) == 4:
                comment = (' ' + ln[bang:].strip()) if bang >= 0 else ''
                ln = '%s %s %s %s 0%s' % (parts[0], parts[1], parts[2], parts[3], comment)
        out.append(ln)
    return '\n'.join(out)


def _calculated_key(key):
    key = key.lower()
    # Scalars emitted by this refinement, never publication/experimental input.
    return (key in PROTECTED or key == '_geom_special_details' or
            key.startswith(('_xtalrefine_', '_crystalrefine_', '_refine_',
            '_reflns_', '_space_group_', '_symmetry_')) or
            (key.startswith('_cell_') and not key.startswith('_cell_measurement_')))


def _digest(path):
    # A timestamp and length do not identify the data used for a refinement.
    sha = hashlib.sha256()
    with open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            sha.update(chunk)
    return sha.hexdigest()


def _values_digest(values):
    payload = json.dumps(values, sort_keys=True, separators=(',', ':'), ensure_ascii=True)
    return hashlib.sha256(payload.encode('ascii')).hexdigest()


def _hkl_source(stem, supplied=None):
    if supplied:
        supplied = supplied.replace('%.', os.path.dirname(stem))
        if not os.path.isabs(supplied):
            supplied = os.path.join(os.path.dirname(stem), supplied)
        return supplied
    with open(stem + '.res', encoding='utf-8-sig') as stream:
        text = stream.read()
    match = re.search(r'^\s*REM\s+<HklSrc\s+"([^"]+)"', text, re.I | re.M)
    if match:
        source = match.group(1).replace('%.', os.path.dirname(stem))
        return source if os.path.isabs(source) else os.path.join(os.path.dirname(stem), source)
    return stem + '.hkl'


def matching_summary(stem, hkl_path=None, allow_legacy=False):
    """Require an engine result and both saved-model and raw-data identities."""
    try:
        with open(stem + '.reflection-summary.json', encoding='utf-8-sig') as stream:
            summary = json.load(stream)
        if _digest(stem + '.res') != summary['res_sha256']:
            return None
        with open(stem + '.res', encoding='utf-8-sig') as stream:
            engine = r'(?:XtalRefine|CrystalRefine-GPU)' if allow_legacy else 'XtalRefine'
            if not re.search(r'^\s*REM Refined with ' + engine + r'\b', stream.read(), re.M):
                return None
        source = _hkl_source(stem, hkl_path)
        if _digest(source) != summary['hkl_sha256']:
            return None
        if summary.get('abin'):
            fab_source = summary.get('fab_source') or (stem + '.fab')
            if not os.path.isfile(fab_source) or _digest(fab_source) != summary.get('fab_sha256'):
                return None
        return summary
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _without_generated_notes(value, begin, end):
    # An imported CRG CIF may contain generated notes and the user's own text.
    # Retire only matched, engine-owned regions, preserving external notes.
    text = str(value or '')
    for tag in ('XTR', 'CRG'):
        pattern = re.escape(begin.replace('XTR', tag)) + r'.*?' + re.escape(end.replace('XTR', tag))
        text = re.sub(pattern, '', text, flags=re.S)
    return text.strip()


def clean_metadata(block, gpu=False):
    """Discard engine-owned leftovers; retain experimental and user metadata."""
    for key in list(block.keys()):
        lower = key.lower()
        # Even a valid tag from an earlier XTR export can be stale now.
        # Only restore_calculated_values may put it back after verifying
        # the RES, HKL, optional FAB and the recorded CIF values.
        if lower.startswith(('_crystalrefine_', '_xtalrefine_')):
            del block[key]
        elif gpu and ((lower.startswith('_shelx_') and lower not in OWNED_SHELX_KEYS) or lower in LEGACY_ARCHIVE_KEYS):
            del block[key]
    for key, begin, end in (('_refine_special_details', REFINEMENT_BEGIN, REFINEMENT_END),
                             ('_reflns_special_details', SELECTION_BEGIN, SELECTION_END)):
        if key in block and isinstance(block[key], str):
            value = _without_generated_notes(block[key], begin, end)
            if value:
                block[key] = value
            else:
                del block[key]
    instructions = str(block.get('_shelx_res_file', '') or block.get('_iucr_refine_instructions_details', ''))
    if not gpu and re.search(r'^\s*REM Refined with (?:XtalRefine|CrystalRefine-GPU)\b', instructions, re.M):
        for owned in tuple(OWNED_SHELX_KEYS) + tuple(LEGACY_ARCHIVE_KEYS):
            for existing in list(block.keys()):
                if existing.lower() == owned:
                    del block[existing]


def _restore_details(block, key, value, begin, end, label=''):
    match = re.search(re.escape(begin) + r'.*?' + re.escape(end), value, flags=re.S)
    if not match:
        return value
    notes = _without_generated_notes(block.get(key, value), begin, end)
    if label and notes.startswith(label):
        notes = notes[len(label):].strip()
    if notes in MISSING + ('.',):
        notes = ''
    return match.group(0) + ('\n\n' + label + notes if notes else '')


def remember_calculated_values(path, res_path, preparsed_block=None, extra_calculated=None, extra_summary_fields=None):
    """Bind computed scalar values to the actual saved RES before native Report."""
    if not os.path.isfile(path) or not res_path:
        return False
    stem = os.path.splitext(res_path)[0]
    summary_path = stem + '.reflection-summary.json'
    summary = matching_summary(stem)
    if summary is None:
        try:
            with open(summary_path, encoding='utf-8-sig') as stream:
                staged = json.load(stream)
            summary = matching_summary(stem, staged.get('hkl_source'))
        except (OSError, ValueError):
            return False
    if summary is None:
        return False
    if preparsed_block is not None:
        block = preparsed_block
    else:
        model = cif.reader(file_path=path, strict=True).model()
        if len(model) != 1:
            raise ValueError('Expected one calculated CIF block')
        block = next(iter(model.values()))
    if not str(block.get('_computing_structure_refinement', '')).startswith('XtalRefine'):
        return False
    calculated = {key: value for key, value in block.items()
                  if _calculated_key(key) and isinstance(value, str)}
    if extra_calculated:
        calculated.update(extra_calculated)
    summary['calculated_cif'] = calculated
    summary['calculated_cif_provenance'] = {
        'schema': SNAPSHOT_SCHEMA, 'engine': 'XtalRefine',
        'res_sha256': summary['res_sha256'], 'hkl_sha256': summary['hkl_sha256'],
        'values_sha256': _values_digest(calculated)}
    if extra_summary_fields:
        summary.update(extra_summary_fields)
    temporary = summary_path + '.calculated.tmp'
    try:
        with open(temporary, 'w', encoding='utf-8') as stream:
            json.dump(summary, stream, indent=2)
        os.replace(temporary, summary_path)
    finally:
        if os.path.isfile(temporary):
            os.remove(temporary)
    return True


def restore_calculated_values(block, stem, program=None, hkl_path=None, include_archives=True):
    if program is None:
        program = str(block.get('_computing_structure_refinement', ''))
    if not str(program).startswith('XtalRefine'):
        return False
    summary = matching_summary(stem, hkl_path)
    if summary is None:
        return False
    values = summary.get('calculated_cif', {})
    provenance = summary.get('calculated_cif_provenance', {})
    if (provenance.get('schema') != SNAPSHOT_SCHEMA or
            provenance.get('engine') != 'XtalRefine' or
            provenance.get('res_sha256') != summary['res_sha256'] or
            provenance.get('hkl_sha256') != summary['hkl_sha256'] or
            provenance.get('values_sha256') != _values_digest(values)):
        return False
    for key, value in values.items():
        lower = key.lower()
        if not include_archives and (lower in OWNED_SHELX_KEYS or lower in LEGACY_ARCHIVE_KEYS):
            continue
        if _calculated_key(key) and isinstance(value, str):
            if lower == '_refine_special_details':
                value = _restore_details(block, key, value, REFINEMENT_BEGIN,
                                         REFINEMENT_END, 'Olex2 refinement notes:\n')
            elif lower == '_reflns_special_details':
                value = _restore_details(block, key, value, SELECTION_BEGIN, SELECTION_END)
            block[key] = value
    present_lower = {k.lower() for k in values.keys()}
    # A zero-cycle CIF can carry a previous refinement status. Do not attach
    # it to a subsequent result whose verified snapshot has no such tag.
    for key in list(block.keys()):
        lower = key.lower()
        if lower.startswith('_crystalrefine_') or (lower.startswith('_xtalrefine_') and lower not in present_lower):
            del block[key]
    has_fab_archive = ('_shelx_fab_checksum' in present_lower or '_shelx_fab_file' in present_lower)
    if not include_archives:
        for archive_key in tuple(OWNED_SHELX_KEYS) + tuple(LEGACY_ARCHIVE_KEYS):
            for existing in list(block.keys()):
                if existing.lower() == archive_key:
                    del block[existing]
    else:
        if '_shelx_hkl_checksum' in present_lower and '_shelx_hkl_file' not in present_lower:
            expected_hkl_csum = str(values.get('_shelx_hkl_checksum', '')).strip()
            existing_hkl = block.get('_shelx_hkl_file')
            if not existing_hkl or str(shelx_checksum(existing_hkl)) != expected_hkl_csum:
                hkl_src = _hkl_source(stem, hkl_path)
                if os.path.isfile(hkl_src):
                    with open(hkl_src, 'r', encoding='utf-8-sig', errors='replace') as stream:
                        raw_hkl = stream.read()
                    cleaned_hkl = _clean_hkl_for_archive(raw_hkl)
                    if _valid_semicolon_payload(cleaned_hkl) and str(shelx_checksum(cleaned_hkl)) == expected_hkl_csum:
                        block['_shelx_hkl_file'] = '\n' + cleaned_hkl + '\n'
                        block['_shelx_hkl_checksum'] = expected_hkl_csum
                    else:
                        fallback_hkl = raw_hkl.replace('\r\n', '\n').replace('\r', '\n').strip('\n')
                        if _valid_semicolon_payload(fallback_hkl) and str(shelx_checksum(fallback_hkl)) == expected_hkl_csum:
                            block['_shelx_hkl_file'] = '\n' + fallback_hkl + '\n'
                            block['_shelx_hkl_checksum'] = expected_hkl_csum
        if '_shelx_fab_checksum' in present_lower and '_shelx_fab_file' not in present_lower:
            expected_fab_csum = str(values.get('_shelx_fab_checksum', '')).strip()
            existing_fab = block.get('_shelx_fab_file')
            if not existing_fab or str(shelx_checksum(existing_fab)) != expected_fab_csum:
                fab_src = summary.get('fab_source') or (stem + '.fab')
                if os.path.isfile(fab_src):
                    with open(fab_src, 'r', encoding='utf-8-sig', errors='replace') as stream:
                        raw_fab = stream.read()
                    escaped_fab = _escape_fab_for_archive(raw_fab)
                    if _valid_semicolon_payload(escaped_fab) and str(shelx_checksum(escaped_fab)) == expected_fab_csum:
                        block['_shelx_fab_file'] = '\n' + escaped_fab + '\n'
                        block['_shelx_fab_checksum'] = expected_fab_csum
    for opt_key in ('_refine_ls_extinction_coef', '_refine_ls_extinction_expression',
                    '_xtalrefine_twin_details', '_xtalrefine_mpla_details'):
        if opt_key not in present_lower:
            for existing in list(block.keys()):
                if existing.lower() == opt_key:
                    del block[existing]
    if not has_fab_archive:
        for fab_key in ('_shelx_fab_file', '_shelx_fab_checksum'):
            for existing in list(block.keys()):
                if existing.lower() == fab_key:
                    del block[existing]
        _strip_mask_items(block)
    for key in list(block.keys()):
        lower = key.lower()
        if (lower.startswith('_shelx_') and lower not in OWNED_SHELX_KEYS) or lower in LEGACY_ARCHIVE_KEYS:
            del block[key]
    return True


def _strip_mask_items(block, drop_prefixes=MASK_PREFIXES):
    for name, loop in list(block.loops.items()):
        if any(k.lower().startswith(drop_prefixes) for k in loop.keys()):
            del block[name]
    for key in list(block.keys()):
        if key.lower().startswith(drop_prefixes):
            del block[key]


def allowed(key):
    key = key.lower()
    return key not in PROTECTED and (key.startswith(PREFIXES) or key.startswith(MASK_PREFIXES) or key in EXTRA)


def select_block(model, name, source):
    expected = name.replace(' ', '').lower()
    for key, block in model.items():
        if key.replace(' ', '').lower() == expected:
            return block
    if len(model) == 1:
        return next(iter(model.values()))
    raise ValueError('Cannot identify the current structure in multi-block CIF: ' + source)


def _text(value, key):
    from CifInfo import unicode_to_cif
    value = str(value).replace('\r\n', '\n').replace('\r', '\n')
    value, unsupported = unicode_to_cif(value)
    if unsupported:
        raise ValueError('CIF 1.1 cannot represent characters %s in %s; use CIF text notation' %
                         (''.join(sorted(set(unsupported))), key))
    return value


def add_metadata(target, source, explicit=(), live=False, provenance=None, origin=None):
    """Keep complete loops together; unknown defaults cannot erase real imports."""
    explicit = {key.lower() for key in explicit}
    loop_keys = {key.lower() for loop in source.loops.values() for key in loop.keys()}
    for key, value in source.items():
        lower = key.lower()
        if lower in loop_keys or not allowed(lower):
            continue
        if lower == '_refine_special_details' and not live:
            continue
        if lower == '_refine_special_details' and isinstance(value, str):
            value = _without_generated_notes(value, REFINEMENT_BEGIN, REFINEMENT_END)
            if value.startswith('Olex2 refinement notes:\n'):
                value = value[len('Olex2 refinement notes:\n'):].strip()
            if not value:
                continue
        if lower == '_reflns_special_details' and isinstance(value, str):
            value = _without_generated_notes(value, SELECTION_BEGIN, SELECTION_END)
            if not value:
                continue
        if value in MISSING and lower not in explicit:
            continue
        target[key] = _text(value if value not in (None, '') else '?', key)
        if provenance is not None:
            provenance[lower] = {'source': origin, 'explicit_edit': lower in explicit}
    for loop in source.loops.values():
        if not all(allowed(key) for key in loop.keys()):
            continue
        copied = loop.deepcopy()
        for key, column in loop.items():
            copied[key] = [_text(value, key) for value in column]
        for old_name, old_loop in list(target.loops.items()):
            if {key.lower() for key in old_loop.keys()} & {key.lower() for key in loop.keys()}:
                del target[old_name]
        target.add_loop(copied)
        if provenance is not None:
            for key in copied.keys():
                provenance[key.lower()] = {'source': origin, 'explicit_edit': key.lower() in explicit}


def _restore_edits(active, before, explicit):
    explicit = {key.lower() for key in explicit}
    for key in before.keys():
        if key.lower() in explicit and key.lower() != '_exptl_crystal_colour' and allowed(key) and isinstance(before[key], str):
            active[key] = before[key]
    for loop in before.loops.values():
        if any(key.lower() in explicit for key in loop.keys()) and all(allowed(key) for key in loop.keys()):
            active.add_loop(loop.deepcopy())


def clear_owned_calculations(block, stem):
    """Remove our prior metadata injection before a different engine merges it.

    This edits the supplemental metadata, never the other engine's result CIF.
    Exact matching extension values also identify legacy 0.12.4 injections.
    """
    try:
        with open(stem + '.reflection-summary.json', encoding='utf-8-sig') as stream:
            values = json.load(stream).get('calculated_cif', {})
        owned = any(key.lower().startswith(('_xtalrefine_', '_crystalrefine_')) and
                    block.get(key) == value for key, value in values.items())
        if owned:
            for key, value in values.items():
                if (key.lower() not in ('_refine_special_details', '_reflns_special_details') and
                        _calculated_key(key) and block.get(key) == value and key in block):
                    del block[key]
    except (OSError, ValueError, TypeError, AttributeError):
        pass


def clean_other_program_cif(stem):
    """Keep only the other engine's values and user notes in its report CIF."""
    path = stem + '.cif'
    if not os.path.isfile(path):
        return False
    model = cif.reader(file_path=path, strict=True).model()
    if len(model) != 1:
        return False
    block = next(iter(model.values()))
    program = str(block.get('_computing_structure_refinement', ''))
    if not program or program in ('?', '.') or program.startswith(('XtalRefine', 'CrystalRefine-GPU')):
        return False
    clean_metadata(block, gpu=False)
    _write_model(path, model, '.engine-clean.tmp')
    return True


def install(OV):
    """Keep native Report's address auto-fill from erasing manual metadata edits."""
    import CifInfo
    extraction = CifInfo.ExtractCifInfo
    if not hasattr(extraction, '_xtr_original_exclude_cif_items'):
        extraction._xtr_original_exclude_cif_items = extraction.exclude_cif_items
    def exclude_cif_items(self, block):
        value = extraction._xtr_original_exclude_cif_items(self, block)
        if OV.GetParam('snum.refinement.program') == 'XtalRefine':
            for key in list(block.keys()):
                if _calculated_key(key):
                    del block[key]
        return value
    extraction.exclude_cif_items = exclude_cif_items
    cls = CifInfo.CifTools
    if not hasattr(cls, '_xtr_original_update_manageable'):
        cls._xtr_original_update_manageable = cls.update_manageable
    def update_manageable(self):
        program = OV.GetParam('snum.refinement.program')
        stem = os.path.splitext(OV.FileFull())[0]
        if program != 'XtalRefine':
            return cls._xtr_original_update_manageable(self)
        before = self.cif_block.deepcopy()
        explicit = list(OV.GetParam('snum.metacif.user_modified') or [])
        explicit += list(OV.GetParam('snum.metacif.user_added') or [])
        try:
            return cls._xtr_original_update_manageable(self)
        finally:
            _restore_edits(self.cif_block, before, explicit)
            clean_metadata(self.cif_block, gpu=True)
            restore_calculated_values(self.cif_block, stem, program, OV.HKLSrc(), include_archives=False)
            for archive_key in tuple(OWNED_SHELX_KEYS) + tuple(LEGACY_ARCHIVE_KEYS):
                for existing in list(self.cif_block.keys()):
                    if existing.lower() == archive_key:
                        del self.cif_block[existing]
    cls.update_manageable = update_manageable


_last_metadata_parse = (None, None)


def _read_cif_for_metadata(path):
    """Skip protected multi-megabyte embedded RES/HKL/FAB archive blocks when reading metadata."""
    try:
        if os.path.getsize(path) > 65536:
            with open(path, 'r', encoding='utf-8-sig', errors='strict') as stream:
                raw = stream.read().replace('\r\n', '\n')
            # The previous generated CIF was already parsed and validated.
            # Match its entire normalized content, never just path or mtime.
            digest, parsed = _last_metadata_parse
            if parsed is not None and hashlib.sha256(raw.encode('utf-8')).digest() == digest:
                return parsed.deepcopy()
            head_text, _, _ = detach_tail_archives(raw)
            if head_text is not None:
                res_pos = head_text.find('\n_shelx_res_file\n;\n')
                if res_pos >= 0:
                    head_text = _EMBEDDED_ARCHIVE_RE.sub('', head_text)
                return cif.reader(input_string=head_text, strict=True).model()
            if ('_shelx_hkl_file' in raw or '_shelx_fab_file' in raw or
                    '_iucr_refine_reflections_details' in raw):
                trimmed = _EMBEDDED_ARCHIVE_RE.sub('', raw)
                if len(trimmed) < len(raw):
                    return cif.reader(input_string=trimmed, strict=True).model()
    except Exception:
        pass
    return cif.reader(file_path=path, strict=True).model()


def capture(OV, olx):
    """Commit Olex2's editor BEFORE the model is exported/reloaded."""
    import CifInfo
    name = OV.ModelSrc(force_cif_data=True)
    result = cif.model.block()
    provenance = {}
    old = os.path.splitext(OV.FileFull())[0] + '.cif'
    old_is_xtr = False
    if os.path.isfile(old):
        try:
            old_block = select_block(_read_cif_for_metadata(old), name, old)
            old_is_xtr = str(old_block.get('_computing_structure_refinement', '')).startswith(('XtalRefine', 'CrystalRefine-GPU'))
            add_metadata(result, old_block, provenance=provenance, origin=old)
        except (ValueError, RuntimeError) as error:
            print('Previous CIF metadata ignored: ' + str(error).encode('ascii', 'backslashreplace').decode('ascii'))
    sources = list(OV.GetCifMergeFilesList() or [])
    stem = os.path.splitext(OV.FileFull())[0]
    for suffix in ('.pcf', '.cif_od'):
        sidecar = stem + suffix
        if os.path.isfile(sidecar) and sidecar not in sources:
            sources.insert(0, sidecar)
    for path in sources:
        if path and os.path.isfile(path):
            add_metadata(result, select_block(_read_cif_for_metadata(path), name, path),
                         provenance=provenance, origin=path)
    explicit = list(OV.GetParam('snum.metacif.user_modified') or [])
    explicit += list(OV.GetParam('snum.metacif.user_added') or [])
    before = None
    if olx.cif_model:
        before = select_block(olx.cif_model, name, 'active Olex2 metadata').deepcopy()
    native = CifInfo.SaveCifInfo()
    active = native.cif_block
    stripped_archives = False
    for existing in list(active.keys()):
        if existing.lower() in OWNED_SHELX_KEYS or existing.lower() in LEGACY_ARCHIVE_KEYS:
            del active[existing]
            stripped_archives = True
    if before is not None:
        _restore_edits(active, before, explicit)
        native.write_metacif_file()
    elif stripped_archives:
        native.write_metacif_file()
    add_metadata(result, active, explicit, live=True, provenance=provenance,
                 origin='active Olex2 metadata')
    if old_is_xtr:
        for auto_key in ('_chemical_formula_moiety', '_diffrn_radiation_type'):
            info = provenance.get(auto_key)
            if info and info.get('source') == old and not info.get('explicit_edit'):
                for existing in list(result.keys()):
                    if existing.lower() == auto_key:
                        del result[existing]
                del provenance[auto_key]
    removed = list(OV.GetParam('snum.metacif.user_removed') or [])
    for key in removed:
        if not allowed(key):
            continue
        in_loop = key in result.loops or any(key in loop for loop in result.loops.values())
        if key in result:
            del result[key]
        if not in_loop:
            result[key] = '?'
        provenance[key.lower()] = {'source': 'active Olex2 metadata', 'explicit_removal': True}
    result._xtr_metadata_provenance = provenance
    return result


def _valid_semicolon_payload(payload):
    if not payload.isascii():
        return False
    if payload.startswith(';') or '\n;' in payload:
        return False
    for line in payload.split('\n'):
        if len(line) > 2048:
            return False
    return True


def _wrap_long_cif_lines(cif_text):
    """Wrap iotbx.cif single-line loop rows > 80 chars outside semicolon blocks (fixes 802_ALERT_4_G)."""
    out = []
    in_semi = False
    for line in cif_text.split('\n'):
        if line.startswith(';'):
            in_semi = not in_semi
            out.append(line)
            continue
        if in_semi or len(line) <= 80 or line.lstrip().startswith('#'):
            out.append(line)
            continue
        # Only wrap outside quotes at whitespace boundary <= 80 columns
        rest = line
        while len(rest) > 80:
            in_sq = False
            in_dq = False
            split_at = -1
            limit = min(len(rest), 80)
            for idx in range(limit):
                ch = rest[idx]
                if ch == "'" and not in_dq and (idx + 1 == len(rest) or rest[idx + 1].isspace() or idx == 0 or rest[idx - 1].isspace()):
                    in_sq = not in_sq
                elif ch == '"' and not in_sq and (idx + 1 == len(rest) or rest[idx + 1].isspace() or idx == 0 or rest[idx - 1].isspace()):
                    in_dq = not in_dq
                elif ch in (' ', '\t') and not in_sq and not in_dq and idx > 2:
                    split_at = idx
            if split_at <= 2:
                break
            out.append(rest[:split_at].rstrip())
            rest = '  ' + rest[split_at:].lstrip()
        out.append(rest)
    return '\n'.join(out)


def sync_fcf_block_name(cif_path, block_name=None):
    """Keep companion <stem>.fcf data_<block> identical to <stem>.cif for PLATON SQUEEZE & TwinRotMat."""
    if not cif_path or not os.path.isfile(cif_path):
        return False
    if not block_name:
        try:
            with open(cif_path, 'r', encoding='utf-8-sig', errors='replace') as stream:
                head = stream.read(4096)
            m = re.search(r'(?m)^data_(\S+)', head)
            if m:
                block_name = m.group(1).strip()
        except OSError:
            return False
    if not block_name:
        return False
    stem = os.path.splitext(cif_path)[0]
    changed_any = False
    for ext in ('.fcf', '.intensities.fcf', '.phases.fcf'):
        fcf_path = stem + ext
        if not os.path.isfile(fcf_path):
            continue
        try:
            with open(fcf_path, 'r', encoding='utf-8-sig', errors='replace') as stream:
                head = stream.read(2048)
            m = re.search(r'(?m)^data_(\S+)', head)
            if not m or m.group(1).strip() == block_name:
                continue
            with open(fcf_path, 'r', encoding='utf-8-sig', errors='replace') as stream:
                full_fcf = stream.read()
            updated = re.sub(r'(?m)^data_\S+', 'data_' + block_name, full_fcf, count=1)
            tmp_fcf = fcf_path + '.sync.tmp'
            with open(tmp_fcf, 'w', encoding='utf-8', newline='\n') as out_stream:
                out_stream.write(updated)
            os.replace(tmp_fcf, fcf_path)
            changed_any = True
        except OSError as err:
            raise RuntimeError('FCF block name update failed: ' + fcf_path) from err
    return changed_any


def _write_model(path, model, suffix, appended_tail=''):
    global _last_metadata_parse
    import io
    temporary = path + suffix
    block_name = next(iter(model.keys())) if len(model) == 1 else None
    try:
        buf = io.StringIO()
        model.show(out=buf)
        wrapped_body = _wrap_long_cif_lines(buf.getvalue())
        with open(temporary, 'w', encoding='ascii', newline='\n') as target:
            target.write('#\\#CIF_1.1\n')
            target.write(wrapped_body)
        checked = cif.reader(file_path=temporary, strict=True).model()
        if appended_tail:
            with open(temporary, 'a', encoding='ascii', newline='\n') as target:
                target.write(appended_tail)
        os.replace(temporary, path)
        sync_fcf_block_name(path, block_name)
        if appended_tail and len(wrapped_body) < 2**20:
            signature = hashlib.sha256(b'#\\#CIF_1.1\n')
            signature.update(wrapped_body.encode('ascii'))
            signature.update(appended_tail.encode('ascii'))
            # Match the metadata reader's exclusion of embedded instructions.
            if '\n_shelx_res_file\n;\n' in wrapped_body:
                for record in checked.values():
                    for key in ('_shelx_res_file', '_shelx_res_checksum',
                                '_iucr_refine_instructions_details', '_iucr_refine_reflections_details'):
                        if key in record:
                            del record[key]
            _last_metadata_parse = (signature.digest(), checked)
    finally:
        if os.path.isfile(temporary):
            os.remove(temporary)


def detach_tail_archives(raw_text):
    """Detach trailing _shelx_hkl_file and optional _shelx_fab_file blocks for fast CIF parsing."""
    pos = raw_text.find('\n_shelx_hkl_file')
    if pos < 0:
        return None, '', None
    tail_match = _TAIL_ARCHIVE_RE.match(raw_text, pos)
    if not tail_match:
        return None, '', None
    hkl_val = tail_match.group(1)
    fab_val = tail_match.group(3)
    if not _valid_semicolon_payload(hkl_val):
        return None, '', None
    if fab_val is not None and not _valid_semicolon_payload(fab_val):
        return None, '', None
    hkl_csum = str(shelx_checksum(hkl_val))
    head_text = raw_text[:tail_match.start()] + '\n'
    tail_parts = [
        '\n_shelx_hkl_file\n;\n' + hkl_val + '\n;\n_shelx_hkl_checksum ' + hkl_csum + '\n'
    ]
    extra_calc = {
        '_shelx_hkl_checksum': hkl_csum,
    }
    if fab_val is not None:
        fab_csum = str(shelx_checksum(fab_val))
        tail_parts.append('_shelx_fab_file\n;\n' + fab_val + '\n;\n_shelx_fab_checksum ' + fab_csum + '\n')
        extra_calc['_shelx_fab_checksum'] = fab_csum
    return head_text, ''.join(tail_parts), extra_calc


def merge(path, metadata, res_path=None):
    with open(path, 'r', encoding='utf-8-sig') as raw_stream:
        raw_text = raw_stream.read().replace('\r\n', '\n')
    head_text, appended_tail, extra_calc = detach_tail_archives(raw_text)
    if head_text is not None:
        model = cif.reader(input_string=head_text, strict=True).model()
    else:
        model = cif.reader(file_path=path, strict=True).model()
    if len(model) != 1:
        raise ValueError('Refinement output must contain exactly one CIF data block')
    block = next(iter(model.values()))
    has_abin = False
    if res_path and os.path.isfile(res_path):
        with open(res_path, encoding='utf-8-sig') as source:
            disk_raw = source.read()
        has_abin = bool(_ABIN_RES_RE.search(re.sub(r'=\s*\r?\n\s*', ' ', disk_raw)))
        if '_shelx_res_file' in block:
            disk_clean = _strip_hklsrc_rem(disk_raw).replace('\r\n', '\n').replace('\r', '\n').strip('\n')
            current_embedded = str(block.get('_shelx_res_file', '')).replace('\r\n', '\n').replace('\r', '\n').strip('\n')
            if disk_clean and current_embedded != disk_clean and 'DISP ' not in disk_clean.upper():
                formatted_res = _format_shelx_archive_res(disk_clean)
                block['_shelx_res_file'] = '\n' + formatted_res + '\n'
                block['_shelx_res_checksum'] = str(shelx_checksum(formatted_res))
            elif '_shelx_res_checksum' not in block:
                block['_shelx_res_checksum'] = str(shelx_checksum(current_embedded))
    else:
        has_abin = ('_shelx_fab_file' in block or (extra_calc is not None and ('_shelx_fab_checksum' in extra_calc or '_shelx_fab_file' in extra_calc)))

    active_mask_prefix = None
    if has_abin:
        block_keys_lower = [k.lower() for k in block.keys()] + [k.lower() for lp in block.loops.values() for k in lp.keys()]
        if any(k.startswith('_platon_squeeze_') for k in block_keys_lower):
            active_mask_prefix = '_platon_squeeze_'
            _strip_mask_items(block, ('_smtbx_masks_',))
        elif any(k.startswith('_smtbx_masks_') for k in block_keys_lower):
            active_mask_prefix = '_smtbx_masks_'
            _strip_mask_items(block, ('_platon_squeeze_',))
    else:
        _strip_mask_items(block)
        for fab_key in ('_shelx_fab_file', '_shelx_fab_checksum'):
            for existing in list(block.keys()):
                if existing.lower() == fab_key:
                    del block[existing]

    for key in list(block.keys()):
        lower = key.lower()
        if (lower.startswith('_shelx_') and lower not in OWNED_SHELX_KEYS) or lower in LEGACY_ARCHIVE_KEYS:
            del block[key]
    for key, value in metadata.items():
        if isinstance(value, str) and allowed(key):
            lower = key.lower()
            if lower.startswith(MASK_PREFIXES):
                if not has_abin:
                    continue
                if active_mask_prefix and not lower.startswith(active_mask_prefix):
                    continue
                if value in MISSING and block.get(key) not in MISSING:
                    continue
            if lower in ('_refine_special_details', '_reflns_special_details') and block.get(key) not in MISSING:
                if value in MISSING:
                    continue
                value = block[key] + '\n\nOlex2 refinement notes:\n' + value
            block[key] = value
    for loop in metadata.loops.values():
        loop_keys_lower = [k.lower() for k in loop.keys()]
        if any(k.startswith(MASK_PREFIXES) for k in loop_keys_lower):
            if not has_abin:
                continue
            if active_mask_prefix and not all(k.startswith(active_mask_prefix) for k in loop_keys_lower):
                continue
        if all(allowed(key) for key in loop.keys()):
            for old_name, old_loop in list(block.loops.items()):
                if {k.lower() for k in old_loop.keys()} & set(loop_keys_lower):
                    del block[old_name]
            block.add_loop(loop.deepcopy())
    _write_model(path, model, '.metadata.tmp', appended_tail=appended_tail)
    if res_path:
        provenance = getattr(metadata, '_xtr_metadata_provenance', None)
        extra_fields = ({'metadata_provenance': provenance}
                        if provenance is not None else None)
        remember_calculated_values(path, res_path, preparsed_block=block,
                                   extra_calculated=extra_calc,
                                   extra_summary_fields=extra_fields)
    print('CIF metadata: %d fields, %d loops read from Olex2 and merged.' %
          (len(metadata), len(metadata.loops)))
