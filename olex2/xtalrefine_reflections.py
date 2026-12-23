"""Reflection diagnostics attached to the current saved XtalRefine result."""
import hashlib
import csv
import json
import math
import os
import re

BEGIN = '<!--XTR-REFLECTIONS-BEGIN-->'
END = '<!--XTR-REFLECTIONS-END-->'

def sync_bad_reflections(OV):
    """Populate Info/Bad Reflections from the last saved, matching result."""
    if OV.GetParam('snum.refinement.program') != 'XtalRefine':
        return False
    import olex
    import olex_core
    stem = os.path.splitext(OV.FileFull())[0]
    try:
        import xtalrefine_cif
        summary = xtalrefine_cif.matching_summary(stem, OV.HKLSrc(), allow_legacy=True)
        if summary is None:
            raise ValueError('diagnostics do not match the saved RES and HKL')
        rows = []
        with open(stem + '.outliers.csv', encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream):
                if row['used_in_refinement'] != '1' or row['outlier_candidate'] != '1':
                    continue
                observed, calculated, weighted = (float(row[key]) for key in
                    ('Fo2_used', 'Fc2', 'weighted_delta'))
                sigma = abs((observed - calculated) / weighted)
                if not all(math.isfinite(value) for value in (observed, calculated, weighted, sigma)) or sigma <= 0:
                    raise ValueError('invalid reflection diagnostic values')
                rows.append((abs(weighted), (int(row['h']), int(row['k']), int(row['l']),
                                             observed, calculated, sigma)))
        rows.sort(key=lambda item: item[0], reverse=True)
    except (OSError, ValueError, KeyError, ZeroDivisionError) as error:
        olex_core.SetBadReflections(iter([]), False)
        olex.writeImage('badrefs.htm', b'<p>XtalRefine: no matching saved reflection diagnostics. Refine to update.</p>', 1)
        print('XtalRefine Bad Reflections unavailable: ' + str(error).encode('ascii', 'backslashreplace').decode('ascii'))
        return False
    # The engine already supplies its exact OMIT indices. In particular, MERG 0
    # indices must not be standardised by Olex2 into a different reflection.
    olex_core.SetBadReflections(iter(item[1] for item in rows), False)
    note = ('<p>XtalRefine: last saved refinement; Error/esd = '
            'sqrt(w)*(Fo2-Fc2), using the refinement weight. '
            'Active candidates with |Error/esd| &gt;= 4; no automatic OMIT.</p>')
    if rows:
        table = olex.readImage('badrefs.htm')
        if isinstance(table, bytes):
            table = table.decode('utf-8')
        # Replace the native SHELXL-specific residual definition with this
        # engine's definition; retain Olex2's rows and OMIT/Edit links.
        end = table.rfind('</tr>')
        if end >= 0:
            table = table[:end + len('</tr>')]
        olex.writeImage('badrefs.htm', (table + note).encode('utf-8'), 1)
    else:
        # Olex2's empty-list callback leaves the previous HTML unchanged.
        olex.writeImage('badrefs.htm', ('<p>No active outlier candidates.</p>' + note).encode('utf-8'), 1)
    return True

def digest(path):
    import xtalrefine_cif
    return xtalrefine_cif._digest(path)

def validate_inputs(summary, hkl_path, fab_path=None):
    if not hkl_path or digest(hkl_path) != summary.get('hkl_sha256'):
        raise ValueError('HKL changed after it was read. Rerun refinement before publishing.')
    if bool(fab_path) != bool(summary.get('abin')):
        raise ValueError('Mask state differs from the refinement snapshot')
    if fab_path and digest(fab_path) != summary.get('fab_sha256'):
        raise ValueError('FAB changed after it was read. Rerun refinement before publishing.')


def refresh_signature(stem, hkl_path=None, fab_path=None, original_res_hash=None):
    """Only the bridge's external-link edit may change the saved RES hash."""
    summary_path = stem + '.reflection-summary.json'
    html_path = stem + '.outliers.html'
    with open(summary_path, encoding='utf-8-sig') as stream:
        summary = json.load(stream)
    validate_inputs(summary, hkl_path, fab_path)
    res_hash = digest(stem + '.res')
    if (original_res_hash or res_hash) != summary.get('res_sha256'):
        raise ValueError('RES does not match engine output')
    update_links = (summary.get('hkl_source') != os.path.abspath(hkl_path) or
                    (fab_path and summary.get('fab_source') != os.path.abspath(fab_path)))
    if summary['res_sha256'] != res_hash or update_links:
        summary['res_sha256'] = res_hash
        summary['hkl_source'] = os.path.abspath(hkl_path)
        if fab_path:
            summary['fab_source'] = os.path.abspath(fab_path)
        with open(summary_path, 'w', encoding='utf-8') as stream:
            json.dump(summary, stream, indent=2)
    with open(html_path, encoding='utf-8-sig') as stream:
        text = stream.read()
    revised = re.sub(r'data-xtr-res-sha256="[a-f0-9]+"',
                  'data-xtr-res-sha256="' + summary['res_sha256'] + '"', text)
    if revised != text:
        with open(html_path, 'w', encoding='utf-8') as stream:
            stream.write(revised)
    return summary

def fragment(stem, hkl_path=None):
    try:
        import xtalrefine_cif
        if xtalrefine_cif.matching_summary(stem, hkl_path) is None:
            return ''
        with open(stem + '.outliers.html', encoding='utf-8-sig') as stream:
            text = stream.read()
        return BEGIN + text.split(BEGIN, 1)[1].split(END, 1)[0] + END
    except (OSError, ValueError, KeyError, IndexError):
        return ''

def restore_selection_details(stem, program=None, hkl_path=None):
    """Native Report merges user metadata; restore only our calculated block."""
    path = stem + '.cif'
    if not os.path.isfile(path):
        return False
    import xtalrefine_cif
    summary = xtalrefine_cif.matching_summary(stem, hkl_path)
    if summary is None:
        return False
    from iotbx import cif
    model = cif.reader(file_path=path, strict=True).model()
    if len(model) != 1:
        raise ValueError('Expected one current refinement CIF block')
    block = next(iter(model.values()))
    if program is None:
        program = str(block.get('_computing_structure_refinement', ''))
    if not str(program).startswith('XtalRefine'):
        return False
    old = str(block.get('_reflns_special_details', '?'))
    user = xtalrefine_cif._without_generated_notes(old, xtalrefine_cif.SELECTION_BEGIN, xtalrefine_cif.SELECTION_END)
    if user in ('?', '.'):
        user = ''
    details = summary.get('selection_details')
    if not details:
        details = ('[XTR_REFLECTION_SELECTION_BEGIN]\n'
                   'Raw reflections: {raw_reflections}; excluded input rows: {excluded_input_rows}; '
                   'retained: {retained_reflections}; refined: {refined_reflections}; '
                   'negative intensities floored: {floored_raw_intensities}.\n').format(**summary)
        details += 'Instructions: ' + ('; '.join(summary['instructions']) or 'default OMIT -2 180; no SHEL limits')
        details += '. No automatic outlier omission.\n[XTR_REFLECTION_SELECTION_END]'
    block['_reflns_special_details'] = details + ('\n\n' + user if user else '')
    xtalrefine_cif.restore_calculated_values(block, stem, program, hkl_path)
    xtalrefine_cif._write_model(path, model, '.reflection-note.tmp')
    return True


def augment_report(stem, program=None, hkl_path=None):
    """Add the validated table once; never reuse a stale RES's diagnostics."""
    path = stem + '_tables.html'
    if not os.path.isfile(path):
        return False
    extra = fragment(stem, hkl_path) if program in (None, 'XtalRefine') else ''
    with open(path, encoding='utf-8-sig') as stream:
        text = stream.read()
    text = re.sub(re.escape(BEGIN) + r'.*?' + re.escape(END), '', text, flags=re.S)
    text = re.sub(r'<!--CRG-REFLECTIONS-BEGIN-->.*?<!--CRG-REFLECTIONS-END-->', '', text, flags=re.S)
    if extra:
        match = re.search(r'</body\s*>', text, re.I)
        text = text[:match.start()] + extra + text[match.start():] if match else text + extra
    with open(path, 'w', encoding='utf-8') as stream:
        stream.write(text)
    if extra:
        restore_selection_details(stem, program, hkl_path)
    return bool(extra)

def install(OV):
    import olx
    # Native RES loading restores the program PHIL before notifying listeners.
    # Keep exactly one callback when the plugin is reloaded in a live session.
    if not hasattr(olx, 'FileChangeListeners'):
        olx.FileChangeListeners = []
    previous = globals().get('_bad_reflections_listener')
    if previous in olx.FileChangeListeners:
        olx.FileChangeListeners.remove(previous)
    def loaded(filetype):
        if filetype == 'structure':
            sync_bad_reflections(OV)
    globals()['_bad_reflections_listener'] = loaded
    olx.FileChangeListeners.append(loaded)
    import CifInfo
    import gui.report as native_report
    # Native report templates already call the registered references_html hook.
    # Append a separate diagnostics section after the unchanged reference list.
    import Report as citations
    cls = CifInfo.ExtractCifInfo
    if hasattr(cls, '_xtr_original_report_section'):
        cls.get_html_report_section = cls._xtr_original_report_section
    if not hasattr(citations, '_xtr_original_references_html'):
        citations._xtr_original_references_html = citations.references_html
    def references_html():
        import xtalrefine_cif
        stem = os.path.splitext(OV.FileFull())[0]
        if OV.GetParam('snum.refinement.program') == 'XtalRefine':
            extra = fragment(stem, OV.HKLSrc())
            if extra:
                restore_selection_details(stem, 'XtalRefine', OV.HKLSrc())
        else:
            extra = ''
        text = citations._xtr_original_references_html()
        if extra:
            text += extra
        return text
    citations.references_html = references_html
    OV.registerFunction(references_html, False, 'report')
    if not hasattr(native_report, '_xtr_original_create_report'):
        native_report._xtr_original_create_report = native_report.create_report
    def create_report():
        # The only trusted snapshot is captured after the engine/metadata merge.
        # Taking a new snapshot here would sign values already overwritten by
        # Metadata or a prior native Report as if the engine had calculated them.
        value = native_report._xtr_original_create_report()
        stem = os.path.splitext(OV.FileFull())[0]
        if OV.GetParam('snum.refinement.program') == 'XtalRefine':
            augment_report(stem, 'XtalRefine', OV.HKLSrc())
        return value
    native_report.create_report = create_report
    OV.registerFunction(create_report, False, 'gui')
