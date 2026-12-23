"""XtalRefine bridge for Olex2's embedded Python 3.

Install with install_olex2.ps1 and restart Olex2. See docs/INSTALL.md.
Call with: spy.xtr.refine(10)  or  spy.xtr.refine(10,cpu)
Session settings: spy.xtr.backend(auto), spy.xtr.backend(cpu), spy.xtr.backend(gpu).
Updates the current project in place; archives prior files in xtalrefine_history.
"""
from __future__ import print_function
import atexit
import datetime
import importlib
import html
import json
import os
import queue
import re
import shutil
import subprocess
import sys
import threading
import time
import traceback
import textwrap
import xtalrefine_peaks as peak_sites

import olx
from olexFunctions import OV
import xtalrefine_workflow as workflow
workflow = importlib.reload(workflow)
import xtalrefine_results as results
results = importlib.reload(results)
import xtalrefine_cif as cif_metadata
cif_metadata = importlib.reload(cif_metadata)
import xtalrefine_reflections as reflection_reports
reflection_reports = importlib.reload(reflection_reports)
import xtalrefine_mask as solvent_mask
solvent_mask = importlib.reload(solvent_mask)

VERSION = '0.14.0-beta.1'
_BACKEND = str(getattr(sys, '_xtr_backend', 'auto')).lower()
_FULL_AUDIT = bool(getattr(sys, '_xtr_full_audit', False))
_NATIVE_COMPAT = bool(getattr(sys, '_xtr_native_compat', False))
_PACKAGE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_EXECUTABLE = os.path.join(_PACKAGE, 'XtalRefine.exe')
_RUNNING = False
_LAST_LOG = globals().get('_LAST_LOG')
_WORKER = globals().get('_WORKER')
_WORKER_LOCK = globals().get('_WORKER_LOCK') or threading.Lock()


def _stop_worker():
    global _WORKER
    with _WORKER_LOCK:
        state = _WORKER
        _WORKER = None
        if state:
            _dispose_worker(state['proc'], state['thread'], graceful=True)


def _dispose_worker(proc, reader, graceful=False):
    """Reap the child and its pipes even after a failed READY handshake."""
    if graceful and proc.poll() is None:
        try:
            proc.stdin.write(b'QUIT\n')
            proc.stdin.flush()
            proc.wait(timeout=1.5)
        except (OSError, ValueError, subprocess.TimeoutExpired):
            pass
    if proc.poll() is None:
        try:
            proc.kill()
            proc.wait(timeout=1.0)
        except (OSError, subprocess.TimeoutExpired):
            pass
    reader.join(timeout=1.0)
    for stream in (proc.stdin, proc.stdout):
        try:
            stream.close()
        except OSError:
            pass


if not globals().get('_ATEXIT_REGISTERED'):
    atexit.register(_stop_worker)
    _ATEXIT_REGISTERED = True


def _ensure_worker_locked(mode, timeout=30.0):
    global _WORKER
    exe_norm = os.path.normcase(os.path.abspath(_EXECUTABLE))
    if not os.path.isfile(_EXECUTABLE):
        raise RuntimeError('XtalRefine.exe not found: ' + _EXECUTABLE)
    st = os.stat(_EXECUTABLE)
    # Do not reuse an automatic CPU fallback for an explicit GPU request.
    exe_sig = (exe_norm, getattr(st, 'st_mtime_ns', st.st_mtime), st.st_size, mode)
    if _WORKER is not None:
        proc = _WORKER.get('proc')
        if proc is not None and proc.poll() is None and _WORKER.get('sig') == exe_sig:
            return _WORKER
        _dispose_worker(proc, _WORKER['thread'], graceful=True)
        _WORKER = None
    info = subprocess.STARTUPINFO()
    info.dwFlags |= subprocess.STARTF_USESHOWWINDOW
    proc = subprocess.Popen(
        [_EXECUTABLE, '--worker', '--backend', mode],
        cwd=_PACKAGE,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        startupinfo=info,
        creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0),
    )
    q = queue.Queue()
    def _reader():
        try:
            for raw in iter(proc.stdout.readline, b''):
                q.put(raw)
        except Exception as err:
            q.put(err)
        finally:
            q.put(None)
    t = threading.Thread(target=_reader, name='XtalRefine-worker-stdout', daemon=True)
    t.start()
    deadline = time.monotonic() + timeout
    startup_lines = []
    while True:
        rem = deadline - time.monotonic()
        if rem <= 0:
            _dispose_worker(proc, t)
            raise RuntimeError('XtalRefine worker initialization timed out')
        try:
            item = q.get(timeout=min(0.2, rem))
        except queue.Empty:
            continue
        if item is None:
            _dispose_worker(proc, t)
            raise RuntimeError('XtalRefine worker exited during startup: ' + ''.join(startup_lines))
        if isinstance(item, Exception):
            _dispose_worker(proc, t)
            raise item
        txt = item.decode('utf-8', errors='replace').replace('\r\n', '\n')
        if txt.startswith('__XTR_WORKER_READY__\t'):
            device_name = txt.split('\t', 1)[1].strip()
            break
        startup_lines.append(txt)
    cpu = device_name == 'CPU FP64'
    if not device_name or (mode == 'gpu' and cpu):
        _dispose_worker(proc, t)
        raise RuntimeError('Unexpected XtalRefine worker backend: ' + device_name)
    if cpu and not any('warn' in line.lower() for line in startup_lines):
        startup_lines.append('WARNING: Automatic backend selected CPU FP64. GPU unavailable.\n')
    _WORKER = {'proc': proc, 'sig': exe_sig, 'queue': q, 'thread': t,
               'backend': 'cpu' if cpu else 'gpu', 'startup': startup_lines}
    return _WORKER


def _prewarm_worker():
    try:
        with _WORKER_LOCK:
            if _BACKEND in ('auto', 'gpu'):
                _ensure_worker_locked(_BACKEND, timeout=30.0)
    except Exception:
        # Prewarming is optional. Retry and report failures on the calling
        # thread when a job starts. Background threads must not access Olex2.
        return


def _run_worker_job(job_args, log_path, emit, refresh=None, timeout=600):
    global _WORKER
    job_args = list(job_args)
    index = job_args.index('--backend') + 1
    mode = job_args[index]
    with _WORKER_LOCK:
        worker = _ensure_worker_locked(mode, timeout=30.0)
        proc = worker['proc']
        q = worker['queue']
        while True:
            try:
                stale = q.get_nowait()
                if stale is None:
                    _dispose_worker(proc, worker['thread'])
                    _WORKER = None
                    worker = _ensure_worker_locked(mode, timeout=30.0)
                    proc = worker['proc']
                    q = worker['queue']
                    break
            except queue.Empty:
                break
        job_args[index] = worker['backend']
        if any(re.search(r'[\t\r\n]', str(arg)) for arg in job_args):
            raise ValueError('Worker arguments must be single lines without tabs.')
        payload = ('\t'.join(str(a) for a in job_args) + '\n').encode('utf-8')
        deadline = time.monotonic() + timeout
        last_refresh = time.monotonic()
        lines = []
        returncode = 2
        try:
            proc.stdin.write(payload)
            proc.stdin.flush()
            with open(log_path, 'w', encoding='utf-8', newline='\n') as stream:
                # Display worker startup diagnostics on Olex2's calling thread.
                for line in worker['startup']:
                    lines.append(line)
                    stream.write(line)
                    emit(line.rstrip('\r\n'))
                stream.flush()
                done = False
                while not done:
                    remaining = deadline - time.monotonic()
                    if remaining <= 0:
                        raise subprocess.TimeoutExpired(job_args, timeout)
                    try:
                        first = q.get(timeout=min(0.05, remaining))
                    except queue.Empty:
                        # Pump native events only while a job is still pending.
                        # On Windows OV.Refresh() can block for seconds. A final
                        # repaint here would also run before the RES is loaded.
                        if refresh is not None and time.monotonic() - last_refresh >= 0.75:
                            refresh()
                            last_refresh = time.monotonic()
                        continue
                    batch = [first]
                    while True:
                        try:
                            batch.append(q.get_nowait())
                        except queue.Empty:
                            break
                    emitted_any = False
                    for raw in batch:
                        if raw is None:
                            raise RuntimeError('XtalRefine worker terminated unexpectedly')
                        if isinstance(raw, Exception):
                            raise raw
                        text = raw.decode('utf-8', errors='replace').replace('\r\n', '\n')
                        if text.startswith('__XTR_WORKER_DONE__\t'):
                            returncode = int(text.split('\t', 1)[1].strip())
                            done = True
                            break
                        lines.append(text)
                        stream.write(text)
                        emit(text.rstrip('\r\n'))
                        emitted_any = True
                    if emitted_any:
                        stream.flush()
            return returncode, ''.join(lines), worker['backend']
        except Exception:
            _dispose_worker(proc, worker['thread'])
            _WORKER = None
            raise


def _sync_absolute_statistics(values):
    for value, su, parameter in (('Flack_x', 'Flack_su', 'flack_str'),
                                 ('Hooft_y', 'Hooft_su', 'hooft_str')):
        estimate, error = values.get(value), values.get(su)
        formatted = None
        if estimate is not None and error is not None and error >= 0:
            formatted = results.format_with_su(estimate, error)
        OV.SetParam('snum.refinement.' + parameter, formatted)
    OV.SetParam('snum.refinement.parson_str', None)


def _sync_shift_statistics(values):
    for src, dst in (('Shift_site_max', 'max_shift_site'),
                     ('Shift_site_atom', 'max_shift_site_atom'),
                     ('Shift_max_atom', 'max_shift_over_esd_atom'),
                     ('Shift_u_max', 'max_shift_u'),
                     ('Shift_u_atom', 'max_shift_u_atom')):
        val = values.get(src) if values else None
        OV.SetParam('snum.refinement.' + dst, val if val is not None and val != '' else None)


def _build_shift_hos_tooltip_and_href(values):
    shift_max = values.get('Shift_max') if values else None
    if shift_max is None:
        return None, None
    shift_signed = values.get('Shift_max_signed')
    if shift_signed is None:
        shift_signed = shift_max
    param_lbl = values.get('Shift_max_param') or 'parameter'
    atom_lbl = values.get('Shift_max_atom')
    cause_lbl = values.get('Shift_max_cause')
    site_max = values.get('Shift_site_max')
    site_atom = values.get('Shift_site_atom')
    u_signed = values.get('Shift_u_signed')
    if u_signed is None:
        u_signed = values.get('Shift_u_max')
    u_atom = values.get('Shift_u_atom')

    lines = ['Max shift/s.u. = %+.3f for %s' % (shift_signed, param_lbl)]
    if cause_lbl and shift_max >= 0.001:
        lines.append('Cause: %s' % cause_lbl)
    extra = []
    if site_max is not None and site_atom:
        extra.append('Max. shift = %.4f A for %s' % (site_max, site_atom))
    if u_signed is not None and u_atom:
        extra.append('Max. dU = %+.4f for %s' % (u_signed, u_atom))
    if extra:
        lines.append(' | '.join(extra))
    if atom_lbl:
        if shift_max >= 0.005:
            lines.append('Click to select %s and print XL shift diagnostics' % atom_lbl)
            raw_href = 'sel %s>>spy.xtr.shifts()' % atom_lbl
        else:
            lines.append('Click to select %s' % atom_lbl)
            raw_href = 'sel %s' % atom_lbl
    else:
        lines.append('Click to print XL shift & correlation diagnostics')
        raw_href = 'spy.xtr.shifts()'
    tooltip = '&#013;- '.join(html.escape(item, quote=True) for item in lines)
    return tooltip, html.escape(raw_href, quote=True)


def _install_absolute_panel():
    import Analysis
    if not hasattr(Analysis, '_xtr_original_make_HOS_html'):
        Analysis._xtr_original_make_HOS_html = Analysis.HOS_instance.make_HOS_html
    def make_HOS_html():
        hos = Analysis.HOS_instance
        original = Analysis._xtr_original_make_HOS_html
        if hos.scope != 'refinement' or OV.GetParam('snum.refinement.program') != 'XtalRefine':
            return original()
        # Native HOS uses one historic field for Flack/Parsons/Hooft. Show two
        # explicitly labelled results so the CIF Flack tag cannot be mistaken
        # for the separately computed Hooft y.
        try:
            values = results.read(os.path.splitext(OV.FileFull())[0] + '.res')
        except (OSError, ValueError):
            values = {}
        _sync_absolute_statistics(values)
        _sync_shift_statistics(values)
        hooft = OV.GetParam('snum.refinement.hooft_str')
        flack = OV.GetParam('snum.refinement.flack_str')
        OV.SetParam('snum.refinement.hooft_str', None)
        try:
            original()
        finally:
            OV.SetParam('snum.refinement.hooft_str', hooft)
        tooltip, shift_href = _build_shift_hos_tooltip_and_href(values)
        if tooltip and shift_href and getattr(hos, 'hos_text', None):
            hos.hos_text = re.sub(
                r'<a\s+target="[^"]*"\s+href="[^"]*">\s*(<zimg\s+src="max_shift_over_esd"\s*/>)\s*</a>',
                lambda m: '<a target="%s" href="%s">%s</a>' % (tooltip, shift_href, m.group(1)),
                hos.hos_text,
                count=1
            )
        quotients = int(values.get('Flack_quotients') or 0)
        if values.get('Flack_joint'):
            method = 'full-matrix inversion twin'
        elif quotients >= 10:
            cls_x, cls_su = values.get('Flack_classical_x'), values.get('Flack_classical_su')
            cls_fmt = results.format_with_su(cls_x, cls_su) if (cls_x is not None and cls_su is not None and cls_su >= 0) else None
            method = ("Parsons' method (%d selected quotients)" % quotients) + (('; classical fit: ' + cls_fmt) if cls_fmt else '')
        else:
            method = 'post-refinement classical fit'
        pairs = int(values.get('Hooft_pairs') or 0)
        hos.hos_text += ('<table width="100%%" cellpadding="2" cellspacing="0"><tr>'
                         '<td title="Flack x: %s">Flack x: <b>%s</b></td>'
                         '<td title="Gaussian Hooft y; %d Bijvoet pairs">Hooft y: <b>%s</b></td>'
                         '</tr></table>') % (html.escape(method, quote=True), html.escape(flack or 'n/a'),
                                            pairs, html.escape(hooft or 'n/a'))
    Analysis.HOS_instance.make_HOS_html = make_HOS_html


def _emit_line(line):
    # Windows Olex2 native logs can lose UTF-8 continuation bits in olex.post.
    # The full .console.txt and the snapshot files keep their original Unicode.
    line = str(line).encode('ascii', 'backslashreplace').decode('ascii')
    for part in line.splitlines() or ['']:
        rows = textwrap.wrap(part, 94, subsequent_indent='  ', break_on_hyphens=False) or ['']
        for row in rows:
            print(row)
    sys.stdout.flush()


_HISTORY_HEADER = 'Cycle shifts using final esds'
_HISTORY_ROW = re.compile(r'^\s*Cycle\s+(\d+)\s+(Mean\s*=.*)$')
_SHIFT_LINES = ('Mean shift/esd', 'Mean shift/s.u.', 'Max. shift =', 'Max. dU =',
                'Shift check:', 'Shift diagnostics:', 'Largest raw parameter shift',
                'Shift/esd unavailable')


def _live_line(line):
    """Keep cycles and safety messages live. Full tables stay in the disk log."""
    if line.startswith(_HISTORY_HEADER) or _HISTORY_ROW.match(line):
        return  # These use the final covariance, only available after the fit.
    if line.startswith('Cycle '):
        # The pipe is absent for a cycle with ADP shifts but no site shifts.
        parts = re.split(r'\s*\|\s*|\s+(?=Max\. (?:shift|dU)\s*=)', line, maxsplit=1)
        if len(parts) == 1:
            _emit_line(line)
            return
        heading, movement = parts
        damped = re.search(r'\[damped=[^\]]+\]', movement)
        if damped:
            heading += ' ' + damped.group()
            movement = movement.replace(damped.group(), '', 1)
        _emit_line(heading.rstrip())
        if movement.strip():
            _emit_line('  ' + ' '.join(movement.split()).replace(' Max. dU =', '  Max. dU ='))
    elif (line.startswith(('XtalRefine ', 'WARNING', '** Warning', 'ERROR', 'Note:', 'NOTE:',
                           'Applied ', 'No improving ', 'Shift convergence halted:', 'Solvent mask:'))
          or re.match(r'(?i)^\s*(?:review|warn(?:ing)?|error|fatal|notice)\b', line)):
        _emit_line(line)


def _report_shifts(log):
    """Summarize earlier steps against the final esds, then the last step."""
    earlier = {}
    final = []
    last_cycle = 0
    for row in log.splitlines():
        cycle = re.match(r'^Cycle\s+(\d+):', row)
        if cycle:
            last_cycle = int(cycle.group(1))
            continue
        previous = _HISTORY_ROW.match(row)
        if previous:
            earlier[int(previous.group(1))] = previous.group(2).strip()
        elif row.lstrip().startswith(_SHIFT_LINES):
            final.append(row.strip())
    # Never present the final cycle twice, even in a log with a full history.
    if last_cycle:
        earlier.pop(last_cycle, None)
    if earlier:
        _emit_line('Earlier shifts using final esds (retrospective):')
        for number, summary in earlier.items():
            _emit_line('  #%d  %s' % (number, summary))
    for row in dict.fromkeys(final):
        _emit_line(row)


def _final_report(log, quality, note, cif):
    """Never replay a second copy of the live cycles on the model canvas."""
    if note:
        _emit_line(note)
    _report_shifts(log)
    for line in log.splitlines():
        if line.startswith(('wR2 = ', 'R1 = ', 'Total elapsed time:',
                            'Flack x =', 'Hooft y =', 'Twin BASF =', 'Extinction x =')):
            _emit_line(line.split(' [', 1)[0])
    lo = quality.get('minimum_adp_eigenvalue_A2')
    status = quality.get('termination_reason') or 'unknown'
    if isinstance(lo, (int, float)):
        status += ' | min U = %.6g A^2' % lo
        if lo <= 0:
            _emit_line('WARNING NPD: check the element, SOF and ADP restraints before continuing.')
    _emit_line('XTR: ' + status + (' | CIF written' if cif else ' | no CIF'))
    _emit_line('Full log: spy.xtr.output()    Parameter shifts: spy.xtr.shifts()')



def _refresh_ui():
    if OV.HasGUI():
        OV.Refresh()


def _sync_extinction_statistics(values):
    ext_val = values.get('Extinction')
    ext_su = values.get('Extinction_su')
    if ext_val is not None:
        try:
            if ext_su is not None and ext_su > 0:
                OV.SetExtinction(ext_val, ext_su)
            else:
                OV.SetExtinction(ext_val)
        except Exception:
            pass


def _sync_statistics(values):
    """Update both native RES information and PHIL before rebuilding the GUI."""
    olx.xf.RefinementInfo(results.native_info(values))
    for source, parameter in results.PARAMETERS.items():
        OV.SetParam('snum.refinement.' + parameter, values[source])
    _sync_absolute_statistics(values)
    _sync_extinction_statistics(values)
    _sync_shift_statistics(values)
    OV.SetDataParamN(values['Reflections_all'], values['Parameters'])
    reflection_reports.sync_bad_reflections(OV)


def _refresh_statistics_ui(repaint=True, update_html=True, title=True):
    if OV.HasGUI():
        # Refresh() only repaints the canvas; HOS images and HTML must first be
        # rebuilt after all result values have been committed, including GooF.
        from Analysis import HOS_instance
        HOS_instance.make_HOS(force=True)
        if title:
            OV.cmd('spy.run_skin sNumTitle')
        if update_html:
            OV.UpdateHtml()
        if repaint:
            OV.Refresh()


def stats():
    """Resynchronise the last saved result without running least squares."""
    path = os.path.splitext(OV.FileFull())[0] + '.res'
    try:
        values = results.read(path)
        _sync_statistics(values)
        _refresh_statistics_ui()
        return True
    except (OSError, ValueError) as error:
        _emit_line('XtalRefine statistics unavailable: ' + str(error))
        return False


def _stream_process(process, log_path, emit, refresh=None, timeout=600):
    """Read the pipe off-thread; emit and refresh only on the calling GUI thread.

    Flush the file before emitting each line, including on failure/timeout.
    """
    pending = queue.Queue()

    def read_pipe():
        try:
            for line in iter(process.stdout.readline, b''):
                pending.put(line)
        except Exception as error:
            pending.put(error)
        finally:
            pending.put(None)

    reader = threading.Thread(target=read_pipe, name='XtalRefine-stdout', daemon=True)
    reader.start()
    deadline = time.monotonic() + timeout
    last_refresh = time.monotonic()
    lines = []
    try:
        with open(log_path, 'w', encoding='utf-8', newline='\n') as stream:
            while True:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise subprocess.TimeoutExpired(process.args, timeout)
                try:
                    line = pending.get(timeout=min(0.015, remaining))
                except queue.Empty:
                    line = b''
                if line is None:
                    break
                if isinstance(line, Exception):
                    raise line
                if line:
                    text = line.decode('utf-8', errors='replace').replace('\r\n', '\n')
                    lines.append(text)
                    stream.write(text)
                    stream.flush()
                    emit(text.rstrip('\r\n'))
                elif refresh is not None and time.monotonic() - last_refresh >= 0.75:
                    refresh()
                    last_refresh = time.monotonic()
            process.wait(timeout=max(0.001, deadline - time.monotonic()))
        return ''.join(lines)
    finally:
        if process.poll() is None:
            process.kill()
            process.wait(timeout=5)
        reader.join(timeout=1)
        if not reader.is_alive():
            process.stdout.close()


def shifts():
    """Print the SHELXL-style parameter shift, non-convergence cause and correlation report from .lst."""
    stem = os.path.splitext(OV.FileFull())[0]
    lst_path = stem + '.lst'
    if not os.path.isfile(lst_path):
        _emit_line('No XtalRefine .lst file is available for this model: ' + lst_path)
        return False
    emitted = False
    in_block = False
    with open(lst_path, 'r', encoding='utf-8-sig', errors='replace') as stream:
        for raw in stream:
            line = raw.rstrip('\r\n')
            content = line.strip()
            if not content:
                continue  # A table can have a blank line before or between rows.
            if content.startswith(('Parameter shift ', 'Largest correlation matrix elements')):
                in_block = True
                _emit_line(content)
                emitted = True
                continue
            if content.startswith(_SHIFT_LINES + ('Least-squares cycle ', 'Mean shift/final esd',
                                                  'Earlier cycles use final esds', 'Damping = ',
                                                  'Shift convergence halted:')):
                in_block = False
                _emit_line(content)
                emitted = True
            elif in_block and (line[0].isspace() or re.match(r'^(?:N\s+value|[-+]?\d+(?:\.\d+)?\s)', line)):
                _emit_line(line)
            else:
                in_block = False
    if not emitted:
        _emit_line('No parameter shift diagnostics recorded in ' + lst_path + ' (0 refinement cycles).')
    _refresh_ui()
    return emitted


def output():
    """Show the full last refinement log again without running refinement."""
    path = _LAST_LOG
    if not path or not os.path.isfile(path):
        path = os.path.splitext(OV.FileFull())[0] + '.console.txt'
    if not os.path.isfile(path):
        print('No XtalRefine console log is available for this model.')
        return False
    with open(path, 'r', encoding='utf-8') as stream:
        for line in stream:
            _emit_line(line.rstrip('\r\n'))
    _refresh_ui()
    return True


def _find_hkl(model_path):
    candidates = []
    try:
        source = OV.HKLSrc()
        if source:
            source = source.replace('%.', os.path.dirname(model_path))
            if not os.path.isabs(source):
                source = os.path.join(os.path.dirname(model_path), source)
            candidates.append(source)
    except Exception:
        pass
    if not candidates:
        candidates.append(os.path.splitext(model_path)[0] + '.hkl')
    for candidate in candidates:
        if os.path.isfile(candidate):
            return os.path.abspath(candidate)
    raise RuntimeError('No HKL source found for the loaded model: ' + model_path)


def _cif_metadata(model_path):
    return cif_metadata.capture(OV, olx)


def _merge_cif_metadata(path, metadata, res_path=None):
    return cif_metadata.merge(path, metadata, res_path)


def cif():
    """Generate a CIF for the current model using zero least-squares cycles."""
    result = refine(0, optimize_weights=False, force_cif=True)
    return os.path.splitext(result)[0] + '.cif' if result else False


def mu():
    """Explicitly replace supplied atomic DISP Mu with tabulated coefficients."""
    _emit_line('Mu repair will replace DISP absorption cross-sections with NIST tabulated values. '
               'It preserves f-prime and f-double-prime. A failed run leaves the original model intact.')
    return refine(0, optimize_weights=False, force_cif=True, tabulated_mu=True)


def _remember_refinement(source, log, draw_history=True):
    """Record the actual engine so native Report does not attribute it to XL."""
    try:
        import History
        previous_solution = History.get('solution', 'program')
        previous_method = History.get('solution', 'method')
        created = History.hist.create_history()
        if not created:
            return
        if History.tree and History.tree.active_node:
            node = History.tree.active_node
            # create_history() already saved the tree with the PHIL values.
            changed = node.program != 'XtalRefine' or node.method != 'Least Squares'
            # Olex2 1.5 indexes nodes by a name with one-second granularity.
            # A root solution and refinement, or two rapid clicks, can share it.
            index = getattr(History.tree, '_full_index', None)
            if isinstance(index, dict) and node.name in index and index[node.name] is not node:
                import uuid
                node.name = uuid.uuid4().hex
                index[node.name] = node
                History.hist.his_file = node.name
                OV.SetParam('snum.history.current_node', node.name)
                changed = True
            node.program = 'XtalRefine'
            node.method = 'Least Squares'
            solution = History.tree.active_child_node
            if solution and previous_solution == 'Unknown':
                previous_info = (solution.program, solution.method)
                if re.search(r'^\s*REM\s+SHELXT\s+solution', source, re.I | re.M):
                    solution.program = 'ShelXT'
                    solution.method = 'Intrinsic Phasing'
                else:
                    solution.program = 'Unknown'
                    solution.method = previous_method
                changed |= previous_info != (solution.program, solution.method)
            if changed:
                History.hist.saveHistory()
            if draw_history:
                History.make_history_bars()
    except Exception as error:
        _emit_line('Olex2 history could not be updated: ' + str(error))


def backend(value=None):
    """Set the session backend used by Refine, CIF, mask and squeeze."""
    global _BACKEND
    if value is not None:
        option = str(value).strip().lower()
        if option not in ('auto', 'gpu', 'cpu') or _RUNNING:
            print('Choose auto, cpu or gpu while no refinement is running.')
            return False
        _BACKEND = option
        sys._xtr_backend = option
        if option == 'cpu':
            _stop_worker()
    print('XtalRefine backend = ' + _BACKEND)
    return _BACKEND


def audit(value=None):
    """Set full reflection/selection CSV and LIST 4 sidecar export for this session."""
    global _FULL_AUDIT
    if value is not None:
        option = str(value).strip().lower()
        if _RUNNING or option not in ('1', 'on', 'true', 'yes', '0', 'off', 'false', 'no'):
            print('Choose on or off while no refinement is running.')
            return False
        _FULL_AUDIT = option in ('1', 'on', 'true', 'yes')
        sys._xtr_full_audit = _FULL_AUDIT
    state = 'on' if _FULL_AUDIT else 'off'
    print('XtalRefine full audit = ' + state)
    return state


def refine(cycles=10, backend=None, normal_scattering='false', optimize_weights=None, max_peaks=None, force_cif=False, tabulated_mu=False):
    """Direct command. The native Refine macro has its own final UI update."""
    return _dispatch_refine(cycles, backend, normal_scattering, optimize_weights, max_peaks,
                            force_cif, tabulated_mu, native=False, panel_key=_layout_key())


def _dispatch_refine(cycles, backend, normal_scattering, optimize_weights, max_peaks,
                     force_cif, tabulated_mu, native, panel_key=None):
    global _RUNNING
    if _RUNNING:
        print('XtalRefine is already running. Wait for refinement to finish.')
        return False
    _RUNNING = True
    try:
        return _run_refinement(cycles, _BACKEND if backend is None else backend, normal_scattering, optimize_weights, max_peaks, force_cif, tabulated_mu, native, panel_key)
    finally:
        _RUNNING = False


def _insert_after_titl(contents, link_line):
    if not link_line:
        return contents
    lines = contents.splitlines(True)
    if lines and lines[0].lstrip().upper().startswith('TITL'):
        return lines[0] + link_line + ''.join(lines[1:])
    return link_line + contents


def _run_refinement(cycles, backend, normal_scattering, optimize_weights, max_peaks, force_cif, tabulated_mu=False, native=False, panel_key=None):
    """Refine current model snapshot; load the result only after a successful exit.

    normal_scattering=true explicitly opts into fp=fpp=0 for missing DISP.
    Default uses built-in International Tables anomalous dispersion for unspecified SFAC types.
    """
    global _LAST_LOG
    original = None
    ins = None
    jobdir = None
    committed = False
    prior_ins = None
    saved_ins_sha = None
    try:
        cycles = int(cycles)
        backend = str(backend).lower()
        requested_backend = backend
        if cycles < 0 or cycles > 100 or backend not in ('auto', 'gpu', 'cpu'):
            raise ValueError('Use cycles 0..100 and backend auto, gpu or cpu')
        original = os.path.abspath(OV.FileFull())
        live_ins = os.path.splitext(original)[0] + '.ins'
        if not os.path.isfile(original) or os.path.getsize(original) == 0:
            if os.path.isfile(live_ins) and os.path.getsize(live_ins) > 0:
                OV.cmd('reap "' + live_ins.replace('\\', '/') + '"')
                original = os.path.abspath(OV.FileFull())
        if not os.path.isfile(original):
            raise RuntimeError('Load and save a structure first')
        try:
            if int(olx.xf.au.GetAtomCount()) == 0 and os.path.isfile(live_ins) and os.path.getsize(live_ins) > 64:
                OV.cmd('reap "' + live_ins.replace('\\', '/') + '"')
                original = os.path.abspath(OV.FileFull())
        except Exception:
            pass
        hkl = _find_hkl(original)
        target = workflow.working_base(original)
        migrated = os.path.normcase(os.path.dirname(target)) != os.path.normcase(os.path.dirname(original))
        protected_res = target + '.res'
        prior_res = reflection_reports.digest(protected_res) if os.path.isfile(protected_res) else None
        jobdir = workflow.new_run(target)
        workdir = os.path.join(jobdir, '_work')
        os.makedirs(workdir)
        snapshot_base = os.path.join(workdir, os.path.basename(target))
        ins = snapshot_base + '.ins'
        # INS, live logging and the CPU working directory stay where they
        # were. A new sibling permits a single engine-side directory commit.
        result_dir = os.path.join(jobdir, '_result')
        if os.path.lexists(result_dir):
            raise FileExistsError(result_dir)
        base = os.path.join(result_dir, os.path.basename(target))
        # Native XL saves to the current basename.ins before launching. File()
        # adopts its output filename, so NEVER export directly into an archive.
        live_ins = os.path.splitext(original)[0] + '.ins'
        if os.path.isfile(live_ins):
            previous = os.path.join(jobdir, 'previous')
            os.makedirs(previous)
            prior_ins = os.path.join(previous, 'legacy-input.ins' if migrated else os.path.basename(target) + '.ins')
            shutil.copyfile(live_ins, prior_ins)
        # Preserve all user-supplied DISP terms. The engine supplies any missing tabulated mu.
        mask_state = solvent_mask.prepare_for_refinement(
            OV, olx, original, hkl, _emit_line, jobdir, backend=backend
        )
        hkl = mask_state['hkl_path']
        import History
        history_tree = History.tree
        structure_dir = OV.StrDir()
        model_source = OV.ModelSrc()
        session_parameters = {key: OV.GetParam('snum.refinement.' + key) for key in
                              ('program', 'method', 'max_cycles', 'max_peaks', 'update_weight',
                               'use_solvent_mask', 'recompute_mask_before_refinement',
                               'recompute_mask_before_refinement_prg')}
        olx.File(live_ins)
        saved_ins_sha = reflection_reports.digest(live_ins)
        # Archive the unmodified export once. Produce the cleaned engine INS
        # below, without first copying it into the working directory.
        archived_input = os.path.join(jobdir, 'input.ins')
        shutil.copyfile(live_ins, archived_input)
        # The engine reads the real HKL directly; no reflection-file copy per run.
        extras = dict(mask_state.get("extras", {}))
        published_hkl = hkl
        published_fab = target + '.fab' if '.fab' in extras else mask_state.get('fab_path')
        if migrated and os.path.dirname(hkl) == os.path.dirname(original):
            extras['.hkl'] = hkl
            published_hkl = target + '.hkl'
        pcf = os.path.splitext(original)[0] + '.pcf'
        if migrated and os.path.isfile(pcf):
            extras['.pcf'] = pcf
        # The actual HKL is passed explicitly; rebuild its published link later.
        with open(archived_input, 'r', encoding='utf-8-sig') as stream:
            text = stream.read()
        text = re.sub(r'^\s*REM\s+<HklSrc[^\r\n]*\r?\n?', '', text,
                      flags=re.IGNORECASE | re.MULTILINE)
        if mask_state.get('active'):
            text = solvent_mask.ensure_abin_instruction(text)
        else:
            text = solvent_mask.remove_abin_instruction(text)
        site_note = None
        # olx.File can leave the session on .ins after a failed run. In both
        # cases require a matching prior RES, map and reflection digest.
        if not mask_state.get('active') and not migrated and original.lower().endswith(('.res', '.ins')):
            text, site_note = peak_sites.from_olex(text, target, prior_res, hkl, reflection_reports.digest)
        generate_cif = bool(re.search(r'^\s*ACTA\b', text, re.I | re.M)) or str(force_cif).lower() in ('true', '1', 'yes')
        metadata = _cif_metadata(original) if generate_cif else None
        workflow.manifest(jobdir, status='running', original=original, result=target + '.res',
                          hkl=published_hkl, fab=mask_state.get('fab_path'),
                          mask_program=mask_state.get('program'), backend=backend, full_audit=_FULL_AUDIT, cif=generate_cif, cycles=cycles, peak_note=site_note)
        with open(ins, 'w', encoding='utf-8') as stream:
            stream.write(text)
        command = [_EXECUTABLE, ins, '--backend', backend,
                   '--cycles', str(cycles), '--output', base, '--hkl', hkl]
        if not _FULL_AUDIT:
            command.append('--fast-io')
        if mask_state.get('active') and mask_state.get('fab_path'):
            command.extend(['--fab', mask_state['fab_path']])
        if str(force_cif).lower() in ('true', '1', 'yes'):
            command.append('--cif')
        if str(tabulated_mu).lower() in ('true', '1', 'yes'):
            command.append('--tabulated-mu')
        if optimize_weights is None:
            optimize_weights = OV.GetParam('snum.refinement.update_weight', True)
        if max_peaks is None:
            max_peaks = OV.GetParam('snum.refinement.max_peaks', 20)
        if str(optimize_weights).lower() in ('true', '1', 'yes'):
            command.append('--optimize-weights')
        command.extend(['--peaks', str(min(100, abs(int(max_peaks))))])
        if str(normal_scattering).lower() in ('true', '1', 'yes'):
            command.append('--normal-scattering')
        _LAST_LOG = snapshot_base + '.console.txt'
        if backend in ('auto', 'gpu'):
            returncode, log, backend = _run_worker_job(command[1:], _LAST_LOG, _live_line, _refresh_ui)
        else:
            info = subprocess.STARTUPINFO()
            info.dwFlags |= subprocess.STARTF_USESHOWWINDOW
            process = subprocess.Popen(command, cwd=workdir, stdout=subprocess.PIPE,
                                       stderr=subprocess.STDOUT, startupinfo=info,
                                       creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
            log = _stream_process(process, _LAST_LOG, _live_line, _refresh_ui)
            returncode = process.returncode
        if site_note:
            with open(_LAST_LOG, 'a', encoding='utf-8') as stream:
                stream.write(site_note + '\n')
            if returncode != 0:
                _emit_line(site_note)
        result = base + '.res'
        cif_path = base + '.cif'
        if returncode != 0 or not os.path.isfile(result) or (generate_cif and not os.path.isfile(cif_path)):
            failure = next((s.strip() for s in log.splitlines() if s.lstrip().startswith('ERROR')), '')
            if failure:
                with open(os.path.join(jobdir, 'engine-error.txt'), 'w', encoding='utf-8') as stream:
                    stream.write(failure + '\n')
            raise RuntimeError('Refinement failed. Model retained. See spy.xtr.output() or ' + os.path.basename(jobdir) + ' in history.')
        with open(base + '.uncertainty-summary.json', encoding='utf-8-sig') as stream:
            quality = json.load(stream)
        if quality.get('covariance_valid') is not True:
            _report_shifts(log)
            reason = str(quality.get('termination_reason') or 'missing covariance status')
            raise RuntimeError('WARNING: no valid covariance (' + reason +
                               '). Standard uncertainties unavailable. Existing results retained; inspect ' + result_dir)
        if _FULL_AUDIT:
            for suffix in ('.reflections.csv', '.reflection_selection.csv', '.intensities.fcf'):
                if not os.path.isfile(base + suffix):
                    raise RuntimeError('Requested audit output missing: ' + suffix)
        final_statistics = results.read(result)
        original_res_hash = reflection_reports.digest(result)
        # Persist external HKL links after the engine's 79-character REM wrapping.
        # The full path is intentionally not passed through that wrapper.
        link = ''
        if os.path.normcase(published_hkl) != os.path.normcase(target + '.hkl'):
            link = 'REM <HklSrc "' + published_hkl.replace('\\', '/') + '">\n'
        if link:
            for path in (ins, result):
                with open(path, 'r', encoding='utf-8') as stream:
                    contents = stream.read()
                with open(path, 'w', encoding='utf-8') as stream:
                    stream.write(_insert_after_titl(contents, link))
        snapshot = reflection_reports.refresh_signature(base, hkl, mask_state.get('fab_path'), original_res_hash)
        if mask_state.get('mask_hkl_sha256') and mask_state['mask_hkl_sha256'] != snapshot['hkl_sha256']:
            raise RuntimeError('Solvent mask and refinement used different HKL data')
        if snapshot.get('version') != VERSION:
            raise RuntimeError('Engine version differs from bridge. Restart Olex2 and verify the package path.')
        if generate_cif:
            _merge_cif_metadata(cif_path, metadata, result)
        if published_fab != mask_state.get('fab_path') or published_hkl != hkl:
            summary_path = base + '.reflection-summary.json'
            with open(summary_path, encoding='utf-8-sig') as stream:
                summary = json.load(stream)
            summary['hkl_source'] = published_hkl
            if published_fab:
                summary['fab_source'] = published_fab
            with open(summary_path, 'w', encoding='utf-8') as stream:
                json.dump(summary, stream, indent=2)
        def guard(prepared):
            current = os.path.normcase(workflow.working_base(OV.FileFull()))
            if current != os.path.normcase(target) or reflection_reports.digest(live_ins) != saved_ins_sha:
                raise RuntimeError('Active project or input changed. Kept staged results in ' + result_dir)
            current_res = reflection_reports.digest(protected_res) if os.path.isfile(protected_res) else None
            if prior_res != current_res:
                raise RuntimeError('Working RES changed. Kept staged results in ' + result_dir)
            reflection_reports.validate_inputs(snapshot, hkl, mask_state.get('fab_path'))
            if '.hkl' in prepared or '.fab' in prepared:
                reflection_reports.validate_inputs(snapshot, prepared.get('.hkl', hkl),
                                                   prepared.get('.fab', mask_state.get('fab_path')))
            if reflection_reports.digest(result) != snapshot['res_sha256']:
                raise RuntimeError('Staged RES changed during publication')
        workflow.publish(base, target, jobdir, extras, guard=guard,
                         retire=mask_state.get('retire', ()), snapshot_base=snapshot_base)
        committed = True
        mask_state['fab_path'] = published_fab
        try:
            published_log = target + '.console.txt'
            if os.path.isfile(published_log):
                shutil.copyfile(published_log, os.path.join(jobdir, 'console.txt'))
            workflow.manifest(jobdir, status='complete', original=original, result=target + '.res',
                              requested_backend=requested_backend,
                              termination_reason=quality.get('termination_reason'),
                              previous_refinement_status=quality.get('previous_refinement_status'),
                              hkl=published_hkl, fab=mask_state.get('fab_path'),
                              mask_program=mask_state.get('program'), backend=backend, full_audit=_FULL_AUDIT, cif=generate_cif, cycles=cycles, peak_note=site_note)
            workflow.clean_work(workdir)
            os.rmdir(result_dir)  # Private, empty after successful publication.
        except OSError as error:
            _emit_line('Results saved. Archive housekeeping incomplete: ' + str(error))
        result = target + '.res'
        cif_path = target + '.cif'
        _LAST_LOG = target + '.console.txt'
        # Use the same reload as native XL, preserving view and project history.
        if migrated:
            # Keep metadata and archive any pre-existing destination project
            # state before bringing a legacy snapshot back to the working root.
            new_structure_dir = os.path.join(os.path.dirname(target), 'olex2')
            os.makedirs(new_structure_dir, exist_ok=True)
            for suffix in ('.hist6', '.metacif', '.phil', '.matacif_cache.pickle'):
                previous_state = os.path.join(new_structure_dir, model_source + suffix)
                if os.path.isfile(previous_state):
                    shutil.copy2(previous_state, os.path.join(jobdir, 'previous', 'olex2-' + model_source + suffix))
                source_state = os.path.join(structure_dir, model_source + suffix)
                if suffix != '.hist6' and os.path.isfile(source_state):
                    shutil.copy2(source_state, previous_state)
            OV.cmd('reap "' + result.replace('\\', '/') + '"')
            if history_tree:
                History.tree = history_tree
                History.hist.saveHistory()
        else:
            _reload_result(target)
        OV.HKLSrc(published_hkl)
        for key, value in session_parameters.items():
            if value is not None:
                OV.SetParam('snum.refinement.' + key, value)
        solvent_mask.refresh_gui_after_refinement(OV, mask_state)
        OV.SetParam('snum.map.source', 'fcf')
        recommended = re.search(r'Recommended WGHT\s+([\d.Ee+-]+)\s+([\d.Ee+-]+)', log)
        if recommended:
            OV.SetParam('snum.refinement.suggested_weight', [recommended.group(1), recommended.group(2)])
        _sync_statistics(final_statistics)
        compact = panel_key is not None and not migrated and panel_key == _layout_key()
        _remember_refinement(text, log, draw_history=not compact)
        _final_report(log, quality, site_note, generate_cif)
        # Build the current statistics before updating the title. The native
        # Refine macro already calls html.Update after do_refine returns.
        _refresh_statistics_ui(repaint=False, update_html=False, title=not compact)
        if OV.HasGUI() and (panel_key is not None or not native):
            _refresh_result_panel(compact)
        return result
    except subprocess.TimeoutExpired:
        _emit_line('XtalRefine timed out. Partial log retained: ' + str(_LAST_LOG))
        if jobdir:
            workflow.manifest(jobdir, status='failed', original=original, error='timeout', log=_LAST_LOG)
    except Exception as error:
        if committed:
            _emit_line('Results saved. Olex2 reload or reporting failed. Reopen ' + target + '.res')
        _emit_line('XTR ERROR: ' + str(error))
        if jobdir:
            with open(os.path.join(jobdir, 'bridge-error.txt'), 'w', encoding='utf-8') as stream:
                stream.write(traceback.format_exc())
            workflow.manifest(jobdir, status='published_reload_failed' if committed else 'failed', original=original, backend=backend, full_audit=_FULL_AUDIT, error=str(error))
    # File() adopts its output path. Keep the edited snapshot in history but
    # recover the old INS on a failed publication, unless someone else edited it.
    if not committed and prior_ins and os.path.isfile(prior_ins):
        try:
            before_mask = os.path.join(jobdir, 'pre_mask_snapshot.ins')
            if not saved_ins_sha and os.path.isfile(before_mask):
                saved_ins_sha = reflection_reports.digest(before_mask)
            if saved_ins_sha and os.path.isfile(live_ins) and reflection_reports.digest(live_ins) == saved_ins_sha:
                workflow.restore_copy(prior_ins, live_ins)
        except OSError as err:
            _emit_line('Recover prior INS from ' + prior_ins + ' (' + str(err) + ')')
    return False


def device():
    result = subprocess.run([_EXECUTABLE, '--device-info'], stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT,
                            creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    _emit_line(result.stdout.decode('utf-8', errors='replace').strip())
    return result.returncode == 0


def outliers():
    """Refresh the native Info/Bad Reflections panel without printing a table."""
    valid = reflection_reports.sync_bad_reflections(OV)
    if OV.HasGUI():
        OV.UpdateHtml()
        OV.Refresh()
    return valid


def report():
    if OV.GetParam('snum.refinement.program') != 'XtalRefine':
        return False
    OV.cmd('report false')
    stem = os.path.splitext(OV.FileFull())[0]
    program = OV.GetParam('snum.refinement.program')
    restored = reflection_reports.restore_selection_details(stem, program, OV.HKLSrc())
    reflection_reports.augment_report(stem, program, OV.HKLSrc())
    cif_metadata.sync_fcf_block_name(stem + '.cif')
    return restored


def _install_map_and_platon_hooks():
    """Keep <stem>.fcf as SHELXL LIST 4 on disk for PLATON while serving LIST 6 phases to Olex2 MapView."""
    try:
        import gui.maps as olex_maps
        map_cls = getattr(olex_maps, 'MapUtil', None)
        if map_cls is not None and not hasattr(map_cls, '_xtr_original_MapView'):
            map_cls._xtr_original_MapView = map_cls.MapView
        if map_cls is not None:
            def MapView(self, onoff=None):
                # Refine hides the grid before calling MapView(off). Reapplying
                # grid rendering and rebuilding the entire Work tab for an
                # already hidden grid delays the first engine call. Let Olex2
                # reset the buttons. Opening a map still sets up all controls.
                if (onoff == 'off' and OV.GetParam('snum.refinement.program') == 'XtalRefine'
                        and hasattr(self, 'deal_with_map_buttons')
                        and hasattr(olx, 'xgrid') and hasattr(olx.xgrid, 'Visible')
                        and str(olx.xgrid.Visible()).lower() == 'false'):
                    self.deal_with_map_buttons('off', ['full-Electron_Density_Map', 'small-Map'], 'eden')
                    return
                if (OV.GetParam('snum.refinement.program') == 'XtalRefine' and
                        OV.GetParam('snum.map.source') == 'fcf' and onoff != 'off'):
                    stem = os.path.splitext(OV.FileFull())[0]
                    with workflow.map_fcf(stem):
                        return map_cls._xtr_original_MapView(self, onoff)
                return map_cls._xtr_original_MapView(self, onoff)
            map_cls.MapView = MapView
            mu_inst = getattr(olex_maps, 'mu', None)
            if mu_inst is not None:
                OV.registerFunction(mu_inst.MapView, False, 'gui.maps')
    except Exception:
        pass
    if not _NATIVE_COMPAT:
        return
    try:
        import OlexPlaton as op
        pwt_inst = getattr(op, 'pwt', None)
        wrapper_cls = getattr(op, 'PlatonWrapper', None)
        if wrapper_cls is not None:
            def _xtr_command_list(self):
                rv = []
                for k, v in self.platonflagcodes.items():
                    extra = (',' + v[-1:][0]) if len(v) == 3 else ''
                    rv.append('%s<-%s>>echo %s' % (v[0], 'spy.OlexPlaton(%s%s)' % (k, extra), v[1]))
                rv.sort()
                return ';'.join(rv)
            wrapper_cls.command_list = _xtr_command_list
            if not hasattr(wrapper_cls, '_xtr_original_run_platon'):
                wrapper_cls._xtr_original_run_platon = wrapper_cls.run_platon
            def _xtr_run_platon(self, command):
                if isinstance(command, list) and command and str(command[0]).lower() in ('platon', 'platon.exe'):
                    resolved = solvent_mask._find_platon_exe(olx)
                    if resolved:
                        command = [resolved] + list(command[1:])
                return wrapper_cls._xtr_original_run_platon(self, command)
            wrapper_cls.run_platon = _xtr_run_platon
            if pwt_inst is not None:
                OV.registerFunction(pwt_inst.command_list, False, 'gui.platon')
    except Exception:
        pass


def mask(cycles=10, radius=None, truncation=None):
    """Compute/update Olex2 Solvent Mask (smtbx.masks) and refine with ABIN."""
    if radius is not None:
        OV.SetParam('snum.masks.solvent_radius', float(radius))
    if truncation is not None:
        OV.SetParam('snum.masks.shrink_truncation_radius', float(truncation))
    OV.SetParam('snum.refinement.recompute_mask_before_refinement_prg', 'Olex2')
    OV.SetParam('snum.refinement.recompute_mask_before_refinement', True)
    OV.SetParam('snum.refinement.use_solvent_mask', True)
    try:
        olx.AddIns('ABIN', q=True)
    except Exception:
        pass
    return refine(cycles)


def squeeze(cycles=10):
    """Compute/update PLATON/SQUEEZE mask and refine with ABIN."""
    OV.SetParam('snum.refinement.recompute_mask_before_refinement_prg', 'Platon')
    OV.SetParam('snum.refinement.recompute_mask_before_refinement', True)
    OV.SetParam('snum.refinement.use_solvent_mask', True)
    try:
        olx.AddIns('ABIN', q=True)
    except Exception:
        pass
    return refine(cycles)


OV.registerFunction(backend, False, 'xtr')
OV.registerFunction(audit, False, 'xtr')
OV.registerFunction(outliers, False, 'xtr')
OV.registerFunction(report, False, 'xtr')
OV.registerFunction(refine, False, 'xtr')
OV.registerFunction(mask, False, 'xtr')
OV.registerFunction(squeeze, False, 'xtr')
OV.registerFunction(device, False, 'xtr')
OV.registerFunction(output, False, 'xtr')
OV.registerFunction(shifts, False, 'xtr')
OV.registerFunction(cif, False, 'xtr')
OV.registerFunction(mu, False, 'xtr')
OV.registerFunction(stats, False, 'xtr')


def _install_native_compatibility(RunPrg):
    # Explicit -NativeCompat only. Never alter other programs' temp files.
    # Fix upstream Olex2 RunPrg space-containing filename bugs for native ShelXL:
    # 1) stage .fab under self.shelx_alias (without spaces) so ShelXL ABIN runs succeed;
    # 2) never copy 0-byte aborted temp outputs over the user's valid .res/.fcf/.cif.
    if not hasattr(RunPrg.RunPrg, '_xtr_original_setupFiles'):
        RunPrg.RunPrg._xtr_original_setupFiles = RunPrg.RunPrg.setupFiles
    def _xtr_setupFiles(self):
        RunPrg.RunPrg._xtr_original_setupFiles(self)
        if OV.GetParam('snum.refinement.program') != 'ShelXL':
            return
        temp_path = getattr(self, 'tempPath', None)
        alias = getattr(self, 'shelx_alias', None)
        if temp_path and alias and os.path.isdir(temp_path):
            alias_fab = os.path.join(temp_path, alias) + '.fab'
            if not os.path.isfile(alias_fab) or os.path.getsize(alias_fab) == 0:
                candidates = []
                hkl_src = getattr(self, 'hkl_src', None)
                if hkl_src:
                    candidates.append(os.path.splitext(hkl_src)[0] + '.fab')
                curr_file = getattr(self, 'curr_file', None)
                file_path = getattr(self, 'filePath', None)
                if file_path and curr_file:
                    candidates.append(os.path.join(file_path, curr_file) + '.fab')
                    candidates.append(os.path.join(file_path, curr_file) + '_sq.fab')
                if curr_file:
                    candidates.append(os.path.join(temp_path, curr_file) + '.fab')
                for src_fab in candidates:
                    if src_fab and os.path.isfile(src_fab) and os.path.getsize(src_fab) > 0:
                        if os.path.normcase(os.path.abspath(src_fab)) != os.path.normcase(os.path.abspath(alias_fab)):
                            shutil.copyfile(src_fab, alias_fab)
                        break
    RunPrg.RunPrg.setupFiles = _xtr_setupFiles
    if not hasattr(RunPrg.RunPrg, '_xtr_original_doFileResInsMagic'):
        RunPrg.RunPrg._xtr_original_doFileResInsMagic = RunPrg.RunPrg.doFileResInsMagic
    def _xtr_doFileResInsMagic(self):
        if OV.GetParam('snum.refinement.program') != 'ShelXL':
            return RunPrg.RunPrg._xtr_original_doFileResInsMagic(self)
        temp_path = getattr(self, 'tempPath', None)
        alias = getattr(self, 'shelx_alias', None)
        if temp_path and alias and os.path.isdir(temp_path):
            for ext in ('res', 'cif', 'fcf', 'mat', 'pdb', 'lxt'):
                staged = os.path.join(temp_path, '%s.%s' % (alias, ext))
                if os.path.isfile(staged) and os.path.getsize(staged) == 0:
                    try:
                        os.remove(staged)
                    except OSError:
                        pass
        return RunPrg.RunPrg._xtr_original_doFileResInsMagic(self)
    RunPrg.RunPrg.doFileResInsMagic = _xtr_doFileResInsMagic


_LEGACY_PROGRAM = 'CrystalRefine-GPU'


def _install_program_migration(olexex):
    """Translate selected legacy presets before Olex2 looks up a program."""
    # A fresh structure uses the user default. An existing structure supplies
    # its own PHIL choice. Both paths end at this callback, including when
    # preferences are reloaded after startup.
    if not hasattr(olexex, '_xtr_original_program_change'):
        olexex._xtr_original_program_change = olexex.onRefinementProgramChange

    def onRefinementProgramChange(prg_name, method=None, scope='snum'):
        if prg_name == _LEGACY_PROGRAM:
            prg_name, method = 'XtalRefine', 'Least Squares'
        return olexex._xtr_original_program_change(prg_name, method, scope)

    olexex.onRefinementProgramChange = onRefinementProgramChange
    for key, method in (('user.refinement.default_program', 'user.refinement.default_method'),
                        ('snum.refinement.program', 'snum.refinement.method')):
        if OV.GetParam(key) == _LEGACY_PROGRAM:
            OV.SetParam(key, 'XtalRefine')
            OV.SetParam(method, 'Least Squares')


# Work/Refine: keep the standard toolbar and diagnostic templates in the
# process VFS. Olex2 1.5 otherwise destroys and recreates every Work control
# after each click, even when only the results have changed.
_PANEL = 'XTR_SUMMARY'
_FAST_UI = getattr(sys, '_xtr_fast_ui', True)


def panel():
    """Choose the embedded results view only on a recognised local RES page."""
    try:
        return bool(_FAST_UI and OV.HasGUI() and not OV.IsClientMode()
                    and OV.GetParam('snum.refinement.program') == 'XtalRefine'
                    and OV.FileFull().lower().endswith('.res')
                    and not OV.GetParam('snum.refinement.use_solvent_mask', False))
    except Exception:
        return False


def _install_panel():
    if not OV.HasGUI():
        return
    import OlexVFS as vfs
    root = OV.BaseDir().replace('\\', '/').rstrip('/') + '/etc/gui/'
    info = root + 'blocks/snum-info.htm'
    toolbar = root + 'main-toolbar.htm'
    def read(path):
        return vfs.read_from_olex(path).decode('utf-8').replace('\r\n', '\n')
    def put(path, value):
        vfs.write_to_olex(path, value, 0)
    header, buttons = read(info), read(toolbar)
    original = "$spy.MakeHoverButton('btn-refine','refine')"
    action = "$spy.MakeHoverButton('btn-refine','spy.xtr.click()')"
    if 'xtr_stock_info.htm' in header:
        header = read('xtr_stock_info.htm')
    if action in buttons:
        buttons = read('xtr_stock_toolbar.htm')
    marker = '<table border="0" width="100%" id="info-cell"'
    if (header.count(marker) != 1 or buttons.count(original) != 1
            or header.count('</td></tr></table>') != 1
            or '$spy.GetRInfo()' not in header or '#include hos hos.htm' not in header):
        return  # custom or unknown skin
    title, detail = header.split(marker)
    inner = (marker + detail).replace('</td></tr></table>', '', 1)
    fragment = ('<font color="$GetVar(HtmlFontColour)" size="$GetVar(HtmlGuiFontSize)" '
                'face="$GetVar(HtmlFontName)">\n' + inner + '\n</font>')
    partial = (title + '<input type="html" name="XTR_SUMMARY" height="214" '
               'width="100%" value="xtr_summary.htm" />\n</td></tr></table>')
    put('xtr_stock_info.htm', header)
    put('xtr_stock_toolbar.htm', buttons)
    put('xtr_summary.htm', fragment)
    put('xtr_compact_info.htm', partial)
    put(info, '<!-- #includeif spy.xtr.panel() xtr-current xtr_compact_info.htm;1 -->\n'
              '<!-- #includeif not(spy.xtr.panel()) xtr-standard xtr_stock_info.htm;1 -->')
    put(toolbar, buttons.replace(original,
        '\n<!-- #ignoreif spy.xtr.panel()\n' + original + '\n#ignoreif -->\n'
        '<!-- #ignoreif not(spy.xtr.panel())\n' + action + '\n#ignoreif -->'))


def _layout_key():
    """Use the stock end-of-macro update for expanded model-dependent tools."""
    try:
        if not panel() or not OV.IsControl(_PANEL):
            return None
        if str(OV.GetItemState('tab-work')) != '0':
            return None
        if any(str(OV.GetItemState('h2-work-' + item)) == '0'
               for item in ('history', 'select', 'naming', 'sorting')):
            return None
        if (OV.IsHtmlItem('refinement-settings-extra')
                and str(OV.GetItemState('refinement-settings-extra')) == '0'):
            return None
        model = os.path.normcase(os.path.abspath(OV.FileFull()))
        if os.path.normcase(workflow.working_base(model) + '.res') != model:
            return None
        import olex
        # olx.SG() is the space-group search macro, not the query function.
        return (model, os.path.normcase(OV.HKLSrc()), olex.f_ex('SG', False, ['%h']),
                tuple(re.findall('[A-Z][a-z]?', olx.xf.GetFormula('', 3))),
                olx.Ins('EXTI') != 'n/a', olx.Ins('SWAT') != 'n/a',
                len(olx.Ins('weight').split()))
    except Exception:
        return None


def _refine_selected(panel_key=None):
    return _dispatch_refine(OV.GetParam('snum.refinement.max_cycles', 10), _BACKEND, 'false',
                            OV.GetParam('snum.refinement.update_weight', True),
                            OV.GetParam('snum.refinement.max_peaks', 20), False, False, native=True, panel_key=panel_key)


def click():
    """Refine button only. Never retry a refinement to recover a UI failure."""
    import RunPrg
    before = _layout_key()
    if before is None or RunPrg.do_refine is not getattr(RunPrg, '_xtr_dispatch', None):
        return OV.cmd('refine')
    if _RUNNING:
        return False
    _emit_line('XtalRefine %s    Starting refinement (%s cycles)' %
               (VERSION, OV.GetParam('snum.refinement.max_cycles', 10)))
    for command in ('xgrid.Visible(false)', 'spy.gui.maps.MapView(off)', 'mode off', 'user filepath()'):
        OV.cmd(command)
    if not RunPrg.AnalyseRefinementSource():
        return False
    result = _refine_selected(before)
    if not result:
        OV.cmd('spy.make_HOS()')
        OV.UpdateHtml()
    return bool(result)


def _refresh_result_panel(compact):
    if compact:
        try:
            import gui.tools
            if OV.IsControl('Weight_1'):
                gui.tools.weightGuiDisplay()
            OV.UpdateHtml(_PANEL)
            return True
        except Exception:
            pass
    OV.UpdateHtml()


def fastui(value='on'):
    """Opt out of the per-process XTR toolbar fast path without restarting."""
    global _FAST_UI
    _FAST_UI = sys._xtr_fast_ui = str(value).lower() in ('on', '1', 'true')
    if OV.HasGUI():
        OV.UpdateHtml()
    return _FAST_UI


def _reload_result(target):
    # Keep native @reap (including Q peaks, visual styles and the view).
    # The stock wrapper also draws sNumTitle, which we already refresh after
    # syncing the statistics. A same-project click needs no new title bitmap.
    directory, name = os.path.split(target)
    if OV.HasGUI() and OV.FindValue('gui_use_fader') != 'true':
        OV.cmd('atreap_no_fader -b "' + target.replace('\\', '/') + '.res"')
    else:
        OV.reloadStructureAtreap(directory.replace('\\', '/'), name, update_gui=False)
    if os.path.normcase(os.path.abspath(OV.FileFull())) != os.path.normcase(target + '.res'):
        raise RuntimeError('Olex2 did not reopen the published RES file')




def install_program():
    """Register a separate native Program choice and the standard Refine dispatcher.

    Existing programs use the untouched Olex2 implementation. No executable is renamed.
    """
    import copy
    import olexex
    import RunPrg
    import ExternalPrgParameters as ep
    from libtbx.phil import tokenizer
    name = 'XtalRefine'
    # Accept old projects at parse time. The legacy spelling is only a PHIL
    # input choice, never a program registry entry or executable.
    for definition in olx.phil_handler.master_phil.get_without_substitution('snum.refinement.program'):
        for choice in (name, _LEGACY_PROGRAM):
            if choice not in [word.value.lstrip('*') for word in definition.words]:
                definition.words.append(tokenizer.word(value=choice))
    olx.phil_handler.rebuild_index()
    _, registry = ep.get_program_dictionaries()
    if name not in registry.programs:
        program = ep.Program(name=name, program_type='refinement',
                             author='XtalRefine contributors',
                             reference='XtalRefine 0.14.0-beta.1 full-matrix least-squares refinement engine',
                             brief_reference='XtalRefine 0.14.0-beta.1',
                             execs=[_EXECUTABLE], phil_entry_name='ShelXL')
        method = copy.copy(registry.programs['ShelXL'].methods['Least Squares'])
        program.addMethod(method)
        registry.addProgram(program)
    # A hot reload must refresh the citations of an already registered program.
    registry.programs[name].reference = 'XtalRefine 0.14.0-beta.1 full-matrix least-squares refinement engine'
    registry.programs[name].brief_reference = 'XtalRefine 0.14.0-beta.1'
    _install_program_migration(olexex)
    cif_metadata.install(OV)
    reflection_reports.install(OV)
    _install_absolute_panel()
    for fn in (panel, click, fastui):
        OV.registerFunction(fn, False, 'xtr')
    try:
        _install_panel()
    except Exception as error:
        _emit_line('XTR: using standard Olex2 refresh (%s)' % error)
    _install_map_and_platon_hooks()
    if _NATIVE_COMPAT:
        _install_native_compatibility(RunPrg)
    # A scoped dispatcher is the native refine macro's Python entry point.
    if not hasattr(RunPrg, '_xtalrefine_original_do_refine'):
        RunPrg._xtalrefine_original_do_refine = RunPrg.do_refine
    def do_refine():
        if OV.GetParam('snum.refinement.program') == name:
            return _refine_selected()
        return RunPrg._xtalrefine_original_do_refine()
    RunPrg.do_refine = RunPrg._xtr_dispatch = do_refine
    OV.registerFunction(do_refine, True, 'refine')
    # Invalidate the executable-discovery cache; the executable has an absolute path.
    selected = OV.GetParam('snum.refinement.program', 'ShelXL')
    olexex.available_refinement_programs = None
    choices = olexex.get_refinement_programs()
    if name not in choices.split(';'):
        olexex.available_refinement_programs = sorted(set(choices.split(';') + [name]))
        olexex.get_refinement_programs()
    if OV.HasGUI():
        try:
            OV.SetControlValue('SET_snum_refinement_PROGRAM', selected)
        except RuntimeError:
            pass  # Startup can precede creation of the HTML control.
    print('XtalRefine 0.14.0-beta.1 registered. Use spy.xtr.output() for the full log.')
    _emit_line('Backend = %s, full audit = %s. Use spy.xtr.backend(auto/cpu/gpu) and spy.xtr.audit(on/off).' %
          (_BACKEND, 'on' if _FULL_AUDIT else 'off'))
    if _BACKEND in ('auto', 'gpu'):
        threading.Thread(target=_prewarm_worker, name='XtalRefine-prewarm', daemon=True).start()
    path = os.path.splitext(OV.FileFull())[0] + '.res'
    if selected == name and os.path.isfile(path):
        try:
            values = results.read(path)
        except (OSError, ValueError):
            pass
        else:
            _sync_statistics(values)
            _refresh_statistics_ui()
    return True


OV.registerFunction(install_program, False, 'xtr')
install_program()
