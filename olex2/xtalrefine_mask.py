"""Solvent-masking bridge for Olex2/Mask (smtbx.masks) and PLATON/SQUEEZE.

Integrates XtalRefine with Olex2's native 'Use Mask' GUI controls
(Olex2 smtbx.masks and Platon SQUEEZE, Update Mask toggle, Masking Info void
table, and formula/moiety status) while keeping original HKL observations intact.
"""
from __future__ import print_function
import os
import re
import shutil
import subprocess
import time


_ABIN_RE = re.compile(r'^\s*ABIN(?:\s+1(?:\.0+)?\s+0(?:\.0+)?)?\s*(?:!.*)?$', re.IGNORECASE | re.MULTILINE)


def _as_bool(val):
    if isinstance(val, bool):
        return val
    return str(val or '').strip().lower() in ('true', '1', 'yes', 'on')


def has_abin_instruction(text):
    logical = re.sub(r'=\s*\r?\n\s*', ' ', text or '')
    return bool(_ABIN_RE.search(logical))


def ensure_abin_instruction(text):
    if has_abin_instruction(text):
        return text
    lines = (text or '').splitlines(True)
    out = []
    inserted = False
    for ln in lines:
        u = ln.lstrip().upper()
        if not inserted and (u.startswith('WGHT') or u.startswith('FVAR') or u.startswith('HKLF')):
            out.append('ABIN\n')
            inserted = True
        out.append(ln)
    if not inserted:
        out.append('ABIN\n')
    return ''.join(out)


def remove_abin_instruction(text):
    out = []
    for ln in (text or '').splitlines(True):
        if _ABIN_RE.match(ln.rstrip('\r\n')):
            continue
        out.append(ln)
    return ''.join(out)


def _strip_mask_suffix(stem):
    lower = stem.lower()
    for sfx in ('_sqd', '_sq', '-mask'):
        if lower.endswith(sfx) and len(stem) > len(sfx):
            return stem[:-len(sfx)]
    return stem


def _fab_origin(fab_path):
    if not fab_path or not os.path.isfile(fab_path):
        return None
    try:
        with open(fab_path, 'r', encoding='latin1', errors='replace') as stream:
            tail = stream.read()
        if '_platon_squeeze' in tail.lower():
            return 'Platon'
        # Check valid 0 0 0 termination
        if re.search(r'^\s*0\s+0\s+0\s+', tail, re.M):
            return 'Olex2'
    except OSError:
        pass
    return None


def _find_platon_exe(olx):
    forced = os.environ.get('PLATON_EXE', '').strip().strip('"')
    if forced:
        if not os.path.isabs(forced) or not os.path.isfile(forced):
            raise RuntimeError('PLATON_EXE must point to the full path of platon.exe.')
        return forced
    try:
        exe = olx.file.Which('platon.exe')
    except Exception:
        exe = None
    if exe and os.path.isabs(exe) and os.path.isfile(exe):
        return exe
    # Avoid searching the current structure directory implicitly on Windows.
    for item in os.environ.get('PATH', '').split(os.pathsep):
        directory = item.strip().strip('"')
        candidate = os.path.join(directory, 'platon.exe')
        if os.path.isabs(directory) and os.path.isfile(candidate):
            return candidate
    return None


def _clean_ins_for_platon(ins_text, strip_disp_fn=None):
    cleaned = remove_abin_instruction(ins_text)
    cleaned = re.sub(r'^\s*REM\s+<HklSrc[^\r\n]*\r?\n?', '', cleaned, flags=re.IGNORECASE | re.MULTILINE)
    if strip_disp_fn is not None:
        cleaned, _ = strip_disp_fn(cleaned)
    return cleaned


def _preserve_sqf_user_edits(old_sqf_path, new_sqf_path):
    """Preserve user-edited _platon_squeeze_void_content / _special_details when void count is unchanged."""
    if not os.path.isfile(old_sqf_path) or not os.path.isfile(new_sqf_path):
        return
    try:
        from iotbx import cif
        def _load(p):
            raw = open(p, 'r', encoding='utf-8-sig', errors='replace').read()
            if not raw.lstrip().lower().startswith('data_'):
                raw = 'data_sq\n_platon_squeeze_special_details ?\n' + raw
            m = cif.reader(input_string=raw).model()
            return next(iter(m.values())) if len(m) else None
        old_b = _load(old_sqf_path)
        new_b = _load(new_sqf_path)
        if old_b is None or new_b is None:
            return
        old_c = old_b.get('_platon_squeeze_void_content')
        new_c = new_b.get('_platon_squeeze_void_content')
        changed = False
        if old_c is not None and new_c is not None and len(old_c) == len(new_c):
            merged_c = []
            for oc, nc in zip(old_c, new_c):
                ocs = str(oc).strip().strip("'").strip('"').strip()
                if ocs and ocs != '?':
                    merged_c.append(oc)
                    changed = True
                else:
                    merged_c.append(nc)
            if changed and '_platon_squeeze_void' in new_b.loops:
                new_b.loops['_platon_squeeze_void']['_platon_squeeze_void_content'] = merged_c
        old_sd = str(old_b.get('_platon_squeeze_special_details', '?')).strip()
        if old_sd and old_sd not in ('?', "''", '""'):
            new_b['_platon_squeeze_special_details'] = old_sd
            changed = True
        if changed:
            with open(new_sqf_path, 'w', encoding='ascii', newline='\n') as out:
                new_b.show(out=out)
    except Exception:
        pass


def _run_platon_squeeze(olx, ins_text, hkl_path, hkl_base, model_base, jobdir, emit, strip_disp_fn=None, timeout=180.0, backend="auto", previous_base=None):
    platon_exe = _find_platon_exe(olx)
    if not platon_exe:
        raise RuntimeError('Set PLATON_EXE to the full path of platon.exe or add its directory to Olex2 or system PATH.')
    sq_dir = os.path.join(jobdir, '_squeeze')
    os.makedirs(sq_dir, exist_ok=True)
    stem = 'sqmodel'
    ins_staged = os.path.join(sq_dir, stem + '.ins')
    hkl_staged = os.path.join(sq_dir, stem + '.hkl')
    cleaned_ins = _clean_ins_for_platon(ins_text, strip_disp_fn)
    with open(ins_staged, 'w', encoding='ascii', errors='replace', newline='\n') as stream:
        stream.write(cleaned_ins)
    shutil.copy2(hkl_path, hkl_staged)

    env = os.environ.copy()
    chk_def = os.path.join(os.path.dirname(platon_exe), 'check.def')
    if os.path.isfile(chk_def) and not os.path.isfile(env.get('CHECKDEF', '')):
        env['CHECKDEF'] = chk_def

    info = subprocess.STARTUPINFO()
    info.dwFlags |= subprocess.STARTF_USESHOWWINDOW
    info.wShowWindow = 0

    platon_target = stem + '.ins'
    is_twinned = bool(re.search(r'^\s*(?:TWIN\b|BASF\b|HKLF\s+5\b)', cleaned_ins, re.IGNORECASE | re.MULTILINE))
    xtr_exe = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'XtalRefine.exe')
    if is_twinned and os.path.isfile(xtr_exe):
        pre_ins_text = re.sub(r'^\s*(?:LIST|ACTA)\b[^\r\n]*\r?\n?', '', cleaned_ins, flags=re.IGNORECASE | re.MULTILINE)
        pre_ins_text = re.sub(r'^(\s*HKLF\b)', 'ACTA\nLIST 8\n\\1', pre_ins_text, count=1, flags=re.IGNORECASE | re.MULTILINE)
        pre_ins_path = os.path.join(sq_dir, stem + '_pre.ins')
        with open(pre_ins_path, 'w', encoding='ascii', errors='replace', newline='\n') as stream:
            stream.write(pre_ins_text)
        emit('XtalRefine: generating CIF + detwinned LIST 8 FCF for twinned PLATON/SQUEEZE...')
        try:
            p_pre = subprocess.run(
                [xtr_exe, pre_ins_path, '--backend', backend, '--cycles', '0', '--hkl', hkl_staged,
                 '--output', os.path.join(sq_dir, stem), '--cif', '--no-map', '--fast-io'],
                cwd=os.path.dirname(xtr_exe),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=600,
                startupinfo=info,
                creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0),
            )
        except subprocess.TimeoutExpired as error:
            raise RuntimeError('Twin LIST 8 precomputation timed out.') from error
        pre_log = p_pre.stdout.decode('utf-8', errors='replace')
        with open(os.path.join(sq_dir, 'precompute.log'), 'w', encoding='utf-8', newline='') as stream:
            stream.write(pre_log)
        for line in pre_log.splitlines():
            if re.match(r'(?i)^\s*(?:review|warn(?:ing)?|error|fatal|notice)\b', line):
                emit('Twin LIST 8 precomputation: ' + line)
        if p_pre.returncode == 0 and os.path.isfile(os.path.join(sq_dir, stem + '.cif')) and os.path.isfile(os.path.join(sq_dir, stem + '.fcf')):
            platon_target = stem + '.cif'
        else:
            raise RuntimeError('Twin LIST 8 precomputation failed. ' + pre_log[-600:])

    lis_path = os.path.join(sq_dir, stem + '_sq.lis')
    fab_staged = os.path.join(sq_dir, stem + '_sq.fab')
    sqf_staged = os.path.join(sq_dir, stem + '_sqd.sqf')
    sqf_alt_staged = os.path.join(sq_dir, stem + '_sq.sqf')
    log_path = os.path.join(sq_dir, 'platon_squeeze.log')

    emit('XtalRefine: running PLATON/SQUEEZE (' + platon_exe + ' -q ' + platon_target + ')...')
    t0 = time.monotonic()
    prev_sig = None
    stable_since = None
    with open(log_path, 'w', encoding='utf-8', newline='\n') as log_stream:
        proc = subprocess.Popen(
            [platon_exe, '-q', platon_target],
            cwd=sq_dir,
            stdin=subprocess.DEVNULL,
            stdout=log_stream,
            stderr=subprocess.STDOUT,
            startupinfo=info,
            creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0),
            env=env,
        )
        try:
            while True:
                if proc.poll() is not None:
                    break
                normal_end = False
                if os.path.isfile(lis_path):
                    try:
                        with open(lis_path, 'r', encoding='latin1', errors='replace') as lf:
                            lis_txt = lf.read()
                        normal_end = ('NORMAL END of PLATON' in lis_txt)
                    except OSError:
                        pass
                if normal_end and os.path.isfile(fab_staged) and os.path.getsize(fab_staged) > 0:
                    st = os.stat(fab_staged)
                    sig = (st.st_size, getattr(st, 'st_mtime_ns', st.st_mtime))
                    if sig == prev_sig:
                        if stable_since is None:
                            stable_since = time.monotonic()
                        elif time.monotonic() - stable_since >= 0.8:
                            proc.terminate()
                            proc.wait(timeout=5.0)
                            break
                    else:
                        prev_sig = sig
                        stable_since = None
                elif normal_end and not os.path.isfile(fab_staged):
                    if stable_since is None:
                        stable_since = time.monotonic()
                    elif time.monotonic() - stable_since >= 1.2:
                        proc.terminate()
                        proc.wait(timeout=5.0)
                        break
                if time.monotonic() - t0 > timeout:
                    proc.kill()
                    proc.wait(timeout=5.0)
                    raise RuntimeError('PLATON/SQUEEZE timed out after %.0f s' % timeout)
                time.sleep(0.15)
        finally:
            if proc.poll() is None:
                try:
                    proc.kill()
                    proc.wait(timeout=2.0)
                except Exception:
                    pass

    if not os.path.isfile(fab_staged) or os.path.getsize(fab_staged) == 0:
        lis_note = ''
        if os.path.isfile(lis_path):
            try:
                lis_txt = open(lis_path, 'r', encoding='latin1', errors='replace').read()
                if 'NO RESIDUAL DENSITY' in lis_txt.upper() or 'NO SOLVENT' in lis_txt.upper() or 'NO VOID' in lis_txt.upper():
                    return None
                for ln in lis_txt.splitlines():
                    if 'ABORT' in ln.upper() or 'ERROR' in ln.upper():
                        lis_note = ': ' + ln.strip()
                        break
            except OSError:
                pass
        if not lis_note:
            lis_note = ' (no FAB generated; inspect ' + log_path + ')'
        raise RuntimeError('PLATON/SQUEEZE failed' + lis_note)

    if not os.path.isfile(lis_path):
        raise RuntimeError('PLATON completion record missing: ' + lis_path)
    with open(lis_path, encoding='latin1') as stream:
        if 'NORMAL END OF PLATON' not in stream.read().upper():
            raise RuntimeError('PLATON did not confirm normal completion; no mask published')
    dst_fab = hkl_base + '.fab'
    tmp_fab = dst_fab + '.xtr-sq.tmp'
    shutil.copy2(fab_staged, tmp_fab)
    os.replace(tmp_fab, dst_fab)

    dst_sqf = hkl_base + '_sqd.sqf'
    chosen_sqf = sqf_staged if os.path.isfile(sqf_staged) else (sqf_alt_staged if os.path.isfile(sqf_alt_staged) else None)
    if chosen_sqf:
        tmp_sqf = dst_sqf + '.xtr-sq.tmp'
        shutil.copy2(chosen_sqf, tmp_sqf)
        _preserve_sqf_user_edits((previous_base or hkl_base) + '_sqd.sqf', tmp_sqf)
        os.replace(tmp_sqf, dst_sqf)

    if os.path.isfile(lis_path):
        try:
            shutil.copy2(lis_path, model_base + '_sq.lis')
        except OSError:
            pass
    emit('XtalRefine: PLATON/SQUEEZE completed in %.2f s -> %s' % (time.monotonic() - t0, os.path.basename(dst_fab)))
    return dst_fab


def _run_olex2_mask(OV, olx, hkl_base, emit):
    import cctbx_olex_adapter as COA
    emit('XtalRefine: computing Olex2 Solvent Mask (smtbx.masks)...')
    t0 = time.monotonic()
    olx.stopwatch.run(COA.OlexCctbxMasks)
    current = getattr(olx, 'current_mask', None)
    if current is None or current.flood_fill.n_voids() <= 0:
        return None
    f_mask = current.f_mask()
    dst_fab = hkl_base + '.fab'
    COA.write_fab(f_mask, dst_fab)
    emit('XtalRefine: Olex2 Solvent Mask completed in %.2f s -> %s' % (time.monotonic() - t0, os.path.basename(dst_fab)))
    return dst_fab


def _refresh_mask_info_panel(OV):
    try:
        OV.SetVar('current_mask_sqf', '')
        import gui.tools.GetMaskInfo as gmi
        gmi.get_mask_info()
    except Exception:
        pass


def prepare_for_refinement(OV, olx, original_path, hkl_path, emit, jobdir, strip_disp_fn=None, backend="auto"):
    """Synchronize Olex2's Use Mask / ABIN state and compute or validate the .fab file.

    Returns dict: {'active': bool, 'fab_path': str|None, 'hkl_path': str, 'program': str|None}
    """
    model_dir = os.path.dirname(original_path)
    model_stem = os.path.splitext(os.path.basename(original_path))[0]
    model_base = os.path.join(model_dir, model_stem)

    # Restore original HKL if a legacy *-mask.hkl was bound in an older session.
    modified_hkl = os.path.join(model_dir, model_stem + '-mask.hkl')
    if os.path.normcase(os.path.abspath(hkl_path)) == os.path.normcase(os.path.abspath(modified_hkl)):
        orig_src = ''
        try:
            orig_src = olx.GetVar('snum.masks.original_hklsrc', '') or OV.GetParam('snum.masks.original_hklsrc') or ''
        except Exception:
            orig_src = ''
        if orig_src and os.path.isfile(orig_src):
            OV.HKLSrc(orig_src)
            hkl_path = os.path.abspath(orig_src)

    use_mask = _as_bool(OV.GetParam('snum.refinement.use_solvent_mask', False))
    try:
        ins_has_abin = (olx.Ins('ABIN') != 'n/a')
    except Exception:
        ins_has_abin = False

    if not use_mask and ins_has_abin:
        # Loaded structure already carries ABIN; sync GUI state so mask stays active.
        OV.SetParam('snum.refinement.use_solvent_mask', True)
        use_mask = True

    if not use_mask:
        return {'active': False, 'fab_path': None, 'hkl_path': hkl_path, 'program': None}

    prg = str(OV.GetParam('snum.refinement.recompute_mask_before_refinement_prg', 'Olex2') or 'Olex2').strip()
    if prg.lower().startswith('platon'):
        prg = 'Platon'
    else:
        prg = 'Olex2'
    recompute = _as_bool(OV.GetParam('snum.refinement.recompute_mask_before_refinement', False))

    hkl_stem = _strip_mask_suffix(os.path.splitext(os.path.basename(hkl_path))[0])
    hkl_base = os.path.join(os.path.dirname(hkl_path), hkl_stem)
    primary_fab = hkl_base + '.fab'

    existing_fab = None
    for cand in (model_base + '.fab', primary_fab, model_base + '_sq.fab', hkl_base + '_sq.fab'):
        if os.path.isfile(cand) and os.path.getsize(cand) > 0:
            existing_fab = os.path.abspath(cand)
            break

    existing_origin = _fab_origin(existing_fab)
    need_compute = recompute or (existing_fab is None) or (existing_origin is None)

    if not need_compute and existing_origin != prg:
        # Reuse existing valid .fab when Update Mask is unchecked and sync GUI dropdown to its actual origin.
        OV.SetParam('snum.refinement.recompute_mask_before_refinement_prg', existing_origin)
        prg = existing_origin

    extras, retire = {}, ()
    source_hkl_digest = None
    if need_compute:
        from xtalrefine_cif import _digest
        source_hkl_digest = _digest(hkl_path)
        mask_dir = os.path.join(jobdir, '.xtr-mask-job')
        os.makedirs(mask_dir)
        mask_base = os.path.join(mask_dir, model_stem)
        if prg == 'Platon':
            # Export current live snapshot so PLATON SQUEEZE sees latest in-memory host edits.
            snap_ins = os.path.join(jobdir, 'pre_mask_snapshot.ins')
            live_ins = model_base + '.ins'
            olx.File(live_ins)
            shutil.copy2(live_ins, snap_ins)
            with open(snap_ins, 'r', encoding='utf-8-sig', errors='replace') as stream:
                snap_text = stream.read()
            fab_path = _run_platon_squeeze(olx, snap_text, hkl_path, mask_base, mask_base,
                                           jobdir, emit, strip_disp_fn=strip_disp_fn, backend=backend,
                                           previous_base=model_base)
        else:
            fab_path = _run_olex2_mask(OV, olx, mask_base, emit)
        if _digest(hkl_path) != source_hkl_digest:
            raise RuntimeError('HKL changed while computing the solvent mask')

        if not fab_path:
            msg = 'There are no solvent-accessible voids! Disabling solvent mask.'
            emit('XtalRefine: ' + msg)
            OV.SetParam('snum.refinement.use_solvent_mask', False)
            try:
                olx.DelIns('ABIN')
            except Exception:
                pass
            try:
                import OlexVFS
                OlexVFS.write_to_olex('mask_notification.htm', msg, 1)
            except Exception:
                pass
            return {'active': False, 'fab_path': None, 'hkl_path': hkl_path, 'program': None}
        retire = ('.sqf', '_sq.sqf', '_sqd.sqf', '_sq.lis')
        for suffix in ('.fab',) + retire:
            if os.path.isfile(mask_base + suffix):
                extras[suffix] = mask_base + suffix
    else:
        fab_path = existing_fab

    try:
        olx.AddIns('ABIN', q=True)
    except Exception:
        pass
    OV.SetParam('snum.refinement.use_solvent_mask', True)
    try:
        OV.SetVar('masking_dte', time.ctime(os.path.getmtime(fab_path)))
        OV.SetVar('masking_src', os.path.basename(fab_path))
    except Exception:
        pass
    return {'active': True, 'fab_path': os.path.abspath(fab_path), 'hkl_path': hkl_path, 'program': prg,
            'extras': extras, 'retire': retire, 'mask_hkl_sha256': source_hkl_digest}


def refresh_gui_after_refinement(OV, mask_state):
    if not mask_state:
        return
    if mask_state.get('active'):
        OV.SetParam('snum.refinement.use_solvent_mask', True)
        if mask_state.get('program'):
            OV.SetParam('snum.refinement.recompute_mask_before_refinement_prg', mask_state['program'])
        _refresh_mask_info_panel(OV)
    else:
        OV.SetParam('snum.refinement.use_solvent_mask', False)
