"""Filesystem transactions for stable Olex2 refinement paths (no Olex2 imports)."""
import contextlib
import tempfile
import datetime
import errno
import json
import os
import shutil

SUFFIXES = ('.absolute.txt', '.absolute.csv', '.ins', '.res', '.lst', '.fcf', '.phases.fcf', '.cif', '.intensities.fcf',
            '.ccp4', '.peaks.csv', '.cycles.csv', '.parameters.csv', '.restraints.csv', '.planes.csv', '.reflections.csv', '.outliers.csv', '.outliers.html', '.reflection_selection.csv', '.reflection-summary.json', '.uncertainty-summary.json', '_tables.html',
            '.console.txt', '.error.txt')


def working_base(original):
    """Bring models loaded from the old snapshot layout back to their project."""
    root = os.path.dirname(os.path.abspath(original))
    if os.path.basename(os.path.dirname(root)).lower() in ('.xtalrefine', '.crystalrefine'):
        root = os.path.dirname(os.path.dirname(root))
    return os.path.join(root, os.path.splitext(os.path.basename(original))[0])


def new_run(base):
    stamp = datetime.datetime.now().strftime('%Y%m%d-%H%M%S-%f')
    path = os.path.join(os.path.dirname(base), 'xtalrefine_history',
                        os.path.basename(base), stamp)
    os.makedirs(path)
    return path


def manifest(directory, **data):
    path = os.path.join(directory, 'run.json')
    with open(path, 'w', encoding='utf-8') as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2)


def _prepared_copy(src, dst):
    """Create a complete, private copy on the destination volume."""
    fd, tmp = tempfile.mkstemp(prefix='.xtr-', suffix='.tmp', dir=os.path.dirname(os.path.abspath(dst)))
    os.close(fd)
    try:
        shutil.copy2(src, tmp)
        return tmp
    except Exception:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def restore_copy(src, dst):
    tmp = _prepared_copy(src, dst)
    try:
        os.replace(tmp, dst)
    finally:
        if os.path.isfile(tmp):
            os.remove(tmp)


def _move_or_copy(src, dst):
    try:
        os.replace(src, dst)
    except OSError as err:
        if err.errno != errno.EXDEV:
            raise
        tmp = _prepared_copy(src, dst)
        try:
            os.replace(tmp, dst)
        finally:
            if os.path.isfile(tmp):
                os.remove(tmp)
        # The original staging copy is removed only after the commit succeeds.


@contextlib.contextmanager
def map_fcf(stem):
    """Temporary phases for native MapView. Never discard an unresolved backup."""
    fcf, phases = stem + '.fcf', stem + '.phases.fcf'
    backup = stem + '.list4.xtr_map_bak'
    if os.path.lexists(backup):
        raise RuntimeError('Unresolved FCF backup. Recover the original before viewing a map: ' + backup)
    if not os.path.isfile(fcf) or not os.path.isfile(phases):
        yield
        return
    import re
    with open(fcf, 'r', encoding='utf-8-sig', errors='replace') as stream:
        native = re.search(r'_shelx_refln_list_code\s+[36]\b', stream.read(2048))
    if native:
        yield
        return
    tmp = _prepared_copy(phases, fcf)
    try:
        if not os.path.getsize(tmp):
            raise ValueError('Empty phase file: ' + phases)
        # os.rename on Windows refuses to overwrite a concurrently created backup.
        os.rename(fcf, backup)
        try:
            os.replace(tmp, fcf)
            yield
        finally:
            try:
                os.replace(backup, fcf)
            except OSError as err:
                raise RuntimeError('Could not restore main FCF. Preserve and recover ' + backup) from err
    finally:
        if os.path.isfile(tmp):
            os.remove(tmp)


def publish(staged, target, archive, extras=None, guard=None, retire=(), snapshot_base=None):
    """Archive the previous generation and roll it back on any commit error.

    The original live INS may already have a backup made before Olex2 saved it.
    Extra inputs are copied, never moved. Missing generated files retire stale
    outputs. Explicit retire entries are for mask companions only.
    """
    if os.path.lexists(target + '.list4.xtr_map_bak'):
        raise RuntimeError('Recover the outstanding MapView FCF backup before refinement: ' + target)
    extra_map = dict(extras or {})
    sources = {suffix: staged + suffix for suffix in SUFFIXES
               if os.path.isfile(staged + suffix)}
    if snapshot_base is not None:
        # These two files originate at the bridge. Keep both inside the
        # existing publication journal, alongside all generated outputs.
        for suffix in ('.ins', '.console.txt'):
            path = snapshot_base + suffix
            if not os.path.isfile(path) or suffix in sources:
                raise RuntimeError('Missing or conflicting snapshot file: ' + path)
            sources[suffix] = path
    sources.update(extra_map)
    suffixes = list(dict.fromkeys(list(SUFFIXES) + list(extra_map) + list(retire)))
    if any(not s or '/' in s or '\\' in s for s in suffixes):
        raise ValueError('Invalid output suffix')
    previous = os.path.join(archive, 'previous')
    os.makedirs(previous, exist_ok=True)
    old, prepared, changed = {}, {}, []
    try:
        for suffix, src_path in extra_map.items():
            prepared[suffix] = _prepared_copy(src_path, target + suffix)
        if guard:
            guard(prepared)
        for suffix in suffixes:
            destination = target + suffix
            has_dest = os.path.isfile(destination)
            has_src = suffix in sources
            if not has_dest and not has_src:
                continue
            if has_dest:
                backup = os.path.join(previous, os.path.basename(target) + suffix)
                if not os.path.isfile(backup):
                    # On NTFS, a hard link keeps the entire old file in the
                    # archive while the new file replaces its original name.
                    # Do not leave a link pointing to a live file on failure.
                    if has_src and os.name == "nt" and not os.path.islink(destination):
                        try:
                            os.link(destination, backup)
                        except FileExistsError:
                            raise
                        except OSError:
                            pass  # Cross-volume, permissions or no link support.
                        else:
                            try:
                                _move_or_copy(prepared.get(suffix, sources[suffix]), destination)
                            except Exception:
                                if os.path.isfile(destination) and os.path.samefile(destination, backup):
                                    os.unlink(backup)
                                raise
                            old[suffix] = backup
                            changed.append(suffix)
                            continue
                    _move_or_copy(destination, backup)
                elif suffix != '.ins':
                    raise FileExistsError('Refusing to overwrite archived results: ' + backup)
                old[suffix] = backup
                # Journal the displaced file before attempting the second rename.
                changed.append(suffix)
            if has_src:
                _move_or_copy(prepared.get(suffix, sources[suffix]), destination)
                if not has_dest:
                    changed.append(suffix)
            elif has_dest and os.path.isfile(destination):
                os.remove(destination)
    except Exception as error:
        failures = []
        for suffix in reversed(changed):
            destination = target + suffix
            try:
                if suffix in old:
                    restore_copy(old[suffix], destination)
                elif os.path.isfile(destination):
                    os.remove(destination)
            except OSError as err:
                failures.append('%s: %s' % (suffix, err))
        if failures:
            raise RuntimeError('Incomplete rollback. Originals in %s. %s' %
                               (previous, ' | '.join(failures))) from error
        raise
    finally:
        for temporary in prepared.values():
            if os.path.isfile(temporary):
                try:
                    os.remove(temporary)
                except OSError as err:
                    message = 'Could not remove temporary copy %s: %s' % (temporary, err)
                    print(message.encode('ascii', 'backslashreplace').decode('ascii'))
    return sorted(sources)


def clean_work(directory):
    """Only remove the known flat staging directory after successful publication."""
    if os.path.basename(directory) != '_work':
        raise ValueError('Unexpected staging directory')
    for entry in os.listdir(directory):
        os.remove(os.path.join(directory, entry))
    os.rmdir(directory)
