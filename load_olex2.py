"""Load this package's Olex2 bridge. Safe to relocate with the entire package."""
import importlib as _xtr_importlib
import os as _xtr_os
import sys as _xtr_sys
import subprocess as _xtr_sp


def _xtr_load():
    # runpy.run_path sets __file__. Some Olex2 py.run wrappers set only
    # the code object's filename. Do not guess from the current project.
    filename = _xtr_sys._getframe().f_code.co_filename
    if not _xtr_os.path.isfile(filename):
        filename = globals().get('__file__', '')
    if not filename or _xtr_os.path.basename(filename).lower() != 'load_olex2.py':
        raise RuntimeError('Use install_olex2.ps1 or runpy.run_path with the absolute path of load_olex2.py')
    root = _xtr_os.path.dirname(_xtr_os.path.realpath(filename))
    folder = _xtr_os.path.join(root, 'olex2')
    if 'crystalrefine' in _xtr_sys.modules:
        raise RuntimeError('CrystalRefine-GPU is still loaded. Use install_olex2.ps1 and restart Olex2.')
    if not _xtr_os.path.isfile(_xtr_os.path.join(root, 'XtalRefine.exe')):
        raise RuntimeError('Missing XtalRefine.exe in ' + root)
    exe = _xtr_os.path.join(root, 'XtalRefine.exe')
    check = _xtr_sp.run([exe, '--version'], cwd=root, timeout=15, stdout=_xtr_sp.PIPE,
                        stderr=_xtr_sp.STDOUT, creationflags=getattr(_xtr_sp, 'CREATE_NO_WINDOW', 0))
    if check.returncode or check.stdout.strip() != b'XtalRefine 0.14.0-beta.1':
        raise RuntimeError('Expected XtalRefine 0.14.0-beta.1 at ' + exe)
    for key in ('xtalrefine', 'xtalrefine_cif', 'xtalrefine_results',
                'xtalrefine_peaks', 'xtalrefine_reflections', 'xtalrefine_mask', 'xtalrefine_workflow'):
        previous = _xtr_sys.modules.get(key)
        if previous is None:
            continue
        source = _xtr_os.path.realpath(getattr(previous, '__file__', ''))
        if _xtr_os.path.normcase(_xtr_os.path.dirname(source)) != _xtr_os.path.normcase(folder):
            raise RuntimeError('Another XTR package is active at ' + source + '. Restart Olex2 after installing this package.')
    if folder in _xtr_sys.path:
        _xtr_sys.path.remove(folder)
    _xtr_sys.path.insert(0, folder)
    _xtr_importlib.invalidate_caches()
    if 'xtalrefine' in _xtr_sys.modules:
        old = _xtr_sys.modules['xtalrefine']
        if getattr(old, '_RUNNING', False):
            raise RuntimeError('Wait until refinement finishes before reloading XtalRefine.')
        if hasattr(old, '_stop_worker'):
            old._stop_worker()
        module = _xtr_importlib.reload(old)
    else:
        module = _xtr_importlib.import_module('xtalrefine')
    module._emit_line('XtalRefine ' + module.VERSION + ' loaded from ' + root)


_xtr_load()
