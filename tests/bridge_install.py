"""Exercise the PowerShell installer using only disposable mock Olex2 trees.

Run on Windows with Python 3.8 or newer. No Olex2 installation or GPU needed.
"""
from pathlib import Path
import codecs
import re
import shutil
import subprocess
import tempfile
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]
TOOL = shutil.which('powershell.exe') or shutil.which('pwsh.exe')
LEGACY = """# BEGIN CrystalRefine-GPU startup
import runpy as _crg_runpy
_crg_runpy.run_path('previous/load_olex2.py')
# END CrystalRefine-GPU startup"""


@unittest.skipUnless(sys.platform == 'win32' and TOOL, 'Requires PowerShell on Windows')
class InstallTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory(prefix='XtalRefine install ')
        self.addCleanup(folder.cleanup)
        self.base = Path(folder.name)
        self.package = self.base / "release [test] \u6676\u4f53's"
        self.package.mkdir()
        self.olex = self.base / 'test Olex2'
        self.custom = self.olex / 'etc' / 'scripts' / 'customScripts.py'
        self.custom.parent.mkdir(parents=True)
        self.installer = self.package / 'install_olex2.ps1'
        shutil.copyfile(ROOT / 'install_olex2.ps1', self.installer)
        shutil.copytree(ROOT / 'olex2', self.package / 'olex2')
        for name in ('load_olex2.py', 'XtalRefine.exe', 'spacegroups.dat', 'scattering.csv',
                     'absorption_nist.csv', 'anomalous_dispersion.csv'):
            (self.package / name).touch()

    def command(self, *args, fails=False):
        p = subprocess.run([TOOL, '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File',
                            str(self.installer), '-Olex2Directory', str(self.olex)] + list(args),
                           cwd=self.base, input=b'', stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=30)
        self.assertEqual(p.returncode == 0, not fails, p.stdout)
        return p.stdout

    def roundtrip(self, data):
        self.custom.write_bytes(data)
        self.command('-WhatIf')
        self.assertEqual(data, self.custom.read_bytes())
        self.assertEqual(list(self.custom.parent.iterdir()), [self.custom])
        self.command()
        first = self.custom.read_bytes()
        installed = first.decode('utf-8-sig')
        self.assertEqual(first.startswith(codecs.BOM_UTF8), data.startswith(codecs.BOM_UTF8))
        self.assertIn("_xtr_backend = 'auto'", installed)
        self.assertEqual(len(re.findall(r'(?m)^[^\r\n#]*\.run_path\(', installed)), 1)
        backups = list(self.custom.parent.glob('*.before-xtalrefine-*'))
        self.assertEqual(len(backups), 1)
        self.assertEqual(backups[0].read_bytes(), data)
        compile(first, str(self.custom), 'exec')
        self.command()
        self.assertEqual(first, self.custom.read_bytes())
        self.command('-Backend', 'cpu', '-FullAudit', '-NativeCompat')
        self.assertIn(b"_xtr_backend = 'cpu'", self.custom.read_bytes())
        self.command('-Uninstall')
        self.assertEqual(data, self.custom.read_bytes())

    def test_existing(self):
        data = 'import example\n' + LEGACY + '\nimport other_plugin\n'
        self.roundtrip(codecs.BOM_UTF8 + data.replace('\n', '\r\n').encode('utf8'))

    def test_fresh(self):
        self.roundtrip(b"import other_plugin")  # no trailing newline

    def test_ambiguous(self):
        for text in (LEGACY + '\n' + LEGACY, LEGACY.splitlines()[0], "# END XtalRefine startup",
                     "import runpy\nrunpy.run_path('previous/load_olex2.py')"):
            self.custom.write_bytes(text.encode('utf8'))
            self.command(fails=True)
            self.assertEqual(self.custom.read_bytes(), text.encode('utf8'))

    def test_missing_files(self):
        (self.package / 'XtalRefine.exe').unlink()
        self.custom.write_bytes(b"import example\n")
        self.command(fails=True)
        self.assertEqual(self.custom.read_bytes(), b"import example\n")


if __name__ == '__main__':
    unittest.main()
