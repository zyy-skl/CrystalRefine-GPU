"""Synthetic archive parser, selection and fixed twin regression tests."""
import csv,sys,json,tempfile,subprocess as sp
from pathlib import Path
root=Path(__file__).resolve().parents[1]
src=root/'tests/data/fixed_clean'
exe=root/'XtalRefine.exe'
ins=(src/'m.ins').read_text()
rows=(src/'m.hkl').read_text().splitlines()
backend='gpu' if '--gpu' in sys.argv else 'cpu'
with tempfile.TemporaryDirectory() as tmp:
 def run(k,s=ins,h=rows,error=False):
  d=Path(tmp)/k;d.mkdir()
  (d/'m.ins').write_text(s)
  (d/'m.hkl').write_text('\n'.join(h)+'\n')
  p=sp.run([exe,'m.ins','--backend',backend,'--cycles','0','--cif','--no-map','--output','r'],cwd=d,capture_output=True)
  log=(p.stdout+p.stderr).decode(errors='replace')
  if error:
   assert p.returncode==2 and not (d/'r.res').exists(),(k,log[-300:])
   return log
  assert p.returncode==0,(k,log[-300:])
  f=json.loads((d/'r.reflection-summary.json').read_bytes())
  assert f['version']=='0.14.0-beta.1'
  return f,(d/'r.res').read_text(),log
 base,res,log=run('base')
 assert run('joined',ins,[rows[0][:12]+' 8177.3511389.00   1']+rows[1:])[0]['raw_reflections']==base['raw_reflections']
 print('PASS adjacent fixed-width fields')
 assert run('joined_unparseable',ins,[rows[0][:12]+' 8177.3?11389.00   1']+rows[1:],True)
 print('PASS corrupt numeric field rejected')
 change=ins.replace('LIST 4','LIST4\nDAMP\nDAMP\nEQIV$1 x,y,z+1,')
 assert run('compact',change)[0]['retained_reflections']==base['retained_reflections']
 print('PASS compact punctuation and duplicate DAMP')
 flag=[r[:28]+('  -1' if n%9==1 else '   1') for n,r in enumerate(rows)]
 assert 'negative batch flags' in run('flags',ins,flag)[2]
 assert 'HKLF 5' in run('badflags',ins,[flag[0][:28]+'  -2']+flag[1:],True)
 print('PASS signed batch and mixed-domain rejection')
 twin=ins.replace('HKLF 4','TWIN\nHKLF 4')
 assert 'redundant centrosymmetric' in run('redundant',twin)[2]
 def noncentric(s):return s.replace('LATT 1','LATT -1')
 _,res,log=run('equal',noncentric(twin))
 assert 'fixed equal' in log and 'TWIN ' in res and '\nBASF ' not in res
 print('PASS no fictitious BASF/Flack parameter')

