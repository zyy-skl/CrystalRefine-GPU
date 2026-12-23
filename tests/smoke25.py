"""XtalRefine 0.14.0-beta.1. Self-contained CPU regression. Use --gpu on sm_86, sm_89 or sm_120."""
from pathlib import Path
import subprocess as sp, json, csv, sys, tempfile, hashlib,re
pkg=Path(__file__).resolve().parent.parent
root=Path(tempfile.mkdtemp(prefix='XTR 0140 roundtrip '))
engine=pkg/'XtalRefine.exe'
backend='gpu' if '--gpu' in sys.argv else 'cpu'
def test(ok,msg):
 if not ok:raise AssertionError(msg)
 print("PASS",msg,flush=True)
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def get(d):
 return {r['parameter']:(float(r['value']),float(r['standard_uncertainty']) if r['standard_uncertainty'] else None) for r in csv.DictReader((d/'r.parameters.csv').open(encoding='utf-8-sig'))}
def model(k):return (pkg/'tests/data'/k/'m.ins').read_text(encoding='ascii')
def run(k,s=None,name=None,n=0,fail=False,cif=True,rows=None):
 d=root/(name or k);d.mkdir()
 src=pkg/'tests/data'/k
 (d/'t.ins').write_text(s or model(k),encoding='ascii')
 (d/'t.hkl').write_bytes(rows or (src/'m.hkl').read_bytes())
 cmd=[engine,'t.ins','--backend',backend,'--cycles',str(n),'--no-map','--output','r']
 if cif:cmd.append('--cif')
 res=sp.run(cmd,cwd=d,stdout=sp.PIPE,stderr=sp.STDOUT,stdin=sp.DEVNULL,timeout=100)
 (d/'log.txt').write_bytes(res.stdout)
 if fail:
  if res.returncode!=2 or (d/'r.res').exists():raise AssertionError(d)
  return res.stdout.decode('utf8','replace')
 if res.returncode!=0:raise RuntimeError(d,res.stdout[-500:])
 meta=json.loads((d/'r.reflection-summary.json').read_text(encoding='utf8'))
 if any(meta[key+'_sha256']!=digest(d/v) for key,v in [('input','t.ins'),('hkl','t.hkl'),('res','r.res')]):raise AssertionError("hash mismatch")
 return d
def status(d):return json.loads((d/'r.uncertainty-summary.json').read_text(encoding='utf8'))
if __name__=='__main__':
 print(root)
 for kind in ('center4','center5'):
  p=get(run(kind,n=20))
  test(abs(p['BASF1'][0]-.35)<1e-4,kind+' BASF recovery')
 a,b=[get(run(k,n=20)) for k in ('origin_afix1','origin_explicit')]
 test(len(a)==len(b)==5 and abs(a['C1.0'][0]-.417)<1e-5 and max(abs(a[k][0]-b[k][0]) for k in a)<1e-8,'AFIX 1 and explicit origin')
 a,b=[get(run(k,n=6)) for k in ('overlap1','overlap2')]
 test(abs(a['BASF1'][1]/b['BASF1'][1]-1)<1e-5,'repeated HKLF5 BASF s.u.')
 a,b=[run(k,n=20) for k in ('fixed_clean','fixed_extra')]
 test(abs(get(a)['scale(F)'][1]/get(b)['scale(F)'][1]-1)<1e-9 and abs(status(b)['penalty_excluded_from_variance']-100)<.001,'rank-zero DFIX and variance')
 a=run('boundary',n=20)
 test(abs(get(a)['scale(F)'][0]-1.416788)<.002 and status(a)['termination_reason']=='boundary_review','occupied boundary and free scale')
 a=run('rank')
 test(not status(a)['covariance_valid'] and not status(a)['available'] and 'covariance unavailable' in (a/'r.cif').read_text(encoding='utf8'),'singular fit status')
 bad=model('fixed_clean').replace('HKLF 4','SADI 0.02 Na1 C1 Na1 N1\nHKLF 4').replace('SFAC Na C N','SFAC Na C N')
 bad=bad.replace('SADI','N1 3 11.45 10.22 10.31 11 10.02\nSADI')
 test('Cycle 0: SADI line' in run('fixed_clean',bad,'sadi',n=10,fail=True),'unsafe SADI stopped')
 near=model('origin_afix1').replace('HKLF 4','DFIX 2.85131548587665 0.0000001 Na1 C1\nHKLF 4')
 strong=run('origin_afix1',near,'stiff')
 u=status(strong)
 test(u['covariance_valid'] and '1 stiff distance row' in u['arithmetic'] and u['restraint_Jacobian_rank']==1 and all(v[1]>0 for v in get(strong).values()),'full-weight stiff-row covariance update')
 for k in ('center4','center5'):
  original=pkg/'tests/data'/k
  lines=(original/'m.hkl').read_text().splitlines()
  bad=lines[0][:4].replace('   1','  49')+lines[0][4:]
  if k=='center5':bad+='\n'+lines[1]
  newlines=[bad]+lines
  limit=run(k,name=k+'_bragg',n=0,rows=('\n'.join(newlines)+'\n').encode('ascii'))
  raw=(limit/'r.reflection_selection.csv').read_text(encoding='utf-8-sig')
  test('sin_theta_gt_1' in raw and 'sin(theta) > 1' in (limit/'r.lst').read_text(encoding='utf8') and json.loads((limit/'r.reflection-summary.json').read_text())['retained_reflections']==32,k+' Bragg sphere and whole-group exclusion')
 base=model('labels')
 for sf in [9,10]:
  for size in [5,6,16]:
   lab='S'+'1'*(size-1)
   extra='H Li Na Mg '+('Al ' if sf==10 else '')
   t=base.replace('SFAC C N O F S','SFAC C N O F '+extra+'S').replace('UNIT 2 1 1 1 1','UNIT 2 1 1 1 '+'0 '*(sf-5)+'1').replace('S1 5 ',lab+' '+str(sf)+' ')
   a=run('labels',t,lab+str(sf))
   s=(a/'r.res').read_text(encoding='utf8')
   b=run('labels',s,lab+str(sf)+'_reread')
   test(bool(re.search('(?m)^'+lab+r'\s+'+str(sf)+r'\s+',s)) and get(a).keys()==get(b).keys(),'label '+str(size)+' SFAC '+str(sf))
 for acta in [True,False]:
  t=base.replace('ACTA','ACTA' if acta else '').replace('HKLF 4','OMIT 4 180\nHKLF 4')
  test('OMIT' in run('labels',t,'omit'+str(acta),fail=True,cif=not acta),'positive OMIT blocked '+('ACTA' if acta else '--cif'))
 test('multiplier' in run('labels',base.replace('LIST 4','LIST 4 0'),'zero',fail=True).lower(),'zero LIST multiplier rejected')
 a=run('labels',base.replace('LIST 4','LIST 4 0.0001'),'tiny')
 test(bool(re.search(r'(?im)^_.*multiplier\s+0\.0001\s*$',(a/'r.fcf').read_text())),'small LIST multiplier preserved')
 a=run('labels',base.replace('DISP C 0 0 0','DISP C 0.03 0.07'),'legacy')
 test(bool(re.search(r'(?m)^DISP C 0\.03 0\.07\s+\d',(a/'r.res').read_text())),'legacy DISP completed')
 print('All release checks passed',backend,flush=True)