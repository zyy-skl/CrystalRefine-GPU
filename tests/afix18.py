"""Small AFIX/EADP/regression fixtures; standard library and a built XTR executable only."""
from pathlib import Path
import re, tempfile, subprocess
exe=Path(__file__).resolve().parents[1]/'XtalRefine.exe'
hkl=exe.parent/'tests/data/origin_afix1/m.hkl'
header="""TITL Synthetic hydrogen test
CELL 0.71073 10 10 10 90 90 90
ZERR 1 0.001 0.001 0.001 0 0 0
LATT -1
SFAC C O H
DISP C 0 0
DISP O 0 0
DISP H 0 0
UNIT 2 2 4
L.S. 0
LIST 4
WGHT 0 0
FVAR 1 .65
"""
water="""C1 1 .7 .7 .7 11 .03
O1 2 .2 .2 .2 11 .03
AFIX 7
H1 3 .28 .2 .2 11 -1.5
H2 3 .18 .28 .2 11 -1.5
AFIX 0
"""
def case(name,body,text,fail=False,head=header):
 with tempfile.TemporaryDirectory(prefix="xtr-afix-") as td:
  t=Path(td);(t/'a.ins').write_text(head+body+'HKLF 4\nEND\n',encoding='ascii')
  (t/'a.hkl').write_bytes(hkl.read_bytes())
  res=subprocess.run([exe,'a.ins','--cycles','0','--backend','cpu','--no-map'],cwd=t,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
  log=res.stdout.decode('utf8','replace')
  if (t/'a.lst').exists():log+='\n'+(t/'a.lst').read_text(errors='replace')
  if (res.returncode!=0)!=fail or text.lower() not in log.lower():raise AssertionError((name,log[:1300]))
  if not fail:
   if name=='water':
    raw=(t/'a.res').read_text(errors='replace')
    assert re.search(r'^AFIX\s+7\b',raw,re.M),raw
    assert 'H_torsion' not in (t/'a.parameters.csv').read_text()
    v=next(x for x in raw.splitlines() if x.startswith('H1 ')).split()
    assert abs(float(v[2])-.28)<1e-9
   elif name=='water bonded':
    assert 'H_torsion' in (t/'a.parameters.csv').read_text()
  print('PASS',name,flush=True)
if __name__=='__main__':
 case('water',water,'undefined torsion omitted')
 case('water bonded',water.replace('.7 .7 .7','.06 .2 .2'),'parameters')
 case('water inadequate',water.replace('.18 .28','.18 .2'),'external non-H bond',True)
 pair="""C1 1 .7 .7 .7 11 .03
PART 1
O1 2 .2 .2 .2 21 .03
PART 2
H2 3 .18 .28 .2 10.5 -1.5
O2 2 .28 .25 .2 -21 .03
PART 0
"""
 case('shared Ueq','EADP O1 O2\n'+pair,'equals O2 in its own PART by EADP')
 case('unshared Ueq',pair,'mutually exclusive',True)
 case('noncomplementary Ueq','EADP O1 O2\n'+pair.replace('-21 .03','21 .03'),'mutually exclusive',True)
 case('incompatible BIND','BIND O1 O2\nEADP O1 O2\n'+pair,'inactive between incompatible PARTs')
 case('one pivot','AFIX 6\nC1 1 .1 .2 .3 11 .02\nAFIX 0\nO1 2 .2 .3 .4 11 .03\n','no independent rotations')
 case('malformed ring','AFIX 66\nC1 1 .1 .2 .3 11 .02\nC2 1 .2 .3 .4 11 .03\nAFIX 0\n','requires 6 atoms',True)
 case('encoded origin','C1 1 .1 .2 21 11 .02\nC2 1 .2 .3 -21 11 .03\n','pair fixes midpoint')
 case('noncomplementary origin','C1 1 .1 .2 21 11 .02\nC2 1 .2 .3 21 11 .03\n','no unencoded coordinate',True)
 case('fixed special site','AFIX 1\nC1 1 .5 .5 .5 10.5 .03\nAFIX 0\nO1 2 .2 .3 .4 11 .03\n','parameters',head=header.replace('LATT -1','LATT 1'))
 case('overoccupied fixed site','AFIX 1\nC1 1 .5 .5 .5 11 .03\nAFIX 0\nO1 2 .2 .3 .4 11 .03\n','SOF exceeds',True,head=header.replace('LATT -1','LATT 1'))

 methyl="""C1 1 .50 .50 .50 11 .03
AFIX 33
H1 3 .532 .40949 .50000 11 -1.5
H2 3 .532 .545255 .421616 11 -1.5
H3 3 .532 .545255 .578384 11 -1.5
AFIX 0
PART 1
C2A 1 .35 .50 .50 21 .03
C3A 1 .35 .65 .50 21 .03
PART 2
C2B 1 .50 .35 .50 -21 .03
C3B 1 .65 .35 .50 -21 .03
PART 0
"""
 case('split methyl axis',methyl,'geometry identifies C2A')
 case('nonunique methyl axis',methyl.replace('C2B 1 .50 .35','C2B 1 .35 .50'),'ambiguous disorder direction',True)
 case('invalid methyl geometry',methyl.replace('.421616','.515'),'ambiguous disorder direction',True)
 metal="""C1 1 .50 .50 .50 11 .03
AFIX 13
H1 3 .598 .50 .50 11 -1.2
AFIX 0
C2 1 .45 .641421 .50 11 .03
C3 1 .45 .429289 .622474 11 .03
Hg1 4 .41566667 .380734 .293426 11 .03
"""
 methead=header.replace("SFAC C O H","SFAC C O H Hg").replace("UNIT 2 2 4","DISP Hg 0 0\nUNIT 3 0 1 1")
 case('validated metal contact',metal,'metal coordination and deposited H confirm Hg1',head=methead)
 case('unconfirmed metal contact',metal.replace('H1 3 .598 .50','H1 3 .50 .598'),'expected 3 non-H bonds',True,head=methead)

