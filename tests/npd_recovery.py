"""NPD restart, explicit XNPD and Cartesian clipping tests. Requires numpy."""
from smoke25 import run,model,status,test,get
import numpy as np, math
key='origin_explicit'
text=model(key)
def fixture(label,u,card='',n=0,fail=False,initial=text):
 data=initial.replace('0.27 11.0 0.03','0.27 11.0 '+u)
 if card:data=data.replace('L.S. 20','L.S. 20\n'+card)
 return run(key,data,label,n,fail)
def read(p):
 t=get(p)
 return np.array([t['C1.'+str(i)][0]for i in range(4,10)])
if __name__=='__main__':
 iso=fixture('negative','-0.001')
 test(status(iso)['termination_reason']=='npd_review' and get(iso)['C1.4'][0]==-.001,'independent negative Uiso kept')
 test('REM XTR WARNING NPD' in (iso/'r.res').read_text(),'warning in RES')
 zero=fixture('zero','0')
 test(status(zero)['termination_reason']=='npd_review','zero U must not pass')
 restored=fixture('automatic','-0.001',n=20)
 test(status(restored)['minimum_adp_eigenvalue_A2']>0 and get(restored)['C1.4'][0]>0,'free negative Uiso can recover')
 fixed=fixture('fixed','9.999','XNPD 0.001',fail=True)
 test('fixed' in fixed and 'XNPD' in fixed,'fixed ADP cannot silently change')
 test('Expected one XNPD' in fixture('dup','0','XNPD 0\nXNPD 0.002',fail=True),'duplicate XNPD rejected')
 test('Negative non-H' in fixture('parent','-1.2',fail=True),'invalid non-H multiplier is still rejected')
 test('Unsafe ADP' in fixture('extreme','-1 -1 -1 0 0 0',fail=True),'extreme growth is rejected')
 test(status(fixture('zero_bound','-0.001','XNPD 0'))['minimum_adp_eigenvalue_A2']==0,'explicit zero bound')
 test(abs(status(fixture('signed','-0.02','XNPD -0.001'))['minimum_adp_eigenvalue_A2']+.001)<1e-12,'signed XNPD clips the starting value')
 conv=fixture('anis','-0.001','ANIS C1\nXNPD 0.001')
 test(max(abs(read(conv)-[.001,.001,.001,0,0,0]))<1e-10,'ANIS plus XNPD')
 for k,angles in enumerate([(90,90,90),(72,84,106)]):
  ca,cb,cg=map(lambda d:math.cos(math.radians(d)),angles)
  sg=math.sqrt(1-cg*cg);v=(ca-cb*cg)/sg
  a=10*np.array([[1,cg,cb],[0,sg,v],[0,0,math.sqrt(1-cb*cb-v*v)]])
  b=a@np.diag(np.linalg.norm(np.linalg.inv(a),axis=1))
  initial=text.replace('10.0 90 90 90','10.0 '+' '.join(map(str,angles)))
  for j,values in enumerate([[-.002,.013,.039],[-.014,-.001,.024],[-.003,-.003,-.003],[.0001,.0014,.012]]):
   rot,_=np.linalg.qr(np.array([[.4,.1,1],[1,1,.2],[.1,2,2]]))
   B=np.linalg.inv(b)@rot
   w=B@np.diag(values)@B.T
   ij=([0,1,2,1,0,0],[0,1,2,2,2,1])
   raw=' '.join('%.15g'%x for x in w[ij])
   m=fixture('t_%d_%d'%(k,j),raw,'XNPD 0.001',initial=initial)
   expect=B@np.diag(np.maximum(.001,values))@B.T
   test(max(abs(read(m)-expect[ij]))<5e-11,'principal reconstruction %s %s'%(angles,values))

