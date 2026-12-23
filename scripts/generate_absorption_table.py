"""Regenerate neutral-element NIST total attenuation table (no runtime Python dependency)."""
from pathlib import Path
import re,csv,argparse,hashlib,urllib.request,json,sys
p=argparse.ArgumentParser();p.add_argument('--source',type=Path);p.add_argument('--gemmi-directory',type=Path);p.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'absorption_nist.csv');a=p.parse_args()
if a.gemmi_directory:sys.path.insert(0,str(a.gemmi_directory))
import gemmi
assert gemmi.__version__=='0.7.5',gemmi.__version__
url='https://raw.githubusercontent.com/cctbx/cctbx_project/master/cctbx/eltbx/attenuation_coefficient.cpp'
data=a.source.read_bytes() if a.source else urllib.request.urlopen(url).read()
digest=hashlib.sha256(data).hexdigest()
assert digest=='f3cf66f93f6b7b91dc61c763895fe97caffdeda3e5c5f801fb50b2f2603b0f6c','Upstream table changed: validate explicitly before updating the pinned data'
text=data.decode('utf-8-sig');rows={}
for m in re.finditer(r'// Z = (\d+)[^\r\n]*\s*\{\s*(\d+),\s*\{([^{}]*)\},\s*\{([^{}]*)\},\s*\{([^{}]*)\}\s*\}',text,re.S):
    z,n=int(m[1]),int(m[2]);
    if z>92:continue
    energies=list(map(float,m[3].replace(',',' ').split()));coefficients=list(map(float,m[4].replace(',',' ').split()))
    assert len(energies)==len(coefficients)==n
    assert all(x>0 for x in coefficients) and all(x<=y for x,y in zip(energies,energies[1:]))
    rows[z]=(energies,coefficients)
assert set(rows)==set(range(1,93)),set(range(1,93))-set(rows)
with a.output.open('w',newline='',encoding='ascii') as f:
    f.write('# NIST total mass attenuation, cctbx BSD factual data; source SHA256 '+digest+'\n')
    f.write('# Atomic masses: Gemmi 0.7.5 periodic table; energies MeV, mu/rho cm^2/g; repeated edge energies retain both sides.\n')
    w=csv.writer(f,lineterminator='\n');w.writerow(['symbol','atomic_mass_g_mol','energy_MeV','total_mu_rho_cm2_g'])
    for z in sorted(rows):
        element=gemmi.Element(z)
        for energy,mu in zip(*rows[z]):w.writerow([element.name,format(element.weight,'.12g'),format(energy,'.12g'),format(mu,'.12g')])
print(json.dumps(dict(passed=True,elements=len(rows),rows=sum(len(v[0]) for v in rows.values()),source=url,source_sha256=digest,output=str(a.output))))
